use crate::{Error, Observer, Propagator, Result};
use chrono::{DateTime, Duration, Utc};

/// How far apart the elevation is sampled while looking for passes, in seconds.
const SCAN_STEP_S: f64 = 30.0;
/// The longest window one `find_passes` call searches, in seconds (366 days).
const MAX_WINDOW_S: f64 = 366.0 * 86_400.0;

/// One stretch of time during which a satellite is above a minimum elevation for an observer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pass {
    /// Acquisition of signal: the satellite climbs through the minimum elevation. If it was already above
    /// it when the search window opened, this is the start of the window.
    pub aos: DateTime<Utc>,
    /// Time of closest approach: the moment of highest elevation between `aos` and `los`. The pass is
    /// sampled every 30 seconds and the search is refined around the highest sample, so a pass with more
    /// than one high point (a Molniya orbit, a geostationary satellite) reports the highest of them, as far
    /// as samples 30 seconds apart can tell two nearly equal high points apart.
    pub tca: DateTime<Utc>,
    /// Loss of signal: the satellite drops through the minimum elevation. If it was still above it when the
    /// search window closed, this is the end of the window.
    pub los: DateTime<Utc>,
    /// Elevation at `tca` in degrees.
    pub max_elevation_deg: f64,
    /// Compass bearing at `aos` in degrees (0 north, 90 east).
    pub aos_azimuth_deg: f64,
    /// Compass bearing at `los` in degrees (0 north, 90 east).
    pub los_azimuth_deg: f64,
}

impl Pass {
    /// Length of the pass in seconds.
    pub fn duration_seconds(&self) -> f64 {
        (self.los - self.aos).num_nanoseconds().map(|ns| ns as f64 / 1e9).unwrap_or(f64::INFINITY)
    }
}

impl Propagator {
    /// Every pass of the satellite over `observer` between `start` and `end` that rises above
    /// `min_elevation_deg`, in time order.
    ///
    /// Elevation is geometric (no refraction). Rise and set are found by bisection on this crate's own
    /// elevation, to far below a millisecond; how close that is to the real satellite depends on the age of
    /// the element set.
    ///
    /// The window may be at most 366 days long. If the satellite cannot be propagated at some instant inside
    /// the window (it decays, for example), the whole search is an error: search a shorter window.
    ///
    /// ```
    /// use rotastellar_track::{chrono::Duration, Observer, Propagator, Tle};
    ///
    /// let tle = Tle::parse(&[
    ///     "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
    ///     "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
    /// ])?;
    /// let propagator = Propagator::new(&tle)?;
    /// let kennedy = Observer::new(28.5729, -80.6490, 0.003)?;
    /// let start = tle.epoch();
    /// let passes = propagator.find_passes(&kennedy, start, start + Duration::hours(24), 10.0)?;
    /// for pass in &passes {
    ///     assert!(pass.aos <= pass.tca && pass.tca <= pass.los);
    ///     assert!(pass.max_elevation_deg >= 10.0);
    /// }
    /// # Ok::<(), rotastellar_track::Error>(())
    /// ```
    pub fn find_passes(
        &self,
        observer: &Observer,
        start: DateTime<Utc>,
        end: DateTime<Utc>,
        min_elevation_deg: f64,
    ) -> Result<Vec<Pass>> {
        if !(min_elevation_deg.is_finite() && (-90.0..90.0).contains(&min_elevation_deg)) {
            return Err(Error::InvalidInput(format!(
                "minimum elevation {min_elevation_deg} must be at least -90 and below 90 degrees"
            )));
        }
        let total = match (end - start).num_nanoseconds() {
            Some(ns) if ns > 0 => ns as f64 / 1e9,
            Some(_) => {
                return Err(Error::InvalidInput("the end of the window is not after its start".into()))
            }
            None => f64::INFINITY,
        };
        if total > MAX_WINDOW_S {
            return Err(Error::InvalidInput("the window is longer than 366 days".into()));
        }

        // `s` seconds into the window as an instant. The two ends are returned exactly, so a pass cut by the
        // window starts or ends at the instant the caller gave, not at a rounding of it.
        let at = |s: f64| {
            if s <= 0.0 {
                start
            } else if s >= total {
                end
            } else {
                start + Duration::nanoseconds((s * 1e9).round() as i64)
            }
        };
        // Elevation above the threshold, `s` seconds into the window: positive while the pass is on.
        let above = |s: f64| -> Result<f64> {
            let elevation = observer.look_angles(&self.propagate(at(s))?).elevation_deg;
            if elevation.is_nan() {
                return Err(Error::Propagation("the elevation is not a number at this instant".into()));
            }
            Ok(elevation - min_elevation_deg)
        };

        // (rise, set) pairs, in seconds into the window.
        let mut spans: Vec<(f64, f64)> = Vec::new();
        // A stretch whose two ends are below the threshold may still hold a pass shorter than a scan step.
        // Find its top; if the top clears the threshold, find where it crossed on each side.
        let probe = |lo: f64, hi: f64, spans: &mut Vec<(f64, f64)>| -> Result<()> {
            let (top_s, top_g) = highest(&above, lo, hi)?;
            if top_g >= 0.0 && top_s > lo && top_s < hi {
                spans.push((crossing(&above, lo, top_s)?, crossing(&above, top_s, hi)?));
            }
            Ok(())
        };

        let steps = (total / SCAN_STEP_S).ceil().max(1.0) as u64;
        let mut before: Option<(f64, f64)> = None;
        let mut last = (0.0, above(0.0)?);
        let mut rise = if last.1 >= 0.0 { Some(0.0) } else { None };
        for i in 1..=steps {
            let s = (i as f64 * SCAN_STEP_S).min(total);
            let g = above(s)?;
            match rise {
                Some(r) if g < 0.0 => {
                    spans.push((r, crossing(&above, last.0, s)?));
                    rise = None;
                }
                Some(_) => {}
                None if g >= 0.0 => rise = Some(crossing(&above, last.0, s)?),
                None => {
                    // Both ends of this step are below the threshold. A satellite that only just clears it
                    // can rise and set between two samples, and the samples show it only as a bump:
                    //   * in the middle of the window, the sample before this step is the highest of three;
                    //   * in the first step, the elevation is already falling at the first sample;
                    //   * in the last step, it is still rising at the last sample.
                    // The three cases can overlap when two samples are exactly equal; the merge below
                    // removes a pass found twice.
                    match before {
                        Some(b) if b.1 < 0.0 && last.1 >= b.1 && last.1 >= g => probe(b.0, s, &mut spans)?,
                        None if last.1 >= g => probe(last.0, s, &mut spans)?,
                        _ => {}
                    }
                    if i == steps && g >= last.1 {
                        probe(last.0, s, &mut spans)?;
                    }
                }
            }
            before = Some(last);
            last = (s, g);
        }
        if let Some(r) = rise {
            spans.push((r, total));
        }

        merge(&mut spans);
        spans
            .into_iter()
            .map(|(r, l)| {
                let (top_s, top_g) = top_of_span(&above, r, l)?;
                Ok(Pass {
                    aos: at(r),
                    tca: at(top_s),
                    los: at(l),
                    max_elevation_deg: top_g + min_elevation_deg,
                    aos_azimuth_deg: observer.look_angles(&self.propagate(at(r))?).azimuth_deg,
                    los_azimuth_deg: observer.look_angles(&self.propagate(at(l))?).azimuth_deg,
                })
            })
            .collect()
    }
}

/// Put the spans in time order and join any that overlap or touch (the same pass found by two probes).
fn merge(spans: &mut Vec<(f64, f64)>) {
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(spans.len());
    for &(r, l) in spans.iter() {
        match out.last_mut() {
            Some(prev) if r <= prev.1 + 1e-6 => prev.1 = prev.1.max(l),
            _ => out.push((r, l)),
        }
    }
    *spans = out;
}

/// The highest point of `f` on the span from `r` to `l`. A pass is usually one hump, but not always (a
/// Molniya satellite near apogee rises, dips and rises again without setting), so the span is sampled at the
/// scan step first and the fine search runs only around the highest sample.
fn top_of_span(f: &impl Fn(f64) -> Result<f64>, r: f64, l: f64) -> Result<(f64, f64)> {
    let n = ((l - r) / SCAN_STEP_S).ceil().max(1.0) as u64;
    let mut best = (r, f(r)?);
    for i in 1..=n {
        let s = (r + i as f64 * SCAN_STEP_S).min(l);
        let g = f(s)?;
        if g > best.1 {
            best = (s, g);
        }
    }
    highest(f, (best.0 - SCAN_STEP_S).max(r), (best.0 + SCAN_STEP_S).min(l))
}

/// Where `f` changes sign between `a` and `b`. The callers guarantee opposite signs at the two ends (zero
/// counting as positive). Bisection: 40 halvings of a 30 second bracket end far below a nanosecond.
fn crossing(f: &impl Fn(f64) -> Result<f64>, a: f64, b: f64) -> Result<f64> {
    let (mut lo, mut hi) = (a, b);
    let lo_positive = f(lo)? >= 0.0;
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if (f(mid)? >= 0.0) == lo_positive {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // Return the end that is on the positive side, so that the elevation AT a reported rise or set is never
    // below the threshold by a rounding.
    Ok(if lo_positive { lo } else { hi })
}

/// The highest point of `f` between `a` and `b` and where it is, by golden-section search: exact when `f`
/// has one hump between `a` and `b`. The two ends count too, so a stretch that only rises or only falls
/// reports its higher end.
fn highest(f: &impl Fn(f64) -> Result<f64>, a: f64, b: f64) -> Result<(f64, f64)> {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut lo, mut hi) = (a, b);
    let mut x1 = hi - INV_PHI * (hi - lo);
    let mut x2 = lo + INV_PHI * (hi - lo);
    let (mut f1, mut f2) = (f(x1)?, f(x2)?);
    for _ in 0..80 {
        if hi - lo < 1e-6 {
            break;
        }
        if f1 < f2 {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + INV_PHI * (hi - lo);
            f2 = f(x2)?;
        } else {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - INV_PHI * (hi - lo);
            f1 = f(x1)?;
        }
    }
    let x = 0.5 * (lo + hi);
    let top = f(x)?;
    let (fa, fb) = (f(a)?, f(b)?);
    // The search stops at a microsecond, and below that the elevation is not smooth: sidereal time is kept
    // to about a tenth of a microsecond, which shows as noise of about 1e-10 degrees. So a top that the
    // search placed within its own resolution of an end IS that end. Without this a pass cut by the window
    // after its top could report its highest point a few hundred nanoseconds after the window opens.
    const RESOLUTION_S: f64 = 2e-6;
    if x - a <= RESOLUTION_S || (fa >= top && fa >= fb) {
        Ok((a, fa))
    } else if b - x <= RESOLUTION_S || (fb >= top && fb > fa) {
        Ok((b, fb))
    } else {
        Ok((x, top))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // a parabola with its top (value 4) at x = 12 and zeros at 10 and 14
    fn hump(x: f64) -> Result<f64> {
        Ok(4.0 - (x - 12.0) * (x - 12.0))
    }

    #[test]
    fn crossing_finds_both_sides_and_stays_on_the_positive_side() {
        let rise = crossing(&hump, 0.0, 12.0).unwrap();
        let set = crossing(&hump, 12.0, 30.0).unwrap();
        assert!((rise - 10.0).abs() < 1e-9 && (set - 14.0).abs() < 1e-9);
        assert!(hump(rise).unwrap() >= 0.0 && hump(set).unwrap() >= 0.0);
    }

    #[test]
    fn highest_in_the_middle_and_at_either_end() {
        let (x, top) = highest(&hump, 0.0, 30.0).unwrap();
        assert!((x - 12.0).abs() < 1e-5 && (top - 4.0).abs() < 1e-9);
        // only falling: the top is the left end
        let (x, top) = highest(&hump, 13.0, 14.0).unwrap();
        assert_eq!(x, 13.0);
        assert!((top - 3.0).abs() < 1e-12);
        // only rising: the top is the right end
        let (x, top) = highest(&hump, 10.0, 11.0).unwrap();
        assert_eq!(x, 11.0);
        assert!((top - 3.0).abs() < 1e-12);
    }

    #[test]
    fn a_top_near_an_end_is_not_mistaken_for_the_end() {
        // top at x = 12, bracket ending 0.1 units past it: the top is the top, not the end. Only a top within
        // the search's own resolution (2 µs) of an end is reported as that end.
        let (x, top) = highest(&hump, 0.0, 12.1).unwrap();
        assert!((x - 12.0).abs() < 1e-5 && x < 12.1, "{x}");
        assert!((top - 4.0).abs() < 1e-9);
        let (x, _) = highest(&hump, 11.9, 30.0).unwrap();
        assert!((x - 12.0).abs() < 1e-5 && x > 11.9, "{x}");
        let (x, _) = highest(&hump, 12.0 - 1e-6, 30.0).unwrap();
        assert_eq!(x, 12.0 - 1e-6, "a top one microsecond from the end is the end");
    }

    #[test]
    fn the_top_of_a_span_with_two_humps_is_the_higher_one() {
        // two humps 4000 s apart; the second is higher. A golden-section search over the whole span lands
        // on whichever hump it happens to bracket; sampling first finds the right one.
        let f = |x: f64| -> Result<f64> {
            let a = 3.0 - ((x - 1000.0) / 800.0).powi(2);
            let b = 5.0 - ((x - 5000.0) / 800.0).powi(2);
            Ok(a.max(b))
        };
        let (x, top) = top_of_span(&f, 0.0, 6000.0).unwrap();
        assert!((x - 5000.0).abs() < 1e-3, "{x}");
        assert!((top - 5.0).abs() < 1e-9);
        // a span shorter than one scan step
        let (x, top) = top_of_span(&hump, 10.0, 14.0).unwrap();
        assert!((x - 12.0).abs() < 1e-5 && (top - 4.0).abs() < 1e-9);
    }

    #[test]
    fn spans_found_twice_are_joined() {
        let mut spans = vec![(50.0, 60.0), (10.0, 20.0), (10.0, 20.0), (19.5, 25.0), (60.0, 61.0)];
        merge(&mut spans);
        assert_eq!(spans, vec![(10.0, 25.0), (50.0, 61.0)]);
    }
}
