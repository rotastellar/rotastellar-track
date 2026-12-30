//! This crate's results compared with independent sources.
//!
//! `tests/data/reference.rs` is written by `tools/make_reference.py` from the `sgp4` Python package
//! (Vallado's reference propagator) and from Skyfield. Skyfield is used twice: with UT1 set equal to UTC,
//! which is the simplification this crate makes, so that everything else must agree to numerical precision;
//! and with its real UT1, to measure what that simplification costs.
//!
//! Each comparison prints the largest difference it found (`cargo test -- --nocapture`) and fails if it
//! exceeds the bound next to it. The README quotes these measured differences; when one changes, change the
//! README with it.

use rotastellar_track::chrono::{DateTime, Duration, Utc};
use rotastellar_track::{Error, Observer, Pass, Propagator, Tle};

pub struct TemeRow {
    pub minutes: f64,
    pub r: [f64; 3],
    pub v: [f64; 3],
}
pub struct TemeCase {
    pub name: &'static str,
    pub line1: &'static str,
    pub line2: &'static str,
    pub rows: &'static [TemeRow],
}
pub struct ElementsCase {
    pub name: &'static str,
    pub line1: &'static str,
    pub line2: &'static str,
    pub norad_id: u64,
    pub epoch_unix_s: f64,
    pub inclination_deg: f64,
    pub raan_deg: f64,
    pub eccentricity: f64,
    pub argument_of_perigee_deg: f64,
    pub mean_anomaly_deg: f64,
    pub mean_motion_rev_per_day: f64,
    pub bstar: f64,
    pub revolution_number: u64,
}
pub struct GroundRow {
    pub unix_micros: i64,
    pub lat: f64,
    pub lon: f64,
    pub alt_km: f64,
    pub ecef: [f64; 3],
}
pub struct GroundCase {
    pub name: &'static str,
    pub line1: &'static str,
    pub line2: &'static str,
    pub rows: &'static [GroundRow],
}
pub struct LookRow {
    pub unix_micros: i64,
    pub az: f64,
    pub el: f64,
    pub range_km: f64,
}
pub struct LookCase {
    pub name: &'static str,
    pub line1: &'static str,
    pub line2: &'static str,
    pub observer: (f64, f64, f64),
    pub rows: &'static [LookRow],
}
pub struct PassRow {
    pub aos: i64,
    pub tca: i64,
    pub los: i64,
    pub max_el: f64,
    pub aos_az: f64,
    pub los_az: f64,
}
pub struct PassCase {
    pub name: &'static str,
    pub line1: &'static str,
    pub line2: &'static str,
    pub observer: (f64, f64, f64),
    pub start_micros: i64,
    pub end_micros: i64,
    pub min_el: f64,
    pub rows: &'static [PassRow],
}

include!("data/reference.rs");

fn at(unix_micros: i64) -> DateTime<Utc> {
    DateTime::from_timestamp_micros(unix_micros).expect("a valid timestamp")
}

fn propagator(line1: &str, line2: &str) -> (Tle, Propagator) {
    let tle = Tle::parse(&[line1, line2]).expect("the reference element set parses");
    let p = Propagator::new(&tle).expect("the reference element set propagates");
    (tle, p)
}

fn observer(o: (f64, f64, f64)) -> Observer {
    Observer::new(o.0, o.1, o.2).unwrap()
}

fn secs(a: DateTime<Utc>, b: DateTime<Utc>) -> f64 {
    (a - b).num_nanoseconds().unwrap() as f64 / 1e9
}

/// Difference between two compass bearings in degrees, the short way round.
fn bearing_diff(a: f64, b: f64) -> f64 {
    ((a - b + 540.0).rem_euclid(360.0) - 180.0).abs()
}

/// Distance on the ground between two latitude/longitude points in kilometres (haversine, mean radius).
fn ground_km(lat1: f64, lon1: f64, lat2: f64, lon2: f64) -> f64 {
    let (p1, p2) = (lat1.to_radians(), lat2.to_radians());
    let (dp, dl) = ((lat2 - lat1).to_radians(), (lon2 - lon1).to_radians());
    let a = (dp / 2.0).sin().powi(2) + p1.cos() * p2.cos() * (dl / 2.0).sin().powi(2);
    2.0 * 6371.0 * a.sqrt().asin()
}

fn norm(d: [f64; 3]) -> f64 {
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

// ---- the orbit model, against the reference propagator ------------------------------------------------

#[test]
fn position_velocity_and_speed_match_the_reference_propagator() {
    let (mut worst_r, mut worst_v, mut worst_speed) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut rows = 0;
    for case in TEME {
        let (tle, p) = propagator(case.line1, case.line2);
        for row in case.rows {
            // every offset in the reference data is a whole number of milliseconds
            let t = tle.epoch() + Duration::milliseconds((row.minutes * 60_000.0).round() as i64);
            let s = p.propagate(t).unwrap_or_else(|e| panic!("{} at {} min: {e}", case.name, row.minutes));
            let dr = norm([s.position.x - row.r[0], s.position.y - row.r[1], s.position.z - row.r[2]]);
            let dv = norm([s.velocity.x - row.v[0], s.velocity.y - row.v[1], s.velocity.z - row.v[2]]);
            let dspeed = (s.speed_km_s() - norm(row.v)).abs();
            assert!(dr < 1e-6, "{} at {} min: position differs by {dr} km", case.name, row.minutes);
            assert!(dv < 1e-9, "{} at {} min: velocity differs by {dv} km/s", case.name, row.minutes);
            assert!(dspeed < 1e-9, "{} at {} min: speed differs by {dspeed} km/s", case.name, row.minutes);
            assert_eq!(s.time, t);
            worst_r = worst_r.max(dr);
            worst_v = worst_v.max(dv);
            worst_speed = worst_speed.max(dspeed);
            rows += 1;
        }
    }
    println!(
        "TEME: {rows} states over {} element sets; largest difference {:.3e} km, {:.3e} km/s (speed {:.1e} km/s)",
        TEME.len(),
        worst_r,
        worst_v,
        worst_speed
    );
}

#[test]
fn the_elements_read_as_the_reference_parser_reads_them() {
    for c in ELEMENTS {
        let tle = Tle::parse(&[c.line1, c.line2]).unwrap();
        let close = |a: f64, b: f64, what: &str| {
            assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{}: {what} {a} vs {b}", c.name)
        };
        assert_eq!(tle.norad_id(), c.norad_id, "{}", c.name);
        assert_eq!(tle.revolution_number(), c.revolution_number, "{}", c.name);
        close(tle.inclination_deg(), c.inclination_deg, "inclination");
        close(tle.raan_deg(), c.raan_deg, "right ascension of the node");
        close(tle.eccentricity(), c.eccentricity, "eccentricity");
        close(tle.argument_of_perigee_deg(), c.argument_of_perigee_deg, "argument of perigee");
        close(tle.mean_anomaly_deg(), c.mean_anomaly_deg, "mean anomaly");
        close(tle.mean_motion_rev_per_day(), c.mean_motion_rev_per_day, "mean motion");
        close(tle.period_minutes(), 1440.0 / c.mean_motion_rev_per_day, "period");
        close(tle.bstar(), c.bstar, "B*");
        let epoch = tle.epoch().timestamp_micros() as f64 / 1e6;
        assert!((epoch - c.epoch_unix_s).abs() < 1e-4, "{}: epoch {epoch} vs {}", c.name, c.epoch_unix_s);
        let (_, p) = propagator(c.line1, c.line2);
        assert_eq!(p.epoch(), tle.epoch());
    }
}

// ---- the frame conversions, against Skyfield ------------------------------------------------------------

/// (largest ground distance in km, largest height difference in km, largest Earth-fixed difference in km, rows)
fn ground_differences(cases: &[GroundCase]) -> (f64, f64, f64, usize) {
    let (mut km, mut alt, mut ecef, mut rows) = (0.0_f64, 0.0_f64, 0.0_f64, 0);
    for case in cases {
        let (_, p) = propagator(case.line1, case.line2);
        for row in case.rows {
            let s = p.propagate(at(row.unix_micros)).unwrap();
            let (g, e) = (s.to_geodetic(), s.to_ecef());
            km = km.max(ground_km(g.latitude_deg, g.longitude_deg, row.lat, row.lon));
            alt = alt.max((g.altitude_km - row.alt_km).abs());
            ecef = ecef.max(norm([e.x - row.ecef[0], e.y - row.ecef[1], e.z - row.ecef[2]]));
            assert!((-180.0..=180.0).contains(&g.longitude_deg) && g.latitude_deg.abs() <= 90.0);
            rows += 1;
        }
    }
    (km, alt, ecef, rows)
}

#[test]
fn ground_point_and_earth_fixed_position_match_skyfield_when_ut1_is_utc() {
    let (km, alt, ecef, rows) = ground_differences(GROUND_UT1_EQ_UTC);
    println!("ground, UT1 = UTC: {rows} points over {} element sets; largest difference {:.2} mm on the ground, {:.2} mm in height, {:.2} mm Earth-fixed", GROUND_UT1_EQ_UTC.len(), km * 1e6, alt * 1e6, ecef * 1e6);
    assert!(km < 1e-5, "ground point differs by {} m", km * 1000.0);
    assert!(alt < 1e-5, "height differs by {} m", alt * 1000.0);
    assert!(ecef < 1e-5, "Earth-fixed position differs by {} m", ecef * 1000.0);
}

#[test]
fn what_taking_utc_for_ut1_costs_on_the_ground() {
    let (km, alt, _, rows) = ground_differences(GROUND_REAL_UT1);
    println!(
        "ground, real UT1: {rows} points; largest difference {:.1} m on the ground, {:.2} m in height",
        km * 1000.0,
        alt * 1000.0
    );
    // UT1 and UTC are kept within 0.9 s, which is at most about 420 m at the equator
    assert!(km < 0.45, "ground point is {} m from Skyfield's", km * 1000.0);
    assert!(alt < 1e-3, "height differs by {} m", alt * 1000.0);
}

#[test]
fn look_angles_match_skyfield_when_ut1_is_utc() {
    let (mut worst_az, mut worst_el, mut worst_range) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut rows = 0;
    for case in LOOK_UT1_EQ_UTC {
        let (_, p) = propagator(case.line1, case.line2);
        let o = observer(case.observer);
        for row in case.rows {
            let look = o.look_angles(&p.propagate(at(row.unix_micros)).unwrap());
            let (daz, del, drange) = (
                bearing_diff(look.azimuth_deg, row.az),
                (look.elevation_deg - row.el).abs(),
                (look.range_km - row.range_km).abs(),
            );
            assert!(daz < 1e-6, "{}: azimuth differs by {daz}°", case.name);
            assert!(del < 1e-6, "{}: elevation differs by {del}°", case.name);
            assert!(drange < 1e-5, "{}: range differs by {} m", case.name, drange * 1000.0);
            assert!((0.0..360.0).contains(&look.azimuth_deg));
            worst_az = worst_az.max(daz);
            worst_el = worst_el.max(del);
            worst_range = worst_range.max(drange);
            rows += 1;
        }
    }
    println!("look angles, UT1 = UTC: {rows} sightings over {} satellite and observer pairs; largest difference {:.1e}° azimuth, {:.1e}° elevation, {:.2} mm range", LOOK_UT1_EQ_UTC.len(), worst_az, worst_el, worst_range * 1e6);
}

// ---- the pass search, against root-finding on Skyfield's altitude ----------------------------------------

/// (largest rise/set difference s, largest top-time difference s, largest height difference °, largest bearing difference °, passes)
fn pass_differences(cases: &[PassCase]) -> (f64, f64, f64, f64, usize) {
    let (mut t, mut tca, mut el, mut az, mut count) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0);
    for case in cases {
        let (_, p) = propagator(case.line1, case.line2);
        let found = p
            .find_passes(&observer(case.observer), at(case.start_micros), at(case.end_micros), case.min_el)
            .unwrap();
        assert_eq!(found.len(), case.rows.len(), "{} above {}°: number of passes", case.name, case.min_el);
        for (pass, row) in found.iter().zip(case.rows) {
            assert!(pass.aos < pass.tca && pass.tca < pass.los, "{}: {pass:?}", case.name);
            t = t.max(secs(pass.aos, at(row.aos)).abs()).max(secs(pass.los, at(row.los)).abs());
            tca = tca.max(secs(pass.tca, at(row.tca)).abs());
            el = el.max((pass.max_elevation_deg - row.max_el).abs());
            az = az
                .max(bearing_diff(pass.aos_azimuth_deg, row.aos_az))
                .max(bearing_diff(pass.los_azimuth_deg, row.los_az));
            assert!((pass.duration_seconds() - secs(pass.los, pass.aos)).abs() < 1e-9);
            count += 1;
        }
    }
    (t, tca, el, az, count)
}

#[test]
fn passes_match_skyfields_altitude_when_ut1_is_utc() {
    let (t, tca, el, az, count) = pass_differences(PASSES_UT1_EQ_UTC);
    println!("passes, UT1 = UTC: {count} passes over {} cases; largest difference {:.1e} s at rise or set, {:.1e} s at the top, {:.1e}° in height, {:.1e}° in bearing", PASSES_UT1_EQ_UTC.len(), t, tca, el, az);
    // the reference times are rounded to the microsecond
    assert!(t < 1e-5, "rise or set differs by {t} s");
    // the top of a pass is flat: its instant is far less sharply defined than its height
    assert!(tca < 0.02, "time of the top differs by {tca} s");
    assert!(el < 1e-6, "height of the top differs by {el}°");
    assert!(az < 1e-6, "bearing at rise or set differs by {az}°");
}

#[test]
fn what_taking_utc_for_ut1_costs_in_pass_times() {
    // the same six cases against Skyfield with its real UT1 (UT1 - UTC was -0.23 s in July 2020 and
    // +0.20 s in June 2006). A slow satellite crosses a threshold slowly, so its times shift the most.
    for case in PASSES_REAL_UT1 {
        let (t, tca, el, _, n) = pass_differences(std::slice::from_ref(case));
        println!("  real UT1, {} above {}°: {n} passes; {:.3} s at rise or set, {:.3} s at the top, {:.4}° in height", case.name, case.min_el, t, tca, el);
    }
    let (t, tca, el, az, count) = pass_differences(PASSES_REAL_UT1);
    println!(
        "passes, real UT1: {count} passes over {} cases; largest difference {:.3} s at rise or set, {:.3} s at the top, {:.4}° in height, {:.4}° in bearing",
        PASSES_REAL_UT1.len(), t, tca, el, az
    );
    assert_eq!(count, PASSES_UT1_EQ_UTC.iter().map(|c| c.rows.len()).sum::<usize>());
    assert!(t < 0.4 && tca < 0.2, "{t} s, {tca} s");
    assert!(el < 0.05 && az < 0.2, "{el}°, {az}°");
}

#[test]
fn a_pass_with_two_high_points_reports_the_higher() {
    // one eleven-hour pass of a Molniya satellite: it climbs, dips and climbs higher before it sets
    let case = PASSES_UT1_EQ_UTC.iter().find(|c| c.name.starts_with("08195")).expect("the Molniya case");
    assert_eq!(case.rows.len(), 1);
    let (_, p) = propagator(case.line1, case.line2);
    let o = observer(case.observer);
    let found = p.find_passes(&o, at(case.start_micros), at(case.end_micros), case.min_el).unwrap();
    assert!((found[0].max_elevation_deg - case.rows[0].max_el).abs() < 1e-6);
    // and it really has two: an earlier local top that is lower
    let step = (found[0].los - found[0].aos) / 400;
    let els: Vec<f64> = (0..=400)
        .map(|i| o.look_angles(&p.propagate(found[0].aos + step * i).unwrap()).elevation_deg)
        .collect();
    let tops = (1..400).filter(|&i| els[i] > els[i - 1] && els[i] >= els[i + 1]).count();
    assert!(tops >= 2, "expected two high points, found {tops}");
    assert!(els.iter().all(|&e| e <= found[0].max_elevation_deg + 1e-6));
}

#[test]
fn the_station_never_rises_over_svalbard() {
    // an orbit inclined 51.6° stays below the horizon at 78° north; Skyfield's altitude never reaches 0 either
    let (tle, p) = propagator(TEME[0].line1, TEME[0].line2);
    let svalbard = Observer::new(78.2298, 15.4078, 0.450).unwrap();
    let passes = p.find_passes(&svalbard, tle.epoch(), tle.epoch() + Duration::days(3), 0.0).unwrap();
    assert!(passes.is_empty(), "{passes:?}");
}

// ---- windows: short ones, and passes near or across their edges -----------------------------------------

/// every reference pass of the "UT1 = UTC" table with its case
fn reference_passes() -> impl Iterator<Item = (&'static PassCase, &'static PassRow)> {
    PASSES_UT1_EQ_UTC.iter().flat_map(|c| c.rows.iter().map(move |r| (c, r)))
}

fn same_pass(found: &Pass, row: &PassRow) -> bool {
    secs(found.aos, at(row.aos)).abs() < 1e-3 && secs(found.los, at(row.los)).abs() < 1e-3
}

#[test]
fn a_pass_is_found_however_the_window_sits_around_it() {
    // Before, during or after: the window may leave 1 s or an hour on either side of the pass, and its
    // length need not be a multiple of the scan step. The shortest reference pass is under 30 s, so several
    // of these windows hold the whole pass between two samples.
    let margins = [1.0, 2.0, 5.0, 10.0, 17.3, 29.0, 31.0, 45.0, 61.7, 3600.0];
    let mut shortest = f64::INFINITY;
    let mut windows = 0;
    for (case, row) in reference_passes() {
        let (_, p) = propagator(case.line1, case.line2);
        let o = observer(case.observer);
        shortest = shortest.min((row.los - row.aos) as f64 / 1e6);
        for &before in &margins {
            for &after in &margins {
                let start = at(row.aos) - Duration::microseconds((before * 1e6) as i64);
                let end = at(row.los) + Duration::microseconds((after * 1e6) as i64);
                let found = p.find_passes(&o, start, end, case.min_el).unwrap();
                assert!(
                    found.iter().any(|f| same_pass(f, row)),
                    "{} above {}°: the pass at {} is missing from a window that opens {before} s before it and closes {after} s after it; found {found:?}",
                    case.name, case.min_el, at(row.aos)
                );
                windows += 1;
            }
        }
    }
    assert!(
        shortest < 30.0,
        "the reference data must hold a pass shorter than one scan step (shortest is {shortest} s)"
    );
    println!(
        "windows: {windows} windows around {} passes; the shortest pass is {shortest:.1} s",
        reference_passes().count()
    );
}

#[test]
fn a_pass_cut_by_the_window_starts_and_ends_exactly_at_the_window() {
    for (case, row) in reference_passes().filter(|(_, r)| r.los - r.aos > 60_000_000) {
        let (_, p) = propagator(case.line1, case.line2);
        let o = observer(case.observer);
        // odd offsets, with nanoseconds, so nothing lines up with the scan step or with a microsecond
        let start = at(row.aos) + Duration::nanoseconds(10_000_000_123);
        let end = at(row.los) - Duration::nanoseconds(13_700_000_457);
        let found = p.find_passes(&o, start, end, case.min_el).unwrap();
        assert_eq!(found.len(), 1, "{}", case.name);
        assert_eq!(found[0].aos, start, "{}", case.name);
        assert_eq!(found[0].los, end, "{}", case.name);
        assert!(found[0].tca >= start && found[0].tca <= end);
        assert!((found[0].duration_seconds() - secs(end, start)).abs() < 1e-9);
        // cut after the top: the highest point is where the window opens
        let late = at(row.tca) + Duration::seconds(5);
        if late < end {
            let found = p.find_passes(&o, late, end, case.min_el).unwrap();
            assert_eq!(
                found[0].tca, late,
                "{}: a pass cut after its top is highest where the window opens",
                case.name
            );
        }
        // cut before the top: the highest point is where the window closes
        let early = at(row.tca) - Duration::seconds(5);
        if early > start {
            let found = p.find_passes(&o, start, early, case.min_el).unwrap();
            assert_eq!(
                found[0].tca, early,
                "{}: a pass cut before its top is highest where the window closes",
                case.name
            );
        }
    }
}

#[test]
fn nothing_is_reported_outside_the_window() {
    // the window closes 10 s before the pass sets, and its length is not a multiple of the scan step: the
    // last scan sample must not run past the end of the window
    for (case, row) in reference_passes().filter(|(_, r)| r.los - r.aos > 60_000_000) {
        let (_, p) = propagator(case.line1, case.line2);
        let start = at(row.aos) - Duration::milliseconds(47_300);
        let end = at(row.los) - Duration::seconds(10);
        for pass in p.find_passes(&observer(case.observer), start, end, case.min_el).unwrap() {
            assert!(pass.aos >= start && pass.los <= end, "{}: {pass:?} outside {start} .. {end}", case.name);
        }
    }
}

#[test]
fn the_search_agrees_with_a_dense_scan() {
    // A deterministic sweep: for each element set, observers, thresholds and windows from a fixed sequence.
    // Every stretch a half-second scan of this crate's own elevation finds above the threshold must be
    // reported, and nothing else. This is what catches a pass the 30 s scan steps over.
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut trials, mut stretches) = (0, 0);
    for case in TEME {
        let (tle, p) = propagator(case.line1, case.line2);
        for _ in 0..40 {
            let o = Observer::new(-60.0 + 120.0 * next(), -180.0 + 360.0 * next(), 2.0 * next()).unwrap();
            let min_el = [-5.0, 0.0, 10.0, 35.0, 60.0, 80.0][(next() * 6.0) as usize % 6];
            let start = tle.epoch() + Duration::milliseconds((next() * 2.0 * 86_400_000.0) as i64);
            let length_s = 20.0 + next() * 5400.0;
            let end = start + Duration::milliseconds((length_s * 1000.0) as i64);
            let found = p.find_passes(&o, start, end, min_el).unwrap();
            // dense scan: maximal runs of half-second samples at or above the threshold
            let n = (length_s / 0.5).floor() as i64;
            let up: Vec<bool> = (0..=n)
                .map(|i| {
                    o.look_angles(&p.propagate(start + Duration::milliseconds(i * 500)).unwrap())
                        .elevation_deg
                        >= min_el
                })
                .collect();
            let mut i = 0;
            while i < up.len() {
                if up[i] {
                    let mut j = i;
                    while j + 1 < up.len() && up[j + 1] {
                        j += 1;
                    }
                    let (a, b) = (
                        start + Duration::milliseconds(i as i64 * 500),
                        start + Duration::milliseconds(j as i64 * 500),
                    );
                    assert!(
                        found.iter().any(|f| f.aos <= a && f.los >= b),
                        "{} from ({:.2}, {:.2}) above {min_el}°: above the threshold from {a} to {b}, but the search over {start} .. {end} reports {found:?}",
                        case.name, o.latitude_deg(), o.longitude_deg()
                    );
                    stretches += 1;
                    i = j + 1;
                } else {
                    i += 1;
                }
            }
            for f in &found {
                assert!(f.aos >= start && f.los <= end && f.aos <= f.tca && f.tca <= f.los, "{f:?}");
                assert!(f.max_elevation_deg >= min_el - 1e-9, "{f:?}");
                // the elevation at a reported rise or set is the threshold, and never below it (unless the
                // window cut the pass, when it is whatever the elevation is at the cut)
                for (t, cut) in [(f.aos, f.aos == start), (f.los, f.los == end)] {
                    let e = o.look_angles(&p.propagate(t).unwrap()).elevation_deg;
                    assert!(
                        cut || (e >= min_el && e - min_el < 1e-6),
                        "{}: elevation {e}° at a reported crossing of {min_el}°",
                        case.name
                    );
                }
            }
            for pair in found.windows(2) {
                assert!(pair[0].los < pair[1].aos, "passes overlap or are out of order: {found:?}");
            }
            trials += 1;
        }
    }
    println!("dense scan: {trials} windows, {stretches} stretches above a threshold, all reported");
    assert!(stretches >= 40, "the sweep must actually meet passes ({stretches} found)");
}

// ---- what is refused -------------------------------------------------------------------------------------

#[test]
fn a_satellite_inside_the_earth_is_an_error_not_a_position() {
    // 28872 from the SGP4 verification set: a rocket body in its last orbits. Vallado's code reports it as
    // decayed 55 minutes after epoch; so must this crate.
    let tle = Tle::parse(&[
        "1 28872U 05037B   05333.02012661  .25992681  00000-0  24476-3 0  1534",
        "2 28872  96.4736 157.9986 0303955 244.0492 110.6523 16.46015938 10708",
    ])
    .unwrap();
    let p = Propagator::new(&tle).unwrap();
    assert!(p.propagate(tle.epoch()).is_ok());
    assert!(p.propagate(tle.epoch() + Duration::minutes(5)).is_ok());
    // 50 minutes after epoch the reference still has it in orbit, 6391.7 km from the centre of the Earth:
    // 13.6 km above the radius the check uses. That pins the radius from above; 1440 minutes (6372.5 km,
    // 5.6 km below it) pins it from below.
    let last = p.propagate(tle.epoch() + Duration::minutes(50)).expect("still in orbit at 50 minutes");
    assert!((last.position.norm() - 6391.7).abs() < 0.1, "{} km", last.position.norm());
    assert!(p
        .propagate(tle.epoch() + Duration::minutes(1440))
        .unwrap_err()
        .to_string()
        .contains("inside the Earth"));
    let err = p.propagate(tle.epoch() + Duration::minutes(55)).unwrap_err();
    assert!(matches!(err, Error::Propagation(_)) && err.to_string().contains("inside the Earth"), "{err}");
    assert!(p.propagate(tle.epoch() + Duration::minutes(60)).is_err());
    // a search whose window runs into the decay is an error as a whole
    let o = Observer::new(0.0, 0.0, 0.0).unwrap();
    assert!(p.find_passes(&o, tle.epoch(), tle.epoch() + Duration::hours(20), 0.0).is_err());
    assert!(p.find_passes(&o, tle.epoch(), tle.epoch() + Duration::minutes(30), 0.0).is_ok());
    assert!(p.trajectory(tle.epoch(), tle.epoch() + Duration::hours(2), Duration::minutes(1)).is_err());

    // 28350, another one: SGP4 itself gives up a day after epoch
    let tle = Tle::parse(&[
        "1 28350U 04020A   06167.21788666  .16154492  76267-5  18678-3 0  8894",
        "2 28350  64.9977 345.6130 0024870 260.7578  99.9590 16.47856722116490",
    ])
    .unwrap();
    let p = Propagator::new(&tle).unwrap();
    assert!(p.propagate(tle.epoch()).is_ok());
    assert!(p.propagate(tle.epoch() + Duration::days(30)).is_err());
}

#[test]
fn elements_that_describe_no_orbit_are_refused_when_propagated() {
    // syntactically fine, physically not: 99 revolutions a day would be an orbit far below the surface
    let line2 = "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 99.00000000236008";
    let sum: u32 = line2
        .bytes()
        .take(68)
        .map(|b| if b.is_ascii_digit() { (b - b'0') as u32 } else { (b == b'-') as u32 })
        .sum();
    let line2 = format!("{}{}", &line2[..68], sum % 10);
    let tle = Tle::parse(&["1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992", &line2])
        .unwrap();
    match Propagator::new(&tle) {
        Err(_) => {}
        Ok(p) => assert!(p.propagate(tle.epoch()).is_err()),
    }
}

#[test]
fn windows_and_thresholds_that_make_no_sense_are_refused() {
    let (tle, p) = propagator(TEME[0].line1, TEME[0].line2);
    let o = Observer::new(28.5729, -80.6490, 0.003).unwrap();
    let t0 = tle.epoch();
    let bad = |r: Result<Vec<Pass>, Error>| matches!(r, Err(Error::InvalidInput(_)));
    assert!(bad(p.find_passes(&o, t0, t0, 10.0)), "an empty window");
    assert!(
        bad(p.find_passes(&o, t0, t0 - Duration::seconds(1), 10.0)),
        "a window that ends before it starts"
    );
    assert!(
        bad(p.find_passes(&o, t0, t0 + Duration::days(366) + Duration::seconds(1), 10.0)),
        "longer than 366 days"
    );
    for threshold in [90.0, 91.0, -90.1, f64::NAN, f64::INFINITY] {
        assert!(bad(p.find_passes(&o, t0, t0 + Duration::hours(1), threshold)), "threshold {threshold}");
    }
    // allowed: the lowest threshold, a window of 500 ns, and exactly 366 days
    assert!(p.find_passes(&o, t0, t0 + Duration::hours(1), -90.0).is_ok());
    assert_eq!(p.find_passes(&o, t0, t0 + Duration::nanoseconds(500), 10.0).unwrap().len(), 0);
    let year = p.find_passes(&o, t0, t0 + Duration::days(366), 10.0).unwrap();
    assert!(year.len() > 1000, "{} passes in 366 days", year.len());
    // with the lowest threshold the satellite is always up: one pass, the whole window
    let always = p.find_passes(&o, t0, t0 + Duration::hours(3), -90.0).unwrap();
    assert_eq!(always.len(), 1);
    assert_eq!((always[0].aos, always[0].los), (t0, t0 + Duration::hours(3)));
}

#[test]
fn trajectory_spacing_and_bounds() {
    let (tle, p) = propagator(TEME[0].line1, TEME[0].line2);
    let start = tle.epoch();
    let states = p.trajectory(start, start + Duration::minutes(10), Duration::minutes(3)).unwrap();
    assert_eq!(states.len(), 4); // 0, 3, 6, 9 minutes
    assert_eq!(states[3].time, start + Duration::minutes(9));
    for (i, s) in states.iter().enumerate() {
        assert_eq!(*s, p.propagate(start + Duration::minutes(3 * i as i64)).unwrap());
    }
    assert_eq!(p.trajectory(start, start, Duration::minutes(1)).unwrap().len(), 1, "a range of one instant");
    assert_eq!(
        p.trajectory(start, start + Duration::minutes(9), Duration::minutes(3)).unwrap().len(),
        4,
        "the end is included"
    );
    assert_eq!(
        p.trajectory(start, start + Duration::days(1), Duration::MAX).unwrap().len(),
        1,
        "a step longer than the range"
    );
    let bad = |r: Result<Vec<_>, Error>| matches!(r, Err(Error::InvalidInput(_)));
    assert!(bad(p.trajectory(start, start - Duration::seconds(1), Duration::minutes(1))));
    assert!(bad(p.trajectory(start, start + Duration::minutes(1), Duration::zero())));
    assert!(bad(p.trajectory(start, start + Duration::minutes(1), -Duration::seconds(1))));
    assert!(
        bad(p.trajectory(start, start + Duration::days(1), Duration::milliseconds(1))),
        "more than a million states"
    );
    assert_eq!(
        p.trajectory(start, start + Duration::milliseconds(999_999), Duration::milliseconds(1))
            .unwrap()
            .len(),
        1_000_000
    );
}

#[test]
fn an_observer_given_as_east_of_180_is_the_same_place() {
    let (tle, p) = propagator(TEME[0].line1, TEME[0].line2);
    let s = p.propagate(tle.epoch() + Duration::minutes(40)).unwrap();
    let (west, east) =
        (Observer::new(28.5729, -80.6490, 0.003).unwrap(), Observer::new(28.5729, 279.3510, 0.003).unwrap());
    let (a, b) = (west.look_angles(&s), east.look_angles(&s));
    assert!(
        (a.azimuth_deg - b.azimuth_deg).abs() < 1e-9
            && (a.elevation_deg - b.elevation_deg).abs() < 1e-9
            && (a.range_km - b.range_km).abs() < 1e-9
    );
    assert_eq!(east.longitude_deg(), 279.3510);
    assert_eq!((west.latitude_deg(), west.altitude_km()), (28.5729, 0.003));
}
