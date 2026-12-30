use crate::frames::{ecef_to_geodetic, teme_to_ecef, Geodetic, Vector3};
use crate::{Error, Result, Tle};
use chrono::{DateTime, Duration, Utc};

/// The most states one `trajectory` call returns. A guard against a step of a nanosecond, not a tuning knob.
const MAX_TRAJECTORY_POINTS: i64 = 1_000_000;
/// The Earth's equatorial radius in the WGS 72 constants SGP4 works in, in kilometres.
const EARTH_RADIUS_WGS72_KM: f64 = 6378.135;

/// A satellite's position and velocity at one instant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct State {
    /// The instant this state is for.
    pub time: DateTime<Utc>,
    /// Position in kilometres, in the TEME frame (true equator, mean equinox of date: the frame SGP4
    /// produces; inertial for practical purposes).
    pub position: Vector3,
    /// Velocity in kilometres per second, in the TEME frame.
    pub velocity: Vector3,
}

impl State {
    /// Speed in kilometres per second.
    pub fn speed_km_s(&self) -> f64 {
        self.velocity.norm()
    }

    /// Position in the Earth-fixed frame in kilometres (x through the Greenwich meridian, z through the
    /// north pole).
    pub fn to_ecef(&self) -> Vector3 {
        teme_to_ecef(self.position, self.time)
    }

    /// The point on the WGS 84 ellipsoid below the satellite, and its height above it.
    pub fn to_geodetic(&self) -> Geodetic {
        ecef_to_geodetic(self.to_ecef())
    }
}

/// SGP4 (and its deep-space part, SDP4) for one element set.
///
/// Build it once per satellite and call [`propagate`](Propagator::propagate) for as many instants as needed.
pub struct Propagator {
    elements: sgp4::Elements,
    constants: sgp4::Constants,
}

impl Propagator {
    /// Prepare the propagator for an element set.
    pub fn new(tle: &Tle) -> Result<Propagator> {
        use core::f64::consts::PI;
        let e = tle.elements();
        // WGS 72 on purpose. Two-line element sets are fitted with the WGS 72 constants, and propagating
        // them with WGS 84 gives a different position. The `sgp4` crate's `Constants::from_elements` uses
        // WGS 84, so the pieces are assembled by hand here. This is the same choice as Vallado's reference
        // code in its default ("improved") mode, which is what the tests compare against.
        let orbit = sgp4::Orbit::from_kozai_elements(
            &sgp4::WGS72,
            e.inclination * (PI / 180.0),
            e.right_ascension * (PI / 180.0),
            e.eccentricity,
            e.argument_of_perigee * (PI / 180.0),
            e.mean_anomaly * (PI / 180.0),
            e.mean_motion * (PI / 720.0),
        )
        .map_err(|err| Error::Elements(err.to_string()))?;
        let constants = sgp4::Constants::new(
            sgp4::WGS72,
            sgp4::iau_epoch_to_sidereal_time,
            e.epoch(),
            e.drag_term,
            orbit,
        )
        .map_err(|err| Error::Elements(err.to_string()))?;
        Ok(Propagator { elements: e.clone(), constants })
    }

    /// The instant the element set describes. Accuracy falls off with distance from it, in either direction.
    pub fn epoch(&self) -> DateTime<Utc> {
        DateTime::from_naive_utc_and_offset(self.elements.datetime, Utc)
    }

    /// Position and velocity at an instant.
    ///
    /// An error when SGP4 has no answer for that instant, or when its answer is inside the Earth (the
    /// satellite has decayed, or the elements never described an orbit).
    ///
    /// ```
    /// use rotastellar_track::{Propagator, Tle};
    ///
    /// let tle = Tle::parse(&[
    ///     "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
    ///     "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
    /// ])?;
    /// let propagator = Propagator::new(&tle)?;
    /// let state = propagator.propagate(tle.epoch())?;
    /// let below = state.to_geodetic();
    /// assert!(below.altitude_km > 400.0 && below.altitude_km < 440.0);
    /// assert!(below.latitude_deg.abs() <= 51.7);
    /// # Ok::<(), rotastellar_track::Error>(())
    /// ```
    pub fn propagate(&self, at: DateTime<Utc>) -> Result<State> {
        let minutes = self
            .elements
            .datetime_to_minutes_since_epoch(&at.naive_utc())
            .map_err(|err| Error::Time(err.to_string()))?;
        let p = self.constants.propagate(minutes).map_err(|err| Error::Propagation(err.to_string()))?;
        let state = State { time: at, position: p.position.into(), velocity: p.velocity.into() };
        // Vallado's reference code reports a satellite whose orbit has taken it inside the Earth as decayed
        // (its error 6). The `sgp4` crate has no such check and returns the position, so it is made here.
        let radius = state.position.norm();
        if !radius.is_finite() || radius < EARTH_RADIUS_WGS72_KM {
            return Err(Error::Propagation(format!(
                "the model puts the satellite inside the Earth at {at} ({radius:.1} km from its centre): \
                 it has decayed, or the elements do not describe an orbit"
            )));
        }
        Ok(state)
    }

    /// States from `start` to `end` inclusive, `step` apart. The last state is at or before `end`. One call
    /// returns at most 1,000,000 states.
    pub fn trajectory(&self, start: DateTime<Utc>, end: DateTime<Utc>, step: Duration) -> Result<Vec<State>> {
        if step <= Duration::zero() {
            return Err(Error::InvalidInput("the step must be longer than zero".into()));
        }
        if end < start {
            return Err(Error::InvalidInput("the end is before the start".into()));
        }
        let span = (end - start).num_nanoseconds().ok_or_else(|| {
            Error::InvalidInput("the time range is too long to count in nanoseconds".into())
        })?;
        // a step too long to count in nanoseconds is longer than any range that can be: one state, at the start
        let step_ns = step.num_nanoseconds().unwrap_or(i64::MAX);
        let count = span / step_ns + 1;
        if count > MAX_TRAJECTORY_POINTS {
            return Err(Error::InvalidInput(format!(
                "{count} points requested; the most one call returns is {MAX_TRAJECTORY_POINTS}"
            )));
        }
        (0..count).map(|i| self.propagate(start + Duration::nanoseconds(i * step_ns))).collect()
    }
}
