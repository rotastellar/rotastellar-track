//! Satellite tracking from two-line element sets.
//!
//! - [`Tle`] parses and validates a two-line element set (with or without a name line).
//! - [`Propagator`] runs SGP4 / SDP4 on it and gives a [`State`]: position and velocity at an instant.
//! - A [`State`] converts to the point on the ground below the satellite ([`Geodetic`]).
//! - An [`Observer`] turns a state into [`LookAngles`] (azimuth, elevation, range), and
//!   [`Propagator::find_passes`] lists the [`Pass`]es over that observer.
//!
//! The orbit model is the [`sgp4`](https://crates.io/crates/sgp4) crate, a port of Vallado's reference
//! implementation. This crate adds the parsing front end, the frame conversions and the pass search. Its
//! tests compare positions, ground points, look angles and passes with independent reference values (the
//! README has the measured differences).
//!
//! ```
//! use rotastellar_track::{chrono::Duration, Observer, Propagator, Tle};
//!
//! let tle = Tle::parse(&[
//!     "ISS (ZARYA)",
//!     "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
//!     "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
//! ])?;
//! let propagator = Propagator::new(&tle)?;
//!
//! // where is it, 90 minutes after the elements' epoch?
//! let state = propagator.propagate(tle.epoch() + Duration::minutes(90))?;
//! let below = state.to_geodetic();
//! println!("{:.2}°, {:.2}°, {:.0} km up", below.latitude_deg, below.longitude_deg, below.altitude_km);
//!
//! // when does it next pass over Kennedy Space Center, at least 10° above the horizon?
//! let kennedy = Observer::new(28.5729, -80.6490, 0.003)?;
//! let start = tle.epoch();
//! for pass in propagator.find_passes(&kennedy, start, start + Duration::hours(24), 10.0)? {
//!     println!("{} to {}, up to {:.0}°", pass.aos, pass.los, pass.max_elevation_deg);
//! }
//! # Ok::<(), rotastellar_track::Error>(())
//! ```
//!
//! # What this crate does not do
//!
//! - It does not fetch element sets. Get them from a catalogue such as CelesTrak or Space-Track.
//! - It treats UTC as UT1 and ignores polar motion when it turns a position into a place on the ground.
//!   That costs at most a few hundred metres on the ground, far less than the error of an element set a day
//!   or two old.
//! - Elevation is geometric: there is no atmospheric refraction.
//! - An element set is a fit, valid near its epoch. Positions a week away from it can be kilometres off,
//!   and no propagator can fix that.

#![warn(missing_docs)]
#![forbid(unsafe_code)]

mod error;
mod frames;
mod observer;
mod passes;
mod propagator;
mod tle;

pub use chrono;
pub use error::Error;
pub use frames::{Geodetic, Vector3};
pub use observer::{LookAngles, Observer};
pub use passes::Pass;
pub use propagator::{Propagator, State};
pub use sgp4;
pub use tle::Tle;

/// The result type of this crate.
pub type Result<T> = core::result::Result<T, Error>;

// The README's example is compiled and run as a test, so it cannot drift from the code.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
