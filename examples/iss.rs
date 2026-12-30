//! Where the ISS was at the epoch of one element set, and its passes over Kennedy Space Center that day.
//!
//!     cargo run --example iss

use rotastellar_track::{chrono::Duration, Observer, Propagator, Tle};

fn main() -> Result<(), rotastellar_track::Error> {
    let tle = Tle::parse(&[
        "ISS (ZARYA)",
        "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
        "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
    ])?;
    let propagator = Propagator::new(&tle)?;
    let start = tle.epoch();

    let state = propagator.propagate(start)?;
    let below = state.to_geodetic();
    println!("{} (catalogue number {})", tle.name().unwrap_or("unnamed"), tle.norad_id());
    println!("  at {start}");
    println!(
        "  over {:.3}°, {:.3}°, {:.1} km up, moving at {:.3} km/s",
        below.latitude_deg,
        below.longitude_deg,
        below.altitude_km,
        state.speed_km_s()
    );

    let kennedy = Observer::new(28.5729, -80.6490, 0.003)?;
    println!("passes over Kennedy Space Center in the next 24 hours, 10° or higher:");
    for pass in propagator.find_passes(&kennedy, start, start + Duration::hours(24), 10.0)? {
        println!(
            "  {}  for {:>3.0} s  up to {:>4.1}°  from {:>3.0}° to {:>3.0}°",
            pass.aos.format("%Y-%m-%d %H:%M:%S"),
            pass.duration_seconds(),
            pass.max_elevation_deg,
            pass.aos_azimuth_deg,
            pass.los_azimuth_deg
        );
    }
    Ok(())
}
