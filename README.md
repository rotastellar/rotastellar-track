# rotastellar-track

Satellite tracking from two-line element sets, in Rust.

- Parse and validate a two-line element set (TLE), with or without a name line.
- Propagate it with SGP4 / SDP4 to a position and velocity at any instant.
- Convert a position to the point on the ground below the satellite.
- Compute azimuth, elevation and range from a place on the ground.
- List the passes over that place in a time window.

The orbit model is the [`sgp4`](https://crates.io/crates/sgp4) crate, a Rust port of Vallado's reference
implementation. This crate is the layer on top of it: the parsing front end, the frame conversions and the
pass search.

## Install

```toml
[dependencies]
rotastellar-track = "0.2"
```

Versions before 0.2.0 were placeholders with no working function and have been withdrawn.

## Use

```rust
use rotastellar_track::{chrono::Duration, Observer, Propagator, Tle};

fn main() -> Result<(), rotastellar_track::Error> {
    let tle = Tle::parse(&[
        "ISS (ZARYA)",
        "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
        "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
    ])?;
    let propagator = Propagator::new(&tle)?;

    // Position and velocity (TEME frame, km and km/s) at an instant.
    let state = propagator.propagate(tle.epoch() + Duration::minutes(90))?;
    println!("{:.1} km/s", state.speed_km_s());

    // The point on the ground below it.
    let below = state.to_geodetic();
    println!("{:.3}°, {:.3}°, {:.1} km up", below.latitude_deg, below.longitude_deg, below.altitude_km);

    // Where to look from Kennedy Space Center.
    let kennedy = Observer::new(28.5729, -80.6490, 0.003)?;
    let look = kennedy.look_angles(&state);
    println!("azimuth {:.1}°, elevation {:.1}°, {:.0} km away", look.azimuth_deg, look.elevation_deg, look.range_km);

    // Passes in the next 24 hours that climb to 10° or more.
    let start = tle.epoch();
    for pass in propagator.find_passes(&kennedy, start, start + Duration::hours(24), 10.0)? {
        println!("{} to {}, up to {:.0}°", pass.aos, pass.los, pass.max_elevation_deg);
    }
    Ok(())
}
```

`cargo run --example iss` runs a version of this. `Tle::parse_many` reads a whole catalogue file.
`Propagator::trajectory` returns states at a fixed step. `chrono` and `sgp4` are re-exported, so their types
need no second dependency.

## How it was checked

`tests/reference.rs` compares the crate with two sources that are neither this crate nor the Rust `sgp4`
crate: the `sgp4` Python package (Vallado's C++ reference code) and Skyfield. `tools/make_reference.py`
regenerates the reference values. The largest differences measured, with sgp4 (Python) 2.25 and Skyfield 1.54:

| What | Compared with | Cases | Largest difference |
|---|---|---|---|
| Position and velocity (TEME) | `sgp4` Python package | 45 states, 5 element sets, up to 7 days from epoch | 0.4 mm, 0.08 µm/s |
| Parsed elements | `sgp4` Python package | 5 element sets | none beyond 1 part in 10⁹ |
| Earth-fixed position, ground point | Skyfield, UT1 = UTC | 35 points, 5 element sets | 0.13 mm Earth-fixed; 2.0 mm on the ground; 0.03 mm in height |
| Azimuth, elevation, range | Skyfield, UT1 = UTC | 54 sightings from 3 places | 1 × 10⁻⁹ degrees; 0.10 mm |
| Passes | Skyfield's altitude, UT1 = UTC | 48 passes in 6 cases | under 1 µs at rise and set; 3.2 ms at the highest point; 1 × 10⁻⁸ degrees in its height |

Notes on that table:

- **UT1 = UTC.** This crate takes UTC for UT1 (see Limits). Skyfield was told to do the same for these rows,
  so that everything else has to agree: the frame rotation, the ellipsoid, the observer, the pass search.
  What the simplification itself costs is measured separately, below.
- **Passes are not compared with Skyfield's event finder**, whose rise and set times are up to 0.2 s from
  where its own altitude crosses the threshold. The reference samples Skyfield's altitude every 2 s and
  refines each crossing and each highest point by root-finding on that altitude.
- **The six pass cases** are the ISS over Kennedy Space Center, Singapore and Sydney at thresholds from 0 to
  60 degrees (the shortest pass lasts 25.8 s), a Molniya satellite whose single eleven-hour pass has two high
  points, and a GPS satellite.
- **The five element sets** are an ISS set from July 2020 and four from the SGP4 verification set that ships
  with Vallado's code: an eccentric low orbit, a GPS satellite, a Molniya orbit and a low-inclination, highly
  eccentric one. The last three exercise the deep-space part of the model.

Two more tests check the pass search against itself rather than against a reference:

- Each of the 48 passes is searched for in 100 windows that leave between 1 s and an hour on either side of
  it (4,800 windows). The pass is found in every one.
- In 200 windows with observers, thresholds and lengths drawn from a fixed sequence, every stretch that a
  half-second scan finds above the threshold (48 of them) is reported by the search.

## Limits

- **UTC is used as UT1, and polar motion is ignored**, when a position is turned into a place on the ground.
  UT1 and UTC are kept within 0.9 s of each other, which is at most about 420 m along the equator. Measured
  against Skyfield with its real UT1, on dates when the two differed by about 0.2 s (July 2020 and June
  2006): 105 m on the ground; in the six pass cases, up to 0.2 s at rise and set and 0.012 degrees in a
  pass's highest elevation. The 0.2 s is the GPS satellite, which crosses a threshold slowly; for the ISS
  it is under 0.1 s. A program that needs better needs Earth orientation data, which this crate does not
  load.
- **Elevation is geometric.** There is no atmospheric refraction, which lifts objects near the horizon by
  about half a degree.
- **An element set is a fit that is valid near its epoch.** A set a week old can be kilometres off, and one
  for a satellite about to re-enter is useless within days. The propagator returns an error when SGP4 has no
  answer, or when its answer is inside the Earth. It cannot tell you that an answer is stale.
- **Parsing checks form, not sense.** Line length, checksums and field types are checked. Whether the values
  describe a real orbit is not, until you propagate. A few very old element sets that leave columns blank
  (the ephemeris type, for example) are refused.
- **It does not fetch element sets.** Get them from a catalogue such as CelesTrak or Space-Track.
- **The pass search samples the elevation every 30 seconds** and looks between samples for passes shorter
  than that. It assumes the elevation does not have two separate high points within one minute. A window may
  be at most 366 days long, and a search whose window includes an instant the satellite cannot be propagated
  to is an error as a whole.
- Positions and velocities are in the TEME frame, the frame SGP4 produces. `State::to_ecef` gives the
  Earth-fixed position; there is no conversion to J2000 / GCRS.

## Licence

MIT. Copyright (c) 2026 Rota, Inc.

Rotastellar builds software for computing in orbit: <https://rotastellar.com>
