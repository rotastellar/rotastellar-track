# Changelog

## 0.2.0 (2026-12-30)

The first version that works.

- `Tle`: parse and validate two-line element sets, one at a time or a whole file.
- `Propagator`: SGP4 / SDP4 position and velocity at an instant, and `trajectory` at a fixed step.
- `State::to_geodetic` and `State::to_ecef`.
- `Observer::look_angles`: azimuth, elevation and range.
- `Propagator::find_passes`: passes over an observer above a minimum elevation.
- An error, not a position, for a satellite the model places inside the Earth.
- Reference tests against the `sgp4` Python package and Skyfield; the README has the measured differences.

## 0.1.1, 0.1.0, 0.0.1

Placeholders. Their one function, `propagate()`, was `unimplemented!`. Withdrawn (yanked) with the release of
0.2.0.
