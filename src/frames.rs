use chrono::{DateTime, Utc};

/// WGS 84 semi-major axis in kilometres.
pub(crate) const WGS84_A_KM: f64 = 6378.137;
/// WGS 84 flattening.
pub(crate) const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// Three components, in the frame and unit the field that holds it documents.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vector3 {
    /// x component
    pub x: f64,
    /// y component
    pub y: f64,
    /// z component
    pub z: f64,
}

impl Vector3 {
    /// Length of the vector.
    pub fn norm(&self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }
}

impl From<[f64; 3]> for Vector3 {
    fn from(a: [f64; 3]) -> Self {
        Vector3 { x: a[0], y: a[1], z: a[2] }
    }
}

/// A point given as latitude, longitude and height above the WGS 84 ellipsoid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geodetic {
    /// Geodetic latitude in degrees, north positive, -90 to 90.
    pub latitude_deg: f64,
    /// Longitude in degrees, east positive, -180 to 180.
    pub longitude_deg: f64,
    /// Height above the ellipsoid in kilometres.
    pub altitude_km: f64,
}

/// Greenwich mean sidereal time (IAU 1982) in radians, 0 to 2π.
///
/// The formula wants UT1 and gets UTC. The two are kept within 0.9 s of each other, which is at most about
/// 420 m along the equator on the ground. Polar motion (about 10 m) is ignored too. Both are stated in the
/// README; anything that needs better must bring Earth orientation data.
pub(crate) fn gmst_rad(at: DateTime<Utc>) -> f64 {
    sgp4::iau_epoch_to_sidereal_time(sgp4::julian_years_since_j2000(&at.naive_utc()))
}

/// Rotate a TEME position into the Earth-fixed frame (x through the Greenwich meridian).
pub(crate) fn teme_to_ecef(p: Vector3, at: DateTime<Utc>) -> Vector3 {
    let (s, c) = gmst_rad(at).sin_cos();
    Vector3 { x: c * p.x + s * p.y, y: -s * p.x + c * p.y, z: p.z }
}

/// Earth-fixed position to latitude, longitude and height on the WGS 84 ellipsoid.
pub(crate) fn ecef_to_geodetic(p: Vector3) -> Geodetic {
    let e2 = WGS84_F * (2.0 - WGS84_F);
    let rho = p.x.hypot(p.y);
    let longitude_deg = p.y.atan2(p.x).to_degrees();
    // On the polar axis the longitude is arbitrary (atan2(0, 0) gives 0) and the iteration below would divide
    // by cos(90°).
    if rho < 1e-9 {
        let b = WGS84_A_KM * (1.0 - WGS84_F);
        return Geodetic { latitude_deg: 90.0_f64.copysign(p.z), longitude_deg, altitude_km: p.z.abs() - b };
    }
    let mut lat = p.z.atan2(rho * (1.0 - e2));
    let mut n = WGS84_A_KM;
    for _ in 0..20 {
        let sin_lat = lat.sin();
        n = WGS84_A_KM / (1.0 - e2 * sin_lat * sin_lat).sqrt();
        let next = (p.z + e2 * n * sin_lat).atan2(rho);
        let done = (next - lat).abs() < 1e-14;
        lat = next;
        if done {
            break;
        }
    }
    // rho / cos(lat) loses precision near the poles; z / sin(lat) loses it near the equator.
    let altitude_km = if lat.abs() < core::f64::consts::FRAC_PI_4 {
        rho / lat.cos() - n
    } else {
        p.z / lat.sin() - n * (1.0 - e2)
    };
    Geodetic { latitude_deg: lat.to_degrees(), longitude_deg, altitude_km }
}

/// Latitude, longitude and height on the WGS 84 ellipsoid to an Earth-fixed position in kilometres.
pub(crate) fn geodetic_to_ecef(latitude_deg: f64, longitude_deg: f64, altitude_km: f64) -> Vector3 {
    let e2 = WGS84_F * (2.0 - WGS84_F);
    let (sin_lat, cos_lat) = latitude_deg.to_radians().sin_cos();
    let (sin_lon, cos_lon) = longitude_deg.to_radians().sin_cos();
    let n = WGS84_A_KM / (1.0 - e2 * sin_lat * sin_lat).sqrt();
    Vector3 {
        x: (n + altitude_km) * cos_lat * cos_lon,
        y: (n + altitude_km) * cos_lat * sin_lon,
        z: (n * (1.0 - e2) + altitude_km) * sin_lat,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn geodetic_round_trip() {
        for &(lat, lon, alt) in &[
            (0.0, 0.0, 0.0),
            (28.5729, -80.6490, 0.003),
            (-33.9, 151.2, 420.0),
            (78.23, 15.39, 0.45),
            (-89.999, 179.9, 35786.0),
            (45.0, -179.5, 20200.0),
        ] {
            let g = ecef_to_geodetic(geodetic_to_ecef(lat, lon, alt));
            assert!((g.latitude_deg - lat).abs() < 1e-9, "lat {lat}: {g:?}");
            assert!((g.longitude_deg - lon).abs() < 1e-9, "lon {lon}: {g:?}");
            assert!((g.altitude_km - alt).abs() < 1e-6, "alt {alt}: {g:?}");
        }
    }

    #[test]
    fn the_poles() {
        let b = WGS84_A_KM * (1.0 - WGS84_F);
        let north = ecef_to_geodetic(Vector3 { x: 0.0, y: 0.0, z: b + 500.0 });
        assert_eq!(north.latitude_deg, 90.0);
        assert!((north.altitude_km - 500.0).abs() < 1e-9);
        let south = ecef_to_geodetic(Vector3 { x: 0.0, y: 0.0, z: -(b + 1.0) });
        assert_eq!(south.latitude_deg, -90.0);
        assert!((south.altitude_km - 1.0).abs() < 1e-9);
    }

    #[test]
    fn equatorial_radius() {
        let p = geodetic_to_ecef(0.0, 90.0, 0.0);
        assert!(p.x.abs() < 1e-9 && (p.y - WGS84_A_KM).abs() < 1e-9 && p.z.abs() < 1e-12);
    }
}
