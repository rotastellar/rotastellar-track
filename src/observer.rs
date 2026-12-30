use crate::frames::{geodetic_to_ecef, teme_to_ecef, Vector3};
use crate::propagator::State;
use crate::{Error, Result};

/// A fixed place on (or above) the Earth to look from: a ground station, a telescope, a city.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Observer {
    latitude_deg: f64,
    longitude_deg: f64,
    altitude_km: f64,
    ecef: Vector3,
}

/// Where a satellite is in an observer's sky.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LookAngles {
    /// Compass bearing in degrees: 0 north, 90 east, 0 to 360.
    pub azimuth_deg: f64,
    /// Angle above the horizon in degrees. Negative means below it. Geometric: no atmospheric refraction.
    pub elevation_deg: f64,
    /// Straight-line distance in kilometres.
    pub range_km: f64,
}

impl Observer {
    /// An observer at a geodetic latitude (degrees, north positive, -90 to 90), a longitude (degrees, east
    /// positive, -180 to 360) and a height above the WGS 84 ellipsoid in kilometres.
    ///
    /// ```
    /// use rotastellar_track::Observer;
    /// let kennedy = Observer::new(28.5729, -80.6490, 0.003)?;
    /// assert_eq!(kennedy.latitude_deg(), 28.5729);
    /// # Ok::<(), rotastellar_track::Error>(())
    /// ```
    pub fn new(latitude_deg: f64, longitude_deg: f64, altitude_km: f64) -> Result<Observer> {
        if !(latitude_deg.is_finite() && (-90.0..=90.0).contains(&latitude_deg)) {
            return Err(Error::InvalidInput(format!(
                "latitude {latitude_deg} is not between -90 and 90 degrees"
            )));
        }
        if !(longitude_deg.is_finite() && (-180.0..=360.0).contains(&longitude_deg)) {
            return Err(Error::InvalidInput(format!(
                "longitude {longitude_deg} is not between -180 and 360 degrees"
            )));
        }
        if !altitude_km.is_finite() {
            return Err(Error::InvalidInput(format!("altitude {altitude_km} is not a number")));
        }
        Ok(Observer {
            latitude_deg,
            longitude_deg,
            altitude_km,
            ecef: geodetic_to_ecef(latitude_deg, longitude_deg, altitude_km),
        })
    }

    /// Latitude in degrees, as given.
    pub fn latitude_deg(&self) -> f64 {
        self.latitude_deg
    }

    /// Longitude in degrees, as given.
    pub fn longitude_deg(&self) -> f64 {
        self.longitude_deg
    }

    /// Height above the ellipsoid in kilometres, as given.
    pub fn altitude_km(&self) -> f64 {
        self.altitude_km
    }

    /// Azimuth, elevation and range of a satellite state as seen from here.
    pub fn look_angles(&self, state: &State) -> LookAngles {
        let sat = teme_to_ecef(state.position, state.time);
        let (dx, dy, dz) = (sat.x - self.ecef.x, sat.y - self.ecef.y, sat.z - self.ecef.z);
        let (sin_lat, cos_lat) = self.latitude_deg.to_radians().sin_cos();
        let (sin_lon, cos_lon) = self.longitude_deg.to_radians().sin_cos();
        // East, north, up at the observer (up = the ellipsoid normal).
        let east = -sin_lon * dx + cos_lon * dy;
        let north = -sin_lat * cos_lon * dx - sin_lat * sin_lon * dy + cos_lat * dz;
        let up = cos_lat * cos_lon * dx + cos_lat * sin_lon * dy + sin_lat * dz;
        let range_km = (dx * dx + dy * dy + dz * dz).sqrt();
        LookAngles {
            azimuth_deg: east.atan2(north).to_degrees().rem_euclid(360.0),
            elevation_deg: (up / range_km).clamp(-1.0, 1.0).asin().to_degrees(),
            range_km,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_values_off_the_globe() {
        assert!(Observer::new(90.1, 0.0, 0.0).is_err());
        assert!(Observer::new(0.0, 361.0, 0.0).is_err());
        assert!(Observer::new(f64::NAN, 0.0, 0.0).is_err());
        assert!(Observer::new(0.0, 0.0, f64::INFINITY).is_err());
        assert!(Observer::new(-90.0, 360.0, 0.0).is_ok());
    }
}
