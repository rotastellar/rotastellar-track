use crate::{Error, Result};
use chrono::{DateTime, Utc};

/// A parsed two-line element set (TLE), with or without a name line.
///
/// Parsing checks the length of both lines, their checksums, and that every field reads as the kind of value
/// it should be. It does not judge whether the values describe a sensible orbit; an orbit that SGP4 places
/// inside the Earth is reported when it is propagated. Catalogue numbers in the Alpha-5 form (a letter in
/// the first position, used above 99999) are accepted.
#[derive(Debug, Clone)]
pub struct Tle {
    elements: sgp4::Elements,
}

impl Tle {
    /// Parse two lines (line 1, line 2) or three (name, line 1, line 2).
    ///
    /// ```
    /// use rotastellar_track::Tle;
    ///
    /// let tle = Tle::parse(&[
    ///     "ISS (ZARYA)",
    ///     "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992",
    ///     "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008",
    /// ])?;
    /// assert_eq!(tle.norad_id(), 25544);
    /// assert_eq!(tle.name(), Some("ISS (ZARYA)"));
    /// # Ok::<(), rotastellar_track::Error>(())
    /// ```
    pub fn parse(lines: &[&str]) -> Result<Tle> {
        match lines {
            [line1, line2] => Tle::from_lines(None, line1, line2),
            [name, line1, line2] => Tle::from_lines(Some(name), line1, line2),
            _ => Err(Error::Tle(format!("expected 2 or 3 lines, got {}", lines.len()))),
        }
    }

    /// Parse line 1 and line 2, with an optional name.
    ///
    /// Whitespace around each line (including a carriage return) and a byte-order mark are ignored. A name
    /// written in the three-line convention as `0 NAME` loses the leading `0 `.
    pub fn from_lines(name: Option<&str>, line1: &str, line2: &str) -> Result<Tle> {
        let (line1, line2) = (clean(line1), clean(line2));
        for (n, line) in [(1, line1), (2, line2)] {
            // The `sgp4` crate reads the checksum as `byte - b'0'`, which overflows (a panic in a debug
            // build) for a character below '0'. Refuse anything but a digit there before it gets that far.
            if line.len() == 69 && !line.as_bytes()[68].is_ascii_digit() {
                return Err(Error::Tle(format!("line {n}: the checksum in column 69 is not a digit")));
            }
        }
        let name = name
            .map(clean)
            .map(|n| n.strip_prefix("0 ").unwrap_or(n).trim())
            .filter(|n| !n.is_empty())
            .map(String::from);
        let elements = sgp4::Elements::from_tle(name, line1.as_bytes(), line2.as_bytes())
            .map_err(|e| Error::Tle(e.to_string()))?;
        Ok(Tle { elements })
    }

    /// Parse a text that holds many element sets, such as a catalogue file. Each set is two lines, or three
    /// with a name line first; the two forms may be mixed. Blank lines and lines that start with `#` are
    /// skipped.
    pub fn parse_many(text: &str) -> Result<Vec<Tle>> {
        let lines: Vec<&str> =
            text.lines().map(clean).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
        let mut out = Vec::new();
        let mut i = 0;
        while i < lines.len() {
            let named = !is_line1(lines[i]);
            let need = if named { 3 } else { 2 };
            if i + need > lines.len() {
                return Err(Error::Tle(format!(
                    "the element set that starts with {:?} is incomplete",
                    lines[i]
                )));
            }
            let tle = if named {
                Tle::from_lines(Some(lines[i]), lines[i + 1], lines[i + 2])
            } else {
                Tle::from_lines(None, lines[i], lines[i + 1])
            };
            out.push(tle.map_err(|e| match e {
                Error::Tle(m) => Error::Tle(format!("element set that starts with {:?}: {m}", lines[i])),
                other => other,
            })?);
            i += need;
        }
        Ok(out)
    }

    /// The name from the name line, if there was one.
    pub fn name(&self) -> Option<&str> {
        self.elements.object_name.as_deref()
    }

    /// Catalogue number (NORAD id).
    pub fn norad_id(&self) -> u64 {
        self.elements.norad_id
    }

    /// International designator in its full form, for example `1998-067A` (launch year, launch number, piece).
    pub fn international_designator(&self) -> Option<&str> {
        self.elements.international_designator.as_deref()
    }

    /// The instant the elements describe.
    pub fn epoch(&self) -> DateTime<Utc> {
        DateTime::from_naive_utc_and_offset(self.elements.datetime, Utc)
    }

    /// Inclination in degrees.
    pub fn inclination_deg(&self) -> f64 {
        self.elements.inclination
    }

    /// Right ascension of the ascending node in degrees.
    pub fn raan_deg(&self) -> f64 {
        self.elements.right_ascension
    }

    /// Eccentricity.
    pub fn eccentricity(&self) -> f64 {
        self.elements.eccentricity
    }

    /// Argument of perigee in degrees.
    pub fn argument_of_perigee_deg(&self) -> f64 {
        self.elements.argument_of_perigee
    }

    /// Mean anomaly in degrees.
    pub fn mean_anomaly_deg(&self) -> f64 {
        self.elements.mean_anomaly
    }

    /// Mean motion in revolutions per day.
    pub fn mean_motion_rev_per_day(&self) -> f64 {
        self.elements.mean_motion
    }

    /// Orbital period in minutes, from the mean motion.
    pub fn period_minutes(&self) -> f64 {
        1440.0 / self.elements.mean_motion
    }

    /// The B* drag term, in inverse Earth radii.
    pub fn bstar(&self) -> f64 {
        self.elements.drag_term
    }

    /// Revolution number at epoch.
    pub fn revolution_number(&self) -> u64 {
        self.elements.revolution_number
    }

    /// The underlying elements, for use with the `sgp4` crate directly.
    pub fn elements(&self) -> &sgp4::Elements {
        &self.elements
    }
}

/// A line without the whitespace around it and without a byte-order mark (some editors put one at the top of
/// a file, where it would become part of the first line).
fn clean(line: &str) -> &str {
    line.trim().trim_start_matches('\u{feff}').trim()
}

fn is_line1(line: &str) -> bool {
    line.len() == 69 && line.starts_with("1 ")
}

#[cfg(test)]
mod tests {
    use super::*;

    const L1: &str = "1 25544U 98067A   20194.88612269 -.00002218  00000-0 -31515-4 0  9992";
    const L2: &str = "2 25544  51.6461 221.2784 0001413  89.1723 280.4612 15.49507896236008";

    #[test]
    fn two_and_three_lines() {
        let two = Tle::parse(&[L1, L2]).unwrap();
        assert_eq!(two.name(), None);
        let three = Tle::parse(&["0 ISS (ZARYA)  ", L1, L2]).unwrap();
        assert_eq!(three.name(), Some("ISS (ZARYA)"));
        assert_eq!(three.norad_id(), 25544);
        assert_eq!(three.international_designator(), Some("1998-067A"));
        assert!((three.inclination_deg() - 51.6461).abs() < 1e-12);
        assert!((three.period_minutes() - 1440.0 / 15.49507896).abs() < 1e-9);
        // day 194.88612269 of 2020 is 12 July, 21:16 UTC
        assert_eq!(three.epoch().format("%Y-%m-%d %H:%M").to_string(), "2020-07-12 21:16");
    }

    #[test]
    fn wrong_line_count_and_bad_checksum_are_errors() {
        assert!(matches!(Tle::parse(&[L1]), Err(Error::Tle(_))));
        assert!(matches!(Tle::parse(&[]), Err(Error::Tle(_))));
        let bad = L1.replace("9992", "9993");
        let err = Tle::parse(&[&bad, L2]).unwrap_err();
        assert!(err.to_string().contains("checksum"), "{err}");
    }

    #[test]
    fn carriage_returns_are_ignored() {
        let l1 = format!("{L1}\r");
        let l2 = format!("{L2}\r");
        assert!(Tle::parse(&[&l1, &l2]).is_ok());
    }

    #[test]
    fn a_checksum_that_is_not_a_digit_is_an_error_not_a_panic() {
        // every printable character that is not a digit, in column 69 of either line
        for c in (b'!'..=b'~').filter(|c| !c.is_ascii_digit()).map(char::from) {
            let bad1 = format!("{}{c}", &L1[..68]);
            let bad2 = format!("{}{c}", &L2[..68]);
            assert!(matches!(Tle::parse(&[&bad1, L2]), Err(Error::Tle(_))), "line 1 ending in {c:?}");
            assert!(matches!(Tle::parse(&[L1, &bad2]), Err(Error::Tle(_))), "line 2 ending in {c:?}");
        }
    }

    #[test]
    fn catalogue_text_as_it_is_found() {
        // a byte-order mark, comments, indented lines, a `0 NAME` line, and Windows line ends
        let text =
            format!("\u{feff}# stations\r\n0 ISS (ZARYA)\r\n  {L1}\r\n  {L2}\r\n\r\n# another\n{L1}\n{L2}\n");
        let all = Tle::parse_many(&text).unwrap();
        assert_eq!(all.len(), 2);
        assert_eq!(all[0].name(), Some("ISS (ZARYA)"));
        assert_eq!(all[1].name(), None);
        assert_eq!(Tle::parse_many(&format!("\u{feff}{L1}\n{L2}\n")).unwrap().len(), 1);
        assert_eq!(Tle::parse(&["\u{feff}ISS (ZARYA)", L1, L2]).unwrap().name(), Some("ISS (ZARYA)"));
        // a name line followed by a truncated set says which set
        let err = Tle::parse_many(&format!("ORPHAN\n{L1}\n")).unwrap_err().to_string();
        assert!(err.contains("ORPHAN") && err.contains("incomplete"), "{err}");
    }

    #[test]
    fn alpha_5_catalogue_numbers() {
        // the same set renumbered A0001 (= 100001), both checksums recomputed
        let renumber = |line: &str| {
            let body = format!("{}A0001{}", &line[..2], &line[7..68]);
            let sum: u32 = body
                .bytes()
                .map(|b| if b.is_ascii_digit() { (b - b'0') as u32 } else { (b == b'-') as u32 })
                .sum();
            format!("{body}{}", sum % 10)
        };
        let tle = Tle::parse(&[&renumber(L1), &renumber(L2)]).unwrap();
        assert_eq!(tle.norad_id(), 100_001);
    }

    #[test]
    fn a_very_old_set_with_blank_columns_is_refused() {
        // 11801 from the SGP4 verification set: no international designator, ephemeris type or element
        // number. The README lists this as a limit; this test is the evidence for that sentence.
        let old = Tle::parse(&[
            "1 11801U          80230.29629788  .01431103  00000-0  14311-1      13",
            "2 11801  46.7916 230.4354 7318036  47.4722  10.4117  2.28537848    13",
        ]);
        assert!(matches!(old, Err(Error::Tle(_))), "{old:?}");
    }

    #[test]
    fn many_sets_mixed_forms() {
        let text = format!("ISS (ZARYA)\n{L1}\n{L2}\n\n{L1}\r\n{L2}\r\n");
        let all = Tle::parse_many(&text).unwrap();
        assert_eq!(all.len(), 2);
        assert_eq!(all[0].name(), Some("ISS (ZARYA)"));
        assert_eq!(all[1].name(), None);
        let err = Tle::parse_many(&format!("{L1}\n")).unwrap_err();
        assert!(err.to_string().contains("incomplete"), "{err}");
    }
}
