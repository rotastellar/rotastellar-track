use core::fmt;

/// Everything that can go wrong in this crate.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// The text is not a two-line element set: wrong number of lines, a bad checksum, a field that does not
    /// parse. The message says which line and where.
    Tle(String),
    /// The elements parsed, but SGP4 cannot be set up for them (for example a mean motion that gives no
    /// physical orbit).
    Elements(String),
    /// SGP4 has no state for the requested time, or the state it gives is inside the Earth (the satellite
    /// has decayed).
    Propagation(String),
    /// A time is too far from the element set's epoch to be represented.
    Time(String),
    /// An argument is out of range. The message names it.
    InvalidInput(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Tle(m) => write!(f, "not a valid two-line element set: {m}"),
            Error::Elements(m) => write!(f, "elements cannot be propagated: {m}"),
            Error::Propagation(m) => write!(f, "propagation failed: {m}"),
            Error::Time(m) => write!(f, "time out of range: {m}"),
            Error::InvalidInput(m) => write!(f, "invalid input: {m}"),
        }
    }
}

impl std::error::Error for Error {}
