use std::fmt;
use std::io;
use std::num::{ParseFloatError, ParseIntError};

/// Errors returned by the readers.
///
/// The enum is `#[non_exhaustive]`: new variants may be added in a minor
/// release, so downstream `match` expressions must include a `_` arm.
#[derive(Debug)]
#[non_exhaustive]
pub enum MmCifError {
    Io(io::Error),
    Parse(ParseError),
    MissingField(&'static str),
    InvalidChainId(String),
    InvalidModelCount(usize),
    InvalidProteinIr(&'static str),
    ModelNotFound(i32),
    UnsupportedFormat(String),
    UnsupportedEncoding(String),
    ResourceLimit(&'static str),
}

impl MmCifError {
    /// Builds a [`MmCifError::Parse`] without positional information.
    pub(crate) fn parse(message: impl Into<String>) -> Self {
        Self::Parse(ParseError {
            line: None,
            message: message.into(),
        })
    }

    /// Builds a [`MmCifError::Parse`] anchored to a 1-based input line.
    pub(crate) fn parse_at(line: u64, message: impl Into<String>) -> Self {
        Self::Parse(ParseError {
            line: Some(line),
            message: message.into(),
        })
    }

    /// 1-based line number the error was detected on, when known.
    pub fn line(&self) -> Option<u64> {
        match self {
            Self::Parse(err) => err.line,
            _ => None,
        }
    }
}

/// A parse failure, optionally anchored to a line of the input.
#[derive(Debug, Clone)]
pub struct ParseError {
    /// 1-based line number, when the reader tracks positions.
    pub line: Option<u64>,
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.line {
            Some(line) => write!(f, "line {line}: {}", self.message),
            None => f.write_str(&self.message),
        }
    }
}

/// A recoverable problem recorded while reading in lenient mode.
#[derive(Debug, Clone)]
pub struct Warning {
    /// 1-based line number, when the reader tracks positions.
    pub line: Option<u64>,
    pub message: String,
}

impl fmt::Display for Warning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.line {
            Some(line) => write!(f, "line {line}: {}", self.message),
            None => f.write_str(&self.message),
        }
    }
}

impl fmt::Display for MmCifError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(err) => write!(f, "io error: {err}"),
            Self::Parse(err) => write!(f, "parse error: {err}"),
            Self::MissingField(name) => write!(f, "missing required field: {name}"),
            Self::InvalidChainId(id) => write!(f, "invalid chain id: {id}"),
            Self::InvalidProteinIr(reason) => write!(f, "invalid ProteinIR: {reason}"),
            Self::ModelNotFound(number) => write!(f, "model {number} was not found"),
            Self::InvalidModelCount(count) => write!(f, "expected 1 model, got {count}"),
            Self::UnsupportedFormat(name) => write!(f, "unsupported format: {name}"),
            Self::UnsupportedEncoding(name) => write!(f, "unsupported encoding: {name}"),
            Self::ResourceLimit(name) => write!(f, "resource limit exceeded: {name}"),
        }
    }
}

impl std::error::Error for MmCifError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(err) => Some(err),
            _ => None,
        }
    }
}

impl From<io::Error> for MmCifError {
    fn from(err: io::Error) -> Self {
        if err
            .get_ref()
            .is_some_and(|error| error.is::<crate::limits::InputLimit>())
        {
            return Self::ResourceLimit(crate::limits::INPUT_LIMIT);
        }
        Self::Io(err)
    }
}

impl From<ParseIntError> for MmCifError {
    fn from(err: ParseIntError) -> Self {
        Self::parse(format!("invalid integer: {err}"))
    }
}

impl From<ParseFloatError> for MmCifError {
    fn from(err: ParseFloatError) -> Self {
        Self::parse(format!("invalid float: {err}"))
    }
}
