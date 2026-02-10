use std::fmt;
use std::io;

#[derive(Debug)]
pub enum MmCifError {
    Io(io::Error),
    Parse(String),
    MissingField(&'static str),
    InvalidChainId(String),
    InvalidModelCount(usize),
    UnsupportedFormat(String),
    UnsupportedEncoding(String),
}

impl fmt::Display for MmCifError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(err) => write!(f, "io error: {err}"),
            Self::Parse(msg) => write!(f, "parse error: {msg}"),
            Self::MissingField(name) => write!(f, "missing required field: {name}"),
            Self::InvalidChainId(id) => write!(f, "invalid chain id: {id}"),
            Self::InvalidModelCount(count) => write!(f, "expected 1 model, got {count}"),
            Self::UnsupportedFormat(name) => write!(f, "unsupported format: {name}"),
            Self::UnsupportedEncoding(name) => write!(f, "unsupported encoding: {name}"),
        }
    }
}

impl std::error::Error for MmCifError {}

impl From<io::Error> for MmCifError {
    fn from(err: io::Error) -> Self {
        Self::Io(err)
    }
}
