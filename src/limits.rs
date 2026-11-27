use std::io::{self, BufRead, Read};

use crate::error::MmCifError;

pub(crate) const INPUT_LIMIT: &str = "uncompressed input bytes";
pub(crate) const TEXT_LIMIT: &str = "text line or multiline CIF token bytes";
pub(crate) const DECODED_LIMIT: &str = "BinaryCIF cumulative decoded bytes";

pub(crate) struct LimitedReader<R> {
    reader: R,
    remaining: Option<usize>,
}

impl<R> LimitedReader<R> {
    pub(crate) fn new(reader: R, limit: Option<usize>) -> Self {
        Self {
            reader,
            remaining: limit,
        }
    }
}

impl<R: BufRead> Read for LimitedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let available = self.fill_buf()?;
        let len = buf.len().min(available.len());
        buf[..len].copy_from_slice(&available[..len]);
        self.consume(len);
        Ok(len)
    }
}

impl<R: BufRead> BufRead for LimitedReader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let available = self.reader.fill_buf()?;
        if self.remaining == Some(0) && !available.is_empty() {
            return Err(io::Error::other(InputLimit));
        }
        Ok(&available[..available.len().min(self.remaining.unwrap_or(usize::MAX))])
    }

    fn consume(&mut self, amount: usize) {
        if let Some(remaining) = &mut self.remaining {
            *remaining -= amount;
        }
        self.reader.consume(amount);
    }
}

#[derive(Debug)]
pub(crate) struct InputLimit;

impl std::fmt::Display for InputLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(INPUT_LIMIT)
    }
}

impl std::error::Error for InputLimit {}

pub(crate) fn check_input_size(len: usize, limit: Option<usize>) -> Result<(), MmCifError> {
    if limit.is_some_and(|limit| len > limit) {
        return Err(MmCifError::ResourceLimit(INPUT_LIMIT));
    }
    Ok(())
}

/// Append a physical line without allocating past the configured size.
pub(crate) fn read_text_line<R: BufRead>(
    reader: &mut R,
    line: &mut Vec<u8>,
    limit: Option<usize>,
) -> Result<usize, MmCifError> {
    let Some(limit) = limit else {
        return Ok(reader.read_until(b'\n', line)?);
    };
    let available = limit.saturating_sub(line.len());
    let mut limited = reader.take(
        u64::try_from(available)
            .unwrap_or(u64::MAX)
            .saturating_add(1),
    );
    let count = limited.read_until(b'\n', line)?;
    if line.len() > limit {
        return Err(MmCifError::ResourceLimit(TEXT_LIMIT));
    }
    Ok(count)
}

pub(crate) struct DecodeBudget(std::cell::Cell<Option<usize>>);

impl DecodeBudget {
    pub(crate) fn new(limit: Option<usize>) -> Self {
        Self(std::cell::Cell::new(limit))
    }

    pub(crate) fn charge<T>(&self, count: usize) -> Result<(), MmCifError> {
        if let Some(remaining) = self.0.get() {
            let next = count
                .checked_mul(size_of::<T>())
                .and_then(|bytes| remaining.checked_sub(bytes))
                .ok_or(MmCifError::ResourceLimit(DECODED_LIMIT))?;
            self.0.set(Some(next));
        }
        Ok(())
    }
}

pub(crate) fn check_count(
    count: usize,
    max: Option<usize>,
    stage: &'static str,
) -> Result<(), MmCifError> {
    if max.is_some_and(|max| count > max) {
        return Err(MmCifError::ResourceLimit(stage));
    }
    Ok(())
}

pub(crate) fn charge_one(
    remaining: &mut Option<usize>,
    stage: &'static str,
) -> Result<(), MmCifError> {
    if let Some(remaining) = remaining {
        *remaining = remaining
            .checked_sub(1)
            .ok_or(MmCifError::ResourceLimit(stage))?;
    }
    Ok(())
}
