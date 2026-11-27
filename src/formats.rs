use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::bcif;
use crate::error::MmCifError;
use crate::limits::{LimitedReader, check_input_size};
use crate::model::Structure;
use crate::options::{ParsedStructure, ReadOptions};
use crate::parser;
use crate::pdb;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StructureFormat {
    Mmcif,
    Bcif,
    /// Legacy fixed-column PDB (`.pdb`, `.ent`).
    Pdb,
}

impl StructureFormat {
    /// Guesses the format from the leading bytes of a file.
    ///
    /// Content beats file name: a `.dat` holding BinaryCIF and a `.cif` holding
    /// PDB both read correctly, and a text parser is never pointed at a binary
    /// payload.
    pub fn sniff(bytes: &[u8]) -> Option<Self> {
        let head = &bytes[..bytes.len().min(1024)];
        if head.is_empty() {
            return None;
        }
        // msgpack containers: fixmap, map16, map32.
        if matches!(head[0], 0x80..=0x8f | 0xde | 0xdf) {
            return Some(Self::Bcif);
        }
        for line in head.split(|&b| b == b'\n') {
            let line = trim_start(line);
            if line.is_empty() || line[0] == b'#' {
                continue;
            }
            if starts_with_ci(line, b"data_") || line[0] == b'_' || starts_with_ci(line, b"loop_") {
                return Some(Self::Mmcif);
            }
            for tag in [
                b"HEADER".as_slice(),
                b"ATOM  ",
                b"HETATM",
                b"CRYST1",
                b"MODEL ",
                b"REMARK",
                b"TITLE ",
                b"EXPDTA",
                b"SEQRES",
            ] {
                if starts_with_ci(line, tag) {
                    return Some(Self::Pdb);
                }
            }
            break;
        }
        None
    }
}

/// Reads a structure, choosing the format from the leading bytes and using the
/// file name when the bytes are inconclusive. `.gz` inputs are
/// decompressed transparently.
pub fn read_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_structure_with_options(path, &ReadOptions::default())?.structure)
}

/// [`read_structure`] with explicit options, also returning everything the
/// reader had to work around.
pub fn read_structure_with_options<P: AsRef<Path>>(
    path: P,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    read_path(
        path.as_ref(),
        FormatChoice::Detect(format_from_extension(path.as_ref())),
        opts,
    )
}

pub fn read_structure_with_format<P: AsRef<Path>>(
    path: P,
    format: StructureFormat,
) -> Result<Structure, MmCifError> {
    Ok(read_path(
        path.as_ref(),
        FormatChoice::Explicit(format),
        &ReadOptions::default(),
    )?
    .structure)
}

pub fn read_mmcif_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_path(
        path.as_ref(),
        FormatChoice::Explicit(StructureFormat::Mmcif),
        &ReadOptions::default(),
    )?
    .structure)
}

pub fn read_bcif_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_path(
        path.as_ref(),
        FormatChoice::Explicit(StructureFormat::Bcif),
        &ReadOptions::default(),
    )?
    .structure)
}

pub fn read_pdb_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_path(
        path.as_ref(),
        FormatChoice::Explicit(StructureFormat::Pdb),
        &ReadOptions::default(),
    )?
    .structure)
}

/// Reads an in-memory buffer, sniffing the format (including gzip) from its
/// leading bytes. Use this for HTTP responses and object-store payloads instead
/// of writing a temporary file.
pub fn read_structure_from_bytes(
    bytes: &[u8],
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    let choice = FormatChoice::Detect(None);
    if is_gzip_magic(bytes) {
        return read_gzip(bytes, choice, opts);
    }
    read_bytes_as(bytes, choice.select(bytes)?, opts)
}

/// Reads a stream, detecting gzip and the structure format from its contents.
pub fn read_structure_from<R: BufRead>(
    reader: R,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    read_input(reader, FormatChoice::Detect(None), opts)
}

/// Reads an in-memory buffer with a known format. The buffer must not be gzip
/// compressed.
pub fn read_bytes_as(
    bytes: &[u8],
    format: StructureFormat,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    check_input_size(bytes.len(), opts.limits.max_input_bytes)?;
    match format {
        StructureFormat::Mmcif => parser::parse_mmcif(bytes, opts),
        StructureFormat::Pdb => pdb::parse_pdb(bytes, opts),
        StructureFormat::Bcif => bcif::parse_bcif(bytes, opts),
    }
}

/// Reads mmCIF text from any reader.
pub fn read_mmcif_from<R: BufRead>(
    reader: R,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    parser::parse_mmcif(
        LimitedReader::new(reader, opts.limits.max_input_bytes),
        opts,
    )
}

/// Reads legacy PDB text from any reader.
pub fn read_pdb_from<R: BufRead>(
    reader: R,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    pdb::parse_pdb(
        LimitedReader::new(reader, opts.limits.max_input_bytes),
        opts,
    )
}

/// Reads BinaryCIF from an in-memory buffer.
pub fn read_bcif_from_bytes(
    bytes: &[u8],
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    check_input_size(bytes.len(), opts.limits.max_input_bytes)?;
    bcif::parse_bcif(bytes, opts)
}

#[derive(Clone, Copy)]
enum FormatChoice {
    Explicit(StructureFormat),
    Detect(Option<StructureFormat>),
}

impl FormatChoice {
    fn select(self, bytes: &[u8]) -> Result<StructureFormat, MmCifError> {
        match self {
            Self::Explicit(format) => Ok(format),
            Self::Detect(extension) => {
                StructureFormat::sniff(bytes).or(extension).ok_or_else(|| {
                    MmCifError::UnsupportedFormat(
                        "unrecognized input; pass the format explicitly".into(),
                    )
                })
            }
        }
    }
}

fn read_path(
    path: &Path,
    choice: FormatChoice,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    let reader = BufReader::with_capacity(parser::READ_BUFFER_CAPACITY, File::open(path)?);
    read_input(reader, choice, opts)
}

fn read_input<R: BufRead>(
    mut reader: R,
    choice: FormatChoice,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    let mut magic = [0; 2];
    let count = read_full(&mut reader, &mut magic)?;
    let magic = &magic[..count];
    let reader = magic.chain(reader);
    if is_gzip_magic(magic) {
        read_gzip(reader, choice, opts)
    } else {
        read_payload(
            LimitedReader::new(reader, opts.limits.max_input_bytes),
            choice,
            opts,
        )
    }
}

#[cfg(feature = "gzip")]
fn read_gzip<R: BufRead>(
    reader: R,
    choice: FormatChoice,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    let decoder = flate2::bufread::MultiGzDecoder::new(reader);
    let reader = BufReader::with_capacity(parser::READ_BUFFER_CAPACITY, decoder);
    let mut reader = LimitedReader::new(reader, opts.limits.max_input_bytes);
    let parsed = read_payload(&mut reader, choice, opts)?;
    // Text parsing may stop after the selected block. Finish validating gzip trailers.
    io::copy(&mut reader, &mut io::sink())?;
    Ok(parsed)
}

#[cfg(not(feature = "gzip"))]
fn read_gzip<R: BufRead>(
    _reader: R,
    _choice: FormatChoice,
    _opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    Err(MmCifError::UnsupportedFormat(
        "gzip support not enabled (build with feature `gzip`)".into(),
    ))
}

fn read_payload<R: BufRead>(
    mut reader: R,
    choice: FormatChoice,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    if let FormatChoice::Explicit(format) = choice {
        return parse_reader(reader, format, opts);
    }

    let mut head = [0; 1024];
    let count = read_full(&mut reader, &mut head)?;
    let head = &head[..count];
    parse_reader(head.chain(reader), choice.select(head)?, opts)
}

fn parse_reader<R: BufRead>(
    mut reader: R,
    format: StructureFormat,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    match format {
        StructureFormat::Mmcif => parser::parse_mmcif(reader, opts),
        StructureFormat::Pdb => pdb::parse_pdb(reader, opts),
        StructureFormat::Bcif => {
            let mut bytes = Vec::new();
            reader.read_to_end(&mut bytes)?;
            bcif::parse_bcif(&bytes, opts)
        }
    }
}

fn is_gzip_magic(bytes: &[u8]) -> bool {
    bytes.starts_with(&[0x1f, 0x8b])
}

fn read_full<R: Read>(reader: &mut R, buf: &mut [u8]) -> Result<usize, MmCifError> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(err) if err.kind() == io::ErrorKind::Interrupted => continue,
            Err(err) => return Err(err.into()),
        }
    }
    Ok(filled)
}

fn format_from_extension(path: &Path) -> Option<StructureFormat> {
    let mut target = path.to_path_buf();
    if target
        .extension()
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
    {
        target = target.file_stem().map(Path::new)?.to_path_buf();
    }
    let ext = target.extension()?.to_string_lossy().to_ascii_lowercase();
    match ext.as_str() {
        "cif" | "mmcif" => Some(StructureFormat::Mmcif),
        "bcif" => Some(StructureFormat::Bcif),
        "pdb" | "ent" => Some(StructureFormat::Pdb),
        _ => None,
    }
}

#[inline]
fn trim_start(bytes: &[u8]) -> &[u8] {
    let mut i = 0;
    while i < bytes.len() && (bytes[i] == b' ' || bytes[i] == b'\t' || bytes[i] == b'\r') {
        i += 1;
    }
    &bytes[i..]
}

#[inline]
fn starts_with_ci(bytes: &[u8], prefix: &[u8]) -> bool {
    bytes.len() >= prefix.len() && bytes[..prefix.len()].eq_ignore_ascii_case(prefix)
}
