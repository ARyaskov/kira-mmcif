use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use crate::bcif;
use crate::error::MmCifError;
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

/// Reads a structure, choosing the format from the file name and, when that is
/// inconclusive, from the file's own leading bytes. `.gz` inputs are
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
    let path = path.as_ref();
    let format = match detect_format(path)? {
        Some(format) => format,
        None => {
            return Err(MmCifError::UnsupportedFormat(format!(
                "cannot tell what {} is; pass the format explicitly",
                path.display()
            )));
        }
    };
    read_path(path, format, opts)
}

pub fn read_structure_with_format<P: AsRef<Path>>(
    path: P,
    format: StructureFormat,
) -> Result<Structure, MmCifError> {
    Ok(read_path(path.as_ref(), format, &ReadOptions::default())?.structure)
}

pub fn read_mmcif_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_path(
        path.as_ref(),
        StructureFormat::Mmcif,
        &ReadOptions::default(),
    )?
    .structure)
}

pub fn read_bcif_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_path(
        path.as_ref(),
        StructureFormat::Bcif,
        &ReadOptions::default(),
    )?
    .structure)
}

pub fn read_pdb_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    Ok(read_path(path.as_ref(), StructureFormat::Pdb, &ReadOptions::default())?.structure)
}

/// Reads an in-memory buffer, sniffing the format (including gzip) from its
/// leading bytes. Use this for HTTP responses and object-store payloads instead
/// of writing a temporary file.
pub fn read_structure_from_bytes(
    bytes: &[u8],
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    if is_gzip_magic(bytes) {
        let decompressed = gunzip(bytes)?;
        return read_structure_from_bytes(&decompressed, opts);
    }
    let format = StructureFormat::sniff(bytes)
        .ok_or_else(|| MmCifError::UnsupportedFormat("unrecognised buffer".to_string()))?;
    read_bytes_as(bytes, format, opts)
}

/// Reads an in-memory buffer with a known format. The buffer must not be gzip
/// compressed.
pub fn read_bytes_as(
    bytes: &[u8],
    format: StructureFormat,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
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
    parser::parse_mmcif(reader, opts)
}

/// Reads legacy PDB text from any reader.
pub fn read_pdb_from<R: BufRead>(
    reader: R,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    pdb::parse_pdb(reader, opts)
}

/// Reads BinaryCIF from an in-memory buffer.
pub fn read_bcif_from_bytes(
    bytes: &[u8],
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    bcif::parse_bcif(bytes, opts)
}

fn read_path(
    path: &Path,
    format: StructureFormat,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    if file_is_gzipped(path)? {
        let bytes = gunzip_file(path)?;
        return read_bytes_as(&bytes, format, opts);
    }
    match format {
        StructureFormat::Bcif => bcif::read_bcif_path(path, opts),
        StructureFormat::Mmcif => {
            let reader = BufReader::with_capacity(parser::READ_BUFFER_CAPACITY, File::open(path)?);
            parser::parse_mmcif(reader, opts)
        }
        StructureFormat::Pdb => {
            let reader = BufReader::with_capacity(parser::READ_BUFFER_CAPACITY, File::open(path)?);
            pdb::parse_pdb(reader, opts)
        }
    }
}

#[cfg(feature = "gzip")]
fn gunzip(bytes: &[u8]) -> Result<Vec<u8>, MmCifError> {
    // MultiGzDecoder, not GzDecoder: `bgzip` output and concatenated archives
    // are several gzip members in one file, and a single-member decoder stops
    // silently after the first one.
    let mut decoder = flate2::read::MultiGzDecoder::new(bytes);
    let mut out = Vec::new();
    decoder.read_to_end(&mut out)?;
    Ok(out)
}

#[cfg(not(feature = "gzip"))]
fn gunzip(_bytes: &[u8]) -> Result<Vec<u8>, MmCifError> {
    Err(MmCifError::UnsupportedFormat(
        "gzip support not enabled (build with feature `gzip`)".to_string(),
    ))
}

#[cfg(feature = "gzip")]
fn gunzip_file(path: &Path) -> Result<Vec<u8>, MmCifError> {
    let file = BufReader::with_capacity(parser::READ_BUFFER_CAPACITY, File::open(path)?);
    let mut decoder = flate2::read::MultiGzDecoder::new(file);
    let mut out = Vec::new();
    decoder.read_to_end(&mut out)?;
    Ok(out)
}

#[cfg(not(feature = "gzip"))]
fn gunzip_file(_path: &Path) -> Result<Vec<u8>, MmCifError> {
    Err(MmCifError::UnsupportedFormat(
        "gzip support not enabled (build with feature `gzip`)".to_string(),
    ))
}

fn is_gzip_magic(bytes: &[u8]) -> bool {
    bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
}

fn file_is_gzipped(path: &Path) -> Result<bool, MmCifError> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let read = read_full(&mut file, &mut magic)?;
    Ok(read == 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

fn read_full<R: Read>(reader: &mut R, buf: &mut [u8]) -> Result<usize, MmCifError> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..])? {
            0 => break,
            n => filled += n,
        }
    }
    Ok(filled)
}

/// Picks a format from the extension, falling back to the file's leading bytes.
fn detect_format(path: &Path) -> Result<Option<StructureFormat>, MmCifError> {
    if let Some(format) = format_from_extension(path) {
        return Ok(Some(format));
    }
    let mut file = File::open(path)?;
    let mut head = [0u8; 1024];
    let read = read_full(&mut file, &mut head)?;
    let head = &head[..read];
    if is_gzip_magic(head) {
        file.seek(SeekFrom::Start(0))?;
        // Only the first member is needed to identify the payload.
        #[cfg(feature = "gzip")]
        {
            let mut decoder = flate2::read::MultiGzDecoder::new(file);
            let mut probe = [0u8; 1024];
            let read = read_full(&mut decoder, &mut probe)?;
            return Ok(StructureFormat::sniff(&probe[..read]));
        }
        #[cfg(not(feature = "gzip"))]
        {
            return Err(MmCifError::UnsupportedFormat(
                "gzip support not enabled (build with feature `gzip`)".to_string(),
            ));
        }
    }
    Ok(StructureFormat::sniff(head))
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
