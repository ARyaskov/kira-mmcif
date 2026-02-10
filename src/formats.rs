use crate::bcif;
use crate::error::MmCifError;
use crate::model::Structure;
use crate::parser;
use std::fs::File;
use std::io::BufReader;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StructureFormat {
    Mmcif,
    Bcif,
}

pub fn read_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    let path = path.as_ref();
    match detect_format(path) {
        Some(format) => read_structure_with_format(path, format),
        None => {
            if let Ok(text) = read_mmcif_structure(path) {
                return Ok(text);
            }
            read_bcif_structure(path)
        }
    }
}

pub fn read_structure_with_format<P: AsRef<Path>>(
    path: P,
    format: StructureFormat,
) -> Result<Structure, MmCifError> {
    match format {
        StructureFormat::Mmcif => read_mmcif_structure(path),
        StructureFormat::Bcif => read_bcif_structure(path),
    }
}

pub fn read_mmcif_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    parser::parse_structure(reader)
}

pub fn read_bcif_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    bcif::read_bcif_structure(path)
}

fn detect_format(path: &Path) -> Option<StructureFormat> {
    let ext = path.extension()?.to_string_lossy().to_ascii_lowercase();
    match ext.as_str() {
        "cif" | "mmcif" => Some(StructureFormat::Mmcif),
        "bcif" => Some(StructureFormat::Bcif),
        _ => None,
    }
}
