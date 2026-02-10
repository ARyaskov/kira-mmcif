#![allow(unsafe_code)]

mod bcif;
mod error;
mod formats;
mod ir;
mod model;
mod parser;

pub use error::MmCifError;
pub use formats::{
    StructureFormat, read_bcif_structure, read_mmcif_structure, read_structure,
    read_structure_with_format,
};
pub use ir::{AtomSoA, ChainIR, ProteinIR, ResidueIR};
pub use model::{Atom, AtomName, Chain, ChainId, Model, Residue, ResidueName, Structure};
