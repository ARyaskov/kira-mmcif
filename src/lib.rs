#![allow(unsafe_code)]

mod ir;
mod model;
mod parser;

pub use ir::{AtomSoA, ChainIR, ProteinIR, ResidueIR};
pub use model::{Atom, AtomName, Chain, ChainId, Model, Residue, ResidueName, Structure};
pub use parser::{MmCifError, read_structure};
