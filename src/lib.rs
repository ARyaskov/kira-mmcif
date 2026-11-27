//! Low-level streaming reader for mmCIF, BinaryCIF and legacy PDB, focused on
//! protein backbone coordinates (`_atom_site`).
//!
//! ```no_run
//! use kira_mmcif::{ProteinIR, read_structure};
//!
//! let structure = read_structure("protein.cif")?;
//! let ir = ProteinIR::try_from(&structure)?;
//! println!("{} residues", ir.residues.len());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ## Cargo features
//!
//! - `gzip` (default): transparent decompression of `.gz` inputs via `flate2`,
//!   including multi-member `bgzip` output.
//! - `zlib-rs`: switches `flate2` to the `zlib-rs` backend, still pure Rust.
//!   Worth about 12% off the wall time of reading a large gzipped mmCIF.
//! - `serde`: derives `Serialize`/`Deserialize` on the data model.
//!
//! ## Build flags
//!
//! The crate detects AVX2, AVX-512 and NEON at run time, so the published
//! binaries stay portable. Do not add `-C target-cpu=native` unless you control
//! the machine that runs the result.

mod atom_site;
mod bcif;
mod builder;
mod ccd_parents;
mod error;
mod formats;
mod ir;
mod limits;
mod metadata;
mod model;
mod numeric;
mod options;
mod parser;
mod pdb;

pub mod residues;

pub use error::{MmCifError, ParseError, Warning};
pub use formats::{
    StructureFormat, read_bcif_from_bytes, read_bcif_structure, read_bytes_as, read_mmcif_from,
    read_mmcif_structure, read_pdb_from, read_pdb_structure, read_structure, read_structure_from,
    read_structure_from_bytes, read_structure_with_format, read_structure_with_options,
};
#[cfg(feature = "serde")]
pub use ir::ProteinIrExchange;
pub use ir::{AtomSoA, ChainIR, ProteinIR, ResidueIR, ResiduePositionIR};
pub use metadata::{ModelCifLocalMetric, PolymerChain, PolymerObservation, PolymerPosition};
pub use model::{
    AltlocId, Atom, AtomName, AtomValuePresence, AuthorSeqId, Chain, ChainId, CompId, Model,
    Residue, ResidueName, Structure,
};
pub use options::{
    AltlocSelect, AtomSet, ModelSelect, ParseStats, ParsedStructure, ReadLimits, ReadOptions,
};
