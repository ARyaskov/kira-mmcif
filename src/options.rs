use crate::metadata::{ModelCifLocalMetric, PolymerChain};
use crate::model::{AtomName, Structure};

/// Which model(s) to keep when the input contains more than one.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ModelSelect {
    /// Keep only the first model that appears in the file, whatever its number.
    ///
    /// This is the default and matches what most analysis tools do. Files that
    /// number models from `0`, or that contain a single model numbered `7`, are
    /// read correctly.
    #[default]
    First,
    /// Keep only the model with this `pdbx_PDB_model_num` (PDB `MODEL` serial).
    Number(i32),
    /// Keep every model. [`crate::ProteinIR`] still requires exactly one.
    All,
}

/// Which atoms to keep.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AtomSet {
    /// `N`, `CA`, `C`, `O`.
    #[default]
    Backbone,
    /// Backbone plus `CB`.
    BackboneCb,
    /// Backbone plus `CB` and `OXT`.
    BackboneCbOxt,
}

impl AtomSet {
    #[inline]
    pub fn accepts(self, name: AtomName) -> bool {
        match self {
            Self::Backbone => {
                matches!(name, AtomName::N | AtomName::CA | AtomName::C | AtomName::O)
            }
            Self::BackboneCb => matches!(
                name,
                AtomName::N | AtomName::CA | AtomName::C | AtomName::O | AtomName::CB
            ),
            Self::BackboneCbOxt => true,
        }
    }
}

/// How to select alternate atom locations within one residue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AltlocSelect {
    /// Keep the first occurrence of each atom name, preserving the legacy behavior.
    #[default]
    FirstAtom,
    /// Keep common atoms and the first alternate identifier among retained atoms.
    FirstResidue,
    /// Keep common atoms and the alternate with the largest sum of retained
    /// occupancies. Missing values do not contribute. Ties select the lowest identifier.
    HighestOccupancy,
}

/// Resource limits per read. Setting a field to `None` disables that limit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadLimits {
    /// Bytes read from an uncompressed payload, including gzip trailer validation.
    pub max_input_bytes: Option<usize>,
    /// Cumulative logical size of BinaryCIF decoding buffers, including intermediates.
    pub max_decoded_bytes: Option<usize>,
    /// Maximum bytes of a physical text line or a multiline CIF value.
    pub max_text_record_bytes: Option<usize>,
    /// Models selected for assembly.
    pub max_models: Option<usize>,
    /// Residues inserted into the structure across all selected models.
    pub max_residues: Option<usize>,
    /// Atoms inserted across all selected models, including alternate candidates.
    pub max_atoms: Option<usize>,
}

impl Default for ReadLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: Some(1024 * 1024 * 1024),
            max_decoded_bytes: Some(1024 * 1024 * 1024),
            max_text_record_bytes: Some(16 * 1024 * 1024),
            max_models: Some(10_000),
            max_residues: Some(10_000_000),
            max_atoms: Some(50_000_000),
        }
    }
}

/// Reader configuration.
///
/// `#[non_exhaustive]`: construct with [`ReadOptions::default`] or
/// [`ReadOptions::strict`] and adjust fields.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ReadOptions {
    /// Per-read resource limits.
    pub limits: ReadLimits,
    /// Skip malformed rows instead of failing the whole file. Skipped rows are
    /// reported through [`ParsedStructure::warnings`]. Defaults to `true`,
    /// which is how gemmi and biotite behave.
    pub lenient: bool,
    /// Which model to keep. Defaults to [`ModelSelect::First`].
    pub model: ModelSelect,
    /// Which atoms to keep. Defaults to [`AtomSet::Backbone`].
    pub atoms: AtomSet,
    /// Alternate location selection. Defaults to the legacy per-atom rule.
    pub altloc: AltlocSelect,
    /// Keep `HETATM` rows that belong to a polymer (numeric `label_seq_id` and
    /// a component id with a standard parent, e.g. `MSE`, `SEP`, `PTR`).
    /// Defaults to `true`; without it every selenomethionine or phosphorylated
    /// residue leaves a hole in the chain.
    pub include_polymer_hetatm: bool,
    /// Map modified components onto their standard parent (`MSE` -> `MET`).
    /// When `false`, modified components become [`crate::ResidueName::UNK`].
    /// Defaults to `true`.
    pub map_modified_residues: bool,
    /// Read declared protein sequences and residue mappings from mmCIF/BinaryCIF.
    pub polymer_metadata: bool,
    /// Read explicitly declared per-residue values from ModelCIF.
    pub modelcif_metrics: bool,
    /// Cap on collected warnings. Further problems are still handled, just not
    /// recorded. Defaults to 256.
    pub max_warnings: usize,
}

impl Default for ReadOptions {
    fn default() -> Self {
        Self {
            limits: ReadLimits::default(),
            lenient: true,
            model: ModelSelect::First,
            atoms: AtomSet::Backbone,
            altloc: AltlocSelect::FirstAtom,
            include_polymer_hetatm: true,
            map_modified_residues: true,
            polymer_metadata: false,
            modelcif_metrics: false,
            max_warnings: 256,
        }
    }
}

impl ReadOptions {
    /// Fail on the first malformed row instead of skipping it.
    pub fn strict() -> Self {
        Self {
            lenient: false,
            ..Self::default()
        }
    }

    pub fn limits(mut self, limits: ReadLimits) -> Self {
        self.limits = limits;
        self
    }

    pub fn lenient(mut self, value: bool) -> Self {
        self.lenient = value;
        self
    }

    pub fn model(mut self, value: ModelSelect) -> Self {
        self.model = value;
        self
    }

    pub fn atoms(mut self, value: AtomSet) -> Self {
        self.atoms = value;
        self
    }

    pub fn altloc(mut self, value: AltlocSelect) -> Self {
        self.altloc = value;
        self
    }

    pub fn include_polymer_hetatm(mut self, value: bool) -> Self {
        self.include_polymer_hetatm = value;
        self
    }

    pub fn polymer_metadata(mut self, value: bool) -> Self {
        self.polymer_metadata = value;
        self
    }

    pub fn modelcif_metrics(mut self, value: bool) -> Self {
        self.modelcif_metrics = value;
        self
    }

    pub fn map_modified_residues(mut self, value: bool) -> Self {
        self.map_modified_residues = value;
        self
    }
}

/// Counts remain available when stored warnings are capped.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ParseStats {
    pub malformed_coordinate_rows: u64,
    pub malformed_metadata_rows: u64,
    pub recovered_unidentified_residues: u64,
    pub warnings_suppressed: u64,
}

/// A structure plus everything the reader had to work around to produce it.
#[derive(Debug, Clone)]
pub struct ParsedStructure {
    pub structure: Structure,
    pub warnings: Vec<crate::error::Warning>,
    pub stats: ParseStats,
    pub polymer_chains: Vec<PolymerChain>,
    pub modelcif_local_metrics: Vec<ModelCifLocalMetric>,
}

impl ParsedStructure {
    pub fn into_structure(self) -> Structure {
        self.structure
    }
}
