//! Shared assembly of [`Structure`] from flat atom records.
//!
//! The mmCIF, BinaryCIF and PDB readers all funnel rows through
//! [`StructureBuilder`], so chain lookup, residue grouping, alternate-location
//! resolution and model selection behave identically for every input format.

use std::collections::HashMap;

use smallvec::SmallVec;

use crate::error::{MmCifError, Warning};
use crate::limits::{charge_one, check_count};
use crate::metadata::{MetadataOrigin, MetadataTables};
use crate::model::{
    AltlocId, Atom, AtomName, AtomValuePresence, AuthorSeqId, Chain, ChainId, CompId, Model,
    Residue, ResidueName, Structure,
};
use crate::options::{AltlocSelect, ModelSelect, ParseStats, ParsedStructure, ReadOptions};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum AtomGroup {
    Atom,
    Hetatm,
    Other,
}

impl AtomGroup {
    pub(crate) fn from_bytes(value: &[u8]) -> Self {
        if value.eq_ignore_ascii_case(b"ATOM") || crate::numeric::is_null(value) {
            Self::Atom
        } else if value.eq_ignore_ascii_case(b"HETATM") {
            Self::Hetatm
        } else {
            Self::Other
        }
    }
}

pub(crate) fn accepts_atom(
    options: &ReadOptions,
    group: AtomGroup,
    name: AtomName,
    polymer_position: bool,
    parent: Option<ResidueName>,
) -> bool {
    options.atoms.accepts(name)
        && match group {
            AtomGroup::Atom => true,
            AtomGroup::Hetatm => {
                options.include_polymer_hetatm
                    && (options.polymer_metadata || (polymer_position && parent.is_some()))
            }
            AtomGroup::Other => false,
        }
}

/// One accepted `_atom_site` row, already parsed and filtered.
#[derive(Debug, Clone)]
pub(crate) struct AtomRecord {
    pub label_asym_id: ChainId,
    pub auth_asym_id: ChainId,
    pub pdb_segment: Option<u32>,
    pub entity_id: Option<std::sync::Arc<str>>,
    pub comp_id: CompId,
    pub residue_name: ResidueName,
    pub seq_id: Option<i32>,
    pub author_seq_id: Option<AuthorSeqId>,
    pub use_author_key: bool,
    pub ins_code: Option<u8>,
    pub het: bool,
    pub name: AtomName,
    pub altloc: Option<AltlocId>,
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub occupancy: Option<f32>,
    pub b_factor: Option<f32>,
}

/// Residue identity. Two rows belong to the same residue when every component
/// matches, which is what the mmCIF dictionary means by a residue and what
/// gemmi and biotite use.
#[derive(Clone, PartialEq, Eq, Hash)]
struct ResKey {
    position: ResiduePosition,
    ins_code: Option<u8>,
    comp_id: CompId,
}

#[derive(Clone, PartialEq, Eq, Hash)]
enum ResiduePosition {
    Label(i32),
    Author(AuthorSeqId),
    Anonymous(u32),
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum ChainKey {
    Label(ChainId),
    Author(ChainId),
    Pdb(ChainId, u32),
}

impl ChainKey {
    fn id(self) -> ChainId {
        match self {
            Self::Label(id) | Self::Author(id) | Self::Pdb(id, _) => id,
        }
    }
}

struct ChainBuild {
    key: ChainKey,
    auth_id: ChainId,
    residues: Vec<Residue>,
    /// Only consulted when the incoming row does not continue `last_key`, i.e.
    /// once per residue boundary rather than once per atom.
    index: HashMap<ResKey, u32>,
    last_key: Option<ResKey>,
    last_pos: u32,
}

struct ModelBuild {
    num: i32,
    chains: Vec<ChainBuild>,
    chain_index: HashMap<ChainKey, u32>,
    last_chain: Option<u32>,
}

pub(crate) struct StructureBuilder {
    opts: ReadOptions,
    models: Vec<ModelBuild>,
    model_index: HashMap<i32, usize>,
    first_model: Option<i32>,
    last_model: Option<usize>,
    warnings: Vec<Warning>,
    warning_count: u64,
    stats: ParseStats,
    next_anonymous: u32,
    last_anonymous: Option<(usize, u32, u32)>,
    remaining_residues: Option<usize>,
    remaining_atoms: Option<usize>,
}

impl StructureBuilder {
    pub(crate) fn new(opts: ReadOptions) -> Self {
        Self {
            remaining_residues: opts.limits.max_residues,
            remaining_atoms: opts.limits.max_atoms,
            opts,
            models: Vec::with_capacity(1),
            model_index: HashMap::new(),
            first_model: None,
            last_model: None,
            warnings: Vec::new(),
            warning_count: 0,
            stats: ParseStats::default(),
            next_anonymous: 0,
            last_anonymous: None,
        }
    }

    pub(crate) fn options(&self) -> &ReadOptions {
        &self.opts
    }

    pub(crate) fn warn(&mut self, line: Option<u64>, message: impl Into<String>) {
        self.warning_count += 1;
        if self.warnings.len() < self.opts.max_warnings {
            self.warnings.push(Warning {
                line,
                message: message.into(),
            });
        }
    }

    pub(crate) fn bad_row(
        &mut self,
        line: Option<u64>,
        message: impl Into<String>,
    ) -> Result<(), MmCifError> {
        if self.opts.lenient {
            self.stats.malformed_coordinate_rows += 1;
            self.warn(line, format!("row skipped: {}", message.into()));
            Ok(())
        } else {
            Err(match line {
                Some(line) => MmCifError::parse_at(line, message),
                None => MmCifError::parse(message),
            })
        }
    }

    fn bad_metadata(
        &mut self,
        origin: MetadataOrigin,
        category: &str,
        field: &str,
    ) -> Result<(), MmCifError> {
        let (line, message) = match origin {
            MetadataOrigin::Text(line) => (line, format!("{category}: invalid or missing {field}")),
            MetadataOrigin::Binary(row) => (
                None,
                format!("BinaryCIF {category} row {row}: invalid or missing {field}"),
            ),
        };
        if self.opts.lenient {
            self.stats.malformed_metadata_rows += 1;
            self.warn(line, message);
            Ok(())
        } else {
            Err(match line {
                Some(line) => MmCifError::parse_at(line, message),
                None => MmCifError::parse(message),
            })
        }
    }

    /// Observe a coordinate record before atom and residue filtering.
    pub(crate) fn select_model(&mut self, model_num: i32) -> Result<bool, MmCifError> {
        let selected = match self.opts.model {
            ModelSelect::All => true,
            ModelSelect::Number(n) => model_num == n,
            ModelSelect::First => *self.first_model.get_or_insert(model_num) == model_num,
        };
        if selected {
            self.model_pos(model_num)?;
        }
        Ok(selected)
    }

    pub(crate) fn push(&mut self, record: AtomRecord, line: Option<u64>) -> Result<(), MmCifError> {
        let position = if !record.use_author_key
            && let Some(seq) = record.seq_id
        {
            Some(ResiduePosition::Label(seq))
        } else {
            record.author_seq_id.clone().map(ResiduePosition::Author)
        };
        if position.is_none() && !self.opts.lenient {
            return self.bad_row(line, "residue has no label or author identifier");
        }

        let model_pos = self
            .last_model
            .expect("select the model before pushing an atom");
        let chain_pos = self.models[model_pos].chain_pos(
            record.label_asym_id,
            record.auth_asym_id,
            record.pdb_segment,
        );
        let key = match position {
            Some(position) => {
                self.last_anonymous = None;
                ResKey {
                    position,
                    ins_code: record.ins_code,
                    comp_id: record.comp_id,
                }
            }
            None => {
                let chain = &self.models[model_pos].chains[chain_pos as usize];
                let previous = self
                    .last_anonymous
                    .filter(|&(model, chain_id, _)| model == model_pos && chain_id == chain_pos)
                    .map(|(_, _, index)| index);
                let mut key = ResKey {
                    position: ResiduePosition::Anonymous(previous.unwrap_or(self.next_anonymous)),
                    ins_code: record.ins_code,
                    comp_id: record.comp_id,
                };
                let continues = previous.is_some()
                    && chain.last_key.as_ref() == Some(&key)
                    && !chain.residues[chain.last_pos as usize]
                        .atoms
                        .iter()
                        .any(|atom| atom.name == record.name && atom.altloc_id == record.altloc);
                if !continues {
                    let index = self.next_anonymous;
                    self.next_anonymous = index
                        .checked_add(1)
                        .ok_or(MmCifError::ResourceLimit("anonymous residues"))?;
                    key.position = ResiduePosition::Anonymous(index);
                    self.last_anonymous = Some((model_pos, chain_pos, index));
                    self.warn(
                        line,
                        "residue has no identifier; using consecutive atom records",
                    );
                }
                key
            }
        };
        let chain = &mut self.models[model_pos].chains[chain_pos as usize];
        let res_pos = chain.residue_pos(key, &record, &mut self.remaining_residues)?;
        let residue = &mut chain.residues[res_pos as usize];

        if residue.atoms.iter().any(|atom| {
            atom.name == record.name
                && (self.opts.altloc == AltlocSelect::FirstAtom || atom.altloc_id == record.altloc)
        }) {
            return Ok(());
        }
        charge_one(&mut self.remaining_atoms, "assembled atoms")?;
        residue.atoms.push(Atom {
            name: record.name,
            altloc: record.altloc.as_ref().and_then(AltlocId::as_byte),
            altloc_id: record.altloc,
            x: record.x,
            y: record.y,
            z: record.z,
            occupancy: record.occupancy.unwrap_or(1.0),
            b_factor: record.b_factor.unwrap_or(0.0),
            value_presence: AtomValuePresence::new(
                record.occupancy.is_some(),
                record.b_factor.is_some(),
            ),
        });
        Ok(())
    }

    fn model_pos(&mut self, num: i32) -> Result<usize, MmCifError> {
        if let Some(pos) = self.last_model
            && self.models[pos].num == num
        {
            return Ok(pos);
        }
        let pos = match self.model_index.get(&num) {
            Some(&pos) => pos,
            None => {
                let pos = self.models.len();
                check_count(
                    pos.saturating_add(1),
                    self.opts.limits.max_models,
                    "assembled models",
                )?;
                self.models.push(ModelBuild {
                    num,
                    chains: Vec::new(),
                    chain_index: HashMap::new(),
                    last_chain: None,
                });
                self.model_index.insert(num, pos);
                pos
            }
        };
        self.last_model = Some(pos);
        Ok(pos)
    }

    pub(crate) fn finish(
        mut self,
        mut metadata: Option<MetadataTables>,
    ) -> Result<ParsedStructure, MmCifError> {
        if let ModelSelect::Number(number) = self.opts.model
            && self.models.is_empty()
        {
            return Err(MmCifError::ModelNotFound(number));
        }
        let mut models = Vec::with_capacity(self.models.len());
        for model in std::mem::take(&mut self.models) {
            let mut chains = Vec::with_capacity(model.chains.len());
            for mut chain in model.chains {
                if self.opts.altloc != AltlocSelect::FirstAtom {
                    for residue in &mut chain.residues {
                        select_altloc(&mut residue.atoms, self.opts.altloc);
                    }
                }
                if !matches!(chain.key, ChainKey::Pdb(..)) {
                    sort_residues(&mut chain.residues);
                }
                chains.push(Chain {
                    id: chain.key.id(),
                    label_id: match chain.key {
                        ChainKey::Label(id) => Some(id),
                        ChainKey::Author(_) | ChainKey::Pdb(..) => None,
                    },
                    pdb_segment: if let ChainKey::Pdb(_, segment) = chain.key {
                        Some(segment)
                    } else {
                        None
                    },
                    auth_id: chain.auth_id,
                    residues: chain.residues,
                });
            }
            models.push(Model {
                num: model.num,
                chains,
            });
        }
        let mut structure = Structure { models };
        let polymer_chains = if self.opts.polymer_metadata {
            if let Some(tables) = metadata.as_mut() {
                tables.validate_polymer(|origin, category, field| {
                    self.bad_metadata(origin, category, field)
                })?;
                tables.apply_polymer_metadata(&mut structure)
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };
        let modelcif_local_metrics = if self.opts.modelcif_metrics {
            if let Some(tables) = metadata.as_ref() {
                tables.modelcif_metrics(&structure, |origin, category, field| {
                    self.bad_metadata(origin, category, field)
                })?
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };
        self.stats.warnings_suppressed = self
            .warning_count
            .saturating_sub(self.warnings.len() as u64);
        if self.stats.warnings_suppressed > 0 {
            self.warnings.push(Warning {
                line: None,
                message: format!(
                    "{} further problems not reported",
                    self.stats.warnings_suppressed
                ),
            });
        }
        if structure.models.iter().all(|model| model.chains.is_empty()) {
            self.warnings.push(Warning {
                line: None,
                message: "no atom passed the filters".into(),
            });
        }
        Ok(ParsedStructure {
            structure,
            warnings: self.warnings,
            stats: self.stats,
            polymer_chains,
            modelcif_local_metrics,
        })
    }
}

impl ModelBuild {
    fn chain_pos(&mut self, label: ChainId, author: ChainId, segment: Option<u32>) -> u32 {
        let key = if let Some(segment) = segment {
            ChainKey::Pdb(author, segment)
        } else if label.is_empty() {
            ChainKey::Author(author)
        } else {
            ChainKey::Label(label)
        };
        let auth_id = if author.is_empty() { key.id() } else { author };
        if let Some(pos) = self.last_chain
            && self.chains[pos as usize].key == key
        {
            return pos;
        }
        let pos = match self.chain_index.get(&key) {
            Some(&pos) => pos,
            None => {
                let pos = self.chains.len() as u32;
                self.chains.push(ChainBuild {
                    key,
                    auth_id,
                    residues: Vec::new(),
                    index: HashMap::new(),
                    last_key: None,
                    last_pos: 0,
                });
                self.chain_index.insert(key, pos);
                pos
            }
        };
        self.last_chain = Some(pos);
        pos
    }
}

impl ChainBuild {
    fn residue_pos(
        &mut self,
        key: ResKey,
        record: &AtomRecord,
        remaining: &mut Option<usize>,
    ) -> Result<u32, MmCifError> {
        // Rows of one residue are contiguous in every well-formed file, so this
        // is the path that runs once per atom.
        if self.last_key.as_ref() == Some(&key) {
            return Ok(self.last_pos);
        }
        let pos = match self.index.get(&key) {
            // Rows of a residue split across the file (seen in concatenated and
            // hand-edited files) rejoin the residue they belong to instead of
            // creating a duplicate.
            Some(&pos) => pos,
            None => {
                charge_one(remaining, "assembled residues")?;
                let pos = u32::try_from(self.residues.len())
                    .map_err(|_| MmCifError::ResourceLimit("residue index range"))?;
                self.residues.push(Residue {
                    name: record.residue_name,
                    comp_id: record.comp_id,
                    seq_id: record.seq_id,
                    label_seq_id: record.seq_id.filter(|_| !record.use_author_key),
                    entity_id: record.entity_id.clone(),
                    auth_seq_id: record.author_seq_id.as_ref().and_then(AuthorSeqId::numeric),
                    author_seq_id: record.author_seq_id.clone(),
                    ins_code: record.ins_code,
                    het: record.het,
                    atoms: SmallVec::new(),
                });
                self.index.insert(key.clone(), pos);
                pos
            }
        };
        self.last_key = Some(key);
        self.last_pos = pos;
        Ok(pos)
    }
}

fn select_altloc(atoms: &mut SmallVec<[Atom; 4]>, policy: AltlocSelect) {
    let Some(first) = atoms.iter().find_map(|atom| atom.altloc_id.as_ref()) else {
        return;
    };
    let chosen = if policy == AltlocSelect::HighestOccupancy {
        let mut totals: SmallVec<[(&AltlocId, f64); 2]> = SmallVec::new();
        for atom in atoms.iter() {
            if let Some(id) = atom.altloc_id.as_ref() {
                let occupancy = f64::from(atom.occupancy_value().unwrap_or(0.0));
                if let Some((_, total)) = totals.iter_mut().find(|(alternate, _)| *alternate == id)
                {
                    *total += occupancy;
                } else {
                    totals.push((id, occupancy));
                }
            }
        }
        totals
            .into_iter()
            .max_by(|(left_id, left), (right_id, right)| {
                left.total_cmp(right)
                    .then_with(|| right_id.as_bytes().cmp(left_id.as_bytes()))
            })
            .map_or(first, |(id, _)| id)
    } else {
        first
    };
    let chosen = chosen.clone();
    let common_names = atoms
        .iter()
        .filter(|atom| atom.altloc_id.is_none())
        .fold(0u8, |bits, atom| bits | (1 << atom.name.as_u8()));
    atoms.retain(|atom| {
        atom.altloc_id.is_none()
            || (atom.altloc_id.as_ref() == Some(&chosen)
                && common_names & (1 << atom.name.as_u8()) == 0)
    });
}

/// Orders residues by `label_seq_id` then insertion code, leaving residues
/// without a sequence number in file order at the end. The sort is stable and
/// only runs when the chain is not already ordered.
fn sort_residues(residues: &mut [Residue]) {
    if residues.len() <= 1 {
        return;
    }
    let key = |r: &Residue| {
        (
            r.seq_id.is_none(),
            r.seq_id.unwrap_or(0),
            r.ins_code.unwrap_or(0),
        )
    };
    let mut ordered = true;
    for i in 1..residues.len() {
        if key(&residues[i - 1]) > key(&residues[i]) {
            ordered = false;
            break;
        }
    }
    if !ordered {
        residues.sort_by_key(key);
    }
}
