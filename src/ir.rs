use crate::error::MmCifError;
use crate::limits::check_count;
use crate::model::{AltlocId, AtomName, AuthorSeqId, ChainId, CompId, Structure};
use crate::options::ReadLimits;

/// Flat, cache-friendly view of a single model. This is the stable contract for
/// downstream analysis pipelines.
#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ProteinIR {
    /// Input model serial, absent on legacy serialized values.
    #[cfg_attr(feature = "serde", serde(default))]
    pub model_number: Option<i32>,
    pub atoms: AtomSoA,
    pub residues: Vec<ResidueIR>,
    pub chains: Vec<ChainIR>,
}

#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct AtomSoA {
    pub x: Vec<f32>,
    pub y: Vec<f32>,
    pub z: Vec<f32>,
    pub residue_idx: Vec<u32>,
    /// `N=0, CA=1, C=2, O=3, CB=4, OXT=5`; see [`AtomName::as_u8`].
    pub atom_kind: Vec<u8>,
    /// Selected alternate location for each atom. Old serialized records omit it.
    #[cfg_attr(feature = "serde", serde(default))]
    pub altloc: Vec<Option<u8>>,
    #[cfg_attr(feature = "serde", serde(default))]
    pub alternate_ids: Vec<Option<AltlocId>>,
    /// Raw `B_iso_or_equiv` or PDB B-factor field.
    pub b_factor: Vec<f32>,
    pub occupancy: Vec<f32>,
    /// Whether the input explicitly supplied the corresponding occupancy.
    #[cfg_attr(feature = "serde", serde(default))]
    pub occupancy_present: Vec<bool>,
    /// Whether the input explicitly supplied the corresponding raw B-factor.
    #[cfg_attr(feature = "serde", serde(default))]
    pub b_factor_present: Vec<bool>,
}

impl AtomSoA {
    pub fn len(&self) -> usize {
        self.x.len()
    }

    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }
}

#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ResidueIR {
    pub chain_id: ChainId,
    /// Index in `ProteinIR::chains`. Absent in older serialized records.
    #[cfg_attr(feature = "serde", serde(default))]
    pub chain_idx: Option<u32>,
    /// Source label position.
    #[cfg_attr(feature = "serde", serde(default))]
    pub label_seq_id: Option<i32>,
    /// Amino-acid index; `255` for [`crate::ResidueName::UNK`].
    pub residue_name: u8,
    /// The component id as written, e.g. `MSE` for a residue reported as `MET`.
    pub comp_id: CompId,
    /// `label_seq_id`. `i32::MIN` reserved for missing (`.`).
    pub residue_number: i32,
    /// `auth_seq_id`, the numbering used by PyMOL, DSSP and the literature.
    /// `i32::MIN` reserved for missing.
    pub auth_residue_number: i32,
    /// Complete author identifier, including nonnumeric values.
    #[cfg_attr(feature = "serde", serde(default))]
    pub author_seq_id: Option<AuthorSeqId>,
    /// `pdbx_PDB_ins_code`; `0` when absent.
    pub ins_code: u8,
    /// The residue came from `HETATM` rows, i.e. it is a modified component.
    pub het: bool,
    pub atom_offset: u32,
    pub atom_count: u32,
    pub has_n: bool,
    pub has_ca: bool,
    pub has_c: bool,
    pub has_o: bool,
}

/// Half-open residue range `[residue_start, residue_end)` for a chain.
#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ChainIR {
    pub chain_id: ChainId,
    pub auth_chain_id: ChainId,
    #[cfg_attr(feature = "serde", serde(default))]
    pub label_chain_id: Option<ChainId>,
    #[cfg_attr(feature = "serde", serde(default))]
    pub pdb_segment: Option<u32>,
    pub residue_start: u32,
    pub residue_end: u32,
}

/// A polymer position represented by one or more coordinate residue variants.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResiduePositionIR {
    pub variant_indices: Vec<u32>,
}

impl ChainIR {
    pub fn residue_count(&self) -> u32 {
        self.residue_end.saturating_sub(self.residue_start)
    }
}

impl ProteinIR {
    /// Check column lengths, finite numbers, and index/range consistency.
    ///
    /// Optional columns may be empty for IR records serialized by older releases.
    pub fn validate(&self) -> Result<(), MmCifError> {
        let atom_count = self.atoms.len();
        let atoms = &self.atoms;
        let required = [
            atoms.y.len(),
            atoms.z.len(),
            atoms.residue_idx.len(),
            atoms.atom_kind.len(),
            atoms.b_factor.len(),
            atoms.occupancy.len(),
        ];
        let optional = [
            atoms.altloc.len(),
            atoms.alternate_ids.len(),
            atoms.occupancy_present.len(),
            atoms.b_factor_present.len(),
        ];
        if required.into_iter().any(|count| count != atom_count)
            || optional
                .into_iter()
                .any(|count| count != 0 && count != atom_count)
        {
            return Err(MmCifError::InvalidProteinIr("atom column lengths differ"));
        }
        if [
            &atoms.x,
            &atoms.y,
            &atoms.z,
            &atoms.occupancy,
            &atoms.b_factor,
        ]
        .into_iter()
        .flatten()
        .any(|value| !value.is_finite())
        {
            return Err(MmCifError::InvalidProteinIr(
                "atom columns contain a nonfinite value",
            ));
        }
        if atoms
            .atom_kind
            .iter()
            .any(|kind| *kind > AtomName::OXT.as_u8())
        {
            return Err(MmCifError::InvalidProteinIr("unknown atom kind"));
        }

        if atoms
            .alternate_ids
            .iter()
            .flatten()
            .any(|id| id.as_bytes().is_empty())
        {
            return Err(MmCifError::InvalidProteinIr("empty alternate identifier"));
        }
        if !atoms.altloc.is_empty()
            && !atoms.alternate_ids.is_empty()
            && atoms
                .altloc
                .iter()
                .zip(&atoms.alternate_ids)
                .any(|(byte, full)| *byte != full.as_ref().and_then(AltlocId::as_byte))
        {
            return Err(MmCifError::InvalidProteinIr(
                "alternate identifier projection disagrees",
            ));
        }

        let mut atom_start = 0;
        for (index, residue) in self.residues.iter().enumerate() {
            if matches!(&residue.author_seq_id, Some(AuthorSeqId::Text(value)) if value.is_empty())
            {
                return Err(MmCifError::InvalidProteinIr("empty author identifier"));
            }
            let start = residue.atom_offset as usize;
            let end = start
                .checked_add(residue.atom_count as usize)
                .filter(|&end| start == atom_start && end <= atom_count)
                .ok_or(MmCifError::InvalidProteinIr("invalid residue atom range"))?;
            if atoms.residue_idx[start..end]
                .iter()
                .any(|&owner| owner as usize != index)
            {
                return Err(MmCifError::InvalidProteinIr(
                    "atom points to the wrong residue",
                ));
            }
            let kinds = &atoms.atom_kind[start..end];
            let reported = [residue.has_n, residue.has_ca, residue.has_c, residue.has_o];
            if reported
                .into_iter()
                .zip(0_u8..4)
                .any(|(present, kind)| present != kinds.contains(&kind))
            {
                return Err(MmCifError::InvalidProteinIr(
                    "backbone flags disagree with atom kinds",
                ));
            }
            atom_start = end;
        }
        if atom_start != atom_count {
            return Err(MmCifError::InvalidProteinIr(
                "residue ranges do not cover all atoms",
            ));
        }

        let mut residue_start = 0;
        for (chain_idx, chain) in self.chains.iter().enumerate() {
            let start = chain.residue_start as usize;
            let end = chain.residue_end as usize;
            if start != residue_start || end < start || end > self.residues.len() {
                return Err(MmCifError::InvalidProteinIr("invalid chain residue range"));
            }
            if self.residues[start..end].iter().any(|residue| {
                residue.chain_id != chain.chain_id
                    || residue
                        .chain_idx
                        .is_some_and(|index| index as usize != chain_idx)
            }) {
                return Err(MmCifError::InvalidProteinIr(
                    "residue belongs to the wrong chain",
                ));
            }
            residue_start = end;
        }
        if residue_start != self.residues.len() {
            return Err(MmCifError::InvalidProteinIr(
                "chain ranges do not cover all residues",
            ));
        }
        Ok(())
    }

    /// A validated version-1 envelope for consumers such as the NumPy adapter.
    #[cfg(feature = "serde")]
    pub fn exchange(&self) -> Result<ProteinIrExchange<'_>, MmCifError> {
        self.validate()?;
        Ok(ProteinIrExchange {
            schema_version: 1,
            protein_ir: self,
        })
    }

    /// Read and validate a version-1 exchange envelope using the caller's serde format.
    #[cfg(feature = "serde")]
    pub fn read_exchange<'de, D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Self, D::Error> {
        use serde::de::Error as _;

        #[derive(serde::Deserialize)]
        struct Envelope {
            schema_version: u32,
            protein_ir: ProteinIR,
        }

        let envelope = <Envelope as serde::Deserialize>::deserialize(deserializer)?;
        if envelope.schema_version != 1 {
            return Err(D::Error::custom("unsupported ProteinIR exchange version"));
        }
        envelope.protein_ir.validate().map_err(D::Error::custom)?;
        Ok(envelope.protein_ir)
    }

    /// Coordinate positions in chain order, retaining every component variant.
    pub fn chain_positions(&self, chain: &ChainIR) -> Vec<ResiduePositionIR> {
        #[derive(PartialEq, Eq, Hash)]
        enum Key<'a> {
            Label(i32),
            Author(&'a AuthorSeqId, u8),
            Legacy(i32, u8),
        }

        let mut keyed = std::collections::HashMap::new();
        let mut positions: Vec<ResiduePositionIR> = Vec::new();
        for index in chain.residue_start..chain.residue_end {
            let Some(residue) = self.residues.get(index as usize) else {
                break;
            };
            let key = residue
                .label_seq_id
                .map(Key::Label)
                .or_else(|| {
                    residue
                        .author_seq_id
                        .as_ref()
                        .map(|id| Key::Author(id, residue.ins_code))
                })
                .or_else(|| {
                    (residue.chain_idx.is_none() && residue.residue_number != i32::MIN)
                        .then_some(Key::Legacy(residue.residue_number, residue.ins_code))
                });
            let next = positions.len();
            let position = key.map_or(next, |key| *keyed.entry(key).or_insert(next));
            if position == next {
                positions.push(ResiduePositionIR {
                    variant_indices: vec![index],
                });
            } else {
                positions[position].variant_indices.push(index);
            }
        }
        positions
    }

    /// One letter per coordinate position. Conflicting and unknown variants are `X`.
    pub fn chain_sequence(&self, chain: &ChainIR) -> String {
        self.chain_positions(chain)
            .into_iter()
            .map(|position| {
                let mut letters = position.variant_indices.into_iter().map(|index| {
                    crate::ResidueName::from_index(self.residues[index as usize].residue_name)
                        .one_letter()
                });
                let first = letters.next().unwrap_or(b'X');
                if letters.all(|letter| letter == first) {
                    first as char
                } else {
                    'X'
                }
            })
            .collect()
    }
}

/// Versioned serialization envelope for a checked single-model `ProteinIR`.
#[cfg(feature = "serde")]
#[derive(serde::Serialize)]
pub struct ProteinIrExchange<'a> {
    schema_version: u32,
    protein_ir: &'a ProteinIR,
}

impl TryFrom<&Structure> for ProteinIR {
    type Error = crate::error::MmCifError;

    fn try_from(structure: &Structure) -> Result<Self, Self::Error> {
        Self::from_structure_with_limits(structure, ReadLimits::default())
    }
}

impl ProteinIR {
    /// Flatten a single model with an explicit budget for the copied output.
    pub fn from_structure_with_limits(
        structure: &Structure,
        limits: ReadLimits,
    ) -> Result<Self, MmCifError> {
        if structure.models.len() != 1 {
            return Err(crate::error::MmCifError::InvalidModelCount(
                structure.models.len(),
            ));
        }
        let model = &structure.models[0];
        let atom_total = structure.atom_count();
        let residue_total = structure.residue_count();
        check_count(1, limits.max_models, "ProteinIR models")?;
        check_count(atom_total, limits.max_atoms, "ProteinIR atoms")?;
        check_count(residue_total, limits.max_residues, "ProteinIR residues")?;
        if u32::try_from(atom_total).is_err()
            || u32::try_from(residue_total).is_err()
            || u32::try_from(model.chains.len()).is_err()
        {
            return Err(MmCifError::ResourceLimit("ProteinIR index range"));
        }

        let mut atoms = AtomSoA {
            x: Vec::with_capacity(atom_total),
            y: Vec::with_capacity(atom_total),
            z: Vec::with_capacity(atom_total),
            residue_idx: Vec::with_capacity(atom_total),
            atom_kind: Vec::with_capacity(atom_total),
            altloc: Vec::with_capacity(atom_total),
            alternate_ids: Vec::with_capacity(atom_total),
            b_factor: Vec::with_capacity(atom_total),
            occupancy: Vec::with_capacity(atom_total),
            occupancy_present: Vec::with_capacity(atom_total),
            b_factor_present: Vec::with_capacity(atom_total),
        };
        let mut residues = Vec::with_capacity(residue_total);
        let mut chains = Vec::with_capacity(model.chains.len());

        for (chain_idx, chain) in model.chains.iter().enumerate() {
            let residue_start = residues.len() as u32;

            for residue in &chain.residues {
                let atom_offset = atoms.x.len() as u32;
                let mut has_n = false;
                let mut has_ca = false;
                let mut has_c = false;
                let mut has_o = false;

                for atom in &residue.atoms {
                    atoms.x.push(atom.x);
                    atoms.y.push(atom.y);
                    atoms.z.push(atom.z);
                    atoms.residue_idx.push(residues.len() as u32);
                    atoms.atom_kind.push(atom.name.as_u8());
                    atoms.altloc.push(atom.altloc);
                    atoms.alternate_ids.push(
                        atom.altloc_id
                            .clone()
                            .or_else(|| atom.altloc.map(AltlocId::Byte)),
                    );
                    atoms.b_factor.push(atom.b_factor);
                    atoms.occupancy.push(atom.occupancy);
                    atoms
                        .occupancy_present
                        .push(atom.occupancy_value().is_some());
                    atoms.b_factor_present.push(atom.b_factor_value().is_some());

                    match atom.name {
                        AtomName::N => has_n = true,
                        AtomName::CA => has_ca = true,
                        AtomName::C => has_c = true,
                        AtomName::O => has_o = true,
                        _ => {}
                    }
                }

                let atom_count = atoms.x.len() as u32 - atom_offset;
                residues.push(ResidueIR {
                    chain_id: chain.id,
                    chain_idx: Some(chain_idx as u32),
                    label_seq_id: residue.label_seq_id,
                    residue_name: residue.name.as_u8(),
                    comp_id: residue.comp_id,
                    residue_number: residue.seq_id.unwrap_or(i32::MIN),
                    auth_residue_number: residue.auth_seq_id.unwrap_or(i32::MIN),
                    author_seq_id: residue.author_seq_id.clone(),
                    ins_code: residue.ins_code.unwrap_or(0),
                    het: residue.het,
                    atom_offset,
                    atom_count,
                    has_n,
                    has_ca,
                    has_c,
                    has_o,
                });
            }

            chains.push(ChainIR {
                chain_id: chain.id,
                auth_chain_id: chain.auth_id,
                label_chain_id: chain.label_id,
                pdb_segment: chain.pdb_segment,
                residue_start,
                residue_end: residues.len() as u32,
            });
        }

        Ok(Self {
            model_number: Some(model.num),
            atoms,
            residues,
            chains,
        })
    }
}
