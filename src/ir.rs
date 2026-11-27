use crate::model::{AtomName, AuthorSeqId, ChainId, CompId, Structure};

/// Flat, cache-friendly view of a single model. This is the stable contract for
/// downstream analysis pipelines.
#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ProteinIR {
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
    /// `B_iso_or_equiv`, which is where predictors write pLDDT.
    pub b_factor: Vec<f32>,
    pub occupancy: Vec<f32>,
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
    pub residue_start: u32,
    pub residue_end: u32,
}

impl ChainIR {
    pub fn residue_count(&self) -> u32 {
        self.residue_end.saturating_sub(self.residue_start)
    }
}

impl ProteinIR {
    /// One-letter sequence of a chain, `X` for unknown residues.
    pub fn chain_sequence(&self, chain: &ChainIR) -> String {
        (chain.residue_start..chain.residue_end)
            .filter_map(|i| self.residues.get(i as usize))
            .map(|r| crate::ResidueName::from_index(r.residue_name).one_letter() as char)
            .collect()
    }
}

impl TryFrom<&Structure> for ProteinIR {
    type Error = crate::error::MmCifError;

    fn try_from(structure: &Structure) -> Result<Self, Self::Error> {
        if structure.models.len() != 1 {
            return Err(crate::error::MmCifError::InvalidModelCount(
                structure.models.len(),
            ));
        }
        let model = &structure.models[0];
        let atom_total = structure.atom_count();
        let residue_total = structure.residue_count();

        let mut atoms = AtomSoA {
            x: Vec::with_capacity(atom_total),
            y: Vec::with_capacity(atom_total),
            z: Vec::with_capacity(atom_total),
            residue_idx: Vec::with_capacity(atom_total),
            atom_kind: Vec::with_capacity(atom_total),
            altloc: Vec::with_capacity(atom_total),
            b_factor: Vec::with_capacity(atom_total),
            occupancy: Vec::with_capacity(atom_total),
        };
        let mut residues = Vec::with_capacity(residue_total);
        let mut chains = Vec::with_capacity(model.chains.len());

        for chain in &model.chains {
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
                    atoms.b_factor.push(atom.b_factor);
                    atoms.occupancy.push(atom.occupancy);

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
                residue_start,
                residue_end: residues.len() as u32,
            });
        }

        Ok(Self {
            atoms,
            residues,
            chains,
        })
    }
}
