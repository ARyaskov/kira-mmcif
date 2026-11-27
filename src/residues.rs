//! Mapping from chemical component ids to their standard parent residue.
//!
//! PDB entries write modified residues as `HETATM` rows carrying a numeric
//! `label_seq_id`: selenomethionine (`MSE`), phosphoserine (`SEP`),
//! hydroxyproline (`HYP`) and so on. Dropping them, as a naive
//! `group_PDB == "ATOM"` filter does, punches holes into the middle of chains.
//! Modified peptide parents come from the versioned wwPDB dictionary snapshot
//! in `ccd_parents.rs`.

use crate::ccd_parents::PARENTS;
use crate::model::ResidueName;

/// Resolves a component id to a standard residue, following the modified
/// residue relation. Returns `None` for ligands, waters and nucleotides.
pub fn standard_parent(comp_id: &str) -> Option<ResidueName> {
    standard_parent_bytes(comp_id.as_bytes())
}

/// Byte-slice form of [`standard_parent`].
pub fn standard_parent_bytes(comp_id: &[u8]) -> Option<ResidueName> {
    use ResidueName as R;
    let direct = R::from_label_comp_id_bytes(comp_id);
    if direct != R::UNK {
        return Some(direct);
    }
    match comp_id {
        b"UNK" | b"GLX" | b"ASX" | b"XAA" => Some(R::UNK),
        _ => PARENTS
            .binary_search_by(|(component, _)| component.cmp(&comp_id))
            .ok()
            .map(|index| PARENTS[index].1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_residues_map_to_themselves() {
        assert_eq!(standard_parent("ALA"), Some(ResidueName::ALA));
        assert_eq!(standard_parent("SEC"), Some(ResidueName::SEC));
        assert_eq!(standard_parent("PYL"), Some(ResidueName::PYL));
    }

    #[test]
    fn common_modifications_resolve() {
        assert_eq!(standard_parent("MSE"), Some(ResidueName::MET));
        assert_eq!(standard_parent("SEP"), Some(ResidueName::SER));
        assert_eq!(standard_parent("TPO"), Some(ResidueName::THR));
        assert_eq!(standard_parent("PTR"), Some(ResidueName::TYR));
        assert_eq!(standard_parent("HYP"), Some(ResidueName::PRO));
        assert_eq!(standard_parent("KCX"), Some(ResidueName::LYS));
        assert_eq!(standard_parent("UNK"), Some(ResidueName::UNK));
    }

    #[test]
    fn ligands_and_waters_do_not_resolve() {
        assert_eq!(standard_parent("HOH"), None);
        assert_eq!(standard_parent("ATP"), None);
        assert_eq!(standard_parent("ZN"), None);
        assert_eq!(standard_parent("HEM"), None);
    }
}
