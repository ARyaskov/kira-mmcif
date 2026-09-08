//! Mapping from chemical component ids to their standard parent residue.
//!
//! PDB entries write modified residues as `HETATM` rows carrying a numeric
//! `label_seq_id`: selenomethionine (`MSE`), phosphoserine (`SEP`),
//! hydroxyproline (`HYP`) and so on. Dropping them, as a naive
//! `group_PDB == "ATOM"` filter does, punches holes into the middle of chains.
//! The table below covers the components that account for the overwhelming
//! majority of modified polymer residues in the PDB, mirroring the
//! `mon_nstd_parent_comp_id` relation of the chemical component dictionary.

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
    let parent = match comp_id {
        // Selenium / sulfur substitutions
        b"MSE" | b"MHO" | b"MSO" | b"OMT" | b"FME" | b"SME" | b"CXM" | b"MME" => R::MET,
        // Cysteine derivatives (oxidised, alkylated, metal-bound)
        b"CSO" | b"CME" | b"CSD" | b"OCS" | b"CAS" | b"CSX" | b"SMC" | b"YCM" | b"CSS" | b"SNC"
        | b"CAF" | b"CSW" | b"SCH" | b"SCY" | b"CMT" | b"CY3" | b"CSR" | b"OCY" | b"CZZ"
        | b"CSU" | b"NPH" | b"C5C" => R::CYS,
        // Lysine derivatives (methylated, carbamylated, cross-linked)
        b"KCX" | b"LLP" | b"MLY" | b"M3L" | b"ALY" | b"MLZ" | b"M2L" | b"KPI" | b"LYZ" | b"LYN"
        | b"LYR" | b"KYQ" | b"6CL" | b"SLZ" | b"FAK" | b"DM0" => R::LYS,
        // Serine derivatives
        b"SEP" | b"SAC" | b"OAS" | b"SVA" | b"MIS" | b"SBL" | b"SET" | b"S1H" => R::SER,
        // Threonine derivatives
        b"TPO" | b"ALO" | b"BMT" | b"TH5" | b"TPQ" | b"THC" => R::THR,
        // Tyrosine derivatives
        b"PTR" | b"TYS" | b"TYI" | b"IYR" | b"NIY" | b"TYQ" | b"PAQ" | b"YOF" | b"DAH" | b"3MY"
        | b"TY2" => R::TYR,
        // Histidine derivatives
        b"HIC" | b"MHS" | b"NEP" | b"HIP" | b"HID" | b"HIE" | b"H2P" | b"3AH" | b"NZH" => R::HIS,
        // Proline derivatives
        b"HYP" | b"3HP" | b"4HP" | b"HY3" | b"DPL" | b"PRS" => R::PRO,
        // Glutamate / glutamine derivatives
        b"CGU" | b"PCA" | b"GMA" | b"GGL" | b"5HP" | b"GLZ" => R::GLU,
        b"MEQ" | b"GHP" | b"QMM" => R::GLN,
        // Aspartate / asparagine derivatives
        b"ASQ" | b"BHD" | b"PHD" | b"ASB" | b"ASA" | b"ASL" | b"ASK" => R::ASP,
        b"MEN" | b"SNN" | b"AHB" => R::ASN,
        // Arginine derivatives
        b"AGM" | b"ARM" | b"ARO" | b"HAR" | b"HMR" | b"2MR" | b"DA2" | b"OMH" => R::ARG,
        // Tryptophan derivatives
        b"TRQ" | b"TRN" | b"TRO" | b"TRF" | b"TRW" | b"TPL" | b"HTR" | b"LTR" | b"FTR" => R::TRP,
        // Phenylalanine derivatives
        b"PHI" | b"PHL" | b"MEA" | b"HPQ" | b"4PH" | b"PFF" | b"PHA" | b"BIF" => R::PHE,
        // Alanine derivatives and small non-standard residues
        b"ABA" | b"AIB" | b"BAL" | b"DHA" | b"ORN" | b"NAL" | b"MAA" | b"CHA" | b"AYA" | b"FLA"
        | b"TIH" | b"SEG" => R::ALA,
        // Glycine derivatives
        b"GL3" | b"SAR" | b"MPQ" | b"NMC" | b"GLQ" | b"CHG" | b"IGL" => R::GLY,
        // Leucine / isoleucine / valine derivatives
        b"MLE" | b"NLE" | b"LEF" | b"BUG" | b"CLE" | b"MLL" => R::LEU,
        b"ILX" | b"IIL" | b"7JA" => R::ILE,
        b"MVA" | b"NVA" | b"DIV" | b"BUC" | b"FVA" => R::VAL,
        // Selenocysteine written as a modification
        b"CSE" | b"SEC" => R::SEC,
        // D-amino acids
        b"DAL" => R::ALA,
        b"DAR" => R::ARG,
        b"DSG" => R::ASN,
        b"DAS" => R::ASP,
        b"DCY" => R::CYS,
        b"DGN" => R::GLN,
        b"DGL" => R::GLU,
        b"DHI" => R::HIS,
        b"DIL" => R::ILE,
        b"DLE" => R::LEU,
        b"DLY" => R::LYS,
        b"MED" => R::MET,
        b"DPN" => R::PHE,
        b"DPR" => R::PRO,
        b"DSN" => R::SER,
        b"DTH" => R::THR,
        b"DTR" => R::TRP,
        b"DTY" => R::TYR,
        b"DVA" => R::VAL,
        // Explicit unknowns are still polymer residues.
        b"UNK" | b"GLX" | b"ASX" | b"XAA" => R::UNK,
        _ => return None,
    };
    Some(parent)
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
