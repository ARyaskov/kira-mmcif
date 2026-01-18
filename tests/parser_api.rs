use std::fs;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use kira_mmcif::{read_structure, AtomName, ProteinIR, ResidueName};

fn write_temp_cif(contents: &str) -> PathBuf {
    let mut path = std::env::temp_dir();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("time")
        .as_nanos();
    path.push(format!("kira_mmcif_test_{nanos}.cif"));
    fs::write(&path, contents).expect("write temp cif");
    path
}

#[test]
fn parse_basic_structure() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
ATOM C ALA A 1 2.0 3.0 4.0
ATOM O ALA A 1 2.5 3.5 4.5
"#;
    let path = write_temp_cif(cif);
    let structure = read_structure(&path).expect("read structure");

    assert_eq!(structure.models.len(), 1);
    let model = &structure.models[0];
    assert_eq!(model.chains.len(), 1);
    let chain = &model.chains[0];
    assert_eq!(chain.residues.len(), 1);
    let residue = &chain.residues[0];
    assert_eq!(residue.name, ResidueName::ALA);
    assert_eq!(residue.seq_id, 1);
    assert_eq!(residue.atoms.len(), 4);
    assert_eq!(residue.atoms[0].name, AtomName::N);
}

#[test]
fn filters_altloc_and_model() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 . 1
ATOM CA ALA A 1 1.1 2.1 3.1 B 1
ATOM C ALA A 1 1.2 2.2 3.2 A 2
ATOM O ALA A 1 1.3 2.3 3.3 A 1
"#;
    let path = write_temp_cif(cif);
    let structure = read_structure(&path).expect("read structure");

    let residue = &structure.models[0].chains[0].residues[0];
    let names: Vec<_> = residue.atoms.iter().map(|a| a.name).collect();
    assert_eq!(names, vec![AtomName::N, AtomName::O]);
}

#[test]
fn ignores_hetatm_and_non_backbone() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A 1 1.0 2.0 3.0
HETATM CA ALA A 1 1.5 2.5 3.5
ATOM CB ALA A 1 1.7 2.7 3.7
ATOM C ALA A 1 2.0 3.0 4.0
"#;
    let path = write_temp_cif(cif);
    let structure = read_structure(&path).expect("read structure");

    let residue = &structure.models[0].chains[0].residues[0];
    assert_eq!(residue.atoms.len(), 2);
    assert_eq!(residue.atoms[0].name, AtomName::N);
    assert_eq!(residue.atoms[1].name, AtomName::C);
}

#[test]
fn residues_are_sorted_by_seq_id() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N GLY A 2 1.0 2.0 3.0
ATOM CA GLY A 2 1.1 2.1 3.1
ATOM N ALA A 1 1.2 2.2 3.2
ATOM CA ALA A 1 1.3 2.3 3.3
"#;
    let path = write_temp_cif(cif);
    let structure = read_structure(&path).expect("read structure");

    let residues = &structure.models[0].chains[0].residues;
    assert_eq!(residues.len(), 2);
    assert_eq!(residues[0].seq_id, 1);
    assert_eq!(residues[1].seq_id, 2);
}

#[test]
fn protein_ir_adapter_smoke() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
ATOM C ALA A 1 2.0 3.0 4.0
ATOM O ALA A 1 2.5 3.5 4.5
"#;
    let path = write_temp_cif(cif);
    let structure = read_structure(&path).expect("read structure");
    let ir = ProteinIR::try_from(&structure).expect("protein ir");

    assert_eq!(ir.chains.len(), 1);
    assert_eq!(ir.residues.len(), 1);
    assert_eq!(ir.atoms.x.len(), 4);
    assert_eq!(ir.atoms.atom_kind, vec![0, 1, 2, 3]);
}
