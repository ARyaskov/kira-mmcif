mod support;

use kira_mmcif::{
    AtomName, AtomSet, ChainId, MmCifError, ModelSelect, ProteinIR, ReadOptions, ResidueName,
    StructureFormat, read_bcif_structure, read_structure, read_structure_with_format,
    read_structure_with_options,
};
use support::*;

#[test]
fn parse_basic_structure() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
ATOM C ALA A 1 2.0 3.0 4.0
ATOM O ALA A 1 2.5 3.5 4.5
"
    );
    let f = write_temp_cif(&cif);
    let structure = read_structure(&f.path).expect("read structure");

    assert_eq!(structure.models.len(), 1);
    let model = &structure.models[0];
    assert_eq!(model.num, 1);
    assert_eq!(model.chains.len(), 1);
    let chain = &model.chains[0];
    assert_eq!(chain.id.as_str(), "A");
    assert_eq!(chain.auth_id.as_str(), "A");
    assert_eq!(chain.residues.len(), 1);
    let residue = &chain.residues[0];
    assert_eq!(residue.name, ResidueName::ALA);
    assert_eq!(residue.comp_id.as_str(), "ALA");
    assert_eq!(residue.seq_id, Some(1));
    assert!(!residue.het);
    assert_eq!(residue.atoms.len(), 4);
    assert_eq!(residue.atoms[0].name, AtomName::N);
    assert_eq!(residue.atoms[0].occupancy, 1.0);
}

#[test]
fn model_filter_keeps_only_the_first_model() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 1
ATOM CA ALA A 1 1.1 2.1 3.1 1
ATOM C ALA A 1 1.2 2.2 3.2 2
"
    );
    let f = write_temp_cif(&cif);
    let structure = read_structure(&f.path).expect("read structure");
    let residue = &structure.models[0].chains[0].residues[0];
    let names: Vec<_> = residue.atoms.iter().map(|a| a.name).collect();
    assert_eq!(names, vec![AtomName::N, AtomName::CA]);
}

#[test]
fn first_conformer_of_each_atom_wins() {
    // N has no alternate location, CA exists only as conformer B, and O has
    // both A and B. Every atom must survive exactly once.
    let cif = format!(
        "{HDR}_atom_site.label_alt_id
ATOM N ALA A 1 1.0 2.0 3.0 .
ATOM CA ALA A 1 1.1 2.1 3.1 B
ATOM O ALA A 1 1.3 2.3 3.3 A
ATOM O ALA A 1 9.9 9.9 9.9 B
"
    );
    let f = write_temp_cif(&cif);
    let structure = read_structure(&f.path).expect("read structure");
    let residue = &structure.models[0].chains[0].residues[0];
    let names: Vec<_> = residue.atoms.iter().map(|a| a.name).collect();
    assert_eq!(names, vec![AtomName::N, AtomName::CA, AtomName::O]);
    let o = residue.atom(AtomName::O).unwrap();
    assert_eq!(o.altloc, Some(b'A'));
    assert_eq!(o.x, 1.3);
}

#[test]
fn ignores_ligand_hetatm_and_non_backbone() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
HETATM ZN ZN B . 1.5 2.5 3.5
ATOM CB ALA A 1 1.7 2.7 3.7
ATOM C ALA A 1 2.0 3.0 4.0
HETATM O HOH C . 5.0 5.0 5.0
"
    );
    let f = write_temp_cif(&cif);
    let structure = read_structure(&f.path).expect("read structure");

    assert_eq!(structure.models[0].chains.len(), 1);
    let residue = &structure.models[0].chains[0].residues[0];
    assert_eq!(residue.atoms.len(), 2);
    assert_eq!(residue.atoms[0].name, AtomName::N);
    assert_eq!(residue.atoms[1].name, AtomName::C);
}

#[test]
fn residues_are_sorted_by_seq_id() {
    let cif = format!(
        "{HDR}ATOM N GLY A 2 1.0 2.0 3.0
ATOM CA GLY A 2 1.1 2.1 3.1
ATOM N ALA A 1 1.2 2.2 3.2
ATOM CA ALA A 1 1.3 2.3 3.3
"
    );
    let f = write_temp_cif(&cif);
    let structure = read_structure(&f.path).expect("read structure");

    let residues = &structure.models[0].chains[0].residues;
    assert_eq!(residues.len(), 2);
    assert_eq!(residues[0].seq_id, Some(1));
    assert_eq!(residues[1].seq_id, Some(2));
}

#[test]
fn protein_ir_adapter_smoke() {
    let cif = format!(
        "{HDR}_atom_site.auth_seq_id
_atom_site.B_iso_or_equiv
ATOM N ALA A 1 1.0 2.0 3.0 13 91.5
ATOM CA ALA A 1 1.5 2.5 3.5 13 91.5
ATOM C ALA A 1 2.0 3.0 4.0 13 91.5
ATOM O ALA A 1 2.5 3.5 4.5 13 91.5
"
    );
    let f = write_temp_cif(&cif);
    let structure = read_structure(&f.path).expect("read structure");
    let ir = ProteinIR::try_from(&structure).expect("protein ir");

    assert_eq!(ir.chains.len(), 1);
    assert_eq!(ir.residues.len(), 1);
    assert_eq!(ir.atoms.len(), 4);
    assert_eq!(ir.atoms.atom_kind, vec![0, 1, 2, 3]);
    assert_eq!(ir.atoms.b_factor, vec![91.5; 4]);
    assert_eq!(ir.residues[0].residue_number, 1);
    assert_eq!(ir.residues[0].auth_residue_number, 13);
    assert_eq!(ir.residues[0].comp_id.as_str(), "ALA");
    // half-open range
    assert_eq!(ir.chains[0].residue_start, 0);
    assert_eq!(ir.chains[0].residue_end, 1);
    assert_eq!(ir.chains[0].residue_count(), 1);
    assert_eq!(ir.chain_sequence(&ir.chains[0]), "A");
}

#[test]
fn parse_binary_cif_with_unified_api() {
    let bcif = build_atom_site_bcif();
    let f = write_temp_bcif(&bcif);

    let structure = read_structure(&f.path).expect("read binary cif");
    assert_eq!(structure.models.len(), 1);
    let residue = &structure.models[0].chains[0].residues[0];
    assert_eq!(residue.name, ResidueName::ALA);
    assert_eq!(residue.seq_id, Some(1));
    assert_eq!(residue.atoms.len(), 4);
    assert_eq!(residue.atoms[0].name, AtomName::N);
}

#[test]
fn parse_binary_cif_with_explicit_format() {
    let bcif = build_atom_site_bcif();
    let f = write_temp_bcif(&bcif);

    let structure =
        read_structure_with_format(&f.path, StructureFormat::Bcif).expect("read binary cif");
    assert_eq!(structure.models[0].chains.len(), 1);
    assert_eq!(
        structure.models[0].chains[0].residues[0].atoms[3].name,
        AtomName::O
    );
}

#[test]
fn parse_binary_cif_with_explicit_reader() {
    let bcif = build_atom_site_bcif();
    let f = write_temp_bcif(&bcif);
    let structure = read_bcif_structure(&f.path).expect("read bcif");

    assert_eq!(structure.models[0].chains.len(), 1);
    assert_eq!(structure.models[0].chains[0].residues.len(), 1);
    assert_eq!(
        structure.models[0].chains[0].residues[0].name,
        ResidueName::ALA
    );
}

#[test]
fn multi_char_chain_id_is_accepted() {
    let cif = format!(
        "{HDR}ATOM N ALA AA 1 1.0 2.0 3.0
ATOM CA ALA AA 1 1.5 2.5 3.5
ATOM N GLY BB 1 2.0 3.0 4.0
"
    );
    let f = write_temp_cif(&cif);
    let s = read_structure(&f.path).expect("read");
    let chains = &s.models[0].chains;
    assert_eq!(chains.len(), 2);
    assert_eq!(chains[0].id, ChainId::from_label_asym_id("AA").unwrap());
    assert_eq!(chains[1].id, ChainId::from_label_asym_id("BB").unwrap());
    assert_ne!(
        ChainId::from_label_asym_id("A").unwrap(),
        ChainId::from_label_asym_id("a").unwrap(),
        "case is preserved"
    );
}

#[test]
fn case_insensitive_keywords_and_tags() {
    let cif = r#"DATA_test
LOOP_
_ATOM_SITE.GROUP_PDB
_ATOM_SITE.LABEL_ATOM_ID
_ATOM_SITE.LABEL_COMP_ID
_ATOM_SITE.LABEL_ASYM_ID
_ATOM_SITE.LABEL_SEQ_ID
_ATOM_SITE.CARTN_X
_ATOM_SITE.CARTN_Y
_ATOM_SITE.CARTN_Z
ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    assert_eq!(s.models[0].chains.len(), 1);
    assert_eq!(s.models[0].chains[0].residues[0].atoms.len(), 2);
}

#[test]
fn quoted_strings_with_inner_quote() {
    // `'O5'-link'` is one quoted token: a quote only closes the string when
    // whitespace or a comment follows it.
    let cif = format!("{HDR}ATOM N 'O5'-link' A 1 1.0 2.0 3.0\n");
    let f = write_temp_cif(&cif);
    let s = read_structure(&f.path).expect("read");
    let res = &s.models[0].chains[0].residues[0];
    assert_eq!(res.name, ResidueName::UNK);
    assert_eq!(res.comp_id.as_str(), "O5'-link");
}

#[test]
fn model_filter_accepts_one_dot_zero_and_padded() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 01
ATOM CA ALA A 1 1.5 2.5 3.5 1.000
ATOM C ALA A 1 2.0 3.0 4.0 2
"
    );
    let f = write_temp_cif(&cif);
    let s = read_structure(&f.path).expect("read");
    let res = &s.models[0].chains[0].residues[0];
    // 01 and 1.000 are model 1; 2 is a different model.
    assert_eq!(res.atoms.len(), 2);
}

#[test]
fn seq_id_dot_is_none() {
    let cif = format!(
        "{HDR}ATOM N ALA A . 1.0 2.0 3.0
ATOM CA ALA A . 1.5 2.5 3.5
"
    );
    let f = write_temp_cif(&cif);
    let s = read_structure(&f.path).expect("read");
    let res = &s.models[0].chains[0].residues[0];
    assert_eq!(res.seq_id, None);
    assert_eq!(res.atoms.len(), 2);
}

#[test]
fn empty_or_non_mmcif_input_is_an_error() {
    let f = write_temp_cif("");
    assert!(read_structure(&f.path).is_err());
}

#[test]
fn missing_atom_site_loop_is_an_error() {
    let cif = "data_test\n_some.other_value foo\n";
    let f = write_temp_cif(cif);
    let result = read_structure(&f.path);
    assert!(matches!(
        result,
        Err(MmCifError::MissingField("_atom_site"))
    ));
}

#[test]
fn comment_in_data_is_ignored() {
    let cif = "data_test
# header comment
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
# a comment between the tags and the rows
ATOM N ALA A 1 1.0 2.0 3.0 # trailing comment
";
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    assert_eq!(s.models[0].chains[0].residues[0].atoms.len(), 1);
}

#[test]
fn options_select_model_and_atom_set() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 1
ATOM CB ALA A 1 1.1 2.1 3.1 1
ATOM N ALA A 1 7.0 7.0 7.0 2
"
    );
    let f = write_temp_cif(&cif);

    let opts = ReadOptions::default()
        .model(ModelSelect::Number(2))
        .atoms(AtomSet::BackboneCb);
    let parsed = read_structure_with_options(&f.path, &opts).expect("read");
    let res = &parsed.structure.models[0].chains[0].residues[0];
    assert_eq!(res.atoms.len(), 1);
    assert_eq!(res.atoms[0].x, 7.0);

    let all = read_structure_with_options(
        &f.path,
        &ReadOptions::default()
            .model(ModelSelect::All)
            .atoms(AtomSet::BackboneCb),
    )
    .expect("read");
    assert_eq!(all.structure.models.len(), 2);
    assert_eq!(all.structure.models[0].chains[0].residues[0].atoms.len(), 2);
    assert!(matches!(
        ProteinIR::try_from(&all.structure),
        Err(MmCifError::InvalidModelCount(2))
    ));
}

#[test]
fn bcif_msgpack_huge_header_does_not_oom() {
    // Map header claims four billion entries but the stream is empty: this must
    // fail fast without allocating gigabytes.
    let mut bytes = vec![0xdfu8]; // map32
    bytes.extend_from_slice(&u32::MAX.to_be_bytes());
    let f = write_temp_bcif(&bytes);
    assert!(read_bcif_structure(&f.path).is_err());
}

#[test]
fn bcif_rle_bomb_rejected() {
    let huge = i32::MAX / 2;
    let mut run_data = Vec::new();
    run_data.extend_from_slice(&0i32.to_le_bytes());
    run_data.extend_from_slice(&huge.to_le_bytes());

    let rle_encoded = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![
                msg_map(vec![
                    ("kind", Msg::Str("RunLength".to_string())),
                    ("srcType", Msg::Int(3)),
                    ("srcSize", Msg::Int(1)),
                ]),
                msg_map(vec![
                    ("kind", Msg::Str("ByteArray".to_string())),
                    ("type", Msg::Int(3)),
                ]),
            ]),
        ),
        ("data", Msg::Bin(run_data)),
    ]);

    let buf = build_bcif(1, vec![("label_atom_id", rle_encoded)]);
    let f = write_temp_bcif(&buf);

    let result = read_bcif_structure(&f.path);
    assert!(
        matches!(result, Err(MmCifError::ResourceLimit(_))),
        "expected ResourceLimit, got {result:?}"
    );
}

#[test]
fn bcif_unterminated_stream_errors() {
    // fixstr says five characters but only two are present.
    let bytes = vec![0xa5, b'A', b'B'];
    let f = write_temp_bcif(&bytes);
    let result = read_bcif_structure(&f.path);
    assert!(matches!(result, Err(MmCifError::Parse(_))));
}
