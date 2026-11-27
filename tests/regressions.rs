//! One test per defect fixed in 0.3.0. Each case was reproduced against 0.2.0
//! before the fix.

mod support;

use kira_mmcif::{
    AtomName, ChainId, MmCifError, ModelSelect, ReadOptions, ResidueName, StructureFormat,
    read_bcif_from_bytes, read_mmcif_from, read_pdb_structure, read_structure,
    read_structure_from_bytes, read_structure_with_options,
};
use support::*;

fn read(cif: &str) -> kira_mmcif::Structure {
    let f = write_temp_cif(cif);
    read_structure(&f.path).expect("read structure")
}

// --- 1. Assembly-style chain ids ------------------------------------------

#[test]
fn assembly_chain_ids_with_dashes_are_read() {
    // Every RCSB biological-assembly file numbers its copies `A-2`, `A-3`, ...
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.1 2.1 3.1
ATOM N ALA A-2 1 4.0 5.0 6.0
ATOM CA ALA A-2 1 4.1 5.1 6.1
"
    );
    let s = read(&cif);
    let ids: Vec<_> = s.models[0]
        .chains
        .iter()
        .map(|c| c.id.as_str().to_string())
        .collect();
    assert_eq!(ids, vec!["A", "A-2"]);
}

#[test]
fn null_chain_id_does_not_abort_the_file() {
    let cif = format!(
        "{HDR}ATOM N ALA ? 1 1.0 2.0 3.0
ATOM CA ALA . 1 1.1 2.1 3.1
"
    );
    let s = read(&cif);
    assert_eq!(s.models[0].chains.len(), 1);
    assert!(s.models[0].chains[0].id.is_empty());
    assert_eq!(s.models[0].chains[0].residues[0].atoms.len(), 2);
}

// --- 2. HETATM polymer residues -------------------------------------------

#[test]
fn selenomethionine_keeps_the_chain_intact() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.0 2.0 3.0
HETATM N MSE A 2 2.0 2.0 3.0
HETATM CA MSE A 2 2.0 2.0 3.0
ATOM N GLY A 3 3.0 2.0 3.0
ATOM CA GLY A 3 3.0 2.0 3.0
"
    );
    let s = read(&cif);
    let residues = &s.models[0].chains[0].residues;
    assert_eq!(residues.len(), 3, "MSE must not leave a hole in the chain");
    assert_eq!(residues[1].name, ResidueName::MET);
    assert_eq!(residues[1].comp_id.as_str(), "MSE", "original id preserved");
    assert!(residues[1].het);
}

#[test]
fn modified_residues_can_be_left_unmapped() {
    let cif = format!("{HDR}HETATM N SEP A 1 1.0 2.0 3.0\n");
    let f = write_temp_cif(&cif);
    let opts = ReadOptions::default().map_modified_residues(false);
    let parsed = read_structure_with_options(&f.path, &opts).expect("read");
    assert_eq!(
        parsed.structure.models[0].chains[0].residues[0].name,
        ResidueName::UNK
    );
}

#[test]
fn hetatm_ligands_and_waters_are_still_dropped() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
HETATM O HOH B . 9.0 9.0 9.0
HETATM O ATP C 1 8.0 8.0 8.0
"
    );
    let s = read(&cif);
    assert_eq!(s.models[0].chains.len(), 1);
    assert_eq!(s.models[0].chains[0].id.as_str(), "A");
}

// --- 3. Multi-member gzip --------------------------------------------------

#[cfg(feature = "gzip")]
#[test]
fn multi_member_gzip_is_read_to_the_end() {
    use std::io::Write;

    let parts = [
        format!("{HDR}ATOM N ALA A 1 1.0 2.0 3.0\n"),
        "ATOM CA ALA A 1 1.5 2.5 3.5\nATOM C ALA A 1 2.0 3.0 4.0\n".to_string(),
    ];
    let mut buf = Vec::new();
    for part in parts {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder.write_all(part.as_bytes()).unwrap();
        buf.extend_from_slice(&encoder.finish().unwrap());
    }

    let f = write_temp("input.cif.gz", &buf);
    let s = read_structure(&f.path).expect("read gz");
    assert_eq!(
        s.models[0].chains[0].residues[0].atoms.len(),
        3,
        "a single-member decoder stops after the first member"
    );
}

// --- 4. Alternate locations ------------------------------------------------

#[test]
fn residue_modelled_only_in_conformer_b_survives() {
    let cif = format!(
        "{HDR}_atom_site.label_alt_id
ATOM N ALA A 1 1.0 2.0 3.0 .
ATOM N SER A 2 2.0 2.0 3.0 B
ATOM CA SER A 2 2.1 2.0 3.0 B
ATOM N SER A 2 2.0 2.0 3.0 C
ATOM N GLY A 3 3.0 2.0 3.0 .
"
    );
    let s = read(&cif);
    let residues = &s.models[0].chains[0].residues;
    assert_eq!(residues.len(), 3);
    assert_eq!(residues[1].name, ResidueName::SER);
    assert_eq!(residues[1].atoms.len(), 2, "B kept once, C discarded");
}

// --- 5. BinaryCIF IntervalQuantization -------------------------------------

#[test]
fn interval_quantization_uses_num_steps_minus_one() {
    // min = 0, max = 3, numSteps = 4 gives sample points 0, 1, 2, 3.
    let quantized = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![
                msg_map(vec![
                    ("kind", Msg::Str("IntervalQuantization".to_string())),
                    ("min", Msg::Int(0)),
                    ("max", Msg::Int(3)),
                    ("numSteps", Msg::Int(4)),
                    ("srcType", Msg::Int(32)),
                ]),
                msg_map(vec![
                    ("kind", Msg::Str("ByteArray".to_string())),
                    ("type", Msg::Int(3)),
                ]),
            ]),
        ),
        ("data", Msg::Bin(i32_bytes(&[0, 1, 2, 3]))),
    ]);

    let bytes = build_bcif(
        4,
        vec![
            ("group_PDB", build_string_array_encoded(&["ATOM"; 4])),
            (
                "label_atom_id",
                build_string_array_encoded(&["N", "CA", "C", "O"]),
            ),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 4])),
            ("label_asym_id", build_string_array_encoded(&["A"; 4])),
            ("label_seq_id", build_int_encoded(&[1, 1, 1, 1])),
            ("Cartn_x", quantized),
            ("Cartn_y", build_float_encoded(&[0.0; 4])),
            ("Cartn_z", build_float_encoded(&[0.0; 4])),
        ],
    );

    let parsed = read_bcif_from_bytes(&bytes, &ReadOptions::default()).expect("read");
    let xs: Vec<f32> = parsed.structure.models[0].chains[0].residues[0]
        .atoms
        .iter()
        .map(|a| a.x)
        .collect();
    assert_eq!(xs, vec![0.0, 1.0, 2.0, 3.0]);
}

// --- 6. Quoted values that look like CIF keywords --------------------------

#[test]
fn quoted_value_starting_with_underscore_does_not_end_the_loop() {
    let cif = "data_test
loop_
_atom_site.label_comp_id
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ALA ATOM N A 1 1.0 2.0 3.0
'_XYZ' ATOM CA A 2 1.0 2.0 3.0
ALA ATOM C A 3 1.0 2.0 3.0
";
    let s = read(cif);
    assert_eq!(
        s.models[0].chains[0].residues.len(),
        3,
        "rows after a quoted underscore value were dropped"
    );
}

#[test]
fn semicolon_text_block_is_a_value_not_a_terminator() {
    let cif = "data_test
loop_
_atom_site.label_comp_id
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
;loop_
;
ATOM N A 1 1.0 2.0 3.0
ALA ATOM CA A 2 1.0 2.0 3.0
";
    let s = read(cif);
    assert_eq!(s.models[0].chains[0].residues.len(), 2);
}

// --- 7/8. In-memory entry points -------------------------------------------

#[test]
fn buffers_can_be_read_without_touching_the_filesystem() {
    let cif = format!("{HDR}ATOM N ALA A 1 1.0 2.0 3.0\n");
    let opts = ReadOptions::default();

    let from_bytes = read_structure_from_bytes(cif.as_bytes(), &opts).expect("sniffed");
    assert_eq!(from_bytes.structure.atom_count(), 1);

    let from_reader = read_mmcif_from(cif.as_bytes(), &opts).expect("reader");
    assert_eq!(from_reader.structure.atom_count(), 1);

    let bcif = build_atom_site_bcif();
    let from_bcif = read_structure_from_bytes(&bcif, &opts).expect("bcif buffer");
    assert_eq!(from_bcif.structure.atom_count(), 4);
}

// --- 9. Author numbering, insertion codes, B-factors ------------------------

#[test]
fn author_numbering_and_b_factors_survive() {
    let cif = format!(
        "{HDR}_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.occupancy
_atom_site.B_iso_or_equiv
ATOM N ALA A 1 1.0 2.0 3.0 H 100 A 0.75 88.25
ATOM CA ALA A 1 1.1 2.1 3.1 H 100 A 0.75 88.25
"
    );
    let s = read(&cif);
    let chain = &s.models[0].chains[0];
    assert_eq!(chain.id.as_str(), "A");
    assert_eq!(chain.auth_id.as_str(), "H");
    let residue = &chain.residues[0];
    assert_eq!(residue.seq_id, Some(1));
    assert_eq!(residue.auth_seq_id, Some(100));
    assert_eq!(residue.ins_code, Some(b'A'));
    assert_eq!(residue.atoms[0].b_factor, 88.25);
    assert_eq!(residue.atoms[0].occupancy, 0.75);
}

#[test]
fn insertion_codes_separate_residues() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_ins_code
ATOM N ALA A 100 1.0 2.0 3.0 ?
ATOM N GLY A 100 2.0 2.0 3.0 A
ATOM N SER A 100 3.0 2.0 3.0 B
"
    );
    let s = read(&cif);
    let residues = &s.models[0].chains[0].residues;
    assert_eq!(
        residues.len(),
        3,
        "100, 100A and 100B are distinct residues"
    );
    assert_eq!(residues[0].ins_code, None);
    assert_eq!(residues[1].ins_code, Some(b'A'));
    assert_eq!(residues[2].ins_code, Some(b'B'));
}

// --- 10. Legacy PDB --------------------------------------------------------

#[test]
fn legacy_pdb_is_read() {
    let mut text = String::from("HEADER    TEST\n");
    text.push_str(&pdb_atom(
        "ATOM", 1, "N", ' ', "ALA", 'A', "1", ' ', 1.0, 2.0, 3.0, 1.0, 10.5,
    ));
    text.push_str(&pdb_atom(
        "ATOM", 2, "CA", ' ', "ALA", 'A', "1", ' ', 1.5, 2.5, 3.5, 1.0, 10.5,
    ));
    text.push_str(&pdb_atom(
        "ATOM", 3, "CB", ' ', "ALA", 'A', "1", ' ', 1.7, 2.7, 3.7, 1.0, 10.5,
    ));
    text.push_str(&pdb_atom(
        "HETATM", 4, "N", ' ', "MSE", 'A', "2", ' ', 2.0, 3.0, 4.0, 1.0, 12.0,
    ));
    text.push_str(&pdb_atom(
        "HETATM", 5, "O", ' ', "HOH", 'W', "1", ' ', 9.0, 9.0, 9.0, 1.0, 30.0,
    ));
    text.push_str("TER\nEND\n");

    let f = write_temp_pdb(&text);
    let s = read_pdb_structure(&f.path).expect("read pdb");
    let chains = &s.models[0].chains;
    assert_eq!(chains.len(), 1, "water chain is not a polymer");
    assert_eq!(chains[0].id.as_str(), "A");
    let residues = &chains[0].residues;
    assert_eq!(residues.len(), 2);
    assert_eq!(residues[0].atoms.len(), 2, "CB is not in the default set");
    assert_eq!(residues[0].atoms[0].b_factor, 10.5);
    assert_eq!(residues[1].name, ResidueName::MET);
}

#[test]
fn pdb_models_and_hybrid36_numbering() {
    let mut text = String::new();
    text.push_str("MODEL        1\n");
    text.push_str(&pdb_atom(
        "ATOM", 1, "CA", ' ', "ALA", 'A', "A000", ' ', 1.0, 1.0, 1.0, 1.0, 0.0,
    ));
    text.push_str("ENDMDL\nMODEL        2\n");
    text.push_str(&pdb_atom(
        "ATOM", 2, "CA", ' ', "ALA", 'A', "A000", ' ', 9.0, 9.0, 9.0, 1.0, 0.0,
    ));
    text.push_str("ENDMDL\nEND\n");

    let f = write_temp_pdb(&text);
    let s = read_pdb_structure(&f.path).expect("read pdb");
    assert_eq!(s.models.len(), 1);
    let residue = &s.models[0].chains[0].residues[0];
    assert_eq!(residue.seq_id, Some(10000), "hybrid-36 residue number");
    assert_eq!(residue.atoms[0].x, 1.0, "only the first model is kept");
}

#[test]
fn pdb_is_detected_from_content() {
    let mut text = String::from("REMARK generated by a tool that ignores extensions\n");
    text.push_str(&pdb_atom(
        "ATOM", 1, "CA", ' ', "GLY", 'A', "1", ' ', 0.0, 0.0, 0.0, 1.0, 0.0,
    ));
    let f = write_temp("model.txt", text.as_bytes());
    let s = read_structure(&f.path).expect("sniffed as pdb");
    assert_eq!(s.atom_count(), 1);
}

// --- 11. Residue grouping --------------------------------------------------

#[test]
fn rows_of_one_residue_split_across_the_file_rejoin() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
ATOM N GLY A 2 2.0 2.0 3.0
ATOM CA ALA A 1 1.1 2.0 3.0
"
    );
    let s = read(&cif);
    let residues = &s.models[0].chains[0].residues;
    assert_eq!(residues.len(), 2, "no duplicate ALA 1");
    assert_eq!(residues[0].seq_id, Some(1));
    assert_eq!(residues[0].atoms.len(), 2);
}

// --- 12. Coordinate parsing ------------------------------------------------

#[test]
fn coordinates_round_trip_exactly() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 -12.345 0.001 99999.999
ATOM CA ALA A 1 1e2 -2.5E-2 +3.75
"
    );
    let s = read(&cif);
    let atoms = &s.models[0].chains[0].residues[0].atoms;
    assert_eq!(atoms[0].x, -12.345f32);
    assert_eq!(atoms[0].y, 0.001f32);
    assert_eq!(atoms[0].z, 99999.999f32);
    assert_eq!(atoms[1].x, 100.0f32);
    assert_eq!(atoms[1].y, -0.025f32);
    assert_eq!(atoms[1].z, 3.75f32);
}

// --- 15. Non-looped _atom_site ---------------------------------------------

#[test]
fn single_row_atom_site_without_a_loop() {
    let cif = "data_test
_atom_site.group_PDB ATOM
_atom_site.label_atom_id CA
_atom_site.label_comp_id ALA
_atom_site.label_asym_id A
_atom_site.label_seq_id 1
_atom_site.Cartn_x 1.0
_atom_site.Cartn_y 2.0
_atom_site.Cartn_z 3.0
";
    let s = read(cif);
    let residue = &s.models[0].chains[0].residues[0];
    assert_eq!(residue.name, ResidueName::ALA);
    assert_eq!(residue.atoms.len(), 1);
    assert_eq!(residue.atoms[0].name, AtomName::CA);
}

// --- 16. Data blocks and model numbering -----------------------------------

#[test]
fn only_the_first_data_block_is_read() {
    let second = HDR.replacen("data_test", "data_second", 1);
    let cif = format!("{HDR}ATOM N ALA A 1 1.0 2.0 3.0\n{second}ATOM N GLY B 1 4.0 5.0 6.0\n");
    let s = read(&cif);
    assert_eq!(s.models[0].chains.len(), 1);
    assert_eq!(s.models[0].chains[0].id.as_str(), "A");
}

#[test]
fn models_numbered_from_zero_are_not_dropped() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 0
ATOM CA ALA A 1 1.1 2.1 3.1 0
ATOM N ALA A 1 9.0 9.0 9.0 1
"
    );
    let s = read(&cif);
    assert_eq!(s.models.len(), 1);
    assert_eq!(s.models[0].num, 0);
    assert_eq!(s.models[0].chains[0].residues[0].atoms.len(), 2);
}

#[test]
fn a_single_model_numbered_seven_is_kept() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 7
"
    );
    let s = read(&cif);
    assert_eq!(s.atom_count(), 1);
    assert_eq!(s.models[0].num, 7);
}

// --- 17. Lenient reading, warnings, line numbers ---------------------------

#[test]
fn a_bad_row_does_not_lose_the_rest_of_the_file() {
    let cif = format!(
        "{HDR}ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 ? ? ?
ATOM C ALA A 1 2.0 3.0 4.0
"
    );
    let f = write_temp_cif(&cif);

    let parsed = read_structure_with_options(&f.path, &ReadOptions::default()).expect("lenient");
    assert_eq!(parsed.structure.atom_count(), 2);
    assert_eq!(parsed.warnings.len(), 1);
    assert_eq!(parsed.warnings[0].line, Some(12));

    let strict = read_structure_with_options(&f.path, &ReadOptions::strict());
    match strict {
        Err(err @ MmCifError::Parse(_)) => assert_eq!(err.line(), Some(12)),
        other => panic!("expected a located parse error, got {other:?}"),
    }
}

#[test]
fn error_variants_can_be_matched_with_a_wildcard() {
    // `MmCifError` is `#[non_exhaustive]`, so this is the only sound shape.
    let f = write_temp_cif("data_test\n");
    match read_structure(&f.path) {
        Err(MmCifError::MissingField(name)) => assert_eq!(name, "_atom_site"),
        other => panic!("unexpected {other:?}"),
    }
}

// --- 18. Format sniffing ---------------------------------------------------

#[test]
fn format_is_decided_by_content_not_extension() {
    let bcif = build_atom_site_bcif();
    for name in ["structure.dat", "structure.cif", "structure.pdb"] {
        let f = write_temp(name, &bcif);
        let s = read_structure(&f.path).expect("sniffed as bcif");
        assert_eq!(s.atom_count(), 4);
    }

    assert_eq!(StructureFormat::sniff(&bcif), Some(StructureFormat::Bcif));
    assert_eq!(
        StructureFormat::sniff(b"data_x\n_atom_site.id 1\n"),
        Some(StructureFormat::Mmcif)
    );
    assert_eq!(
        StructureFormat::sniff(b"HEADER    HYDROLASE\n"),
        Some(StructureFormat::Pdb)
    );
    assert_eq!(StructureFormat::sniff(b"random noise\n"), None);
}

// --- 19. Cheap skipping of unrelated categories ----------------------------

#[test]
fn other_loops_are_skipped_without_being_interpreted() {
    let cif = format!(
        "data_test
loop_
_atom_site_anisotrop.id
_atom_site_anisotrop.U[1][1]
1 0.1
2 0.2
#
{}ATOM N ALA A 1 1.0 2.0 3.0
",
        HDR.replacen("data_test\n", "", 1)
    );
    let s = read(&cif);
    assert_eq!(s.atom_count(), 1);
}

#[test]
fn hash_inside_a_token_is_not_a_comment() {
    // A comment must be preceded by whitespace, so `AL#A` is one token.
    let cif = format!(
        "{HDR}ATOM N AL#A A 1 1.0 2.0 3.0
ATOM CA ALA A 2 1.5 2.5 3.5
"
    );
    let s = read(&cif);
    let residues = &s.models[0].chains[0].residues;
    assert_eq!(
        residues.len(),
        2,
        "the row must not be shifted by one column"
    );
    assert_eq!(residues[0].comp_id.as_str(), "AL#A");
    assert_eq!(residues[0].name, ResidueName::UNK);
}

// --- 21. Non-standard residues ---------------------------------------------

#[test]
fn selenocysteine_and_pyrrolysine_are_standard() {
    let cif = format!(
        "{HDR}ATOM CA SEC A 1 1.0 2.0 3.0
ATOM CA PYL A 2 2.0 2.0 3.0
"
    );
    let s = read(&cif);
    let residues = &s.models[0].chains[0].residues;
    assert_eq!(residues[0].name, ResidueName::SEC);
    assert_eq!(residues[1].name, ResidueName::PYL);
    assert_eq!(ResidueName::SEC.one_letter(), b'U');
    assert_eq!(ResidueName::PYL.one_letter(), b'O');
}

// --- 22. serde -------------------------------------------------------------

#[cfg(feature = "serde")]
#[test]
fn chain_ids_serialise_as_strings() {
    let id = ChainId::from_label_asym_id("A-2").unwrap();
    let json = serde_json::to_string(&id).unwrap();
    assert_eq!(json, "\"A-2\"");
    let back: ChainId = serde_json::from_str(&json).unwrap();
    assert_eq!(back, id);
}

#[cfg(not(feature = "serde"))]
#[test]
fn chain_ids_render_as_strings() {
    let id = ChainId::from_label_asym_id("A-2").unwrap();
    assert_eq!(id.to_string(), "A-2");
}

// --- BinaryCIF parity with the text reader ---------------------------------

#[test]
fn bcif_applies_the_same_filters_as_mmcif() {
    let bytes = build_bcif(
        6,
        vec![
            (
                "group_PDB",
                build_string_array_encoded(&["ATOM", "ATOM", "HETATM", "HETATM", "HETATM", "ATOM"]),
            ),
            (
                "label_atom_id",
                build_string_array_encoded(&["N", "CA", "N", "CA", "O", "N"]),
            ),
            (
                "label_comp_id",
                build_string_array_encoded(&["ALA", "ALA", "MSE", "MSE", "HOH", "GLY"]),
            ),
            (
                "label_asym_id",
                build_string_array_encoded(&["A", "A", "A", "A", "B", "A"]),
            ),
            ("label_seq_id", build_int_encoded(&[1, 1, 2, 2, 0, 3])),
            (
                "auth_asym_id",
                build_string_array_encoded(&["H", "H", "H", "H", "W", "H"]),
            ),
            ("auth_seq_id", build_int_encoded(&[10, 10, 11, 11, 500, 12])),
            (
                "Cartn_x",
                build_float_encoded(&[1.0, 1.1, 2.0, 2.1, 9.0, 3.0]),
            ),
            ("Cartn_y", build_float_encoded(&[0.0; 6])),
            ("Cartn_z", build_float_encoded(&[0.0; 6])),
            (
                "B_iso_or_equiv",
                build_float_encoded(&[80.0, 80.0, 70.0, 70.0, 30.0, 60.0]),
            ),
        ],
    );

    let parsed = read_bcif_from_bytes(&bytes, &ReadOptions::default()).expect("read");
    let model = &parsed.structure.models[0];
    // HOH landed in chain B and must be gone entirely.
    assert_eq!(model.chains.len(), 1);
    assert_eq!(model.chains[0].auth_id.as_str(), "H");
    let residues = &model.chains[0].residues;
    assert_eq!(residues.len(), 3);
    assert_eq!(residues[1].name, ResidueName::MET);
    assert_eq!(residues[1].auth_seq_id, Some(11));
    assert_eq!(residues[0].atoms[0].b_factor, 80.0);
}

#[test]
fn bcif_masked_values_become_missing() {
    let masked_seq = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(3)),
            ])]),
        ),
        ("data", Msg::Bin(i32_bytes(&[0, 0]))),
    ]);
    let mask = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(4)),
            ])]),
        ),
        ("data", Msg::Bin(vec![1u8, 1u8])),
    ]);

    let columns = vec![
        ("group_PDB", build_string_array_encoded(&["ATOM", "ATOM"])),
        ("label_atom_id", build_string_array_encoded(&["N", "CA"])),
        ("label_comp_id", build_string_array_encoded(&["ALA", "ALA"])),
        ("label_asym_id", build_string_array_encoded(&["A", "A"])),
        ("Cartn_x", build_float_encoded(&[1.0, 2.0])),
        ("Cartn_y", build_float_encoded(&[0.0, 0.0])),
        ("Cartn_z", build_float_encoded(&[0.0, 0.0])),
    ];
    let mut columns: Vec<Msg> = columns
        .into_iter()
        .map(|(name, data)| msg_map(vec![("name", Msg::Str(name.to_string())), ("data", data)]))
        .collect();
    columns.push(msg_map(vec![
        ("name", Msg::Str("label_seq_id".to_string())),
        ("data", masked_seq),
        ("mask", mask),
    ]));

    let root = msg_map(vec![(
        "dataBlocks",
        Msg::Array(vec![msg_map(vec![(
            "categories",
            Msg::Array(vec![msg_map(vec![
                ("name", Msg::Str("atom_site".to_string())),
                ("rowCount", Msg::Int(2)),
                ("columns", Msg::Array(columns)),
            ])]),
        )])]),
    )]);
    let mut bytes = Vec::new();
    enc(&root, &mut bytes);

    let parsed = read_bcif_from_bytes(&bytes, &ReadOptions::default()).expect("read");
    let residue = &parsed.structure.models[0].chains[0].residues[0];
    assert_eq!(residue.seq_id, None);
    assert_eq!(residue.atoms.len(), 2);
}

#[test]
fn model_select_number_works_for_bcif() {
    let bytes = build_bcif(
        2,
        vec![
            ("group_PDB", build_string_array_encoded(&["ATOM", "ATOM"])),
            ("label_atom_id", build_string_array_encoded(&["CA", "CA"])),
            ("label_comp_id", build_string_array_encoded(&["ALA", "ALA"])),
            ("label_asym_id", build_string_array_encoded(&["A", "A"])),
            ("label_seq_id", build_int_encoded(&[1, 1])),
            ("Cartn_x", build_float_encoded(&[1.0, 9.0])),
            ("Cartn_y", build_float_encoded(&[0.0, 0.0])),
            ("Cartn_z", build_float_encoded(&[0.0, 0.0])),
            ("pdbx_PDB_model_num", build_int_encoded(&[1, 2])),
        ],
    );
    let opts = ReadOptions::default().model(ModelSelect::Number(2));
    let parsed = read_bcif_from_bytes(&bytes, &opts).expect("read");
    assert_eq!(
        parsed.structure.models[0].chains[0].residues[0].atoms[0].x,
        9.0
    );
}

// --- BinaryCIF layout as real encoders write it ----------------------------

#[test]
fn string_array_with_an_empty_dictionary() {
    // A structure with no alternate locations is encoded as an empty
    // `stringData`, a single offset and an all-negative index array. Requiring
    // two offsets rejects every real file that has such a column.
    let empty_column = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("StringArray".to_string())),
                (
                    "dataEncoding",
                    Msg::Array(vec![msg_map(vec![
                        ("kind", Msg::Str("ByteArray".to_string())),
                        ("type", Msg::Int(3)),
                    ])]),
                ),
                ("stringData", Msg::Str(String::new())),
                (
                    "offsetEncoding",
                    Msg::Array(vec![msg_map(vec![
                        ("kind", Msg::Str("ByteArray".to_string())),
                        ("type", Msg::Int(3)),
                    ])]),
                ),
                ("offsets", Msg::Bin(i32_bytes(&[0]))),
            ])]),
        ),
        ("data", Msg::Bin(i32_bytes(&[-1, -1]))),
    ]);

    let bytes = build_bcif(
        2,
        vec![
            ("group_PDB", build_string_array_encoded(&["ATOM", "ATOM"])),
            ("label_atom_id", build_string_array_encoded(&["N", "CA"])),
            ("label_comp_id", build_string_array_encoded(&["ALA", "ALA"])),
            ("label_asym_id", build_string_array_encoded(&["A", "A"])),
            ("label_seq_id", build_int_encoded(&[1, 1])),
            ("Cartn_x", build_float_encoded(&[1.0, 2.0])),
            ("Cartn_y", build_float_encoded(&[0.0, 0.0])),
            ("Cartn_z", build_float_encoded(&[0.0, 0.0])),
            ("label_alt_id", empty_column),
        ],
    );

    let parsed = read_bcif_from_bytes(&bytes, &ReadOptions::default()).expect("read");
    let residue = &parsed.structure.models[0].chains[0].residues[0];
    assert_eq!(residue.atoms.len(), 2);
    assert_eq!(residue.atoms[0].altloc, None);
}

#[test]
fn nil_mask_means_nothing_is_missing() {
    // Encoders emit `mask: nil` rather than omitting the key.
    let mut columns: Vec<Msg> = vec![
        ("group_PDB", build_string_array_encoded(&["ATOM"])),
        ("label_comp_id", build_string_array_encoded(&["ALA"])),
        ("label_asym_id", build_string_array_encoded(&["A"])),
        ("label_seq_id", build_int_encoded(&[1])),
        ("Cartn_x", build_float_encoded(&[1.0])),
        ("Cartn_y", build_float_encoded(&[0.0])),
        ("Cartn_z", build_float_encoded(&[0.0])),
    ]
    .into_iter()
    .map(|(name, data)| msg_map(vec![("name", Msg::Str(name.to_string())), ("data", data)]))
    .collect();
    columns.push(msg_map(vec![
        ("name", Msg::Str("label_atom_id".to_string())),
        ("data", build_string_array_encoded(&["CA"])),
        ("mask", Msg::Nil),
    ]));

    let root = msg_map(vec![(
        "dataBlocks",
        Msg::Array(vec![msg_map(vec![(
            "categories",
            Msg::Array(vec![msg_map(vec![
                ("name", Msg::Str("atom_site".to_string())),
                ("rowCount", Msg::Int(1)),
                ("columns", Msg::Array(columns)),
            ])]),
        )])]),
    )]);
    let mut bytes = Vec::new();
    enc(&root, &mut bytes);

    let parsed = read_bcif_from_bytes(&bytes, &ReadOptions::default()).expect("read");
    assert_eq!(parsed.structure.atom_count(), 1);
}

#[test]
fn a_broken_column_names_itself() {
    let bad = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(3)),
            ])]),
        ),
        ("data", Msg::Bin(vec![0u8, 1u8, 2u8])),
    ]);
    let bytes = build_bcif(1, vec![("Cartn_x", bad)]);
    match read_bcif_from_bytes(&bytes, &ReadOptions::default()) {
        Err(MmCifError::Parse(err)) => {
            assert!(err.message.contains("Cartn_x"), "got {}", err.message);
        }
        other => panic!("expected a named parse error, got {other:?}"),
    }
}

#[test]
fn coordinate_validation_distinguishes_missing_nonfinite_and_zero() {
    let columns = vec![
        (
            "label_atom_id",
            build_string_array_encoded(&["N", "CA", "C"]),
        ),
        ("label_comp_id", build_string_array_encoded(&["ALA"; 3])),
        ("label_asym_id", build_string_array_encoded(&["A"; 3])),
        ("label_seq_id", build_int_encoded(&[1; 3])),
        ("Cartn_y", build_float_encoded(&[0.0; 3])),
        ("Cartn_z", build_float_encoded(&[0.0; 3])),
    ];
    let mut columns: Vec<_> = columns
        .into_iter()
        .map(|(name, data)| msg_map(vec![("name", Msg::Str(name.into())), ("data", data)]))
        .collect();
    columns.push(msg_map(vec![
        ("name", Msg::Str("Cartn_x".into())),
        ("data", build_float_encoded(&[42.0, f32::INFINITY, 0.0])),
        ("mask", build_int_encoded(&[1, 0, 0])),
    ]));
    let bcif = build_bcif_columns(3, columns);
    let cif = format!("{HDR}ATOM N ALA A 1 ? 0 0\nATOM CA ALA A 1 inf 0 0\nATOM C ALA A 1 0 0 0\n");

    for bytes in [bcif.as_slice(), cif.as_bytes()] {
        let parsed = read_structure_from_bytes(bytes, &ReadOptions::default()).unwrap();
        assert_eq!(parsed.structure.atom_count(), 1);
        let atom = &parsed.structure.models[0].chains[0].residues[0].atoms[0];
        assert_eq!((atom.name, atom.x), (AtomName::C, 0.0));
        assert_eq!(parsed.warnings.len(), 2);
        assert!(matches!(
            read_structure_from_bytes(bytes, &ReadOptions::strict()),
            Err(MmCifError::Parse(_))
        ));
    }
}

#[test]
fn author_identifiers_distinguish_residues_without_label_numbers() {
    let cif = format!(
        "{HDR}_atom_site.auth_seq_id\nATOM N ALA A . 0 0 0 001\nATOM N ALA A . 1 0 0 A12\nATOM CA ALA A . 2 0 0 001\n"
    );
    let bcif = build_bcif(
        3,
        vec![
            (
                "label_atom_id",
                build_string_array_encoded(&["N", "N", "CA"]),
            ),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 3])),
            ("label_asym_id", build_string_array_encoded(&["A"; 3])),
            ("label_seq_id", build_string_array_encoded(&["."; 3])),
            (
                "auth_seq_id",
                build_string_array_encoded(&["001", "A12", "001"]),
            ),
            ("Cartn_x", build_float_encoded(&[0.0, 1.0, 2.0])),
            ("Cartn_y", build_float_encoded(&[0.0; 3])),
            ("Cartn_z", build_float_encoded(&[0.0; 3])),
        ],
    );
    for bytes in [cif.as_bytes(), bcif.as_slice()] {
        let parsed = read_structure_from_bytes(bytes, &ReadOptions::strict()).unwrap();
        let residues = &parsed.structure.models[0].chains[0].residues;
        assert_eq!(residues.len(), 2);
        assert_eq!(residues[0].atoms.len(), 2);
        assert_eq!(residues[0].auth_seq_id, Some(1));
        assert_eq!(residues[1].auth_seq_id, None);
        let ir = kira_mmcif::ProteinIR::try_from(&parsed.structure).unwrap();
        assert_eq!(
            ir.residues[0].author_seq_id.as_ref().unwrap().to_string(),
            "001"
        );
        assert_eq!(
            ir.residues[1].author_seq_id.as_ref().unwrap().to_string(),
            "A12"
        );
    }
}

#[test]
fn model_selection_precedes_atom_filtering_in_each_format() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num\nATOM CG ALA A 1 0 0 0 7\nATOM CA ALA A 1 1 0 0 8\n"
    );
    let pdb = format!(
        "MODEL        7\n{}ENDMDL\nMODEL        8\n{}ENDMDL\n",
        pdb_atom(
            "ATOM", 1, "CG", ' ', "ALA", 'A', "1", ' ', 0., 0., 0., 1., 0.
        ),
        pdb_atom(
            "ATOM", 1, "CA", ' ', "ALA", 'A', "1", ' ', 1., 0., 0., 1., 0.
        )
    );
    let bcif = build_bcif(
        2,
        vec![
            ("label_atom_id", build_string_array_encoded(&["CG", "CA"])),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 2])),
            ("label_asym_id", build_string_array_encoded(&["A"; 2])),
            ("label_seq_id", build_int_encoded(&[1; 2])),
            ("pdbx_PDB_model_num", build_int_encoded(&[7, 8])),
            ("Cartn_x", build_float_encoded(&[0.0, 1.0])),
            ("Cartn_y", build_float_encoded(&[0.0; 2])),
            ("Cartn_z", build_float_encoded(&[0.0; 2])),
        ],
    );
    for bytes in [cif.as_bytes(), pdb.as_bytes(), bcif.as_slice()] {
        let first = read_structure_from_bytes(bytes, &ReadOptions::strict()).unwrap();
        assert_eq!(first.structure.models.len(), 1);
        assert_eq!(first.structure.models[0].num, 7);
        assert_eq!(first.structure.atom_count(), 0);

        let all = read_structure_from_bytes(bytes, &ReadOptions::strict().model(ModelSelect::All))
            .unwrap();
        assert_eq!(all.structure.models.len(), 2);
        assert_eq!(all.structure.models[1].num, 8);
        assert_eq!(all.structure.atom_count(), 1);

        assert!(matches!(
            read_structure_from_bytes(bytes, &ReadOptions::strict().model(ModelSelect::Number(9))),
            Err(MmCifError::ModelNotFound(9))
        ));
    }
}

#[test]
fn format_detection_replays_prefix_from_short_reads() {
    let cif = format!("{HDR}ATOM N ALA A 1 1.0 2.0 3.0\n");
    let reader = std::io::BufReader::with_capacity(1, cif.as_bytes());
    let parsed = kira_mmcif::read_structure_from(reader, &ReadOptions::strict()).unwrap();
    assert_eq!(parsed.structure.atom_count(), 1);
}

#[cfg(feature = "gzip")]
#[test]
fn gzip_stream_detects_content_and_validates_trailer_after_first_block() {
    use std::io::Write;
    let cif = format!("{HDR}ATOM N ALA A 1 1.0 2.0 3.0\ndata_second\n");
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    encoder.write_all(cif.as_bytes()).unwrap();
    encoder.write_all(&vec![b' '; 512_000]).unwrap();
    let mut gzip = encoder.finish().unwrap();
    let temp = write_temp("wrong.pdb.gz", &gzip);
    let parsed = read_structure_with_options(&temp.path, &ReadOptions::strict()).unwrap();
    assert_eq!(parsed.structure.atom_count(), 1);

    let crc_byte = gzip.len() - 8;
    gzip[crc_byte] ^= 1;
    assert!(matches!(
        read_structure_from_bytes(&gzip, &ReadOptions::strict()),
        Err(MmCifError::Io(_))
    ));
}

#[test]
fn alternate_location_selection_is_residue_wide_when_requested() {
    use kira_mmcif::{AltlocSelect, ProteinIR};
    let cif = format!(
        "{HDR}_atom_site.label_alt_id\n_atom_site.occupancy\n\
        ATOM N ALA A 1 1 0 0 A .2\n\
        ATOM CA ALA A 1 2 0 0 B .8\n\
        ATOM CA ALA A 1 3 0 0 A .2\n\
        ATOM N ALA A 1 4 0 0 B .8\n\
        ATOM O ALA A 1 5 0 0 . 1\n"
    );
    for (policy, coordinates, alternates) in [
        (
            AltlocSelect::FirstAtom,
            [1., 2., 5.],
            [Some(b'A'), Some(b'B'), None],
        ),
        (
            AltlocSelect::FirstResidue,
            [1., 3., 5.],
            [Some(b'A'), Some(b'A'), None],
        ),
        (
            AltlocSelect::HighestOccupancy,
            [2., 4., 5.],
            [Some(b'B'), Some(b'B'), None],
        ),
    ] {
        let parsed =
            read_mmcif_from(cif.as_bytes(), &ReadOptions::strict().altloc(policy)).unwrap();
        let ir = ProteinIR::try_from(&parsed.structure).unwrap();
        assert_eq!(ir.atoms.x, coordinates);
        assert_eq!(ir.atoms.altloc, alternates);
    }
}

#[test]
fn declared_protein_sequence_includes_unobserved_positions() {
    let cif = format!(
        "data_header\n_entity_poly.entity_id 1\n_entity_poly.type 'polyribonucleotide'\n\
         {HDR}_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n\
         ATOM CA ALA A 1 0 0 0 Z 10\n\
         HETATM CA ZZZZZ A 3 1 0 0 Z A12\n\
         ATOM N HOH B . 2 0 0 Z 99\n\
         _entity_poly.entity_id 1\n_entity_poly.type 'polypeptide(L)'\n\
         loop_\n_entity.id\n_entity.type\n1 polymer\n2 non-polymer\n\
         loop_\n_struct_asym.id\n_struct_asym.entity_id\nA 1\nB 2\n\
         loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n\
         1 1 ALA\n1 2 GLY\n1 3 ZZZZZ\n\
         loop_\n_pdbx_poly_seq_scheme.asym_id\n_pdbx_poly_seq_scheme.entity_id\n\
         _pdbx_poly_seq_scheme.seq_id\n_pdbx_poly_seq_scheme.mon_id\n\
         _pdbx_poly_seq_scheme.pdb_strand_id\n_pdbx_poly_seq_scheme.pdb_seq_num\n\
         A 1 1 ALA Z 10\nA 1 2 GLY Z 11\nA 1 3 ZZZZZ Z 12\n"
    );
    let parsed = read_mmcif_from(
        cif.as_bytes(),
        &ReadOptions::strict().polymer_metadata(true),
    )
    .unwrap();
    let model = &parsed.structure.models[0];
    assert_eq!(model.chains.len(), 1);
    assert_eq!(model.chains[0].residues.len(), 2);
    assert_eq!(model.chains[0].residues[1].name, ResidueName::UNK);
    assert_eq!(parsed.polymer_chains.len(), 1);
    let chain = &parsed.polymer_chains[0];
    assert_eq!(chain.positions.len(), 3);
    assert_eq!(chain.positions[0].observed_in_models, [1]);
    assert!(chain.positions[1].observed_in_models.is_empty());
    assert_eq!(chain.positions[1].components[0].as_str(), "GLY");
    assert_eq!(
        chain.positions[1]
            .author_seq_id
            .as_ref()
            .unwrap()
            .to_string(),
        "11"
    );
    assert_eq!(
        chain.positions[2]
            .author_seq_id
            .as_ref()
            .unwrap()
            .to_string(),
        "12"
    );
    assert_eq!(
        chain.positions[2].observations[0]
            .author_seq_id
            .as_ref()
            .unwrap()
            .to_string(),
        "A12"
    );
    assert_eq!(chain.positions[2].observed_in_models, [1]);
    let default = read_mmcif_from(cif.as_bytes(), &ReadOptions::default()).unwrap();
    assert!(default.polymer_chains.is_empty());
    assert_eq!(default.structure.atom_count(), 2);
}

#[test]
fn modelcif_and_coordinate_b_factors_keep_separate_provenance() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num\n_atom_site.B_iso_or_equiv\n\
         ATOM N ALA A 1 0 0 0 1 0\n\
         ATOM CA ALA A 1 1 0 0 1 ?\n\
         ATOM N GLY A 2 2 0 0 2 99.5\n\
         _ma_qa_metric.id 7\n_ma_qa_metric.name 'local confidence'\n_ma_qa_metric.type pLDDT\n\
         loop_\n_ma_qa_metric_local.model_id\n_ma_qa_metric_local.label_asym_id\n\
         _ma_qa_metric_local.label_seq_id\n_ma_qa_metric_local.label_comp_id\n\
         _ma_qa_metric_local.metric_id\n_ma_qa_metric_local.metric_value\n\
         1 A 1 ALA 7 78.25\n2 A 2 GLY 7 0\n"
    );
    let opts = ReadOptions::strict().modelcif_metrics(true);
    let parsed = read_mmcif_from(cif.as_bytes(), &opts).unwrap();
    let atoms = &parsed.structure.models[0].chains[0].residues[0].atoms;
    assert_eq!(atoms[0].b_factor_value(), Some(0.0));
    assert_eq!(atoms[1].b_factor_value(), None);
    assert!(parsed.polymer_chains.is_empty());
    let [metric] = parsed.modelcif_local_metrics.as_slice() else {
        panic!("expected the first model's local score");
    };
    assert_eq!(metric.kind.as_deref(), Some("pLDDT"));
    assert_eq!(metric.name.as_deref(), Some("local confidence"));
    assert_eq!(metric.value, 78.25);
    let ir = kira_mmcif::ProteinIR::try_from(&parsed.structure).unwrap();
    assert_eq!(ir.model_number, Some(1));
    assert_eq!(ir.atoms.b_factor, [0.0, 0.0]);
    assert_eq!(ir.atoms.b_factor_present, [true, false]);

    let default = read_mmcif_from(cif.as_bytes(), &ReadOptions::strict()).unwrap();
    assert!(default.modelcif_local_metrics.is_empty());
    let second = read_mmcif_from(cif.as_bytes(), &opts.model(ModelSelect::Number(2))).unwrap();
    assert_eq!(second.modelcif_local_metrics[0].value, 0.0);
}

#[cfg(feature = "serde")]
#[test]
fn protein_ir_exchange_rejects_invalid_columns_and_ranges() {
    let cif = format!("{HDR}ATOM N ALA A 1 0 0 0\n");
    let parsed = read_mmcif_from(cif.as_bytes(), &ReadOptions::strict()).unwrap();
    let mut ir = kira_mmcif::ProteinIR::try_from(&parsed.structure).unwrap();
    let envelope = serde_json::to_value(ir.exchange().unwrap()).unwrap();
    assert_eq!(envelope["schema_version"], 1);
    assert_eq!(
        envelope["protein_ir"]["atoms"]["occupancy_present"][0],
        false
    );
    ir.atoms.y.clear();
    assert!(matches!(
        ir.exchange(),
        Err(MmCifError::InvalidProteinIr(_))
    ));
    ir.atoms.y.push(0.0);
    ir.residues[0].atom_count = 2;
    assert!(matches!(
        ir.exchange(),
        Err(MmCifError::InvalidProteinIr(_))
    ));
}

#[test]
fn binary_cif_modelcif_metrics_come_from_the_coordinate_block() {
    let definition = |name| {
        bcif_category(
            "_ma_qa_metric",
            1,
            vec![
                ("id", build_int_encoded(&[7])),
                ("name", build_string_array_encoded(&[name])),
                ("type", build_string_array_encoded(&["pLDDT"])),
            ],
        )
    };
    let atom_site = bcif_category(
        "_atom_site",
        1,
        vec![
            ("label_atom_id", build_string_array_encoded(&["CA"])),
            ("label_comp_id", build_string_array_encoded(&["ALA"])),
            ("label_asym_id", build_string_array_encoded(&["A"])),
            ("label_seq_id", build_int_encoded(&[1])),
            ("Cartn_x", build_float_encoded(&[0.0])),
            ("Cartn_y", build_float_encoded(&[0.0])),
            ("Cartn_z", build_float_encoded(&[0.0])),
            ("B_iso_or_equiv", build_float_encoded(&[0.0])),
            ("pdbx_PDB_model_num", build_int_encoded(&[9])),
        ],
    );
    let local = bcif_category(
        "_ma_qa_metric_local",
        1,
        vec![
            ("model_id", build_int_encoded(&[9])),
            ("label_asym_id", build_string_array_encoded(&["A"])),
            ("label_seq_id", build_int_encoded(&[1])),
            ("label_comp_id", build_string_array_encoded(&["ALA"])),
            ("metric_id", build_int_encoded(&[7])),
            ("metric_value", build_float_encoded(&[83.75])),
        ],
    );
    let bcif = build_bcif_blocks(vec![
        vec![definition("discarded")],
        vec![atom_site, local, definition("retained")],
    ]);
    let parsed =
        read_bcif_from_bytes(&bcif, &ReadOptions::strict().modelcif_metrics(true)).unwrap();
    assert_eq!(parsed.modelcif_local_metrics.len(), 1);
    let metric = &parsed.modelcif_local_metrics[0];
    assert_eq!(metric.name.as_deref(), Some("retained"));
    assert_eq!(metric.model_num, 9);
    assert_eq!(metric.value, 83.75);
    let atom = &parsed.structure.models[0].chains[0].residues[0].atoms[0];
    assert_eq!(atom.b_factor_value(), Some(0.0));
    assert_eq!(atom.occupancy_value(), None);
}

#[test]
fn author_identifier_literal_null_marker_survives_exchange() {
    let cif =
        format!("{HDR}_atom_site.auth_seq_id\nATOM N ALA A . 1 0 0 '.'\nATOM N ALA A . 2 0 0 .\n");
    let parsed = read_mmcif_from(cif.as_bytes(), &ReadOptions::default()).unwrap();
    let ir = kira_mmcif::ProteinIR::try_from(&parsed.structure).unwrap();
    assert_eq!(ir.residues.len(), 2);
    assert_eq!(
        ir.residues[0].author_seq_id.as_ref().unwrap().to_string(),
        "."
    );
    assert_eq!(ir.residues[1].author_seq_id, None);
}

#[test]
fn chain_fallback_is_per_row_and_does_not_hide_invalid_ids() {
    let long = "ABCDEFGHIJKLMNOP";
    let cif = format!(
        "{HDR}_atom_site.auth_asym_id\nATOM N ALA . 1 1 0 0 A\nATOM N ALA ? 1 2 0 0 B\nATOM N ALA A 1 3 0 0 C\nATOM N ALA D 1 4 0 0 {long}\n"
    );
    let bcif = build_bcif(
        4,
        vec![
            ("label_atom_id", build_string_array_encoded(&["N"; 4])),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 4])),
            (
                "label_asym_id",
                build_string_array_encoded(&[".", "?", "A", "D"]),
            ),
            (
                "auth_asym_id",
                build_string_array_encoded(&["A", "B", "C", long]),
            ),
            ("label_seq_id", build_int_encoded(&[1; 4])),
            ("Cartn_x", build_int_encoded(&[1, 2, 3, 4])),
            ("Cartn_y", build_int_encoded(&[0; 4])),
            ("Cartn_z", build_int_encoded(&[0; 4])),
        ],
    );
    for bytes in [cif.as_bytes(), &bcif] {
        let parsed = read_structure_from_bytes(bytes, &ReadOptions::default()).unwrap();
        let chains = &parsed.structure.models[0].chains;
        let ids: Vec<_> = chains
            .iter()
            .map(|chain| (chain.id.as_str(), chain.auth_id.as_str()))
            .collect();
        assert_eq!(ids, [("A", "A"), ("B", "B"), ("A", "C")]);
        assert_eq!(parsed.structure.atom_count(), 3);
        assert_eq!(parsed.warnings.len(), 1);
        assert!(parsed.warnings[0].message.contains("invalid auth_asym_id"));
        assert!(matches!(
            read_structure_from_bytes(bytes, &ReadOptions::strict()),
            Err(MmCifError::Parse(_))
        ));
    }
}

#[test]
fn binary_cif_integer_columns_validate_fractional_overflow_and_missing_values() {
    fn byte_array(kind: i64, data: Vec<u8>) -> Msg {
        msg_map(vec![
            (
                "encoding",
                Msg::Array(vec![msg_map(vec![
                    ("kind", Msg::Str("ByteArray".into())),
                    ("type", Msg::Int(kind)),
                ])]),
            ),
            ("data", Msg::Bin(data)),
        ])
    }

    for (field, encoded, expected_seq) in [
        (
            "label_seq_id",
            byte_array(
                33,
                [1.000_000_01f64, 2147483648.0, f64::NAN]
                    .into_iter()
                    .flat_map(f64::to_le_bytes)
                    .collect(),
            ),
            None,
        ),
        (
            "label_seq_id",
            byte_array(
                6,
                [u32::MAX, 2147483648, u32::MAX]
                    .into_iter()
                    .flat_map(u32::to_le_bytes)
                    .collect(),
            ),
            None,
        ),
        (
            "pdbx_PDB_model_num",
            build_string_array_encoded(&["1.5", "2147483648", "ignored"]),
            Some(1),
        ),
    ] {
        let mut columns: Vec<_> = vec![
            ("label_atom_id", build_string_array_encoded(&["N"; 3])),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 3])),
            ("label_asym_id", build_string_array_encoded(&["A"; 3])),
            ("auth_seq_id", build_int_encoded(&[1; 3])),
            ("Cartn_x", build_int_encoded(&[1, 2, 3])),
            ("Cartn_y", build_int_encoded(&[0; 3])),
            ("Cartn_z", build_int_encoded(&[0; 3])),
        ]
        .into_iter()
        .map(|(name, data)| msg_map(vec![("name", Msg::Str(name.into())), ("data", data)]))
        .collect();
        columns.push(msg_map(vec![
            ("name", Msg::Str(field.into())),
            ("data", encoded),
            ("mask", build_int_encoded(&[0, 0, 2])),
        ]));
        let bcif = build_bcif_columns(3, columns);
        let parsed = read_bcif_from_bytes(&bcif, &ReadOptions::default()).unwrap();
        assert_eq!(parsed.structure.atom_count(), 1);
        let residue = &parsed.structure.models[0].chains[0].residues[0];
        assert_eq!(residue.atoms[0].x, 3.0);
        assert_eq!(residue.seq_id, expected_seq);
        assert_eq!(parsed.warnings.len(), 2);
        assert!(
            parsed
                .warnings
                .iter()
                .all(|warning| warning.message.contains(field))
        );
        assert!(matches!(
            read_bcif_from_bytes(&bcif, &ReadOptions::strict()),
            Err(MmCifError::Parse(_))
        ));
    }
}

#[test]
fn pdb_end_stops_the_entry_without_confusing_endmdl() {
    let first = pdb_atom(
        "ATOM", 1, "N", ' ', "ALA", 'A', "1", ' ', 1., 0., 0., 1., 0.,
    );
    let second = pdb_atom(
        "ATOM", 1, "CA", ' ', "ALA", 'A', "1", ' ', 2., 0., 0., 1., 0.,
    );
    let trailing = pdb_atom(
        "ATOM", 2, "C", ' ', "ALA", 'A', "1", ' ', 3., 0., 0., 1., 0.,
    );
    let pdb = format!(
        "MODEL        1\n{first}ENDMDL\nMODEL        2\n{second}ENDMDL\nEND   \nMODEL        1\n{trailing}"
    );
    let parsed = read_structure_from_bytes(
        pdb.as_bytes(),
        &ReadOptions::strict().model(ModelSelect::All),
    )
    .unwrap();
    assert_eq!(parsed.structure.atom_count(), 2);
    assert_eq!(
        parsed
            .structure
            .models
            .iter()
            .map(|model| model.num)
            .collect::<Vec<_>>(),
        [1, 2]
    );
    assert_eq!(
        parsed.structure.models[0].chains[0].residues[0].atoms[0].name,
        AtomName::N
    );
}

#[test]
fn read_limits_cover_uncompressed_input_and_text_records() {
    use kira_mmcif::{ReadLimits, read_structure_from};
    let cif = format!("{HDR}ATOM N ALA A 1 0 0 0\n");
    let limits = ReadLimits {
        max_input_bytes: Some(cif.len()),
        ..ReadLimits::default()
    };
    let opts = ReadOptions::strict().limits(limits);
    assert_eq!(
        read_structure_from(cif.as_bytes(), &opts)
            .unwrap()
            .structure
            .atom_count(),
        1
    );
    let bytes = opts.limits(ReadLimits {
        max_input_bytes: Some(cif.len() - 1),
        ..limits
    });
    for result in [
        read_structure_from(cif.as_bytes(), &bytes),
        read_structure_from_bytes(cif.as_bytes(), &bytes),
    ] {
        assert!(matches!(
            result,
            Err(MmCifError::ResourceLimit("uncompressed input bytes"))
        ));
    }

    let text = ReadOptions::strict().limits(ReadLimits {
        max_text_record_bytes: Some(34),
        ..ReadLimits::default()
    });
    let multiline = format!(
        "data_test\n_entry.details\n;\n{}\n{}\n;\n{}ATOM N ALA A 1 0 0 0\n",
        "a".repeat(32),
        "b".repeat(32),
        HDR.trim_prefix("data_test\n")
    );
    for input in [format!("{cif}#{}\n", "x".repeat(40)), multiline] {
        assert!(matches!(
            read_mmcif_from(input.as_bytes(), &text),
            Err(MmCifError::ResourceLimit(
                "text line or multiline CIF token bytes"
            ))
        ));
    }
    let pdb = pdb_atom(
        "ATOM", 1, "CA", ' ', "ALA", 'A', "1", ' ', 1., 0., 0., 1., 0.,
    );
    assert!(matches!(
        kira_mmcif::read_pdb_from(pdb.as_bytes(), &text),
        Err(MmCifError::ResourceLimit(
            "text line or multiline CIF token bytes"
        ))
    ));
}

#[test]
fn read_limits_accumulate_binary_cif_decode_allocations() {
    use kira_mmcif::ReadLimits;
    let opts = ReadOptions::strict().limits(ReadLimits {
        max_decoded_bytes: Some(16 * 1024),
        ..ReadLimits::default()
    });
    assert_eq!(
        read_bcif_from_bytes(&build_atom_site_bcif(), &opts)
            .unwrap()
            .structure
            .atom_count(),
        4
    );
    let count = 2048;
    let encoded_run = |value| {
        msg_map(vec![
            (
                "encoding",
                Msg::Array(vec![
                    msg_map(vec![("kind", Msg::Str("RunLength".into()))]),
                    msg_map(vec![
                        ("kind", Msg::Str("ByteArray".into())),
                        ("type", Msg::Int(3)),
                    ]),
                ]),
            ),
            (
                "data",
                Msg::Bin(
                    [value, count as i32]
                        .into_iter()
                        .flat_map(i32::to_le_bytes)
                        .collect(),
                ),
            ),
        ])
    };
    let encoded = build_bcif(
        count,
        vec![
            (
                "label_atom_id",
                build_string_array_encoded(&vec!["N"; count]),
            ),
            (
                "label_comp_id",
                build_string_array_encoded(&vec!["ALA"; count]),
            ),
            (
                "label_asym_id",
                build_string_array_encoded(&vec!["A"; count]),
            ),
            ("label_seq_id", encoded_run(1)),
            ("Cartn_x", encoded_run(1)),
            ("Cartn_y", encoded_run(0)),
            ("Cartn_z", encoded_run(0)),
        ],
    );
    assert!(matches!(
        read_bcif_from_bytes(&encoded, &opts),
        Err(MmCifError::ResourceLimit(
            "BinaryCIF cumulative decoded bytes"
        ))
    ));
    assert_eq!(
        read_bcif_from_bytes(&encoded, &ReadOptions::strict())
            .unwrap()
            .structure
            .atom_count(),
        1
    );
}

#[cfg(feature = "gzip")]
#[test]
fn read_limits_include_the_gzip_tail_after_pdb_end() {
    use kira_mmcif::ReadLimits;
    use std::io::Write;
    let first = pdb_atom(
        "ATOM", 1, "N", ' ', "ALA", 'A', "1", ' ', 1., 0., 0., 1., 0.,
    );
    let plain = format!("{first}END\n{}", " ".repeat(8192));
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    encoder.write_all(plain.as_bytes()).unwrap();
    let gzip = encoder.finish().unwrap();
    let opts = ReadOptions::strict().limits(ReadLimits {
        max_input_bytes: Some(4096),
        ..ReadLimits::default()
    });
    assert!(matches!(
        read_structure_from_bytes(&gzip, &opts),
        Err(MmCifError::ResourceLimit("uncompressed input bytes"))
    ));
    assert_eq!(
        read_structure_from_bytes(&gzip, &ReadOptions::strict())
            .unwrap()
            .structure
            .atom_count(),
        1
    );
}

#[test]
fn polymer_declaration_is_stable_across_model_selection() {
    let cif = format!(
        "{HDR}_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.pdbx_PDB_model_num\n\
         ATOM CA ALA A 1 0 0 0 X A70 7\n\
         ATOM CA ALA A 1 1 0 0 Y 31 3\n\
         loop_\n_pdbx_poly_seq_scheme.asym_id\n_pdbx_poly_seq_scheme.entity_id\n\
         _pdbx_poly_seq_scheme.seq_id\n_pdbx_poly_seq_scheme.mon_id\n\
         _pdbx_poly_seq_scheme.pdb_strand_id\n_pdbx_poly_seq_scheme.auth_seq_num\n\
         A 1 1 ALA Z 10\n"
    );
    let opts = ReadOptions::strict().polymer_metadata(true);
    for (select, observed) in [
        (ModelSelect::First, vec![(7, "X", "A70")]),
        (ModelSelect::Number(3), vec![(3, "Y", "31")]),
        (ModelSelect::All, vec![(7, "X", "A70"), (3, "Y", "31")]),
    ] {
        let parsed = read_mmcif_from(cif.as_bytes(), &opts.clone().model(select)).unwrap();
        let position = &parsed.polymer_chains[0].positions[0];
        assert_eq!(position.auth_asym_id.unwrap().as_str(), "Z");
        assert_eq!(position.author_seq_id.as_ref().unwrap().to_string(), "10");
        assert_eq!(
            position.observed_in_models,
            observed.iter().map(|(num, _, _)| *num).collect::<Vec<_>>()
        );
        assert_eq!(position.observations.len(), observed.len());
        for (observation, (num, chain, residue)) in position.observations.iter().zip(observed) {
            assert_eq!(observation.model_num, num);
            assert_eq!(observation.auth_asym_id.as_str(), chain);
            assert_eq!(
                observation.author_seq_id.as_ref().unwrap().to_string(),
                residue
            );
        }
    }
}
