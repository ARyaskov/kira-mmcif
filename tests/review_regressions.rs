mod support;

use kira_mmcif::*;
use support::*;

#[test]
fn fallback_chain_never_matches_the_declared_label_namespace() {
    let cif = format!(
        "{HDR}_atom_site.auth_asym_id\nATOM N ALA . 1 1 0 0 A\nATOM N ALA A 1 2 0 0 A\n\
        loop_\n_pdbx_poly_seq_scheme.asym_id\n_pdbx_poly_seq_scheme.entity_id\n\
        _pdbx_poly_seq_scheme.seq_id\n_pdbx_poly_seq_scheme.mon_id\nA 1 1 ALA\n"
    );
    let parsed = read_mmcif_from(
        cif.as_bytes(),
        &ReadOptions::strict().polymer_metadata(true),
    )
    .unwrap();
    let chain = &parsed.polymer_chains[0];
    assert_eq!(chain.positions[0].observations.len(), 1);
    let model = &parsed.structure.models[0];
    assert_eq!(model.chains[0].label_id, None);
    assert_eq!(model.chains[1].label_id.unwrap().as_str(), "A");
    let ir = ProteinIR::try_from(&parsed.structure).unwrap();
    assert_eq!(ir.residues[0].chain_idx, Some(0));
    assert_eq!(ir.residues[1].chain_idx, Some(1));
}

#[cfg(feature = "gzip")]
#[test]
fn archive_microheterogeneity_is_one_position_with_two_variants() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/interop/1ejg.cif.gz"
    );
    let parsed = read_structure_with_options(path, &ReadOptions::strict()).unwrap();
    let ir = ProteinIR::try_from(&parsed.structure).unwrap();
    let chain = &ir.chains[0];
    let positions = ir.chain_positions(chain);
    assert_eq!(positions.len(), 46);
    let sequence = ir.chain_sequence(chain);
    for (index, expected) in [(21, ["PRO", "SER"]), (24, ["LEU", "ILE"])] {
        let mut actual: Vec<_> = positions[index]
            .variant_indices
            .iter()
            .map(|&i| ir.residues[i as usize].comp_id.as_str())
            .collect();
        actual.sort_unstable();
        let mut expected = expected;
        expected.sort_unstable();
        assert_eq!(actual, expected);
        assert_eq!(sequence.as_bytes()[index], b'X');
    }
}

#[test]
fn unidentified_residues_are_diagnosed_and_keep_local_boundaries() {
    let cif = format!(
        "{HDR}ATOM N ALA A . 1 0 0\nATOM CA ALA A . 2 0 0\nATOM N ALA A . 3 0 0\nATOM CA ALA A . 4 0 0\n"
    );
    let parsed = read_mmcif_from(cif.as_bytes(), &ReadOptions::default()).unwrap();
    let residues = &parsed.structure.models[0].chains[0].residues;
    assert_eq!(residues.len(), 2);
    assert_eq!(residues[0].atoms.len(), 2);
    assert_eq!(residues[1].atoms[0].x, 3.0);
    assert_eq!(parsed.warnings.len(), 2);
    assert!(read_mmcif_from(cif.as_bytes(), &ReadOptions::strict()).is_err());

    let invalid = pdb_atom(
        "ATOM", 1, "CA", ' ', "ALA", 'A', "bad!", ' ', 0., 0., 0., 1., 0.,
    );
    assert!(matches!(
        read_pdb_from(invalid.as_bytes(), &ReadOptions::strict()),
        Err(MmCifError::Parse(_))
    ));
}

#[test]
fn bad_model_does_not_choose_or_pollute_a_valid_model() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num\nATOM N ALA A 1 1 0 0 1.00000000000000000001\nATOM N ALA A 1 7 0 0 7.0\n"
    );
    let lenient = read_mmcif_from(cif.as_bytes(), &ReadOptions::default()).unwrap();
    assert_eq!(lenient.structure.models[0].num, 7);
    assert_eq!(lenient.warnings.len(), 1);
    assert!(read_mmcif_from(cif.as_bytes(), &ReadOptions::strict()).is_err());

    let atom = pdb_atom(
        "ATOM", 1, "CA", ' ', "ALA", 'A', "1", ' ', 7., 0., 0., 1., 0.,
    );
    let pdb = format!("MODEL     BAD!\n{atom}ENDMDL\nMODEL        7\n{atom}ENDMDL\n");
    let lenient = read_pdb_from(pdb.as_bytes(), &ReadOptions::default()).unwrap();
    assert_eq!(lenient.structure.models[0].num, 7);
    assert_eq!(lenient.structure.atom_count(), 1);
    assert!(read_pdb_from(pdb.as_bytes(), &ReadOptions::strict()).is_err());
}

#[test]
fn missing_or_invalid_occupancy_cannot_outvote_a_reported_value() {
    let cif = format!(
        "{HDR}_atom_site.label_alt_id\n_atom_site.occupancy\n\
        ATOM CA ALA A 1 1 0 0 A nonsense\nATOM CA ALA A 1 2 0 0 B .\nATOM CA ALA A 1 3 0 0 C 0.4\n"
    );
    let bcif = build_bcif(
        3,
        vec![
            ("label_atom_id", build_string_array_encoded(&["CA"; 3])),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 3])),
            ("label_asym_id", build_string_array_encoded(&["A"; 3])),
            ("label_seq_id", build_int_encoded(&[1; 3])),
            ("label_alt_id", build_string_array_encoded(&["A", "B", "C"])),
            (
                "occupancy",
                build_string_array_encoded(&["nonsense", ".", "0.4"]),
            ),
            ("Cartn_x", build_int_encoded(&[1, 2, 3])),
            ("Cartn_y", build_int_encoded(&[0; 3])),
            ("Cartn_z", build_int_encoded(&[0; 3])),
        ],
    );
    for bytes in [cif.as_bytes(), &bcif] {
        let lenient = read_structure_from_bytes(
            bytes,
            &ReadOptions::default().altloc(AltlocSelect::HighestOccupancy),
        )
        .unwrap();
        let atom = &lenient.structure.models[0].chains[0].residues[0].atoms[0];
        assert_eq!(atom.x, 3.0);
        assert_eq!(lenient.warnings.len(), 1);
        assert!(read_structure_from_bytes(bytes, &ReadOptions::strict()).is_err());
    }
}

#[test]
fn molstar_unicode_offsets_match_text_metadata() {
    let opts = ReadOptions::strict().modelcif_metrics(true);
    let cif = include_bytes!("fixtures/interop/molstar-unicode.cif");
    let bcif = include_bytes!("fixtures/interop/molstar-unicode.bcif");
    let text = read_mmcif_from(cif.as_slice(), &opts).unwrap();
    let binary = read_bcif_from_bytes(bcif, &opts).unwrap();
    let names: Vec<_> = binary
        .modelcif_local_metrics
        .iter()
        .map(|metric| metric.name.as_deref())
        .collect();
    assert_eq!(names, [Some("μ-score"), Some("score 🧪")]);
    assert_eq!(binary.modelcif_local_metrics, text.modelcif_local_metrics);
}

fn binary_coordinate_columns() -> Vec<(&'static str, Msg)> {
    vec![
        ("label_atom_id", build_string_array_encoded(&["CA"])),
        ("label_comp_id", build_string_array_encoded(&["ALA"])),
        ("label_asym_id", build_string_array_encoded(&["A"])),
        ("label_seq_id", build_int_encoded(&[1])),
        ("Cartn_y", build_int_encoded(&[0])),
        ("Cartn_z", build_int_encoded(&[0])),
    ]
}

#[test]
fn integer_packing_checks_terminal_word_size_and_range() {
    for (size, width, words, expected) in [
        (1, 1, vec![255, 1], None),
        (1, 1, vec![1, 255], Some("unterminated")),
        (2, 1, vec![255, 1], Some("does not match srcSize")),
        (1, 4, vec![u32::MAX, 1], Some("outside Int32")),
    ] {
        let data = if width == 1 {
            words.into_iter().map(|word| word as u8).collect()
        } else {
            words.into_iter().flat_map(u32::to_le_bytes).collect()
        };
        let encoded = msg_map(vec![
            (
                "encoding",
                Msg::Array(vec![
                    msg_map(vec![
                        ("kind", Msg::Str("IntegerPacking".into())),
                        ("byteCount", Msg::Int(width)),
                        ("isUnsigned", Msg::Bool(true)),
                        ("srcSize", Msg::Int(size)),
                    ]),
                    msg_map(vec![
                        ("kind", Msg::Str("ByteArray".into())),
                        ("type", Msg::Int(if width == 1 { 4 } else { 6 })),
                    ]),
                ]),
            ),
            ("data", Msg::Bin(data)),
        ]);
        let mut columns = binary_coordinate_columns();
        columns.push(("Cartn_x", encoded));
        let bytes = build_bcif(1, columns);
        let parsed = read_bcif_from_bytes(&bytes, &ReadOptions::strict());
        if let Some(message) = expected {
            assert!(parsed.unwrap_err().to_string().contains(message));
        } else {
            let structure = parsed.unwrap().structure;
            assert_eq!(structure.models[0].chains[0].residues[0].atoms[0].x, 256.);
        }
    }
}

#[test]
fn invalid_binary_cif_mask_names_the_field_and_row() {
    let mut columns: Vec<_> = binary_coordinate_columns()
        .into_iter()
        .map(|(name, data)| msg_map(vec![("name", Msg::Str(name.into())), ("data", data)]))
        .collect();
    columns.push(msg_map(vec![
        ("name", Msg::Str("Cartn_x".into())),
        ("data", build_int_encoded(&[100])),
        ("mask", build_int_encoded(&[3])),
    ]));
    let bytes = build_bcif_columns(1, columns);
    let error = read_bcif_from_bytes(&bytes, &ReadOptions::default())
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("invalid mask value 3 for Cartn_x at BinaryCIF row 1"),
        "{error}"
    );
}
