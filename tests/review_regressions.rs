mod support;

use kira_mmcif::*;
use support::*;

#[test]
fn fallback_chain_never_matches_the_declared_label_namespace() {
    let cif = format!(
        "{HDR}_atom_site.auth_asym_id\n_atom_site.auth_seq_id\nATOM N ALA . 1 1 0 0 A 100\nATOM N ALA A 1 2 0 0 A 200\n\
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
    assert_eq!(
        chain.positions[0].observations[0]
            .author_seq_id
            .as_ref()
            .unwrap()
            .numeric(),
        Some(200)
    );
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

#[test]
fn cif_entities_and_pdb_modres_identify_modified_polymer_positions() {
    let cif = format!(
        "{HDR}_atom_site.label_entity_id\n_atom_site.auth_seq_id\n\
        HETATM CA ZZZ A . 1 0 0 1 42\nHETATM CA ALA B . 2 0 0 2 42\n\
        loop_\n_entity.id\n_entity.type\n1 polymer\n2 non-polymer\n\
        _entity_poly.entity_id 1\n_entity_poly.type 'polypeptide(L)'\n"
    );
    let bcif = build_bcif_blocks(vec![vec![
        bcif_category(
            "_atom_site",
            2,
            vec![
                ("group_PDB", build_string_array_encoded(&["HETATM"; 2])),
                ("label_atom_id", build_string_array_encoded(&["CA"; 2])),
                ("label_comp_id", build_string_array_encoded(&["ZZZ", "ALA"])),
                ("label_asym_id", build_string_array_encoded(&["A", "B"])),
                ("label_seq_id", build_string_array_encoded(&["."; 2])),
                ("label_entity_id", build_int_encoded(&[1, 2])),
                ("auth_seq_id", build_int_encoded(&[42; 2])),
                ("Cartn_x", build_int_encoded(&[1, 2])),
                ("Cartn_y", build_int_encoded(&[0; 2])),
                ("Cartn_z", build_int_encoded(&[0; 2])),
            ],
        ),
        bcif_category(
            "_entity",
            2,
            vec![
                ("id", build_int_encoded(&[1, 2])),
                (
                    "type",
                    build_string_array_encoded(&["polymer", "non-polymer"]),
                ),
            ],
        ),
        bcif_category(
            "_entity_poly",
            1,
            vec![
                ("entity_id", build_int_encoded(&[1])),
                ("type", build_string_array_encoded(&["polypeptide(L)"])),
            ],
        ),
    ]]);
    for input in [cif.as_bytes(), &bcif] {
        let parsed =
            read_structure_from_bytes(input, &ReadOptions::strict().polymer_metadata(true))
                .unwrap();
        assert_eq!(parsed.structure.atom_count(), 1);
        assert_eq!(
            parsed.structure.models[0].chains[0].residues[0]
                .comp_id
                .as_str(),
            "ZZZ"
        );
    }

    let mut modres = [b' '; 27];
    modres[..6].copy_from_slice(b"MODRES");
    modres[12..15].copy_from_slice(b"ZZZ");
    modres[16] = b'A';
    modres[18..22].copy_from_slice(b"  42");
    modres[24..27].copy_from_slice(b"MET");
    let atom = pdb_atom(
        "HETATM", 1, "CA", ' ', "ZZZ", 'A', "42", ' ', 1., 0., 0., 1., 0.,
    );
    let other = pdb_atom(
        "HETATM", 2, "CA", ' ', "ZZZ", 'A', "43", ' ', 2., 0., 0., 1., 0.,
    );
    let pdb = format!("{}\n{atom}{other}", std::str::from_utf8(&modres).unwrap());
    let parsed = read_pdb_from(pdb.as_bytes(), &ReadOptions::strict()).unwrap();
    assert_eq!(parsed.structure.atom_count(), 1);
    assert_eq!(
        parsed.structure.models[0].chains[0].residues[0].name,
        ResidueName::MET
    );
}

#[test]
fn pdb_ter_keeps_repeat_chain_ids_separate_and_preserves_order() {
    let atom = |serial, number| {
        pdb_atom(
            "ATOM", serial, "CA", ' ', "ALA", 'A', number, ' ', 1., 0., 0., 1., 0.,
        )
    };
    let pdb = format!(
        "{}{}TER\n{}END\n",
        atom(1, "42"),
        atom(2, "6"),
        atom(3, "42")
    );
    let parsed = read_pdb_from(pdb.as_bytes(), &ReadOptions::strict()).unwrap();
    let chains = &parsed.structure.models[0].chains;
    assert_eq!(chains.len(), 2);
    assert_eq!(chains[0].pdb_segment, Some(0));
    assert_eq!(chains[1].pdb_segment, Some(1));
    assert_eq!(
        chains[0]
            .residues
            .iter()
            .map(|residue| residue.auth_seq_id.unwrap())
            .collect::<Vec<_>>(),
        [42, 6]
    );
    assert_eq!(chains[1].residues[0].auth_seq_id, Some(42));
}

#[test]
fn multi_character_alternates_survive_selection_and_ir_conversion() {
    let cif = format!(
        "{HDR}_atom_site.label_alt_id\n_atom_site.occupancy\n\
        ATOM CA ALA A 1 1 0 0 A1 0.1\nATOM CA ALA A 1 2 0 0 A2 0.9\n"
    );
    let bcif = build_bcif(
        2,
        vec![
            ("label_atom_id", build_string_array_encoded(&["CA"; 2])),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 2])),
            ("label_asym_id", build_string_array_encoded(&["A"; 2])),
            ("label_seq_id", build_int_encoded(&[1; 2])),
            ("label_alt_id", build_string_array_encoded(&["A1", "A2"])),
            ("occupancy", build_float_encoded(&[0.1, 0.9])),
            ("Cartn_x", build_int_encoded(&[1, 2])),
            ("Cartn_y", build_int_encoded(&[0; 2])),
            ("Cartn_z", build_int_encoded(&[0; 2])),
        ],
    );
    for bytes in [cif.as_bytes(), &bcif] {
        let opts = ReadOptions::strict().altloc(AltlocSelect::HighestOccupancy);
        let parsed = read_structure_from_bytes(bytes, &opts).unwrap();
        let ir = ProteinIR::try_from(&parsed.structure).unwrap();
        assert_eq!(ir.atoms.x, [2.]);
        assert_eq!(
            ir.atoms.alternate_ids[0].as_ref().unwrap().as_bytes(),
            b"A2"
        );
    }
}

#[test]
fn atom_site_schema_is_shared_by_items_loops_and_binary_columns() {
    let broken_item = b"data_x\n_atom_site.label_atom_id\n_atom_site.label_comp_id ALA\n";
    let error = read_mmcif_from(&broken_item[..], &ReadOptions::strict()).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("missing value for _atom_site.label_atom_id")
    );
    let incomplete = b"data_x\n_atom_site.label_atom_id CA\n";
    assert!(matches!(
        read_mmcif_from(&incomplete[..], &ReadOptions::strict()),
        Err(MmCifError::MissingField(_))
    ));
    let duplicate = format!("{HDR}_ATOM_SITE.CARTN_X\nATOM N ALA A 1 0 0 0 1\n");
    assert!(
        read_mmcif_from(duplicate.as_bytes(), &ReadOptions::strict())
            .unwrap_err()
            .to_string()
            .contains("duplicate CIF column")
    );

    let mut columns = binary_coordinate_columns();
    columns.push(("CARTN_X", build_int_encoded(&[12])));
    let ok = read_bcif_from_bytes(&build_bcif(1, columns.clone()), &ReadOptions::strict()).unwrap();
    assert_eq!(ok.structure.models[0].chains[0].residues[0].atoms[0].x, 12.);
    columns.push(("Cartn_x", build_int_encoded(&[99])));
    let error = read_bcif_from_bytes(&build_bcif(1, columns), &ReadOptions::strict()).unwrap_err();
    assert!(error.to_string().contains("duplicate atom_site column"));
}

#[test]
fn malformed_modelcif_rows_are_located_and_counted_after_warning_cap() {
    let cif = format!(
        "{HDR}ATOM CA ALA A 1 0 0 0\n\
        loop_\n_ma_qa_metric_local.model_id\n_ma_qa_metric_local.label_asym_id\n\
        _ma_qa_metric_local.label_seq_id\n_ma_qa_metric_local.label_comp_id\n\
        _ma_qa_metric_local.metric_id\n_ma_qa_metric_local.metric_value\n\
        1 A 1 ALA 1 bad\n1 A 1 ALA 1 ?\n1 A 1 ALA 1 0.75\n"
    );
    let strict = read_mmcif_from(
        cif.as_bytes(),
        &ReadOptions::strict().modelcif_metrics(true),
    )
    .unwrap_err();
    assert!(strict.to_string().contains("_ma_qa_metric_local"));
    assert!(strict.to_string().contains("metric_value"));
    assert!(strict.line().is_some());

    let mut opts = ReadOptions::default().modelcif_metrics(true);
    opts.max_warnings = 0;
    let lenient = read_mmcif_from(cif.as_bytes(), &opts).unwrap();
    assert_eq!(lenient.modelcif_local_metrics.len(), 1);
    assert_eq!(lenient.stats.malformed_metadata_rows, 2);
    assert_eq!(lenient.stats.malformed_coordinate_rows, 0);
    assert_eq!(lenient.stats.warnings_suppressed, 2);
}

#[test]
fn assembled_output_budgets_apply_before_selection_and_flattening() {
    let cif = format!(
        "{HDR}_atom_site.pdbx_PDB_model_num\n_atom_site.label_alt_id\n\
        ATOM CA ALA A 1 1 0 0 1 A\nATOM CA ALA A 1 2 0 0 1 B\n\
        ATOM CA GLY A 2 3 0 0 1 .\nATOM CA ALA A 1 4 0 0 2 .\n"
    );
    let baseline = ReadOptions::strict()
        .model(ModelSelect::All)
        .altloc(AltlocSelect::FirstResidue);
    for (limits, expected) in [
        (
            ReadLimits {
                max_atoms: Some(1),
                ..ReadLimits::default()
            },
            "assembled atoms",
        ),
        (
            ReadLimits {
                max_residues: Some(1),
                ..ReadLimits::default()
            },
            "assembled residues",
        ),
        (
            ReadLimits {
                max_models: Some(1),
                ..ReadLimits::default()
            },
            "assembled models",
        ),
    ] {
        let opts = baseline.clone().limits(limits);
        assert!(
            matches!(read_mmcif_from(cif.as_bytes(), &opts), Err(MmCifError::ResourceLimit(stage)) if stage == expected)
        );
    }
    let one = read_mmcif_from(cif.as_bytes(), &baseline.model(ModelSelect::First)).unwrap();
    let limits = ReadLimits {
        max_atoms: Some(1),
        ..ReadLimits::default()
    };
    assert!(matches!(
        ProteinIR::from_structure_with_limits(&one.structure, limits),
        Err(MmCifError::ResourceLimit("ProteinIR atoms"))
    ));
}

#[cfg(feature = "serde")]
#[test]
fn exchange_consumers_share_the_same_acceptance_corpus() {
    let directory = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/exchange");
    for name in [
        "valid",
        "invalid-flags",
        "invalid-ownership",
        "invalid-alternate-projection",
    ] {
        let input = std::fs::read_to_string(format!("{directory}/{name}.json")).unwrap();
        let result = ProteinIR::read_exchange(&mut serde_json::Deserializer::from_str(&input));
        assert_eq!(result.is_ok(), name == "valid", "{name}");
    }
}

#[test]
fn malformed_polymer_metadata_reports_the_category_instead_of_disappearing() {
    let cif = format!(
        "{HDR}ATOM CA ALA A 1 0 0 0\n\
        _struct_asym.id A\n_struct_asym.entity_id 1\n\
        loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n\
        1 invalid ALA\n1 1 ALA\n"
    );
    let error = read_mmcif_from(
        cif.as_bytes(),
        &ReadOptions::strict().polymer_metadata(true),
    )
    .unwrap_err();
    assert!(
        error
            .to_string()
            .contains("_entity_poly_seq: invalid or missing num")
    );
    let parsed = read_mmcif_from(
        cif.as_bytes(),
        &ReadOptions::default().polymer_metadata(true),
    )
    .unwrap();
    assert_eq!(parsed.stats.malformed_metadata_rows, 1);
    assert_eq!(parsed.polymer_chains[0].positions.len(), 1);
}
