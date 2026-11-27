#![cfg(feature = "gzip")]

use std::collections::BTreeMap;
use std::path::Path;

use kira_mmcif::{AltlocSelect, ModelSelect, ReadOptions, read_structure_with_options};

type Atoms = BTreeMap<Vec<String>, [f32; 5]>;

const FIXTURES: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/interop");

fn oracle(tsv: &str) -> Atoms {
    tsv.lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let key = fields[..9].iter().map(|s| (*s).to_owned()).collect();
            let values = std::array::from_fn(|i| fields[9 + i].parse().unwrap());
            (key, values)
        })
        .collect()
}

fn coordinates(input: &str, select: ModelSelect) -> Atoms {
    let opts = ReadOptions::strict()
        .model(select)
        .altloc(AltlocSelect::FirstResidue)
        .include_polymer_hetatm(false);
    let parsed = read_structure_with_options(Path::new(FIXTURES).join(input), &opts).unwrap();
    assert!(parsed.warnings.is_empty());

    let mut result = Atoms::new();
    let mut insert = |key, values| {
        assert!(result.insert(key, values).is_none(), "duplicate atom key");
    };
    let code = |value: Option<u8>| {
        value
            .map(char::from)
            .map_or_else(String::new, |c| c.to_string())
    };
    for model in parsed.structure.models {
        for chain in model.chains {
            for residue in chain.residues {
                for atom in residue.atoms {
                    insert(
                        vec![
                            model.num.to_string(),
                            chain.id.to_string(),
                            chain.auth_id.to_string(),
                            residue.seq_id.map_or_else(String::new, |id| id.to_string()),
                            residue
                                .author_seq_id
                                .as_ref()
                                .map_or_else(String::new, ToString::to_string),
                            code(residue.ins_code),
                            residue.comp_id.to_string(),
                            atom.name.as_str().into(),
                            code(atom.altloc),
                        ],
                        [atom.x, atom.y, atom.z, atom.occupancy, atom.b_factor],
                    );
                }
            }
        }
    }
    result
}

fn assert_agrees(input: &str, select: ModelSelect, expected: &Atoms) {
    let actual = coordinates(input, select);
    assert_eq!(
        actual.keys().collect::<Vec<_>>(),
        expected.keys().collect::<Vec<_>>(),
        "{input}"
    );
    for (key, values) in actual {
        for (actual, expected) in values.into_iter().zip(expected[&key]) {
            assert!(
                (actual - expected).abs() <= 0.001,
                "{input} {key:?}: {actual} vs {expected}"
            );
        }
    }
}

#[test]
fn alternate_conformers_match_independent_readers() {
    let expected = oracle(include_str!("fixtures/interop/1ejg.cif.tsv"));
    for input in ["1ejg.cif.gz", "1ejg.bcif.gz"] {
        assert_agrees(input, ModelSelect::First, &expected);
    }
    let expected = oracle(include_str!("fixtures/interop/1ejg.pdb.tsv"));
    assert_agrees("1ejg.pdb.gz", ModelSelect::First, &expected);
}

#[test]
fn selected_nmr_models_match_independent_readers() {
    let expected = oracle(include_str!("fixtures/interop/1l2y.cif.tsv"));
    for serial in [1, 2] {
        let number = serial.to_string();
        let expected = expected
            .iter()
            .filter(|(key, _)| key[0] == number)
            .map(|(key, values)| (key.clone(), *values))
            .collect();
        for input in ["1l2y.cif.gz", "1l2y.bcif.gz"] {
            let select = if serial == 1 {
                ModelSelect::First
            } else {
                ModelSelect::Number(serial)
            };
            assert_agrees(input, select, &expected);
        }
    }
}

#[test]
fn declared_sequence_agrees_between_real_cif_and_bcif() {
    let opts = ReadOptions::strict().polymer_metadata(true);
    let cif = read_structure_with_options(Path::new(FIXTURES).join("1l2y.cif.gz"), &opts).unwrap();
    let bcif =
        read_structure_with_options(Path::new(FIXTURES).join("1l2y.bcif.gz"), &opts).unwrap();
    assert_eq!(cif.polymer_chains, bcif.polymer_chains);
    let chain = &cif.polymer_chains[0];
    assert_eq!(chain.positions.len(), 20);
    assert_eq!(chain.positions[0].components[0].as_str(), "ASN");
    assert_eq!(chain.positions[19].components[0].as_str(), "SER");
    assert!(chain.positions.iter().all(|p| p.observed_in_models == [1]));
}

#[test]
fn archive_modified_polymer_atoms_match_gemmi_in_both_formats() {
    use kira_mmcif::ResidueName;
    let reference: Vec<_> = include_str!("fixtures/interop/1cx6.mse.tsv")
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(reference.len(), 48);
    for file in ["1cx6.cif.gz", "1cx6.bcif.gz"] {
        let path = Path::new(FIXTURES).join(file);
        let parsed =
            read_structure_with_options(&path, &ReadOptions::strict().polymer_metadata(true))
                .unwrap();
        let model = &parsed.structure.models[0];
        let mut observed = 0;
        for chain in &model.chains {
            for residue in &chain.residues {
                if residue.comp_id.as_str() != "MSE" {
                    continue;
                }
                assert!(residue.het);
                assert_eq!(residue.name, ResidueName::MET);
                let number = residue.label_seq_id.unwrap().to_string();
                for atom in &residue.atoms {
                    let row = reference
                        .iter()
                        .find(|row| row[..3] == [chain.id.as_str(), &number, atom.name.as_str()])
                        .unwrap();
                    let actual = [
                        atom.x,
                        atom.y,
                        atom.z,
                        atom.occupancy_value().unwrap(),
                        atom.b_factor_value().unwrap(),
                    ];
                    for (value, expected) in actual.into_iter().zip(&row[3..]) {
                        assert!(
                            (value - expected.parse::<f32>().unwrap()).abs() <= 0.001,
                            "{file} {row:?}"
                        );
                    }
                    observed += 1;
                }
            }
        }
        assert_eq!(observed, reference.len(), "{file}");
        let filtered =
            read_structure_with_options(path, &ReadOptions::strict().include_polymer_hetatm(false))
                .unwrap();
        assert!(
            filtered.structure.models[0]
                .chains
                .iter()
                .flat_map(|chain| &chain.residues)
                .all(|residue| residue.comp_id.as_str() != "MSE")
        );
    }
}

#[test]
fn highest_occupancy_matches_archive_reference_in_both_cif_formats() {
    let expected: Vec<_> = include_str!("fixtures/interop/1ejg.occupancy.tsv")
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(expected.len(), 16);
    let opts = ReadOptions::strict().altloc(AltlocSelect::HighestOccupancy);
    for file in ["1ejg.cif.gz", "1ejg.bcif.gz"] {
        let parsed = read_structure_with_options(Path::new(FIXTURES).join(file), &opts).unwrap();
        let model = &parsed.structure.models[0];
        for row in &expected {
            let chain = model
                .chains
                .iter()
                .find(|chain| chain.id.as_str() == row[0])
                .unwrap();
            let residue = chain
                .residues
                .iter()
                .find(|residue| {
                    residue.label_seq_id == row[1].parse().ok()
                        && residue.comp_id.as_str() == row[2]
                })
                .unwrap();
            let atom = residue
                .atoms
                .iter()
                .find(|atom| atom.name.as_str() == row[3])
                .unwrap();
            assert_eq!(
                atom.altloc_id.as_ref().unwrap().as_bytes(),
                row[4].as_bytes(),
                "{file} {row:?}"
            );
            for (value, expected) in [atom.x, atom.y, atom.z, atom.occupancy_value().unwrap()]
                .into_iter()
                .zip(&row[5..])
            {
                assert!(
                    (value - expected.parse::<f32>().unwrap()).abs() <= 0.001,
                    "{file} {row:?}"
                );
            }
        }
    }
}

#[test]
fn modelarchive_local_metrics_match_gemmi_through_molstar_binary_cif() {
    let expected: Vec<_> = include_str!("fixtures/interop/ma-kul-lams-02.metrics.tsv")
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(expected.len(), 374);
    let opts = ReadOptions::strict().modelcif_metrics(true);
    for file in [
        "ma-kul-lams-02-projected.cif.gz",
        "ma-kul-lams-02-projected.bcif.gz",
    ] {
        let parsed = read_structure_with_options(Path::new(FIXTURES).join(file), &opts).unwrap();
        assert!(parsed.warnings.is_empty(), "{file}");
        assert_eq!(parsed.modelcif_local_metrics.len(), expected.len());
        for (metric, row) in parsed.modelcif_local_metrics.iter().zip(&expected) {
            assert_eq!(metric.model_num, row[0].parse::<i32>().unwrap());
            assert_eq!(metric.chain_id.as_str(), row[1]);
            assert_eq!(metric.label_seq_id, row[2].parse::<i32>().unwrap());
            assert_eq!(metric.comp_id.unwrap().as_str(), row[3]);
            assert_eq!(metric.metric_id, row[4]);
            assert_eq!(metric.name.as_deref(), Some(row[5]));
            assert!(
                (metric.value - row[6].parse::<f32>().unwrap()).abs() <= 0.001,
                "{file} {row:?}"
            );
        }
    }
}
