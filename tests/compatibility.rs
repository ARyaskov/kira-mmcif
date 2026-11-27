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
