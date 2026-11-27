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
