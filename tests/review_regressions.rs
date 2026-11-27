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
