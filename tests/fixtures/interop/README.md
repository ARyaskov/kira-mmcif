# Real-format compatibility fixtures

The compressed inputs are unmodified RCSB downloads from the PDB archive.
The archive's [usage policy](https://www.wwpdb.org/about/usage-policies) dedicates
these files to the public domain under CC0 1.0.

- [1EJG](https://www.rcsb.org/structure/1EJG), crambin by Jelsch and colleagues.
  Tests alternate locations, occupancy and residue identifiers in three formats.
- [1L2Y](https://www.rcsb.org/structure/1L2Y), Trp-cage by Neidigh and colleagues.
  Tests selection of individual models from an NMR ensemble.

| File | Source | SHA-256 |
| --- | --- | --- |
| 1ejg.cif.gz | [RCSB mmCIF](https://files.rcsb.org/download/1ejg.cif.gz) | 871e6f26a3d68e6f33516ea0c7c5964b8eecf663f3d2a156f603052875426e11 |
| 1ejg.bcif.gz | [RCSB BinaryCIF](https://models.rcsb.org/1ejg.bcif.gz) | 4d2a7cf02ff48343e64a430dd34b5ed8d0c8c150e425b8719594b728425434d3 |
| 1ejg.pdb.gz | [RCSB PDB](https://files.rcsb.org/download/1ejg.pdb.gz) | f98ad03a654bc5a46dd1c80421e170cde34ffdff5087e6ca11d2d5abbf3abb34 |
| 1l2y.cif.gz | [RCSB mmCIF](https://files.rcsb.org/download/1l2y.cif.gz) | b8a2bd7e12c26fa920277703c6cfd1404ee189425f9f4b28658780e10106715e |
| 1l2y.bcif.gz | [RCSB BinaryCIF](https://models.rcsb.org/1l2y.bcif.gz) | 745b2de701d3440f07fde9536958ba06ffc51af439c1b8facec37e8c4ca403e8 |

The TSV files were produced with Gemmi 0.7.5. The mmCIF results were independently
checked with Biotite 2.0.0 reading the BinaryCIF inputs. Both outputs were
projected to protein backbone atoms before selecting one alternate per residue.
Run `python3 scripts/update_interop_oracles.py` with those versions to regenerate
the TSV files. The Rust tests run offline.

The synthetic Unicode pair was generated with Mol* 5.13.1. Its BinaryCIF
covers BMP and supplementary characters in two dictionary entries. Regenerate
it with the Mol* CLI below, run from this directory.

```sh
node /path/to/molstar/lib/commonjs/cli/cif2bcif/index.js molstar-unicode.cif molstar-unicode.bcif
```

## Extended corpus

- `1cx6.cif.gz` and `1cx6.bcif.gz` are the original CC0 PDB archive files for
  Gassner, Baase, and Matthews, [1CX6](https://www.rcsb.org/structure/1CX6).
  The expected rows cover the complete set of retained MSE backbone atoms.
- `1ejg.occupancy.tsv` records the highest-occupancy conformers on the selected
  backbone projection of 1EJG.
- The `ma-kul-lams-02-projected.*` files are based on the deposited model by
  Arkadiusz W. Kulczyk, [ModelArchive ma-kul-lams-02](https://doi.org/10.5452/ma-kul-lams-02).
  Only the entry, coordinate, and local quality metric categories were kept.
  The projection, its compressed formats and reference rows are distributed
  under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), the
  [ModelArchive default model license](https://modelarchive.org/terms-of-use).
  The BinaryCIF projection was encoded with Mol* 5.13.1.

Run `python3 scripts/update_extended_oracles.py` with Gemmi 0.7.5 to regenerate
the reference rows. To regenerate the ModelArchive projection, also pass
`--modelarchive-source` with the original
[ModelArchive download](https://www.modelarchive.org/doi/10.5452/ma-kul-lams-02.cif.gz).
The 1CX6 compressed inputs are available from
[RCSB mmCIF](https://files.rcsb.org/download/1cx6.cif.gz) and
[RCSB BinaryCIF](https://models.rcsb.org/1cx6.bcif.gz).

| Compressed input | SHA-256 |
| --- | --- |
| 1cx6.cif.gz | fc00fd85ebf9069bc349863dd7afd4627432521b4fadb41752d91c90c48aa114 |
| 1cx6.bcif.gz | 60b9481d72bc25fb0d64d0243053c75eaa8c69157f5703e00ed973d60937f40f |
| ma-kul-lams-02-projected.cif.gz | 6b980c7750917844aef1ae1ddf1811927a2a14f55440540349276e69936b4f2f |
| ma-kul-lams-02-projected.bcif.gz | dfc482eca583fbd936907330f8a6b7156214e4caf762c9ea2120a39da7546f99 |
