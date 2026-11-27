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
