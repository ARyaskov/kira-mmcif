# Kira mmCIF

Low-level reader for protein backbone coordinates. It reads `_atom_site` from
text mmCIF, BinaryCIF (`.bcif`) and legacy PDB, and exposes a stable,
gemmi-inspired API with a deterministic, protein-oriented data contract.

Scope (by design):

- Reads mmCIF (STAR/CIF), BinaryCIF and PDB (`.pdb`, `.ent`), gzipped or not.
- Extracts coordinates from `_atom_site` and optionally reads declared protein sequences.
- Keeps backbone atoms; `CB` and `OXT` are available on request.
- Ignores symmetry operators, assembly generation, geometry validation and secondary structure.

## Installation

```toml
[dependencies]
kira-mmcif = "0.3"
```

## Usage

```rust
use kira_mmcif::{ProteinIR, Structure, read_structure};

let structure: Structure = read_structure("input.cif")?;   // mmCIF
let structure: Structure = read_structure("input.bcif")?;  // BinaryCIF
let structure: Structure = read_structure("input.pdb.gz")?; // gzipped PDB
let ir = ProteinIR::try_from(&structure)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`read_structure` detects the format from the leading bytes and uses the
file name when the bytes are inconclusive. Gzip is detected by its signature.
Text mmCIF and PDB are streamed through gzip decompression.
`read_structure_from` provides the same detection for any `BufRead` stream.

### Reading from memory

Nothing has to touch the filesystem, so responses from `files.rcsb.org`,
`models.rcsb.org` or an object store can be read directly:

```rust
use kira_mmcif::{ReadOptions, read_bcif_from_bytes, read_mmcif_from, read_structure_from_bytes};

let opts = ReadOptions::default();
let parsed = read_structure_from_bytes(&bytes, &opts)?;   // sniffs format and gzip
let parsed = read_bcif_from_bytes(&bytes, &opts)?;        // known BinaryCIF
let parsed = read_mmcif_from(&bytes[..], &opts)?;         // any BufRead
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Options

```rust
use kira_mmcif::{AtomSet, ModelSelect, ReadOptions, read_structure_with_options};

let opts = ReadOptions::default()
    .model(ModelSelect::Number(3))   // default: the first model in the file
    .atoms(AtomSet::BackboneCb)      // default: N, CA, C, O
    .lenient(true);                  // default: skip bad rows, collect warnings

let parsed = read_structure_with_options("input.cif", &opts)?;
for warning in &parsed.warnings {
    eprintln!("{warning}");          // "line 4213: row skipped: invalid Cartn_x: ?"
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

`ReadOptions::strict()` turns the first malformed row into an error instead.

## Data model

```rust
pub struct Structure { pub models: Vec<Model> }
pub struct Model     { pub num: i32, pub chains: Vec<Chain> }

pub struct Chain {
    pub id: ChainId,        // effective chain identifier
    pub label_id: Option<ChainId>, // original CIF label
    pub auth_id: ChainId,   // effective author ID
    pub pdb_segment: Option<u32>,
    pub residues: Vec<Residue>,
}

pub struct Residue {
    pub name: ResidueName,          // MSE is reported as MET
    pub comp_id: CompId,            // ... and the original id is kept here
    pub seq_id: Option<i32>,        // effective numeric position
    pub label_seq_id: Option<i32>, // original CIF label position
    pub entity_id: Option<Arc<str>>, // source entity when requested
    pub auth_seq_id: Option<i32>,   // numeric projection of auth_seq_id
    pub author_seq_id: Option<AuthorSeqId>, // complete author identifier
    pub ins_code: Option<u8>,       // pdbx_PDB_ins_code
    pub het: bool,
    pub atoms: SmallVec<[Atom; 4]>,
}

pub struct Atom {
    pub name: AtomName,
    pub altloc: Option<u8>,         // one-byte compatibility projection
    pub altloc_id: Option<AltlocId>, // full alternate identifier
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub occupancy: f32,
    pub b_factor: f32,   // raw B_iso_or_equiv or the PDB B-factor field
    pub value_presence: AtomValuePresence,
}
```

`ChainId` and `CompId` are fixed-size, `Copy`, `Hash`, `Ord` and never allocate.
`ChainId` accepts any printable ASCII up to 15 bytes, which covers the
biological-assembly ids `A-2`, `A-3` and multi-character `label_asym_id` values.
The mmCIF nulls `.` and `?` map to `ChainId::EMPTY`. Case is preserved, so `A`
and `a` are different chains.

`AtomName` is `N=0, CA=1, C=2, O=3, CB=4, OXT=5`. `ResidueName` covers the
canonical twenty plus `SEC` and `PYL`, with `UNK = 255`.

## ProteinIR

The flat, cache-friendly contract for downstream pipelines.

```rust
pub struct ProteinIR {
    pub model_number: Option<i32>,
    pub atoms: AtomSoA,
    pub residues: Vec<ResidueIR>,
    pub chains: Vec<ChainIR>,
}

pub struct AtomSoA {
    pub x: Vec<f32>,
    pub y: Vec<f32>,
    pub z: Vec<f32>,
    pub residue_idx: Vec<u32>,
    pub atom_kind: Vec<u8>,
    pub altloc: Vec<Option<u8>>,
    pub alternate_ids: Vec<Option<AltlocId>>,
    pub b_factor: Vec<f32>,
    pub occupancy: Vec<f32>,
    pub occupancy_present: Vec<bool>,
    pub b_factor_present: Vec<bool>,
}
```

`ResidueIR` carries `chain_id`, `comp_id`, `residue_name`, `residue_number`,
`auth_residue_number`, `author_seq_id`, `ins_code`, `het`, `atom_offset`, `atom_count` and the
`has_n` / `has_ca` / `has_c` / `has_o` flags. `ChainIR` carries `chain_id`,
`auth_chain_id` and the half-open range `[residue_start, residue_end)`.
`ProteinIR::try_from` requires exactly one model. `chain_positions` groups
coordinate variants that share a polymer position. `chain_sequence` emits one
letter per observed position and uses `X` when the observed variants disagree.

Enable `ReadOptions::polymer_metadata(true)` for the declared protein sequences
in mmCIF or BinaryCIF. The result's `polymer_chains` maps declared positions to
author numbering from the declared scheme and reports which selected models
have retained atoms at each position. Each position's `observations` holds
the coordinate-derived residue keys per model. Positions with missing
coordinates still appear. The reader uses
`_entity_poly_seq`, `_pdbx_poly_seq_scheme` and entity/chain declarations.
Legacy PDB inputs have no such mapping and return an empty metadata list.

Modified peptide parents come from a fixed [wwPDB CCD snapshot](src/ccd_parents.rs).
Run `python3 scripts/update_ccd_parents.py components.cif.gz src/ccd_parents.rs` to
regenerate the compact parent lookup and record the source checksum.

## Python and ModelCIF

With the `serde` feature, `ProteinIR::exchange()` validates column lengths,
numeric values, atom ownership and contiguous ranges before producing a
versioned serialization envelope. The included NumPy adapter and
`ProteinIR::read_exchange` consume [version 1](schema/protein-ir-v1.json).
Both check ownership, contiguous ranges, backbone flags, and the legacy
projection of full alternate identifiers. The chain index disambiguates
coordinate chains with identical effective IDs.

```sh
cargo run --quiet --features serde --example protein_ir_json -- input.cif > structure.json
PYTHONPATH=python python3 -c 'from kira_mmcif_numpy import load; print(load("structure.json").coordinates.shape)'
```

The adapter requires Python 3.10 or later and NumPy. Coordinates are an
`(n_atoms, 3)` float32 array. Atom-to-residue indices point into keys with
label and author numbering. Boolean masks describe backbone atom availability
and missing occupancy or B-factor values.

Enable `ReadOptions::modelcif_metrics(true)` to read
`ParsedStructure::modelcif_local_metrics` from `_ma_qa_metric_local` in
mmCIF and BinaryCIF. Metrics carry their model serial, label residue key and
declared name/type from `_ma_qa_metric`. The raw B-factor remains separate.
`Atom::b_factor_value()` and `Atom::occupancy_value()` distinguish a reported
numeric value from missing input, including when the reported value is zero.

## Reading rules

Required `_atom_site` columns: `label_atom_id`, `label_comp_id`, `Cartn_x`,
`Cartn_y`, `Cartn_z`, one of `label_asym_id` / `auth_asym_id`, and one of
`label_seq_id` / `auth_seq_id`. `group_PDB` defaults to `ATOM` when absent, so
the reduced loops written by prediction and docking tools are readable.

Optional columns used when present: `label_alt_id`, `pdbx_PDB_model_num`,
`auth_asym_id`, `auth_seq_id`, `pdbx_PDB_ins_code`, `occupancy`,
`B_iso_or_equiv`.

Filtering:

- `ATOM` rows are kept. `HETATM` rows are kept when they belong to a polymer,
  that is when `label_seq_id` is numeric and the component has a standard
  parent. This keeps `MSE`, `SEP`, `TPO`, `PTR`, `HYP`, `KCX` and around
  hundreds of other CCD components in the chain. With polymer metadata enabled,
  declared protein positions can retain unknown modified components as `UNK`.
  CIF entity references take precedence when available. Legacy PDB can use
  residue-specific `MODRES` records.
- By default the first model with coordinate records is selected before atom
  filtering, even when it ends up empty. Use `ModelSelect::All` to keep all
  models or `ModelSelect::Number` to select a serial. A missing requested serial
  returns `ModelNotFound`.
- `AltlocSelect::FirstAtom` keeps the first row for each atom name by default.
  Use `ReadOptions::altloc` with `FirstResidue` for a single consistent conformer,
  or `HighestOccupancy` to choose by the sum of occupancies over the selected
  atom set. Missing occupancies do not add weight. Both modes keep atoms
  shared by all conformers. Full identifiers are available in both
  `Structure` and `ProteinIR`.
- Only atoms in the selected `AtomSet` are kept.
- Component and atom names are matched case-sensitively, as gemmi does.

Ordering:

- Chains keep the order in which `label_asym_id` first appears.
- Residues are sorted by `label_seq_id` then insertion code; residues without a
  sequence number keep file order and go last. The sort is stable and only runs
  when the chain is not already in order.
- Legacy PDB coordinates retain residue input order, and `TER` splits segments
  even when the author chain ID repeats.
- Atoms keep file order within a residue.
- Only the first data block that carries coordinates is read.

## Errors and warnings

```rust
pub enum MmCifError {          // #[non_exhaustive]: match with a `_` arm
    Io(std::io::Error),
    Parse(ParseError),         // has an optional 1-based `line`
    MissingField(&'static str),
    InvalidChainId(String),
    InvalidModelCount(usize),
    InvalidProteinIr(&'static str),
    ModelNotFound(i32),
    UnsupportedFormat(String),
    UnsupportedEncoding(String),
    ResourceLimit(&'static str),
}
```

In the default lenient mode a malformed row becomes a `Warning` and the rest of
the file is read. `MmCifError::line()` and `Warning::line` give the 1-based
input line. Requested polymer and ModelCIF metadata also report malformed
values. The fields in `ParsedStructure::stats` retain totals when warning
messages are capped. Strict mode rejects a coordinate residue without either
identifier. Lenient mode recovers consecutive compatible atom records and
reports the ambiguity.

BinaryCIF decoding is bounded: run-length, integer-packing and string-array
expansions are capped, msgpack nesting is capped, and length headers are never
trusted for preallocation. A hostile file gets a `ResourceLimit` error rather
than an allocation the size of the header claims.

### Resource limits

`ReadOptions::limits(ReadLimits { ... })` configures per-read budgets.
The defaults allow 1 GiB of uncompressed input, 1 GiB of cumulative logical
BinaryCIF decode allocations, and 16 MiB for a physical text line or a
multiline CIF value. Assembly defaults allow 10,000 models, 10,000,000 residues
and 50,000,000 atoms, including alternate candidates before selection.
`ProteinIR::from_structure_with_limits` lets callers apply limits to the flat
copy as well. Set a field to `None` to disable that budget. Blocks
beyond an early stopping point do not count for plain streams. Gzip streams
also count any bytes read while verifying trailers. The BinaryCIF budget
counts intermediate buffers cumulatively and does not represent peak RSS or
the size of the returned structure.

## Features

| Feature | Default | Effect |
| --- | --- | --- |
| `gzip` | yes | transparent `.gz`, including multi-member `bgzip` output |
| `zlib-rs` | no | swaps flate2's backend for `zlib-rs`, still pure Rust; about 12% off the wall time of a large gzipped read |
| `serde` | no | `Serialize` / `Deserialize` on the data model; `ChainId` and `CompId` are strings |

## Build flags

The crate detects AVX2, AVX-512 and NEON at run time and picks the scanner once
per reader, so the published artifacts stay portable. Do not add
`-C target-cpu=native` or `-C target-feature=+avx2` unless you control the
machine that runs the result.

The manifest deliberately sets no `[profile.release]`: profile settings in a
library are ignored when it is built as a dependency, and `panic = "abort"`
would break `catch_unwind` for anyone who did pick them up.

## Non-goals

- No secondary structure, bonds, or geometry validation.
- No nucleic acids: only protein backbone atom names are recognised.
- No writing, and no exposure of CIF/STAR internals.

## License

MIT.

## Measured throughput

Release build, single thread, warm page cache, on one desktop x86-64 machine.
Numbers are from reading the file end to end into a `Structure`.

| Input | Size | Time | Throughput |
| --- | --- | --- | --- |
| RCSB `3J3Q.cif` (HIV capsid, 1356 chains, 1.25 M atoms kept) | 242 MB | 0.67 s | 362 MB/s |
| Synthetic 21-column `_atom_site`, 1 M rows | 85 MB | 0.24 s | 356 MB/s |
| The same file gzipped | 85 MB | 0.40 s | |
| The same file gzipped, `zlib-rs` feature | 85 MB | 0.35 s | |

Correctness on real files is checked against an independent reference reader.
Chain, residue and atom counts agree exactly on 1CBS, 1EJG, 2HHB, 5PTI, 1IGT,
1AON, 1BRR, 6VXX, 1MBN, the 1STP biological assembly, an AlphaFold model, and
3J3Q. The RCSB BinaryCIF of an entry yields the same structure as its mmCIF.
