use std::fs;
use std::path::PathBuf;

use kira_mmcif::{
    AtomName, ChainId, MmCifError, ProteinIR, ResidueName, StructureFormat, read_bcif_structure,
    read_structure, read_structure_with_format,
};
use tempfile::TempDir;

struct CifFile {
    path: PathBuf,
    _dir: TempDir,
}

fn write_temp_cif(contents: &str) -> CifFile {
    let dir = tempfile::Builder::new()
        .prefix("kira_mmcif_")
        .tempdir()
        .expect("tempdir");
    let path = dir.path().join("input.cif");
    fs::write(&path, contents).expect("write cif");
    CifFile { path, _dir: dir }
}

fn write_temp_bcif(bytes: &[u8]) -> CifFile {
    let dir = tempfile::Builder::new()
        .prefix("kira_mmcif_")
        .tempdir()
        .expect("tempdir");
    let path = dir.path().join("input.bcif");
    fs::write(&path, bytes).expect("write bcif");
    CifFile { path, _dir: dir }
}

#[derive(Clone)]
enum Msg {
    Int(i64),
    Str(String),
    Bin(Vec<u8>),
    Array(Vec<Msg>),
    Map(Vec<(Msg, Msg)>),
}

fn enc(v: &Msg, out: &mut Vec<u8>) {
    match v {
        Msg::Int(i) if *i >= 0 && *i <= 127 => out.push(*i as u8),
        Msg::Int(i) if (-32..=-1).contains(i) => out.push(*i as i8 as u8),
        Msg::Int(i) if *i >= 0 && *i <= u8::MAX as i64 => {
            out.push(0xcc);
            out.push(*i as u8);
        }
        Msg::Int(i) if *i >= 0 && *i <= u16::MAX as i64 => {
            out.push(0xcd);
            out.extend_from_slice(&(*i as u16).to_be_bytes());
        }
        Msg::Int(i) if *i >= 0 && *i <= u32::MAX as i64 => {
            out.push(0xce);
            out.extend_from_slice(&(*i as u32).to_be_bytes());
        }
        Msg::Int(i) if *i >= i8::MIN as i64 && *i <= i8::MAX as i64 => {
            out.push(0xd0);
            out.push(*i as i8 as u8);
        }
        Msg::Int(i) if *i >= i16::MIN as i64 && *i <= i16::MAX as i64 => {
            out.push(0xd1);
            out.extend_from_slice(&(*i as i16).to_be_bytes());
        }
        Msg::Int(i) if *i >= i32::MIN as i64 && *i <= i32::MAX as i64 => {
            out.push(0xd2);
            out.extend_from_slice(&(*i as i32).to_be_bytes());
        }
        Msg::Int(i) => {
            out.push(0xd3);
            out.extend_from_slice(&i.to_be_bytes());
        }
        Msg::Str(s) => {
            let bytes = s.as_bytes();
            if bytes.len() <= 31 {
                out.push(0xa0 | bytes.len() as u8);
            } else if bytes.len() <= u8::MAX as usize {
                out.push(0xd9);
                out.push(bytes.len() as u8);
            } else if bytes.len() <= u16::MAX as usize {
                out.push(0xda);
                out.extend_from_slice(&(bytes.len() as u16).to_be_bytes());
            } else {
                out.push(0xdb);
                out.extend_from_slice(&(bytes.len() as u32).to_be_bytes());
            }
            out.extend_from_slice(bytes);
        }
        Msg::Bin(bytes) => {
            if bytes.len() <= u8::MAX as usize {
                out.push(0xc4);
                out.push(bytes.len() as u8);
            } else if bytes.len() <= u16::MAX as usize {
                out.push(0xc5);
                out.extend_from_slice(&(bytes.len() as u16).to_be_bytes());
            } else {
                out.push(0xc6);
                out.extend_from_slice(&(bytes.len() as u32).to_be_bytes());
            }
            out.extend_from_slice(bytes);
        }
        Msg::Array(items) => {
            if items.len() <= 15 {
                out.push(0x90 | items.len() as u8);
            } else if items.len() <= u16::MAX as usize {
                out.push(0xdc);
                out.extend_from_slice(&(items.len() as u16).to_be_bytes());
            } else {
                out.push(0xdd);
                out.extend_from_slice(&(items.len() as u32).to_be_bytes());
            }
            for item in items {
                enc(item, out);
            }
        }
        Msg::Map(entries) => {
            if entries.len() <= 15 {
                out.push(0x80 | entries.len() as u8);
            } else if entries.len() <= u16::MAX as usize {
                out.push(0xde);
                out.extend_from_slice(&(entries.len() as u16).to_be_bytes());
            } else {
                out.push(0xdf);
                out.extend_from_slice(&(entries.len() as u32).to_be_bytes());
            }
            for (k, v) in entries {
                enc(k, out);
                enc(v, out);
            }
        }
    }
}

fn msg_map(entries: Vec<(&str, Msg)>) -> Msg {
    Msg::Map(
        entries
            .into_iter()
            .map(|(k, v)| (Msg::Str(k.to_string()), v))
            .collect(),
    )
}

fn i32_bytes(values: &[i32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(values.len() * 4);
    for v in values {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

fn f32_bytes(values: &[f32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(values.len() * 4);
    for v in values {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

fn build_string_array_encoded(values: &[&str]) -> Msg {
    let mut dict: Vec<&str> = Vec::new();
    let mut indices = Vec::with_capacity(values.len());
    for v in values {
        let idx = if let Some(pos) = dict.iter().position(|x| x == v) {
            pos as i32
        } else {
            dict.push(*v);
            (dict.len() - 1) as i32
        };
        indices.push(idx);
    }

    let mut string_data = Vec::new();
    let mut offsets = Vec::with_capacity(dict.len() + 1);
    offsets.push(0i32);
    for item in &dict {
        string_data.extend_from_slice(item.as_bytes());
        offsets.push(string_data.len() as i32);
    }

    let string_array = msg_map(vec![
        ("kind", Msg::Str("StringArray".to_string())),
        (
            "dataEncoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(4)),
            ])]),
        ),
        ("stringData", Msg::Bin(string_data)),
        (
            "offsetEncoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(3)),
            ])]),
        ),
        ("offsets", Msg::Bin(i32_bytes(&offsets))),
    ]);

    msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![
                string_array,
                msg_map(vec![
                    ("kind", Msg::Str("ByteArray".to_string())),
                    ("type", Msg::Int(3)),
                ]),
            ]),
        ),
        ("data", Msg::Bin(i32_bytes(&indices))),
    ])
}

fn build_int_encoded(values: &[i32]) -> Msg {
    msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(3)),
            ])]),
        ),
        ("data", Msg::Bin(i32_bytes(values))),
    ])
}

fn build_float_encoded(values: &[f32]) -> Msg {
    msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("ByteArray".to_string())),
                ("type", Msg::Int(32)),
            ])]),
        ),
        ("data", Msg::Bin(f32_bytes(values))),
    ])
}

fn build_atom_site_bcif() -> Vec<u8> {
    let rows = 4usize;
    let columns = vec![
        msg_map(vec![
            ("name", Msg::Str("group_PDB".to_string())),
            (
                "data",
                build_string_array_encoded(&["ATOM", "ATOM", "ATOM", "ATOM"]),
            ),
        ]),
        msg_map(vec![
            ("name", Msg::Str("label_atom_id".to_string())),
            ("data", build_string_array_encoded(&["N", "CA", "C", "O"])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("label_comp_id".to_string())),
            (
                "data",
                build_string_array_encoded(&["ALA", "ALA", "ALA", "ALA"]),
            ),
        ]),
        msg_map(vec![
            ("name", Msg::Str("label_asym_id".to_string())),
            ("data", build_string_array_encoded(&["A", "A", "A", "A"])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("label_seq_id".to_string())),
            ("data", build_int_encoded(&[1, 1, 1, 1])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("Cartn_x".to_string())),
            ("data", build_float_encoded(&[1.0, 1.5, 2.0, 2.5])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("Cartn_y".to_string())),
            ("data", build_float_encoded(&[2.0, 2.5, 3.0, 3.5])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("Cartn_z".to_string())),
            ("data", build_float_encoded(&[3.0, 3.5, 4.0, 4.5])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("label_alt_id".to_string())),
            ("data", build_string_array_encoded(&[".", ".", ".", "."])),
        ]),
        msg_map(vec![
            ("name", Msg::Str("pdbx_PDB_model_num".to_string())),
            ("data", build_int_encoded(&[1, 1, 1, 1])),
        ]),
    ];

    let root = msg_map(vec![
        ("version", Msg::Int(1)),
        (
            "dataBlocks",
            Msg::Array(vec![msg_map(vec![
                ("header", Msg::Str("test".to_string())),
                (
                    "categories",
                    Msg::Array(vec![msg_map(vec![
                        ("name", Msg::Str("atom_site".to_string())),
                        ("rowCount", Msg::Int(rows as i64)),
                        ("columns", Msg::Array(columns)),
                    ])]),
                ),
            ])]),
        ),
    ]);

    let mut out = Vec::new();
    enc(&root, &mut out);
    out
}

#[test]
fn parse_basic_structure() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
ATOM C ALA A 1 2.0 3.0 4.0
ATOM O ALA A 1 2.5 3.5 4.5
"#;
    let f = write_temp_cif(cif);
    let structure = read_structure(&f.path).expect("read structure");

    assert_eq!(structure.models.len(), 1);
    let model = &structure.models[0];
    assert_eq!(model.chains.len(), 1);
    let chain = &model.chains[0];
    assert_eq!(chain.id.as_str(), "A");
    assert_eq!(chain.residues.len(), 1);
    let residue = &chain.residues[0];
    assert_eq!(residue.name, ResidueName::ALA);
    assert_eq!(residue.seq_id, Some(1));
    assert_eq!(residue.atoms.len(), 4);
    assert_eq!(residue.atoms[0].name, AtomName::N);
}

#[test]
fn filters_altloc_and_model() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 . 1
ATOM CA ALA A 1 1.1 2.1 3.1 B 1
ATOM C ALA A 1 1.2 2.2 3.2 A 2
ATOM O ALA A 1 1.3 2.3 3.3 A 1
"#;
    let f = write_temp_cif(cif);
    let structure = read_structure(&f.path).expect("read structure");

    let residue = &structure.models[0].chains[0].residues[0];
    let names: Vec<_> = residue.atoms.iter().map(|a| a.name).collect();
    assert_eq!(names, vec![AtomName::N, AtomName::O]);
}

#[test]
fn ignores_hetatm_and_non_backbone() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A 1 1.0 2.0 3.0
HETATM CA ALA A 1 1.5 2.5 3.5
ATOM CB ALA A 1 1.7 2.7 3.7
ATOM C ALA A 1 2.0 3.0 4.0
"#;
    let f = write_temp_cif(cif);
    let structure = read_structure(&f.path).expect("read structure");

    let residue = &structure.models[0].chains[0].residues[0];
    assert_eq!(residue.atoms.len(), 2);
    assert_eq!(residue.atoms[0].name, AtomName::N);
    assert_eq!(residue.atoms[1].name, AtomName::C);
}

#[test]
fn residues_are_sorted_by_seq_id() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N GLY A 2 1.0 2.0 3.0
ATOM CA GLY A 2 1.1 2.1 3.1
ATOM N ALA A 1 1.2 2.2 3.2
ATOM CA ALA A 1 1.3 2.3 3.3
"#;
    let f = write_temp_cif(cif);
    let structure = read_structure(&f.path).expect("read structure");

    let residues = &structure.models[0].chains[0].residues;
    assert_eq!(residues.len(), 2);
    assert_eq!(residues[0].seq_id, Some(1));
    assert_eq!(residues[1].seq_id, Some(2));
}

#[test]
fn protein_ir_adapter_smoke() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
ATOM C ALA A 1 2.0 3.0 4.0
ATOM O ALA A 1 2.5 3.5 4.5
"#;
    let f = write_temp_cif(cif);
    let structure = read_structure(&f.path).expect("read structure");
    let ir = ProteinIR::try_from(&structure).expect("protein ir");

    assert_eq!(ir.chains.len(), 1);
    assert_eq!(ir.residues.len(), 1);
    assert_eq!(ir.atoms.x.len(), 4);
    assert_eq!(ir.atoms.atom_kind, vec![0, 1, 2, 3]);
    // half-open range
    assert_eq!(ir.chains[0].residue_start, 0);
    assert_eq!(ir.chains[0].residue_end, 1);
    assert_eq!(ir.chains[0].residue_count(), 1);
}

#[test]
fn parse_binary_cif_with_unified_api() {
    let bcif = build_atom_site_bcif();
    let f = write_temp_bcif(&bcif);

    let structure = read_structure(&f.path).expect("read binary cif");
    assert_eq!(structure.models.len(), 1);
    let residue = &structure.models[0].chains[0].residues[0];
    assert_eq!(residue.name, ResidueName::ALA);
    assert_eq!(residue.seq_id, Some(1));
    assert_eq!(residue.atoms.len(), 4);
    assert_eq!(residue.atoms[0].name, AtomName::N);
}

#[test]
fn parse_binary_cif_with_explicit_format() {
    let bcif = build_atom_site_bcif();
    let f = write_temp_bcif(&bcif);

    let structure =
        read_structure_with_format(&f.path, StructureFormat::Bcif).expect("read binary cif");
    assert_eq!(structure.models[0].chains.len(), 1);
    assert_eq!(
        structure.models[0].chains[0].residues[0].atoms[3].name,
        AtomName::O
    );
}

#[test]
fn parse_binary_cif_with_explicit_reader() {
    let bcif = build_atom_site_bcif();
    let f = write_temp_bcif(&bcif);
    let structure = read_bcif_structure(&f.path).expect("read bcif");

    assert_eq!(structure.models[0].chains.len(), 1);
    assert_eq!(structure.models[0].chains[0].residues.len(), 1);
    assert_eq!(
        structure.models[0].chains[0].residues[0].name,
        ResidueName::ALA
    );
}

#[test]
fn multi_char_chain_id_is_accepted() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA AA 1 1.0 2.0 3.0
ATOM CA ALA AA 1 1.5 2.5 3.5
ATOM N GLY BB 1 2.0 3.0 4.0
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    let chains = &s.models[0].chains;
    assert_eq!(chains.len(), 2);
    assert_eq!(chains[0].id, ChainId::from_label_asym_id("AA").unwrap());
    assert_eq!(chains[1].id, ChainId::from_label_asym_id("BB").unwrap());
    assert_ne!(
        ChainId::from_label_asym_id("A").unwrap(),
        ChainId::from_label_asym_id("a").unwrap(),
        "case is preserved"
    );
}

#[test]
fn case_insensitive_keywords_and_tags() {
    let cif = r#"DATA_test
LOOP_
_ATOM_SITE.GROUP_PDB
_ATOM_SITE.LABEL_ATOM_ID
_ATOM_SITE.LABEL_COMP_ID
_ATOM_SITE.LABEL_ASYM_ID
_ATOM_SITE.LABEL_SEQ_ID
_ATOM_SITE.CARTN_X
_ATOM_SITE.CARTN_Y
_ATOM_SITE.CARTN_Z
ATOM N ALA A 1 1.0 2.0 3.0
ATOM CA ALA A 1 1.5 2.5 3.5
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    assert_eq!(s.models[0].chains.len(), 1);
    assert_eq!(s.models[0].chains[0].residues[0].atoms.len(), 2);
}

#[test]
fn quoted_strings_with_inner_quote() {
    // Token 'O5'-link' is a quoted string containing an apostrophe in the
    // middle. With a correct closing-rule (' followed by whitespace) the entire
    // O5'-link literal should be a single token. Here it lands in label_comp_id
    // and falls through to UNK.
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N 'O5'-link' A 1 1.0 2.0 3.0
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    // Residue is UNK (unknown comp_id), but the row must NOT have caused a
    // tokenizer error.
    let res = &s.models[0].chains[0].residues[0];
    assert_eq!(res.name, ResidueName::UNK);
}

#[test]
fn model_filter_accepts_one_dot_zero_and_padded() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
ATOM N ALA A 1 1.0 2.0 3.0 01
ATOM CA ALA A 1 1.5 2.5 3.5 1.000
ATOM C ALA A 1 2.0 3.0 4.0 2
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    let res = &s.models[0].chains[0].residues[0];
    // 01 and 1.000 are kept; 2 is dropped.
    assert_eq!(res.atoms.len(), 2);
}

#[test]
fn seq_id_dot_is_none() {
    let cif = r#"data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM N ALA A . 1.0 2.0 3.0
ATOM CA ALA A . 1.5 2.5 3.5
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    let res = &s.models[0].chains[0].residues[0];
    assert_eq!(res.seq_id, None);
    assert_eq!(res.atoms.len(), 2);
}

#[test]
fn empty_or_non_mmcif_input_is_an_error() {
    let f = write_temp_cif("");
    let result = read_structure(&f.path);
    assert!(matches!(result, Err(_)));
}

#[test]
fn missing_atom_site_loop_is_an_error() {
    let cif = "data_test\n_some.other_value foo\n";
    let f = write_temp_cif(cif);
    let result = read_structure(&f.path);
    assert!(matches!(result, Err(MmCifError::MissingField("_atom_site"))));
}

#[test]
fn comment_in_data_is_ignored() {
    let cif = r#"data_test
# header comment
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
# inline-row comment ignored after value boundary
ATOM N ALA A 1 1.0 2.0 3.0 # trailing comment
"#;
    let f = write_temp_cif(cif);
    let s = read_structure(&f.path).expect("read");
    assert_eq!(s.models[0].chains[0].residues[0].atoms.len(), 1);
}

#[test]
fn bcif_msgpack_huge_header_does_not_oom() {
    // Map header claims 4 billion entries but stream is empty -> must error
    // quickly without allocating gigabytes.
    let mut bytes = vec![0xdfu8]; // map32
    bytes.extend_from_slice(&u32::MAX.to_be_bytes());
    let f = write_temp_bcif(&bytes);
    let result = read_bcif_structure(&f.path);
    assert!(matches!(result, Err(_)));
}

#[test]
fn bcif_rle_bomb_rejected() {
    // Build a minimal BCIF where a column claims a huge RLE expansion.
    let huge = (i32::MAX / 2) as i32;
    let mut run_data = Vec::new();
    // value=0, count=huge
    run_data.extend_from_slice(&0i32.to_le_bytes());
    run_data.extend_from_slice(&huge.to_le_bytes());

    let rle_encoded = msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![
                msg_map(vec![
                    ("kind", Msg::Str("RunLength".to_string())),
                    ("srcType", Msg::Int(3)),
                    ("srcSize", Msg::Int(1)),
                ]),
                msg_map(vec![
                    ("kind", Msg::Str("ByteArray".to_string())),
                    ("type", Msg::Int(3)),
                ]),
            ]),
        ),
        ("data", Msg::Bin(run_data)),
    ]);

    let columns = vec![msg_map(vec![
        ("name", Msg::Str("group_PDB".to_string())),
        ("data", rle_encoded),
    ])];

    let root = msg_map(vec![
        (
            "dataBlocks",
            Msg::Array(vec![msg_map(vec![
                (
                    "categories",
                    Msg::Array(vec![msg_map(vec![
                        ("name", Msg::Str("atom_site".to_string())),
                        ("rowCount", Msg::Int(1)),
                        ("columns", Msg::Array(columns)),
                    ])]),
                ),
            ])]),
        ),
    ]);

    let mut buf = Vec::new();
    enc(&root, &mut buf);
    let f = write_temp_bcif(&buf);

    let result = read_bcif_structure(&f.path);
    assert!(
        matches!(result, Err(MmCifError::ResourceLimit(_))),
        "expected ResourceLimit, got {result:?}"
    );
}

#[test]
fn bcif_unterminated_stream_errors() {
    // fixstr says 5 chars but only 2 are present.
    let bytes = vec![0xa5, b'A', b'B'];
    let f = write_temp_bcif(&bytes);
    let result = read_bcif_structure(&f.path);
    assert!(matches!(result, Err(MmCifError::Parse(_))));
}
