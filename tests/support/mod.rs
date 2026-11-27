//! Shared fixtures for the integration tests: temporary files, a small msgpack
//! encoder and BinaryCIF builders.
#![allow(dead_code)]

use std::fs;
use std::path::PathBuf;
use tempfile::TempDir;

pub struct TempFile {
    pub path: PathBuf,
    _dir: TempDir,
}

pub fn write_temp(name: &str, contents: &[u8]) -> TempFile {
    let dir = tempfile::Builder::new()
        .prefix("kira_mmcif_")
        .tempdir()
        .expect("tempdir");
    let path = dir.path().join(name);
    fs::write(&path, contents).expect("write fixture");
    TempFile { path, _dir: dir }
}

pub fn write_temp_cif(contents: &str) -> TempFile {
    write_temp("input.cif", contents.as_bytes())
}

pub fn write_temp_bcif(bytes: &[u8]) -> TempFile {
    write_temp("input.bcif", bytes)
}

pub fn write_temp_pdb(contents: &str) -> TempFile {
    write_temp("input.pdb", contents.as_bytes())
}

/// The eight columns every `_atom_site` loop in these tests starts with.
pub const HDR: &str = "data_test
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
";

/// Formats one fixed-column PDB coordinate record.
#[allow(clippy::too_many_arguments)]
pub fn pdb_atom(
    record: &str,
    serial: i32,
    name: &str,
    altloc: char,
    res: &str,
    chain: char,
    seq: &str,
    icode: char,
    x: f32,
    y: f32,
    z: f32,
    occ: f32,
    b: f32,
) -> String {
    // Names shorter than four characters start one column in.
    let name = if name.len() < 4 {
        format!(" {name:<3}")
    } else {
        name.to_string()
    };
    format!(
        "{record:<6}{serial:>5} {name}{altloc}{res:>3} {chain}{seq:>4}{icode}   \
         {x:>8.3}{y:>8.3}{z:>8.3}{occ:>6.2}{b:>6.2}\n"
    )
}

#[derive(Clone)]
pub enum Msg {
    Nil,
    Bool(bool),
    Int(i64),
    Str(String),
    Bin(Vec<u8>),
    Array(Vec<Msg>),
    Map(Vec<(Msg, Msg)>),
}

pub fn enc(v: &Msg, out: &mut Vec<u8>) {
    match v {
        Msg::Nil => out.push(0xc0),
        Msg::Bool(value) => out.push(if *value { 0xc3 } else { 0xc2 }),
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

pub fn msg_map(entries: Vec<(&str, Msg)>) -> Msg {
    Msg::Map(
        entries
            .into_iter()
            .map(|(k, v)| (Msg::Str(k.to_string()), v))
            .collect(),
    )
}

pub fn i32_bytes(values: &[i32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(values.len() * 4);
    for v in values {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

pub fn f32_bytes(values: &[f32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(values.len() * 4);
    for v in values {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

/// Builds a spec-conformant `StringArray` column.
///
/// The column payload carries the per-row dictionary indices (decoded by
/// `dataEncoding`), `stringData` is the concatenated dictionary as a plain
/// msgpack string, and `offsets` cuts it into entries. This is the layout Mol*
/// and the RCSB `models.rcsb.org` service emit.
pub fn build_string_array_encoded(values: &[&str]) -> Msg {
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

    let mut string_data = String::new();
    let mut offsets = Vec::with_capacity(dict.len() + 1);
    offsets.push(0i32);
    for item in &dict {
        string_data.push_str(item);
        offsets.push(string_data.len() as i32);
    }

    let byte_array_i32 = || {
        msg_map(vec![
            ("kind", Msg::Str("ByteArray".to_string())),
            ("type", Msg::Int(3)),
        ])
    };

    msg_map(vec![
        (
            "encoding",
            Msg::Array(vec![msg_map(vec![
                ("kind", Msg::Str("StringArray".to_string())),
                ("dataEncoding", Msg::Array(vec![byte_array_i32()])),
                ("stringData", Msg::Str(string_data)),
                ("offsetEncoding", Msg::Array(vec![byte_array_i32()])),
                ("offsets", Msg::Bin(i32_bytes(&offsets))),
            ])]),
        ),
        ("data", Msg::Bin(i32_bytes(&indices))),
    ])
}

pub fn build_int_encoded(values: &[i32]) -> Msg {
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

pub fn build_float_encoded(values: &[f32]) -> Msg {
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

/// Wraps arbitrary columns into a one-block BinaryCIF file.
pub fn build_bcif(row_count: usize, columns: Vec<(&str, Msg)>) -> Vec<u8> {
    build_bcif_blocks(vec![vec![bcif_category("atom_site", row_count, columns)]])
}

pub fn bcif_category(name: &str, row_count: usize, columns: Vec<(&str, Msg)>) -> Msg {
    let columns = columns
        .into_iter()
        .map(|(name, data)| msg_map(vec![("name", Msg::Str(name.into())), ("data", data)]))
        .collect();
    raw_bcif_category(name, row_count, columns)
}

fn raw_bcif_category(name: &str, row_count: usize, columns: Vec<Msg>) -> Msg {
    msg_map(vec![
        ("name", Msg::Str(name.into())),
        ("rowCount", Msg::Int(row_count as i64)),
        ("columns", Msg::Array(columns)),
    ])
}

pub fn build_bcif_columns(row_count: usize, columns: Vec<Msg>) -> Vec<u8> {
    build_bcif_blocks(vec![vec![raw_bcif_category(
        "atom_site",
        row_count,
        columns,
    )]])
}

pub fn build_bcif_blocks(blocks: Vec<Vec<Msg>>) -> Vec<u8> {
    let data_blocks = blocks
        .into_iter()
        .enumerate()
        .map(|(index, categories)| {
            msg_map(vec![
                ("header", Msg::Str(format!("test{index}"))),
                ("categories", Msg::Array(categories)),
            ])
        })
        .collect();
    let root = msg_map(vec![
        ("version", Msg::Int(1)),
        ("encoder", Msg::Str("kira-mmcif tests".into())),
        ("dataBlocks", Msg::Array(data_blocks)),
    ]);
    let mut out = Vec::new();
    enc(&root, &mut out);
    out
}

/// The four-atom alanine used by most BinaryCIF tests.
pub fn build_atom_site_bcif() -> Vec<u8> {
    build_bcif(
        4,
        vec![
            ("group_PDB", build_string_array_encoded(&["ATOM"; 4])),
            (
                "label_atom_id",
                build_string_array_encoded(&["N", "CA", "C", "O"]),
            ),
            ("label_comp_id", build_string_array_encoded(&["ALA"; 4])),
            ("label_asym_id", build_string_array_encoded(&["A"; 4])),
            ("label_seq_id", build_int_encoded(&[1, 1, 1, 1])),
            ("Cartn_x", build_float_encoded(&[1.0, 1.5, 2.0, 2.5])),
            ("Cartn_y", build_float_encoded(&[2.0, 2.5, 3.0, 3.5])),
            ("Cartn_z", build_float_encoded(&[3.0, 3.5, 4.0, 4.5])),
            ("label_alt_id", build_string_array_encoded(&["."; 4])),
            ("pdbx_PDB_model_num", build_int_encoded(&[1, 1, 1, 1])),
        ],
    )
}
