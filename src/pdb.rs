//! Reader for the legacy fixed-column PDB format.
//!
//! Molecular-dynamics packages, docking suites, ColabFold and most structure
//! viewers still emit `.pdb` / `.ent`, so a coordinate reader that only speaks
//! mmCIF cannot be dropped into an existing pipeline. Only the coordinate
//! records are interpreted: `MODEL`, `ATOM`, `HETATM`, `ENDMDL` and `END`.

use std::io::BufRead;

use crate::builder::{AtomGroup, AtomRecord, StructureBuilder, accepts_atom};
use crate::error::MmCifError;
use crate::limits::read_text_line;
use crate::model::{AltlocId, AtomName, AuthorSeqId, ChainId, CompId, ResidueName};
use crate::numeric::{parse_f32, parse_hybrid36, parse_i32, trim_ascii};
use crate::options::{ParsedStructure, ReadOptions};
use crate::residues::standard_parent_bytes;

/// Byte ranges of the PDB v3.3 coordinate record, zero-based and half-open.
const NAME: (usize, usize) = (12, 16);
const ALTLOC: usize = 16;
const RES_NAME: (usize, usize) = (17, 20);
const CHAIN_ID: usize = 21;
const RES_SEQ: (usize, usize) = (22, 26);
const I_CODE: usize = 26;
const X: (usize, usize) = (30, 38);
const Y: (usize, usize) = (38, 46);
const Z: (usize, usize) = (46, 54);
const OCCUPANCY: (usize, usize) = (54, 60);
const B_FACTOR: (usize, usize) = (60, 66);
const SEG_ID: (usize, usize) = (72, 76);

pub(crate) fn parse_pdb<R: BufRead>(
    mut reader: R,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    let mut opts = opts.clone();
    opts.polymer_metadata = false;
    let mut builder = StructureBuilder::new(opts.clone());
    let mut line = Vec::with_capacity(128);
    let mut line_no = 0u64;
    let mut model_num = Some(1);
    let mut explicit_models = false;
    let mut segment = 0_u32;
    let mut modifications = std::collections::HashMap::new();
    let mut saw_coordinates = false;
    let mut saw_any = false;

    loop {
        line.clear();
        if read_text_line(&mut reader, &mut line, opts.limits.max_text_record_bytes)? == 0 {
            break;
        }
        line_no += 1;
        let record = trim_eol(&line);
        if record.is_empty() {
            continue;
        }
        saw_any = true;
        // The record name occupies columns 1–6. ENDMDL is a separate record.
        if record[..record.len().min(6)]
            .trim_ascii_end()
            .eq_ignore_ascii_case(b"END")
        {
            break;
        }

        let tag = record[..record.len().min(6)].trim_ascii_end();
        if tag.eq_ignore_ascii_case(b"MODRES") {
            if let Some((key, parent)) = modification(record) {
                modifications.insert(key, parent);
            }
            continue;
        }
        if tag.eq_ignore_ascii_case(b"TER") {
            segment = segment
                .checked_add(1)
                .ok_or(MmCifError::ResourceLimit("PDB segments"))?;
            continue;
        }
        if tag.eq_ignore_ascii_case(b"MODEL") {
            segment = 0;
            explicit_models = true;
            model_num = field(record, (10, 14))
                .and_then(parse_i32)
                .or_else(|| field(record, (6, record.len().min(80))).and_then(parse_i32));
            if model_num.is_none() {
                builder.bad_row(Some(line_no), "invalid PDB MODEL serial")?;
            }
            continue;
        }
        if record.len() >= 6 && record[..6].eq_ignore_ascii_case(b"ENDMDL") {
            if explicit_models {
                model_num = None;
            }
            continue;
        }

        let het = if record.len() >= 6 && record[..6].eq_ignore_ascii_case(b"HETATM") {
            true
        } else if record.len() >= 4 && record[..4].eq_ignore_ascii_case(b"ATOM") {
            false
        } else {
            continue;
        };

        saw_coordinates = true;
        let Some(model_num) = model_num else {
            builder.bad_row(Some(line_no), "coordinate outside a valid PDB MODEL")?;
            continue;
        };
        if !builder.select_model(model_num)? {
            continue;
        }

        // A truncated coordinate record cannot carry a z coordinate.
        if record.len() < Z.1 {
            builder.bad_row(Some(line_no), "truncated coordinate record")?;
            continue;
        }

        let Some(name) = AtomName::from_label_atom_id_bytes(&record[NAME.0..NAME.1]) else {
            continue;
        };

        let comp_bytes = trim_ascii(&record[RES_NAME.0..RES_NAME.1]);
        let comp_id = CompId::truncating(comp_bytes);
        let chain_bytes = trim_ascii(&record[CHAIN_ID..CHAIN_ID + 1]);
        let chain_id = if chain_bytes.is_empty() {
            // Some writers leave chainID blank and put the chain in segID.
            ChainId::from_bytes(trim_ascii(field_or_empty(record, SEG_ID)))
                .unwrap_or(ChainId::EMPTY)
        } else {
            ChainId::from_bytes(chain_bytes).unwrap_or(ChainId::EMPTY)
        };

        // Residue numbers above 9999 are written in hybrid-36 by CCTBX, phenix
        // and OpenMM.
        let Some(seq_id) = parse_hybrid36(&record[RES_SEQ.0..RES_SEQ.1], 4) else {
            builder.bad_row(Some(line_no), "invalid PDB residue number")?;
            continue;
        };

        let ins_code = match record.get(I_CODE).copied() {
            Some(c) if c != b' ' && c != b'.' && c != b'?' => Some(c),
            _ => None,
        };
        let parent = modifications
            .get(&(chain_id, seq_id, ins_code, comp_id))
            .copied()
            .or_else(|| standard_parent_bytes(comp_bytes));
        let group = if het {
            AtomGroup::Hetatm
        } else {
            AtomGroup::Atom
        };
        if !accepts_atom(&opts, group, name, true, parent) {
            continue;
        }
        let altloc = match record.get(ALTLOC).copied() {
            Some(c) if c != b' ' && c != b'.' && c != b'?' => Some(c),
            _ => None,
        };

        let (Some(x), Some(y), Some(z)) = (
            parse_f32(trim_ascii(&record[X.0..X.1])),
            parse_f32(trim_ascii(&record[Y.0..Y.1])),
            parse_f32(trim_ascii(&record[Z.0..Z.1])),
        ) else {
            builder.bad_row(Some(line_no), "unreadable coordinates")?;
            continue;
        };

        let optional = |range| {
            field(record, range)
                .map(|value| parse_f32(value).ok_or(()))
                .transpose()
        };
        let (occupancy, b_factor) = match (optional(OCCUPANCY), optional(B_FACTOR)) {
            (Ok(occupancy), Ok(b_factor)) => (occupancy, b_factor),
            (occupancy, _) => {
                let column = if occupancy.is_err() {
                    "occupancy"
                } else {
                    "B-factor"
                };
                builder.bad_row(Some(line_no), format!("invalid PDB {column}"))?;
                continue;
            }
        };

        let residue_name = if opts.map_modified_residues {
            parent.unwrap_or(ResidueName::UNK)
        } else {
            ResidueName::from_label_comp_id_bytes(comp_bytes)
        };

        builder.push(
            AtomRecord {
                label_asym_id: ChainId::EMPTY,
                auth_asym_id: chain_id,
                pdb_segment: Some(segment),
                entity_id: None,
                comp_id,
                residue_name,
                seq_id: Some(seq_id),
                author_seq_id: Some(AuthorSeqId::Number(seq_id)),
                use_author_key: true,
                ins_code,
                het,
                name,
                altloc: altloc.map(AltlocId::Byte),
                x,
                y,
                z,
                occupancy,
                b_factor,
            },
            Some(line_no),
        )?;
    }

    if !saw_any {
        return Err(MmCifError::parse("empty or non-PDB input"));
    }
    if !saw_coordinates {
        return Err(MmCifError::MissingField("ATOM/HETATM"));
    }

    builder.finish(None)
}

type ModificationKey = (ChainId, i32, Option<u8>, CompId);

fn modification(record: &[u8]) -> Option<(ModificationKey, ResidueName)> {
    let component = CompId::from_bytes(field(record, (12, 15))?)?;
    let chain = ChainId::from_bytes(trim_ascii(record.get(16..17)?))?;
    let number = parse_hybrid36(record.get(18..22)?, 4)?;
    let insertion = record
        .get(22)
        .copied()
        .filter(|value| !matches!(value, b' ' | b'.' | b'?'));
    let parent = ResidueName::from_label_comp_id_bytes(field(record, (24, 27))?);
    (parent != ResidueName::UNK).then_some(((chain, number, insertion, component), parent))
}

#[inline]
fn field(record: &[u8], range: (usize, usize)) -> Option<&[u8]> {
    if record.len() < range.1 {
        return None;
    }
    let value = trim_ascii(&record[range.0..range.1]);
    if value.is_empty() { None } else { Some(value) }
}

#[inline]
fn field_or_empty(record: &[u8], range: (usize, usize)) -> &[u8] {
    if record.len() < range.1 {
        return &[];
    }
    &record[range.0..range.1]
}

#[inline]
fn trim_eol(line: &[u8]) -> &[u8] {
    let mut end = line.len();
    while end > 0 && (line[end - 1] == b'\n' || line[end - 1] == b'\r') {
        end -= 1;
    }
    &line[..end]
}
