use crate::model::{Atom, AtomName, Chain, ChainId, Model, Residue, ResidueName, Structure};
use smallvec::SmallVec;
use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

#[derive(Debug)]
pub enum MmCifError {
    Io(io::Error),
    Parse(String),
    MissingField(&'static str),
    InvalidChainId(String),
    InvalidModelCount(usize),
}

impl fmt::Display for MmCifError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(err) => write!(f, "io error: {err}"),
            Self::Parse(msg) => write!(f, "parse error: {msg}"),
            Self::MissingField(name) => write!(f, "missing required field: {name}"),
            Self::InvalidChainId(id) => write!(f, "invalid chain id: {id}"),
            Self::InvalidModelCount(count) => write!(f, "expected 1 model, got {count}"),
        }
    }
}

impl std::error::Error for MmCifError {}

impl From<io::Error> for MmCifError {
    fn from(err: io::Error) -> Self {
        Self::Io(err)
    }
}

pub fn read_structure<P: AsRef<Path>>(path: P) -> Result<Structure, MmCifError> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    parse_structure(reader)
}

fn parse_structure<R: BufRead>(reader: R) -> Result<Structure, MmCifError> {
    let mut tokenizer = Tokenizer::new(reader);
    let mut structure = Structure::default();
    structure.models.push(Model::default());

    while let Some(token) = tokenizer.next_token()? {
        if token == "loop_" {
            parse_loop(&mut tokenizer, &mut structure.models[0])?;
        }
    }

    for chain in &mut structure.models[0].chains {
        if chain.residues.is_empty() {
            continue;
        }
        let mut needs_sort = false;
        for i in 1..chain.residues.len() {
            if chain.residues[i - 1].seq_id > chain.residues[i].seq_id {
                needs_sort = true;
                break;
            }
        }
        if needs_sort {
            chain.residues.sort_by_key(|res| res.seq_id);
        }
    }

    Ok(structure)
}

fn parse_loop<R: BufRead>(
    tokenizer: &mut Tokenizer<R>,
    model: &mut Model,
) -> Result<(), MmCifError> {
    let mut tags = Vec::new();
    let mut first_value = None;

    while let Some(token) = tokenizer.next_token()? {
        if token.starts_with('_') {
            tags.push(token);
        } else {
            first_value = Some(token);
            break;
        }
    }

    if tags.is_empty() {
        return Err(MmCifError::Parse("loop_ without tags".into()));
    }

    let tag_count = tags.len();
    let atom_site = tags.iter().any(|t| t.starts_with("_atom_site."));

    let mut idx_group_pdb = None;
    let mut idx_label_atom_id = None;
    let mut idx_label_comp_id = None;
    let mut idx_label_asym_id = None;
    let mut idx_label_seq_id = None;
    let mut idx_cartn_x = None;
    let mut idx_cartn_y = None;
    let mut idx_cartn_z = None;
    let mut idx_label_alt_id = None;
    let mut idx_model = None;

    if atom_site {
        for (i, tag) in tags.iter().enumerate() {
            match tag.as_str() {
                "_atom_site.group_PDB" => idx_group_pdb = Some(i),
                "_atom_site.label_atom_id" => idx_label_atom_id = Some(i),
                "_atom_site.label_comp_id" => idx_label_comp_id = Some(i),
                "_atom_site.label_asym_id" => idx_label_asym_id = Some(i),
                "_atom_site.label_seq_id" => idx_label_seq_id = Some(i),
                "_atom_site.Cartn_x" => idx_cartn_x = Some(i),
                "_atom_site.Cartn_y" => idx_cartn_y = Some(i),
                "_atom_site.Cartn_z" => idx_cartn_z = Some(i),
                "_atom_site.label_alt_id" => idx_label_alt_id = Some(i),
                "_atom_site.pdbx_PDB_model_num" => idx_model = Some(i),
                _ => {}
            }
        }

        if idx_group_pdb.is_none() {
            return Err(MmCifError::MissingField("_atom_site.group_PDB"));
        }
        if idx_label_atom_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_atom_id"));
        }
        if idx_label_comp_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_comp_id"));
        }
        if idx_label_asym_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_asym_id"));
        }
        if idx_label_seq_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_seq_id"));
        }
        if idx_cartn_x.is_none() {
            return Err(MmCifError::MissingField("_atom_site.Cartn_x"));
        }
        if idx_cartn_y.is_none() {
            return Err(MmCifError::MissingField("_atom_site.Cartn_y"));
        }
        if idx_cartn_z.is_none() {
            return Err(MmCifError::MissingField("_atom_site.Cartn_z"));
        }
    }

    let mut value_index = 0usize;
    let mut current = AtomRow::default();
    let mut chain_index: HashMap<ChainId, usize> = HashMap::new();
    for (i, chain) in model.chains.iter().enumerate() {
        chain_index.insert(chain.id, i);
    }

    let mut pending = first_value;
    loop {
        let token = if let Some(value) = pending.take() {
            value
        } else {
            match tokenizer.next_token()? {
                Some(tok) => tok,
                None => {
                    if value_index != 0 {
                        return Err(MmCifError::Parse("incomplete loop row".into()));
                    }
                    break;
                }
            }
        };

        if value_index == 0 && is_loop_terminator(&token) {
            tokenizer.push_back(token);
            break;
        }

        if atom_site {
            current.capture(
                value_index,
                &token,
                idx_group_pdb,
                idx_label_atom_id,
                idx_label_comp_id,
                idx_label_asym_id,
                idx_label_seq_id,
                idx_cartn_x,
                idx_cartn_y,
                idx_cartn_z,
                idx_label_alt_id,
                idx_model,
            )?;
        }

        value_index += 1;
        if value_index == tag_count {
            if atom_site {
                current.emit(model, &mut chain_index)?;
            }
            current = AtomRow::default();
            value_index = 0;
        }
    }

    Ok(())
}

fn is_loop_terminator(token: &str) -> bool {
    token == "loop_"
        || token == "stop_"
        || token.starts_with("data_")
        || token.starts_with("save_")
        || token.starts_with('_')
}

#[derive(Default)]
struct AtomRow {
    group_pdb: Option<String>,
    label_atom_id: Option<String>,
    label_comp_id: Option<String>,
    label_asym_id: Option<String>,
    label_seq_id: Option<String>,
    cartn_x: Option<String>,
    cartn_y: Option<String>,
    cartn_z: Option<String>,
    label_alt_id: Option<String>,
    model_num: Option<String>,
}

impl AtomRow {
    #[allow(clippy::too_many_arguments)]
    fn capture(
        &mut self,
        index: usize,
        token: &str,
        idx_group_pdb: Option<usize>,
        idx_label_atom_id: Option<usize>,
        idx_label_comp_id: Option<usize>,
        idx_label_asym_id: Option<usize>,
        idx_label_seq_id: Option<usize>,
        idx_cartn_x: Option<usize>,
        idx_cartn_y: Option<usize>,
        idx_cartn_z: Option<usize>,
        idx_label_alt_id: Option<usize>,
        idx_model: Option<usize>,
    ) -> Result<(), MmCifError> {
        if Some(index) == idx_group_pdb {
            self.group_pdb = Some(token.to_string());
        }
        if Some(index) == idx_label_atom_id {
            self.label_atom_id = Some(token.to_string());
        }
        if Some(index) == idx_label_comp_id {
            self.label_comp_id = Some(token.to_string());
        }
        if Some(index) == idx_label_asym_id {
            self.label_asym_id = Some(token.to_string());
        }
        if Some(index) == idx_label_seq_id {
            self.label_seq_id = Some(token.to_string());
        }
        if Some(index) == idx_cartn_x {
            self.cartn_x = Some(token.to_string());
        }
        if Some(index) == idx_cartn_y {
            self.cartn_y = Some(token.to_string());
        }
        if Some(index) == idx_cartn_z {
            self.cartn_z = Some(token.to_string());
        }
        if Some(index) == idx_label_alt_id {
            self.label_alt_id = Some(token.to_string());
        }
        if Some(index) == idx_model {
            self.model_num = Some(token.to_string());
        }
        Ok(())
    }

    fn emit(
        &mut self,
        model: &mut Model,
        chain_index: &mut HashMap<ChainId, usize>,
    ) -> Result<(), MmCifError> {
        let group = match &self.group_pdb {
            Some(val) => val.as_str(),
            None => return Err(MmCifError::MissingField("_atom_site.group_PDB")),
        };
        if group != "ATOM" {
            return Ok(());
        }

        if let Some(model_num) = &self.model_num {
            if model_num != "1" && model_num != "1.0" {
                return Ok(());
            }
        }

        if let Some(alt_id) = &self.label_alt_id {
            if alt_id != "." && alt_id != "A" && alt_id != "?" {
                return Ok(());
            }
        }

        let atom_name = match &self.label_atom_id {
            Some(val) => AtomName::from_label_atom_id(val.as_str()),
            None => return Err(MmCifError::MissingField("_atom_site.label_atom_id")),
        };
        let atom_name = match atom_name {
            Some(name) => name,
            None => return Ok(()),
        };

        let residue_name = match &self.label_comp_id {
            Some(val) => ResidueName::from_label_comp_id(val.as_str()),
            None => return Err(MmCifError::MissingField("_atom_site.label_comp_id")),
        };

        let chain_id = match &self.label_asym_id {
            Some(val) => ChainId::from_label_asym_id(val)
                .ok_or_else(|| MmCifError::InvalidChainId(val.clone()))?,
            None => return Err(MmCifError::MissingField("_atom_site.label_asym_id")),
        };

        let seq_id = match &self.label_seq_id {
            Some(val) => parse_i32(val)?,
            None => return Err(MmCifError::MissingField("_atom_site.label_seq_id")),
        };

        let x = match &self.cartn_x {
            Some(val) => parse_f32(val)?,
            None => return Err(MmCifError::MissingField("_atom_site.Cartn_x")),
        };
        let y = match &self.cartn_y {
            Some(val) => parse_f32(val)?,
            None => return Err(MmCifError::MissingField("_atom_site.Cartn_y")),
        };
        let z = match &self.cartn_z {
            Some(val) => parse_f32(val)?,
            None => return Err(MmCifError::MissingField("_atom_site.Cartn_z")),
        };

        let chain_pos = if let Some(pos) = chain_index.get(&chain_id).copied() {
            pos
        } else {
            let pos = model.chains.len();
            model.chains.push(Chain {
                id: chain_id,
                residues: Vec::new(),
            });
            chain_index.insert(chain_id, pos);
            pos
        };

        let residues = &mut model.chains[chain_pos].residues;
        let use_existing = residues
            .last()
            .map(|res| res.seq_id == seq_id && res.name == residue_name)
            .unwrap_or(false);

        if !use_existing {
            residues.push(Residue {
                name: residue_name,
                seq_id,
                atoms: SmallVec::new(),
            });
        }

        let residue = residues.last_mut().expect("residue exists");
        residue.atoms.push(Atom {
            name: atom_name,
            x,
            y,
            z,
        });

        Ok(())
    }
}

fn parse_i32(text: &str) -> Result<i32, MmCifError> {
    if text == "." || text == "?" {
        return Err(MmCifError::Parse("missing integer".into()));
    }
    text.parse::<i32>()
        .map_err(|_| MmCifError::Parse(format!("invalid integer: {text}")))
}

fn parse_f32(text: &str) -> Result<f32, MmCifError> {
    if text == "." || text == "?" {
        return Err(MmCifError::Parse("missing float".into()));
    }
    text.parse::<f32>()
        .map_err(|_| MmCifError::Parse(format!("invalid float: {text}")))
}

struct Tokenizer<R: BufRead> {
    reader: R,
    line: String,
    pos: usize,
    pushback: Option<String>,
}

impl<R: BufRead> Tokenizer<R> {
    fn new(reader: R) -> Self {
        Self {
            reader,
            line: String::new(),
            pos: 0,
            pushback: None,
        }
    }

    fn push_back(&mut self, token: String) {
        self.pushback = Some(token);
    }

    fn next_token(&mut self) -> Result<Option<String>, MmCifError> {
        if let Some(token) = self.pushback.take() {
            return Ok(Some(token));
        }

        loop {
            if self.pos >= self.line.len() {
                self.line.clear();
                let bytes = self.reader.read_line(&mut self.line)?;
                if bytes == 0 {
                    return Ok(None);
                }
                self.pos = 0;
            }

            if self.pos == 0 && self.line.starts_with(';') {
                let mut value = String::new();
                let line_trim = self.line.trim_end_matches(['\r', '\n']);
                if line_trim.len() > 1 {
                    value.push_str(&line_trim[1..]);
                }

                loop {
                    self.line.clear();
                    let bytes = self.reader.read_line(&mut self.line)?;
                    if bytes == 0 {
                        return Err(MmCifError::Parse("unterminated semicolon text".into()));
                    }
                    if self.line.starts_with(';') {
                        self.pos = 0;
                        break;
                    }
                    if !value.is_empty() {
                        value.push('\n');
                    }
                    value.push_str(self.line.trim_end_matches(['\r', '\n']));
                }
                return Ok(Some(value));
            }

            while self.pos < self.line.len() {
                let ch = self.line.as_bytes()[self.pos];
                if ch == b' ' || ch == b'\t' || ch == b'\r' || ch == b'\n' {
                    self.pos += 1;
                    continue;
                }
                if ch == b'#' {
                    self.pos = self.line.len();
                    break;
                }
                return Ok(Some(self.read_token()?));
            }
        }
    }

    fn read_token(&mut self) -> Result<String, MmCifError> {
        let bytes = self.line.as_bytes();
        if self.pos >= bytes.len() {
            return Ok(String::new());
        }
        let quote = bytes[self.pos];
        if quote == b'\'' || quote == b'"' {
            self.pos += 1;
            let start = self.pos;
            while self.pos < bytes.len() && bytes[self.pos] != quote {
                self.pos += 1;
            }
            let token = String::from_utf8_lossy(&bytes[start..self.pos]).to_string();
            if self.pos < bytes.len() {
                self.pos += 1;
            }
            return Ok(token);
        }

        let start = self.pos;
        let end = find_token_end(bytes, start);
        self.pos = end;
        let token = String::from_utf8_lossy(&bytes[start..end]).to_string();
        Ok(token)
    }
}

#[inline]
fn is_delim(ch: u8) -> bool {
    ch == b' ' || ch == b'\t' || ch == b'\r' || ch == b'\n' || ch == b'#'
}

#[inline]
fn find_token_end(bytes: &[u8], start: usize) -> usize {
    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    {
        unsafe {
            return find_token_end_avx2(bytes, start);
        }
    }

    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    {
        unsafe {
            return find_token_end_neon(bytes, start);
        }
    }

    #[cfg(not(any(
        all(target_arch = "x86_64", target_feature = "avx2"),
        all(target_arch = "aarch64", target_feature = "neon")
    )))]
    {
        let mut i = start;
        while i < bytes.len() {
            if is_delim(bytes[i]) {
                return i;
            }
            i += 1;
        }
        bytes.len()
    }
}

#[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
#[inline]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn find_token_end_avx2(bytes: &[u8], start: usize) -> usize {
    use std::arch::x86_64::*;

    let len = bytes.len();
    let mut i = start;
    let space = _mm256_set1_epi8(b' ' as i8);
    let tab = _mm256_set1_epi8(b'\t' as i8);
    let cr = _mm256_set1_epi8(b'\r' as i8);
    let lf = _mm256_set1_epi8(b'\n' as i8);
    let hash = _mm256_set1_epi8(b'#' as i8);

    while i + 32 <= len {
        let chunk = _mm256_loadu_si256(bytes.as_ptr().add(i) as *const __m256i);
        let mut mask = _mm256_cmpeq_epi8(chunk, space);
        mask = _mm256_or_si256(mask, _mm256_cmpeq_epi8(chunk, tab));
        mask = _mm256_or_si256(mask, _mm256_cmpeq_epi8(chunk, cr));
        mask = _mm256_or_si256(mask, _mm256_cmpeq_epi8(chunk, lf));
        mask = _mm256_or_si256(mask, _mm256_cmpeq_epi8(chunk, hash));
        let bits = _mm256_movemask_epi8(mask);
        if bits != 0 {
            return i + bits.trailing_zeros() as usize;
        }
        i += 32;
    }

    while i < len {
        if is_delim(bytes[i]) {
            return i;
        }
        i += 1;
    }
    len
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[target_feature(enable = "neon")]
#[inline]
#[allow(unsafe_op_in_unsafe_fn)]
unsafe fn find_token_end_neon(bytes: &[u8], start: usize) -> usize {
    use std::arch::aarch64::*;

    let len = bytes.len();
    let mut i = start;
    let space = vdupq_n_u8(b' ');
    let tab = vdupq_n_u8(b'\t');
    let cr = vdupq_n_u8(b'\r');
    let lf = vdupq_n_u8(b'\n');
    let hash = vdupq_n_u8(b'#');

    while i + 16 <= len {
        let chunk = vld1q_u8(bytes.as_ptr().add(i));
        let mut mask = vceqq_u8(chunk, space);
        mask = vorrq_u8(mask, vceqq_u8(chunk, tab));
        mask = vorrq_u8(mask, vceqq_u8(chunk, cr));
        mask = vorrq_u8(mask, vceqq_u8(chunk, lf));
        mask = vorrq_u8(mask, vceqq_u8(chunk, hash));
        if vmaxvq_u8(mask) != 0 {
            let mut j = i;
            let end = i + 16;
            while j < end {
                if is_delim(bytes[j]) {
                    return j;
                }
                j += 1;
            }
        }
        i += 16;
    }

    while i < len {
        if is_delim(bytes[i]) {
            return i;
        }
        i += 1;
    }
    len
}
