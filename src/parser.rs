use crate::error::MmCifError;
use crate::model::{Atom, AtomName, Chain, ChainId, Model, Residue, ResidueName, Structure};
use smallvec::SmallVec;
use std::collections::HashMap;
use std::io::BufRead;
use std::sync::atomic::{AtomicU8, Ordering};

pub(crate) fn parse_structure<R: BufRead>(reader: R) -> Result<Structure, MmCifError> {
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
            );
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

struct AtomRow {
    group_is_atom: Option<bool>,
    atom_name: Option<Option<AtomName>>,
    residue_name: Option<ResidueName>,
    chain_id: Option<ChainId>,
    chain_error: Option<String>,
    seq_id: Option<i32>,
    seq_error: Option<String>,
    x: Option<f32>,
    x_error: Option<String>,
    y: Option<f32>,
    y_error: Option<String>,
    z: Option<f32>,
    z_error: Option<String>,
    keep_altloc: bool,
    keep_model: bool,
}

impl Default for AtomRow {
    fn default() -> Self {
        Self {
            group_is_atom: None,
            atom_name: None,
            residue_name: None,
            chain_id: None,
            chain_error: None,
            seq_id: None,
            seq_error: None,
            x: None,
            x_error: None,
            y: None,
            y_error: None,
            z: None,
            z_error: None,
            keep_altloc: true,
            keep_model: true,
        }
    }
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
    ) {
        if Some(index) == idx_group_pdb {
            self.group_is_atom = Some(token == "ATOM");
        }
        if Some(index) == idx_label_atom_id {
            self.atom_name = Some(AtomName::from_label_atom_id(token));
        }
        if Some(index) == idx_label_comp_id {
            self.residue_name = Some(ResidueName::from_label_comp_id(token));
        }
        if Some(index) == idx_label_asym_id {
            match ChainId::from_label_asym_id(token) {
                Some(id) => self.chain_id = Some(id),
                None => self.chain_error = Some(token.to_string()),
            }
        }
        if Some(index) == idx_label_seq_id {
            match parse_i32(token) {
                Ok(v) => self.seq_id = Some(v),
                Err(err) => {
                    self.seq_error = Some(match err {
                        MmCifError::Parse(msg) => msg,
                        other => other.to_string(),
                    })
                }
            }
        }
        if Some(index) == idx_cartn_x {
            match parse_f32(token) {
                Ok(v) => self.x = Some(v),
                Err(err) => {
                    self.x_error = Some(match err {
                        MmCifError::Parse(msg) => msg,
                        other => other.to_string(),
                    })
                }
            }
        }
        if Some(index) == idx_cartn_y {
            match parse_f32(token) {
                Ok(v) => self.y = Some(v),
                Err(err) => {
                    self.y_error = Some(match err {
                        MmCifError::Parse(msg) => msg,
                        other => other.to_string(),
                    })
                }
            }
        }
        if Some(index) == idx_cartn_z {
            match parse_f32(token) {
                Ok(v) => self.z = Some(v),
                Err(err) => {
                    self.z_error = Some(match err {
                        MmCifError::Parse(msg) => msg,
                        other => other.to_string(),
                    })
                }
            }
        }
        if Some(index) == idx_label_alt_id {
            self.keep_altloc = token == "." || token == "A" || token == "?";
        }
        if Some(index) == idx_model {
            self.keep_model = token == "1" || token == "1.0";
        }
    }

    fn emit(
        &mut self,
        model: &mut Model,
        chain_index: &mut HashMap<ChainId, usize>,
    ) -> Result<(), MmCifError> {
        let keep_atom = match self.group_is_atom {
            Some(val) => val,
            None => return Err(MmCifError::MissingField("_atom_site.group_PDB")),
        };
        if !keep_atom {
            return Ok(());
        }

        if !self.keep_model {
            return Ok(());
        }

        if !self.keep_altloc {
            return Ok(());
        }

        let atom_name = match self.atom_name {
            Some(name) => name,
            None => return Err(MmCifError::MissingField("_atom_site.label_atom_id")),
        };
        let atom_name = match atom_name {
            Some(name) => name,
            None => return Ok(()),
        };

        let residue_name = match self.residue_name {
            Some(val) => val,
            None => return Err(MmCifError::MissingField("_atom_site.label_comp_id")),
        };

        if let Some(id) = &self.chain_error {
            return Err(MmCifError::InvalidChainId(id.clone()));
        }
        let chain_id = match self.chain_id {
            Some(val) => val,
            None => return Err(MmCifError::MissingField("_atom_site.label_asym_id")),
        };

        if let Some(err) = &self.seq_error {
            return Err(MmCifError::Parse(err.clone()));
        }
        let seq_id = match self.seq_id {
            Some(val) => val,
            None => return Err(MmCifError::MissingField("_atom_site.label_seq_id")),
        };

        if let Some(err) = &self.x_error {
            return Err(MmCifError::Parse(err.clone()));
        }
        let x = match self.x {
            Some(val) => val,
            None => return Err(MmCifError::MissingField("_atom_site.Cartn_x")),
        };
        if let Some(err) = &self.y_error {
            return Err(MmCifError::Parse(err.clone()));
        }
        let y = match self.y {
            Some(val) => val,
            None => return Err(MmCifError::MissingField("_atom_site.Cartn_y")),
        };
        if let Some(err) = &self.z_error {
            return Err(MmCifError::Parse(err.clone()));
        }
        let z = match self.z {
            Some(val) => val,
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
            let token = bytes_to_string(&bytes[start..self.pos]);
            if self.pos < bytes.len() {
                self.pos += 1;
            }
            return Ok(token);
        }

        let start = self.pos;
        let end = find_token_end(bytes, start);
        self.pos = end;
        let token = bytes_to_string(&bytes[start..end]);
        Ok(token)
    }
}

#[inline]
fn bytes_to_string(bytes: &[u8]) -> String {
    // Source is a valid UTF-8 line buffer; token boundaries are ASCII delimiters.
    unsafe { std::str::from_utf8_unchecked(bytes).to_owned() }
}

#[inline]
fn is_delim(ch: u8) -> bool {
    ch == b' ' || ch == b'\t' || ch == b'\r' || ch == b'\n' || ch == b'#'
}

#[inline]
fn find_token_end(bytes: &[u8], start: usize) -> usize {
    #[cfg(target_arch = "x86_64")]
    {
        if has_avx2() {
            // SAFETY: guarded by runtime CPU feature detection.
            unsafe {
                return find_token_end_avx2(bytes, start);
            }
        }
    }

    #[cfg(target_arch = "aarch64")]
    {
        if has_neon() {
            // SAFETY: guarded by runtime CPU feature detection.
            unsafe {
                return find_token_end_neon(bytes, start);
            }
        }
    }

    find_token_end_scalar(bytes, start)
}

#[inline]
fn find_token_end_scalar(bytes: &[u8], start: usize) -> usize {
    let mut i = start;
    while i < bytes.len() {
        if is_delim(bytes[i]) {
            return i;
        }
        i += 1;
    }
    bytes.len()
}

#[cfg(target_arch = "x86_64")]
#[inline]
fn has_avx2() -> bool {
    static AVX2_STATE: AtomicU8 = AtomicU8::new(0);
    match AVX2_STATE.load(Ordering::Relaxed) {
        2 => true,
        1 => false,
        _ => {
            let detected = std::arch::is_x86_feature_detected!("avx2");
            AVX2_STATE.store(if detected { 2 } else { 1 }, Ordering::Relaxed);
            detected
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[inline]
fn has_neon() -> bool {
    static NEON_STATE: AtomicU8 = AtomicU8::new(0);
    match NEON_STATE.load(Ordering::Relaxed) {
        2 => true,
        1 => false,
        _ => {
            let detected = std::arch::is_aarch64_feature_detected!("neon");
            NEON_STATE.store(if detected { 2 } else { 1 }, Ordering::Relaxed);
            detected
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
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

#[cfg(target_arch = "aarch64")]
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
