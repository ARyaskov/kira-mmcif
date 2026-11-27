use crate::builder::{AtomRecord, StructureBuilder};
use crate::error::MmCifError;
use crate::model::{AtomName, AuthorSeqId, ChainId, CompId, ResidueName};
use crate::numeric::{is_null, parse_f32, parse_i32};
use crate::options::{ParsedStructure, ReadOptions};
use crate::residues::standard_parent_bytes;
use std::io::BufRead;

pub(crate) const READ_BUFFER_CAPACITY: usize = 256 * 1024;

pub(crate) fn parse_mmcif<R: BufRead>(
    reader: R,
    opts: &ReadOptions,
) -> Result<ParsedStructure, MmCifError> {
    let opts = opts.clone();
    let mut tokenizer = Tokenizer::new(reader);
    let mut builder = StructureBuilder::new(opts.clone());
    let mut saw_atom_site = false;
    let mut saw_any_token = false;
    let mut kv_row = RowAcc::default();
    let mut kv_active = false;
    let mut tag_buf: Vec<u8> = Vec::with_capacity(64);

    enum Action {
        Eof,
        Loop,
        DataBlock,
        Item,
        Other,
    }

    loop {
        let action = match tokenizer.next_token()? {
            None => Action::Eof,
            Some(token) => {
                saw_any_token = true;
                if !token.quoted && eq_ci(token.bytes, b"loop_") {
                    Action::Loop
                } else if !token.quoted && starts_with_ci(token.bytes, b"data_") {
                    Action::DataBlock
                } else if !token.quoted && token.bytes.first() == Some(&b'_') {
                    tag_buf.clear();
                    tag_buf.extend_from_slice(token.bytes);
                    Action::Item
                } else {
                    Action::Other
                }
            }
        };

        match action {
            Action::Eof => break,
            Action::Other => {}
            Action::DataBlock => {
                // Only the first data block that carries coordinates is read.
                // Concatenated files would otherwise merge unrelated entries
                // into one model.
                if kv_active {
                    kv_row.emit(&mut builder, None)?;
                    kv_row = RowAcc::default();
                    kv_active = false;
                }
                if saw_atom_site {
                    break;
                }
            }
            Action::Loop => {
                if kv_active {
                    kv_row.emit(&mut builder, None)?;
                    kv_row = RowAcc::default();
                    kv_active = false;
                }
                saw_atom_site |= parse_loop(&mut tokenizer, &mut builder, &opts)?;
            }
            Action::Item => {
                // A non-looped `_atom_site.*` item block describes a single
                // row. Small predicted models and hand-written test files use
                // this form, which is valid CIF.
                let line = tokenizer.line();
                let field = if starts_with_ci(&tag_buf, b"_atom_site.") {
                    Field::from_tag(&tag_buf)
                } else {
                    Field::Ignore
                };
                let is_atom_site_item = starts_with_ci(&tag_buf, b"_atom_site.");
                match tokenizer.next_token()? {
                    None => break,
                    Some(value) => {
                        if is_atom_site_item {
                            saw_atom_site = true;
                            kv_active = true;
                            kv_row.capture(field, value.bytes, &opts, line);
                        }
                    }
                }
            }
        }
    }

    if kv_active {
        kv_row.emit(&mut builder, None)?;
    }

    if !saw_any_token {
        return Err(MmCifError::parse("empty or non-mmCIF input"));
    }
    if !saw_atom_site {
        return Err(MmCifError::MissingField("_atom_site"));
    }

    let (structure, mut warnings) = builder.finish();
    if structure.atom_count() == 0 {
        warnings.push(crate::error::Warning {
            line: None,
            message: "an _atom_site loop was read but no atom passed the filters".into(),
        });
    }
    Ok(ParsedStructure {
        structure,
        warnings,
    })
}

/// Returns true if the consumed loop was an `_atom_site` loop.
fn parse_loop<R: BufRead>(
    tokenizer: &mut Tokenizer<R>,
    builder: &mut StructureBuilder,
    opts: &ReadOptions,
) -> Result<bool, MmCifError> {
    let mut dispatch: Vec<Field> = Vec::new();
    let mut tag_count = 0usize;
    let mut atom_site: Option<bool> = None;
    let mut first_value: Option<(Vec<u8>, bool)> = None;

    while let Some(token) = tokenizer.next_token()? {
        if !token.quoted && token.bytes.first() == Some(&b'_') {
            if atom_site.is_none() {
                // Every tag in a CIF loop shares one category, so the first tag
                // decides whether the loop is worth decoding at all.
                atom_site = Some(starts_with_ci(token.bytes, b"_atom_site."));
            }
            if atom_site == Some(true) {
                dispatch.push(Field::from_tag(token.bytes));
            }
            tag_count += 1;
        } else {
            first_value = Some((token.bytes.to_vec(), token.quoted));
            break;
        }
    }

    if tag_count == 0 {
        return Err(MmCifError::parse_at(tokenizer.line(), "loop_ without tags"));
    }
    let atom_site = atom_site.unwrap_or(false);

    if atom_site {
        require_columns(&dispatch, tokenizer.line())?;
    }

    let mut value_index = 0usize;
    let mut row = RowAcc::default();
    let mut row_line = tokenizer.line();

    if let Some((value, quoted)) = first_value.take() {
        if !quoted && is_loop_terminator(&value) {
            tokenizer.push_back(&value, quoted);
            return Ok(atom_site);
        }
        if atom_site {
            row.capture(dispatch[0], &value, opts, row_line);
        }
        value_index = 1;
        if value_index == tag_count {
            if atom_site {
                row.emit(builder, Some(row_line))?;
            }
            row = RowAcc::default();
            value_index = 0;
            row_line = tokenizer.line();
        }
    }

    loop {
        let mut terminator: Option<(Vec<u8>, bool)> = None;
        match tokenizer.next_token()? {
            None => {
                if value_index != 0 {
                    if opts.lenient {
                        builder.warn(Some(tokenizer.line()), "truncated final loop row");
                    } else {
                        return Err(MmCifError::parse_at(
                            tokenizer.line(),
                            "incomplete loop row",
                        ));
                    }
                }
                break;
            }
            Some(token) => {
                if value_index == 0 && !token.quoted && is_loop_terminator(token.bytes) {
                    terminator = Some((token.bytes.to_vec(), token.quoted));
                } else if atom_site && !row.skip_rest {
                    row.capture(dispatch[value_index], token.bytes, opts, row_line);
                }
            }
        }

        if let Some((bytes, quoted)) = terminator {
            tokenizer.push_back(&bytes, quoted);
            break;
        }

        value_index += 1;
        if value_index == tag_count {
            if atom_site {
                row.emit(builder, Some(row_line))?;
            }
            row = RowAcc::default();
            value_index = 0;
            row_line = tokenizer.line();
        }
    }

    Ok(atom_site)
}

/// The reader needs a name, a component, coordinates, some chain id and some
/// residue number. Everything else is optional, which lets it read the reduced
/// `_atom_site` loops written by prediction and docking tools.
fn require_columns(dispatch: &[Field], line: u64) -> Result<(), MmCifError> {
    let has = |f: Field| dispatch.contains(&f);
    if !has(Field::LabelAtomId) {
        return Err(MmCifError::MissingField("_atom_site.label_atom_id"));
    }
    if !has(Field::LabelCompId) {
        return Err(MmCifError::MissingField("_atom_site.label_comp_id"));
    }
    if !has(Field::CartnX) {
        return Err(MmCifError::MissingField("_atom_site.Cartn_x"));
    }
    if !has(Field::CartnY) {
        return Err(MmCifError::MissingField("_atom_site.Cartn_y"));
    }
    if !has(Field::CartnZ) {
        return Err(MmCifError::MissingField("_atom_site.Cartn_z"));
    }
    if !has(Field::LabelAsymId) && !has(Field::AuthAsymId) {
        return Err(MmCifError::MissingField("_atom_site.label_asym_id"));
    }
    if !has(Field::LabelSeqId) && !has(Field::AuthSeqId) {
        let _ = line;
        return Err(MmCifError::MissingField("_atom_site.label_seq_id"));
    }
    Ok(())
}

fn is_loop_terminator(token: &[u8]) -> bool {
    eq_ci(token, b"loop_")
        || eq_ci(token, b"stop_")
        || eq_ci(token, b"global_")
        || starts_with_ci(token, b"data_")
        || starts_with_ci(token, b"save_")
        || (!token.is_empty() && token[0] == b'_')
}

#[inline]
fn starts_with_ci(token: &[u8], prefix: &[u8]) -> bool {
    token.len() >= prefix.len() && token[..prefix.len()].eq_ignore_ascii_case(prefix)
}

#[inline]
fn eq_ci(a: &[u8], b: &[u8]) -> bool {
    a.eq_ignore_ascii_case(b)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Field {
    Ignore,
    GroupPdb,
    LabelAtomId,
    LabelCompId,
    LabelAsymId,
    LabelSeqId,
    CartnX,
    CartnY,
    CartnZ,
    LabelAltId,
    ModelNum,
    AuthAsymId,
    AuthSeqId,
    InsCode,
    Occupancy,
    BIso,
}

impl Field {
    fn from_tag(tag: &[u8]) -> Self {
        // CIF tags are case-insensitive.
        const TABLE: &[(&[u8], Field)] = &[
            (b"_atom_site.group_PDB", Field::GroupPdb),
            (b"_atom_site.label_atom_id", Field::LabelAtomId),
            (b"_atom_site.label_comp_id", Field::LabelCompId),
            (b"_atom_site.label_asym_id", Field::LabelAsymId),
            (b"_atom_site.label_seq_id", Field::LabelSeqId),
            (b"_atom_site.Cartn_x", Field::CartnX),
            (b"_atom_site.Cartn_y", Field::CartnY),
            (b"_atom_site.Cartn_z", Field::CartnZ),
            (b"_atom_site.label_alt_id", Field::LabelAltId),
            (b"_atom_site.pdbx_PDB_model_num", Field::ModelNum),
            (b"_atom_site.auth_asym_id", Field::AuthAsymId),
            (b"_atom_site.auth_seq_id", Field::AuthSeqId),
            (b"_atom_site.pdbx_PDB_ins_code", Field::InsCode),
            (b"_atom_site.occupancy", Field::Occupancy),
            (b"_atom_site.B_iso_or_equiv", Field::BIso),
        ];
        for (name, field) in TABLE {
            if eq_ci(tag, name) {
                return *field;
            }
        }
        Self::Ignore
    }
}

/// One `_atom_site` row under construction.
///
/// Values are parsed as their column arrives, so nothing is copied. Once a
/// filter rejects the row, `skip_rest` stops all further work on it, which
/// skips the three coordinate conversions for every side-chain atom and every
/// ligand row.
struct RowAcc {
    het: bool,
    group_seen: bool,
    name: Option<AtomName>,
    altloc: Option<u8>,
    comp: CompId,
    comp_seen: bool,
    parent: Option<ResidueName>,
    asym: ChainId,
    asym_seen: bool,
    auth_asym: ChainId,
    auth_asym_seen: bool,
    seq: Option<i32>,
    seq_seen: bool,
    auth_seq: Option<AuthorSeqId>,
    auth_seq_seen: bool,
    ins: Option<u8>,
    x: f32,
    y: f32,
    z: f32,
    coords_seen: u8,
    occupancy: f32,
    b_factor: f32,
    model: i32,
    skip_rest: bool,
    error: Option<(Option<u64>, String)>,
}

impl Default for RowAcc {
    fn default() -> Self {
        Self {
            het: false,
            group_seen: false,
            name: None,
            altloc: None,
            comp: CompId::default(),
            comp_seen: false,
            parent: None,
            asym: ChainId::EMPTY,
            asym_seen: false,
            auth_asym: ChainId::EMPTY,
            auth_asym_seen: false,
            seq: None,
            seq_seen: false,
            auth_seq: None,
            auth_seq_seen: false,
            ins: None,
            x: 0.0,
            y: 0.0,
            z: 0.0,
            coords_seen: 0,
            occupancy: 1.0,
            b_factor: 0.0,
            model: 1,
            skip_rest: false,
            error: None,
        }
    }
}

impl RowAcc {
    fn fail(&mut self, line: u64, message: impl Into<String>) {
        if self.error.is_none() {
            self.error = Some((Some(line), message.into()));
        }
        self.skip_rest = true;
    }

    fn capture(&mut self, field: Field, token: &[u8], opts: &ReadOptions, line: u64) {
        match field {
            Field::Ignore => {}
            Field::GroupPdb => {
                self.group_seen = true;
                if eq_ci(token, b"HETATM") {
                    self.het = true;
                } else if !eq_ci(token, b"ATOM") {
                    self.skip_rest = true;
                    return;
                }
                if self.het && !opts.include_polymer_hetatm {
                    self.skip_rest = true;
                }
            }
            Field::LabelAtomId => match AtomName::from_label_atom_id_bytes(token) {
                Some(name) if opts.atoms.accepts(name) => self.name = Some(name),
                // Side chains and everything else leave here, before the
                // coordinate columns are ever looked at.
                _ => self.skip_rest = true,
            },
            Field::LabelCompId => {
                self.comp_seen = true;
                self.comp = CompId::truncating(token);
                self.parent = standard_parent_bytes(token);
                if self.group_seen && self.het && self.parent.is_none() {
                    // A HETATM whose component has no standard parent is a
                    // ligand, an ion or a water.
                    self.skip_rest = true;
                }
            }
            Field::LabelAsymId => match ChainId::from_bytes(token) {
                Some(id) => {
                    self.asym = id;
                    self.asym_seen = true;
                }
                None => self.fail(
                    line,
                    format!("invalid label_asym_id: {}", String::from_utf8_lossy(token)),
                ),
            },
            Field::AuthAsymId => {
                if let Some(id) = ChainId::from_bytes(token) {
                    self.auth_asym = id;
                    self.auth_asym_seen = true;
                }
            }
            Field::LabelSeqId => {
                self.seq_seen = true;
                if is_null(token) {
                    self.seq = None;
                } else {
                    match parse_i32(token) {
                        Some(v) => self.seq = Some(v),
                        None => self.fail(
                            line,
                            format!("invalid label_seq_id: {}", String::from_utf8_lossy(token)),
                        ),
                    }
                }
            }
            Field::AuthSeqId => {
                self.auth_seq_seen = true;
                self.auth_seq = AuthorSeqId::from_bytes(token);
            }
            Field::InsCode => {
                self.ins = if is_null(token) || token.is_empty() {
                    None
                } else {
                    Some(token[0])
                };
            }
            Field::CartnX => match parse_f32(token) {
                Some(v) => {
                    self.x = v;
                    self.coords_seen |= 1;
                }
                None => self.fail(
                    line,
                    format!("invalid Cartn_x: {}", String::from_utf8_lossy(token)),
                ),
            },
            Field::CartnY => match parse_f32(token) {
                Some(v) => {
                    self.y = v;
                    self.coords_seen |= 2;
                }
                None => self.fail(
                    line,
                    format!("invalid Cartn_y: {}", String::from_utf8_lossy(token)),
                ),
            },
            Field::CartnZ => match parse_f32(token) {
                Some(v) => {
                    self.z = v;
                    self.coords_seen |= 4;
                }
                None => self.fail(
                    line,
                    format!("invalid Cartn_z: {}", String::from_utf8_lossy(token)),
                ),
            },
            Field::Occupancy => {
                if let Some(v) = parse_f32(token) {
                    self.occupancy = v;
                }
            }
            Field::BIso => {
                if let Some(v) = parse_f32(token) {
                    self.b_factor = v;
                }
            }
            Field::LabelAltId => {
                self.altloc = if is_null(token) || token.is_empty() {
                    None
                } else {
                    Some(token[0])
                };
            }
            Field::ModelNum => {
                if let Some(v) = parse_i32(token) {
                    self.model = v;
                }
            }
        }
    }

    fn emit(
        &mut self,
        builder: &mut StructureBuilder,
        line: Option<u64>,
    ) -> Result<(), MmCifError> {
        if let Some((err_line, message)) = self.error.take() {
            if builder.options().lenient {
                builder.warn(err_line.or(line), format!("row skipped: {message}"));
                return Ok(());
            }
            return match err_line {
                Some(l) => Err(MmCifError::parse_at(l, message)),
                None => Err(MmCifError::parse(message)),
            };
        }
        if self.skip_rest {
            return Ok(());
        }
        let Some(name) = self.name else {
            return Ok(());
        };
        if !self.comp_seen || self.coords_seen != 7 {
            let message = "row is missing a component id or a coordinate";
            if builder.options().lenient {
                builder.warn(line, message);
                return Ok(());
            }
            return Err(match line {
                Some(l) => MmCifError::parse_at(l, message),
                None => MmCifError::parse(message),
            });
        }

        let seq_id = if self.seq_seen {
            self.seq
        } else {
            self.auth_seq.as_ref().and_then(AuthorSeqId::numeric)
        };
        let author_seq_id = if self.auth_seq_seen {
            self.auth_seq.take()
        } else {
            seq_id.map(AuthorSeqId::Number)
        };

        if self.het {
            // Polymer membership in mmCIF is exactly "has a numeric
            // label_seq_id"; ligands, ions and waters carry `.`.
            if !builder.options().include_polymer_hetatm
                || seq_id.is_none()
                || self.parent.is_none()
            {
                return Ok(());
            }
        }

        let residue_name = if builder.options().map_modified_residues {
            self.parent.unwrap_or(ResidueName::UNK)
        } else {
            ResidueName::from_label_comp_id_bytes(self.comp.as_bytes())
        };

        let asym_id = if self.asym_seen {
            self.asym
        } else {
            self.auth_asym
        };
        let auth_asym_id = if self.auth_asym_seen {
            self.auth_asym
        } else {
            asym_id
        };

        builder.push(AtomRecord {
            model_num: self.model,
            asym_id,
            auth_asym_id,
            comp_id: self.comp,
            residue_name,
            seq_id,
            author_seq_id,
            use_author_key: !self.seq_seen,
            ins_code: self.ins,
            het: self.het,
            name,
            altloc: self.altloc,
            x: self.x,
            y: self.y,
            z: self.z,
            occupancy: self.occupancy,
            b_factor: self.b_factor,
        });
        Ok(())
    }
}

/// A CIF token plus whether it arrived inside quotes.
///
/// The distinction matters: a quoted `'_entry'` or a multi-line `;` block is
/// data, while a bare `_entry` opens a new item and therefore ends a loop.
#[derive(Clone, Copy)]
struct Token<'a> {
    bytes: &'a [u8],
    quoted: bool,
}

type ScanFn = unsafe fn(&[u8], usize) -> usize;

/// Byte-level tokenizer for mmCIF text.
///
/// Returns borrowed slices that live until the next call to
/// [`Tokenizer::next_token`] or [`Tokenizer::push_back`].
struct Tokenizer<R: BufRead> {
    reader: R,
    line: Vec<u8>,
    line_pos: usize,
    line_no: u64,
    scratch: Vec<u8>,
    pushback: Vec<u8>,
    pushback_quoted: bool,
    has_pushback: bool,
    /// Resolved once, not per token.
    scan: ScanFn,
}

impl<R: BufRead> Tokenizer<R> {
    fn new(reader: R) -> Self {
        Self {
            reader,
            line: Vec::with_capacity(4096),
            line_pos: 0,
            line_no: 0,
            scratch: Vec::new(),
            pushback: Vec::new(),
            pushback_quoted: false,
            has_pushback: false,
            scan: select_scan(),
        }
    }

    fn line(&self) -> u64 {
        self.line_no
    }

    fn push_back(&mut self, token: &[u8], quoted: bool) {
        self.pushback.clear();
        self.pushback.extend_from_slice(token);
        self.pushback_quoted = quoted;
        self.has_pushback = true;
    }

    fn next_token(&mut self) -> Result<Option<Token<'_>>, MmCifError> {
        if self.has_pushback {
            self.has_pushback = false;
            return Ok(Some(Token {
                bytes: &self.pushback,
                quoted: self.pushback_quoted,
            }));
        }

        loop {
            while self.line_pos < self.line.len() {
                let ch = self.line[self.line_pos];
                match ch {
                    b' ' | b'\t' | b'\r' | b'\n' => self.line_pos += 1,
                    // A comment runs to end of line, but only when `#` starts a
                    // token. `AL#A` is one ordinary token, per the CIF grammar.
                    b'#' => self.line_pos = self.line.len(),
                    _ => break,
                }
            }

            if self.line_pos >= self.line.len() {
                self.line.clear();
                self.line_pos = 0;
                let n = self.reader.read_until(b'\n', &mut self.line)?;
                if n == 0 {
                    return Ok(None);
                }
                self.line_no += 1;

                // Semicolon text block: `;` in column 0 opens a multi-line
                // value that ends at the next `;` in column 0.
                if self.line.first() == Some(&b';') {
                    self.scratch.clear();
                    let body_end = trim_eol(&self.line);
                    if body_end > 1 {
                        self.scratch.extend_from_slice(&self.line[1..body_end]);
                    }
                    loop {
                        self.line.clear();
                        let n2 = self.reader.read_until(b'\n', &mut self.line)?;
                        if n2 == 0 {
                            return Err(MmCifError::parse_at(
                                self.line_no,
                                "unterminated semicolon text",
                            ));
                        }
                        self.line_no += 1;
                        if self.line.first() == Some(&b';') {
                            self.line_pos = 1;
                            break;
                        }
                        if !self.scratch.is_empty() {
                            self.scratch.push(b'\n');
                        }
                        let end = trim_eol(&self.line);
                        self.scratch.extend_from_slice(&self.line[..end]);
                    }
                    return Ok(Some(Token {
                        bytes: &self.scratch,
                        quoted: true,
                    }));
                }
                continue;
            }

            return self.read_token_at_pos();
        }
    }

    fn read_token_at_pos(&mut self) -> Result<Option<Token<'_>>, MmCifError> {
        let pos = self.line_pos;
        let first = self.line[pos];

        if first == b'\'' || first == b'"' {
            let quote = first;
            let body_start = pos + 1;
            let bytes = self.line.as_slice();
            let mut i = body_start;
            // A quote closes the string only when followed by whitespace, end
            // of line, or `#`. Inner quotes are ordinary characters, so
            // `'O5'-link'` stays one token.
            while i < bytes.len() {
                if bytes[i] == quote {
                    let next = bytes.get(i + 1).copied();
                    let closes = matches!(
                        next,
                        None | Some(b' ') | Some(b'\t') | Some(b'\r') | Some(b'\n') | Some(b'#')
                    );
                    if closes {
                        let token_end = i;
                        self.line_pos = i + 1;
                        return Ok(Some(Token {
                            bytes: &self.line[body_start..token_end],
                            quoted: true,
                        }));
                    }
                }
                i += 1;
            }
            return Err(MmCifError::parse_at(
                self.line_no,
                "unterminated quoted string",
            ));
        }

        // SAFETY: `self.scan` was chosen by `select_scan` from the features the
        // running CPU reports, and it is only ever called through this field.
        let end = unsafe { (self.scan)(&self.line, pos) };
        self.line_pos = end;
        Ok(Some(Token {
            bytes: &self.line[pos..end],
            quoted: false,
        }))
    }
}

#[inline]
fn trim_eol(line: &[u8]) -> usize {
    let mut end = line.len();
    while end > 0 && (line[end - 1] == b'\n' || line[end - 1] == b'\r') {
        end -= 1;
    }
    end
}

#[inline]
fn is_delim(ch: u8) -> bool {
    ch == b' ' || ch == b'\t' || ch == b'\r' || ch == b'\n'
}

fn select_scan() -> ScanFn {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx512f")
            && std::arch::is_x86_feature_detected!("avx512bw")
        {
            return find_token_end_avx512;
        }
        if std::arch::is_x86_feature_detected!("avx2") {
            return find_token_end_avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            return find_token_end_neon;
        }
    }
    find_token_end_scalar
}

unsafe fn find_token_end_scalar(bytes: &[u8], start: usize) -> usize {
    scan_scalar(bytes, start)
}

#[inline]
fn scan_scalar(bytes: &[u8], start: usize) -> usize {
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
#[target_feature(enable = "avx2")]
unsafe fn find_token_end_avx2(bytes: &[u8], start: usize) -> usize {
    use std::arch::x86_64::*;

    let len = bytes.len();
    let mut i = start;
    let space = _mm256_set1_epi8(b' ' as i8);
    let tab = _mm256_set1_epi8(b'\t' as i8);
    let cr = _mm256_set1_epi8(b'\r' as i8);
    let lf = _mm256_set1_epi8(b'\n' as i8);

    while i + 32 <= len {
        // SAFETY: loaded region is fully inside `bytes` (guard above).
        let chunk = unsafe { _mm256_loadu_si256(bytes.as_ptr().add(i) as *const _) };
        let m1 = _mm256_cmpeq_epi8(chunk, space);
        let m2 = _mm256_cmpeq_epi8(chunk, tab);
        let m3 = _mm256_cmpeq_epi8(chunk, cr);
        let m4 = _mm256_cmpeq_epi8(chunk, lf);
        let mask = _mm256_or_si256(_mm256_or_si256(m1, m2), _mm256_or_si256(m3, m4));
        let bits = _mm256_movemask_epi8(mask);
        if bits != 0 {
            return i + bits.trailing_zeros() as usize;
        }
        i += 32;
    }

    scan_scalar(bytes, i)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw")]
unsafe fn find_token_end_avx512(bytes: &[u8], start: usize) -> usize {
    use std::arch::x86_64::*;

    let len = bytes.len();
    let mut i = start;
    let space = _mm512_set1_epi8(b' ' as i8);
    let tab = _mm512_set1_epi8(b'\t' as i8);
    let cr = _mm512_set1_epi8(b'\r' as i8);
    let lf = _mm512_set1_epi8(b'\n' as i8);

    while i + 64 <= len {
        // SAFETY: loaded region is fully inside `bytes` (guard above).
        let chunk = unsafe { _mm512_loadu_si512(bytes.as_ptr().add(i) as *const _) };
        let m1 = _mm512_cmpeq_epi8_mask(chunk, space);
        let m2 = _mm512_cmpeq_epi8_mask(chunk, tab);
        let m3 = _mm512_cmpeq_epi8_mask(chunk, cr);
        let m4 = _mm512_cmpeq_epi8_mask(chunk, lf);
        let mask = m1 | m2 | m3 | m4;
        if mask != 0 {
            return i + mask.trailing_zeros() as usize;
        }
        i += 64;
    }

    scan_scalar(bytes, i)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn find_token_end_neon(bytes: &[u8], start: usize) -> usize {
    use std::arch::aarch64::*;

    let len = bytes.len();
    let mut i = start;
    let space = vdupq_n_u8(b' ');
    let tab = vdupq_n_u8(b'\t');
    let cr = vdupq_n_u8(b'\r');
    let lf = vdupq_n_u8(b'\n');

    while i + 16 <= len {
        // SAFETY: loaded region is fully inside `bytes` (guard above).
        let chunk = unsafe { vld1q_u8(bytes.as_ptr().add(i)) };
        let m1 = vceqq_u8(chunk, space);
        let m2 = vceqq_u8(chunk, tab);
        let m3 = vceqq_u8(chunk, cr);
        let m4 = vceqq_u8(chunk, lf);
        let mask = vorrq_u8(vorrq_u8(m1, m2), vorrq_u8(m3, m4));
        // Nibble-pack movemask: each input byte becomes a 4-bit lane, so
        // trailing_zeros() / 4 is the byte index of the first delimiter.
        let nibble = vshrn_n_u16(vreinterpretq_u16_u8(mask), 4);
        let bits = vget_lane_u64(vreinterpret_u64_u8(nibble), 0);
        if bits != 0 {
            return i + (bits.trailing_zeros() as usize) / 4;
        }
        i += 16;
    }

    scan_scalar(bytes, i)
}
