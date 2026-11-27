//! BinaryCIF reader.
//!
//! Follows the reference decoders in the BinaryCIF specification and in Mol*.
//! Only the `atom_site` columns the reader actually uses are decoded, and
//! string columns keep their dictionary instead of being expanded into one
//! `String` per row.

use crate::builder::{AtomGroup, AtomRecord, StructureBuilder, accepts_atom};
use crate::error::MmCifError;
use crate::limits::DecodeBudget;
use crate::metadata::{Category, MetadataTables, metadata_value};
use crate::model::{AltlocId, AtomName, AuthorSeqId, ChainId, CompId, ResidueName};
use crate::numeric::parse_f32 as parse_f32_bytes;
use crate::options::{ParsedStructure, ReadOptions};
use crate::residues::standard_parent_bytes;

/// Hard upper bound for a single decoded column (in elements). Decoding an RLE,
/// IntegerPacking, or other expanding encoding past this limit is treated as a
/// resource-exhaustion attack.
const MAX_DECODED_ELEMENTS: usize = 64 * 1024 * 1024;

/// Hard upper bound on msgpack array/map length headers we'll trust for
/// preallocation. Headers above this bound are still parsed, but Vec growth
/// happens incrementally and we error if the actual stream is shorter.
const MAX_TRUSTED_LEN: usize = 64;

/// Hard upper bound on msgpack nesting depth.
const MAX_MSGPACK_DEPTH: u32 = 64;

pub(crate) fn parse_bcif(bytes: &[u8], opts: &ReadOptions) -> Result<ParsedStructure, MmCifError> {
    let opts = opts.clone();
    let budget = DecodeBudget::new(opts.limits.max_decoded_bytes);
    let mut pos = 0usize;
    let root = parse_msgpack(bytes, &mut pos, 0, &budget)?;
    let data_blocks = as_array(
        get_key(&root, "dataBlocks")
            .ok_or_else(|| MmCifError::parse("BinaryCIF: missing dataBlocks"))?,
        "BinaryCIF.dataBlocks",
    )?;
    let (categories, atom_site) = data_blocks
        .iter()
        .filter_map(|block| get_key(block, "categories"))
        .filter_map(|categories| as_array(categories, "DataBlock.categories").ok())
        .find_map(|categories| {
            let atom_site = categories.iter().find(|category| {
                get_key(category, "name")
                    .and_then(MpValue::as_str)
                    .is_some_and(|name| name.trim_prefix('_').eq_ignore_ascii_case("atom_site"))
            })?;
            Some((categories, atom_site))
        })
        .ok_or(MmCifError::MissingField("_atom_site"))?;

    let row_count = get_key(atom_site, "rowCount")
        .and_then(MpValue::as_usize)
        .ok_or_else(|| MmCifError::parse("BinaryCIF: atom_site.rowCount is missing"))?;

    if row_count > MAX_DECODED_ELEMENTS {
        return Err(MmCifError::ResourceLimit("BinaryCIF: rowCount too large"));
    }

    let columns = as_array(
        get_key(atom_site, "columns")
            .ok_or_else(|| MmCifError::parse("BinaryCIF: atom_site.columns is missing"))?,
        "atom_site.columns",
    )?;

    let mut decoded = AtomSiteColumns::default();
    for column in columns {
        let Some(name) = get_key(column, "name").and_then(MpValue::as_str) else {
            continue;
        };
        // Decoding is the expensive part, so a column the reader never looks at
        // is never decoded. A full `atom_site` category has around twenty
        // columns and this uses at most eleven of them.
        let column_name = name;
        let slot = match name {
            "group_PDB" => &mut decoded.group_pdb,
            "label_atom_id" => &mut decoded.label_atom_id,
            "label_comp_id" => &mut decoded.label_comp_id,
            "label_asym_id" => &mut decoded.label_asym_id,
            "label_entity_id" if opts.polymer_metadata => &mut decoded.label_entity_id,
            "label_seq_id" => &mut decoded.label_seq_id,
            "Cartn_x" => &mut decoded.cartn_x,
            "Cartn_y" => &mut decoded.cartn_y,
            "Cartn_z" => &mut decoded.cartn_z,
            "label_alt_id" => &mut decoded.label_alt_id,
            "pdbx_PDB_model_num" => &mut decoded.model_num,
            "auth_asym_id" => &mut decoded.auth_asym_id,
            "auth_seq_id" => &mut decoded.auth_seq_id,
            "pdbx_PDB_ins_code" => &mut decoded.ins_code,
            "occupancy" => &mut decoded.occupancy,
            "B_iso_or_equiv" => &mut decoded.b_iso,
            _ => continue,
        };
        *slot = Some(
            decode_column(column, row_count, &budget).map_err(|err| match err {
                // Name the column: "offsets are too short" on its own is not a
                // diagnosis anybody can act on.
                MmCifError::Parse(inner) => MmCifError::parse(format!(
                    "BinaryCIF column `{column_name}`: {}",
                    inner.message
                )),
                other => other,
            })?,
        );
    }

    decoded.validate_required()?;
    let metadata = (opts.polymer_metadata || opts.modelcif_metrics)
        .then(|| decode_metadata(categories, &opts, &budget))
        .transpose()?;
    build(&decoded, row_count, opts, metadata, &budget)
}

fn decode_metadata(
    categories: &[MpValue<'_>],
    opts: &ReadOptions,
    budget: &DecodeBudget,
) -> Result<MetadataTables, MmCifError> {
    let mut tables = MetadataTables::default();
    for raw in categories {
        let Some(category) = get_key(raw, "name")
            .and_then(MpValue::as_str)
            .and_then(|name| Category::find(name.as_bytes()))
            .filter(|category| category.enabled(opts))
        else {
            continue;
        };
        let count = get_key(raw, "rowCount")
            .and_then(MpValue::as_usize)
            .ok_or_else(|| MmCifError::parse("BinaryCIF: metadata rowCount is missing"))?;
        if count > MAX_DECODED_ELEMENTS {
            return Err(MmCifError::ResourceLimit(
                "BinaryCIF: metadata rowCount too large",
            ));
        }
        let columns = get_key(raw, "columns")
            .ok_or_else(|| MmCifError::parse("BinaryCIF: metadata columns are missing"))?;
        let mut decoded = Vec::new();
        for column in as_array(columns, "metadata.columns")? {
            if let Some(index) = get_key(column, "name")
                .and_then(MpValue::as_str)
                .and_then(|name| category.column(name.as_bytes()))
            {
                decoded.push((index, decode_column(column, count, budget)?));
            }
        }
        let columns = decoded
            .iter()
            .map(|(index, data)| {
                Ok((
                    *index,
                    map_column(data, None, budget, |value| {
                        metadata_value(value.as_bytes(), true)
                    })?,
                ))
            })
            .collect::<Result<Vec<_>, MmCifError>>()?;
        budget.charge::<crate::metadata::MetadataRow>(count)?;
        budget.charge::<Option<String>>(count.saturating_mul(category.column_count()))?;
        for row in 0..count {
            let mut values = category.new_row();
            for (index, column) in &columns {
                if let Some(value) = column.get_ref(row) {
                    budget.charge::<u8>(value.len())?;
                    values[*index] = Some(value.clone());
                }
            }
            tables.push(category, values);
        }
    }
    Ok(tables)
}

fn build(
    decoded: &AtomSiteColumns,
    row_count: usize,
    opts: ReadOptions,
    metadata: Option<MetadataTables>,
    budget: &DecodeBudget,
) -> Result<ParsedStructure, MmCifError> {
    let mut builder = StructureBuilder::new(opts.clone());

    let group = decoded
        .group_pdb
        .as_ref()
        .map(|c| {
            map_column(c, AtomGroup::Atom, budget, |value| {
                AtomGroup::from_bytes(value.as_bytes())
            })
        })
        .transpose()?;
    let atom_name = map_column(
        decoded.label_atom_id.as_ref().unwrap(),
        None,
        budget,
        AtomName::from_label_atom_id,
    )?;
    let comp = map_column(
        decoded.label_comp_id.as_ref().unwrap(),
        CompInfo::default(),
        budget,
        CompInfo::new,
    )?;
    let asym = decoded
        .label_asym_id
        .as_ref()
        .map(|c| map_column(c, Ok(ChainId::EMPTY), budget, chain_from_str))
        .transpose()?;
    let auth_asym = decoded
        .auth_asym_id
        .as_ref()
        .map(|c| map_column(c, Ok(ChainId::EMPTY), budget, chain_from_str))
        .transpose()?;
    let entity = decoded
        .label_entity_id
        .as_ref()
        .map(|column| {
            map_column(column, None, budget, |value| {
                (!crate::numeric::is_null(value.as_bytes())).then(|| std::sync::Arc::from(value))
            })
        })
        .transpose()?;
    let altloc = decoded
        .label_alt_id
        .as_ref()
        .map(|column| {
            map_column(column, None, budget, |value| {
                (!crate::numeric::is_null(value.as_bytes()))
                    .then(|| AltlocId::from_cif(value))
                    .flatten()
            })
        })
        .transpose()?;
    let ins_code = decoded
        .ins_code
        .as_ref()
        .map(|c| map_column(c, None, budget, first_char))
        .transpose()?;

    let seq_id = decoded
        .label_seq_id
        .as_ref()
        .map(|column| IntegerColumn::new(column, budget))
        .transpose()?;
    let auth_seq_id = decoded
        .auth_seq_id
        .as_ref()
        .map(|c| {
            map_column(c, None, budget, |value| {
                AuthorSeqId::from_cif_value(value.as_bytes())
            })
        })
        .transpose()?;
    let x = to_f32(decoded.cartn_x.as_ref().unwrap(), budget)?;
    let y = to_f32(decoded.cartn_y.as_ref().unwrap(), budget)?;
    let z = to_f32(decoded.cartn_z.as_ref().unwrap(), budget)?;
    let occupancy = decoded
        .occupancy
        .as_ref()
        .map(|column| to_f32(column, budget))
        .transpose()?;
    let b_iso = decoded
        .b_iso
        .as_ref()
        .map(|column| to_f32(column, budget))
        .transpose()?;
    let model_num = decoded
        .model_num
        .as_ref()
        .map(|column| IntegerColumn::new(column, budget))
        .transpose()?;

    for row in 0..row_count {
        let group = group
            .as_ref()
            .map_or(AtomGroup::Atom, |column| column.get(row));
        if group == AtomGroup::Other {
            continue;
        }
        let model = match model_num
            .as_ref()
            .map_or(Ok(None), |column| column.get(row))
        {
            Ok(model) => model.unwrap_or(1),
            Err(()) => {
                invalid_integer(&mut builder, row, "pdbx_PDB_model_num")?;
                continue;
            }
        };
        if !builder.select_model(model) {
            continue;
        }

        let Some(name) = atom_name.get(row) else {
            continue;
        };
        let info = comp.get(row);
        let seq = match (&seq_id, &auth_seq_id) {
            (Some(column), _) => match column.get(row) {
                Ok(value) => value,
                Err(()) => {
                    invalid_integer(&mut builder, row, "label_seq_id")?;
                    continue;
                }
            },
            (None, Some(a)) => a.get(row).as_ref().and_then(AuthorSeqId::numeric),
            (None, None) => None,
        };
        if !accepts_atom(
            &opts,
            group,
            name,
            seq_id.is_some() && seq.is_some(),
            info.parent,
        ) {
            continue;
        }
        let auth_seq = match &auth_seq_id {
            Some(a) => a.get(row),
            None => seq.map(AuthorSeqId::Number),
        };

        let label = asym
            .as_ref()
            .map_or(Ok(ChainId::EMPTY), |column| column.get(row));
        let author = auth_asym
            .as_ref()
            .map_or(Ok(ChainId::EMPTY), |column| column.get(row));
        let (Ok(label_asym_id), Ok(auth_asym_id)) = (label, author) else {
            let field = if label.is_err() {
                "label_asym_id"
            } else {
                "auth_asym_id"
            };
            builder.bad_row(
                None,
                format!("BinaryCIF atom_site row {}: invalid {field}", row + 1),
            )?;
            continue;
        };

        let residue_name = if opts.map_modified_residues {
            info.parent.unwrap_or(ResidueName::UNK)
        } else {
            info.exact
        };

        let [Ok(Some(x)), Ok(Some(y)), Ok(Some(z))] = [x.get(row), y.get(row), z.get(row)] else {
            let message = || {
                format!(
                    "BinaryCIF atom_site row {}: missing or invalid coordinate",
                    row + 1
                )
            };
            builder.bad_row(None, message())?;
            continue;
        };

        let occupancy = occupancy
            .as_ref()
            .map_or(Ok(None), |column| column.get(row));
        let b_factor = b_iso.as_ref().map_or(Ok(None), |column| column.get(row));
        let (Ok(occupancy_value), Ok(b_factor_value)) = (occupancy, b_factor) else {
            let field = if occupancy.is_err() {
                "occupancy"
            } else {
                "B_iso_or_equiv"
            };
            builder.bad_row(
                None,
                format!("BinaryCIF atom_site row {}: invalid {field}", row + 1),
            )?;
            continue;
        };

        builder.push(
            AtomRecord {
                label_asym_id,
                auth_asym_id,
                pdb_segment: None,
                entity_id: entity.as_ref().and_then(|column| column.get(row)),
                comp_id: info.comp,
                residue_name,
                seq_id: seq,
                author_seq_id: auth_seq,
                use_author_key: seq_id.is_none(),
                ins_code: ins_code.as_ref().and_then(|c| c.get(row)),
                het: group == AtomGroup::Hetatm,
                name,
                altloc: altloc.as_ref().and_then(|c| c.get(row)),
                x,
                y,
                z,
                occupancy: occupancy_value,
                b_factor: b_factor_value,
            },
            None,
        )?;
    }

    builder.finish(metadata)
}

#[derive(Clone, Copy)]
struct CompInfo {
    comp: CompId,
    parent: Option<ResidueName>,
    exact: ResidueName,
}

impl Default for CompInfo {
    fn default() -> Self {
        Self {
            comp: CompId::default(),
            parent: None,
            exact: ResidueName::UNK,
        }
    }
}

impl CompInfo {
    fn new(value: &str) -> Self {
        let bytes = value.as_bytes();
        Self {
            comp: CompId::truncating(bytes),
            parent: standard_parent_bytes(bytes),
            exact: ResidueName::from_label_comp_id_bytes(bytes),
        }
    }
}

fn chain_from_str(value: &str) -> Result<ChainId, ()> {
    ChainId::from_bytes(value.as_bytes()).ok_or(())
}

fn first_char(value: &str) -> Option<u8> {
    match value.as_bytes().first().copied() {
        Some(b'.') | Some(b'?') | None => None,
        Some(c) => Some(c),
    }
}

#[derive(Default)]
struct AtomSiteColumns {
    group_pdb: Option<DecodedColumn>,
    label_atom_id: Option<DecodedColumn>,
    label_comp_id: Option<DecodedColumn>,
    label_asym_id: Option<DecodedColumn>,
    label_entity_id: Option<DecodedColumn>,
    label_seq_id: Option<DecodedColumn>,
    cartn_x: Option<DecodedColumn>,
    cartn_y: Option<DecodedColumn>,
    cartn_z: Option<DecodedColumn>,
    label_alt_id: Option<DecodedColumn>,
    model_num: Option<DecodedColumn>,
    auth_asym_id: Option<DecodedColumn>,
    auth_seq_id: Option<DecodedColumn>,
    ins_code: Option<DecodedColumn>,
    occupancy: Option<DecodedColumn>,
    b_iso: Option<DecodedColumn>,
}

impl AtomSiteColumns {
    fn validate_required(&self) -> Result<(), MmCifError> {
        if self.label_atom_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_atom_id"));
        }
        if self.label_comp_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_comp_id"));
        }
        if self.cartn_x.is_none() {
            return Err(MmCifError::MissingField("_atom_site.Cartn_x"));
        }
        if self.cartn_y.is_none() {
            return Err(MmCifError::MissingField("_atom_site.Cartn_y"));
        }
        if self.cartn_z.is_none() {
            return Err(MmCifError::MissingField("_atom_site.Cartn_z"));
        }
        if self.label_asym_id.is_none() && self.auth_asym_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_asym_id"));
        }
        if self.label_seq_id.is_none() && self.auth_seq_id.is_none() {
            return Err(MmCifError::MissingField("_atom_site.label_seq_id"));
        }
        Ok(())
    }
}

/// A decoded column: its values plus the "missing" bitmap
/// (0 = present, 1 = `.`, 2 = `?`).
struct DecodedColumn {
    data: DecodedData,
    mask: Option<Vec<u8>>,
}

/// A per-row view built once per column: the expensive conversion runs over the
/// string dictionary, and each row is then a single indexed load.
struct MappedColumn<'a, T> {
    table: Vec<T>,
    indices: Option<&'a [i32]>,
    mask: Option<&'a [u8]>,
    null: T,
}

impl<T> MappedColumn<'_, T> {
    #[inline]
    fn get_ref(&self, row: usize) -> &T {
        if self.mask.is_some_and(|mask| matches!(mask[row], 1 | 2)) {
            return &self.null;
        }
        let index = match self.indices {
            Some(indices) => indices[row] as usize,
            None => row,
        };
        self.table.get(index).unwrap_or(&self.null)
    }

    #[inline]
    fn get(&self, row: usize) -> T
    where
        T: Clone,
    {
        self.get_ref(row).clone()
    }
}

fn map_column<'a, T>(
    column: &'a DecodedColumn,
    null: T,
    budget: &DecodeBudget,
    convert: impl Fn(&str) -> T,
) -> Result<MappedColumn<'a, T>, MmCifError> {
    match &column.data {
        DecodedData::Strings(strings) => {
            budget.charge::<T>(strings.dict.len())?;
            for value in &strings.dict {
                budget.charge::<u8>(value.len())?;
            }
        }
        _ => budget.charge::<T>(column.data.len())?,
    }
    let (table, indices) = match &column.data {
        DecodedData::Strings(strings) => (
            strings.dict.iter().map(|s| convert(s)).collect::<Vec<_>>(),
            Some(strings.indices.as_slice()),
        ),
        DecodedData::Ints(values) => {
            let mut buf = itoa_buf();
            (
                values
                    .iter()
                    .map(|v| convert(format_integer(i64::from(*v), &mut buf)))
                    .collect::<Vec<_>>(),
                None,
            )
        }
        DecodedData::WideInts(values) => {
            let mut buf = itoa_buf();
            (
                values
                    .iter()
                    .map(|&v| convert(format_integer(v, &mut buf)))
                    .collect(),
                None,
            )
        }
        DecodedData::Doubles(values) => (
            values.iter().map(|v| convert(&v.to_string())).collect(),
            None,
        ),
        DecodedData::Floats(values) => (
            values
                .iter()
                .map(|v| convert(&v.to_string()))
                .collect::<Vec<_>>(),
            None,
        ),
        DecodedData::Bytes(_) => {
            return Err(MmCifError::parse(
                "BinaryCIF: cannot interpret byte column as text",
            ));
        }
    };
    Ok(MappedColumn {
        table,
        indices,
        mask: column.mask.as_deref(),
        null,
    })
}

fn itoa_buf() -> [u8; 20] {
    [0u8; 20]
}

fn format_integer(value: i64, buf: &mut [u8; 20]) -> &str {
    use std::io::Write as _;
    let mut cursor = std::io::Cursor::new(&mut buf[..]);
    let _ = write!(cursor, "{value}");
    let len = cursor.position() as usize;
    // SAFETY: the decimal formatting of an i64 is ASCII.
    unsafe { std::str::from_utf8_unchecked(&buf[..len]) }
}

/// View numeric data without copying already decoded floating-point columns.
struct FloatColumn<'a> {
    values: std::borrow::Cow<'a, [f32]>,
    mask: Option<&'a [u8]>,
    strings: Option<&'a StringColumn>,
}

impl FloatColumn<'_> {
    fn get(&self, row: usize) -> Result<Option<f32>, ()> {
        if self.mask.is_some_and(|mask| matches!(mask[row], 1 | 2))
            || self.strings.is_some_and(|strings| {
                let index = strings.indices[row];
                index == -1
                    || strings
                        .dict
                        .get(index as usize)
                        .is_some_and(|value| crate::numeric::is_null(value.as_bytes()))
            })
        {
            return Ok(None);
        }
        let value = self.values[row];
        value.is_finite().then_some(Some(value)).ok_or(())
    }
}

fn to_f32<'a>(
    column: &'a DecodedColumn,
    budget: &DecodeBudget,
) -> Result<FloatColumn<'a>, MmCifError> {
    use std::borrow::Cow;

    if !matches!(column.data, DecodedData::Floats(_)) {
        budget.charge::<f32>(column.data.len())?;
    }
    if let DecodedData::Strings(strings) = &column.data {
        budget.charge::<f32>(strings.dict.len())?;
    }
    let values = match &column.data {
        DecodedData::Floats(values) => Cow::Borrowed(values.as_slice()),
        DecodedData::Ints(values) => Cow::Owned(values.iter().map(|v| *v as f32).collect()),
        DecodedData::WideInts(values) => Cow::Owned(values.iter().map(|v| *v as f32).collect()),
        DecodedData::Doubles(values) => Cow::Owned(values.iter().map(|v| *v as f32).collect()),
        DecodedData::Strings(strings) => {
            let table: Vec<f32> = strings
                .dict
                .iter()
                .map(|s| parse_f32_bytes(s.as_bytes()).unwrap_or(f32::NAN))
                .collect();
            Cow::Owned(
                strings
                    .indices
                    .iter()
                    .map(|&i| table.get(i as usize).copied().unwrap_or(f32::NAN))
                    .collect(),
            )
        }
        DecodedData::Bytes(_) => {
            return Err(MmCifError::parse(
                "BinaryCIF: cannot interpret byte column as float",
            ));
        }
    };
    Ok(FloatColumn {
        values,
        mask: column.mask.as_deref(),
        strings: match &column.data {
            DecodedData::Strings(strings) => Some(strings),
            _ => None,
        },
    })
}

fn invalid_integer(
    builder: &mut StructureBuilder,
    row: usize,
    field: &str,
) -> Result<(), MmCifError> {
    builder.bad_row(
        None,
        format!("BinaryCIF atom_site row {}: invalid {field}", row + 1),
    )
}

type IntegerValue = Result<Option<i32>, ()>;

struct IntegerColumn<'a> {
    column: &'a DecodedColumn,
    dictionary: Vec<IntegerValue>,
}

impl<'a> IntegerColumn<'a> {
    fn new(column: &'a DecodedColumn, budget: &DecodeBudget) -> Result<Self, MmCifError> {
        if let DecodedData::Strings(strings) = &column.data {
            budget.charge::<IntegerValue>(strings.dict.len())?;
        }
        let dictionary = match &column.data {
            DecodedData::Strings(strings) => strings
                .dict
                .iter()
                .map(|value| {
                    let bytes = value.as_bytes();
                    if crate::numeric::is_null(bytes) {
                        Ok(None)
                    } else {
                        crate::numeric::parse_i32(bytes).map(Some).ok_or(())
                    }
                })
                .collect(),
            DecodedData::Bytes(_) => {
                return Err(MmCifError::parse(
                    "BinaryCIF: byte column has no numeric encoding",
                ));
            }
            _ => Vec::new(),
        };
        Ok(Self { column, dictionary })
    }

    fn get(&self, row: usize) -> IntegerValue {
        if self
            .column
            .mask
            .as_ref()
            .is_some_and(|mask| matches!(mask[row], 1 | 2))
        {
            return Ok(None);
        }
        match &self.column.data {
            DecodedData::Ints(values) => Ok(Some(values[row])),
            DecodedData::WideInts(values) => i32::try_from(values[row]).map(Some).map_err(|_| ()),
            DecodedData::Floats(values) => checked_float_integer(f64::from(values[row])),
            DecodedData::Doubles(values) => checked_float_integer(values[row]),
            DecodedData::Strings(strings) => match strings.indices[row] {
                -1 => Ok(None),
                index => self.dictionary.get(index as usize).copied().ok_or(())?,
            },
            DecodedData::Bytes(_) => Err(()),
        }
    }
}

fn checked_float_integer(value: f64) -> IntegerValue {
    if value.fract() == 0.0 && (f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&value) {
        Ok(Some(value as i32))
    } else {
        Err(())
    }
}

fn decode_column(
    column: &MpValue,
    row_count: usize,
    budget: &DecodeBudget,
) -> Result<DecodedColumn, MmCifError> {
    let data = get_key(column, "data")
        .ok_or_else(|| MmCifError::parse("BinaryCIF: column missing data"))?;
    let decoded = decode_encoded_data(data, budget)?;
    if decoded.len() != row_count {
        return Err(MmCifError::parse(format!(
            "BinaryCIF: column length mismatch: expected {row_count}, got {}",
            decoded.len()
        )));
    }

    // Encoders write `mask: nil` for a column with nothing missing.
    let mask_raw = get_key(column, "mask").filter(|v| !matches!(v, MpValue::Nil));
    let mask = if let Some(mask_raw) = mask_raw {
        let mask_data = decode_encoded_data(mask_raw, budget)?;
        let mask_ints = mask_data.into_ints(budget)?;
        if mask_ints.len() != row_count {
            return Err(MmCifError::parse("BinaryCIF: mask length mismatch"));
        }
        budget.charge::<u8>(row_count)?;
        Some(
            mask_ints
                .into_iter()
                .enumerate()
                .map(|(row, value)| match value {
                    0..=2 => Ok(value as u8),
                    _ => {
                        let name = get_key(column, "name")
                            .and_then(MpValue::as_str)
                            .unwrap_or("<unnamed>");
                        Err(MmCifError::parse(format!(
                            "invalid mask value {value} for {name} at BinaryCIF row {}",
                            row + 1
                        )))
                    }
                })
                .collect::<Result<Vec<_>, _>>()?,
        )
    } else {
        None
    };

    Ok(DecodedColumn {
        data: decoded,
        mask,
    })
}

fn decode_encoded_data(
    encoded: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let encodings = get_key(encoded, "encoding")
        .ok_or_else(|| MmCifError::parse("BinaryCIF: EncodedData.encoding missing"))?;
    let encodings = as_array(encodings, "EncodedData.encoding")?;
    let data = get_key(encoded, "data")
        .ok_or_else(|| MmCifError::parse("BinaryCIF: EncodedData.data missing"))?;

    let mut decoded = decode_raw_data(data, budget)?;
    for encoding in encodings.iter().rev() {
        decoded = apply_encoding(decoded, encoding, budget)?;
    }
    Ok(decoded)
}

fn decode_raw_data(data: &MpValue, budget: &DecodeBudget) -> Result<DecodedData, MmCifError> {
    match data {
        MpValue::Bin(v) => {
            budget.charge::<u8>(v.len())?;
            Ok(DecodedData::Bytes(v.to_vec()))
        }
        MpValue::Str(_) | MpValue::Unicode(_) => {
            let value = data.as_str().unwrap();
            budget.charge::<u8>(value.len())?;
            Ok(DecodedData::Bytes(value.as_bytes().to_vec()))
        }
        MpValue::Array(items) => {
            if items.iter().all(|v| v.as_str().is_some()) {
                budget.charge::<Box<str>>(items.len())?;
                budget.charge::<i32>(items.len())?;
                for item in items {
                    budget.charge::<u8>(item.as_str().unwrap().len())?;
                }
                let dict: Vec<Box<str>> = items
                    .iter()
                    .map(|v| Box::from(v.as_str().unwrap_or_default()))
                    .collect();
                let indices = (0..dict.len() as i32).collect();
                Ok(DecodedData::Strings(StringColumn { dict, indices }))
            } else if items
                .iter()
                .all(|v| v.as_i64().is_some_and(|value| i32::try_from(value).is_ok()))
            {
                budget.charge::<i32>(items.len())?;
                Ok(DecodedData::Ints(
                    items.iter().map(|v| v.as_i64().unwrap() as i32).collect(),
                ))
            } else if items.iter().all(|v| v.as_i64().is_some()) {
                budget.charge::<i64>(items.len())?;
                Ok(DecodedData::WideInts(
                    items.iter().map(|v| v.as_i64().unwrap()).collect(),
                ))
            } else if items.iter().all(|v| v.as_f64().is_some()) {
                budget.charge::<f64>(items.len())?;
                Ok(DecodedData::Doubles(
                    items.iter().map(|v| v.as_f64().unwrap()).collect(),
                ))
            } else {
                Err(MmCifError::parse(
                    "BinaryCIF: unsupported raw array element type",
                ))
            }
        }
        _ => Err(MmCifError::parse("BinaryCIF: unsupported raw data payload")),
    }
}

fn apply_encoding(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let kind = get_key(encoding, "kind")
        .and_then(MpValue::as_str)
        .ok_or_else(|| MmCifError::parse("BinaryCIF: encoding.kind missing"))?;
    match kind {
        "ByteArray" => decode_byte_array(data, encoding, budget),
        "FixedPoint" => decode_fixed_point(data, encoding, budget),
        "IntervalQuantization" => decode_interval_quantization(data, encoding, budget),
        "RunLength" => decode_run_length(data, budget),
        "Delta" => decode_delta(data, encoding, budget),
        "IntegerPacking" => decode_integer_packing(data, encoding, budget),
        "StringArray" => decode_string_array(data, encoding, budget),
        other => Err(MmCifError::UnsupportedEncoding(other.to_string())),
    }
}

fn decode_byte_array(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let ty = get_key(encoding, "type")
        .and_then(MpValue::as_i64)
        .ok_or_else(|| MmCifError::parse("ByteArray: missing type"))?;
    let bytes = data.into_bytes(budget)?;
    let check = |width: usize| -> Result<(), MmCifError> {
        if bytes.len() % width == 0 {
            Ok(())
        } else {
            Err(MmCifError::parse(format!(
                "ByteArray: length {} is not a multiple of {width}",
                bytes.len()
            )))
        }
    };
    let width = match ty {
        1 | 4 => 1,
        2 | 5 => 2,
        3 | 6 | 32 => 4,
        33 => 8,
        _ => {
            return Err(MmCifError::UnsupportedEncoding(format!(
                "ByteArray.type={ty}"
            )));
        }
    };
    check(width)?;
    if matches!(ty, 6 | 33) {
        budget.charge::<u64>(bytes.len() / width)?;
    } else {
        budget.charge::<u32>(bytes.len() / width)?;
    }
    match ty {
        1 => Ok(DecodedData::Ints(
            bytes.iter().map(|&b| (b as i8) as i32).collect(),
        )),
        2 => {
            let (chunks, _) = bytes.as_chunks::<2>();
            Ok(DecodedData::Ints(
                chunks
                    .iter()
                    .map(|c| i16::from_le_bytes(*c) as i32)
                    .collect(),
            ))
        }
        3 => {
            let (chunks, _) = bytes.as_chunks::<4>();
            Ok(DecodedData::Ints(
                chunks.iter().map(|c| i32::from_le_bytes(*c)).collect(),
            ))
        }
        4 => Ok(DecodedData::Ints(bytes.iter().map(|&b| b as i32).collect())),
        5 => {
            let (chunks, _) = bytes.as_chunks::<2>();
            Ok(DecodedData::Ints(
                chunks
                    .iter()
                    .map(|c| u16::from_le_bytes(*c) as i32)
                    .collect(),
            ))
        }
        6 => {
            let (chunks, _) = bytes.as_chunks::<4>();
            Ok(DecodedData::WideInts(
                chunks
                    .iter()
                    .map(|c| i64::from(u32::from_le_bytes(*c)))
                    .collect(),
            ))
        }
        32 => {
            let (chunks, _) = bytes.as_chunks::<4>();
            Ok(DecodedData::Floats(
                chunks.iter().map(|c| f32::from_le_bytes(*c)).collect(),
            ))
        }
        33 => {
            let (chunks, _) = bytes.as_chunks::<8>();
            Ok(DecodedData::Doubles(
                chunks.iter().map(|c| f64::from_le_bytes(*c)).collect(),
            ))
        }
        other => Err(MmCifError::UnsupportedEncoding(format!(
            "ByteArray.type={other}"
        ))),
    }
}

fn decode_fixed_point(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let factor = get_key(encoding, "factor")
        .and_then(MpValue::as_f64)
        .ok_or_else(|| MmCifError::parse("FixedPoint: missing factor"))?;
    if !factor.is_finite() || factor == 0.0 {
        return Err(MmCifError::parse("FixedPoint: factor is invalid"));
    }
    let ints = data.into_ints(budget)?;
    budget.charge::<f32>(ints.len())?;
    let inv = 1.0 / factor;
    Ok(DecodedData::Floats(
        ints.into_iter().map(|v| (v as f64 * inv) as f32).collect(),
    ))
}

fn decode_interval_quantization(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let min = get_key(encoding, "min")
        .and_then(MpValue::as_f64)
        .ok_or_else(|| MmCifError::parse("IntervalQuantization: missing min"))?;
    let max = get_key(encoding, "max")
        .and_then(MpValue::as_f64)
        .ok_or_else(|| MmCifError::parse("IntervalQuantization: missing max"))?;
    let steps = get_key(encoding, "numSteps")
        .and_then(MpValue::as_f64)
        .ok_or_else(|| MmCifError::parse("IntervalQuantization: missing numSteps"))?;
    if !min.is_finite() || !max.is_finite() || !steps.is_finite() || steps <= 1.0 {
        return Err(MmCifError::parse(
            "IntervalQuantization: invalid min/max/numSteps",
        ));
    }
    let ints = data.into_ints(budget)?;
    // The interval is split into `numSteps` sample points, so consecutive
    // samples are `(max - min) / (numSteps - 1)` apart. This matches the
    // reference decoder; dividing by `numSteps` skews every value.
    budget.charge::<f32>(ints.len())?;
    let delta = (max - min) / (steps - 1.0);
    Ok(DecodedData::Floats(
        ints.into_iter()
            .map(|v| (min + delta * v as f64) as f32)
            .collect(),
    ))
}

fn decode_run_length(data: DecodedData, budget: &DecodeBudget) -> Result<DecodedData, MmCifError> {
    let ints = data.into_ints(budget)?;
    if ints.len() % 2 != 0 {
        return Err(MmCifError::parse("RunLength: odd integer count"));
    }

    let mut total: u64 = 0;
    let (pairs, _) = ints.as_chunks::<2>();
    for pair in pairs {
        let count = pair[1];
        if count < 0 {
            return Err(MmCifError::parse("RunLength: negative count"));
        }
        total = total.saturating_add(count as u64);
        if total as usize > MAX_DECODED_ELEMENTS {
            return Err(MmCifError::ResourceLimit(
                "RunLength: decoded output exceeds limit",
            ));
        }
    }

    budget.charge::<i32>(total as usize)?;
    let mut out: Vec<i32> = Vec::with_capacity(total as usize);
    for pair in pairs {
        let count = pair[1] as usize;
        if count != 0 {
            out.resize(out.len() + count, pair[0]);
        }
    }
    Ok(DecodedData::Ints(out))
}

fn decode_delta(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let origin = get_key(encoding, "origin")
        .and_then(MpValue::as_i64)
        .ok_or_else(|| MmCifError::parse("Delta: missing origin"))? as i32;
    let mut ints = data.into_ints(budget)?;
    let mut acc = origin;
    for item in &mut ints {
        acc = acc.wrapping_add(*item);
        *item = acc;
    }
    Ok(DecodedData::Ints(ints))
}

fn decode_integer_packing(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    let len = data.len();
    let byte_count = get_key(encoding, "byteCount")
        .and_then(MpValue::as_i64)
        .ok_or_else(|| MmCifError::parse("IntegerPacking: missing byteCount"))?;
    let is_unsigned = get_key(encoding, "isUnsigned")
        .and_then(MpValue::as_bool)
        .ok_or_else(|| MmCifError::parse("IntegerPacking: missing isUnsigned"))?;
    if !matches!(byte_count, 1 | 2 | 4) {
        return Err(MmCifError::UnsupportedEncoding(format!(
            "IntegerPacking.byteCount={byte_count}"
        )));
    }
    let expected = get_key(encoding, "srcSize")
        .and_then(MpValue::as_usize)
        .filter(|expected| *expected <= len)
        .ok_or_else(|| MmCifError::parse("IntegerPacking: invalid srcSize"))?;
    if expected > MAX_DECODED_ELEMENTS {
        return Err(MmCifError::ResourceLimit(
            "IntegerPacking: decoded output exceeds limit",
        ));
    }
    let bits = byte_count as u32 * 8;
    let (low, high) = if is_unsigned {
        (0, (1i64 << bits) - 1)
    } else {
        let sign = 1i64 << (bits - 1);
        (-sign, sign - 1)
    };
    budget.charge::<i32>(expected)?;
    let mut output = Vec::with_capacity(expected);
    let mut accumulator = 0i64;
    let mut pending = false;
    for row in 0..len {
        let word = match &data {
            DecodedData::Ints(values) => i64::from(values[row]),
            DecodedData::WideInts(values) => values[row],
            _ => return Err(MmCifError::parse("IntegerPacking: expected numeric words")),
        };
        if !(low..=high).contains(&word) {
            return Err(MmCifError::parse(
                "IntegerPacking: word outside encoding range",
            ));
        }
        accumulator = accumulator
            .checked_add(word)
            .ok_or_else(|| MmCifError::parse("IntegerPacking: accumulator overflow"))?;
        pending = word == high || (!is_unsigned && word == low);
        if !pending {
            if output.len() == expected {
                return Err(MmCifError::parse(
                    "IntegerPacking: decoded count exceeds srcSize",
                ));
            }
            output.push(
                i32::try_from(accumulator)
                    .map_err(|_| MmCifError::parse("IntegerPacking: value outside Int32 range"))?,
            );
            accumulator = 0;
        }
    }
    if pending {
        return Err(MmCifError::parse("IntegerPacking: unterminated value"));
    }
    if output.len() != expected {
        return Err(MmCifError::parse(
            "IntegerPacking: decoded count does not match srcSize",
        ));
    }
    Ok(DecodedData::Ints(output))
}

fn decode_string_array(
    data: DecodedData,
    encoding: &MpValue,
    budget: &DecodeBudget,
) -> Result<DecodedData, MmCifError> {
    // The column payload holds the per-row dictionary indices and is decoded by
    // `dataEncoding`. `stringData` is the concatenated dictionary, carried as a
    // plain msgpack string, and `offsets` cuts it into entries.
    let data_enc = get_key(encoding, "dataEncoding")
        .ok_or_else(|| MmCifError::parse("StringArray: missing dataEncoding"))?;
    let data_enc = as_array(data_enc, "StringArray.dataEncoding")?;
    let mut decoded_indices = data;
    for enc in data_enc.iter().rev() {
        decoded_indices = apply_encoding(decoded_indices, enc, budget)?;
    }
    let indices = decoded_indices.into_ints(budget)?;
    if indices.len() > MAX_DECODED_ELEMENTS {
        return Err(MmCifError::ResourceLimit(
            "StringArray: indices exceed limit",
        ));
    }

    let string_data = get_key(encoding, "stringData")
        .ok_or_else(|| MmCifError::parse("StringArray: missing stringData"))?;
    let text = match string_data {
        MpValue::Bin(bytes) => std::str::from_utf8(bytes)
            .map_err(|_| MmCifError::parse("StringArray: invalid UTF-8"))?,
        value => value
            .as_str()
            .ok_or_else(|| MmCifError::parse("StringArray: invalid stringData"))?,
    };
    let string_bytes = text.as_bytes();
    if string_bytes.len() > MAX_DECODED_ELEMENTS {
        return Err(MmCifError::ResourceLimit(
            "StringArray: string data exceeds limit",
        ));
    }

    let offsets = get_key(encoding, "offsets")
        .ok_or_else(|| MmCifError::parse("StringArray: missing offsets"))?;
    let offset_enc = get_key(encoding, "offsetEncoding")
        .ok_or_else(|| MmCifError::parse("StringArray: missing offsetEncoding"))?;
    let offset_enc = as_array(offset_enc, "StringArray.offsetEncoding")?;
    let mut decoded_offsets = decode_raw_data(offsets, budget)?;
    for enc in offset_enc.iter().rev() {
        decoded_offsets = apply_encoding(decoded_offsets, enc, budget)?;
    }
    let mut offsets = decoded_offsets.into_ints(budget)?;
    // A single offset means an empty dictionary, which is how encoders write a
    // column whose every row is `.` or `?` (a structure with no alternate
    // locations, for instance). Only a completely absent offsets array is bad.
    if offsets.is_empty() {
        return Err(MmCifError::parse("StringArray: offsets are missing"));
    }
    if offsets.len() > MAX_DECODED_ELEMENTS {
        return Err(MmCifError::ResourceLimit(
            "StringArray: offsets exceed limit",
        ));
    }

    normalize_string_offsets(text, &mut offsets)?;
    // The dictionary is kept as-is and rows reference it by index, so a column
    // of a million `ALA`s costs a million `i32`s rather than a million `String`s.
    budget.charge::<Box<str>>(offsets.len() - 1)?;
    let mut dict: Vec<Box<str>> = Vec::with_capacity(offsets.len() - 1);
    for pair in offsets.windows(2) {
        let (start, end) = (pair[0], pair[1]);
        if start < 0 || end < start {
            return Err(MmCifError::parse("StringArray: invalid offsets"));
        }
        let (start, end) = (start as usize, end as usize);
        if end > string_bytes.len() {
            return Err(MmCifError::parse(
                "StringArray: offset out of bounds for string data",
            ));
        }
        let text = std::str::from_utf8(&string_bytes[start..end])
            .map_err(|_| MmCifError::parse("StringArray: invalid UTF-8"))?;
        budget.charge::<u8>(text.len())?;
        dict.push(Box::from(text));
    }

    for &index in &indices {
        if index < -1 || index >= dict.len() as i32 {
            return Err(MmCifError::parse(
                "StringArray: dictionary index out of range",
            ));
        }
    }

    Ok(DecodedData::Strings(StringColumn { dict, indices }))
}

/// Mol* uses UTF-16 code-unit offsets. Accept byte-offset dictionaries too.
fn normalize_string_offsets(text: &str, offsets: &mut [i32]) -> Result<(), MmCifError> {
    let error = || MmCifError::parse("StringArray: invalid offsets");
    if offsets.first() != Some(&0) || !offsets.is_sorted() {
        return Err(error());
    }
    let last = usize::try_from(*offsets.last().ok_or_else(error)?).map_err(|_| error())?;
    if last == text.len() {
        return Ok(());
    }
    let utf16 = last == text.encode_utf16().count();
    if !utf16 && last != text.chars().count() {
        return Err(error());
    }
    let mut units = 0;
    let mut bytes = 0;
    let mut chars = text.chars();
    for offset in offsets {
        let wanted = *offset as usize;
        while units < wanted {
            let ch = chars.next().ok_or_else(error)?;
            units += if utf16 { ch.len_utf16() } else { 1 };
            bytes += ch.len_utf8();
        }
        if units != wanted {
            return Err(error());
        }
        *offset = i32::try_from(bytes).map_err(|_| error())?;
    }
    Ok(())
}

/// A dictionary-encoded string column. Negative indices mean "empty".
struct StringColumn {
    dict: Vec<Box<str>>,
    indices: Vec<i32>,
}

enum DecodedData {
    Bytes(Vec<u8>),
    Ints(Vec<i32>),
    WideInts(Vec<i64>),
    Floats(Vec<f32>),
    Doubles(Vec<f64>),
    Strings(StringColumn),
}

impl DecodedData {
    fn len(&self) -> usize {
        match self {
            Self::Bytes(v) => v.len(),
            Self::Ints(v) => v.len(),
            Self::WideInts(v) => v.len(),
            Self::Floats(v) => v.len(),
            Self::Doubles(v) => v.len(),
            Self::Strings(v) => v.indices.len(),
        }
    }

    fn into_bytes(self, budget: &DecodeBudget) -> Result<Vec<u8>, MmCifError> {
        match self {
            Self::Bytes(v) => Ok(v),
            Self::Ints(v) => {
                budget.charge::<u8>(v.len())?;
                Ok(v.into_iter().map(|x| x as u8).collect())
            }
            _ => Err(MmCifError::parse(
                "BinaryCIF: expected bytes but got another data kind",
            )),
        }
    }

    fn into_ints(self, budget: &DecodeBudget) -> Result<Vec<i32>, MmCifError> {
        match self {
            Self::Ints(v) => Ok(v),
            Self::WideInts(v) => {
                budget.charge::<i32>(v.len())?;
                v.into_iter()
                    .map(|item| {
                        i32::try_from(item).map_err(|_| {
                            MmCifError::parse("BinaryCIF: integer encoding exceeds i32")
                        })
                    })
                    .collect()
            }
            _ => Err(MmCifError::parse(
                "BinaryCIF: expected integers but got another data kind",
            )),
        }
    }
}

/// Borrowed msgpack value: strings and binary payloads point into the input
/// buffer instead of being copied out of it.
#[derive(Debug, Clone)]
enum MpValue<'a> {
    Nil,
    Bool(bool),
    Int(i64),
    UInt(u64),
    F32(f32),
    F64(f64),
    Str(&'a str),
    Unicode(String),
    Bin(&'a [u8]),
    Array(Vec<MpValue<'a>>),
    Map(Vec<(MpValue<'a>, MpValue<'a>)>),
}

impl MpValue<'_> {
    fn as_str(&self) -> Option<&str> {
        match self {
            Self::Str(value) => Some(value),
            Self::Unicode(value) => Some(value),
            _ => None,
        }
    }

    fn as_i64(&self) -> Option<i64> {
        match self {
            Self::Int(v) => Some(*v),
            Self::UInt(v) => i64::try_from(*v).ok(),
            _ => None,
        }
    }

    fn as_usize(&self) -> Option<usize> {
        self.as_i64().and_then(|v| usize::try_from(v).ok())
    }

    fn as_f64(&self) -> Option<f64> {
        match self {
            Self::F32(v) => Some(*v as f64),
            Self::F64(v) => Some(*v),
            Self::Int(v) => Some(*v as f64),
            Self::UInt(v) => Some(*v as f64),
            _ => None,
        }
    }

    fn as_bool(&self) -> Option<bool> {
        if let Self::Bool(v) = self {
            Some(*v)
        } else {
            None
        }
    }
}

fn as_array<'v, 'a>(value: &'v MpValue<'a>, ctx: &str) -> Result<&'v [MpValue<'a>], MmCifError> {
    if let MpValue::Array(v) = value {
        Ok(v)
    } else {
        Err(MmCifError::parse(format!("{ctx} is not an array")))
    }
}

fn get_key<'v, 'a>(value: &'v MpValue<'a>, key: &str) -> Option<&'v MpValue<'a>> {
    let MpValue::Map(entries) = value else {
        return None;
    };
    entries.iter().find_map(|(k, v)| match k {
        key_value if key_value.as_str() == Some(key) => Some(v),
        _ => None,
    })
}

fn parse_msgpack<'a>(
    bytes: &'a [u8],
    pos: &mut usize,
    depth: u32,
    budget: &DecodeBudget,
) -> Result<MpValue<'a>, MmCifError> {
    if depth > MAX_MSGPACK_DEPTH {
        return Err(MmCifError::ResourceLimit(
            "BinaryCIF: msgpack nesting too deep",
        ));
    }
    let marker = read_u8(bytes, pos)?;
    match marker {
        0x00..=0x7f => Ok(MpValue::UInt(marker as u64)),
        0x80..=0x8f => {
            let len = (marker & 0x0f) as usize;
            parse_map(bytes, pos, len, depth + 1, budget)
        }
        0x90..=0x9f => {
            let len = (marker & 0x0f) as usize;
            parse_array(bytes, pos, len, depth + 1, budget)
        }
        0xa0..=0xbf => {
            let len = (marker & 0x1f) as usize;
            read_str(bytes, pos, len, budget)
        }
        0xc0 => Ok(MpValue::Nil),
        0xc2 => Ok(MpValue::Bool(false)),
        0xc3 => Ok(MpValue::Bool(true)),
        0xc4 => {
            let len = read_u8(bytes, pos)? as usize;
            Ok(MpValue::Bin(read_bytes(bytes, pos, len)?))
        }
        0xc5 => {
            let len = read_u16(bytes, pos)? as usize;
            Ok(MpValue::Bin(read_bytes(bytes, pos, len)?))
        }
        0xc6 => {
            let len = read_u32(bytes, pos)? as usize;
            Ok(MpValue::Bin(read_bytes(bytes, pos, len)?))
        }
        0xca => Ok(MpValue::F32(f32::from_bits(read_u32(bytes, pos)?))),
        0xcb => Ok(MpValue::F64(f64::from_bits(read_u64(bytes, pos)?))),
        0xcc => Ok(MpValue::UInt(read_u8(bytes, pos)? as u64)),
        0xcd => Ok(MpValue::UInt(read_u16(bytes, pos)? as u64)),
        0xce => Ok(MpValue::UInt(read_u32(bytes, pos)? as u64)),
        0xcf => Ok(MpValue::UInt(read_u64(bytes, pos)?)),
        0xd0 => Ok(MpValue::Int(read_i8(bytes, pos)? as i64)),
        0xd1 => Ok(MpValue::Int(read_i16(bytes, pos)? as i64)),
        0xd2 => Ok(MpValue::Int(read_i32(bytes, pos)? as i64)),
        0xd3 => Ok(MpValue::Int(read_i64(bytes, pos)?)),
        0xd9 => {
            let len = read_u8(bytes, pos)? as usize;
            read_str(bytes, pos, len, budget)
        }
        0xda => {
            let len = read_u16(bytes, pos)? as usize;
            read_str(bytes, pos, len, budget)
        }
        0xdb => {
            let len = read_u32(bytes, pos)? as usize;
            read_str(bytes, pos, len, budget)
        }
        0xdc => {
            let len = read_u16(bytes, pos)? as usize;
            parse_array(bytes, pos, len, depth + 1, budget)
        }
        0xdd => {
            let len = read_u32(bytes, pos)? as usize;
            parse_array(bytes, pos, len, depth + 1, budget)
        }
        0xde => {
            let len = read_u16(bytes, pos)? as usize;
            parse_map(bytes, pos, len, depth + 1, budget)
        }
        0xdf => {
            let len = read_u32(bytes, pos)? as usize;
            parse_map(bytes, pos, len, depth + 1, budget)
        }
        0xe0..=0xff => Ok(MpValue::Int((marker as i8) as i64)),
        _ => Err(MmCifError::parse(format!(
            "BinaryCIF: unsupported msgpack marker 0x{marker:02x}"
        ))),
    }
}

fn parse_array<'a>(
    bytes: &'a [u8],
    pos: &mut usize,
    len: usize,
    depth: u32,
    budget: &DecodeBudget,
) -> Result<MpValue<'a>, MmCifError> {
    // Bounded preallocation: never trust the header beyond MAX_TRUSTED_LEN.
    let mut out = Vec::with_capacity(len.min(MAX_TRUSTED_LEN));
    for _ in 0..len {
        budget.charge::<MpValue<'_>>(1)?;
        out.push(parse_msgpack(bytes, pos, depth, budget)?);
    }
    Ok(MpValue::Array(out))
}

fn parse_map<'a>(
    bytes: &'a [u8],
    pos: &mut usize,
    len: usize,
    depth: u32,
    budget: &DecodeBudget,
) -> Result<MpValue<'a>, MmCifError> {
    let mut out = Vec::with_capacity(len.min(MAX_TRUSTED_LEN));
    for _ in 0..len {
        budget.charge::<(MpValue<'_>, MpValue<'_>)>(1)?;
        let k = parse_msgpack(bytes, pos, depth, budget)?;
        let v = parse_msgpack(bytes, pos, depth, budget)?;
        out.push((k, v));
    }
    Ok(MpValue::Map(out))
}

fn read_bytes<'a>(bytes: &'a [u8], pos: &mut usize, len: usize) -> Result<&'a [u8], MmCifError> {
    let end = pos
        .checked_add(len)
        .ok_or_else(|| MmCifError::parse("BinaryCIF: position overflow"))?;
    if end > bytes.len() {
        return Err(MmCifError::parse(
            "BinaryCIF: unexpected end of msgpack stream",
        ));
    }
    let slice = &bytes[*pos..end];
    *pos = end;
    Ok(slice)
}

fn read_str<'a>(
    bytes: &'a [u8],
    pos: &mut usize,
    len: usize,
    budget: &DecodeBudget,
) -> Result<MpValue<'a>, MmCifError> {
    let raw = read_bytes(bytes, pos, len)?;
    if let Ok(text) = std::str::from_utf8(raw) {
        return Ok(MpValue::Str(text));
    }

    // Older/current Mol* writers can emit a CESU-8 pair for non-BMP characters.
    // Accept paired surrogates only. All other malformed encodings remain errors.
    budget.charge::<u8>(len)?;
    let mut output = String::with_capacity(len);
    let mut tail = raw;
    let invalid = || MmCifError::parse("BinaryCIF: invalid UTF-8 string");
    loop {
        match std::str::from_utf8(tail) {
            Ok(text) => {
                output.push_str(text);
                return Ok(MpValue::Unicode(output));
            }
            Err(error) => {
                let (prefix, suffix) = tail.split_at(error.valid_up_to());
                output.push_str(std::str::from_utf8(prefix).map_err(|_| invalid())?);
                let [
                    0xed,
                    h @ 0xa0..=0xaf,
                    a @ 0x80..=0xbf,
                    0xed,
                    l @ 0xb0..=0xbf,
                    b @ 0x80..=0xbf,
                    rest @ ..,
                ] = suffix
                else {
                    return Err(invalid());
                };
                let high = (u32::from(*h & 0xf) << 6) | u32::from(*a & 0x3f);
                let low = (u32::from(*l & 0xf) << 6) | u32::from(*b & 0x3f);
                output.push(char::from_u32(0x1_0000 + (high << 10) + low).ok_or_else(invalid)?);
                tail = rest;
            }
        }
    }
}

fn read_u8(bytes: &[u8], pos: &mut usize) -> Result<u8, MmCifError> {
    Ok(read_bytes(bytes, pos, 1)?[0])
}

fn read_u16(bytes: &[u8], pos: &mut usize) -> Result<u16, MmCifError> {
    let b = read_bytes(bytes, pos, 2)?;
    Ok(u16::from_be_bytes([b[0], b[1]]))
}

fn read_u32(bytes: &[u8], pos: &mut usize) -> Result<u32, MmCifError> {
    let b = read_bytes(bytes, pos, 4)?;
    Ok(u32::from_be_bytes([b[0], b[1], b[2], b[3]]))
}

fn read_u64(bytes: &[u8], pos: &mut usize) -> Result<u64, MmCifError> {
    let b = read_bytes(bytes, pos, 8)?;
    Ok(u64::from_be_bytes([
        b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
    ]))
}

fn read_i8(bytes: &[u8], pos: &mut usize) -> Result<i8, MmCifError> {
    Ok(read_u8(bytes, pos)? as i8)
}

fn read_i16(bytes: &[u8], pos: &mut usize) -> Result<i16, MmCifError> {
    Ok(read_u16(bytes, pos)? as i16)
}

fn read_i32(bytes: &[u8], pos: &mut usize) -> Result<i32, MmCifError> {
    Ok(read_u32(bytes, pos)? as i32)
}

fn read_i64(bytes: &[u8], pos: &mut usize) -> Result<i64, MmCifError> {
    Ok(read_u64(bytes, pos)? as i64)
}
