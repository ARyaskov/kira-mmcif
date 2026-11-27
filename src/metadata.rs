//! Selected dictionary categories consumed only when requested.

use std::collections::{BTreeMap, HashMap};

use crate::error::MmCifError;
use crate::model::{AuthorSeqId, ChainId, CompId, Structure};
use crate::numeric::parse_f32;
use crate::options::ReadOptions;
use crate::residues::standard_parent_bytes;

#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PolymerChain {
    pub chain_id: ChainId,
    pub entity_id: String,
    pub positions: Vec<PolymerPosition>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PolymerPosition {
    pub label_seq_id: i32,
    /// Multiple components indicate sequence microheterogeneity.
    pub components: Vec<CompId>,
    /// Declared author chain from `_pdbx_poly_seq_scheme`.
    pub auth_asym_id: Option<ChainId>,
    /// Declared residue identifier, using `pdb_seq_num` when `auth_seq_num` is absent.
    pub author_seq_id: Option<AuthorSeqId>,
    /// Declared insertion code.
    pub ins_code: Option<u8>,
    /// Serials of selected models with at least one retained atom at this position.
    pub observed_in_models: Vec<i32>,
    /// Coordinate-derived identifiers for each retained residue and model.
    #[cfg_attr(feature = "serde", serde(default))]
    pub observations: Vec<PolymerObservation>,
}

/// The coordinate-derived key of a residue at a declared polymer position.
#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct PolymerObservation {
    pub model_num: i32,
    pub auth_asym_id: ChainId,
    pub author_seq_id: Option<AuthorSeqId>,
    pub ins_code: Option<u8>,
    pub comp_id: CompId,
}

/// A per-residue value from ModelCIF `_ma_qa_metric_local`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ModelCifLocalMetric {
    pub model_num: i32,
    pub chain_id: ChainId,
    pub label_seq_id: i32,
    pub comp_id: Option<CompId>,
    pub metric_id: String,
    pub name: Option<String>,
    /// The declared `_ma_qa_metric.type`, e.g. `pLDDT`.
    pub kind: Option<String>,
    pub value: f32,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Category {
    Entity,
    EntityPoly,
    EntityPolySeq,
    StructAsym,
    PolySeqScheme,
    QaMetric,
    QaMetricLocal,
}

impl Category {
    const ALL: [Self; 7] = [
        Self::Entity,
        Self::EntityPoly,
        Self::EntityPolySeq,
        Self::StructAsym,
        Self::PolySeqScheme,
        Self::QaMetric,
        Self::QaMetricLocal,
    ];

    pub(crate) fn find(name: &[u8]) -> Option<Self> {
        let name = name.trim_prefix(b"_");
        Self::ALL
            .into_iter()
            .find(|category| name.eq_ignore_ascii_case(category.name()))
    }

    pub(crate) fn enabled(self, options: &ReadOptions) -> bool {
        match self {
            Self::QaMetric | Self::QaMetricLocal => options.modelcif_metrics,
            _ => options.polymer_metadata,
        }
    }

    pub(crate) fn from_tag(tag: &[u8]) -> Option<(Self, &[u8])> {
        let dot = tag.iter().position(|byte| *byte == b'.')?;
        Self::find(&tag[..dot]).map(|category| (category, &tag[dot + 1..]))
    }

    fn name(self) -> &'static [u8] {
        match self {
            Self::Entity => b"entity",
            Self::EntityPoly => b"entity_poly",
            Self::EntityPolySeq => b"entity_poly_seq",
            Self::StructAsym => b"struct_asym",
            Self::PolySeqScheme => b"pdbx_poly_seq_scheme",
            Self::QaMetric => b"ma_qa_metric",
            Self::QaMetricLocal => b"ma_qa_metric_local",
        }
    }

    fn columns(self) -> &'static [&'static [u8]] {
        match self {
            Self::Entity => &[b"id", b"type"],
            Self::EntityPoly => &[b"entity_id", b"type"],
            Self::EntityPolySeq => &[b"entity_id", b"num", b"mon_id"],
            Self::StructAsym => &[b"id", b"entity_id"],
            Self::QaMetric => &[b"id", b"name", b"type"],
            Self::QaMetricLocal => &[
                b"model_id",
                b"label_asym_id",
                b"label_seq_id",
                b"label_comp_id",
                b"metric_id",
                b"metric_value",
            ],
            Self::PolySeqScheme => &[
                b"asym_id",
                b"entity_id",
                b"seq_id",
                b"mon_id",
                b"pdb_strand_id",
                b"auth_seq_num",
                b"pdb_seq_num",
                b"pdb_ins_code",
            ],
        }
    }

    pub(crate) fn column(self, name: &[u8]) -> Option<usize> {
        self.columns()
            .iter()
            .position(|column| name.eq_ignore_ascii_case(column))
    }

    pub(crate) fn column_count(self) -> usize {
        self.columns().len()
    }

    pub(crate) fn new_row(self) -> MetadataRow {
        Vec::from_fn(self.column_count(), |_| None)
    }
}

pub(crate) type MetadataRow = Vec<Option<String>>;

pub(crate) fn metadata_value(bytes: &[u8], quoted: bool) -> Option<String> {
    if bytes.is_empty() || (!quoted && crate::numeric::is_null(bytes)) {
        return None;
    }
    std::str::from_utf8(bytes).ok().map(str::to_owned)
}

#[derive(Default)]
struct Table {
    rows: Vec<(MetadataRow, MetadataOrigin)>,
    single_row: MetadataRow,
    single_line: Option<u64>,
}

#[derive(Clone, Copy)]
pub(crate) enum MetadataOrigin {
    Text(Option<u64>),
    Binary(usize),
}

#[derive(Default)]
pub(crate) struct MetadataTables([Table; Category::ALL.len()]);

impl MetadataTables {
    pub(crate) fn push(&mut self, category: Category, row: MetadataRow, origin: MetadataOrigin) {
        self.0[category as usize].rows.push((row, origin));
    }

    pub(crate) fn capture_pair(
        &mut self,
        opts: &ReadOptions,
        tag: &[u8],
        value: &[u8],
        quoted: bool,
        line: u64,
    ) {
        if let Some((category, column)) = Category::from_tag(tag)
            && category.enabled(opts)
            && let Some(index) = category.column(column)
        {
            let table = &mut self.0[category as usize];
            table.single_line.get_or_insert(line);
            let row = &mut table.single_row;
            if row.is_empty() {
                *row = category.new_row();
            }
            row[index] = metadata_value(value, quoted);
        }
    }

    fn located_rows(
        &self,
        category: Category,
    ) -> impl Iterator<Item = (&MetadataRow, MetadataOrigin)> {
        let table = &self.0[category as usize];
        table.rows.iter().map(|(row, origin)| (row, *origin)).chain(
            (!table.single_row.is_empty())
                .then_some((&table.single_row, MetadataOrigin::Text(table.single_line))),
        )
    }

    fn rows(&self, category: Category) -> impl Iterator<Item = &MetadataRow> {
        self.located_rows(category).map(|(row, _)| row)
    }

    pub(crate) fn modelcif_metrics(
        &self,
        structure: &Structure,
        mut bad: impl FnMut(MetadataOrigin, &str, &str) -> Result<(), MmCifError>,
    ) -> Result<Vec<ModelCifLocalMetric>, MmCifError> {
        let mut definitions = HashMap::new();
        for (row, origin) in self.located_rows(Category::QaMetric) {
            let [Some(id), name, kind] = row.as_slice() else {
                bad(origin, "_ma_qa_metric", "id")?;
                continue;
            };
            match definitions.entry(id.as_str()) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert((name, kind));
                }
                std::collections::hash_map::Entry::Occupied(_) => {
                    bad(origin, "_ma_qa_metric", "duplicate id")?
                }
            }
        }
        let models: std::collections::HashSet<_> =
            structure.models.iter().map(|model| model.num).collect();
        let mut metrics = Vec::new();
        for (row, origin) in self.located_rows(Category::QaMetricLocal) {
            let result = (|| {
                let model_num = row[0]
                    .as_deref()
                    .and_then(|value| value.parse().ok())
                    .ok_or("model_id")?;
                if !models.contains(&model_num) {
                    return Ok(None);
                }
                let chain_id = row[1]
                    .as_deref()
                    .and_then(ChainId::from_label_asym_id)
                    .filter(|id| !id.is_empty())
                    .ok_or("label_asym_id")?;
                let label_seq_id = row[2]
                    .as_deref()
                    .and_then(|value| value.parse().ok())
                    .ok_or("label_seq_id")?;
                let comp_id = row[3]
                    .as_deref()
                    .map(|value| CompId::from_bytes(value.as_bytes()).ok_or("label_comp_id"))
                    .transpose()?;
                let metric_id = row[4].as_ref().ok_or("metric_id")?;
                let value = row[5]
                    .as_deref()
                    .and_then(|value| parse_f32(value.as_bytes()))
                    .ok_or("metric_value")?;
                let (name, kind) = definitions
                    .get(metric_id.as_str())
                    .map_or((None, None), |(name, kind)| {
                        ((*name).clone(), (*kind).clone())
                    });
                Ok(Some(ModelCifLocalMetric {
                    model_num,
                    chain_id,
                    label_seq_id,
                    comp_id,
                    metric_id: metric_id.clone(),
                    name,
                    kind,
                    value,
                }))
            })();
            match result {
                Ok(Some(metric)) => metrics.push(metric),
                Ok(None) => {}
                Err(field) => bad(origin, "_ma_qa_metric_local", field)?,
            }
        }
        Ok(metrics)
    }

    pub(crate) fn validate_polymer(
        &mut self,
        mut bad: impl FnMut(MetadataOrigin, &str, &str) -> Result<(), MmCifError>,
    ) -> Result<(), MmCifError> {
        let present =
            |value: &Option<String>| value.as_ref().is_some_and(|value| !value.is_empty());
        let sequence = |value: &Option<String>| {
            value
                .as_ref()
                .is_some_and(|value| value.parse::<i32>().is_ok())
        };
        let valid_chain = |value: &Option<String>| {
            value
                .as_deref()
                .and_then(ChainId::from_label_asym_id)
                .is_some_and(|id| !id.is_empty())
        };
        let component = |value: &Option<String>| {
            value
                .as_ref()
                .and_then(|value| CompId::from_bytes(value.as_bytes()))
                .is_some_and(|id| !id.is_empty())
        };

        for (category, name) in [
            (Category::Entity, "_entity"),
            (Category::EntityPoly, "_entity_poly"),
            (Category::EntityPolySeq, "_entity_poly_seq"),
            (Category::StructAsym, "_struct_asym"),
            (Category::PolySeqScheme, "_pdbx_poly_seq_scheme"),
        ] {
            let table = &mut self.0[category as usize];
            let malformed = |row: &MetadataRow| match category {
                Category::Entity if !present(&row[0]) => Some("id"),
                Category::Entity | Category::EntityPoly if !present(&row[1]) => Some("type"),
                Category::EntityPoly | Category::EntityPolySeq if !present(&row[0]) => {
                    Some("entity_id")
                }
                Category::EntityPolySeq if !sequence(&row[1]) => Some("num"),
                Category::EntityPolySeq if !component(&row[2]) => Some("mon_id"),
                Category::StructAsym if !valid_chain(&row[0]) => Some("id"),
                Category::StructAsym | Category::PolySeqScheme if !present(&row[1]) => {
                    Some("entity_id")
                }
                Category::PolySeqScheme if !valid_chain(&row[0]) => Some("asym_id"),
                Category::PolySeqScheme if !sequence(&row[2]) => Some("seq_id"),
                _ => None,
            };
            let mut failure = Ok(());
            table.rows.retain(|(row, origin)| {
                let Some(field) = malformed(row) else {
                    return true;
                };
                if failure.is_ok() {
                    failure = bad(*origin, name, field);
                }
                false
            });
            failure?;
            if !table.single_row.is_empty()
                && let Some(field) = malformed(&table.single_row)
            {
                bad(MetadataOrigin::Text(table.single_line), name, field)?;
                table.single_row.clear();
            }
        }
        Ok(())
    }

    pub(crate) fn apply_polymer_metadata(&self, structure: &mut Structure) -> Vec<PolymerChain> {
        let mut proteins = HashMap::new();
        for row in self.rows(Category::Entity) {
            if let [Some(entity), Some(kind)] = row.as_slice()
                && !kind.eq_ignore_ascii_case("polymer")
            {
                proteins.insert(entity.as_str(), false);
            }
        }
        for row in self.rows(Category::EntityPoly) {
            if let [Some(entity), Some(kind)] = row.as_slice() {
                proteins.insert(
                    entity.as_str(),
                    kind.get(..12)
                        .is_some_and(|prefix| prefix.eq_ignore_ascii_case("polypeptide(")),
                );
            }
        }

        let mut sequences = HashMap::<&str, BTreeMap<i32, Vec<CompId>>>::new();
        for row in self.rows(Category::EntityPolySeq) {
            if let [Some(entity), Some(number), Some(component)] = row.as_slice()
                && let (Ok(number), Some(component)) = (
                    number.parse::<i32>(),
                    CompId::from_bytes(component.as_bytes()),
                )
            {
                push_component(
                    sequences
                        .entry(entity)
                        .or_default()
                        .entry(number)
                        .or_default(),
                    component,
                );
            }
        }

        let mut chains = BTreeMap::new();
        for row in self.rows(Category::StructAsym) {
            if let [Some(chain), Some(entity)] = row.as_slice()
                && let Some(chain) = ChainId::from_label_asym_id(chain)
            {
                chains.insert(chain, entity.as_str());
            }
        }
        let mut coordinate_entities = BTreeMap::new();
        for chain in structure.models.iter().flat_map(|model| &model.chains) {
            if let Some(label) = chain.label_id
                && let Some(entity) = chain
                    .residues
                    .iter()
                    .find_map(|residue| residue.entity_id.as_deref())
            {
                coordinate_entities
                    .entry(label)
                    .or_insert_with(|| entity.to_owned());
            }
        }
        for (&label, entity) in &coordinate_entities {
            chains.entry(label).or_insert(entity.as_str());
        }
        let mut positions = BTreeMap::<ChainId, BTreeMap<i32, PolymerPosition>>::new();
        for row in self.rows(Category::PolySeqScheme) {
            let [
                Some(chain),
                Some(entity),
                Some(seq),
                component,
                strand,
                author,
                pdb,
                insertion,
            ] = row.as_slice()
            else {
                continue;
            };
            let (Some(chain), Ok(seq)) = (ChainId::from_label_asym_id(chain), seq.parse::<i32>())
            else {
                continue;
            };
            chains.entry(chain).or_insert(entity);
            let position = positions
                .entry(chain)
                .or_default()
                .entry(seq)
                .or_insert_with(|| empty_position(seq));
            if let Some(component) = component
                .as_ref()
                .and_then(|value| CompId::from_bytes(value.as_bytes()))
            {
                push_component(&mut position.components, component);
            }
            position.auth_asym_id = strand.as_deref().and_then(ChainId::from_label_asym_id);
            position.author_seq_id = author
                .as_ref()
                .or(pdb.as_ref())
                .and_then(|value| AuthorSeqId::from_cif_value(value.as_bytes()));
            position.ins_code = insertion
                .as_ref()
                .and_then(|value| value.as_bytes().first().copied());
        }

        for (&chain, &entity) in &chains {
            if proteins.get(entity) == Some(&false) {
                positions.remove(&chain);
                continue;
            }
            if let Some(sequence) = sequences.get(entity) {
                let chain_positions = positions.entry(chain).or_default();
                for (&seq, components) in sequence {
                    let position = chain_positions
                        .entry(seq)
                        .or_insert_with(|| empty_position(seq));
                    for &component in components {
                        push_component(&mut position.components, component);
                    }
                }
            }
        }

        for model in &mut structure.models {
            model.chains.retain_mut(|chain| {
                let entity = chain.label_id.as_ref().and_then(|label| chains.get(label));
                let is_protein = entity.and_then(|entity| proteins.get(entity)).copied();
                let mut chain_positions =
                    chain.label_id.and_then(|label| positions.get_mut(&label));
                chain.residues.retain(|residue| {
                    let identity = residue
                        .entity_id
                        .as_deref()
                        .and_then(|id| proteins.get(id))
                        .copied()
                        .or(is_protein);
                    if identity == Some(false) {
                        return false;
                    }
                    let position = chain_positions.as_mut().and_then(|positions| {
                        let label = residue.label_seq_id.or_else(|| {
                            let author = residue.author_seq_id.as_ref()?;
                            positions.iter().find_map(|(&seq, position)| {
                                (position.author_seq_id.as_ref() == Some(author)
                                    && position.ins_code == residue.ins_code
                                    && position.components.contains(&residue.comp_id))
                                .then_some(seq)
                            })
                        })?;
                        positions.get_mut(&label)
                    });
                    if residue.het && position.is_none() {
                        let inferred_polymer = identity == Some(true)
                            || (residue.label_seq_id.is_some()
                                && standard_parent_bytes(residue.comp_id.as_bytes()).is_some());
                        if !inferred_polymer {
                            return false;
                        }
                    }
                    if let Some(position) = position {
                        let observation = PolymerObservation {
                            model_num: model.num,
                            auth_asym_id: chain.auth_id,
                            author_seq_id: residue.author_seq_id.clone(),
                            ins_code: residue.ins_code,
                            comp_id: residue.comp_id,
                        };
                        if position.observed_in_models.last() != Some(&model.num) {
                            position.observed_in_models.push(model.num);
                        }
                        if !position
                            .observations
                            .iter()
                            .rev()
                            .take_while(|item| item.model_num == model.num)
                            .any(|item| item == &observation)
                        {
                            position.observations.push(observation);
                        }
                    }
                    true
                });
                !chain.residues.is_empty()
            });
        }

        positions
            .into_iter()
            .map(|(chain_id, positions)| PolymerChain {
                chain_id,
                entity_id: chains[&chain_id].into(),
                positions: positions.into_values().collect(),
            })
            .collect()
    }
}

fn empty_position(seq: i32) -> PolymerPosition {
    PolymerPosition {
        label_seq_id: seq,
        components: Vec::new(),
        auth_asym_id: None,
        author_seq_id: None,
        ins_code: None,
        observed_in_models: Vec::new(),
        observations: Vec::new(),
    }
}

fn push_component(components: &mut Vec<CompId>, component: CompId) {
    if !components.contains(&component) {
        components.push(component);
    }
}
