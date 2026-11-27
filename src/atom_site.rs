use crate::error::MmCifError;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Field {
    Ignore,
    GroupPdb,
    LabelAtomId,
    LabelCompId,
    LabelAsymId,
    LabelEntityId,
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
    pub(crate) fn from_tag(tag: &[u8]) -> Self {
        match tag.split_at_checked(b"_atom_site.".len()) {
            Some((category, name)) if category.eq_ignore_ascii_case(b"_atom_site.") => {
                Self::from_name(name)
            }
            _ => Self::Ignore,
        }
    }

    pub(crate) fn from_name(tag: &[u8]) -> Self {
        // CIF tags are case-insensitive.
        const TABLE: &[(&[u8], Field)] = &[
            (b"group_PDB", Field::GroupPdb),
            (b"label_atom_id", Field::LabelAtomId),
            (b"label_comp_id", Field::LabelCompId),
            (b"label_asym_id", Field::LabelAsymId),
            (b"label_entity_id", Field::LabelEntityId),
            (b"label_seq_id", Field::LabelSeqId),
            (b"Cartn_x", Field::CartnX),
            (b"Cartn_y", Field::CartnY),
            (b"Cartn_z", Field::CartnZ),
            (b"label_alt_id", Field::LabelAltId),
            (b"pdbx_PDB_model_num", Field::ModelNum),
            (b"auth_asym_id", Field::AuthAsymId),
            (b"auth_seq_id", Field::AuthSeqId),
            (b"pdbx_PDB_ins_code", Field::InsCode),
            (b"occupancy", Field::Occupancy),
            (b"B_iso_or_equiv", Field::BIso),
        ];
        for (name, field) in TABLE {
            if tag.eq_ignore_ascii_case(name) {
                return *field;
            }
        }
        Self::Ignore
    }
}

#[derive(Clone, Copy, Default)]
pub(crate) struct Fields(u32);

impl Fields {
    pub(crate) fn insert(&mut self, field: Field) -> bool {
        if field == Field::Ignore {
            return true;
        }
        let fresh = !self.contains(field);
        self.0 |= 1 << field as u32;
        fresh
    }

    fn contains(self, field: Field) -> bool {
        self.0 & (1 << field as u32) != 0
    }
}

/// The reader needs a name, a component, coordinates, some chain id and some
/// residue number. Everything else is optional, which lets it read the reduced
/// `_atom_site` loops written by prediction and docking tools.
pub(crate) fn require_columns(fields: Fields) -> Result<(), MmCifError> {
    let has = |field| fields.contains(field);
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
        return Err(MmCifError::MissingField("_atom_site.label_seq_id"));
    }
    Ok(())
}
