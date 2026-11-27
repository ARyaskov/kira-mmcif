use smallvec::SmallVec;

#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Structure {
    pub models: Vec<Model>,
}

impl Structure {
    /// Total number of atoms kept across every model.
    pub fn atom_count(&self) -> usize {
        self.models
            .iter()
            .flat_map(|m| m.chains.iter())
            .flat_map(|c| c.residues.iter())
            .map(|r| r.atoms.len())
            .sum()
    }

    /// Total number of residues kept across every model.
    pub fn residue_count(&self) -> usize {
        self.models
            .iter()
            .flat_map(|m| m.chains.iter())
            .map(|c| c.residues.len())
            .sum()
    }
}

#[derive(Debug, Clone, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Model {
    /// `_atom_site.pdbx_PDB_model_num` (PDB `MODEL` serial). `1` when the input
    /// carries no model column.
    pub num: i32,
    pub chains: Vec<Chain>,
}

#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Chain {
    /// `_atom_site.label_asym_id`, falling back to the author ID when unavailable.
    pub id: ChainId,
    /// Source label identifier. Author-only inputs have no label.
    #[cfg_attr(feature = "serde", serde(default))]
    pub label_id: Option<ChainId>,
    /// Zero-based segment ordinal in a legacy PDB model.
    #[cfg_attr(feature = "serde", serde(default))]
    pub pdb_segment: Option<u32>,
    /// `_atom_site.auth_asym_id`: the chain id used by the depositor and by
    /// PyMOL, ChimeraX, DSSP and SIFTS. Falls back to [`Chain::id`] when the
    /// author ID is unavailable.
    pub auth_id: ChainId,
    pub residues: Vec<Residue>,
}

#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Residue {
    /// Standard residue, with modified components mapped onto their parent
    /// (`MSE` -> `MET`) unless that was disabled in [`crate::ReadOptions`].
    pub name: ResidueName,
    /// The component id exactly as written (`MSE`, `SEP`, `ALA`, ...).
    pub comp_id: CompId,
    /// `label_seq_id`. `None` corresponds to mmCIF `.` / `?`.
    pub seq_id: Option<i32>,
    /// Source label position, independent of an author-number fallback.
    #[cfg_attr(feature = "serde", serde(default))]
    pub label_seq_id: Option<i32>,
    /// Source CIF entity reference, when polymer metadata was requested.
    #[cfg_attr(feature = "serde", serde(default))]
    pub entity_id: Option<std::sync::Arc<str>>,
    /// `auth_seq_id` (PDB `resSeq`), the numbering used in the literature.
    pub auth_seq_id: Option<i32>,
    /// Author identifier before numeric conversion.
    #[cfg_attr(feature = "serde", serde(default))]
    pub author_seq_id: Option<AuthorSeqId>,
    /// `pdbx_PDB_ins_code` (PDB `iCode`), e.g. `b'A'` in antibody numbering.
    pub ins_code: Option<u8>,
    /// The row was a `HETATM`, i.e. a modified or non-standard component.
    pub het: bool,
    pub atoms: SmallVec<[Atom; 4]>,
}

/// An author-assigned residue identifier. Noncanonical numbers retain their original spelling.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(untagged)
)]
pub enum AuthorSeqId {
    Number(i32),
    Text(std::sync::Arc<str>),
}

impl AuthorSeqId {
    pub(crate) fn from_cif_value(bytes: &[u8]) -> Option<Self> {
        if bytes.is_empty() {
            return None;
        }
        let text = std::str::from_utf8(bytes).ok()?;
        let digits = text.strip_prefix('-').unwrap_or(text);
        if !text.starts_with('+')
            && text != "-0"
            && (digits.len() == 1 || !digits.starts_with('0'))
            && let Ok(number) = text.parse()
        {
            return Some(Self::Number(number));
        }
        Some(Self::Text(text.into()))
    }

    pub fn numeric(&self) -> Option<i32> {
        match self {
            Self::Number(value) => Some(*value),
            Self::Text(value) => crate::numeric::parse_i32(value.as_bytes()),
        }
    }
}

impl std::fmt::Display for AuthorSeqId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Number(value) => value.fmt(f),
            Self::Text(value) => f.write_str(value),
        }
    }
}

impl Residue {
    /// First atom with this name, if present.
    pub fn atom(&self, name: AtomName) -> Option<&Atom> {
        self.atoms.iter().find(|a| a.name == name)
    }

    pub fn has_backbone(&self) -> bool {
        self.atom(AtomName::N).is_some()
            && self.atom(AtomName::CA).is_some()
            && self.atom(AtomName::C).is_some()
    }
}

/// An alternate-conformation identifier, retaining full CIF tokens.
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(untagged)
)]
pub enum AltlocId {
    Byte(u8),
    Text(std::sync::Arc<str>),
}

impl AltlocId {
    pub(crate) fn from_cif(value: &str) -> Option<Self> {
        match value.as_bytes() {
            [] => None,
            [byte] => Some(Self::Byte(*byte)),
            _ => Some(Self::Text(value.into())),
        }
    }

    pub fn as_bytes(&self) -> &[u8] {
        match self {
            Self::Byte(byte) => std::slice::from_ref(byte),
            Self::Text(text) => text.as_bytes(),
        }
    }

    pub fn as_byte(&self) -> Option<u8> {
        match self.as_bytes() {
            [byte] => Some(*byte),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Atom {
    pub name: AtomName,
    /// Single-byte projection of the full alternate identifier.
    pub altloc: Option<u8>,
    /// Full identifier, including multi-character CIF values.
    #[cfg_attr(feature = "serde", serde(default))]
    pub altloc_id: Option<AltlocId>,
    pub x: f32,
    pub y: f32,
    pub z: f32,
    /// `occupancy`. `1.0` when absent.
    pub occupancy: f32,
    /// Raw `B_iso_or_equiv` or PDB B-factor field. Some predictors repurpose it.
    /// `0.0` when absent.
    pub b_factor: f32,
    /// Presence of optional coordinate-file fields.
    #[cfg_attr(feature = "serde", serde(default))]
    pub value_presence: AtomValuePresence,
}

impl Atom {
    /// Occupancy when the source provides a finite value.
    pub fn occupancy_value(&self) -> Option<f32> {
        (self.value_presence.0 & AtomValuePresence::OCCUPANCY != 0).then_some(self.occupancy)
    }

    /// Raw B-factor field when present, including zero.
    pub fn b_factor_value(&self) -> Option<f32> {
        (self.value_presence.0 & AtomValuePresence::B_FACTOR != 0).then_some(self.b_factor)
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(transparent)
)]
pub struct AtomValuePresence(u8);

impl AtomValuePresence {
    const OCCUPANCY: u8 = 1;
    const B_FACTOR: u8 = 2;

    pub fn new(occupancy: bool, b_factor: bool) -> Self {
        Self((u8::from(occupancy) * Self::OCCUPANCY) | (u8::from(b_factor) * Self::B_FACTOR))
    }
}

/// Chain identifier.
///
/// Stores up to [`ChainId::MAX_LEN`] bytes of the original id, preserving case
/// (so `A` and `a` stay distinct). Any printable ASCII is accepted, including
/// the `-` used by biological-assembly files (`A-2`, `B-3`). The mmCIF null
/// markers `.` and `?` map to [`ChainId::EMPTY`]. The type is `Copy + Hash +
/// Eq + Ord` and never allocates.
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct ChainId {
    bytes: [u8; 15],
    len: u8,
}

impl ChainId {
    pub const MAX_LEN: usize = 15;
    /// The id of a chain whose `label_asym_id` was `.` or `?`.
    pub const EMPTY: Self = Self {
        bytes: [0u8; 15],
        len: 0,
    };

    /// Builds a [`ChainId`] from an mmCIF `label_asym_id` or a PDB `chainID`.
    ///
    /// Returns `None` when the label is longer than [`ChainId::MAX_LEN`] or
    /// contains bytes outside printable ASCII.
    pub fn from_label_asym_id(label: &str) -> Option<Self> {
        Self::from_bytes(label.as_bytes())
    }

    pub fn from_bytes(label: &[u8]) -> Option<Self> {
        if label == b"." || label == b"?" {
            return Some(Self::EMPTY);
        }
        if label.len() > Self::MAX_LEN {
            return None;
        }
        for &c in label {
            // Printable ASCII excluding space: everything CIF can carry in an
            // identifier, including `-`, `+`, `~` and digits.
            if !(0x21..=0x7e).contains(&c) {
                return None;
            }
        }
        let mut bytes = [0u8; Self::MAX_LEN];
        bytes[..label.len()].copy_from_slice(label);
        Some(Self {
            bytes,
            len: label.len() as u8,
        })
    }

    pub fn as_str(&self) -> &str {
        // SAFETY: `from_bytes` only accepts printable ASCII, always valid UTF-8.
        unsafe { core::str::from_utf8_unchecked(self.as_bytes()) }
    }

    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes[..self.len as usize]
    }

    pub fn len(&self) -> usize {
        self.len as usize
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

impl core::fmt::Debug for ChainId {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "ChainId({:?})", self.as_str())
    }
}

impl core::fmt::Display for ChainId {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Chemical component id exactly as written in the file (`ALA`, `MSE`, `A1B2`).
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct CompId {
    bytes: [u8; 15],
    len: u8,
}

impl CompId {
    pub const MAX_LEN: usize = 15;

    pub fn from_bytes(label: &[u8]) -> Option<Self> {
        if label.len() > Self::MAX_LEN {
            return None;
        }
        for &c in label {
            if !(0x21..=0x7e).contains(&c) {
                return None;
            }
        }
        let mut bytes = [0u8; Self::MAX_LEN];
        bytes[..label.len()].copy_from_slice(label);
        Some(Self {
            bytes,
            len: label.len() as u8,
        })
    }

    /// Never fails: an over-long id is truncated and unprintable bytes become
    /// `?`. A cosmetic problem with a component id must not cost the row, and
    /// such an id never matches a standard residue anyway.
    pub fn truncating(label: &[u8]) -> Self {
        let len = label.len().min(Self::MAX_LEN);
        let mut bytes = [0u8; Self::MAX_LEN];
        for (slot, &c) in bytes.iter_mut().zip(&label[..len]) {
            *slot = if (0x21..=0x7e).contains(&c) { c } else { b'?' };
        }
        Self {
            bytes,
            len: len as u8,
        }
    }

    pub fn as_str(&self) -> &str {
        // SAFETY: `from_bytes` only accepts printable ASCII.
        unsafe { core::str::from_utf8_unchecked(self.as_bytes()) }
    }

    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes[..self.len as usize]
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

impl core::fmt::Debug for CompId {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "CompId({:?})", self.as_str())
    }
}

impl core::fmt::Display for CompId {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.as_str())
    }
}

#[cfg(feature = "serde")]
mod serde_impls {
    use super::{ChainId, CompId};
    use serde::de::Visitor;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    use std::fmt;

    macro_rules! str_serde {
        ($ty:ident, $expecting:literal) => {
            impl Serialize for $ty {
                fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
                    s.serialize_str(self.as_str())
                }
            }

            impl<'de> Deserialize<'de> for $ty {
                fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                    struct V;
                    impl Visitor<'_> for V {
                        type Value = $ty;
                        fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                            f.write_str($expecting)
                        }
                        fn visit_str<E: serde::de::Error>(self, v: &str) -> Result<$ty, E> {
                            $ty::from_bytes(v.as_bytes())
                                .ok_or_else(|| E::custom(concat!("invalid ", $expecting)))
                        }
                    }
                    d.deserialize_str(V)
                }
            }
        };
    }

    str_serde!(ChainId, "chain id string");
    str_serde!(CompId, "component id string");
}

/// Backbone atom names the reader recognises.
///
/// `CB` and `OXT` are only produced when [`crate::AtomSet`] asks for them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum AtomName {
    N = 0,
    CA = 1,
    C = 2,
    O = 3,
    CB = 4,
    OXT = 5,
}

impl AtomName {
    /// Number of distinct names, i.e. the exclusive upper bound of [`Self::as_u8`].
    pub const COUNT: usize = 6;

    pub fn from_label_atom_id(label: &str) -> Option<Self> {
        Self::from_label_atom_id_bytes(label.as_bytes())
    }

    #[inline]
    pub fn from_label_atom_id_bytes(label: &[u8]) -> Option<Self> {
        // PDB pads names into a four-column field; mmCIF may quote them.
        match crate::numeric::trim_ascii(label) {
            b"N" => Some(Self::N),
            b"CA" => Some(Self::CA),
            b"C" => Some(Self::C),
            b"O" => Some(Self::O),
            b"CB" => Some(Self::CB),
            b"OXT" => Some(Self::OXT),
            _ => None,
        }
    }

    #[inline]
    pub fn as_u8(self) -> u8 {
        self as u8
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::N => "N",
            Self::CA => "CA",
            Self::C => "C",
            Self::O => "O",
            Self::CB => "CB",
            Self::OXT => "OXT",
        }
    }
}

/// Standard residues. `SEC` and `PYL` are the 21st and 22nd proteinogenic
/// amino acids and are recognised alongside the canonical twenty.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ResidueName {
    ALA = 0,
    ARG = 1,
    ASN = 2,
    ASP = 3,
    CYS = 4,
    GLN = 5,
    GLU = 6,
    GLY = 7,
    HIS = 8,
    ILE = 9,
    LEU = 10,
    LYS = 11,
    MET = 12,
    PHE = 13,
    PRO = 14,
    SER = 15,
    THR = 16,
    TRP = 17,
    TYR = 18,
    VAL = 19,
    SEC = 20,
    PYL = 21,
    UNK = 255,
}

impl ResidueName {
    /// Exclusive upper bound of the amino-acid index (`UNK` excluded).
    pub const COUNT: usize = 22;

    /// Exact match against a standard component id; anything else is `UNK`.
    /// Use [`crate::residues::standard_parent`] to resolve modified components.
    pub fn from_label_comp_id(label: &str) -> Self {
        Self::from_label_comp_id_bytes(label.as_bytes())
    }

    #[inline]
    pub fn from_label_comp_id_bytes(label: &[u8]) -> Self {
        match label {
            b"ALA" => Self::ALA,
            b"ARG" => Self::ARG,
            b"ASN" => Self::ASN,
            b"ASP" => Self::ASP,
            b"CYS" => Self::CYS,
            b"GLN" => Self::GLN,
            b"GLU" => Self::GLU,
            b"GLY" => Self::GLY,
            b"HIS" => Self::HIS,
            b"ILE" => Self::ILE,
            b"LEU" => Self::LEU,
            b"LYS" => Self::LYS,
            b"MET" => Self::MET,
            b"PHE" => Self::PHE,
            b"PRO" => Self::PRO,
            b"SER" => Self::SER,
            b"THR" => Self::THR,
            b"TRP" => Self::TRP,
            b"TYR" => Self::TYR,
            b"VAL" => Self::VAL,
            b"SEC" => Self::SEC,
            b"PYL" => Self::PYL,
            _ => Self::UNK,
        }
    }

    #[inline]
    pub fn as_u8(self) -> u8 {
        self as u8
    }

    /// Inverse of [`ResidueName::as_u8`]. Any index outside `0..COUNT` becomes
    /// [`ResidueName::UNK`].
    pub fn from_index(index: u8) -> Self {
        const ORDER: [ResidueName; ResidueName::COUNT] = [
            ResidueName::ALA,
            ResidueName::ARG,
            ResidueName::ASN,
            ResidueName::ASP,
            ResidueName::CYS,
            ResidueName::GLN,
            ResidueName::GLU,
            ResidueName::GLY,
            ResidueName::HIS,
            ResidueName::ILE,
            ResidueName::LEU,
            ResidueName::LYS,
            ResidueName::MET,
            ResidueName::PHE,
            ResidueName::PRO,
            ResidueName::SER,
            ResidueName::THR,
            ResidueName::TRP,
            ResidueName::TYR,
            ResidueName::VAL,
            ResidueName::SEC,
            ResidueName::PYL,
        ];
        ORDER.get(index as usize).copied().unwrap_or(Self::UNK)
    }

    /// One-letter code; `X` for [`ResidueName::UNK`].
    pub fn one_letter(self) -> u8 {
        match self {
            Self::ALA => b'A',
            Self::ARG => b'R',
            Self::ASN => b'N',
            Self::ASP => b'D',
            Self::CYS => b'C',
            Self::GLN => b'Q',
            Self::GLU => b'E',
            Self::GLY => b'G',
            Self::HIS => b'H',
            Self::ILE => b'I',
            Self::LEU => b'L',
            Self::LYS => b'K',
            Self::MET => b'M',
            Self::PHE => b'F',
            Self::PRO => b'P',
            Self::SER => b'S',
            Self::THR => b'T',
            Self::TRP => b'W',
            Self::TYR => b'Y',
            Self::VAL => b'V',
            Self::SEC => b'U',
            Self::PYL => b'O',
            Self::UNK => b'X',
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::ALA => "ALA",
            Self::ARG => "ARG",
            Self::ASN => "ASN",
            Self::ASP => "ASP",
            Self::CYS => "CYS",
            Self::GLN => "GLN",
            Self::GLU => "GLU",
            Self::GLY => "GLY",
            Self::HIS => "HIS",
            Self::ILE => "ILE",
            Self::LEU => "LEU",
            Self::LYS => "LYS",
            Self::MET => "MET",
            Self::PHE => "PHE",
            Self::PRO => "PRO",
            Self::SER => "SER",
            Self::THR => "THR",
            Self::TRP => "TRP",
            Self::TYR => "TYR",
            Self::VAL => "VAL",
            Self::SEC => "SEC",
            Self::PYL => "PYL",
            Self::UNK => "UNK",
        }
    }
}
