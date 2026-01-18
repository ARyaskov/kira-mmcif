use smallvec::SmallVec;

#[derive(Debug, Clone, Default)]
pub struct Structure {
    pub models: Vec<Model>,
}

#[derive(Debug, Clone, Default)]
pub struct Model {
    pub chains: Vec<Chain>,
}

#[derive(Debug, Clone)]
pub struct Chain {
    pub id: ChainId,
    pub residues: Vec<Residue>,
}

#[derive(Debug, Clone)]
pub struct Residue {
    pub name: ResidueName,
    pub seq_id: i32,
    pub atoms: SmallVec<[Atom; 4]>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ChainId(pub u8);

impl ChainId {
    pub fn from_label_asym_id(label: &str) -> Option<Self> {
        let b = label.as_bytes();
        if b.len() != 1 {
            return None;
        }
        let c = b[0];
        if (b'A'..=b'Z').contains(&c) {
            Some(Self(c - b'A'))
        } else if (b'a'..=b'z').contains(&c) {
            Some(Self(c - b'a'))
        } else {
            None
        }
    }

    pub fn as_u8(self) -> u8 {
        self.0
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AtomName {
    N,
    CA,
    C,
    O,
}

impl AtomName {
    pub fn from_label_atom_id(label: &str) -> Option<Self> {
        match label {
            "N" => Some(Self::N),
            "CA" => Some(Self::CA),
            "C" => Some(Self::C),
            "O" => Some(Self::O),
            _ => None,
        }
    }

    pub fn as_u8(self) -> u8 {
        match self {
            Self::N => 0,
            Self::CA => 1,
            Self::C => 2,
            Self::O => 3,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ResidueName {
    ALA,
    ARG,
    ASN,
    ASP,
    CYS,
    GLN,
    GLU,
    GLY,
    HIS,
    ILE,
    LEU,
    LYS,
    MET,
    PHE,
    PRO,
    SER,
    THR,
    TRP,
    TYR,
    VAL,
    UNK,
}

impl ResidueName {
    pub fn from_label_comp_id(label: &str) -> Self {
        match label {
            "ALA" => Self::ALA,
            "ARG" => Self::ARG,
            "ASN" => Self::ASN,
            "ASP" => Self::ASP,
            "CYS" => Self::CYS,
            "GLN" => Self::GLN,
            "GLU" => Self::GLU,
            "GLY" => Self::GLY,
            "HIS" => Self::HIS,
            "ILE" => Self::ILE,
            "LEU" => Self::LEU,
            "LYS" => Self::LYS,
            "MET" => Self::MET,
            "PHE" => Self::PHE,
            "PRO" => Self::PRO,
            "SER" => Self::SER,
            "THR" => Self::THR,
            "TRP" => Self::TRP,
            "TYR" => Self::TYR,
            "VAL" => Self::VAL,
            _ => Self::UNK,
        }
    }

    pub fn as_u8(self) -> u8 {
        match self {
            Self::ALA => 0,
            Self::ARG => 1,
            Self::ASN => 2,
            Self::ASP => 3,
            Self::CYS => 4,
            Self::GLN => 5,
            Self::GLU => 6,
            Self::GLY => 7,
            Self::HIS => 8,
            Self::ILE => 9,
            Self::LEU => 10,
            Self::LYS => 11,
            Self::MET => 12,
            Self::PHE => 13,
            Self::PRO => 14,
            Self::SER => 15,
            Self::THR => 16,
            Self::TRP => 17,
            Self::TYR => 18,
            Self::VAL => 19,
            Self::UNK => 255,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Atom {
    pub name: AtomName,
    pub x: f32,
    pub y: f32,
    pub z: f32,
}
