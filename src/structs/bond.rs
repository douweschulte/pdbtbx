/// Bond types between two atoms, these correspond to the mmCIF bond types (`_struct_conn_type.id`)
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bond {
    /// A covalent bond (mmCIF `covale`)
    Covalent,
    /// A disulfide bond S-S (mmCIF `disulf`)
    Disulfide,
    /// A hydrogen bond (mmCIF `hydrog`)
    Hydrogen,
    /// A metal coordination (mmCIF `metalc`)
    MetalCoordination,
    /// Mismatched base pairs (mmCIF `mismat`)
    MisMatchedBasePairs,
    /// An ionic interaction (mmCIF `saltbr`)
    SaltBridge,
    /// A covalent residue modification (mmCIF `modres`)
    CovalentModificationResidue,
    /// A covalent modification of a nucleotide base (mmCIF `covale_base`)
    CovalentModificationNucleotideBase,
    /// A covalent modification of a nucleotide sugar (mmCIF `covale_sugar`)
    CovalentModificationNucleotideSugar,
    /// A covalent modification of a nucleotide phosphate (mmCIF `covale_phosphate`)
    CovalentModificationNucleotidePhosphate,
}

impl Bond {
    /// Get the bond type for the given mmCIF bond type (`_struct_conn.conn_type_id`)
    pub(crate) fn from_mmcif(conn_type: &str) -> Option<Self> {
        match conn_type.to_ascii_lowercase().as_str() {
            "covale" => Some(Self::Covalent),
            "disulf" => Some(Self::Disulfide),
            "hydrog" => Some(Self::Hydrogen),
            "metalc" => Some(Self::MetalCoordination),
            "mismat" => Some(Self::MisMatchedBasePairs),
            "saltbr" => Some(Self::SaltBridge),
            "modres" => Some(Self::CovalentModificationResidue),
            "covale_base" => Some(Self::CovalentModificationNucleotideBase),
            "covale_sugar" => Some(Self::CovalentModificationNucleotideSugar),
            "covale_phosphate" => Some(Self::CovalentModificationNucleotidePhosphate),
            _ => None,
        }
    }
}
