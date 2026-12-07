//! Parsing bonds from PDB and mmCIF files.

use context_error::{BoxedError, Context, CreateError};

use crate::structs::{Bond, Conformer, Element, PDB};
use crate::ErrorLevel;

/// An atom taking part in a bond as listed in a file, identified by the author defined
/// chain, residue, conformer, and atom name. Used for both PDB and mmCIF files.
#[derive(Debug)]
pub(crate) struct BondPartner {
    /// The chain id
    pub(crate) chain: String,
    /// The residue serial number and insertion code
    pub(crate) residue: (isize, Option<String>),
    /// The conformer name and alternative location
    pub(crate) conformer: (String, Option<String>),
    /// The atom name
    pub(crate) atom: String,
}

impl BondPartner {
    /// Find the counter and element of this atom. If multiple atoms match (multiple models,
    /// or no alternative location given) the first one is used.
    fn find(&self, pdb: &PDB) -> Option<(usize, Option<Element>)> {
        let residue_id = (self.residue.0, self.residue.1.as_deref());
        let alt_loc = self.conformer.1.as_deref();
        pdb.chains()
            .filter(|c| c.id() == self.chain)
            .flat_map(|c| c.residues().filter(|r| r.id() == residue_id))
            .flat_map(|r| {
                r.conformers().filter(|c| {
                    c.name() == self.conformer.0
                        && (alt_loc.is_none() || c.alternative_location() == alt_loc)
                })
            })
            .flat_map(Conformer::atoms)
            .find(|a| a.name() == self.atom)
            .map(|a| (a.counter(), a.element().copied()))
    }
}

/// A bond as listed in a file, with the context to report errors on
#[derive(Debug)]
pub(crate) struct BondRecord {
    /// The location in the file
    pub(crate) context: Context<'static>,
    /// The atoms taking part in the bond
    pub(crate) partners: (BondPartner, BondPartner),
    /// The type of the bond, `None` if not given by the file (PDB `LINK`). It is then set to
    /// [`Bond::MetalCoordination`] if one of the atoms is a metal, and [`Bond::Covalent`] otherwise.
    pub(crate) bond: Option<Bond>,
}

/// Adds all bonds to the PDB, has to be done after all Atoms are already in place.
/// If an atom of a bond cannot be found that is an error, unless `atoms_filtered` is set to
/// indicate that atoms were left out on purpose (see [`crate::ReadOptions`]), then the bond is skipped.
pub(crate) fn add_bonds(
    pdb: &mut PDB,
    bonds: Vec<BondRecord>,
    atoms_filtered: bool,
) -> Vec<BoxedError<'static, ErrorLevel>> {
    let mut errors = Vec::new();
    for record in bonds {
        match (record.partners.0.find(pdb), record.partners.1.find(pdb)) {
            (Some((atom1, element1)), Some((atom2, element2))) => {
                let bond = record.bond.unwrap_or_else(|| {
                    if [element1, element2]
                        .into_iter()
                        .flatten()
                        .any(|e| e.is_metal())
                    {
                        Bond::MetalCoordination
                    } else {
                        Bond::Covalent
                    }
                });
                pdb.add_bond_counters(atom1, atom2, bond);
            }
            _ if atoms_filtered => (),
            _ => errors.push(BoxedError::new(
                ErrorLevel::InvalidatingError,
                "Could not find a bond partner",
                "One of the atoms could not be found while parsing a bond.",
                record.context,
            )),
        }
    }
    errors
}
