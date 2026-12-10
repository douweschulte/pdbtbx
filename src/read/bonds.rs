//! Parsing bonds from PDB and mmCIF files.

use context_error::{BoxedError, Context, CreateError};

use crate::structs::{Bond, Element, Residue, PDB};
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
    /// The symmetry operation placing this atom (PDB `1555`, mmCIF `1_555`), if given
    pub(crate) symmetry: Option<String>,
}

/// An atom found for a [`BondPartner`]. Private struct for handling alternative location and
/// multi-model bonds.
struct Found<'a> {
    /// The index of the model
    model: usize,
    /// The alternative location of the conformer
    alt_loc: Option<&'a str>,
    /// The counter of the atom
    counter: usize,
    /// The element of the atom
    element: Option<Element>,
}

/// Compare two symmetry operations (`1555` / `1_555`, missing or empty treated as identity `1555`).
fn same_symmetry(a: Option<&str>, b: Option<&str>) -> bool {
    fn bytes(op: Option<&str>) -> impl Iterator<Item = u8> + '_ {
        op.filter(|s| !s.is_empty())
            .unwrap_or("1555")
            .bytes()
            .filter(|&c| c != b'_')
    }
    bytes(a).eq(bytes(b))
}

impl BondPartner {
    /// Find all atoms this partner refers to across all models. If an alternative location is
    /// supplied, only atoms with that alternative location are considered. Otherwise, all atoms
    /// are considered (see [`crate::validate::reshuffle_conformers`]).
    fn find<'a>(&self, pdb: &'a PDB) -> Vec<Found<'a>> {
        let residue_id = (self.residue.0, self.residue.1.as_deref());
        let alt_loc = self.conformer.1.as_deref();
        let mut found = Vec::new();
        for (model_index, model) in pdb.models().enumerate() {
            for conformer in model
                .chains()
                .filter(|c| c.id() == self.chain)
                .flat_map(|c| c.residues().filter(|r| r.id() == residue_id))
                .flat_map(Residue::conformers)
                .filter(|c| {
                    c.name() == self.conformer.0
                        && (alt_loc.is_none() || c.alternative_location() == alt_loc)
                })
            {
                if let Some(atom) = conformer.atoms().find(|a| a.name() == self.atom) {
                    found.push(Found {
                        model: model_index,
                        alt_loc: conformer.alternative_location(),
                        counter: atom.counter(),
                        element: atom.element().copied(),
                    });
                }
            }
        }
        found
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
///
/// Handles multi-model bonds (see [`BondPartner::find`]) by representing bonds by model, and
/// alternative location.
///
/// A bond between two different symmetry copies (for example `1555` to `2555`) cannot be stored,
/// so it is skipped with a warning.
///
/// If an atom of a bond cannot be found that is an error, unless `atoms_filtered` is set to
/// indicate that atoms were left out on purpose (see [`crate::ReadOptions`]), then the bond is skipped.
pub(crate) fn add_bonds(
    pdb: &mut PDB,
    bonds: Vec<BondRecord>,
    atoms_filtered: bool,
) -> Vec<BoxedError<'static, ErrorLevel>> {
    let mut errors = Vec::new();
    for record in bonds {
        let (first, second) = &record.partners;
        if !same_symmetry(first.symmetry.as_deref(), second.symmetry.as_deref()) {
            let symmetry1 = first
                .symmetry
                .as_deref()
                .filter(|s| !s.is_empty())
                .unwrap_or("1555");
            let symmetry2 = second
                .symmetry
                .as_deref()
                .filter(|s| !s.is_empty())
                .unwrap_or("1555");
            errors.push(BoxedError::new(
                ErrorLevel::GeneralWarning,
                "Bond to a symmetry copy skipped",
                format!(
                    "The atoms of this bond are in different symmetry copies ({symmetry1} and {symmetry2}). Bonds between symmetry copies are not supported, so this bond is skipped."
                ),
                record.context,
            ));
            continue;
        }
        let new_bonds: Vec<(usize, usize, Bond)> = pair_atoms(&first.find(pdb), &second.find(pdb))
            .into_iter()
            .map(|(atom1, atom2)| {
                let bond = record.bond.unwrap_or_else(|| {
                    if [atom1.element, atom2.element]
                        .into_iter()
                        .flatten()
                        .any(|e| e.is_metal())
                    {
                        Bond::MetalCoordination
                    } else {
                        Bond::Covalent
                    }
                });
                (atom1.counter, atom2.counter, bond)
            })
            .collect();
        if new_bonds.is_empty() {
            if !atoms_filtered {
                errors.push(BoxedError::new(
                    ErrorLevel::InvalidatingError,
                    "Could not find a bond partner",
                    "One of the atoms could not be found while parsing a bond.",
                    record.context,
                ));
            }
            continue;
        }
        for (atom1, atom2, bond) in new_bonds {
            pdb.add_bond_counters(atom1, atom2, bond);
        }
    }
    errors
}

/// Pair up the atoms found for both sides of a bond, see [`add_bonds`]
fn pair_atoms<'a, 'b>(
    atoms1: &'b [Found<'a>],
    atoms2: &'b [Found<'a>],
) -> Vec<(&'b Found<'a>, &'b Found<'a>)> {
    let mut pairs = Vec::new();
    let mut models: Vec<usize> = atoms1.iter().map(|a| a.model).collect();
    models.dedup();
    for model in models {
        let side1 = atoms1.iter().filter(|a| a.model == model);
        let side2 = || atoms2.iter().filter(move |a| a.model == model);
        let before = pairs.len();
        for atom1 in side1.clone() {
            for atom2 in side2() {
                if atom1.alt_loc.is_none()
                    || atom2.alt_loc.is_none()
                    || atom1.alt_loc == atom2.alt_loc
                {
                    pairs.push((atom1, atom2));
                }
            }
        }
        if pairs.len() == before {
            if let (Some(atom1), Some(atom2)) = (side1.clone().next(), side2().next()) {
                pairs.push((atom1, atom2));
            }
        }
    }
    pairs
}
