//! Test reading the bonds listed in PDB (`SSBOND`, `LINK`) and mmCIF (`_struct_conn`) files

use std::collections::HashMap;
use std::io::BufReader;

use pdbtbx::*;

/// Read a file from the example-pdbs folder with the given parsing level
fn read(name: &str, parsing_level: &ParsingLevel) -> PDB {
    ReadOptions::default()
        .set_level(StrictnessLevel::Loose)
        .set_parsing_level(parsing_level)
        .read(format!(
            "{}/example-pdbs/{name}",
            env!("CARGO_MANIFEST_DIR")
        ))
        .unwrap()
        .0
}

/// Get all bonds with both atoms described as `chain/residue/conformer/atom`, sorted to be able to compare PDBs
fn bonds(pdb: &PDB) -> Vec<(String, String, Bond)> {
    let names: HashMap<*const Atom, String> = pdb
        .atoms_with_hierarchy()
        .map(|h| {
            let atom: *const Atom = h.atom();
            let name = format!(
                "{}/{}{}/{}{}/{}",
                h.chain().id(),
                h.residue().serial_number(),
                h.residue().insertion_code().unwrap_or_default(),
                h.conformer().name(),
                h.conformer().alternative_location().unwrap_or_default(),
                h.atom().name()
            );
            (atom, name)
        })
        .collect();
    let name = |atom: &Atom| names[&std::ptr::addr_of!(*atom)].clone();
    let mut bonds: Vec<_> = pdb
        .bonds()
        .map(|(a, b, bond)| {
            let (a, b) = (name(a), name(b));
            if a <= b {
                (a, b, bond)
            } else {
                (b, a, bond)
            }
        })
        .collect();
    bonds.sort_by(|x, y| (&x.0, &x.1).cmp(&(&y.0, &y.1)));
    bonds
}

/// Count the bonds of the given type
fn count(bonds: &[(String, String, Bond)], bond: Bond) -> usize {
    bonds.iter().filter(|b| b.2 == bond).count()
}

#[cfg_attr(miri, ignore)]
#[test]
fn pdb_and_mmcif_bonds_equal() {
    let pdb = bonds(&read("3nig.pdb", &ParsingLevel::default()));
    let mmcif = bonds(&read("3nig.cif", &ParsingLevel::default()));
    assert_eq!(pdb.len(), 145);
    assert_eq!(count(&pdb, Bond::Disulfide), 37);
    assert_eq!(count(&pdb, Bond::MetalCoordination), 96);
    assert_eq!(count(&pdb, Bond::Covalent), 12);
    assert_eq!(pdb, mmcif);
}

#[cfg_attr(miri, ignore)]
#[test]
fn mmcif_bonds() {
    let bonds = bonds(&read("6wlb.cif", &ParsingLevel::default()));
    assert_eq!(bonds.len(), 12);
    assert_eq!(count(&bonds, Bond::Covalent), 12);
}

#[cfg_attr(miri, ignore)]
#[test]
fn parsing_level_bonds() {
    for file in ["3nig.pdb", "3nig.cif"] {
        let only_disulfide = bonds(&read(file, ParsingLevel::default().set_link(false)));
        assert_eq!(only_disulfide.len(), 37, "{file}");
        assert_eq!(count(&only_disulfide, Bond::Disulfide), 37, "{file}");
        let no_disulfide = bonds(&read(file, ParsingLevel::default().set_ssbond(false)));
        assert_eq!(no_disulfide.len(), 108, "{file}");
        assert_eq!(count(&no_disulfide, Bond::Disulfide), 0, "{file}");
    }
}

#[cfg_attr(miri, ignore)]
#[test]
fn bonds_with_filtered_atoms() {
    // An atom of each LINK record is a HETATM (metal ions and sugars), these bonds are skipped
    let without_hetatm = bonds(&read("3nig.pdb", ParsingLevel::default().set_hetatm(false)));
    assert_eq!(without_hetatm.len(), 37);
    assert_eq!(count(&without_hetatm, Bond::Disulfide), 37);
    // The atoms of the SSBOND records are ATOMs, these bonds are skipped
    let without_atom = bonds(&read(
        "refined_1SDB.pdb",
        ParsingLevel::default().set_atom(false),
    ));
    assert_eq!(without_atom, Vec::new());
}

#[test]
fn pdb_link_alternative_location() {
    let file = "\
ATOM      1  SG ACYS A   1       0.000   0.000   0.000  0.50  0.00           S
ATOM      2  SG BCYS A   1       0.500   0.000   0.000  0.50  0.00           S
HETATM    3  ZN   ZN A   2       2.500   0.000   0.000  1.00  0.00          ZN
LINK         SG BCYS A   1                 ZN   ZN A   2
END
";
    let (pdb, _) = ReadOptions::default()
        .set_format(Format::Pdb)
        .read_raw(BufReader::new(file.as_bytes()))
        .unwrap();
    assert_eq!(
        bonds(&pdb),
        vec![(
            "A/1/CYSB/SG".into(),
            "A/2/ZN/ZN".into(),
            Bond::MetalCoordination
        )]
    );
}

#[test]
fn mmcif_single_bond() {
    // A single bond is given as separate items instead of a loop, this uses the label (not author) columns
    let file = "\
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 S SG CYS A 1 0.000 0.000 0.000
ATOM 2 S SG CYS A 2 2.000 0.000 0.000
#
_struct_conn.id disulf1
_struct_conn.conn_type_id disulf
_struct_conn.ptnr1_label_asym_id A
_struct_conn.ptnr1_label_comp_id CYS
_struct_conn.ptnr1_label_seq_id 1
_struct_conn.ptnr1_label_atom_id SG
_struct_conn.ptnr2_label_asym_id A
_struct_conn.ptnr2_label_comp_id CYS
_struct_conn.ptnr2_label_seq_id 2
_struct_conn.ptnr2_label_atom_id SG
#
";
    let (pdb, _) = ReadOptions::default()
        .set_format(Format::Mmcif)
        .read_raw(BufReader::new(file.as_bytes()))
        .unwrap();
    assert_eq!(
        bonds(&pdb),
        vec![("A/1/CYS/SG".into(), "A/2/CYS/SG".into(), Bond::Disulfide)]
    );
}
