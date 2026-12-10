use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::prelude::*;

use context_error::{
    combine_errors, BoxedError, Context, CreateError, ErrorKind, FullErrorContent,
};

use super::lexitem::*;
use crate::read::bonds::{add_bonds, BondPartner, BondRecord};
use crate::{
    structs::*, validate::*, ErrorLevel, ReadOptions, StrictnessLevel, TransformationMatrix,
};

/// Parse the given mmCIF file into a PDB struct.
/// Returns a `BoxedError` if a `BreakingError` is found. Otherwise, it returns the PDB with all errors/warnings found while parsing it.
///
/// # Related
/// If you want to open a file from memory, see [`ReadOptions::read_raw`].
#[deprecated(
    since = "0.12.0",
    note = "Please use `ReadOptions::default().set_format(Format::Mmcif).read(filename)` instead"
)]
pub fn open_mmcif(
    filename: impl AsRef<str>,
    level: StrictnessLevel,
) -> Result<(PDB, Vec<BoxedError<'static, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>> {
    open_mmcif_with_options(filename, ReadOptions::default().set_level(level))
}

/// Parse the given mmCIF file into a PDB struct with [`ReadOptions`].
pub(crate) fn open_mmcif_with_options(
    filename: impl AsRef<str>,
    options: &ReadOptions,
) -> Result<(PDB, Vec<BoxedError<'static, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>> {
    let filename = filename.as_ref();
    let Ok(file) = File::open(filename) else {
        return Err(vec![BoxedError::new(ErrorLevel::BreakingError, "Could not open file", "Could not open the specified file, make sure the path is correct, you have permission, and that it is not open in another program.", Context::default().source(filename).to_owned())]);
    };
    let reader = std::io::BufReader::new(file);
    open_mmcif_raw_with_options(reader, options)
}

/// Open's mmCIF file from a `BufRead`. This allows opening mmCIF files directly from memory.
///
/// This is particularly useful if you want to open a compressed file, as you can use the `BufReader`
#[deprecated(
    since = "0.12.0",
    note = "Please use `ReadOptions::default().set_format(Format::Mmcif).read_raw(input)` instead"
)]
pub fn open_mmcif_bufread<T>(
    bufreader: std::io::BufReader<T>,
) -> Result<(PDB, Vec<BoxedError<'static, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>>
where
    T: Read,
{
    ReadOptions::default()
        .set_format(crate::Format::Mmcif)
        .read_raw(bufreader)
}

/// Parse the given mmCIF `&str` into a PDB struct. This allows opening mmCIF files directly from memory.
/// Returns a `BoxedError` if a `BreakingError` is found. Otherwise it returns the PDB with all errors/warnings found while parsing it.
///
/// # Related
/// If you want to open a file see [`open_mmcif`]. There is also a function to open a PDB file directly
/// see [`crate::open_pdb`] and [`crate::open_pdb_raw`]. If you want to open a general file
/// with no knowledge about the file type see [`crate::open`] and [`crate::open_raw`].
#[deprecated(
    since = "0.12.0",
    note = "Please use `ReadOptions::default().set_format(Format::Mmcif).read_raw(input)` instead"
)]
pub fn open_mmcif_raw(
    input: &str,
    level: StrictnessLevel,
) -> Result<(PDB, Vec<BoxedError<'_, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>> {
    match super::lexer::lex_cif(input) {
        Ok(data_block) => parse_mmcif(&data_block, level),
        Err(e) => Err(vec![e]),
    }
}

/// Parse the given stream into a [`PDB`] struct.
pub(crate) fn open_mmcif_raw_with_options<T>(
    mut input: std::io::BufReader<T>,
    options: &ReadOptions,
) -> Result<(PDB, Vec<BoxedError<'static, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>>
where
    T: Read,
{
    let mut contents = String::new();
    if input.read_to_string(&mut contents).is_ok() {
        match super::lexer::lex_cif(contents.as_str()) {
            Ok(data_block) => parse_mmcif_with_options(&data_block, options),
            Err(e) => Err(vec![e]),
        }
    } else {
        Err(vec![BoxedError::new(
            ErrorLevel::BreakingError,
            "Buffer could not be read",
            "The buffer provided to `open_raw` could not be read to end.",
            Context::none(),
        )])
    }
}

/// Parse a CIF intermediate structure into a PDB
fn parse_mmcif(
    input: &DataBlock,
    level: StrictnessLevel,
) -> Result<(PDB, Vec<BoxedError<'static, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>> {
    parse_mmcif_with_options(input, ReadOptions::default().set_level(level))
}

/// Parse a CIF intermediate structure into a PDB with [`ReadOptions`].
///
/// # Related
/// See [`parse_mmcif`] for a version of this function with sane defaults.
fn parse_mmcif_with_options(
    input: &DataBlock,
    options: &ReadOptions,
) -> Result<(PDB, Vec<BoxedError<'static, ErrorLevel>>), Vec<BoxedError<'static, ErrorLevel>>> {
    let mut pdb = PDB::default();
    let mut errors: Vec<BoxedError<'static, ErrorLevel>> = Vec::new();
    let mut unit_cell = UnitCell::default();
    let mut mtrix_id = None;
    let mut bonds = Vec::new();
    // A `_struct_conn` with one row (a structure with one bond) is written as key/value items
    // instead of a loop. Collect those items here and parse them as a one row loop at the end.
    let mut single_struct_conn: Vec<(String, &Value)> = Vec::new();

    pdb.identifier = Some(input.name.clone());

    for item in &input.items {
        let result: Option<Vec<BoxedError<'static, ErrorLevel>>> = match item {
            Item::DataItem(di) => match di {
                DataItem::Loop(multiple) => {
                    if multiple.header.contains(&"atom_site.group_PDB".to_string()) {
                        parse_atoms(multiple, &mut pdb, options)
                    } else if multiple
                        .header
                        .contains(&"struct_conn.conn_type_id".to_string())
                    {
                        Some(parse_bonds(
                            &multiple.header,
                            multiple.data.iter().map(|row| row.iter().collect()),
                            options,
                            &mut bonds,
                        ))
                    } else {
                        None
                    }
                }
                DataItem::Single(single) => {
                    let context: Context<'static> = Context::show(&single.name).to_owned();
                    match &single.name[..] {
                        "cell.length_a" => get_f64(&single.content, &context, None)
                            .map(|n| unit_cell.set_a(n.expect("UnitCell length a should be provided")))
                            .err().map(BoxedError::to_owned),
                        "cell.length_b" => get_f64(&single.content, &context, None)
                            .map(|n| unit_cell.set_b(n.expect("UnitCell length b should be provided")))
                            .err().map(BoxedError::to_owned),
                        "cell.length_c" => get_f64(&single.content, &context, None)
                            .map(|n| unit_cell.set_c(n.expect("UnitCell length c should be provided")))
                            .err().map(BoxedError::to_owned),
                        "cell.angle_alpha" => get_f64(&single.content, &context, None)
                            .map(|n| unit_cell.set_alpha(n.expect("UnitCell angle alpha should be provided")))
                            .err().map(BoxedError::to_owned),
                        "cell.angle_beta" => get_f64(&single.content, &context, None)
                            .map(|n| unit_cell.set_beta(n.expect("UnitCell angle beta should be provided")))
                            .err().map(BoxedError::to_owned),
                        "cell.angle_gamma" => get_f64(&single.content, &context, None)
                            .map(|n| unit_cell.set_gamma(n.expect("UnitCell angle gamma should be provided")))
                            .err().map(BoxedError::to_owned),
                        "symmetry.Int_Tables_number" | "space_group.IT_number" => {
                            if pdb.symmetry.is_none() {
                                get_usize(&single.content, &context, None)
                                    .map(|n| pdb.symmetry = Symmetry::from_index(n.expect("Symmetry international tables number should be provided")))
                                    .err().map(BoxedError::to_owned)
                            } else if let Ok(Some(value)) = get_usize(&single.content, &context, None) {
                                if pdb.symmetry == Symmetry::from_index(value) {
                                    None
                                } else {
                                    Some(BoxedError::new(ErrorLevel::GeneralWarning, "Space group does not match", "The given space group does not match the space group earlier defined in this file.", context.clone()))
                                }
                            } else {
                                None
                            }
                        }
                        "symmetry.space_group_name_H-M" | "symmetry.space_group_name_Hall" | "space_group.name_H-M_alt" | "space_group.name_Hall" => {
                            if pdb.symmetry.is_none() {
                                get_text(&single.content, &context, None)
                                    .map(|t| pdb.symmetry = Symmetry::new(t.expect("Symmetry space group name should be provided")))
                                    .err().map(BoxedError::to_owned)
                            } else if let Ok(Some(value)) = get_text(&single.content, &context, None) {
                                if pdb.symmetry == Symmetry::new(value) {
                                    None
                                } else {
                                    Some(BoxedError::new(ErrorLevel::GeneralWarning, "Space group does not match", "The given space group does not match the space group earlier defined in this file.", context.clone()))
                                }
                            } else {
                                None
                            }
                        }
                        s if s.starts_with("atom_sites.Cartn_transf") => {
                            if pdb.scale.is_none() {
                                pdb.scale = Some(TransformationMatrix::identity());
                            }
                            #[allow(clippy::unwrap_used)]
                            parse_matrix(s, get_f64(&single.content, &context, None),pdb.scale.as_mut().unwrap(), &context).map(BoxedError::to_owned)
                        }
                        s if s.starts_with("database_PDB_matrix.origx") => {
                            if pdb.origx.is_none() {
                                pdb.origx = Some(TransformationMatrix::identity());
                            }
                            #[allow(clippy::unwrap_used)]
                            parse_matrix(s, get_f64(&single.content, &context, None),pdb.origx.as_mut().unwrap(), &context).map(BoxedError::to_owned)
                        }
                        s if s.starts_with("structs_ncs_oper.") => {
                            if s.ends_with("id") {
                                match get_usize(&single.content, &context, None) {
                                    Err(e) => Some(e.to_owned()),
                                    Ok(Some(id)) => {
                                        mtrix_id = Some(id);
                                        pdb.add_mtrix(MtriX::new(id, TransformationMatrix::identity(), true));
                                        None
                                    }
                                    Ok(None) => Some(BoxedError::new(
                                        ErrorLevel::InvalidatingError,
                                        "MtriX with missing ID",
                                        "If a MtriX id is given it should be a number not a missing value.",
                                        context.clone(),
                                    ))
                                }
                            } else {
                                mtrix_id.map_or_else(
                                    || Some(BoxedError::new(
                                        ErrorLevel::InvalidatingError,
                                        "MtriX matrix given without ID",
                                        "The MtriX ID (`_struct_ncs_oper.id`) should be given before any matrix information is given.",
                                        context.clone(),
                                        )),
                                    |id| {
                                        let context = context.clone();
                                        let mtrix = pdb.mtrix_mut().find(|m| m.serial_number == id).expect("Could not find the MtriX record with the previously found `_struct_ncs_oper.id`");
                                        if s.ends_with("code") {
                                            match get_text(&single.content, &context, None) {
                                                Ok(Some(t)) if t == "given" => {mtrix.contained = true; None},
                                                Ok(Some(t)) if t == "generate" => {mtrix.contained = false; None},
                                                Ok(Some(_)) => Some(BoxedError::new(
                                                    ErrorLevel::InvalidatingError,
                                                    "MtriX code invalid",
                                                    "Only the values 'generate' and 'given' are valid for `_struct_ncs_oper.code`.",
                                                    context.clone(),
                                                    )),
                                                _ => Some(BoxedError::new(
                                                    ErrorLevel::InvalidatingError,
                                                    "MtriX code invalid",
                                                    "The value for `_struct_ncs_oper.code` should be a textual value.",
                                                    context.clone(),
                                                    )),
                                            }
                                        } else if s.ends_with("details") {
                                            None // Ignore the details, it will not be saved somewhere
                                        } else {
                                            parse_matrix(s, get_f64(&single.content, &context, None),&mut mtrix.transformation, &context).map(BoxedError::to_owned)
                                        }
                                    }
                                )
                            }
                        }
                        s if s.starts_with("struct_conn.") => {
                            single_struct_conn.push((single.name.clone(), &single.content));
                            None
                        }
                        _ => None,
                    }
                    .map(|e| vec![e])
                }
            },
            Item::SaveFrame(_) => None,
        };
        if let Some(e) = result {
            combine_errors(&mut errors, e);
        }
    }

    if unit_cell != UnitCell::default() {
        pdb.unit_cell = Some(unit_cell);
    }

    if !single_struct_conn.is_empty() {
        let (header, row): (Vec<String>, Vec<&Value>) = single_struct_conn.into_iter().unzip();
        combine_errors(
            &mut errors,
            parse_bonds(&header, std::iter::once(row), options, &mut bonds),
        );
    }

    reshuffle_conformers(&mut pdb);
    combine_errors(
        &mut errors,
        add_bonds(&mut pdb, bonds, options.discard_hydrogens),
    );
    combine_errors(&mut errors, validate(&pdb));
    if errors.iter().any(|e| e.get_kind().is_error(options.level)) {
        Err(errors)
    } else {
        Ok((pdb, errors))
    }
}

/// Parse the name of this matrix defining line to find out the index it is pointing at and change that value in the given matrix.
fn parse_matrix<'a>(
    name: &str,
    value: Result<Option<f64>, BoxedError<'_, ErrorLevel>>,
    matrix: &mut TransformationMatrix,
    context: &'a Context,
) -> Option<BoxedError<'a, ErrorLevel>> {
    let get_index = |n| {
        name.chars().nth_back(n).map_or_else(|| Err(BoxedError::new(
                ErrorLevel::InvalidatingError,
                "Matrix definition too short",
                "This matrix definition item name is too short to contain the matrix indices.",
                context.clone(),
            )), |c| c.to_digit(10).map_or_else(|| Err(BoxedError::new(
                    ErrorLevel::InvalidatingError,
                    "Matrix item definition incorrect",
                    "There are no indices into the matrix. For example this is a valid name: `_database_PDB_matrix.origx[1][1]`",
                    context.clone(),
                )), |n| Ok((n - 1) as usize)))
    };
    match value {
        Ok(o) => {
            if let Some(value) = o {
                if name.matches('[').count() == 2 {
                    // Two sets of braces so a matrix line
                    let r = match get_index(4) {
                        Ok(o) => o,
                        Err(e) => return Some(e),
                    };
                    let c = match get_index(1) {
                        Ok(o) => o,
                        Err(e) => return Some(e),
                    };
                    matrix.matrix_mut()[r][c] = value;
                } else {
                    // One set of braces so a vector line
                    let r = match get_index(1) {
                        Ok(o) => o,
                        Err(e) => return Some(e),
                    };
                    matrix.matrix_mut()[r][3] = value;
                }
            }
            None // Ignore places where there is no value, assume it to be the default identity
        }
        Err(e) => Some(e.to_owned()),
    }
}

/// Flatten a Result of a Result with the same error type (#70142 is still unstable)
fn flatten_result<T, E>(value: Result<Result<T, E>, E>) -> Result<T, E> {
    match value {
        Ok(Ok(t)) => Ok(t),
        Ok(Err(e)) | Err(e) => Err(e),
    }
}

/// Parse a loop containing atomic data
fn parse_atoms(
    input: &Loop,
    pdb: &mut PDB,
    options: &ReadOptions,
) -> Option<Vec<BoxedError<'static, ErrorLevel>>> {
    #[derive(Eq, PartialEq)]
    /// The mode of a column
    enum Mode {
        /// A required column (has to be defined)
        Required,
        /// An optional column, if undefined it will have a default value
        Optional,
    }
    use Mode::{Optional, Required};

    /// Easily define all columns
    macro_rules! define_columns {
        ($($i:expr, $name:ident, $label:expr, $req:expr);+;) => {
            $(const $name: (usize, &str, Mode) = ($i, $label, $req);)+
            const COLUMNS: &[(Mode, &str)] = &[
                $(($req, $name.1)),+
            ];
        };
    }

    define_columns!(
        0,  ATOM_ALT_ID, "atom_site.label_alt_id", Optional;
        1,  ATOM_ANISOU_1_1, "_atom_site.aniso_U[1][1]", Optional;
        2,  ATOM_ANISOU_1_2, "_atom_site.aniso_U[1][2]", Optional;
        3,  ATOM_ANISOU_1_3, "_atom_site.aniso_U[1][3]", Optional;
        4,  ATOM_ANISOU_2_1, "_atom_site.aniso_U[2][1]", Optional;
        5,  ATOM_ANISOU_2_2, "_atom_site.aniso_U[2][2]", Optional;
        6,  ATOM_ANISOU_2_3, "_atom_site.aniso_U[2][3]", Optional;
        7,  ATOM_ANISOU_3_1, "_atom_site.aniso_U[3][1]", Optional;
        8,  ATOM_ANISOU_3_2, "_atom_site.aniso_U[3][2]", Optional;
        9,  ATOM_ANISOU_3_3, "_atom_site.aniso_U[3][3]", Optional;
        10, ATOM_ASYM_ID, "atom_site.label_asym_id", Required;
        11, ATOM_AUTH_ASYM_ID, "atom_site.auth_asym_id", Optional;
        12, ATOM_B, "atom_site.B_iso_or_equiv", Optional;
        13, ATOM_CHARGE, "atom_site.pdbx_formal_charge", Optional;
        14, ATOM_COMP_ID, "atom_site.label_comp_id", Required;
        15, ATOM_GROUP, "atom_site.group_PDB", Optional;
        16, ATOM_ID, "atom_site.id", Required;
        17, ATOM_INSERTION, "atom_site.pdbx_PDB_ins_code", Optional;
        18, ATOM_MODEL, "atom_site.pdbx_PDB_model_num", Optional;
        19, ATOM_NAME, "atom_site.label_atom_id", Required;
        20, ATOM_OCCUPANCY, "atom_site.occupancy", Optional;
        21, ATOM_SEQ_ID, "atom_site.label_seq_id", Required;
        22, ATOM_AUTH_SEQ_ID, "atom_site.auth_seq_id", Optional;
        23, ATOM_TYPE, "atom_site.type_symbol", Required;
        24, ATOM_X, "atom_site.Cartn_x", Optional; // These are theoretically optional, so maybe check for `fract_x/y/z` as backup provider of the position.
        25, ATOM_Y, "atom_site.Cartn_y", Optional;
        26, ATOM_Z, "atom_site.Cartn_z", Optional;
    );

    let positions_: Vec<Result<Option<usize>, BoxedError<'static, ErrorLevel>>> = COLUMNS
        .iter()
        .map(|tag| (input.header.iter().position(|t| t == tag.1), tag))
        .map(|(pos, tag)| match pos {
            Some(p) => Ok(Some(p)),
            None if tag.0 == Required => Err(BoxedError::new(
                ErrorLevel::InvalidatingError,
                "Missing column in coordinate atoms data loop",
                "The above column is missing",
                Context::show(tag.1).to_owned(),
            )),
            None => Ok(None),
        })
        .collect();

    let mut errors = positions_
        .iter()
        .filter_map(|i| i.clone().err())
        .collect::<Vec<_>>();

    if !errors.is_empty() {
        return Some(errors);
    }

    // Track atom IDs occurring multiple times to issue a warning (should be unique, except in non-macromolecules)
    let mut atom_ids: HashSet<String> = HashSet::new();
    let mut atom_ids_duplicated: HashSet<String> = HashSet::new();

    // Use a HashMap to cache the number of atoms in each model when generating atom serial numbers
    // -> this ensures serial numbers in the order defined in the file
    // Without this, calling model.atom_count() once per atom is very slow -
    // the changes to this file make the "read_write_pdbs" test go from 10.8s to 11.2s using the cache and over 25s without the cache!
    let mut model_atom_counts: HashMap<usize, usize> = HashMap::new();

    // The previous lines make sure that there is no error in the vector.
    #[allow(clippy::unwrap_used)]
    let positions: Vec<Option<usize>> = positions_.iter().map(|i| *i.as_ref().unwrap()).collect();
    let mut first_model_number: usize = 0;
    for (index, row) in input.data.iter().enumerate() {
        let values: Vec<Option<&Value>> = positions.iter().map(|i| i.map(|x| &row[x])).collect();
        let context = Context::show(format!("Main atomic data loop row: {index}"));

        /// Parse a column given the function to use and the column index
        macro_rules! parse_column {
            ($type:tt, $index:tt) => {
                if let Some(value) = values[$index.0] {
                    match $type(value, &context, Some($index.1)) {
                        Ok(t) => t,
                        Err(e) => {
                            errors.push(e.to_owned());
                            None
                        }
                    }
                } else {
                    None
                }
            };
        }

        // Early return cases
        let element = parse_column!(get_text, ATOM_TYPE).expect("Atom element should be provided");
        if options.discard_hydrogens & (element == "H") {
            continue;
        }
        let model_number = parse_column!(get_usize, ATOM_MODEL).unwrap_or(1);
        if options.only_first_model {
            if index == 0 {
                first_model_number = model_number;
            } else if model_number != first_model_number {
                break;
            }
        }

        // Parse remaining fields in the order they appear in the line
        let atom_type = parse_column!(get_text, ATOM_GROUP).unwrap_or_else(|| "ATOM".to_string());
        let name = parse_column!(get_text, ATOM_NAME).expect("Atom name should be provided");
        let id = parse_column!(get_text, ATOM_ID).expect("Atom ID should be provided");
        let residue_name =
            parse_column!(get_text, ATOM_COMP_ID).expect("Residue name should be provided");
        #[allow(clippy::cast_possible_wrap)]
        let residue_number = parse_column!(get_isize, ATOM_AUTH_SEQ_ID).unwrap_or_else(|| {
            parse_column!(get_isize, ATOM_SEQ_ID)
                .unwrap_or_else(|| pdb.total_residue_count() as isize)
        });
        let chain_name = parse_column!(get_text, ATOM_AUTH_ASYM_ID).unwrap_or_else(|| {
            parse_column!(get_text, ATOM_ASYM_ID).expect("Chain name should be provided")
        });
        let pos_x = parse_column!(get_f64, ATOM_X).unwrap_or(0.0);
        let pos_y = parse_column!(get_f64, ATOM_Y).unwrap_or(0.0);
        let pos_z = parse_column!(get_f64, ATOM_Z).unwrap_or(0.0);
        let occupancy = parse_column!(get_f64, ATOM_OCCUPANCY).unwrap_or(1.0);
        let b_factor = parse_column!(get_f64, ATOM_B).unwrap_or(1.0);
        let charge = parse_column!(get_isize, ATOM_CHARGE).unwrap_or(0);
        let alt_loc = parse_column!(get_text, ATOM_ALT_ID);
        let insertion_code = parse_column!(get_text, ATOM_INSERTION);
        let aniso_temp = [
            [
                parse_column!(get_f64, ATOM_ANISOU_1_1),
                parse_column!(get_f64, ATOM_ANISOU_1_2),
                parse_column!(get_f64, ATOM_ANISOU_1_3),
            ],
            [
                parse_column!(get_f64, ATOM_ANISOU_2_1),
                parse_column!(get_f64, ATOM_ANISOU_2_2),
                parse_column!(get_f64, ATOM_ANISOU_2_3),
            ],
            [
                parse_column!(get_f64, ATOM_ANISOU_3_1),
                parse_column!(get_f64, ATOM_ANISOU_3_2),
                parse_column!(get_f64, ATOM_ANISOU_3_3),
            ],
        ];

        let aniso = if aniso_temp
            .iter()
            .flat_map(|l| l.iter())
            .all(Option::is_some)
        {
            #[allow(clippy::unwrap_used)]
            Some([
                [
                    aniso_temp[0][0].unwrap(),
                    aniso_temp[0][1].unwrap(),
                    aniso_temp[0][2].unwrap(),
                ],
                [
                    aniso_temp[1][0].unwrap(),
                    aniso_temp[1][1].unwrap(),
                    aniso_temp[1][2].unwrap(),
                ],
                [
                    aniso_temp[2][0].unwrap(),
                    aniso_temp[2][1].unwrap(),
                    aniso_temp[2][2].unwrap(),
                ],
            ])
        } else if aniso_temp
            .iter()
            .flat_map(|l| l.iter())
            .any(Option::is_some)
        {
            errors.push(BoxedError::new(
                ErrorLevel::StrictWarning,
                "Atom aniso U definition incomplete",
                "For a valid anisotropic temperature factor definition all columns (1,1 up to and including 3,3) have to be defined.",
                context.clone(),
            ));
            None
        } else {
            None
        };

        let model = unsafe {
            // I could not find a way to make the borrow checker happy, but if no item
            // could be found the borrow should have been ended and as such safe for mutating
            // in the second branch.
            let pdb_pointer: *mut PDB = pdb;
            (*pdb_pointer)
                .models_mut()
                .find(|m| m.serial_number() == model_number)
                .unwrap_or_else(|| {
                    (*pdb_pointer).add_model(Model::new(model_number));
                    #[allow(clippy::unwrap_used)]
                    (*pdb_pointer).models_mut().next_back().unwrap()
                })
        };
        let current_model_atom_count = if let Some(c) = model_atom_counts.get(&model_number) {
            *c
        } else {
            // cache value
            let c = model.atom_count();
            model_atom_counts.insert(model_number, c);
            c
        };

        let mut hetero = false;
        if atom_type == "ATOM" {
            hetero = false;
        } else if atom_type == "HETATM" {
            hetero = true;
        } else {
            errors.push(BoxedError::new(
                ErrorLevel::InvalidatingError,
                "Atom type not correct",
                "The atom type should be ATOM or HETATM",
                context.clone(),
            ));
        }
        if let Some(mut atom) = Atom::new(
            hetero,
            current_model_atom_count, // serial number -> increments in same order as atom definitions in file
            id,
            name,
            pos_x,
            pos_y,
            pos_z,
            occupancy,
            b_factor,
            element,
            charge,
        ) {
            if let Some(matrix) = aniso {
                atom.set_anisotropic_temperature_factors(matrix);
            }

            let id = atom.id();
            if !atom_ids.insert(id.to_string()) {
                atom_ids_duplicated.insert(id.to_string());
            }

            model_atom_counts.insert(model_number, current_model_atom_count + 1);

            model.add_atom(
                atom,
                chain_name,
                (residue_number, insertion_code.as_deref()),
                (residue_name, alt_loc.as_deref()),
            );
        } else {
            errors.push(BoxedError::new(
                ErrorLevel::InvalidatingError,
                "Atom definition incorrect",
                "The atom name and element should only contain valid characters.",
                context.clone(),
            ));
        }
    }
    if !atom_ids_duplicated.is_empty() {
        errors.push(BoxedError::new(
            ErrorLevel::LooseWarning,
            "Duplicated atom IDs",
            format!(
                "{} atom IDs occurred more than once",
                atom_ids_duplicated.len()
            ),
            Context::none(),
        ));
    }
    if errors.is_empty() {
        None
    } else {
        Some(errors)
    }
}

/// Parse the bonds (`_struct_conn`), given as the column names and the rows.
/// The chain and residue serial number are taken from the author defined columns if available,
/// the same as for the atoms (see [`parse_atoms`]).
fn parse_bonds<'a>(
    header: &[String],
    rows: impl Iterator<Item = Vec<&'a Value>>,
    options: &ReadOptions,
    bonds: &mut Vec<BondRecord>,
) -> Vec<BoxedError<'static, ErrorLevel>> {
    let mut errors = Vec::new();
    if options.only_atomic_coords {
        return errors;
    }
    let column = |name: &str| header.iter().position(|h| h == name);
    let Some(type_column) = column("struct_conn.conn_type_id") else {
        return vec![BoxedError::new(
            ErrorLevel::InvalidatingError,
            "Missing column in bond data",
            "The above column is missing",
            Context::default()
                .lines(0, "struct_conn.conn_type_id")
                .to_owned(),
        )];
    };
    let partner_columns = |n: usize| {
        [
            format!("struct_conn.ptnr{n}_auth_asym_id"),
            format!("struct_conn.ptnr{n}_label_asym_id"),
            format!("struct_conn.ptnr{n}_auth_seq_id"),
            format!("struct_conn.ptnr{n}_label_seq_id"),
            format!("struct_conn.pdbx_ptnr{n}_PDB_ins_code"),
            format!("struct_conn.ptnr{n}_label_comp_id"),
            format!("struct_conn.pdbx_ptnr{n}_label_alt_id"),
            format!("struct_conn.ptnr{n}_label_atom_id"),
            format!("struct_conn.ptnr{n}_symmetry"),
        ]
        .map(|name| column(&name))
    };
    let columns = [partner_columns(1), partner_columns(2)];

    for (index, row) in rows.enumerate() {
        let context = Context::default()
            .lines(0, format!("Bond data loop (_struct_conn) row: {index}"))
            .to_owned();
        let text = |column: Option<usize>| {
            column.and_then(|c| get_text(row[c], &context, None).ok().flatten())
        };
        let mut number = |column: Option<usize>| {
            column.and_then(|c| match get_isize(row[c], &context, Some(&header[c])) {
                Ok(n) => n,
                Err(e) => {
                    errors.push(e.to_owned());
                    None
                }
            })
        };
        let mut partners = columns.iter().map(
            |&[auth_chain, chain, auth_residue, residue, insertion, conformer, alt_loc, atom, symmetry]| {
                Some(BondPartner {
                    chain: text(auth_chain).or_else(|| text(chain))?,
                    residue: (
                        number(auth_residue).or_else(|| number(residue))?,
                        text(insertion),
                    ),
                    conformer: (text(conformer)?, text(alt_loc)),
                    atom: text(atom)?,
                    symmetry: text(symmetry),
                })
            },
        );
        let (Some(Some(first)), Some(Some(second))) = (partners.next(), partners.next()) else {
            errors.push(BoxedError::new(
                ErrorLevel::InvalidatingError,
                "Incomplete bond",
                "The chain, residue serial number, residue name, and atom name have to be given for both atoms of a bond.",
                context,
            ));
            continue;
        };
        let Some(bond) = text(Some(type_column))
            .as_deref()
            .and_then(Bond::from_mmcif)
        else {
            errors.push(BoxedError::new(
                ErrorLevel::GeneralWarning,
                "Unknown bond type",
                "This bond is skipped as its type (`_struct_conn.conn_type_id`) is not known.",
                context,
            ));
            continue;
        };
        let parse = if bond == Bond::Disulfide {
            options.parsing_level.ssbond
        } else {
            options.parsing_level.link
        };
        if parse {
            bonds.push(BondRecord {
                context,
                partners: (first, second),
                bond: Some(bond),
            });
        }
    }
    errors
}

/// Get the Textual content of the value, if available
#[allow(clippy::unnecessary_wraps)] // To make all the functions return the same type
fn get_text<'a>(
    value: &Value,
    _context: &'a Context,
    _column: Option<&str>,
) -> Result<Option<String>, BoxedError<'a, ErrorLevel>> {
    match value {
        Value::Text(t) => Ok(Some(t.clone())),
        Value::Inapplicable | Value::Unknown => Ok(None),
        Value::Numeric(n) => Ok(Some(format!("{n}"))),
        Value::NumericWithUncertainty(n, u) => Ok(Some(format!("{n}({u})"))),
    }
}

/// Get the Numeric content of the value, if available, it also fails on `NumericWithUncertainty`
fn get_f64<'a>(
    value: &Value,
    context: &'a Context,
    column: Option<&str>,
) -> Result<Option<f64>, BoxedError<'a, ErrorLevel>> {
    match value {
        Value::Numeric(num) => Ok(Some(*num)),
        Value::Inapplicable | Value::Unknown => Ok(None),
        _ => Err(BoxedError::new(
            ErrorLevel::InvalidatingError,
            "Not a number",
            column.map_or(String::new(), |v| {
                format!("The '{v}' column should contain a number.")
            }),
            context.clone(),
        )),
    }
}

/// Get the Numeric content of the value, if available, as a usize
fn get_usize<'a>(
    value: &Value,
    context: &'a Context,
    column: Option<&str>,
) -> Result<Option<usize>, BoxedError<'a, ErrorLevel>> {
    flatten_result(get_f64(value, context, column).map(|result| {
        result.map_or(Ok(None), |num| {
            if (0.0..usize::MAX as f64).contains(&num) && num.trunc() == num {
                Ok(Some(num as usize))
            } else {
                Err(BoxedError::new(
                    ErrorLevel::InvalidatingError,
                    "Not an unsigned integer",
                    column.map_or(String::new(), |v| {
                        format!("The '{v}' column should contain an unsigned integer.")
                    }),
                    context.clone(),
                ))
            }
        })
    }))
}

/// Get the Numeric content of the value, if available, as an isize
fn get_isize<'a>(
    value: &Value,
    context: &'a Context,
    column: Option<&str>,
) -> Result<Option<isize>, BoxedError<'a, ErrorLevel>> {
    flatten_result(get_f64(value, context, column).map(|result| {
        result.map_or(Ok(None), |num| {
            if (isize::MIN as f64..isize::MAX as f64).contains(&num) && num.trunc() == num {
                Ok(Some(num as isize))
            } else {
                Err(BoxedError::new(
                    ErrorLevel::InvalidatingError,
                    "Not an integer",
                    column.map_or(String::new(), |v| {
                        format!("The '{v}' column should a singed integer.")
                    }),
                    context.clone(),
                ))
            }
        })
    }))
}
