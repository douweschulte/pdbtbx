#![allow(deprecated)] // Keep exporting them until fully removed

pub use general::open;
#[cfg(feature = "compression")]
pub use general::open_gz;
pub use mmcif::{open_mmcif, open_mmcif_bufread, open_mmcif_raw};
pub use pdb::{open_pdb, open_pdb_raw};
pub use read_options::{Format, ReadOptions};

/// Explicit bonds in mmCIF/PDB files
mod bonds;
/// Give a high level interface for users
mod general;
/// Parse mmCIF/PDBx files
mod mmcif;
/// Read options
mod read_options;

/// Parse PDB files
mod pdb;
