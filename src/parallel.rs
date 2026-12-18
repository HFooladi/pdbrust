//! Reading many structure files on several threads (feature `parallel`).
//!
//! The functions here read each file on a thread of the Rayon thread pool and
//! return the results in the order the paths were given. One file that cannot
//! be read does not stop the others: each file has its own `Result`.
//!
//! Nothing else in the library is parallel; a single structure is always
//! processed on the calling thread.
//!
//! # Examples
//!
//! ```ignore
//! use pdbrust::parallel::{map_structure_files, parse_structure_files};
//!
//! let paths = ["1ubq.pdb", "4hhb.cif", "pdb1crn.ent.gz"];
//!
//! // Keep every structure in memory
//! for (path, result) in paths.iter().zip(parse_structure_files(&paths)) {
//!     match result {
//!         Ok(structure) => println!("{path}: {} atoms", structure.atoms.len()),
//!         Err(error) => eprintln!("{path}: {error}"),
//!     }
//! }
//!
//! // Or keep only what is needed from each, which uses far less memory
//! let atom_counts = map_structure_files(&paths, |structure| structure.atoms.len());
//! ```
//!
//! The number of threads is Rayon's: all cores by default, or the value of
//! `RAYON_NUM_THREADS`, or that of a thread pool the call is made inside.

use crate::core::PdbStructure;
use crate::error::PdbError;
use rayon::prelude::*;
use std::path::Path;

/// Reads one file; `.gz` files are decompressed if the `gzip` feature is on.
fn parse_one(path: &Path) -> Result<PdbStructure, PdbError> {
    #[cfg(feature = "gzip")]
    {
        let is_gzip = path
            .extension()
            .is_some_and(|extension| extension.eq_ignore_ascii_case("gz"));
        if is_gzip {
            return crate::parser::parse_gzip_structure_file(path);
        }
    }
    crate::parser::parse_structure_file(path)
}

/// Parses structure files in parallel.
///
/// The format of each file (PDB or mmCIF) is detected as in
/// [`parse_structure_file`](crate::parse_structure_file). With the `gzip`
/// feature, files whose name ends in `.gz` are decompressed.
///
/// Returns one result per path, in the order of `paths`.
///
/// Every structure is kept in memory at once. For many files, prefer
/// [`map_structure_files`], which keeps only what the function returns.
pub fn parse_structure_files<P>(paths: &[P]) -> Vec<Result<PdbStructure, PdbError>>
where
    P: AsRef<Path> + Sync,
{
    map_structure_files(paths, |structure| structure)
}

/// Parses structure files in parallel and applies `function` to each.
///
/// `function` runs on the thread that parsed the file, and the structure is
/// dropped when it returns, so memory use stays at one structure per thread.
///
/// Returns one result per path, in the order of `paths`: the value `function`
/// returned, or the error if the file could not be parsed.
///
/// # Examples
///
/// ```ignore
/// use pdbrust::parallel::map_structure_files;
///
/// let residues = map_structure_files(&paths, |structure| structure.get_num_residues());
/// ```
pub fn map_structure_files<P, T, F>(paths: &[P], function: F) -> Vec<Result<T, PdbError>>
where
    P: AsRef<Path> + Sync,
    T: Send,
    F: Fn(PdbStructure) -> T + Sync,
{
    paths
        .par_iter()
        .map(|path| parse_one(path.as_ref()).map(&function))
        .collect()
}
