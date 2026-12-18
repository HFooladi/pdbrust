//! The `parallel` feature: structure files are read on several threads.

#![cfg(feature = "parallel")]

use pdbrust::parallel::{map_structure_files, parse_structure_files};
use pdbrust::{PdbError, parse_structure_file};

const FILES: [&str; 6] = [
    "examples/pdb_files/1UBQ.pdb",
    "examples/pdb_files/1CRN.cif",
    "examples/pdb_files/8HM2.pdb",
    "examples/pdb_files/2GB1.cif",
    "examples/pdb_files/1HSG.pdb",
    "examples/pdb_files/1L2Y.pdb",
];

#[test]
fn files_are_parsed_as_one_by_one_and_in_the_order_given() {
    let parsed = parse_structure_files(&FILES);
    assert_eq!(parsed.len(), FILES.len());
    for (path, result) in FILES.iter().zip(&parsed) {
        let expected = parse_structure_file(path).unwrap();
        let structure = result.as_ref().unwrap();
        assert_eq!(structure.atoms.len(), expected.atoms.len(), "{path}");
        assert_eq!(structure.models.len(), expected.models.len(), "{path}");
        assert_eq!(structure.atoms[0].x, expected.atoms[0].x, "{path}");
    }
}

#[test]
fn a_file_that_fails_does_not_stop_the_others() {
    let paths = [FILES[0], "examples/pdb_files/does_not_exist.pdb", FILES[2]];
    let parsed = parse_structure_files(&paths);
    assert!(parsed[0].is_ok());
    assert!(matches!(parsed[1], Err(PdbError::IoError(_))));
    assert!(parsed[2].is_ok());
}

#[test]
fn a_function_is_applied_to_each_structure() {
    let counts = map_structure_files(&FILES, |structure| structure.atoms.len());
    let expected: Vec<usize> = FILES
        .iter()
        .map(|path| parse_structure_file(path).unwrap().atoms.len())
        .collect();
    let counts: Vec<usize> = counts.into_iter().map(Result::unwrap).collect();
    assert_eq!(counts, expected);
}

#[test]
fn owned_paths_and_an_empty_list_are_accepted() {
    let paths: Vec<std::path::PathBuf> = FILES.iter().map(Into::into).collect();
    assert_eq!(parse_structure_files(&paths).len(), FILES.len());
    let none: [&str; 0] = [];
    assert!(parse_structure_files(&none).is_empty());
}

#[cfg(feature = "gzip")]
#[test]
fn gzip_files_are_read_by_their_extension() {
    use std::io::Write;

    let dir = std::env::temp_dir().join(format!("pdbrust_parallel_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let gz = dir.join("1UBQ.pdb.gz");
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(&gz).unwrap(),
        flate2::Compression::default(),
    );
    encoder
        .write_all(&std::fs::read(FILES[0]).unwrap())
        .unwrap();
    encoder.finish().unwrap();

    let paths = [gz.clone(), FILES[0].into()];
    let parsed = parse_structure_files(&paths);
    let (packed, plain) = (parsed[0].as_ref().unwrap(), parsed[1].as_ref().unwrap());
    assert_eq!(packed.atoms.len(), plain.atoms.len());
    std::fs::remove_dir_all(&dir).unwrap();
}
