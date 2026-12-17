//! A calcium ion has the atom name `CA`, like an alpha carbon. It is told apart
//! by its element, or by its residue name where the element column is empty.

#![cfg(feature = "analysis")]

use pdbrust::{PdbStructure, parse_pdb_string};

const WITH_ELEMENT: &str = "\
ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 10.00           N  
ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00 10.00           C  
ATOM      3  C   ALA A   1      10.559   5.739  -4.123  1.00 10.00           C  
ATOM      4  O   ALA A   1       9.415   6.169  -4.250  1.00 10.00           O  
ATOM      5  N   GLY A   2      10.935   4.971  -3.104  1.00 12.00           N  
ATOM      6  CA  GLY A   2      10.012   4.578  -2.046  1.00 12.00           C  
ATOM      7  C   GLY A   2      10.455   3.305  -1.340  1.00 12.00           C  
ATOM      8  O   GLY A   2      11.640   2.974  -1.322  1.00 12.00           O  
TER       9      GLY A   2                                                      
HETATM   10 CA    CA A 101      20.000  20.000  20.000  1.00 30.00          CA  
END
";

fn with_element() -> PdbStructure {
    parse_pdb_string(WITH_ELEMENT).unwrap()
}

/// The same file as written before the element column existed.
fn without_element() -> PdbStructure {
    let text: String = WITH_ELEMENT
        .lines()
        .map(|line| {
            if line.starts_with("ATOM") || line.starts_with("HETATM") {
                format!("{}\n", &line[..66])
            } else {
                format!("{line}\n")
            }
        })
        .collect();
    parse_pdb_string(&text).unwrap()
}

#[test]
fn a_calcium_ion_is_not_an_alpha_carbon() {
    for structure in [with_element(), without_element()] {
        let alpha: Vec<_> = structure
            .atoms
            .iter()
            .filter(|a| a.is_alpha_carbon())
            .map(|a| a.serial)
            .collect();
        assert_eq!(alpha, [2, 6]);
    }
}

#[test]
fn residue_descriptors_leave_the_ion_out() {
    for structure in [with_element(), without_element()] {
        assert_eq!(structure.count_ca_residues(), 2);
        let composition = structure.aa_composition();
        assert_eq!(composition.len(), 2);
        assert!(!composition.contains_key("CA"));
        assert_eq!(structure.distance_matrix_ca().len(), 2);
        assert_eq!(structure.contact_map_ca(8.0).len(), 2);
        assert_eq!(structure.b_factor_mean_ca(), 11.0);
        assert!(structure.max_ca_distance() < 4.0, "the ion is 25 A away");
        assert!(structure.radius_of_gyration() < 2.0);
        let ((_, x_max), _, _) = structure.ca_bounding_box();
        assert!(x_max < 12.0);
    }
}

#[test]
fn alpha_carbon_filters_leave_the_ion_out() {
    let structure = with_element();
    assert_eq!(structure.get_ca_coords(None).len(), 2);
    assert_eq!(structure.get_ca_atoms(Some("A")).len(), 2);
    assert_eq!(structure.keep_only_ca().atoms.len(), 2);
    // Asking for the name still returns all three atoms.
    assert_eq!(structure.select("name CA").unwrap().atoms.len(), 3);
}

#[cfg(feature = "geometry")]
#[test]
fn alpha_carbon_comparisons_leave_the_ion_out() {
    use pdbrust::geometry::AtomSelection;

    let reference = with_element();
    let mut moved = with_element();
    let ion = moved.atoms.iter_mut().find(|a| a.is_hetatm).unwrap();
    ion.x += 10.0;

    assert!(moved.rmsd_to(&reference).unwrap() < 1e-9);
    let backbone = moved
        .rmsd_to_with_selection(&reference, AtomSelection::Backbone)
        .unwrap();
    assert!(backbone < 1e-9);
    // With every atom the ion is included, so its move shows.
    let all = moved
        .rmsd_to_with_selection(&reference, AtomSelection::AllAtoms)
        .unwrap();
    assert!(all > 1.0);
    assert_eq!(moved.per_residue_lddt_to(&reference).unwrap().len(), 2);
}
