//! Steric clash detection for protein-ligand complexes.
//!
//! This module implements van der Waals-based clash detection following
//! the PoseBusters methodology.

use super::CLASH_VDW_MULTIPLIER;
use super::radii::{
    covalent_radius, is_hydrogen_element, is_inorganic_cofactor, min_contact_distance,
    min_covalent_contact_distance, vdw_radius,
};
use crate::records::Atom;
use crate::spatial::CellGrid;

/// Represents a steric clash between two atoms.
///
/// A clash occurs when two non-bonded atoms are closer than the expected
/// minimum distance based on their van der Waals radii.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomClash {
    /// Serial number of the protein/receptor atom.
    pub protein_atom_serial: i32,
    /// Serial number of the ligand atom.
    pub ligand_atom_serial: i32,
    /// Chain ID of the protein atom.
    pub protein_chain_id: String,
    /// Residue name of the protein atom.
    pub protein_residue_name: String,
    /// Residue sequence number of the protein atom.
    pub protein_residue_seq: i32,
    /// Atom name of the protein atom.
    pub protein_atom_name: String,
    /// Element of the protein atom.
    pub protein_element: String,
    /// Atom name of the ligand atom.
    pub ligand_atom_name: String,
    /// Element of the ligand atom.
    pub ligand_element: String,
    /// Actual distance between atoms in Angstroms.
    pub distance: f64,
    /// Expected minimum distance (0.75 × sum of vdW radii).
    pub expected_min_distance: f64,
    /// Severity ratio: expected_min_distance / distance.
    /// Higher values indicate more severe clashes.
    pub severity: f64,
}

impl AtomClash {
    /// Create a new AtomClash from two atoms and their distance.
    pub fn new(
        protein_atom: &Atom,
        ligand_atom: &Atom,
        distance: f64,
        expected_min_distance: f64,
    ) -> Self {
        Self {
            protein_atom_serial: protein_atom.serial,
            ligand_atom_serial: ligand_atom.serial,
            protein_chain_id: protein_atom.chain_id.clone(),
            protein_residue_name: protein_atom.residue_name.clone(),
            protein_residue_seq: protein_atom.residue_seq,
            protein_atom_name: protein_atom.name.clone(),
            protein_element: protein_atom.element.clone(),
            ligand_atom_name: ligand_atom.name.clone(),
            ligand_element: ligand_atom.element.clone(),
            distance,
            expected_min_distance,
            severity: expected_min_distance / distance,
        }
    }
}

/// Detect steric clashes between ligand atoms and protein atoms.
///
/// Uses van der Waals radii to determine the expected minimum distance
/// between atom pairs. A clash is detected when the actual distance is
/// less than `CLASH_VDW_MULTIPLIER` (0.75) times the sum of vdW radii.
///
/// # Arguments
///
/// * `ligand_atoms` - Atoms belonging to the ligand
/// * `protein_atoms` - Atoms belonging to the protein
/// * `connected_pairs` - Set of (serial1, serial2) pairs that are bonded
///   (used to exclude covalent ligands)
///
/// # Returns
///
/// A vector of `AtomClash` structs describing each detected clash.
pub fn detect_clashes(
    ligand_atoms: &[&Atom],
    protein_atoms: &[&Atom],
    connected_pairs: &std::collections::HashSet<(i32, i32)>,
) -> Vec<AtomClash> {
    let ligand = heavy_atoms(ligand_atoms);
    let protein = heavy_atoms(protein_atoms);
    // No pair farther apart than this can clash.
    let reach =
        (largest(&ligand, vdw_radius) + largest(&protein, vdw_radius)) * CLASH_VDW_MULTIPLIER;
    let near = Neighbours::new(&protein, reach, ligand.len());
    let mut clashes = Vec::new();

    for lig_atom in &ligand {
        for index in near.of(lig_atom) {
            let prot_atom = protein[index];
            // Skip if atoms are bonded (covalent ligand case)
            if is_bonded(lig_atom.serial, prot_atom.serial, connected_pairs) {
                continue;
            }

            let distance = calculate_distance(lig_atom, prot_atom);

            // Calculate expected minimum distance
            let expected_min =
                min_contact_distance(&lig_atom.element, &prot_atom.element, CLASH_VDW_MULTIPLIER);

            // Check for clash
            if distance < expected_min {
                clashes.push(AtomClash::new(prot_atom, lig_atom, distance, expected_min));
            }
        }
    }

    // Sort clashes by severity (most severe first)
    clashes.sort_by(|a, b| {
        b.severity
            .partial_cmp(&a.severity)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    clashes
}

/// Detect clashes between ligand atoms and cofactor/other HETATM atoms.
///
/// Uses the same methodology as protein clash detection but distinguishes
/// between organic cofactors (0.75 × sum of van der Waals radii) and inorganic
/// cofactors such as metal ions (0.75 × sum of covalent radii). Hydrogens are
/// left out.
///
/// # Arguments
///
/// * `ligand_atoms` - Atoms belonging to the ligand being evaluated
/// * `cofactor_atoms` - Other HETATM atoms (excluding water and the ligand itself)
/// * `connected_pairs` - Set of (serial1, serial2) pairs that are bonded
///
/// # Returns
///
/// A vector of `AtomClash` structs describing each detected clash.
pub fn detect_cofactor_clashes(
    ligand_atoms: &[&Atom],
    cofactor_atoms: &[&Atom],
    connected_pairs: &std::collections::HashSet<(i32, i32)>,
) -> Vec<AtomClash> {
    let ligand = heavy_atoms(ligand_atoms);
    let cofactor = heavy_atoms(cofactor_atoms);
    // No pair farther apart than this can clash, whichever radii apply.
    let either = |element: &str| vdw_radius(element).max(covalent_radius(element));
    let reach = (largest(&ligand, either) + largest(&cofactor, either)) * CLASH_VDW_MULTIPLIER;
    let near = Neighbours::new(&cofactor, reach, ligand.len());
    let mut clashes = Vec::new();

    for lig_atom in &ligand {
        for index in near.of(lig_atom) {
            let cof_atom = cofactor[index];
            // Skip if atoms are bonded
            if is_bonded(lig_atom.serial, cof_atom.serial, connected_pairs) {
                continue;
            }

            let distance = calculate_distance(lig_atom, cof_atom);

            // As in PoseBusters: covalent radii for inorganic cofactors (metal
            // ions, halides, sulfate and the like), because coordination
            // brings them closer than van der Waals contact; van der Waals
            // radii for organic cofactors.
            let expected_min = if is_inorganic_cofactor(&cof_atom.element, &cof_atom.residue_name) {
                min_covalent_contact_distance(
                    &lig_atom.element,
                    &cof_atom.element,
                    CLASH_VDW_MULTIPLIER,
                )
            } else {
                min_contact_distance(&lig_atom.element, &cof_atom.element, CLASH_VDW_MULTIPLIER)
            };

            if distance < expected_min {
                clashes.push(AtomClash::new(cof_atom, lig_atom, distance, expected_min));
            }
        }
    }

    // Sort by severity
    clashes.sort_by(|a, b| {
        b.severity
            .partial_cmp(&a.severity)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    clashes
}

/// The atoms that are not hydrogens, in the order given.
fn heavy_atoms<'a>(atoms: &[&'a Atom]) -> Vec<&'a Atom> {
    atoms.iter().copied().filter(|a| !is_hydrogen(a)).collect()
}

/// The largest radius among the atoms' elements, 0 for no atoms. Each
/// distinct element is looked up once.
fn largest(atoms: &[&Atom], radius: impl Fn(&str) -> f64) -> f64 {
    let mut seen: Vec<&str> = Vec::new();
    let mut largest = 0.0_f64;
    for atom in atoms {
        if !seen.contains(&atom.element.as_str()) {
            seen.push(&atom.element);
            largest = largest.max(radius(&atom.element));
        }
    }
    largest
}

/// Number of atom pairs from which the clash search goes through a grid.
const GRID_FROM_PAIRS: usize = 50_000;

/// Finds the atoms of a set that may lie within `reach` of an atom, without
/// testing every atom of the set.
struct Neighbours {
    grid: Option<CellGrid>,
    len: usize,
}

impl Neighbours {
    /// `searches` is the number of atoms whose neighbours will be asked for.
    /// With few pairs in all, every pair is tested: building the grid would
    /// cost more.
    fn new(atoms: &[&Atom], reach: f64, searches: usize) -> Self {
        let grid = if atoms.len().saturating_mul(searches) >= GRID_FROM_PAIRS {
            let points = atoms.iter().enumerate().map(|(i, a)| (i, [a.x, a.y, a.z]));
            CellGrid::new(points, reach)
        } else {
            None
        };
        Self {
            grid,
            len: atoms.len(),
        }
    }

    /// Indices, in increasing order, of every atom of the set within `reach`
    /// of `atom`, and possibly of some farther away. Every index when no grid
    /// could be built.
    fn of(&self, atom: &Atom) -> Vec<usize> {
        match &self.grid {
            Some(grid) => {
                let mut found = Vec::new();
                grid.for_each_near(&[atom.x, atom.y, atom.z], |index| found.push(index));
                found.sort_unstable();
                found
            }
            None => (0..self.len).collect(),
        }
    }
}

/// Find the minimum distance between any ligand atom and any protein atom.
///
/// # Arguments
///
/// * `ligand_atoms` - Atoms belonging to the ligand
/// * `protein_atoms` - Atoms belonging to the protein
///
/// # Returns
///
/// The minimum distance in Angstroms, or `f64::INFINITY` if either set is empty.
pub fn find_min_distance(ligand_atoms: &[&Atom], protein_atoms: &[&Atom]) -> f64 {
    let ligand = heavy_atoms(ligand_atoms);
    let protein = heavy_atoms(protein_atoms);
    // The smallest distance is the root of the smallest squared distance.
    let mut min_sq = f64::INFINITY;

    for lig_atom in &ligand {
        for prot_atom in &protein {
            let dx = lig_atom.x - prot_atom.x;
            let dy = lig_atom.y - prot_atom.y;
            let dz = lig_atom.z - prot_atom.z;
            let distance_sq = dx * dx + dy * dy + dz * dz;
            if distance_sq < min_sq {
                min_sq = distance_sq;
            }
        }
    }

    min_sq.sqrt()
}

/// Whether an atom is a hydrogen (or deuterium). The checks leave hydrogens
/// out, as PoseBusters does. Where the file gives no element, the atom name
/// decides.
pub(crate) fn is_hydrogen(atom: &Atom) -> bool {
    if atom.element.trim().is_empty() {
        atom.name
            .trim_start_matches(|c: char| c.is_ascii_digit() || c == ' ')
            .starts_with(['H', 'D'])
    } else {
        is_hydrogen_element(&atom.element)
    }
}

#[inline]
fn calculate_distance(atom1: &Atom, atom2: &Atom) -> f64 {
    let dx = atom1.x - atom2.x;
    let dy = atom1.y - atom2.y;
    let dz = atom1.z - atom2.z;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Check if two atoms are bonded based on CONECT records.
#[inline]
fn is_bonded(
    serial1: i32,
    serial2: i32,
    connected_pairs: &std::collections::HashSet<(i32, i32)>,
) -> bool {
    connected_pairs.contains(&(serial1, serial2)) || connected_pairs.contains(&(serial2, serial1))
}

/// Get the radius for volume calculations (scaled vdW radius).
pub fn get_volume_radius(element: &str, scale: f64) -> f64 {
    vdw_radius(element) * scale
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_test_atom(
        serial: i32,
        x: f64,
        y: f64,
        z: f64,
        element: &str,
        residue_name: &str,
    ) -> Atom {
        Atom {
            serial,
            name: "C".to_string(),
            alt_loc: None,
            residue_name: residue_name.to_string(),
            chain_id: "A".to_string(),
            residue_seq: 1,
            ins_code: None,
            is_hetatm: false,
            x,
            y,
            z,
            occupancy: 1.0,
            temp_factor: 20.0,
            element: element.to_string(),
        }
    }

    #[test]
    fn test_atom_clash_creation() {
        let prot_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C", "ALA");
        let lig_atom = create_test_atom(2, 2.0, 0.0, 0.0, "C", "LIG");

        let clash = AtomClash::new(&prot_atom, &lig_atom, 2.0, 2.55);

        assert_eq!(clash.protein_atom_serial, 1);
        assert_eq!(clash.ligand_atom_serial, 2);
        assert_eq!(clash.distance, 2.0);
        assert_eq!(clash.expected_min_distance, 2.55);
        assert!((clash.severity - 1.275).abs() < 1e-10); // 2.55 / 2.0
    }

    #[test]
    fn test_detect_clashes_no_clash() {
        let prot_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C", "ALA");
        let lig_atom = create_test_atom(2, 5.0, 0.0, 0.0, "C", "LIG"); // 5 Å apart

        let prot_atoms: Vec<&Atom> = vec![&prot_atom];
        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let connected = std::collections::HashSet::new();

        let clashes = detect_clashes(&lig_atoms, &prot_atoms, &connected);

        assert!(clashes.is_empty());
    }

    #[test]
    fn test_detect_clashes_with_clash() {
        let prot_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C", "ALA");
        let lig_atom = create_test_atom(2, 2.0, 0.0, 0.0, "C", "LIG"); // 2 Å apart

        // C-C expected min: (1.70 + 1.70) * 0.75 = 2.55 Å
        // 2.0 < 2.55, so this should be a clash

        let prot_atoms: Vec<&Atom> = vec![&prot_atom];
        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let connected = std::collections::HashSet::new();

        let clashes = detect_clashes(&lig_atoms, &prot_atoms, &connected);

        assert_eq!(clashes.len(), 1);
        assert!((clashes[0].distance - 2.0).abs() < 1e-10);
    }

    #[test]
    fn test_detect_clashes_skip_bonded() {
        let prot_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C", "ALA");
        let lig_atom = create_test_atom(2, 1.5, 0.0, 0.0, "C", "LIG"); // Very close but bonded

        let prot_atoms: Vec<&Atom> = vec![&prot_atom];
        let lig_atoms: Vec<&Atom> = vec![&lig_atom];

        let mut connected = std::collections::HashSet::new();
        connected.insert((1, 2)); // Mark as bonded

        let clashes = detect_clashes(&lig_atoms, &prot_atoms, &connected);

        assert!(clashes.is_empty());
    }

    #[test]
    fn test_find_min_distance() {
        let prot_atom1 = create_test_atom(1, 0.0, 0.0, 0.0, "C", "ALA");
        let prot_atom2 = create_test_atom(2, 10.0, 0.0, 0.0, "C", "ALA");
        let lig_atom = create_test_atom(3, 3.0, 0.0, 0.0, "C", "LIG");

        let prot_atoms: Vec<&Atom> = vec![&prot_atom1, &prot_atom2];
        let lig_atoms: Vec<&Atom> = vec![&lig_atom];

        let min_dist = find_min_distance(&lig_atoms, &prot_atoms);

        assert!((min_dist - 3.0).abs() < 1e-10);
    }

    #[test]
    fn test_find_min_distance_empty() {
        let prot_atoms: Vec<&Atom> = vec![];
        let lig_atoms: Vec<&Atom> = vec![];

        let min_dist = find_min_distance(&lig_atoms, &prot_atoms);

        assert!(min_dist.is_infinite());
    }

    #[test]
    fn test_clash_severity_ordering() {
        let prot_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C", "ALA");
        let lig_atom1 = create_test_atom(2, 2.0, 0.0, 0.0, "C", "LIG"); // Moderate clash
        let lig_atom2 = create_test_atom(3, 1.5, 0.0, 0.0, "C", "LIG"); // Severe clash

        let prot_atoms: Vec<&Atom> = vec![&prot_atom];
        let lig_atoms: Vec<&Atom> = vec![&lig_atom1, &lig_atom2];
        let connected = std::collections::HashSet::new();

        let clashes = detect_clashes(&lig_atoms, &prot_atoms, &connected);

        // Should be sorted by severity (most severe first)
        assert_eq!(clashes.len(), 2);
        assert!(clashes[0].severity > clashes[1].severity);
    }

    /// Atoms scattered in a box of the given side, from a fixed sequence of
    /// pseudo-random numbers.
    fn scattered(count: usize, side: f64, seed: u64, first_serial: i32) -> Vec<Atom> {
        let mut state = seed;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let elements = ["C", "N", "O", "S", "H", "FE", "ZN", "CL", "", "XX"];
        (0..count)
            .map(|i| {
                let element = elements[(next() * elements.len() as f64) as usize];
                let residue = if element == "ZN" { "ZN" } else { "RES" };
                let (x, y, z) = (next() * side, next() * side, next() * side);
                create_test_atom(first_serial + i as i32, x, y, z, element, residue)
            })
            .collect()
    }

    /// The searches through the grid give what testing every pair gives:
    /// the same clashes in the same order and the same smallest distance.
    #[test]
    fn test_clash_search_equals_testing_every_pair() {
        // With 600 other atoms every pair is tested, with 4000 the grid is used.
        for (seed, side, count) in [
            (1, 6.0, 600),
            (2, 12.0, 600),
            (3, 12.0, 4000),
            (4, 30.0, 4000),
            (5, 80.0, 4000),
        ] {
            let ligand = scattered(40, side / 2.0, seed, 1);
            let others = scattered(count, side, seed + 100, 1000);
            let heavy = |atoms: &[Atom]| atoms.iter().filter(|a| !is_hydrogen(a)).count();
            assert_eq!(
                heavy(&ligand) * heavy(&others) >= GRID_FROM_PAIRS,
                count == 4000
            );
            let ligand: Vec<&Atom> = ligand.iter().collect();
            let others: Vec<&Atom> = others.iter().collect();
            let mut connected = std::collections::HashSet::new();
            connected.insert((1, 1000));
            connected.insert((1003, 3));

            let pairs = || {
                ligand
                    .iter()
                    .filter(|a| !is_hydrogen(a))
                    .flat_map(|l| {
                        others
                            .iter()
                            .filter(|a| !is_hydrogen(a))
                            .map(move |o| (*l, *o))
                    })
                    .filter(|(l, o)| !is_bonded(l.serial, o.serial, &connected))
            };
            let by_severity = |mut clashes: Vec<AtomClash>| {
                clashes.sort_by(|a, b| b.severity.partial_cmp(&a.severity).unwrap());
                clashes
            };

            let expected = by_severity(
                pairs()
                    .filter_map(|(l, o)| {
                        let limit =
                            min_contact_distance(&l.element, &o.element, CLASH_VDW_MULTIPLIER);
                        let distance = calculate_distance(l, o);
                        (distance < limit).then(|| AtomClash::new(o, l, distance, limit))
                    })
                    .collect(),
            );
            assert_eq!(detect_clashes(&ligand, &others, &connected), expected);

            let expected_cofactor = by_severity(
                pairs()
                    .filter_map(|(l, o)| {
                        let limit = if is_inorganic_cofactor(&o.element, &o.residue_name) {
                            min_covalent_contact_distance(
                                &l.element,
                                &o.element,
                                CLASH_VDW_MULTIPLIER,
                            )
                        } else {
                            min_contact_distance(&l.element, &o.element, CLASH_VDW_MULTIPLIER)
                        };
                        let distance = calculate_distance(l, o);
                        (distance < limit).then(|| AtomClash::new(o, l, distance, limit))
                    })
                    .collect(),
            );
            assert_eq!(
                detect_cofactor_clashes(&ligand, &others, &connected),
                expected_cofactor
            );
            if side < 20.0 {
                assert!(expected.len() > 10 && expected_cofactor.len() > 10);
            }

            let smallest = ligand
                .iter()
                .filter(|a| !is_hydrogen(a))
                .flat_map(|l| {
                    others
                        .iter()
                        .filter(|a| !is_hydrogen(a))
                        .map(move |o| calculate_distance(l, o))
                })
                .fold(f64::INFINITY, f64::min);
            assert_eq!(find_min_distance(&ligand, &others), smallest);
        }
    }

    /// An atom with a coordinate that is not a number clashes with nothing,
    /// and the other atoms are still found.
    #[test]
    fn test_clash_search_with_a_coordinate_that_is_not_a_number() {
        let near = create_test_atom(1, 1.0, 0.0, 0.0, "C", "ALA");
        let broken = create_test_atom(2, f64::NAN, 0.0, 0.0, "C", "ALA");
        let lig_atom = create_test_atom(3, 0.0, 0.0, 0.0, "C", "LIG");
        let connected = std::collections::HashSet::new();

        let clashes = detect_clashes(&[&lig_atom], &[&near, &broken], &connected);
        assert_eq!(clashes.len(), 1);
        assert_eq!(clashes[0].protein_atom_serial, 1);
        assert_eq!(find_min_distance(&[&lig_atom], &[&near, &broken]), 1.0);
    }
}
