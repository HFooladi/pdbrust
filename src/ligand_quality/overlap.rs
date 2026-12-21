//! Volume overlap calculation for protein-ligand complexes.
//!
//! This module implements grid-based volume overlap calculation following
//! the PoseBusters methodology. Volume overlap is defined as the percentage
//! of ligand volume that intersects with protein volume.

use super::clash::{get_volume_radius, is_hydrogen};
use super::{VOLUME_GRID_SPACING, VOLUME_VDW_SCALING};
use crate::records::Atom;
use crate::spatial::CellGrid;

/// Number of ligand atoms from which the search for nearby protein atoms
/// goes through a grid; below it, testing every ligand atom is faster.
const GRID_FROM_ATOMS: usize = 512;

/// Reach of the soft shell around an atom, beyond its scaled radius (Å).
const SHELL_WIDTH: f64 = 0.25;

/// Weight of a grid point at distance `d` from an atom of scaled radius `r`:
/// 3 inside the radius, 2 and 1 in two shells of 0.25 Å around it.
#[inline]
fn shape_value(distance_sq: f64, radius: f64) -> u8 {
    if distance_sq <= radius * radius {
        3
    } else if distance_sq <= (radius + SHELL_WIDTH).powi(2) {
        2
    } else if distance_sq <= (radius + 2.0 * SHELL_WIDTH).powi(2) {
        1
    } else {
        0
    }
}

/// Calls `visit(grid index, value)` for every grid point an atom reaches.
fn for_each_grid_point(atom: &Atom, mut visit: impl FnMut((i32, i32, i32), u8)) {
    let radius = get_volume_radius(&atom.element, VOLUME_VDW_SCALING);
    let reach = radius + 2.0 * SHELL_WIDTH;
    let range = |center: f64| {
        let low = ((center - reach) / VOLUME_GRID_SPACING).ceil() as i32;
        let high = ((center + reach) / VOLUME_GRID_SPACING).floor() as i32;
        low..=high
    };
    for i in range(atom.x) {
        let dx = i as f64 * VOLUME_GRID_SPACING - atom.x;
        for j in range(atom.y) {
            let dy = j as f64 * VOLUME_GRID_SPACING - atom.y;
            for k in range(atom.z) {
                let dz = k as f64 * VOLUME_GRID_SPACING - atom.z;
                let value = shape_value(dx * dx + dy * dy + dz * dz, radius);
                if value > 0 {
                    visit((i, j, k), value);
                }
            }
        }
    }
}

/// Calculate the percentage of ligand volume overlapping with protein atoms.
///
/// Follows the shape overlap PoseBusters uses (RDKit's `ShapeTverskyIndex`
/// with alpha 1 and beta 0). Each molecule is drawn on a grid of 0.5 Å
/// spacing: a grid point has weight 3 within 0.8 × the van der Waals radius of
/// an atom, 2 within 0.25 Å beyond that, 1 within 0.5 Å beyond, and takes the
/// largest weight of any atom. The overlap is the sum over grid points of the
/// smaller of the two weights, divided by the sum of the ligand's weights.
/// Hydrogens are left out.
///
/// RDKit lays its grid along the principal axes of the ligand, so values
/// differ slightly from PoseBusters' (0.1 percentage points at the median).
///
/// # Arguments
///
/// * `ligand_atoms` - Atoms belonging to the ligand
/// * `protein_atoms` - Protein atoms to check overlap against
///
/// # Returns
///
/// Percentage of ligand volume that overlaps with protein (0-100).
pub fn calculate_volume_overlap(ligand_atoms: &[&Atom], protein_atoms: &[&Atom]) -> f64 {
    use std::collections::HashMap;

    // Grid point -> (ligand weight, protein weight). Only points the ligand
    // reaches are stored, so the cost does not depend on how far apart the
    // ligand atoms are.
    let mut grid: HashMap<(i32, i32, i32), (u8, u8)> = HashMap::new();
    for atom in ligand_atoms.iter().filter(|a| !is_hydrogen(a)) {
        for_each_grid_point(atom, |index, value| {
            let entry = grid.entry(index).or_insert((0, 0));
            entry.0 = entry.0.max(value);
        });
    }
    if grid.is_empty() {
        return 0.0;
    }
    for atom in protein_atoms.iter().filter(|a| !is_hydrogen(a)) {
        for_each_grid_point(atom, |index, value| {
            if let Some(entry) = grid.get_mut(&index) {
                entry.1 = entry.1.max(value);
            }
        });
    }

    let ligand: u64 = grid.values().map(|(l, _)| *l as u64).sum();
    let shared: u64 = grid.values().map(|(l, p)| (*l).min(*p) as u64).sum();
    shared as f64 / ligand as f64 * 100.0
}

/// Calculate an approximate ligand volume using grid counting.
///
/// # Arguments
///
/// * `ligand_atoms` - Atoms belonging to the ligand
///
/// # Returns
///
/// The approximate volume in cubic Angstroms.
#[allow(dead_code)]
pub fn calculate_ligand_volume(ligand_atoms: &[&Atom]) -> f64 {
    if ligand_atoms.is_empty() {
        return 0.0;
    }

    let (min_coords, max_coords) = get_padded_bounding_box(ligand_atoms);

    let mut points = 0u64;

    let mut x = min_coords.0;
    while x <= max_coords.0 {
        let mut y = min_coords.1;
        while y <= max_coords.1 {
            let mut z = min_coords.2;
            while z <= max_coords.2 {
                if is_inside_any_atom((x, y, z), ligand_atoms) {
                    points += 1;
                }
                z += VOLUME_GRID_SPACING;
            }
            y += VOLUME_GRID_SPACING;
        }
        x += VOLUME_GRID_SPACING;
    }

    // Volume = number of points × volume per grid cell
    let voxel_volume = VOLUME_GRID_SPACING.powi(3);
    points as f64 * voxel_volume
}

/// Get the bounding box for a set of atoms, padded by the maximum atom radius.
///
/// # Arguments
///
/// * `atoms` - The atoms to compute the bounding box for
///
/// # Returns
///
/// A tuple of (min_coords, max_coords) where each is (x, y, z).
fn get_padded_bounding_box(atoms: &[&Atom]) -> ((f64, f64, f64), (f64, f64, f64)) {
    if atoms.is_empty() {
        return ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0));
    }

    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_min = f64::INFINITY;
    let mut y_max = f64::NEG_INFINITY;
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    let mut max_radius = 0.0_f64;

    for atom in atoms {
        let radius = get_volume_radius(&atom.element, VOLUME_VDW_SCALING);
        max_radius = max_radius.max(radius);

        x_min = x_min.min(atom.x);
        x_max = x_max.max(atom.x);
        y_min = y_min.min(atom.y);
        y_max = y_max.max(atom.y);
        z_min = z_min.min(atom.z);
        z_max = z_max.max(atom.z);
    }

    // Pad by max radius + small buffer
    let padding = max_radius + VOLUME_GRID_SPACING;

    (
        (x_min - padding, y_min - padding, z_min - padding),
        (x_max + padding, y_max + padding, z_max + padding),
    )
}

/// Check if a point is inside any atom's sphere.
///
/// Uses scaled van der Waals radii (0.8 × vdW as per PoseBusters).
#[inline]
fn is_inside_any_atom(point: (f64, f64, f64), atoms: &[&Atom]) -> bool {
    for atom in atoms {
        let radius = get_volume_radius(&atom.element, VOLUME_VDW_SCALING);
        let radius_sq = radius * radius;

        let dx = point.0 - atom.x;
        let dy = point.1 - atom.y;
        let dz = point.2 - atom.z;
        let dist_sq = dx * dx + dy * dy + dz * dz;

        if dist_sq <= radius_sq {
            return true;
        }
    }
    false
}

/// Filter protein atoms to only those near the ligand for efficient overlap calculation.
///
/// # Arguments
///
/// * `ligand_atoms` - Atoms belonging to the ligand
/// * `protein_atoms` - All protein atoms
/// * `cutoff` - Distance cutoff for filtering
///
/// # Returns
///
/// Indices of protein atoms within cutoff distance of any ligand atom.
pub fn filter_nearby_protein_atoms<'a>(
    ligand_atoms: &[&Atom],
    protein_atoms: &[&'a Atom],
    cutoff: f64,
) -> Vec<&'a Atom> {
    let cutoff_sq = cutoff * cutoff;
    let within = |prot_atom: &Atom, lig_atom: &Atom| {
        let dx = prot_atom.x - lig_atom.x;
        let dy = prot_atom.y - lig_atom.y;
        let dz = prot_atom.z - lig_atom.z;
        dx * dx + dy * dy + dz * dz <= cutoff_sq
    };

    // The box around the ligand atoms, widened by the cutoff and a margin for
    // rounding. An atom outside it is not within the cutoff of any ligand
    // atom, and needs no further test.
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for atom in ligand_atoms {
        for (axis, c) in [atom.x, atom.y, atom.z].into_iter().enumerate() {
            low[axis] = low[axis].min(c);
            high[axis] = high[axis].max(c);
        }
    }
    let extent = low.iter().chain(&high).fold(0.0_f64, |m, c| m.max(c.abs()));
    let pad = cutoff.abs() * 1.000_001 + 1e-6 * (1.0 + extent);
    let in_box = |atom: &Atom| {
        [atom.x, atom.y, atom.z]
            .iter()
            .enumerate()
            .all(|(axis, c)| *c >= low[axis] - pad && *c <= high[axis] + pad)
    };

    // With many ligand atoms they are filed in a grid, so that a protein atom
    // is tested against those around it only.
    let grid = if ligand_atoms.len() >= GRID_FROM_ATOMS {
        let points = ligand_atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (i, [a.x, a.y, a.z]));
        CellGrid::new(points, cutoff)
    } else {
        None
    };

    protein_atoms
        .iter()
        .filter(|prot_atom| in_box(prot_atom))
        .filter(|prot_atom| match &grid {
            Some(grid) => {
                let mut found = false;
                grid.for_each_near(&[prot_atom.x, prot_atom.y, prot_atom.z], |index| {
                    found = found || within(prot_atom, ligand_atoms[index]);
                });
                found
            }
            None => ligand_atoms
                .iter()
                .any(|lig_atom| within(prot_atom, lig_atom)),
        })
        .copied()
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_test_atom(serial: i32, x: f64, y: f64, z: f64, element: &str) -> Atom {
        Atom {
            serial,
            name: "C".to_string(),
            alt_loc: None,
            residue_name: "LIG".to_string(),
            chain_id: "A".to_string(),
            residue_seq: 1,
            ins_code: None,
            is_hetatm: true,
            x,
            y,
            z,
            occupancy: 1.0,
            temp_factor: 20.0,
            element: element.to_string(),
        }
    }

    #[test]
    fn test_no_overlap() {
        // Ligand and protein far apart
        let lig_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let prot_atom = create_test_atom(2, 20.0, 0.0, 0.0, "C");

        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let prot_atoms: Vec<&Atom> = vec![&prot_atom];

        let overlap = calculate_volume_overlap(&lig_atoms, &prot_atoms);

        assert!(overlap < 0.1, "Expected no overlap, got {}%", overlap);
    }

    #[test]
    fn test_complete_overlap() {
        // Ligand and protein at same position
        let lig_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let prot_atom = create_test_atom(2, 0.0, 0.0, 0.0, "C");

        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let prot_atoms: Vec<&Atom> = vec![&prot_atom];

        let overlap = calculate_volume_overlap(&lig_atoms, &prot_atoms);

        // Should be close to 100% (exact value depends on grid resolution)
        assert!(overlap > 90.0, "Expected high overlap, got {}%", overlap);
    }

    #[test]
    fn test_partial_overlap() {
        // Ligand and protein partially overlapping
        let lig_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let prot_atom = create_test_atom(2, 1.5, 0.0, 0.0, "C"); // Partial overlap

        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let prot_atoms: Vec<&Atom> = vec![&prot_atom];

        let overlap = calculate_volume_overlap(&lig_atoms, &prot_atoms);

        // Should be between 0 and 100
        assert!(
            overlap > 0.0 && overlap < 100.0,
            "Expected partial overlap, got {}%",
            overlap
        );
    }

    #[test]
    fn test_empty_ligand() {
        let lig_atoms: Vec<&Atom> = vec![];
        let prot_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let prot_atoms: Vec<&Atom> = vec![&prot_atom];

        let overlap = calculate_volume_overlap(&lig_atoms, &prot_atoms);

        assert_eq!(overlap, 0.0);
    }

    #[test]
    fn test_empty_protein() {
        let lig_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let prot_atoms: Vec<&Atom> = vec![];

        let overlap = calculate_volume_overlap(&lig_atoms, &prot_atoms);

        assert_eq!(overlap, 0.0);
    }

    #[test]
    fn test_ligand_volume_single_atom() {
        let lig_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let lig_atoms: Vec<&Atom> = vec![&lig_atom];

        let volume = calculate_ligand_volume(&lig_atoms);

        // Carbon vdW radius = 1.70, scaled = 1.36
        // Volume of sphere = 4/3 * pi * r^3 ≈ 10.5 Å³
        // Grid approximation will be close but not exact
        assert!(
            volume > 5.0 && volume < 20.0,
            "Unexpected volume: {}",
            volume
        );
    }

    #[test]
    fn test_filter_nearby_atoms() {
        let lig_atom = create_test_atom(1, 0.0, 0.0, 0.0, "C");
        let prot_near = create_test_atom(2, 3.0, 0.0, 0.0, "C");
        let prot_far = create_test_atom(3, 20.0, 0.0, 0.0, "C");

        let lig_atoms: Vec<&Atom> = vec![&lig_atom];
        let prot_atoms = vec![&prot_near, &prot_far];

        let nearby = filter_nearby_protein_atoms(&lig_atoms, &prot_atoms, 5.0);

        assert_eq!(nearby.len(), 1);
        assert_eq!(nearby[0].serial, 2);
    }

    #[test]
    fn test_bounding_box() {
        let atom1 = create_test_atom(1, -5.0, -3.0, -1.0, "C");
        let atom2 = create_test_atom(2, 5.0, 3.0, 1.0, "C");

        let atoms: Vec<&Atom> = vec![&atom1, &atom2];
        let (min, max) = get_padded_bounding_box(&atoms);

        // Should include padding for atom radii
        assert!(min.0 < -5.0);
        assert!(max.0 > 5.0);
        assert!(min.1 < -3.0);
        assert!(max.1 > 3.0);
    }

    /// The atoms found through the grid are those found by testing every pair.
    #[test]
    fn test_nearby_atoms_equal_testing_every_pair() {
        let mut state = 7u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        // 30 ligand atoms: every one is tested; 600: through the grid.
        for ligand_count in [30, GRID_FROM_ATOMS + 88] {
            let ligand: Vec<Atom> = (0..ligand_count as i32)
                .map(|i| create_test_atom(i, next() * 10.0, next() * 10.0, next() * 10.0, "C"))
                .collect();
            let protein: Vec<Atom> = (0..2000)
                .map(|i| {
                    let (x, y, z) = (
                        next() * 60.0 - 25.0,
                        next() * 60.0 - 25.0,
                        next() * 60.0 - 25.0,
                    );
                    create_test_atom(100 + i, x, y, z, "C")
                })
                .collect();
            let ligand: Vec<&Atom> = ligand.iter().collect();
            let protein: Vec<&Atom> = protein.iter().collect();

            for cutoff in [0.5, 3.0, 8.0, 200.0, 0.0, f64::INFINITY] {
                let expected: Vec<i32> = protein
                    .iter()
                    .filter(|p| {
                        ligand.iter().any(|l| {
                            let (dx, dy, dz) = (p.x - l.x, p.y - l.y, p.z - l.z);
                            dx * dx + dy * dy + dz * dz <= cutoff * cutoff
                        })
                    })
                    .map(|p| p.serial)
                    .collect();
                let found: Vec<i32> = filter_nearby_protein_atoms(&ligand, &protein, cutoff)
                    .iter()
                    .map(|p| p.serial)
                    .collect();
                assert_eq!(found, expected, "cutoff {cutoff}");
            }
        }
    }
}
