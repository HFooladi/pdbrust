//! Interface contact detection and fnat/fnonnat/F1 calculation.
//!
//! Detects residue-residue contacts at protein-protein interfaces
//! and computes the fraction of native contacts preserved in a model.

use std::collections::HashSet;

use crate::core::PdbStructure;
use crate::records::Atom;
use crate::spatial::{CellGrid, Region};

/// A residue key for contact identification: (chain_id, residue_seq, insertion code).
///
/// The insertion code is part of the identity: residues 52 and 52A (common in
/// antibodies and proteases) are different residues.
pub type ResidueKey = (String, i32, Option<char>);

/// The key of the residue an atom belongs to.
pub(crate) fn residue_key(atom: &Atom) -> ResidueKey {
    (atom.chain_id.clone(), atom.residue_seq, atom.ins_code)
}

/// A contact pair between two residues from different chains.
pub type ContactPair = (ResidueKey, ResidueKey);

/// Result of contact comparison between model and native.
#[derive(Debug, Clone)]
pub struct ContactResult {
    /// Fraction of native contacts preserved in the model.
    pub fnat: f64,
    /// Fraction of model contacts that are non-native.
    pub fnonnat: f64,
    /// F1 score combining precision and recall of contacts.
    pub f1: f64,
    /// Number of contacts in the native structure.
    pub num_native_contacts: usize,
    /// Number of contacts in the model structure.
    pub num_model_contacts: usize,
}

/// Find residue-residue contacts at an interface between two chains.
///
/// A contact exists when any pair of heavy atoms from residues in different
/// chains are within the distance threshold.
#[cfg(test)]
pub fn find_interface_contacts(
    structure: &PdbStructure,
    chain_a: &str,
    chain_b: &str,
    threshold: f64,
) -> HashSet<ContactPair> {
    contacts_between(
        &chain_heavy_atoms(structure, chain_a),
        &chain_heavy_atoms(structure, chain_b),
        threshold,
    )
}

/// The same for the heavy polymer atoms of two chains, already collected.
pub(crate) fn contacts_between(
    atoms_a: &[&Atom],
    atoms_b: &[&Atom],
    threshold: f64,
) -> HashSet<ContactPair> {
    // Residues are numbered, so that a pair of residues costs one small
    // entry however many of their atoms are close.
    let (keys_a, residue_a) = number_residues(atoms_a);
    let (keys_b, residue_b) = number_residues(atoms_b);
    let mut pairs: HashSet<(usize, usize)> = HashSet::new();
    for_each_pair_within(atoms_a, atoms_b, threshold, |a, b| {
        pairs.insert((residue_a[a], residue_b[b]));
    });

    pairs
        .into_iter()
        .map(|(a, b)| {
            let key_a = keys_a[a].clone();
            let key_b = keys_b[b].clone();
            // Normalize order: smaller chain first
            if key_a <= key_b {
                (key_a, key_b)
            } else {
                (key_b, key_a)
            }
        })
        .collect()
}

/// The distinct residues of the atoms, and for each atom the index of its
/// residue among them.
fn number_residues(atoms: &[&Atom]) -> (Vec<ResidueKey>, Vec<usize>) {
    let mut keys: Vec<ResidueKey> = Vec::new();
    let mut numbers: std::collections::HashMap<ResidueKey, usize> =
        std::collections::HashMap::new();
    let mut of_atom = Vec::with_capacity(atoms.len());
    let mut previous: Option<(&Atom, usize)> = None;
    for atom in atoms {
        let number = match previous {
            // The usual case: the atom follows another of the same residue.
            Some((last, number))
                if last.residue_seq == atom.residue_seq
                    && last.ins_code == atom.ins_code
                    && last.chain_id == atom.chain_id =>
            {
                number
            }
            _ => *numbers.entry(residue_key(atom)).or_insert_with(|| {
                keys.push(residue_key(atom));
                keys.len() - 1
            }),
        };
        of_atom.push(number);
        previous = Some((atom, number));
    }
    (keys, of_atom)
}

/// Count atomic clashes (atom pairs closer than 2.0 A) at an interface.
#[cfg(test)]
pub fn count_clashes(structure: &PdbStructure, chain_a: &str, chain_b: &str) -> usize {
    clashes_between(
        &chain_heavy_atoms(structure, chain_a),
        &chain_heavy_atoms(structure, chain_b),
    )
}

/// The same for the heavy polymer atoms of two chains, already collected.
pub(crate) fn clashes_between(atoms_a: &[&Atom], atoms_b: &[&Atom]) -> usize {
    let mut count = 0;
    for_each_pair_within(atoms_a, atoms_b, 2.0, |_, _| count += 1);
    count
}

/// Compare interface contacts between model and native structures.
///
/// The `residue_mapping` maps (model_chain, model_resid) -> (native_chain, native_resid)
/// so that contacts can be compared across different numbering schemes.
pub fn compare_contacts(
    native_contacts: &HashSet<ContactPair>,
    model_contacts: &HashSet<ContactPair>,
    residue_mapping: &std::collections::HashMap<ResidueKey, ResidueKey>,
) -> ContactResult {
    if native_contacts.is_empty() {
        return ContactResult {
            fnat: 0.0,
            fnonnat: 0.0,
            f1: 0.0,
            num_native_contacts: 0,
            num_model_contacts: model_contacts.len(),
        };
    }

    // Map model contacts to native residue keys
    let mapped_model_contacts: HashSet<ContactPair> = model_contacts
        .iter()
        .filter_map(|(ka, kb)| {
            let mapped_a = residue_mapping.get(ka)?;
            let mapped_b = residue_mapping.get(kb)?;
            let pair = if mapped_a <= mapped_b {
                (mapped_a.clone(), mapped_b.clone())
            } else {
                (mapped_b.clone(), mapped_a.clone())
            };
            Some(pair)
        })
        .collect();

    let true_positives = native_contacts.intersection(&mapped_model_contacts).count();
    let false_negatives = native_contacts.len() - true_positives;
    let false_positives = mapped_model_contacts
        .iter()
        .filter(|c| !native_contacts.contains(c))
        .count();

    let fnat = true_positives as f64 / native_contacts.len() as f64;

    let fnonnat = if mapped_model_contacts.is_empty() {
        0.0
    } else {
        false_positives as f64 / mapped_model_contacts.len() as f64
    };

    let f1 = if true_positives == 0 {
        0.0
    } else {
        2.0 * true_positives as f64
            / (2.0 * true_positives as f64 + false_positives as f64 + false_negatives as f64)
    };

    ContactResult {
        fnat,
        fnonnat,
        f1,
        num_native_contacts: native_contacts.len(),
        num_model_contacts: model_contacts.len(),
    }
}

/// Find interface residues: residues from one chain within a distance of another chain.
#[cfg(test)]
pub fn find_interface_residues(
    structure: &PdbStructure,
    chain_a: &str,
    chain_b: &str,
    threshold: f64,
) -> HashSet<ResidueKey> {
    interface_residues_between(
        &chain_heavy_atoms(structure, chain_a),
        &chain_heavy_atoms(structure, chain_b),
        threshold,
    )
}

/// The same for the heavy polymer atoms of two chains, already collected.
pub(crate) fn interface_residues_between(
    atoms_a: &[&Atom],
    atoms_b: &[&Atom],
    threshold: f64,
) -> HashSet<ResidueKey> {
    // Atoms are marked first; the residues of the marked atoms are collected
    // afterwards, once per atom and not once per pair.
    let mut marked_a = vec![false; atoms_a.len()];
    let mut marked_b = vec![false; atoms_b.len()];
    for_each_pair_within(atoms_a, atoms_b, threshold, |a, b| {
        marked_a[a] = true;
        marked_b[b] = true;
    });

    let marked = |atoms: &[&Atom], marks: Vec<bool>| -> Vec<ResidueKey> {
        atoms
            .iter()
            .zip(marks)
            .filter(|(_, mark)| *mark)
            .map(|(atom, _)| residue_key(atom))
            .collect()
    };
    let mut interface_residues: HashSet<ResidueKey> = HashSet::new();
    interface_residues.extend(marked(atoms_a, marked_a));
    interface_residues.extend(marked(atoms_b, marked_b));
    interface_residues
}

/// The polymer atoms of a chain that are not hydrogens.
pub(crate) fn chain_heavy_atoms<'a>(structure: &'a PdbStructure, chain: &str) -> Vec<&'a Atom> {
    structure
        .atoms
        .iter()
        .filter(|a| a.chain_id == chain && !a.is_hetatm && !is_hydrogen(a))
        .collect()
}

/// Number of atom pairs from which the search goes through a grid; below it,
/// testing every pair is faster than building the grid.
const GRID_FROM_PAIRS: usize = 50_000;

/// Calls `visit` with the indices of every atom of `atoms_a` and atom of
/// `atoms_b` that are closer than `threshold`, in no particular order.
fn for_each_pair_within(
    atoms_a: &[&Atom],
    atoms_b: &[&Atom],
    threshold: f64,
    mut visit: impl FnMut(usize, usize),
) {
    let threshold_sq = threshold * threshold;
    let position = |atom: &Atom| [atom.x, atom.y, atom.z];
    let mut test = |a: usize, b: usize| {
        let dx = atoms_a[a].x - atoms_b[b].x;
        let dy = atoms_a[a].y - atoms_b[b].y;
        let dz = atoms_a[a].z - atoms_b[b].z;
        if dx * dx + dy * dy + dz * dz < threshold_sq {
            visit(a, b);
        }
    };

    // Only atoms inside the other chain's box, widened by the threshold, can
    // be part of a pair. For chains that are far apart nothing is left.
    let around_b = Region::around(atoms_b.iter().map(|b| position(b)), threshold);
    let near_a: Vec<usize> = (0..atoms_a.len())
        .filter(|&a| around_b.contains(&position(atoms_a[a])))
        .collect();
    let around_a = Region::around(near_a.iter().map(|&a| position(atoms_a[a])), threshold);
    let near_b: Vec<usize> = (0..atoms_b.len())
        .filter(|&b| around_a.contains(&position(atoms_b[b])))
        .collect();

    let grid = if near_a.len().saturating_mul(near_b.len()) >= GRID_FROM_PAIRS {
        CellGrid::new(
            near_b.iter().map(|&b| (b, position(atoms_b[b]))),
            threshold.abs(),
        )
    } else {
        None
    };
    match grid {
        Some(grid) => {
            for a in near_a {
                grid.for_each_near(&position(atoms_a[a]), |b| test(a, b));
            }
        }
        None => {
            for a in near_a {
                for &b in &near_b {
                    test(a, b);
                }
            }
        }
    }
}

fn is_hydrogen(atom: &Atom) -> bool {
    atom.element.trim() == "H" || (atom.element.is_empty() && atom.name.trim().starts_with('H'))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::records::Atom;

    fn make_atom(
        serial: i32,
        name: &str,
        chain_id: &str,
        residue_seq: i32,
        x: f64,
        y: f64,
        z: f64,
    ) -> Atom {
        Atom {
            serial,
            name: name.to_string(),
            alt_loc: None,
            residue_name: "ALA".to_string(),
            chain_id: chain_id.to_string(),
            residue_seq,
            ins_code: None,
            is_hetatm: false,
            x,
            y,
            z,
            occupancy: 1.0,
            temp_factor: 20.0,
            element: "C".to_string(),
        }
    }

    #[test]
    fn test_find_contacts_close() {
        let mut structure = PdbStructure::new();
        structure.atoms = vec![
            make_atom(1, "CA", "A", 1, 0.0, 0.0, 0.0),
            make_atom(2, "CA", "B", 1, 3.0, 0.0, 0.0), // 3.0 A apart
        ];

        let contacts = find_interface_contacts(&structure, "A", "B", 5.0);
        assert_eq!(contacts.len(), 1);
    }

    #[test]
    fn test_find_contacts_far() {
        let mut structure = PdbStructure::new();
        structure.atoms = vec![
            make_atom(1, "CA", "A", 1, 0.0, 0.0, 0.0),
            make_atom(2, "CA", "B", 1, 10.0, 0.0, 0.0), // 10.0 A apart
        ];

        let contacts = find_interface_contacts(&structure, "A", "B", 5.0);
        assert_eq!(contacts.len(), 0);
    }

    #[test]
    fn test_compare_identical_contacts() {
        let mut contacts = HashSet::new();
        contacts.insert((("A".to_string(), 1, None), ("B".to_string(), 1, None)));
        contacts.insert((("A".to_string(), 2, None), ("B".to_string(), 2, None)));

        // Identity mapping
        let mut mapping = std::collections::HashMap::new();
        mapping.insert(("A".to_string(), 1, None), ("A".to_string(), 1, None));
        mapping.insert(("A".to_string(), 2, None), ("A".to_string(), 2, None));
        mapping.insert(("B".to_string(), 1, None), ("B".to_string(), 1, None));
        mapping.insert(("B".to_string(), 2, None), ("B".to_string(), 2, None));

        let result = compare_contacts(&contacts, &contacts, &mapping);
        assert!((result.fnat - 1.0).abs() < 1e-10);
        assert!((result.fnonnat - 0.0).abs() < 1e-10);
        assert!((result.f1 - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_interface_residues() {
        let mut structure = PdbStructure::new();
        structure.atoms = vec![
            make_atom(1, "CA", "A", 1, 0.0, 0.0, 0.0),
            make_atom(2, "CA", "A", 2, 3.8, 0.0, 0.0),
            make_atom(3, "CA", "B", 1, 4.0, 0.0, 0.0),
            make_atom(4, "CA", "B", 2, 20.0, 0.0, 0.0),
        ];

        let iface = find_interface_residues(&structure, "A", "B", 10.0);
        // A:1 is within 4.0 of B:1, A:2 is within 0.2 of B:1
        assert!(iface.contains(&("A".to_string(), 1, None)));
        assert!(iface.contains(&("A".to_string(), 2, None)));
        assert!(iface.contains(&("B".to_string(), 1, None)));
        // B:2 is 20 A away from everything in A
        assert!(!iface.contains(&("B".to_string(), 2, None)));
    }

    /// The searches give what testing every pair of atoms gives, whether the
    /// chains overlap, touch or are far apart, with and without the grid.
    #[test]
    fn test_pair_search_equals_testing_every_pair() {
        let mut state = 5u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        // (atoms per chain, side of each chain's box, offset of chain B)
        for (count, side, offset) in [
            (60, 15.0, 0.0),
            (60, 15.0, 14.0),
            (60, 15.0, 80.0),
            (900, 30.0, 0.0),
            (900, 30.0, 25.0),
            (900, 30.0, 36.0),
        ] {
            let mut structure = PdbStructure::new();
            for (chain, shift) in [("A", 0.0), ("B", offset)] {
                for i in 0..count {
                    let mut atom = make_atom(
                        i,
                        "CA",
                        chain,
                        i / 5,
                        next() * side + shift,
                        next() * side,
                        next() * side,
                    );
                    if i % 17 == 0 {
                        atom.element = "H".to_string();
                    }
                    structure.atoms.push(atom);
                }
            }
            let heavy = |chain: &str| -> Vec<&Atom> {
                structure
                    .atoms
                    .iter()
                    .filter(|a| a.chain_id == chain && a.element != "H")
                    .collect()
            };
            let (atoms_a, atoms_b) = (heavy("A"), heavy("B"));
            let pairs_within = |threshold: f64| -> Vec<(&Atom, &Atom)> {
                let mut pairs = Vec::new();
                for a in &atoms_a {
                    for b in &atoms_b {
                        let d2 = (a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2);
                        if d2 < threshold * threshold {
                            pairs.push((*a, *b));
                        }
                    }
                }
                pairs
            };

            for threshold in [5.0, 10.0] {
                let expected = pairs_within(threshold);
                let contacts: HashSet<ContactPair> = expected
                    .iter()
                    .map(|(a, b)| (residue_key(a), residue_key(b)))
                    .collect();
                assert_eq!(
                    find_interface_contacts(&structure, "A", "B", threshold),
                    contacts
                );
                let residues: HashSet<ResidueKey> = expected
                    .iter()
                    .flat_map(|(a, b)| [residue_key(a), residue_key(b)])
                    .collect();
                assert_eq!(
                    find_interface_residues(&structure, "A", "B", threshold),
                    residues
                );
                if offset < side {
                    assert!(!expected.is_empty());
                }
            }
            assert_eq!(count_clashes(&structure, "A", "B"), pairs_within(2.0).len());
            if offset == 0.0 {
                assert!(count_clashes(&structure, "A", "B") > 0);
            }
        }
    }
}
