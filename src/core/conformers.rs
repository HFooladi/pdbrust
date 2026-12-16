//! Alternate locations: choosing one conformer per residue.
//!
//! A crystal structure can list several positions for the same atom, marked
//! by an alternate-location code (`A`, `B`, ...) and an occupancy. All of
//! them are kept when a file is read. An analysis that treats the structure
//! as one molecule needs one position per atom; [`PdbStructure::primary_conformer`]
//! provides that.

use std::borrow::Cow;

use crate::core::PdbStructure;
use crate::records::Atom;

/// Which atoms of `atoms` belong to the primary conformer.
///
/// Atoms are taken residue by residue (consecutive atoms with the same chain,
/// residue number and insertion code). Within a residue:
///
/// - atoms without an alternate-location code are kept;
/// - of the codes present, the one with the highest mean occupancy is kept,
///   the first listed on a tie;
/// - an atom that has alternatives but none with that code is kept at its
///   highest occupancy, provided it belongs to the same residue type.
fn primary_conformer_mask(atoms: &[Atom]) -> Vec<bool> {
    let mut keep = vec![true; atoms.len()];
    let mut start = 0;
    while start < atoms.len() {
        let first = &atoms[start];
        let mut end = start + 1;
        while end < atoms.len()
            && atoms[end].residue_seq == first.residue_seq
            && atoms[end].ins_code == first.ins_code
            && atoms[end].chain_id == first.chain_id
        {
            end += 1;
        }
        choose_in_residue(&atoms[start..end], &mut keep[start..end]);
        start = end;
    }
    keep
}

fn choose_in_residue(atoms: &[Atom], keep: &mut [bool]) {
    // (code, occupancy sum, atom count) in order of first appearance
    let mut codes: Vec<(char, f64, usize)> = Vec::new();
    for atom in atoms {
        if let Some(code) = atom.alt_loc {
            match codes.iter_mut().find(|(c, _, _)| *c == code) {
                Some(entry) => {
                    entry.1 += atom.occupancy;
                    entry.2 += 1;
                }
                None => codes.push((code, atom.occupancy, 1)),
            }
        }
    }
    if codes.is_empty() {
        return;
    }

    let mut chosen = codes[0];
    for candidate in &codes[1..] {
        if candidate.1 / candidate.2 as f64 > chosen.1 / chosen.2 as f64 + 1e-6 {
            chosen = *candidate;
        }
    }
    let chosen = chosen.0;
    // With two residue types at one position, only the chosen one is kept.
    let residue_name = atoms
        .iter()
        .find(|a| a.alt_loc == Some(chosen))
        .map(|a| a.residue_name.as_str());

    for (index, atom) in atoms.iter().enumerate() {
        keep[index] = atom.alt_loc.is_none() || atom.alt_loc == Some(chosen);
    }
    // Atoms that have alternatives, none of them with the chosen code.
    for (index, atom) in atoms.iter().enumerate() {
        if keep[index] || Some(atom.residue_name.as_str()) != residue_name {
            continue;
        }
        let same_atom =
            |other: &Atom| other.name == atom.name && other.residue_name == atom.residue_name;
        let already_kept = atoms
            .iter()
            .zip(keep.iter())
            .any(|(other, kept)| *kept && same_atom(other));
        let best_of_its_kind = !atoms.iter().enumerate().any(|(other_index, other)| {
            same_atom(other)
                && (other.occupancy > atom.occupancy + 1e-6
                    || ((other.occupancy - atom.occupancy).abs() <= 1e-6 && other_index < index))
        });
        if !already_kept && best_of_its_kind {
            keep[index] = true;
        }
    }
}

fn filter_atoms(atoms: &[Atom]) -> Vec<Atom> {
    primary_conformer_mask(atoms)
        .into_iter()
        .zip(atoms)
        .filter(|(keep, _)| *keep)
        .map(|(_, atom)| {
            let mut atom = atom.clone();
            atom.alt_loc = None;
            atom
        })
        .collect()
}

impl PdbStructure {
    /// Returns the structure with one position per atom.
    ///
    /// Where a residue has alternate locations, the conformer with the highest
    /// occupancy is kept (the first listed when occupancies are equal), and the
    /// alternate-location code of the kept atoms is cleared. Occupancies are
    /// left as they are. A structure without alternate locations is returned
    /// unchanged.
    ///
    /// The choice is made per residue, so the atoms kept for a residue belong
    /// together. An atom that has alternatives but none in the chosen
    /// conformer is kept at its highest occupancy.
    ///
    /// # Example
    ///
    /// ```
    /// use pdbrust::parse_pdb_string;
    ///
    /// let pdb = "\
    /// ATOM      1  N   SER A   1       0.000   0.000   0.000  1.00 10.00           N
    /// ATOM      2  CA  SER A   1       1.458   0.000   0.000  1.00 10.00           C
    /// ATOM      3  CB ASER A   1       2.000   1.400   0.000  0.30 10.00           C
    /// ATOM      4  CB BSER A   1       2.000  -1.400   0.000  0.70 10.00           C
    /// END
    /// ";
    /// let structure = parse_pdb_string(pdb).unwrap();
    /// assert_eq!(structure.atoms.len(), 4);
    ///
    /// let primary = structure.primary_conformer();
    /// assert_eq!(primary.atoms.len(), 3);
    /// assert_eq!(primary.atoms[2].y, -1.4); // conformer B, occupancy 0.70
    /// assert_eq!(primary.atoms[2].alt_loc, None);
    /// ```
    pub fn primary_conformer(&self) -> PdbStructure {
        let mut structure = self.clone();
        if self.has_alternate_locations() {
            structure.atoms = filter_atoms(&self.atoms);
            for model in &mut structure.models {
                model.atoms = filter_atoms(&model.atoms);
            }
        }
        structure
    }

    /// Whether any atom carries an alternate-location code.
    pub(crate) fn has_alternate_locations(&self) -> bool {
        self.atoms.iter().any(|atom| atom.alt_loc.is_some())
    }

    /// The primary conformer, without copying when there is nothing to choose.
    #[allow(dead_code)] // used by the analysis features
    pub(crate) fn primary_conformer_cow(&self) -> Cow<'_, PdbStructure> {
        if self.has_alternate_locations() {
            Cow::Owned(self.primary_conformer())
        } else {
            Cow::Borrowed(self)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(
        name: &str,
        alt_loc: Option<char>,
        residue: (&str, i32),
        occupancy: f64,
        x: f64,
    ) -> Atom {
        Atom {
            serial: 0,
            name: name.to_string(),
            alt_loc,
            residue_name: residue.0.to_string(),
            chain_id: "A".to_string(),
            residue_seq: residue.1,
            ins_code: None,
            is_hetatm: false,
            x,
            y: 0.0,
            z: 0.0,
            occupancy,
            temp_factor: 10.0,
            element: "C".to_string(),
        }
    }

    fn kept(atoms: Vec<Atom>) -> Vec<(String, f64)> {
        let mut structure = PdbStructure::new();
        structure.atoms = atoms;
        structure
            .primary_conformer()
            .atoms
            .iter()
            .map(|a| (a.name.clone(), a.x))
            .collect()
    }

    fn names(result: &[(String, f64)]) -> Vec<(&str, f64)> {
        result.iter().map(|(n, x)| (n.as_str(), *x)).collect()
    }

    #[test]
    fn structure_without_alternate_locations_is_unchanged() {
        let result = kept(vec![
            atom("N", None, ("SER", 1), 1.0, 0.0),
            atom("CA", None, ("SER", 1), 1.0, 1.0),
        ]);
        assert_eq!(names(&result), [("N", 0.0), ("CA", 1.0)]);
    }

    #[test]
    fn highest_occupancy_conformer_is_kept() {
        let ser = ("SER", 1);
        let result = kept(vec![
            atom("CA", None, ser, 1.0, 0.0),
            atom("CB", Some('A'), ser, 0.3, 1.0),
            atom("CB", Some('B'), ser, 0.7, 2.0),
            atom("OG", Some('A'), ser, 0.3, 3.0),
            atom("OG", Some('B'), ser, 0.7, 4.0),
        ]);
        assert_eq!(names(&result), [("CA", 0.0), ("CB", 2.0), ("OG", 4.0)]);
    }

    #[test]
    fn first_conformer_wins_a_tie() {
        let ser = ("SER", 1);
        let result = kept(vec![
            atom("CB", Some('A'), ser, 0.5, 1.0),
            atom("CB", Some('B'), ser, 0.5, 2.0),
        ]);
        assert_eq!(names(&result), [("CB", 1.0)]);
    }

    #[test]
    fn conformers_listed_in_blocks_are_handled() {
        let ser = ("SER", 1);
        let result = kept(vec![
            atom("CB", Some('A'), ser, 0.4, 1.0),
            atom("OG", Some('A'), ser, 0.4, 2.0),
            atom("CB", Some('B'), ser, 0.6, 3.0),
            atom("OG", Some('B'), ser, 0.6, 4.0),
        ]);
        assert_eq!(names(&result), [("CB", 3.0), ("OG", 4.0)]);
    }

    #[test]
    fn the_choice_is_made_per_residue_not_per_atom() {
        // B has the higher mean occupancy although one atom of A is higher.
        let ser = ("SER", 1);
        let result = kept(vec![
            atom("CB", Some('A'), ser, 0.6, 1.0),
            atom("CB", Some('B'), ser, 0.4, 2.0),
            atom("OG", Some('A'), ser, 0.2, 3.0),
            atom("OG", Some('B'), ser, 0.8, 4.0),
        ]);
        assert_eq!(names(&result), [("CB", 2.0), ("OG", 4.0)]);
    }

    #[test]
    fn each_residue_chooses_for_itself() {
        let result = kept(vec![
            atom("CB", Some('A'), ("SER", 1), 0.7, 1.0),
            atom("CB", Some('B'), ("SER", 1), 0.3, 2.0),
            atom("CB", Some('A'), ("SER", 2), 0.2, 3.0),
            atom("CB", Some('B'), ("SER", 2), 0.8, 4.0),
        ]);
        assert_eq!(names(&result), [("CB", 1.0), ("CB", 4.0)]);
    }

    #[test]
    fn atom_absent_from_the_chosen_conformer_is_kept_once() {
        let ser = ("SER", 1);
        let result = kept(vec![
            atom("CB", Some('A'), ser, 0.6, 1.0),
            atom("CB", Some('B'), ser, 0.4, 2.0),
            atom("OG", Some('B'), ser, 0.3, 3.0),
            atom("OG", Some('C'), ser, 0.5, 4.0),
        ]);
        assert_eq!(names(&result), [("CB", 1.0), ("OG", 4.0)]);
    }

    #[test]
    fn one_residue_type_is_kept_where_two_share_a_position() {
        let result = kept(vec![
            atom("CA", Some('A'), ("SER", 1), 0.4, 1.0),
            atom("OG", Some('A'), ("SER", 1), 0.4, 2.0),
            atom("CA", Some('B'), ("CYS", 1), 0.6, 3.0),
            atom("SG", Some('B'), ("CYS", 1), 0.6, 4.0),
        ]);
        assert_eq!(names(&result), [("CA", 3.0), ("SG", 4.0)]);
    }

    #[test]
    fn models_are_filtered_and_codes_cleared() {
        let ser = ("SER", 1);
        let atoms = vec![
            atom("CB", Some('A'), ser, 0.3, 1.0),
            atom("CB", Some('B'), ser, 0.7, 2.0),
        ];
        let mut structure = PdbStructure::new();
        structure.atoms = atoms.clone();
        structure.models.push(crate::records::Model {
            serial: 1,
            atoms,
            remarks: Vec::new(),
        });

        let primary = structure.primary_conformer();

        assert_eq!(primary.atoms.len(), 1);
        assert_eq!(primary.atoms[0].alt_loc, None);
        assert_eq!(primary.models[0].atoms.len(), 1);
        assert_eq!(primary.models[0].atoms[0].x, 2.0);
        assert!(!primary.has_alternate_locations());
        assert!(matches!(primary.primary_conformer_cow(), Cow::Borrowed(_)));
        assert!(matches!(structure.primary_conformer_cow(), Cow::Owned(_)));
    }
}
