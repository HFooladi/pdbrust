//! LDDT (Local Distance Difference Test) calculation.
//!
//! LDDT is a superposition-free metric for comparing protein structures,
//! widely used in AlphaFold (pLDDT) and CASP evaluations. It measures the
//! fraction of inter-atomic distances that are preserved within specified
//! thresholds.
//!
//! # Algorithm
//!
//! 1. For each atom in the reference structure, find all atoms within the
//!    inclusion radius (default: 15Å)
//! 2. For each pair (i,j) in reference, compute distance d_ref
//! 3. Find the same pair in the model and compute d_model
//! 4. Check if |d_ref - d_model| < threshold for each threshold
//! 5. Score = average fraction of preserved distances across all thresholds
//!
//! The default thresholds are 0.5Å, 1.0Å, 2.0Å, and 4.0Å.
//!
//! # Key Properties
//!
//! - **Superposition-free**: LDDT is invariant to rotation and translation
//! - **Local**: Focuses on local structure quality, not global fold
//! - **Range**: 0.0 (poor) to 1.0 (perfect)
//!
//! # Example
//!
//! ```rust,ignore
//! use pdbrust::geometry::{calculate_lddt, LddtOptions, AtomSelection};
//!
//! let model = parse_pdb_file("model.pdb")?;
//! let reference = parse_pdb_file("reference.pdb")?;
//!
//! // Calculate LDDT with default options (CA atoms, 15Å radius)
//! let result = model.lddt_to(&reference)?;
//! println!("LDDT: {:.4}", result.score);
//!
//! // With custom options
//! let options = LddtOptions::default().with_inclusion_radius(10.0);
//! let result = model.lddt_to_with_options(&reference, AtomSelection::Backbone, options)?;
//! ```
//!
//! # References
//!
//! - Mariani V, et al. (2013) "lDDT: a local superposition-free score for
//!   comparing protein structures and models using distance difference tests"
//!   Bioinformatics 29(21):2722-2728

use crate::core::PdbStructure;
use crate::error::PdbError;

use std::collections::{HashMap, HashSet};

use crate::records::Atom;
use crate::spatial::CellGrid;

use super::transform::AtomSelection;

/// Options for LDDT calculation.
///
/// # Example
///
/// ```rust
/// use pdbrust::geometry::LddtOptions;
///
/// // Default options
/// let options = LddtOptions::default();
/// assert_eq!(options.inclusion_radius, 15.0);
///
/// // Custom options
/// let options = LddtOptions::default()
///     .with_inclusion_radius(10.0)
///     .with_thresholds(vec![0.5, 1.0, 2.0, 4.0, 8.0]);
/// ```
#[derive(Debug, Clone)]
pub struct LddtOptions {
    /// Maximum distance to consider for local comparisons (default: 15.0 Å).
    ///
    /// Pairs of atoms with reference distance > inclusion_radius are ignored.
    pub inclusion_radius: f64,

    /// Distance difference thresholds (default: [0.5, 1.0, 2.0, 4.0] Å).
    ///
    /// For each threshold, count how many distance pairs are preserved
    /// (i.e., |d_ref - d_model| < threshold). The final score is the
    /// average across all thresholds.
    pub thresholds: Vec<f64>,
}

impl Default for LddtOptions {
    fn default() -> Self {
        Self {
            inclusion_radius: 15.0,
            thresholds: vec![0.5, 1.0, 2.0, 4.0],
        }
    }
}

impl LddtOptions {
    /// Create new options with default values.
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the inclusion radius.
    ///
    /// Only pairs of atoms with distance <= inclusion_radius in the
    /// reference structure are considered.
    pub fn with_inclusion_radius(mut self, radius: f64) -> Self {
        self.inclusion_radius = radius;
        self
    }

    /// Set custom thresholds.
    ///
    /// The LDDT score is the average fraction of preserved distances
    /// across all thresholds.
    pub fn with_thresholds(mut self, thresholds: Vec<f64>) -> Self {
        self.thresholds = thresholds;
        self
    }
}

/// Result of LDDT calculation.
#[derive(Debug, Clone)]
pub struct LddtResult {
    /// Global LDDT score (0.0 to 1.0).
    ///
    /// This is the average fraction of preserved distances across all
    /// thresholds, averaged over all residues.
    pub score: f64,

    /// Number of distance pairs evaluated.
    pub num_pairs: usize,

    /// Score for each threshold.
    ///
    /// Each value is the fraction of pairs preserved at that threshold.
    pub per_threshold_scores: Vec<f64>,

    /// Number of residues evaluated.
    pub num_residues: usize,
}

/// Per-residue LDDT information.
#[derive(Debug, Clone)]
pub struct PerResidueLddt {
    /// Residue identifier as (chain_id, residue_seq).
    pub residue_id: (String, i32),

    /// Residue name (e.g., "ALA", "GLY").
    pub residue_name: String,

    /// LDDT score for this residue (0.0 to 1.0).
    pub score: f64,

    /// Number of distance pairs involving this residue.
    pub num_pairs: usize,
}

/// Calculate LDDT between two structures.
///
/// This function computes the Local Distance Difference Test score between
/// a model structure and a reference structure. The score measures how well
/// local inter-atomic distances are preserved.
///
/// # Arguments
///
/// * `model` - The model structure to evaluate
/// * `reference` - The reference structure (ground truth)
/// * `selection` - Atom selection criteria (e.g., CA only, backbone)
/// * `options` - LDDT calculation options (thresholds, inclusion radius)
///
/// # Returns
///
/// `LddtResult` containing the global score, per-threshold scores, and counts.
///
/// # Errors
///
/// - `NoAtomsSelected` if no atoms match the selection
/// - `NoAtomsSelected` if model and reference have no selected atom in common
///
/// # Example
///
/// ```rust,ignore
/// use pdbrust::geometry::{calculate_lddt, LddtOptions, AtomSelection};
///
/// let result = calculate_lddt(&model, &reference, AtomSelection::CaOnly, LddtOptions::default())?;
/// println!("LDDT: {:.4}", result.score);
/// ```
pub fn calculate_lddt(
    model: &PdbStructure,
    reference: &PdbStructure,
    selection: AtomSelection,
    options: LddtOptions,
) -> Result<LddtResult, PdbError> {
    let (model, reference) = (
        model.primary_conformer_cow(),
        reference.primary_conformer_cow(),
    );
    let prepared = prepare(&model, &reference, &selection, &options)?;
    Ok(prepared.global(&options))
}

/// Calculate per-residue LDDT scores.
///
/// Returns LDDT scores for each residue individually, useful for
/// identifying poorly modeled regions.
///
/// # Arguments
///
/// * `model` - The model structure to evaluate
/// * `reference` - The reference structure (ground truth)
/// * `selection` - Atom selection criteria
/// * `options` - LDDT calculation options
///
/// # Returns
///
/// Vector of `PerResidueLddt` for each residue.
///
/// # Example
///
/// ```rust,ignore
/// let per_res = per_residue_lddt(&model, &reference, AtomSelection::CaOnly, LddtOptions::default())?;
/// for r in per_res.iter().filter(|r| r.score < 0.7) {
///     println!("Low LDDT: {}{} = {:.2}", r.residue_id.0, r.residue_id.1, r.score);
/// }
/// ```
pub fn per_residue_lddt(
    model: &PdbStructure,
    reference: &PdbStructure,
    selection: AtomSelection,
    options: LddtOptions,
) -> Result<Vec<PerResidueLddt>, PdbError> {
    let (model, reference) = (
        model.primary_conformer_cow(),
        reference.primary_conformer_cow(),
    );
    let prepared = prepare(&model, &reference, &selection, &options)?;
    Ok(prepared.per_residue(&options))
}

type Point = (f64, f64, f64);

/// Calculate Euclidean distance between two 3D points.
#[inline]
fn distance(p1: &Point, p2: &Point) -> f64 {
    let dx = p1.0 - p2.0;
    let dy = p1.1 - p2.1;
    let dz = p1.2 - p2.2;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Atom names that can be exchanged without changing the molecule, per residue
/// type. A model that names them the other way round is not penalised.
fn symmetric_atom_pairs(residue_name: &str) -> &'static [(&'static str, &'static str)] {
    match residue_name {
        "ASP" => &[("OD1", "OD2")],
        "GLU" => &[("OE1", "OE2")],
        "LEU" => &[("CD1", "CD2")],
        "VAL" => &[("CG1", "CG2")],
        "ARG" => &[("NH1", "NH2")],
        "PHE" | "TYR" => &[("CD1", "CD2"), ("CE1", "CE2")],
        _ => &[],
    }
}

/// lDDT is defined on heavy atoms. The element decides when the file gives
/// one; otherwise the atom name does (`HB2`, `1HB`).
fn is_hydrogen(atom: &Atom) -> bool {
    let element = atom.element.trim();
    if !element.is_empty() {
        return element.eq_ignore_ascii_case("H") || element.eq_ignore_ascii_case("D");
    }
    atom.name
        .trim()
        .trim_start_matches(|c: char| c.is_ascii_digit())
        .starts_with('H')
}

/// (chain, residue number, insertion code, atom name)
type AtomKey<'a> = (&'a str, i32, Option<char>, &'a str);

/// The selected heavy atoms of a structure. An atom listed more than once
/// (alternate locations, several models) is taken the first time.
fn selected_atoms<'a>(structure: &'a PdbStructure, selection: &AtomSelection) -> Vec<&'a Atom> {
    let mut seen: HashSet<AtomKey<'a>> = HashSet::new();
    structure
        .atoms
        .iter()
        .filter(|atom| selection.selects(atom) && !is_hydrogen(atom))
        // The terminal oxygen is left out, as in OpenStructure: predicted
        // models usually lack it, and it is interchangeable with O.
        .filter(|atom| matches!(selection, AtomSelection::Custom(_)) || atom.name.trim() != "OXT")
        .filter(|atom| {
            seen.insert((
                atom.chain_id.as_str(),
                atom.residue_seq,
                atom.ins_code,
                atom.name.trim(),
            ))
        })
        .collect()
}

/// Chain IDs in order of first appearance.
fn chain_order<'a>(atoms: &[&'a Atom]) -> Vec<&'a str> {
    let mut chains: Vec<&str> = Vec::new();
    for atom in atoms {
        if !chains.contains(&atom.chain_id.as_str()) {
            chains.push(atom.chain_id.as_str());
        }
    }
    chains
}

struct ReferenceAtom {
    /// Index into `Prepared::residues`.
    residue: usize,
    position: Point,
    /// Position of the same atom in the model, if the model has it.
    model: Option<Point>,
}

/// Reference atoms paired with the model, ready for scoring.
struct Prepared {
    atoms: Vec<ReferenceAtom>,
    /// (chain, residue number, residue name) in reference order.
    residues: Vec<(String, i32, String)>,
}

/// Pairs each selected reference atom with the model atom of the same chain,
/// residue and name, and settles the naming of symmetric atoms.
fn prepare(
    model: &PdbStructure,
    reference: &PdbStructure,
    selection: &AtomSelection,
    options: &LddtOptions,
) -> Result<Prepared, PdbError> {
    let model_atoms = selected_atoms(model, selection);
    let reference_atoms = selected_atoms(reference, selection);

    if model_atoms.is_empty() {
        return Err(PdbError::NoAtomsSelected(format!(
            "No atoms matching {:?} selection in model structure",
            selection
        )));
    }
    if reference_atoms.is_empty() {
        return Err(PdbError::NoAtomsSelected(format!(
            "No atoms matching {:?} selection in reference structure",
            selection
        )));
    }

    let key = |atom: &'_ Atom, chain: &'_ str| -> (String, i32, Option<char>, String) {
        (
            chain.to_string(),
            atom.residue_seq,
            atom.ins_code,
            atom.name.trim().to_string(),
        )
    };
    let mut model_positions: HashMap<(String, i32, Option<char>, String), Point> = model_atoms
        .iter()
        .map(|a| (key(a, &a.chain_id), (a.x, a.y, a.z)))
        .collect();

    // Chains are paired by ID. When no atom pairs up that way (the chains are
    // named differently), chains are paired in order of appearance.
    if !reference_atoms
        .iter()
        .any(|a| model_positions.contains_key(&key(a, &a.chain_id)))
    {
        let reference_chains = chain_order(&reference_atoms);
        let renamed: HashMap<&str, &str> = chain_order(&model_atoms)
            .into_iter()
            .zip(reference_chains)
            .collect();
        model_positions = model_atoms
            .iter()
            .filter_map(|a| {
                renamed
                    .get(a.chain_id.as_str())
                    .map(|chain| (key(a, chain), (a.x, a.y, a.z)))
            })
            .collect();
        if !reference_atoms
            .iter()
            .any(|a| model_positions.contains_key(&key(a, &a.chain_id)))
        {
            return Err(PdbError::NoAtomsSelected(
                "Model and reference have no atoms in common: residue numbers and atom names \
                 must correspond"
                    .to_string(),
            ));
        }
    }

    let mut atoms = Vec::with_capacity(reference_atoms.len());
    let mut residues: Vec<(String, i32, String)> = Vec::new();
    let mut last: Option<(&str, i32, Option<char>)> = None;
    let mut residue_index: HashMap<(&str, i32, Option<char>), usize> = HashMap::new();
    for atom in &reference_atoms {
        let id = (atom.chain_id.as_str(), atom.residue_seq, atom.ins_code);
        let residue = if last == Some(id) {
            residues.len() - 1
        } else {
            *residue_index.entry(id).or_insert_with(|| {
                residues.push((
                    atom.chain_id.clone(),
                    atom.residue_seq,
                    atom.residue_name.clone(),
                ));
                residues.len() - 1
            })
        };
        last = Some(id);
        atoms.push(ReferenceAtom {
            residue,
            position: (atom.x, atom.y, atom.z),
            model: model_positions.get(&key(atom, &atom.chain_id)).copied(),
        });
    }

    let mut prepared = Prepared { atoms, residues };
    prepared.resolve_symmetric_atoms(&reference_atoms, options);
    Ok(prepared)
}

fn point(position: &Point) -> [f64; 3] {
    [position.0, position.1, position.2]
}

impl Prepared {
    /// The reference atoms filed for searches up to the inclusion radius.
    /// `None` when that cannot be done (a radius or coordinate that is not a
    /// positive finite number); every pair is then tested.
    fn grid(&self, options: &LddtOptions) -> Option<CellGrid> {
        CellGrid::new(
            self.atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| (index, point(&atom.position))),
            options.inclusion_radius,
        )
    }

    /// For every residue with exchangeable atom names, uses the naming under
    /// which the model keeps more of the reference distances from those atoms
    /// to atoms of other residues that have no such ambiguity.
    fn resolve_symmetric_atoms(&mut self, reference_atoms: &[&Atom], options: &LddtOptions) {
        // Per residue: pairs of atom indices that may be exchanged.
        let mut by_residue: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        let mut names: HashMap<(usize, &str), usize> = HashMap::new();
        for (index, atom) in reference_atoms.iter().enumerate() {
            if !symmetric_atom_pairs(&atom.residue_name).is_empty() {
                names.insert((self.atoms[index].residue, atom.name.trim()), index);
            }
        }
        let mut ambiguous = vec![false; self.atoms.len()];
        for (index, atom) in reference_atoms.iter().enumerate() {
            let residue = self.atoms[index].residue;
            for (first, second) in symmetric_atom_pairs(&atom.residue_name) {
                if atom.name.trim() != *first {
                    continue;
                }
                if let Some(&other) = names.get(&(residue, *second)) {
                    if self.atoms[index].model.is_some() && self.atoms[other].model.is_some() {
                        by_residue.entry(residue).or_default().push((index, other));
                        ambiguous[index] = true;
                        ambiguous[other] = true;
                    }
                }
            }
        }

        let grid = self.grid(options);
        let mut neighbours: Vec<usize> = Vec::new();
        let mut swaps: Vec<(usize, usize)> = Vec::new();
        for pairs in by_residue.values() {
            let residue = self.atoms[pairs[0].0].residue;
            let mut kept = 0usize;
            let mut kept_swapped = 0usize;
            for &(a, b) in pairs {
                for (index, swapped) in [(a, b), (b, a)] {
                    let reference = &self.atoms[index].position;
                    let (Some(as_named), Some(exchanged)) =
                        (self.atoms[index].model, self.atoms[swapped].model)
                    else {
                        continue;
                    };
                    neighbours.clear();
                    match &grid {
                        Some(grid) => grid.for_each_near(&point(reference), |k| neighbours.push(k)),
                        None => neighbours.extend(0..self.atoms.len()),
                    }
                    for &other_index in &neighbours {
                        let other = &self.atoms[other_index];
                        if other.residue == residue || ambiguous[other_index] {
                            continue;
                        }
                        let Some(other_model) = other.model else {
                            continue;
                        };
                        let d_ref = distance(reference, &other.position);
                        if d_ref > options.inclusion_radius {
                            continue;
                        }
                        let diff = (d_ref - distance(&as_named, &other_model)).abs();
                        let diff_swapped = (d_ref - distance(&exchanged, &other_model)).abs();
                        for threshold in &options.thresholds {
                            kept += usize::from(diff < *threshold);
                            kept_swapped += usize::from(diff_swapped < *threshold);
                        }
                    }
                }
            }
            if kept_swapped > kept {
                swaps.extend(pairs.iter().copied());
            }
        }
        for (a, b) in swaps {
            let model_a = self.atoms[a].model;
            self.atoms[a].model = self.atoms[b].model;
            self.atoms[b].model = model_a;
        }
    }

    /// Calls `visit(i, j, kept)` for every pair of reference atoms in
    /// different residues within the inclusion radius. `kept[k]` says whether
    /// the model keeps the distance within threshold `k`; a pair with an atom
    /// the model lacks is kept at no threshold. Each pair is visited once,
    /// with `i < j`; the order of the pairs is not specified.
    fn for_each_pair(&self, options: &LddtOptions, mut visit: impl FnMut(usize, usize, &[bool])) {
        let mut kept = vec![false; options.thresholds.len()];
        let grid = self.grid(options);
        let mut neighbours: Vec<usize> = Vec::new();
        for (i, atom_i) in self.atoms.iter().enumerate() {
            neighbours.clear();
            match &grid {
                Some(grid) => grid.for_each_near(&point(&atom_i.position), |j| {
                    if j > i {
                        neighbours.push(j)
                    }
                }),
                None => neighbours.extend(i + 1..self.atoms.len()),
            }
            for &j in &neighbours {
                let atom_j = &self.atoms[j];
                if atom_i.residue == atom_j.residue {
                    continue;
                }
                let d_ref = distance(&atom_i.position, &atom_j.position);
                if d_ref > options.inclusion_radius {
                    continue;
                }
                match (&atom_i.model, &atom_j.model) {
                    (Some(model_i), Some(model_j)) => {
                        let diff = (d_ref - distance(model_i, model_j)).abs();
                        for (k, threshold) in options.thresholds.iter().enumerate() {
                            kept[k] = diff < *threshold;
                        }
                    }
                    _ => kept.fill(false),
                }
                visit(i, j, &kept);
            }
        }
    }

    fn global(&self, options: &LddtOptions) -> LddtResult {
        let mut preserved_counts = vec![0usize; options.thresholds.len()];
        let mut total_pairs = 0usize;
        self.for_each_pair(options, |_, _, kept| {
            for (count, kept) in preserved_counts.iter_mut().zip(kept) {
                *count += usize::from(*kept);
            }
            total_pairs += 1;
        });

        let per_threshold_scores: Vec<f64> = if total_pairs > 0 {
            preserved_counts
                .iter()
                .map(|&count| count as f64 / total_pairs as f64)
                .collect()
        } else {
            vec![1.0; options.thresholds.len()] // Perfect score if no pairs
        };
        let score = if per_threshold_scores.is_empty() {
            1.0
        } else {
            per_threshold_scores.iter().sum::<f64>() / per_threshold_scores.len() as f64
        };

        LddtResult {
            score,
            num_pairs: total_pairs,
            per_threshold_scores,
            num_residues: self.residues.len(),
        }
    }

    fn per_residue(&self, options: &LddtOptions) -> Vec<PerResidueLddt> {
        let num_thresholds = options.thresholds.len();
        // Per residue: distances kept (summed over thresholds) and pairs.
        let mut stats = vec![(0usize, 0usize); self.residues.len()];
        self.for_each_pair(options, |i, j, kept| {
            let kept = kept.iter().filter(|k| **k).count();
            for residue in [self.atoms[i].residue, self.atoms[j].residue] {
                stats[residue].0 += kept;
                stats[residue].1 += 1;
            }
        });

        let mut results: Vec<PerResidueLddt> = self
            .residues
            .iter()
            .zip(stats)
            .map(|((chain, number, name), (kept, pairs))| PerResidueLddt {
                residue_id: (chain.clone(), *number),
                residue_name: name.clone(),
                score: if pairs > 0 && num_thresholds > 0 {
                    kept as f64 / (pairs * num_thresholds) as f64
                } else {
                    1.0 // Perfect score if no pairs (isolated atom)
                },
                num_pairs: pairs,
            })
            .collect();

        // Sort by chain_id then residue_seq; residues that share a number
        // (insertion codes) keep the order of the reference.
        results.sort_by(|a, b| {
            a.residue_id
                .0
                .cmp(&b.residue_id.0)
                .then(a.residue_id.1.cmp(&b.residue_id.1))
        });
        results
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::records::Atom;

    fn create_atom(x: f64, y: f64, z: f64, residue_seq: i32, chain_id: &str) -> Atom {
        Atom {
            serial: residue_seq,
            name: "CA".to_string(),
            alt_loc: None,
            residue_name: "ALA".to_string(),
            chain_id: chain_id.to_string(),
            residue_seq,
            x,
            y,
            z,
            occupancy: 1.0,
            temp_factor: 0.0,
            element: "C".to_string(),
            ins_code: None,
            is_hetatm: false,
        }
    }

    fn create_linear_structure(spacing: f64) -> PdbStructure {
        let mut structure = PdbStructure::new();
        structure.atoms = vec![
            create_atom(0.0, 0.0, 0.0, 1, "A"),
            create_atom(spacing, 0.0, 0.0, 2, "A"),
            create_atom(spacing * 2.0, 0.0, 0.0, 3, "A"),
            create_atom(spacing * 3.0, 0.0, 0.0, 4, "A"),
            create_atom(spacing * 4.0, 0.0, 0.0, 5, "A"),
        ];
        structure
    }

    /// The pairs are found through a grid; the counts must be those of
    /// testing every pair, also for radii the grid cannot be built for.
    #[test]
    fn test_lddt_pairs_equal_testing_every_pair() {
        let mut state = 99u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as f64 / (1u64 << 31) as f64
        };
        let mut reference = PdbStructure::new();
        let mut model = PdbStructure::new();
        for i in 0..400 {
            let (x, y, z) = (
                next() * 60.0 - 30.0,
                next() * 60.0 - 30.0,
                next() * 60.0 - 30.0,
            );
            reference.atoms.push(create_atom(x, y, z, i, "A"));
            model.atoms.push(create_atom(
                x + next() * 3.0,
                y + next() * 3.0,
                z + next() * 3.0,
                i,
                "A",
            ));
        }
        for radius in [15.0, 4.0, 1000.0, 0.0, f64::INFINITY] {
            let options = LddtOptions::default().with_inclusion_radius(radius);
            let thresholds = options.thresholds.clone();
            let mut pairs = 0usize;
            let mut kept = vec![0usize; thresholds.len()];
            for (i, a) in reference.atoms.iter().enumerate() {
                for (j, b) in reference.atoms.iter().enumerate().skip(i + 1) {
                    let d_ref = distance(&(a.x, a.y, a.z), &(b.x, b.y, b.z));
                    if d_ref > radius {
                        continue;
                    }
                    let (ma, mb) = (&model.atoms[i], &model.atoms[j]);
                    let diff = (d_ref - distance(&(ma.x, ma.y, ma.z), &(mb.x, mb.y, mb.z))).abs();
                    pairs += 1;
                    for (count, threshold) in kept.iter_mut().zip(&thresholds) {
                        *count += usize::from(diff < *threshold);
                    }
                }
            }
            let result =
                calculate_lddt(&model, &reference, AtomSelection::CaOnly, options.clone()).unwrap();
            assert_eq!(result.num_pairs, pairs, "radius {radius}");
            if pairs > 0 {
                let expected: Vec<f64> = kept.iter().map(|&k| k as f64 / pairs as f64).collect();
                assert_eq!(result.per_threshold_scores, expected, "radius {radius}");
            }
            let per_residue =
                per_residue_lddt(&model, &reference, AtomSelection::CaOnly, options).unwrap();
            assert_eq!(
                per_residue.iter().map(|r| r.num_pairs).sum::<usize>(),
                2 * pairs
            );
        }
    }

    #[test]
    fn test_lddt_self_comparison() {
        let structure = create_linear_structure(3.8);
        let result = calculate_lddt(
            &structure,
            &structure,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();

        // Self-comparison should have perfect LDDT
        assert!(
            (result.score - 1.0).abs() < 1e-10,
            "Self-LDDT should be 1.0, got {}",
            result.score
        );
    }

    #[test]
    fn test_lddt_translation_invariance() {
        let reference = create_linear_structure(3.8);
        let mut model = create_linear_structure(3.8);

        // Translate the model
        for atom in &mut model.atoms {
            atom.x += 100.0;
            atom.y += 50.0;
            atom.z += 25.0;
        }

        let result = calculate_lddt(
            &model,
            &reference,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();

        // LDDT should be invariant to translation
        assert!(
            (result.score - 1.0).abs() < 1e-10,
            "LDDT should be translation invariant, got {}",
            result.score
        );
    }

    #[test]
    fn test_lddt_rotation_invariance() {
        let reference = create_linear_structure(3.8);
        let mut model = create_linear_structure(3.8);

        // Rotate 90 degrees around z-axis
        for atom in &mut model.atoms {
            let x = atom.x;
            let y = atom.y;
            atom.x = -y;
            atom.y = x;
        }

        let result = calculate_lddt(
            &model,
            &reference,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();

        // LDDT should be invariant to rotation
        assert!(
            (result.score - 1.0).abs() < 1e-10,
            "LDDT should be rotation invariant, got {}",
            result.score
        );
    }

    #[test]
    fn test_lddt_perturbed_structure() {
        let reference = create_linear_structure(3.8);
        let mut model = create_linear_structure(3.8);

        // Perturb one atom significantly
        model.atoms[2].y += 5.0; // Move middle atom by 5 Angstroms

        let result = calculate_lddt(
            &model,
            &reference,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();

        // LDDT should be less than 1.0 for perturbed structure
        assert!(
            result.score < 1.0,
            "LDDT should be < 1.0 for perturbed structure, got {}",
            result.score
        );
        assert!(
            result.score > 0.0,
            "LDDT should be > 0.0 for perturbed structure"
        );
    }

    #[test]
    fn test_lddt_custom_options() {
        let reference = create_linear_structure(3.8);
        let mut model = create_linear_structure(3.8);

        // Larger perturbation that will fail strict thresholds but pass lenient ones
        model.atoms[2].y += 1.5; // 1.5 Angstrom perturbation

        let options_lenient = LddtOptions::default().with_thresholds(vec![2.0, 4.0]);
        let options_strict = LddtOptions::default().with_thresholds(vec![0.5, 1.0]);

        let result_lenient =
            calculate_lddt(&model, &reference, AtomSelection::CaOnly, options_lenient).unwrap();
        let result_strict =
            calculate_lddt(&model, &reference, AtomSelection::CaOnly, options_strict).unwrap();

        // Stricter thresholds should give lower or equal score
        assert!(
            result_strict.score <= result_lenient.score,
            "Stricter thresholds should give lower or equal LDDT: {} vs {}",
            result_strict.score,
            result_lenient.score
        );
    }

    #[test]
    fn test_lddt_inclusion_radius() {
        let reference = create_linear_structure(10.0); // Larger spacing
        let mut model = create_linear_structure(10.0);

        // Perturb distant atom
        model.atoms[4].y += 2.0;

        let options_small_radius = LddtOptions::default().with_inclusion_radius(5.0);
        let options_large_radius = LddtOptions::default().with_inclusion_radius(50.0);

        let result_small = calculate_lddt(
            &model,
            &reference,
            AtomSelection::CaOnly,
            options_small_radius,
        )
        .unwrap();
        let result_large = calculate_lddt(
            &model,
            &reference,
            AtomSelection::CaOnly,
            options_large_radius,
        )
        .unwrap();

        // Smaller radius should have fewer pairs and potentially different score
        assert!(result_small.num_pairs <= result_large.num_pairs);
    }

    #[test]
    fn test_per_residue_lddt() {
        let reference = create_linear_structure(3.8);
        let mut model = create_linear_structure(3.8);

        // Perturb middle residue
        model.atoms[2].y += 5.0;

        let per_res = per_residue_lddt(
            &model,
            &reference,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();

        assert_eq!(per_res.len(), 5, "Should have 5 residues");

        // Find the perturbed residue (residue 3)
        let perturbed = per_res.iter().find(|r| r.residue_id.1 == 3).unwrap();

        // The perturbed residue should have lower LDDT
        let others: Vec<_> = per_res.iter().filter(|r| r.residue_id.1 != 3).collect();
        let avg_others = others.iter().map(|r| r.score).sum::<f64>() / others.len() as f64;

        assert!(
            perturbed.score < avg_others,
            "Perturbed residue should have lower LDDT: {} vs {}",
            perturbed.score,
            avg_others
        );
    }

    #[test]
    fn test_lddt_empty_structure() {
        let structure = PdbStructure::new();

        let result = calculate_lddt(
            &structure,
            &structure,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        );

        assert!(matches!(result, Err(PdbError::NoAtomsSelected(_))));
    }

    #[test]
    fn test_lddt_mismatched_structures() {
        let complete = create_linear_structure(3.8);
        let mut incomplete = create_linear_structure(3.8);
        incomplete.atoms.pop(); // Remove one atom

        // An atom the model lacks counts against it.
        let result = calculate_lddt(
            &incomplete,
            &complete,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();
        assert!(result.score < 1.0);

        // An atom the reference lacks is not scored.
        let result = calculate_lddt(
            &complete,
            &incomplete,
            AtomSelection::CaOnly,
            LddtOptions::default(),
        )
        .unwrap();
        assert!((result.score - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_lddt_options_builder() {
        let options = LddtOptions::new()
            .with_inclusion_radius(10.0)
            .with_thresholds(vec![0.25, 0.5, 1.0]);

        assert_eq!(options.inclusion_radius, 10.0);
        assert_eq!(options.thresholds, vec![0.25, 0.5, 1.0]);
    }

    #[test]
    fn test_distance_function() {
        let p1 = (0.0, 0.0, 0.0);
        let p2 = (3.0, 4.0, 0.0);
        let d = distance(&p1, &p2);
        assert!((d - 5.0).abs() < 1e-10, "Distance should be 5.0, got {}", d);
    }
}
