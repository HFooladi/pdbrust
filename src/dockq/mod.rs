//! DockQ v2 interface quality assessment for protein-protein complexes.
//!
//! This module implements the DockQ scoring method for evaluating the quality
//! of modeled protein-protein interfaces. DockQ is the standard metric used
//! in CAPRI and CASP-multimer evaluations.
//!
//! # Feature Flag
//!
//! Enable this module in your `Cargo.toml`:
//!
//! ```toml
//! [dependencies]
//! pdbrust = { version = "0.7", features = ["dockq"] }
//! ```
//!
//! # Quick Start
//!
//! ```rust,ignore
//! use pdbrust::{parse_pdb_file, PdbStructure};
//!
//! let model = parse_pdb_file("model.pdb")?;
//! let native = parse_pdb_file("native.pdb")?;
//!
//! // Compute DockQ with automatic chain mapping
//! let result = model.dockq_to(&native)?;
//! println!("DockQ: {:.4}", result.total_dockq);
//!
//! for iface in &result.interfaces {
//!     println!("Interface {}-{}: DockQ={:.3} fnat={:.3} iRMSD={:.2} LRMSD={:.2}",
//!         iface.native_chains.0, iface.native_chains.1,
//!         iface.dockq, iface.fnat, iface.irmsd, iface.lrmsd);
//! }
//! ```
//!
//! # DockQ Score Components
//!
//! DockQ combines three metrics:
//!
//! - **fnat**: Fraction of native contacts preserved in the model
//! - **iRMSD**: Interface RMSD (backbone atoms at the interface)
//! - **LRMSD**: Ligand RMSD (backbone RMSD of the smaller chain after
//!   receptor alignment)
//!
//! The combined score: `DockQ = (fnat + 1/(1+(iRMSD/1.5)^2) + 1/(1+(LRMSD/8.5)^2)) / 3`
//!
//! # Quality Classification
//!
//! | Quality | DockQ Range |
//! |---------|-------------|
//! | Incorrect | < 0.23 |
//! | Acceptable | 0.23 - 0.49 |
//! | Medium | 0.49 - 0.80 |
//! | High | >= 0.80 |

mod chain_mapping;
mod contacts;
mod metrics;
pub mod sequence_align;

use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use crate::core::PdbStructure;
use crate::error::PdbError;
use crate::geometry::AtomSelection;
use crate::records::Atom;

pub use chain_mapping::find_chain_mapping;
use contacts::ContactPair;
pub use contacts::ResidueKey;
pub use sequence_align::{AlignmentParams, SequenceAlignment, align_sequences, sequence_identity};

/// Options for DockQ calculation.
#[derive(Debug, Clone)]
pub struct DockQOptions {
    /// Distance threshold for fnat contact detection (default: 5.0 A).
    pub contact_threshold: f64,
    /// Distance threshold for identifying interface residues (default: 10.0 A).
    pub interface_threshold: f64,
    /// Atom selection for fnat contact detection (default: AllAtoms for heavy atoms).
    pub fnat_atom_selection: AtomSelection,
    /// Atom selection for iRMSD/LRMSD (default: Backbone).
    pub rmsd_atom_selection: AtomSelection,
    /// Strategy for establishing chain correspondence.
    pub chain_mapping: ChainMappingStrategy,
}

impl Default for DockQOptions {
    fn default() -> Self {
        Self {
            contact_threshold: 5.0,
            interface_threshold: 10.0,
            fnat_atom_selection: AtomSelection::AllAtoms,
            rmsd_atom_selection: AtomSelection::Backbone,
            chain_mapping: ChainMappingStrategy::Auto,
        }
    }
}

/// Strategy for establishing chain correspondence between model and native.
#[derive(Debug, Clone)]
pub enum ChainMappingStrategy {
    /// Automatic: chains are matched by sequence; where several chains have the
    /// same sequence, the pairing with the highest total DockQ is used.
    Auto,
    /// Explicit mapping: vec of (model_chain, native_chain) pairs.
    Explicit(Vec<(String, String)>),
}

/// Result for the entire complex comparison.
#[derive(Debug, Clone)]
pub struct DockQResult {
    /// Per-interface results.
    pub interfaces: Vec<InterfaceResult>,
    /// Average DockQ over all native interfaces (equal weighting).
    pub total_dockq: f64,
    /// Final model-to-native chain mapping used.
    pub chain_mapping: Vec<(String, String)>,
    /// Number of interfaces evaluated.
    pub num_interfaces: usize,
}

/// Result for a single chain-pair interface.
#[derive(Debug, Clone)]
pub struct InterfaceResult {
    /// Chain pair in the native structure (receptor, ligand).
    pub native_chains: (String, String),
    /// Corresponding chain pair in the model.
    pub model_chains: (String, String),
    /// Fraction of native contacts preserved [0, 1].
    pub fnat: f64,
    /// Fraction of non-native contacts in the model.
    pub fnonnat: f64,
    /// Interface RMSD in Angstroms.
    pub irmsd: f64,
    /// Ligand RMSD in Angstroms.
    pub lrmsd: f64,
    /// DockQ score [0, 1].
    pub dockq: f64,
    /// Quality classification.
    pub quality: DockQQuality,
    /// F1 score for contacts.
    pub f1: f64,
    /// Number of contacts in native.
    pub num_native_contacts: usize,
    /// Number of contacts in model.
    pub num_model_contacts: usize,
    /// Number of atomic clashes (< 2.0 A).
    pub num_clashes: usize,
}

/// DockQ quality classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DockQQuality {
    /// DockQ < 0.23
    Incorrect,
    /// 0.23 <= DockQ < 0.49
    Acceptable,
    /// 0.49 <= DockQ < 0.80
    Medium,
    /// DockQ >= 0.80
    High,
}

impl DockQQuality {
    /// Classify a DockQ score.
    pub fn from_score(dockq: f64) -> Self {
        if dockq >= 0.80 {
            DockQQuality::High
        } else if dockq >= 0.49 {
            DockQQuality::Medium
        } else if dockq >= 0.23 {
            DockQQuality::Acceptable
        } else {
            DockQQuality::Incorrect
        }
    }
}

impl std::fmt::Display for DockQQuality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DockQQuality::Incorrect => write!(f, "Incorrect"),
            DockQQuality::Acceptable => write!(f, "Acceptable"),
            DockQQuality::Medium => write!(f, "Medium"),
            DockQQuality::High => write!(f, "High"),
        }
    }
}

/// Compute DockQ for a specific interface (two chain pairs).
pub fn calculate_interface_dockq(
    model: &PdbStructure,
    native: &PdbStructure,
    model_chains: (&str, &str),
    native_chains: (&str, &str),
    options: &DockQOptions,
) -> Result<InterfaceResult, PdbError> {
    let (model, native) = (
        model.primary_conformer_cow(),
        native.primary_conformer_cow(),
    );
    let mut cache = InterfaceCache::new(&model, &native);
    interface_dockq(
        &model,
        &native,
        model_chains,
        native_chains,
        options,
        &mut cache,
    )
}

/// What is computed once for a pair of chains in the native structure.
struct NativePair {
    contacts: HashSet<ContactPair>,
    interface_residues: HashSet<ResidueKey>,
}

/// What is computed once for a pair of chains in the model.
struct ModelPair {
    contacts: HashSet<ContactPair>,
    num_clashes: usize,
}

/// Results already computed while trying chain mappings. Different mappings
/// share chain pairs and interfaces, and the all-atom distance searches are
/// the expensive part, so each is done once. Valid for one model, one native
/// and one set of options.
struct InterfaceCache<'a> {
    /// The heavy polymer atoms of the native chains.
    native_atoms: HashMap<String, Rc<Vec<&'a Atom>>>,
    /// The heavy polymer atoms of the model chains.
    model_atoms: HashMap<String, Rc<Vec<&'a Atom>>>,
    /// The backbone atoms of the native chains.
    native_backbones: metrics::Backbones<'a>,
    /// The backbone atoms of the model chains.
    model_backbones: metrics::Backbones<'a>,
    /// Keyed by the two native chains in sorted order.
    native_pair: HashMap<(String, String), Rc<NativePair>>,
    /// Keyed by the two model chains in sorted order.
    model_pair: HashMap<(String, String), Rc<ModelPair>>,
    /// (model chain, native chain) -> model residue -> native residue.
    residue_mapping: HashMap<(String, String), Rc<HashMap<ResidueKey, ResidueKey>>>,
    /// (model chain a, model chain b, native chain a, native chain b) -> result.
    interface: HashMap<(String, String, String, String), Option<InterfaceResult>>,
}

fn sorted_pair(a: &str, b: &str) -> (String, String) {
    if a <= b {
        (a.to_string(), b.to_string())
    } else {
        (b.to_string(), a.to_string())
    }
}

/// The heavy polymer atoms of a chain, collected the first time.
fn chain_atoms<'a>(
    known: &mut HashMap<String, Rc<Vec<&'a Atom>>>,
    structure: &'a PdbStructure,
    chain: &str,
) -> Rc<Vec<&'a Atom>> {
    if let Some(atoms) = known.get(chain) {
        return Rc::clone(atoms);
    }
    let atoms = Rc::new(contacts::chain_heavy_atoms(structure, chain));
    known.insert(chain.to_string(), Rc::clone(&atoms));
    atoms
}

impl<'a> InterfaceCache<'a> {
    fn new(model: &'a PdbStructure, native: &'a PdbStructure) -> Self {
        Self {
            native_atoms: HashMap::new(),
            model_atoms: HashMap::new(),
            native_backbones: metrics::Backbones::new(native),
            model_backbones: metrics::Backbones::new(model),
            native_pair: HashMap::new(),
            model_pair: HashMap::new(),
            residue_mapping: HashMap::new(),
            interface: HashMap::new(),
        }
    }

    fn native_pair(
        &mut self,
        native: &'a PdbStructure,
        a: &str,
        b: &str,
        options: &DockQOptions,
    ) -> Rc<NativePair> {
        let key = sorted_pair(a, b);
        if let Some(pair) = self.native_pair.get(&key) {
            return Rc::clone(pair);
        }
        let atoms_a = chain_atoms(&mut self.native_atoms, native, a);
        let atoms_b = chain_atoms(&mut self.native_atoms, native, b);
        let contacts = contacts::contacts_between(&atoms_a, &atoms_b, options.contact_threshold);
        // Not needed when there are no contacts: the interface is not scored.
        let interface_residues = if contacts.is_empty() {
            HashSet::new()
        } else {
            contacts::interface_residues_between(&atoms_a, &atoms_b, options.interface_threshold)
        };
        let pair = Rc::new(NativePair {
            contacts,
            interface_residues,
        });
        self.native_pair.insert(key, Rc::clone(&pair));
        pair
    }

    fn model_pair(
        &mut self,
        model: &'a PdbStructure,
        a: &str,
        b: &str,
        options: &DockQOptions,
    ) -> Rc<ModelPair> {
        let key = sorted_pair(a, b);
        if let Some(pair) = self.model_pair.get(&key) {
            return Rc::clone(pair);
        }
        let atoms_a = chain_atoms(&mut self.model_atoms, model, a);
        let atoms_b = chain_atoms(&mut self.model_atoms, model, b);
        let pair = Rc::new(ModelPair {
            contacts: contacts::contacts_between(&atoms_a, &atoms_b, options.contact_threshold),
            num_clashes: contacts::clashes_between(&atoms_a, &atoms_b),
        });
        self.model_pair.insert(key, Rc::clone(&pair));
        pair
    }

    fn residue_mapping(
        &mut self,
        model: &PdbStructure,
        native: &PdbStructure,
        model_chain: &str,
        native_chain: &str,
    ) -> Rc<HashMap<ResidueKey, ResidueKey>> {
        Rc::clone(
            self.residue_mapping
                .entry((model_chain.to_string(), native_chain.to_string()))
                .or_insert_with(|| {
                    Rc::new(chain_mapping::build_residue_mapping(
                        model,
                        native,
                        model_chain,
                        native_chain,
                    ))
                }),
        )
    }
}

fn interface_dockq<'a>(
    model: &'a PdbStructure,
    native: &'a PdbStructure,
    model_chains: (&str, &str),
    native_chains: (&str, &str),
    options: &DockQOptions,
    cache: &mut InterfaceCache<'a>,
) -> Result<InterfaceResult, PdbError> {
    let native_pair = cache.native_pair(native, native_chains.0, native_chains.1, options);
    if native_pair.contacts.is_empty() {
        return Err(PdbError::NoInterfaceContacts(format!(
            "No contacts between chains {} and {} in native (threshold: {} A)",
            native_chains.0, native_chains.1, options.contact_threshold
        )));
    }
    let model_pair = cache.model_pair(model, model_chains.0, model_chains.1, options);

    // Residue mapping for both chain pairs
    let mut residue_mapping: HashMap<ResidueKey, ResidueKey> = HashMap::new();
    for (model_chain, native_chain) in [
        (model_chains.0, native_chains.0),
        (model_chains.1, native_chains.1),
    ] {
        let map = cache.residue_mapping(model, native, model_chain, native_chain);
        residue_mapping.extend(map.iter().map(|(k, v)| (k.clone(), v.clone())));
    }

    let contact_result = contacts::compare_contacts(
        &native_pair.contacts,
        &model_pair.contacts,
        &residue_mapping,
    );

    let irmsd = metrics::compute_irmsd(
        &mut cache.model_backbones,
        &mut cache.native_backbones,
        &native_pair.interface_residues,
        &residue_mapping,
    )
    .unwrap_or(f64::INFINITY);

    let lrmsd = metrics::compute_lrmsd(
        &mut cache.model_backbones,
        &mut cache.native_backbones,
        native_chains.0,
        native_chains.1,
        &residue_mapping,
    )
    .unwrap_or(f64::INFINITY);

    let dockq = metrics::compute_dockq(contact_result.fnat, irmsd, lrmsd);
    let quality = DockQQuality::from_score(dockq);

    Ok(InterfaceResult {
        native_chains: (native_chains.0.to_string(), native_chains.1.to_string()),
        model_chains: (model_chains.0.to_string(), model_chains.1.to_string()),
        fnat: contact_result.fnat,
        fnonnat: contact_result.fnonnat,
        irmsd,
        lrmsd,
        dockq,
        quality,
        f1: contact_result.f1,
        num_native_contacts: contact_result.num_native_contacts,
        num_model_contacts: contact_result.num_model_contacts,
        num_clashes: model_pair.num_clashes,
    })
}

/// Scores every candidate chain mapping and returns the one with the highest
/// sum of interface DockQ scores, as DockQ v2 does. Chains with the same
/// sequence (homo-oligomers) cannot be paired from the sequence alone.
fn best_automatic_mapping(
    model: &PdbStructure,
    native: &PdbStructure,
    options: &DockQOptions,
) -> Result<DockQResult, PdbError> {
    let candidates = chain_mapping::candidate_chain_mappings(model, native)?;
    let mut cache = InterfaceCache::new(model, native);
    let mut best: Option<(f64, DockQResult)> = None;
    let mut last_error = None;

    for mapping in &candidates {
        match compute_all_interfaces(model, native, mapping, options, &mut cache) {
            Ok(result) => {
                let score: f64 = result.interfaces.iter().map(|i| i.dockq).sum();
                // The sequence-based mapping comes first and wins ties.
                if best.as_ref().is_none_or(|(s, _)| score > *s + 1e-9) {
                    best = Some((score, result));
                }
            }
            Err(error) => last_error = Some(error),
        }
    }

    match (best, last_error) {
        (Some((_, result)), _) => Ok(result),
        (None, Some(error)) => Err(error),
        (None, None) => Err(PdbError::NoChainMapping(
            "Could not find any chain correspondence".to_string(),
        )),
    }
}

/// Compute DockQ for all interfaces in a complex.
fn compute_all_interfaces<'a>(
    model: &'a PdbStructure,
    native: &'a PdbStructure,
    mapping: &[(String, String)],
    options: &DockQOptions,
    cache: &mut InterfaceCache<'a>,
) -> Result<DockQResult, PdbError> {
    // Find all native chain pairs that have interface contacts
    let native_chain_ids: Vec<&str> = mapping.iter().map(|(_, n)| n.as_str()).collect();

    let mut interfaces = Vec::new();

    for i in 0..native_chain_ids.len() {
        for j in (i + 1)..native_chain_ids.len() {
            let nc_a = native_chain_ids[i];
            let nc_b = native_chain_ids[j];

            // Only native chain pairs in contact are interfaces
            if cache
                .native_pair(native, nc_a, nc_b, options)
                .contacts
                .is_empty()
            {
                continue;
            }

            // Find corresponding model chains
            let mc_a = mapping
                .iter()
                .find(|(_, n)| n == nc_a)
                .map(|(m, _)| m.as_str());
            let mc_b = mapping
                .iter()
                .find(|(_, n)| n == nc_b)
                .map(|(m, _)| m.as_str());

            if let (Some(mc_a), Some(mc_b)) = (mc_a, mc_b) {
                let key = (
                    mc_a.to_string(),
                    mc_b.to_string(),
                    nc_a.to_string(),
                    nc_b.to_string(),
                );
                let result = match cache.interface.get(&key) {
                    Some(result) => result.clone(),
                    None => {
                        let result = interface_dockq(
                            model,
                            native,
                            (mc_a, mc_b),
                            (nc_a, nc_b),
                            options,
                            cache,
                        )
                        .ok();
                        cache.interface.insert(key, result.clone());
                        result
                    }
                };
                // Interfaces that can't be computed are skipped
                if let Some(iface_result) = result {
                    interfaces.push(iface_result);
                }
            }
        }
    }

    if interfaces.is_empty() {
        return Err(PdbError::NoInterfaceContacts(
            "No interfaces with contacts found between mapped chains".to_string(),
        ));
    }

    // Average DockQ over all native interfaces (equal weighting, matching DockQ v2)
    let total_dockq = interfaces.iter().map(|i| i.dockq).sum::<f64>() / interfaces.len() as f64;

    let num_interfaces = interfaces.len();

    Ok(DockQResult {
        interfaces,
        total_dockq,
        chain_mapping: mapping.to_vec(),
        num_interfaces,
    })
}

/// Extension methods for PdbStructure providing DockQ functionality.
impl PdbStructure {
    /// Compute DockQ between this (model) and a reference (native) complex.
    ///
    /// Chains are matched by sequence. Chains with the same sequence (as in a
    /// homo-oligomer) are paired the way that gives the highest total DockQ,
    /// as DockQ v2 does. All native interfaces with contacts are scored.
    ///
    /// # Arguments
    /// * `native` - The reference (native/crystal) structure
    ///
    /// # Returns
    /// [`DockQResult`] containing per-interface scores and overall DockQ
    ///
    /// # Errors
    /// - `NoChainMapping` if no chain correspondence can be found
    /// - `NoInterfaceContacts` if no interfaces with contacts are found
    ///
    /// # Example
    ///
    /// ```rust,ignore
    /// let result = model.dockq_to(&native)?;
    /// println!("DockQ: {:.4} ({})", result.total_dockq,
    ///     result.interfaces[0].quality);
    /// ```
    pub fn dockq_to(&self, native: &PdbStructure) -> Result<DockQResult, PdbError> {
        self.dockq_to_with_options(native, DockQOptions::default())
    }

    /// Compute DockQ with custom options.
    ///
    /// # Arguments
    /// * `native` - The reference (native/crystal) structure
    /// * `options` - Custom options for thresholds, atom selection, and chain mapping
    ///
    /// # Returns
    /// [`DockQResult`] containing per-interface scores and overall DockQ
    ///
    /// # Example
    ///
    /// ```rust,ignore
    /// use pdbrust::dockq::{DockQOptions, ChainMappingStrategy};
    ///
    /// let options = DockQOptions {
    ///     chain_mapping: ChainMappingStrategy::Explicit(vec![
    ///         ("A".to_string(), "A".to_string()),
    ///         ("B".to_string(), "B".to_string()),
    ///     ]),
    ///     ..Default::default()
    /// };
    ///
    /// let result = model.dockq_to_with_options(&native, options)?;
    /// ```
    pub fn dockq_to_with_options(
        &self,
        native: &PdbStructure,
        options: DockQOptions,
    ) -> Result<DockQResult, PdbError> {
        // One position per atom: see `PdbStructure::primary_conformer`.
        let (model, native) = (self.primary_conformer_cow(), native.primary_conformer_cow());
        let mut cache = InterfaceCache::new(&model, &native);
        match &options.chain_mapping {
            ChainMappingStrategy::Auto => best_automatic_mapping(&model, &native, &options),
            ChainMappingStrategy::Explicit(mapping) => {
                compute_all_interfaces(&model, &native, mapping, &options, &mut cache)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::records::Atom;

    #[allow(clippy::too_many_arguments)]
    fn create_atom(
        serial: i32,
        name: &str,
        residue_name: &str,
        chain_id: &str,
        residue_seq: i32,
        x: f64,
        y: f64,
        z: f64,
        element: &str,
    ) -> Atom {
        Atom {
            serial,
            name: name.to_string(),
            alt_loc: None,
            residue_name: residue_name.to_string(),
            chain_id: chain_id.to_string(),
            residue_seq,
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

    fn create_two_chain_complex() -> PdbStructure {
        let mut structure = PdbStructure::new();
        // Chain A: 4 residues along x-axis
        // Chain B: 4 residues along x-axis, offset in y by 4.0 A (within contact distance)
        let mut serial = 1;
        for i in 0..4 {
            let x = i as f64 * 3.8;
            let resname = match i {
                0 => "ALA",
                1 => "GLY",
                2 => "VAL",
                _ => "LEU",
            };
            // Chain A backbone
            structure.atoms.push(create_atom(
                serial,
                "N",
                resname,
                "A",
                i + 1,
                x - 0.5,
                0.0,
                0.0,
                "N",
            ));
            serial += 1;
            structure.atoms.push(create_atom(
                serial,
                "CA",
                resname,
                "A",
                i + 1,
                x,
                0.0,
                0.0,
                "C",
            ));
            serial += 1;
            structure.atoms.push(create_atom(
                serial,
                "C",
                resname,
                "A",
                i + 1,
                x + 0.5,
                0.0,
                0.0,
                "C",
            ));
            serial += 1;
            structure.atoms.push(create_atom(
                serial,
                "O",
                resname,
                "A",
                i + 1,
                x + 0.5,
                0.5,
                0.0,
                "O",
            ));
            serial += 1;
        }
        for i in 0..4 {
            let x = i as f64 * 3.8;
            let resname = match i {
                0 => "ILE",
                1 => "PHE",
                2 => "TRP",
                _ => "TYR",
            };
            // Chain B backbone, 4.0 A above chain A in y
            structure.atoms.push(create_atom(
                serial,
                "N",
                resname,
                "B",
                i + 1,
                x - 0.5,
                4.0,
                0.0,
                "N",
            ));
            serial += 1;
            structure.atoms.push(create_atom(
                serial,
                "CA",
                resname,
                "B",
                i + 1,
                x,
                4.0,
                0.0,
                "C",
            ));
            serial += 1;
            structure.atoms.push(create_atom(
                serial,
                "C",
                resname,
                "B",
                i + 1,
                x + 0.5,
                4.0,
                0.0,
                "C",
            ));
            serial += 1;
            structure.atoms.push(create_atom(
                serial,
                "O",
                resname,
                "B",
                i + 1,
                x + 0.5,
                4.5,
                0.0,
                "O",
            ));
            serial += 1;
        }
        structure
    }

    #[test]
    fn test_dockq_self_comparison() {
        let structure = create_two_chain_complex();
        let result = structure.dockq_to(&structure).unwrap();

        assert!(
            (result.total_dockq - 1.0).abs() < 1e-6,
            "Self-comparison DockQ should be 1.0, got {}",
            result.total_dockq
        );

        for iface in &result.interfaces {
            assert!(
                (iface.fnat - 1.0).abs() < 1e-6,
                "Self-comparison fnat should be 1.0"
            );
            assert!(iface.irmsd < 1e-6, "Self-comparison iRMSD should be ~0");
            assert!(iface.lrmsd < 1e-6, "Self-comparison LRMSD should be ~0");
            assert_eq!(iface.quality, DockQQuality::High);
        }
    }

    #[test]
    fn test_dockq_quality_classification() {
        assert_eq!(DockQQuality::from_score(0.0), DockQQuality::Incorrect);
        assert_eq!(DockQQuality::from_score(0.22), DockQQuality::Incorrect);
        assert_eq!(DockQQuality::from_score(0.23), DockQQuality::Acceptable);
        assert_eq!(DockQQuality::from_score(0.48), DockQQuality::Acceptable);
        assert_eq!(DockQQuality::from_score(0.49), DockQQuality::Medium);
        assert_eq!(DockQQuality::from_score(0.79), DockQQuality::Medium);
        assert_eq!(DockQQuality::from_score(0.80), DockQQuality::High);
        assert_eq!(DockQQuality::from_score(1.0), DockQQuality::High);
    }

    #[test]
    fn test_dockq_explicit_mapping() {
        let structure = create_two_chain_complex();
        let options = DockQOptions {
            chain_mapping: ChainMappingStrategy::Explicit(vec![
                ("A".to_string(), "A".to_string()),
                ("B".to_string(), "B".to_string()),
            ]),
            ..Default::default()
        };

        let result = structure
            .dockq_to_with_options(&structure, options)
            .unwrap();
        assert!((result.total_dockq - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_dockq_translated_model() {
        let native = create_two_chain_complex();
        let mut model = native.clone();

        // Translate all atoms - contacts should be preserved (fnat=1)
        // but iRMSD and LRMSD should be > 0
        for atom in &mut model.atoms {
            atom.x += 2.0;
            atom.y += 1.0;
        }

        let options = DockQOptions {
            chain_mapping: ChainMappingStrategy::Explicit(vec![
                ("A".to_string(), "A".to_string()),
                ("B".to_string(), "B".to_string()),
            ]),
            ..Default::default()
        };

        let result = model.dockq_to_with_options(&native, options).unwrap();

        // Contacts should be preserved since both chains moved together
        for iface in &result.interfaces {
            assert!(
                (iface.fnat - 1.0).abs() < 1e-6,
                "fnat should be 1.0 for rigid body translation, got {}",
                iface.fnat
            );
        }
    }
}
