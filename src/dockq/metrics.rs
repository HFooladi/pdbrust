//! iRMSD, LRMSD, and DockQ score computation.
//!
//! Computes interface RMSD (iRMSD), ligand RMSD (LRMSD), and the combined
//! DockQ score for protein-protein interface quality assessment.

use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use crate::core::PdbStructure;
use crate::error::PdbError;
use crate::geometry::{apply_transform_to_coords, rmsd_from_coords, superpose_coords};

type CoordPair = (Vec<(f64, f64, f64)>, Vec<(f64, f64, f64)>);

use super::contacts::{ResidueKey, residue_key};

/// Compute the DockQ score from its three components.
///
/// DockQ = (fnat + 1/(1+(iRMSD/1.5)^2) + 1/(1+(LRMSD/8.5)^2)) / 3
pub fn compute_dockq(fnat: f64, irmsd: f64, lrmsd: f64) -> f64 {
    let irmsd_score = 1.0 / (1.0 + (irmsd / 1.5_f64).powi(2));
    let lrmsd_score = 1.0 / (1.0 + (lrmsd / 8.5_f64).powi(2));
    (fnat + irmsd_score + lrmsd_score) / 3.0
}

/// Compute interface RMSD (iRMSD) between model and native.
///
/// `native_interface` holds the native residues within the interface
/// threshold of the other chain. Their backbone atoms are collected from both
/// structures, superposed, and the RMSD is returned.
pub fn compute_irmsd(
    model: &mut Backbones,
    native: &mut Backbones,
    native_interface: &HashSet<ResidueKey>,
    residue_mapping: &HashMap<ResidueKey, ResidueKey>,
) -> Result<f64, PdbError> {
    if native_interface.is_empty() {
        return Err(PdbError::NoInterfaceContacts(
            "No interface residues within the interface threshold".to_string(),
        ));
    }

    // Build reverse mapping: native_key -> model_key
    let reverse_mapping: HashMap<&ResidueKey, &ResidueKey> = residue_mapping
        .iter()
        .map(|(model_key, native_key)| (native_key, model_key))
        .collect();

    // Collect backbone coords for interface residues
    let (native_coords, model_coords) =
        collect_matched_backbone_coords(native, model, native_interface, &reverse_mapping)?;

    if native_coords.len() < 3 {
        return Err(PdbError::InsufficientAtoms(
            "Need at least 3 interface backbone atoms for iRMSD".to_string(),
        ));
    }

    // Superpose and compute RMSD
    let (_, result) = superpose_coords(&model_coords, &native_coords)?;
    Ok(result.rmsd)
}

/// Compute ligand RMSD (LRMSD) between model and native.
///
/// 1. The receptor is the larger native chain, the ligand the smaller one
/// 2. Superpose model receptor onto native receptor
/// 3. Apply the same transformation to model ligand
/// 4. Compute RMSD between transformed model ligand and native ligand
///
/// Backbone atoms are paired through `residue_mapping` (model residue ->
/// native residue) and atom name, so chains need not have the same atoms in
/// the same order.
pub fn compute_lrmsd(
    model: &mut Backbones,
    native: &mut Backbones,
    native_chain_a: &str,
    native_chain_b: &str,
    residue_mapping: &HashMap<ResidueKey, ResidueKey>,
) -> Result<f64, PdbError> {
    let native_a_count = native.chain(native_chain_a).residues.len();
    let native_b_count = native.chain(native_chain_b).residues.len();

    // The receptor is the larger chain. With equal sizes the second chain is
    // the receptor, as in DockQ v2; the choice matters because LRMSD is not
    // symmetric.
    let (native_receptor, native_ligand) = if native_a_count > native_b_count {
        (native_chain_a, native_chain_b)
    } else {
        (native_chain_b, native_chain_a)
    };

    let reverse_mapping: HashMap<&ResidueKey, &ResidueKey> = residue_mapping
        .iter()
        .map(|(model_key, native_key)| (native_key, model_key))
        .collect();

    let receptor = native.chain(native_receptor);
    let (native_receptor_coords, model_receptor_coords) =
        collect_matched_backbone_coords(native, model, &receptor.residues, &reverse_mapping)
            .map_err(|_| {
                PdbError::NoAtomsSelected("No backbone atoms in receptor chain".to_string())
            })?;

    if model_receptor_coords.len() < 3 {
        return Err(PdbError::InsufficientAtoms(
            "Need at least 3 receptor backbone atoms for LRMSD".to_string(),
        ));
    }

    // Superpose model receptor onto native receptor
    let (_, alignment) = superpose_coords(&model_receptor_coords, &native_receptor_coords)?;

    let ligand = native.chain(native_ligand);
    let (native_ligand_coords, model_ligand_coords) =
        collect_matched_backbone_coords(native, model, &ligand.residues, &reverse_mapping)
            .map_err(|_| {
                PdbError::NoAtomsSelected("No backbone atoms in ligand chain".to_string())
            })?;

    // Apply receptor transformation to ligand
    let transformed_ligand = apply_transform_to_coords(
        &model_ligand_coords,
        &alignment.rotation,
        &alignment.translation,
    );

    rmsd_from_coords(&transformed_ligand, &native_ligand_coords)
}

const BACKBONE: [&str; 4] = ["N", "CA", "C", "O"];

/// The polymer residues of one chain and the positions of their backbone
/// atoms.
pub struct ChainBackbone {
    /// The residues, in the order they appear.
    residues: Vec<ResidueKey>,
    /// Backbone atom positions by residue and atom name. The first position
    /// of an atom is kept when it is listed more than once (alternate
    /// locations).
    atoms: HashMap<(ResidueKey, &'static str), (f64, f64, f64)>,
}

/// The backbones of the chains of one structure, each collected the first
/// time it is asked for.
pub struct Backbones<'a> {
    structure: &'a PdbStructure,
    chains: HashMap<String, Rc<ChainBackbone>>,
}

impl<'a> Backbones<'a> {
    pub fn new(structure: &'a PdbStructure) -> Self {
        Self {
            structure,
            chains: HashMap::new(),
        }
    }

    fn chain(&mut self, chain_id: &str) -> Rc<ChainBackbone> {
        if let Some(chain) = self.chains.get(chain_id) {
            return Rc::clone(chain);
        }
        let mut seen = HashSet::new();
        let mut residues = Vec::new();
        let mut atoms = HashMap::new();
        for atom in self
            .structure
            .atoms
            .iter()
            .filter(|a| a.chain_id == chain_id && !a.is_hetatm)
        {
            let key = residue_key(atom);
            if seen.insert(key.clone()) {
                residues.push(key.clone());
            }
            if let Some(name) = BACKBONE.iter().find(|n| **n == atom.name.trim()) {
                atoms
                    .entry((key, *name))
                    .or_insert((atom.x, atom.y, atom.z));
            }
        }
        let chain = Rc::new(ChainBackbone { residues, atoms });
        self.chains.insert(chain_id.to_string(), Rc::clone(&chain));
        chain
    }
}

/// Collect matched backbone atom coordinates for native residues.
///
/// Returns (native_coords, model_coords) for backbone atoms that exist in both
/// structures, in the order of `native_residues`.
fn collect_matched_backbone_coords<'a>(
    native: &mut Backbones,
    model: &mut Backbones,
    native_residues: impl IntoIterator<Item = &'a ResidueKey>,
    reverse_mapping: &HashMap<&ResidueKey, &ResidueKey>,
) -> Result<CoordPair, PdbError> {
    let pairs: Vec<(&ResidueKey, &ResidueKey)> = native_residues
        .into_iter()
        .filter_map(|native_key| {
            reverse_mapping
                .get(native_key)
                .map(|model_key| (native_key, *model_key))
        })
        .collect();
    let mut native_coords = Vec::new();
    let mut model_coords = Vec::new();

    for (native_key, model_key) in pairs {
        let native_chain = native.chain(&native_key.0);
        let model_chain = model.chain(&model_key.0);
        for name in BACKBONE {
            if let (Some(nc), Some(mc)) = (
                native_chain.atoms.get(&(native_key.clone(), name)),
                model_chain.atoms.get(&(model_key.clone(), name)),
            ) {
                native_coords.push(*nc);
                model_coords.push(*mc);
            }
        }
    }

    if native_coords.is_empty() {
        return Err(PdbError::NoAtomsSelected(
            "No matching backbone atoms found".to_string(),
        ));
    }

    Ok((native_coords, model_coords))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dockq_perfect() {
        let score = compute_dockq(1.0, 0.0, 0.0);
        assert!((score - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_dockq_zero_fnat() {
        let score = compute_dockq(0.0, 0.0, 0.0);
        // 0 + 1/(1+0) + 1/(1+0) = 2/3
        assert!((score - 2.0 / 3.0).abs() < 1e-10);
    }

    #[test]
    fn test_dockq_formula() {
        // Known values
        let fnat = 0.5;
        let irmsd = 1.5; // at d0, score = 0.5
        let lrmsd = 8.5; // at d0, score = 0.5
        let expected = (0.5 + 0.5 + 0.5) / 3.0;
        let score = compute_dockq(fnat, irmsd, lrmsd);
        assert!((score - expected).abs() < 1e-10);
    }

    #[test]
    fn test_dockq_quality_boundaries() {
        // Incorrect: < 0.23
        assert!(compute_dockq(0.0, 10.0, 50.0) < 0.23);
        // High: >= 0.80
        assert!(compute_dockq(1.0, 0.5, 1.0) > 0.80);
    }
}
