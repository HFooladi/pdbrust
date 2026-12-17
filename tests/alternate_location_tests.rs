//! Analyses use one position per atom.
//!
//! 8HM2 has alternate locations for THR A 20 (conformer B at occupancy 0.77)
//! and ASN B 25. Every analysis must give the same result on the structure as
//! read and on its primary conformer.

#![cfg(feature = "analysis")]

use pdbrust::{PdbStructure, parse_pdb_file};

fn with_alternate_locations() -> PdbStructure {
    let structure = parse_pdb_file("examples/pdb_files/8HM2.pdb").unwrap();
    assert!(structure.atoms.iter().any(|a| a.alt_loc.is_some()));
    structure
}

#[test]
fn primary_conformer_of_8hm2_takes_the_higher_occupancy() {
    let structure = with_alternate_locations();
    let primary = structure.primary_conformer();

    let extra = structure.atoms.len() - primary.atoms.len();
    assert_eq!(extra, 9, "18 atoms with a code, two conformers each");
    let ca = primary
        .atoms
        .iter()
        .find(|a| a.chain_id == "A" && a.residue_seq == 20 && a.name.trim() == "CA")
        .unwrap();
    assert_eq!(ca.occupancy, 0.77);
    assert_eq!((ca.x, ca.y, ca.z), (-3.782, -22.445, -2.532));
    assert!(primary.atoms.iter().all(|a| a.alt_loc.is_none()));
}

#[cfg(feature = "geometry")]
mod geometry {
    use super::*;
    use pdbrust::geometry::{AtomSelection, LddtOptions};

    #[test]
    fn rmsd_uses_one_position_per_atom() {
        let structure = with_alternate_locations();
        let primary = structure.primary_conformer();

        let rmsd = structure.rmsd_to(&primary).unwrap();
        assert!(rmsd < 1e-9, "RMSD {rmsd}");

        let all_atom = structure
            .rmsd_to_with_selection(&primary, AtomSelection::AllAtoms)
            .unwrap();
        assert!(all_atom < 1e-9, "RMSD {all_atom}");
    }

    #[test]
    fn alignment_uses_one_position_per_atom() {
        let structure = with_alternate_locations();
        let primary = structure.primary_conformer();

        let (aligned, result) = structure.align_to(&primary).unwrap();

        assert!(result.rmsd < 1e-6, "RMSD {}", result.rmsd);
        // The structure that comes back still has every alternate location.
        assert_eq!(aligned.atoms.len(), structure.atoms.len());

        let per_residue = structure.per_residue_rmsd_to(&primary).unwrap();
        assert!(per_residue.iter().all(|r| r.rmsd < 1e-6));
    }

    #[test]
    fn lddt_uses_the_primary_conformer() {
        let structure = with_alternate_locations();
        let primary = structure.primary_conformer();

        for (model, reference) in [(&structure, &primary), (&primary, &structure)] {
            let result = model
                .lddt_to_with_options(reference, AtomSelection::AllAtoms, LddtOptions::default())
                .unwrap();
            assert!((result.score - 1.0).abs() < 1e-12, "lDDT {}", result.score);
        }
        let per_residue = structure
            .per_residue_lddt_to_with_options(
                &primary,
                AtomSelection::AllAtoms,
                LddtOptions::default(),
            )
            .unwrap();
        assert!(per_residue.iter().all(|r| (r.score - 1.0).abs() < 1e-12));
    }
}

#[cfg(feature = "dssp")]
#[test]
fn secondary_structure_uses_the_primary_conformer() {
    let structure = with_alternate_locations();
    let primary = structure.primary_conformer();

    assert_eq!(
        structure.secondary_structure_string(),
        primary.secondary_structure_string()
    );
    assert_eq!(
        structure
            .assign_secondary_structure()
            .residue_assignments
            .len(),
        primary
            .assign_secondary_structure()
            .residue_assignments
            .len()
    );
}

#[cfg(feature = "descriptors")]
#[test]
fn backbone_angles_and_hbonds_use_the_primary_conformer() {
    let structure = with_alternate_locations();
    let primary = structure.primary_conformer();

    let angles = |s: &PdbStructure| -> Vec<(Option<f64>, Option<f64>)> {
        s.phi_psi_angles().iter().map(|r| (r.phi, r.psi)).collect()
    };
    assert_eq!(angles(&structure), angles(&primary));
    assert_eq!(
        structure.mainchain_hbonds().len(),
        primary.mainchain_hbonds().len()
    );
}

#[cfg(feature = "dockq")]
#[test]
fn dockq_uses_the_primary_conformer() {
    let structure = with_alternate_locations();
    let primary = structure.primary_conformer();

    let full = structure.dockq_to(&primary).unwrap();
    let reference = primary.dockq_to(&primary).unwrap();

    assert_eq!(full.interfaces.len(), reference.interfaces.len());
    for (a, b) in full.interfaces.iter().zip(&reference.interfaces) {
        assert_eq!(a.num_native_contacts, b.num_native_contacts);
        assert_eq!(a.num_model_contacts, b.num_model_contacts);
        assert_eq!(a.num_clashes, b.num_clashes);
        assert!(
            a.irmsd < 1e-6 && a.lrmsd < 1e-6,
            "iRMSD {} LRMSD {}",
            a.irmsd,
            a.lrmsd
        );
        assert!((a.dockq - 1.0).abs() < 1e-9);
    }
}

#[cfg(feature = "ligand-quality")]
#[test]
fn ligand_checks_use_the_primary_conformer() {
    use pdbrust::records::Atom;

    // A ligand atom that clashes only with the low-occupancy conformer.
    let mut structure = with_alternate_locations();
    let minor = structure
        .atoms
        .iter()
        .find(|a| {
            a.residue_seq == 20
                && a.chain_id == "A"
                && a.name.trim() == "OG1"
                && a.alt_loc == Some('A')
        })
        .unwrap()
        .clone();
    structure.atoms.push(Atom {
        serial: 99_999,
        name: "C1".to_string(),
        alt_loc: None,
        residue_name: "LIG".to_string(),
        chain_id: "Z".to_string(),
        residue_seq: 900,
        ins_code: None,
        is_hetatm: true,
        x: minor.x + 0.3,
        y: minor.y,
        z: minor.z,
        occupancy: 1.0,
        temp_factor: 20.0,
        element: "C".to_string(),
    });
    let primary = structure.primary_conformer();

    let full = structure.ligand_pose_quality("LIG").unwrap();
    let reference = primary.ligand_pose_quality("LIG").unwrap();

    assert_eq!(full.num_clashes, reference.num_clashes);
    assert_eq!(full.is_geometry_valid, reference.is_geometry_valid);
    assert!(
        (full.min_protein_ligand_distance - reference.min_protein_ligand_distance).abs() < 1e-9
    );
}

#[cfg(feature = "descriptors")]
#[test]
fn residue_level_descriptors_use_the_primary_conformer() {
    let structure = with_alternate_locations();
    let primary = structure.primary_conformer();

    // One alpha carbon per residue: THR A 20 and ASN B 25 are counted once.
    let residues = primary.count_ca_residues();
    assert_eq!(
        structure
            .atoms
            .iter()
            .filter(|a| a.name.trim() == "CA")
            .count(),
        residues + 2
    );
    assert_eq!(structure.count_ca_residues(), residues);
    assert_eq!(structure.aa_composition(), primary.aa_composition());
    assert_eq!(
        structure.missing_residue_ratio(),
        primary.missing_residue_ratio()
    );

    assert_eq!(structure.radius_of_gyration(), primary.radius_of_gyration());
    assert_eq!(structure.max_ca_distance(), primary.max_ca_distance());
    assert_eq!(
        structure.secondary_structure_ratio(),
        primary.secondary_structure_ratio()
    );
    assert_eq!(structure.compactness_index(), primary.compactness_index());
    assert_eq!(structure.ca_density(), primary.ca_density());
    assert_eq!(structure.ca_bounding_box(), primary.ca_bounding_box());

    assert_eq!(structure.distance_matrix_ca().len(), residues);
    assert_eq!(structure.contact_map_ca(8.0).len(), residues);

    assert_eq!(structure.b_factor_mean_ca(), primary.b_factor_mean_ca());
    assert_eq!(structure.b_factor_profile(), primary.b_factor_profile());
    let thr = structure
        .b_factor_profile()
        .into_iter()
        .find(|r| r.chain_id == "A" && r.residue_seq == 20)
        .unwrap();
    assert_eq!(thr.atom_count, 7, "threonine has seven heavy atoms");

    let all = structure.structure_descriptors();
    let one = primary.structure_descriptors();
    assert_eq!(all.num_residues, one.num_residues);
    assert_eq!(all.radius_of_gyration, one.radius_of_gyration);
    assert_eq!(all.compactness_index, one.compactness_index);
    assert_eq!(all.b_factor_mean_ca, one.b_factor_mean_ca);
}

#[cfg(feature = "descriptors")]
#[test]
fn per_atom_b_factor_statistics_still_cover_every_atom() {
    let structure = with_alternate_locations();
    let n = structure.atoms.len() as f64;
    let mean = structure.atoms.iter().map(|a| a.temp_factor).sum::<f64>() / n;
    assert_eq!(structure.b_factor_mean(), mean);
    assert_eq!(
        structure.normalize_b_factors().atoms.len(),
        structure.atoms.len()
    );
    assert_eq!(structure.distance_matrix().len(), structure.atoms.len());
}
