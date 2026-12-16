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
