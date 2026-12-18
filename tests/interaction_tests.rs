//! Integration tests for protein-ligand interaction analysis.

#![cfg(feature = "descriptors")]

use pdbrust::descriptors::PiStackingKind;
use pdbrust::{PdbStructure, parse_pdb_file, parse_pdb_string};

/// Create a structure with a protein and a ligand
#[cfg(feature = "descriptors")]
fn create_protein_ligand_structure() -> PdbStructure {
    let pdb_content = r#"
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.246   2.382   0.000  1.00 20.00           O
ATOM      5  N   LYS A   2       3.320   1.567   0.000  1.00 20.00           N
ATOM      6  CA  LYS A   2       3.954   2.881   0.000  1.00 20.00           C
ATOM      7  C   LYS A   2       5.464   2.771   0.000  1.00 20.00           C
ATOM      8  O   LYS A   2       6.108   1.726   0.000  1.00 20.00           O
ATOM      9  NZ  LYS A   2       4.500   4.000   0.000  1.00 20.00           N
ATOM     10  N   SER A   3       6.012   3.973   0.000  1.00 20.00           N
ATOM     11  CA  SER A   3       7.445   4.145   0.000  1.00 20.00           C
ATOM     12  C   SER A   3       8.115   2.811   0.000  1.00 20.00           C
ATOM     13  O   SER A   3       7.418   1.800   0.000  1.00 20.00           O
ATOM     14  OG  SER A   3       7.500   5.500   0.000  1.00 20.00           O
HETATM   15  C1  ATP A 100       5.000   5.000   0.000  1.00 20.00           C
HETATM   16  O1  ATP A 100       4.000   5.500   0.500  1.00 20.00           O
HETATM   17  N1  ATP A 100       5.500   5.500  -0.500  1.00 20.00           N
END
"#;
    parse_pdb_string(pdb_content).unwrap()
}

/// Create a structure without ligands
#[cfg(feature = "descriptors")]
fn create_protein_only_structure() -> PdbStructure {
    let pdb_content = r#"
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.246   2.382   0.000  1.00 20.00           O
END
"#;
    parse_pdb_string(pdb_content).unwrap()
}

#[test]
#[cfg(feature = "descriptors")]
fn test_binding_site_basic() {
    let structure = create_protein_ligand_structure();

    let site = structure.binding_site("ATP", 6.0);
    assert!(site.is_some());

    let site = site.unwrap();
    assert_eq!(site.ligand_name, "ATP");
    assert!(!site.contact_residues.is_empty());

    println!("Binding site for ATP:");
    println!("  Contact residues: {}", site.num_residues());
    for res in &site.contact_residues {
        println!(
            "    {}{} {}: {:.2} Å",
            res.chain_id, res.residue_seq, res.residue_name, res.min_distance
        );
    }
}

#[test]
#[cfg(feature = "descriptors")]
fn test_binding_site_not_found() {
    let structure = create_protein_ligand_structure();

    let site = structure.binding_site("XXX", 5.0);
    assert!(site.is_none());
}

#[test]
#[cfg(feature = "descriptors")]
fn test_binding_site_no_ligands() {
    let structure = create_protein_only_structure();

    let site = structure.binding_site("ATP", 5.0);
    assert!(site.is_none());
}

#[test]
#[cfg(feature = "descriptors")]
fn test_binding_site_distance_cutoff() {
    let structure = create_protein_ligand_structure();

    // Smaller cutoff = fewer contacts
    let site_small = structure.binding_site("ATP", 3.0);
    let site_large = structure.binding_site("ATP", 10.0);

    if let (Some(s1), Some(s2)) = (site_small, site_large) {
        assert!(s1.num_residues() <= s2.num_residues());
    }
}

#[test]
#[cfg(feature = "descriptors")]
fn test_ligand_interactions_basic() {
    let structure = create_protein_ligand_structure();

    let profile = structure.ligand_interactions("ATP");
    assert!(profile.is_some());

    let profile = profile.unwrap();
    assert_eq!(profile.ligand_name, "ATP");
    assert!(!profile.contact_residues.is_empty());

    println!("Ligand interactions for ATP:");
    println!("  Contact residues: {}", profile.contact_residues.len());
    println!("  H-bonds: {}", profile.hydrogen_bonds.len());
    println!("  Salt bridges: {}", profile.salt_bridges.len());
    println!(
        "  Hydrophobic contacts: {}",
        profile.hydrophobic_contacts.len()
    );
    println!("  Total interactions: {}", profile.total_interactions());
}

#[test]
#[cfg(feature = "descriptors")]
fn test_ligand_interactions_not_found() {
    let structure = create_protein_ligand_structure();

    let profile = structure.ligand_interactions("XXX");
    assert!(profile.is_none());
}

#[test]
#[cfg(feature = "descriptors")]
fn test_all_ligand_interactions() {
    let structure = create_protein_ligand_structure();

    let profiles = structure.all_ligand_interactions();

    // Should find ATP
    assert!(!profiles.is_empty());

    for profile in &profiles {
        println!(
            "Ligand {}: {} contacts, {} total interactions",
            profile.ligand_name,
            profile.contact_residues.len(),
            profile.total_interactions()
        );
    }
}

#[test]
#[cfg(feature = "descriptors")]
fn test_all_ligand_interactions_no_ligands() {
    let structure = create_protein_only_structure();

    let profiles = structure.all_ligand_interactions();
    assert!(profiles.is_empty());
}

#[test]
#[cfg(feature = "descriptors")]
fn test_binding_site_residues_by_distance() {
    let structure = create_protein_ligand_structure();

    if let Some(site) = structure.binding_site("ATP", 10.0) {
        let sorted = site.residues_by_distance();

        // Verify sorted by distance
        for i in 1..sorted.len() {
            assert!(sorted[i - 1].min_distance <= sorted[i].min_distance);
        }
    }
}

#[test]
#[cfg(feature = "descriptors")]
fn test_contact_residue_fields() {
    let structure = create_protein_ligand_structure();

    if let Some(site) = structure.binding_site("ATP", 10.0) {
        for res in &site.contact_residues {
            // All fields should be populated
            assert!(!res.chain_id.is_empty());
            assert!(!res.residue_name.is_empty());
            assert!(res.min_distance > 0.0);
            assert!(res.num_contacts > 0);
        }
    }
}

// ---------------------------------------------------------------------------
// Interaction criteria, on small built structures
// ---------------------------------------------------------------------------

/// One atom of a built structure: HETATM?, atom name, residue name, chain,
/// residue number, position, element.
type AtomSpec<'a> = (bool, &'a str, &'a str, char, i32, [f64; 3], &'a str);

fn build(atoms: &[AtomSpec]) -> PdbStructure {
    let mut text = String::new();
    for (serial, (hetatm, name, residue, chain, number, p, element)) in atoms.iter().enumerate() {
        let record = if *hetatm { "HETATM" } else { "ATOM  " };
        text.push_str(&format!(
            "{record}{:5} {name:<4} {residue:>3} {chain}{number:4}    {:8.3}{:8.3}{:8.3}  1.00 20.00          {element:>2}\n",
            serial + 1,
            p[0],
            p[1],
            p[2]
        ));
    }
    text.push_str("END\n");
    parse_pdb_string(&text).unwrap()
}

/// The six positions of a benzene ring around `center`, in the plane spanned by `u` and `v`.
fn hexagon(center: [f64; 3], u: [f64; 3], v: [f64; 3]) -> Vec<[f64; 3]> {
    (0..6)
        .map(|k| {
            let angle = (k as f64) * std::f64::consts::PI / 3.0;
            let (c, s) = (1.39 * angle.cos(), 1.39 * angle.sin());
            [
                center[0] + c * u[0] + s * v[0],
                center[1] + c * u[1] + s * v[1],
                center[2] + c * u[2] + s * v[2],
            ]
        })
        .collect()
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];
const PHE_RING: [&str; 6] = ["CG", "CD1", "CE1", "CZ", "CE2", "CD2"];
const BENZENE: [&str; 6] = ["C1", "C2", "C3", "C4", "C5", "C6"];

fn ring<'a>(
    hetatm: bool,
    names: &[&'a str; 6],
    residue: &'a str,
    number: i32,
    at: Vec<[f64; 3]>,
) -> Vec<AtomSpec<'a>> {
    names
        .iter()
        .zip(at)
        .map(|(name, p)| (hetatm, *name, residue, 'A', number, p, "C"))
        .collect()
}

/// A lysine amine 3.0 A from the centre of the two oxygens of the acid group
/// of a ligand; with `ester`, one oxygen carries a methyl group instead.
fn lysine_and_acid(ester: bool) -> PdbStructure {
    let mut atoms: Vec<AtomSpec> = vec![
        (false, "CE", "LYS", 'A', 1, [0.0, 5.1, 0.0], "C"),
        (false, "NZ", "LYS", 'A', 1, [0.0, 3.6, 0.0], "N"),
        (true, "CH3", "ACT", 'A', 101, [0.0, -1.5, 0.0], "C"),
        (true, "C", "ACT", 'A', 101, [0.0, 0.0, 0.0], "C"),
        (true, "O", "ACT", 'A', 101, [1.1, 0.6, 0.0], "O"),
        (true, "OXT", "ACT", 'A', 101, [-1.1, 0.6, 0.0], "O"),
    ];
    if ester {
        atoms.push((true, "CM", "ACT", 'A', 101, [-2.3, 0.0, 0.0], "C"));
    }
    build(&atoms)
}

#[test]
fn a_carboxylate_and_a_lysine_form_a_salt_bridge_and_no_hydrogen_bond() {
    let profile = lysine_and_acid(false).ligand_interactions("ACT").unwrap();
    assert_eq!(profile.salt_bridges.len(), 1);
    let bridge = &profile.salt_bridges[0];
    assert!(bridge.protein_positive);
    assert_eq!(bridge.protein_resname, "LYS");
    assert_eq!(bridge.protein_atoms, ["NZ"]);
    assert_eq!(bridge.ligand_atoms, ["O", "OXT"]);
    assert!((bridge.distance - 3.0).abs() < 1e-6, "{}", bridge.distance);
    // The same two groups are not also reported as hydrogen bonded.
    assert!(profile.hydrogen_bonds.is_empty());
}

#[test]
fn an_ester_is_not_a_charged_group() {
    let profile = lysine_and_acid(true).ligand_interactions("ACT").unwrap();
    assert!(profile.salt_bridges.is_empty());
    // Without the salt bridge, the amine donates to the carbonyl oxygen.
    assert_eq!(profile.hydrogen_bonds.len(), 1);
    assert_eq!(profile.hydrogen_bonds[0].ligand_atom, "O");
    assert!(profile.hydrogen_bonds[0].is_protein_donor);
}

/// A serine hydroxyl and the carbonyl oxygen of an acetone molecule placed at `oxygen`.
fn serine_and_acetone(oxygen: [f64; 3]) -> PdbStructure {
    // The rest of the acetone points away from the serine oxygen.
    let og = [1.43, 0.0, 0.0];
    let d = [oxygen[0] - og[0], oxygen[1] - og[1], oxygen[2] - og[2]];
    let length = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let (ux, uy) = (d[0] / length, d[1] / length);
    let carbon = [oxygen[0] + 1.22 * ux, oxygen[1] + 1.22 * uy, 0.0];
    let methyl = |sign: f64| {
        // 60 degrees either side of the C=O direction
        let (c, s) = (0.5, sign * 0.866);
        [
            carbon[0] + 1.5 * (c * ux - s * uy),
            carbon[1] + 1.5 * (s * ux + c * uy),
            0.0,
        ]
    };
    build(&[
        (false, "CB", "SER", 'A', 1, [0.0, 0.0, 0.0], "C"),
        (false, "OG", "SER", 'A', 1, og, "O"),
        (true, "O", "ACN", 'A', 101, oxygen, "O"),
        (true, "C", "ACN", 'A', 101, carbon, "C"),
        (true, "C1", "ACN", 'A', 101, methyl(1.0), "C"),
        (true, "C2", "ACN", 'A', 101, methyl(-1.0), "C"),
    ])
}

#[test]
fn a_hydroxyl_donates_to_an_acceptor_its_hydrogen_can_point_at() {
    // 2.8 A from the oxygen, at the tetrahedral angle to the C-O bond.
    let profile = serine_and_acetone([2.365, 2.639, 0.0])
        .ligand_interactions("ACN")
        .unwrap();
    assert_eq!(profile.hydrogen_bonds.len(), 1);
    let bond = &profile.hydrogen_bonds[0];
    assert_eq!(
        (bond.protein_atom.as_str(), bond.ligand_atom.as_str()),
        ("OG", "O")
    );
    assert!(bond.is_protein_donor);
    assert!((bond.distance - 2.8).abs() < 0.01, "{}", bond.distance);
    assert!(bond.angle > 170.0, "{}", bond.angle);
}

#[test]
fn no_hydrogen_bond_to_an_acceptor_behind_the_donor() {
    // 3.6 A from the oxygen but on the side of its carbon: the hydrogen cannot point there.
    let profile = serine_and_acetone([-2.0, 1.2, 0.0])
        .ligand_interactions("ACN")
        .unwrap();
    assert!(
        profile.hydrogen_bonds.is_empty(),
        "{:?}",
        profile.hydrogen_bonds
    );
}

#[test]
fn a_carbonyl_oxygen_accepts_but_does_not_donate() {
    // The backbone oxygen of the protein next to the ligand's carbonyl oxygen: two acceptors.
    let structure = build(&[
        (false, "C", "GLY", 'A', 1, [0.0, 0.0, 0.0], "C"),
        (false, "CA", "GLY", 'A', 1, [-0.8, -1.3, 0.0], "C"),
        (false, "O", "GLY", 'A', 1, [1.23, 0.0, 0.0], "O"),
        (true, "O", "ACN", 'A', 101, [4.0, 0.0, 0.0], "O"),
        (true, "C", "ACN", 'A', 101, [5.22, 0.0, 0.0], "C"),
        (true, "C1", "ACN", 'A', 101, [5.97, 1.3, 0.0], "C"),
        (true, "C2", "ACN", 'A', 101, [5.97, -1.3, 0.0], "C"),
    ]);
    let profile = structure.ligand_interactions("ACN").unwrap();
    assert!(
        profile.hydrogen_bonds.is_empty(),
        "{:?}",
        profile.hydrogen_bonds
    );
}

/// A leucine methyl group 3.8 A from the first atom of a two-atom ligand.
fn leucine_and(
    ligand: &'static str,
    second: (&'static str, &'static str, f64),
    chain: char,
    shift: f64,
) -> Vec<AtomSpec<'static>> {
    vec![
        (false, "CG", "LEU", chain, 1, [shift, 0.0, 0.0], "C"),
        (false, "CD1", "LEU", chain, 1, [shift + 1.53, 0.0, 0.0], "C"),
        (
            true,
            "C1",
            ligand,
            chain,
            101,
            [shift + 1.53, 3.8, 0.0],
            "C",
        ),
        (
            true,
            second.0,
            ligand,
            chain,
            101,
            [shift + 1.53 + second.2, 3.8, 0.0],
            second.1,
        ),
    ]
}

#[test]
fn two_carbons_bonded_only_to_carbon_make_a_hydrophobic_contact() {
    let mut atoms = leucine_and("ETH", ("C2", "C", 1.53), 'A', 0.0);
    // A hydrogen in the file does not change what its carbon is.
    atoms.push((true, "H1", "ETH", 'A', 101, [1.53, 4.89, 0.0], "H"));
    let profile = build(&atoms).ligand_interactions("ETH").unwrap();
    assert_eq!(profile.hydrophobic_contacts.len(), 1);
    let contact = &profile.hydrophobic_contacts[0];
    assert_eq!(
        (contact.protein_atom.as_str(), contact.ligand_atom.as_str()),
        ("CD1", "C1")
    );
    assert!((contact.distance - 3.8).abs() < 1e-6);
    assert_eq!(profile.total_interactions(), 1);
    assert!(profile.has_interactions());
}

#[test]
fn a_carbon_bonded_to_oxygen_is_not_hydrophobic() {
    let atoms = leucine_and("MOH", ("O", "O", 1.43), 'A', 0.0);
    let profile = build(&atoms).ligand_interactions("MOH").unwrap();
    assert!(profile.hydrophobic_contacts.is_empty());
    assert!(!profile.has_interactions());
}

#[test]
fn each_copy_of_a_ligand_has_its_own_profile() {
    let mut atoms = leucine_and("ETH", ("C2", "C", 1.53), 'A', 0.0);
    atoms.extend(leucine_and("ETH", ("C2", "C", 1.53), 'B', 40.0));
    let structure = build(&atoms);

    let profiles = structure.all_ligand_interactions();
    assert_eq!(profiles.len(), 2);
    for (profile, chain) in profiles.iter().zip(["A", "B"]) {
        assert_eq!(profile.ligand_chain, chain);
        assert_eq!(profile.ligand_resid, 101);
        assert_eq!(profile.contact_residues.len(), 1);
        assert_eq!(profile.contact_residues[0].chain_id, chain);
        assert_eq!(profile.hydrophobic_contacts.len(), 1);
        assert_eq!(profile.hydrophobic_contacts[0].protein_chain, chain);
    }
    // A name refers to the first copy; a position to the copy there.
    assert_eq!(
        structure.ligand_interactions("ETH").unwrap().ligand_chain,
        "A"
    );
    assert_eq!(
        structure.binding_site("ETH", 5.0).unwrap().num_residues(),
        1
    );
    let second = structure.ligand_interactions_at("B", 101, None).unwrap();
    assert_eq!(second.hydrophobic_contacts[0].protein_chain, "B");
    assert!(structure.ligand_interactions_at("B", 102, None).is_none());
    assert!(structure.ligand_interactions_at("A", 1, None).is_none()); // a protein residue
}

fn phenylalanine_ring() -> Vec<AtomSpec<'static>> {
    let mut atoms = ring(false, &PHE_RING, "PHE", 1, hexagon([0.0; 3], X, Y));
    atoms.push((false, "CB", "PHE", 'A', 1, [2.9, 0.0, 0.0], "C"));
    atoms
}

#[test]
fn parallel_rings_stack() {
    let mut atoms = phenylalanine_ring();
    atoms.extend(ring(
        true,
        &BENZENE,
        "BNZ",
        101,
        hexagon([0.0, 0.0, 3.6], X, Y),
    ));
    let profile = build(&atoms).ligand_interactions("BNZ").unwrap();
    assert_eq!(profile.pi_stackings.len(), 1);
    let stacking = &profile.pi_stackings[0];
    assert_eq!(stacking.kind, PiStackingKind::Parallel);
    assert_eq!(stacking.protein_resname, "PHE");
    assert_eq!(stacking.protein_ring_atoms, PHE_RING);
    assert_eq!(stacking.ligand_ring_atoms.len(), 6);
    assert!((stacking.distance - 3.6).abs() < 1e-6);
    assert!(stacking.angle < 1e-6 && stacking.offset < 1e-6);
    // Atoms of two stacked rings are not also hydrophobic contacts.
    assert!(
        profile
            .hydrophobic_contacts
            .iter()
            .all(|c| c.protein_atom == "CB")
    );
}

#[test]
fn perpendicular_rings_stack_edge_to_face() {
    let mut atoms = phenylalanine_ring();
    atoms.extend(ring(
        true,
        &BENZENE,
        "BNZ",
        101,
        hexagon([0.0, 0.0, 4.9], X, Z),
    ));
    let profile = build(&atoms).ligand_interactions("BNZ").unwrap();
    assert_eq!(profile.pi_stackings.len(), 1);
    assert_eq!(profile.pi_stackings[0].kind, PiStackingKind::TShaped);
    assert!((profile.pi_stackings[0].angle - 90.0).abs() < 1e-6);
}

#[test]
fn rings_side_by_side_do_not_stack() {
    let mut atoms = phenylalanine_ring();
    atoms.extend(ring(
        true,
        &BENZENE,
        "BNZ",
        101,
        hexagon([0.0, 5.2, 0.0], X, Y),
    ));
    let profile = build(&atoms).ligand_interactions("BNZ").unwrap();
    assert!(profile.pi_stackings.is_empty());
}

#[test]
fn a_lysine_above_a_ring_is_a_cation_pi_interaction() {
    let mut atoms: Vec<AtomSpec> = vec![
        (false, "CE", "LYS", 'A', 1, [0.0, 0.0, 5.0], "C"),
        (false, "NZ", "LYS", 'A', 1, [0.0, 0.0, 3.5], "N"),
    ];
    atoms.extend(ring(true, &BENZENE, "BNZ", 101, hexagon([0.0; 3], X, Y)));
    let profile = build(&atoms).ligand_interactions("BNZ").unwrap();
    assert_eq!(profile.pi_cations.len(), 1);
    let found = &profile.pi_cations[0];
    assert!(found.protein_is_charged);
    assert_eq!(found.charged_atoms, ["NZ"]);
    assert_eq!(found.ring_atoms.len(), 6);
    assert!((found.distance - 3.5).abs() < 1e-6 && found.offset < 1e-6);
}

#[test]
fn a_ligand_ammonium_above_a_protein_ring_is_a_cation_pi_interaction() {
    let mut atoms = phenylalanine_ring();
    let k = 1.48 / 3f64.sqrt();
    let n = [0.0, 0.0, 4.0];
    atoms.push((true, "N", "TMA", 'A', 101, n, "N"));
    for (name, d) in [
        ("C1", [k, k, k]),
        ("C2", [k, -k, -k]),
        ("C3", [-k, k, -k]),
        ("C4", [-k, -k, k]),
    ] {
        atoms.push((
            true,
            name,
            "TMA",
            'A',
            101,
            [n[0] + d[0], n[1] + d[1], n[2] + d[2]],
            "C",
        ));
    }
    let profile = build(&atoms).ligand_interactions("TMA").unwrap();
    assert_eq!(profile.pi_cations.len(), 1);
    let found = &profile.pi_cations[0];
    assert!(!found.protein_is_charged);
    assert_eq!(found.protein_resname, "PHE");
    assert_eq!(found.charged_atoms, ["N"]);
    assert_eq!(found.ring_atoms, PHE_RING);
    assert!((found.distance - 4.0).abs() < 1e-6);
    assert!(profile.salt_bridges.is_empty() && profile.hydrogen_bonds.is_empty());
}

#[test]
fn a_ligand_hydroxyl_donates_to_a_backbone_oxygen() {
    let structure = build(&[
        (false, "CA", "GLY", 'A', 1, [-0.8, -1.3, 0.0], "C"),
        (false, "C", "GLY", 'A', 1, [0.0, 0.0, 0.0], "C"),
        (false, "O", "GLY", 'A', 1, [1.23, 0.0, 0.0], "O"),
        (true, "O1", "EOH", 'A', 101, [4.0, 0.0, 0.0], "O"),
        (true, "C1", "EOH", 'A', 101, [4.5, 1.34, 0.0], "C"),
        (true, "C2", "EOH", 'A', 101, [6.0, 1.5, 0.0], "C"),
    ]);
    let profile = structure.ligand_interactions("EOH").unwrap();
    assert_eq!(profile.hydrogen_bonds.len(), 1);
    let bond = &profile.hydrogen_bonds[0];
    assert!(!bond.is_protein_donor);
    assert_eq!(
        (bond.protein_atom.as_str(), bond.ligand_atom.as_str()),
        ("O", "O1")
    );
    assert!((bond.distance - 2.77).abs() < 1e-6);
}

#[test]
fn a_metal_ion_has_contacts_but_none_of_these_interactions() {
    let structure = build(&[
        (false, "CG", "HIS", 'A', 1, [0.0, 0.0, 0.0], "C"),
        (false, "ND1", "HIS", 'A', 1, [1.38, 0.0, 0.0], "N"),
        (true, "ZN", "ZN", 'A', 101, [3.4, 0.0, 0.0], "ZN"),
    ]);
    let profile = structure.ligand_interactions("ZN").unwrap();
    assert_eq!(profile.contact_residues.len(), 1);
    assert_eq!(profile.total_interactions(), 0);
}

// ---------------------------------------------------------------------------
// A real complex: HIV-1 protease with indinavir (1HSG)
// ---------------------------------------------------------------------------

#[test]
fn indinavir_in_hiv_protease() {
    let structure = parse_pdb_file("examples/pdb_files/1HSG.pdb").unwrap();
    let profile = structure.ligand_interactions("MK1").unwrap();
    assert_eq!(
        (profile.ligand_chain.as_str(), profile.ligand_resid),
        ("B", 902)
    );

    // PLIP 2.4.0 reports two salt bridges, from a protonated ring nitrogen to
    // the catalytic aspartates of the two chains, 5.26 and 4.50 A.
    let bridges: Vec<_> = profile
        .salt_bridges
        .iter()
        .map(|b| {
            (
                b.protein_chain.as_str(),
                b.protein_resname.as_str(),
                b.protein_resid,
            )
        })
        .collect();
    assert_eq!(bridges, [("A", "ASP", 25), ("B", "ASP", 25)]);
    for (bridge, distance) in profile.salt_bridges.iter().zip([5.26, 4.50]) {
        assert!(!bridge.protein_positive);
        assert_eq!(bridge.ligand_atoms, ["N3"]);
        assert!(
            (bridge.distance - distance).abs() < 0.01,
            "{}",
            bridge.distance
        );
    }

    // PLIP reports hydrogen bonds to Arg 8, Asp 25, Gly 27 and Asp 29 of chain B.
    let mut residues: Vec<_> = profile
        .hydrogen_bonds
        .iter()
        .map(|b| (b.protein_chain.as_str(), b.protein_resid))
        .collect();
    residues.dedup();
    assert_eq!(residues, [("B", 8), ("B", 25), ("B", 27), ("B", 29)]);
    let has = |protein: &str, ligand: &str, number: i32| {
        profile.hydrogen_bonds.iter().any(|b| {
            b.protein_atom == protein && b.ligand_atom == ligand && b.protein_resid == number
        })
    };
    // Three of PLIP's five atom pairs. The other two come from hydroxyl groups, whose
    // hydrogen PLIP places one way and pdbrust turns to the nearest acceptor.
    assert!(has("N", "O4", 29) && has("NH2", "N5", 8) && has("O", "N4", 27));

    // PLIP reports 15 hydrophobic contacts.
    assert_eq!(profile.hydrophobic_contacts.len(), 15);
    assert!(profile.pi_stackings.is_empty() && profile.pi_cations.is_empty());

    // Every listed interaction is to a residue in contact with the ligand.
    assert_eq!(structure.all_ligand_interactions().len(), 1);
}
