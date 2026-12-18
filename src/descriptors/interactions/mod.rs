//! Protein-ligand interaction analysis.
//!
//! For one ligand (a HETATM residue), the interactions with the polymer around
//! it are found from the coordinates alone:
//!
//! | Interaction | Criterion |
//! |---|---|
//! | Hydrogen bond | donor and acceptor closer than 4.1 Å, angle at the hydrogen above 100° |
//! | Salt bridge | centres of two opposite charged groups closer than 5.5 Å |
//! | Hydrophobic contact | two carbon atoms bonded only to carbon, closer than 4.0 Å |
//! | π-stacking | ring centres closer than 5.5 Å, offset below 2.0 Å, planes within 30° of parallel or perpendicular |
//! | Cation-π | charge centre closer than 6.0 Å to a ring centre, offset below 2.0 Å |
//!
//! The criteria are those of PLIP (Salentin et al., *Nucleic Acids Res.* 2015).
//!
//! # How atoms are typed
//!
//! Standard amino acids are typed from their atom names: which atoms donate
//! or accept hydrogen bonds, which groups are charged (Arg, Lys, His
//! positive; Asp, Glu negative), which rings are aromatic.
//!
//! A ligand has no such table, and a coordinate file has no bond orders, so
//! ligands (and non-standard residues of the polymer) are typed from elements
//! and geometry: bonds from distances, hybridisation from bond angles and
//! lengths, aromatic rings from planarity, functional groups from the bonded
//! neighbours. This works well for the groups common in ligands but it is a
//! reading of the geometry, not knowledge of the chemistry: a distorted
//! ligand can be typed wrongly, and tautomers cannot be told apart.
//!
//! # Hydrogens
//!
//! Hydrogen atoms in the file are ignored. Where the position of a hydrogen
//! follows from the heavy atoms (N-H of amides, aromatic rings, the peptide
//! backbone, NH2 of amides and guanidinium groups) it is computed. Where the
//! hydrogen can rotate (hydroxyl groups, amines) the position best placed for
//! the acceptor is assumed, so such hydrogen bonds are *possible* ones. A
//! donor atom is given one hydrogen bond: to the acceptor its hydrogen points
//! at best or, if the hydrogen can rotate, to the nearest acceptor.
//!
//! # Protonation
//!
//! No pKa is predicted. Carboxylates, phosphates, sulfates and sulfonates are
//! taken as deprotonated; aliphatic amines and guanidinium groups as
//! protonated; histidine as positive and as both donor and acceptor.
//!
//! # Scope
//!
//! - The ligand is one residue; a ligand name refers to its first copy in the
//!   file, see [`PdbStructure::ligand_interactions_at`] for the others.
//! - The partner is the polymer (ATOM records). Interactions with water,
//!   metal ions and other ligands are not reported; neither are water
//!   bridges, halogen bonds and metal coordination.
//! - With alternate locations, the primary conformer is analysed
//!   ([`PdbStructure::primary_conformer`]).
//!
//! # Example
//!
//! ```ignore
//! use pdbrust::parse_pdb_file;
//!
//! let structure = parse_pdb_file("1hsg.pdb")?;
//! if let Some(profile) = structure.ligand_interactions("MK1") {
//!     for bond in &profile.hydrogen_bonds {
//!         println!("{} {}{} {} - {}: {:.2} Å",
//!             bond.protein_resname, bond.protein_chain, bond.protein_resid,
//!             bond.protein_atom, bond.ligand_atom, bond.distance);
//!     }
//!     println!("{} salt bridges", profile.salt_bridges.len());
//!     println!("{} hydrophobic contacts", profile.hydrophobic_contacts.len());
//! }
//! ```

mod chemistry;
mod detect;

use crate::PdbStructure;
use crate::classify::is_water;
use crate::records::Atom;
use chemistry::Site;
use std::collections::HashMap;

/// Type alias for residue contact tracking: (min_distance, num_contacts, residue_name)
type ResidueContactInfo = (f64, usize, String);

/// Residue in contact with a ligand.
#[derive(Debug, Clone)]
pub struct ContactResidue {
    /// Chain identifier
    pub chain_id: String,
    /// Residue sequence number
    pub residue_seq: i32,
    /// Residue name (3-letter code)
    pub residue_name: String,
    /// Insertion code (if any)
    pub ins_code: Option<char>,
    /// Minimum distance to any ligand atom (Angstroms)
    pub min_distance: f64,
    /// Number of atom-atom contacts
    pub num_contacts: usize,
}

/// Hydrogen bond between protein and ligand.
#[derive(Debug, Clone)]
pub struct ProteinLigandHBond {
    /// Protein chain ID
    pub protein_chain: String,
    /// Protein residue number
    pub protein_resid: i32,
    /// Protein residue name
    pub protein_resname: String,
    /// Protein atom name
    pub protein_atom: String,
    /// Ligand residue name
    pub ligand_name: String,
    /// Ligand atom name
    pub ligand_atom: String,
    /// Distance between donor and acceptor atoms (Angstroms)
    pub distance: f64,
    /// Angle donor-hydrogen-acceptor (degrees), with the hydrogen placed from
    /// the heavy atoms. For a hydrogen that can rotate this is the best
    /// possible angle.
    pub angle: f64,
    /// Whether the protein atom is the donor
    pub is_protein_donor: bool,
}

/// Salt bridge between a charged group of the protein and one of the ligand.
#[derive(Debug, Clone)]
pub struct SaltBridge {
    /// Protein chain ID
    pub protein_chain: String,
    /// Protein residue number
    pub protein_resid: i32,
    /// Protein residue name
    pub protein_resname: String,
    /// Atoms of the charged group of the protein
    pub protein_atoms: Vec<String>,
    /// Ligand residue name
    pub ligand_name: String,
    /// Atoms of the charged group of the ligand
    pub ligand_atoms: Vec<String>,
    /// Distance between the centres of the two groups (Angstroms)
    pub distance: f64,
    /// Whether the protein group is the positive one
    pub protein_positive: bool,
}

/// Hydrophobic contact between protein and ligand.
#[derive(Debug, Clone)]
pub struct HydrophobicContact {
    /// Protein chain ID
    pub protein_chain: String,
    /// Protein residue number
    pub protein_resid: i32,
    /// Protein residue name
    pub protein_resname: String,
    /// Protein atom name
    pub protein_atom: String,
    /// Ligand residue name
    pub ligand_name: String,
    /// Ligand atom name
    pub ligand_atom: String,
    /// Distance in Angstroms
    pub distance: f64,
}

/// Geometry of a π-stacking.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PiStackingKind {
    /// Ring planes within 30° of parallel
    Parallel,
    /// Ring planes within 30° of perpendicular
    TShaped,
}

/// Stacking of an aromatic ring of the protein and one of the ligand.
#[derive(Debug, Clone)]
pub struct PiStacking {
    /// Protein chain ID
    pub protein_chain: String,
    /// Protein residue number
    pub protein_resid: i32,
    /// Protein residue name
    pub protein_resname: String,
    /// Atoms of the protein ring
    pub protein_ring_atoms: Vec<String>,
    /// Ligand residue name
    pub ligand_name: String,
    /// Atoms of the ligand ring
    pub ligand_ring_atoms: Vec<String>,
    /// Distance between the ring centres (Angstroms)
    pub distance: f64,
    /// Angle between the ring planes (degrees, 0 to 90)
    pub angle: f64,
    /// Sideways shift of one ring centre from the axis of the other (Angstroms)
    pub offset: f64,
    /// Parallel or T-shaped
    pub kind: PiStackingKind,
}

/// Interaction of a positively charged group with an aromatic ring.
#[derive(Debug, Clone)]
pub struct PiCation {
    /// Protein chain ID
    pub protein_chain: String,
    /// Protein residue number
    pub protein_resid: i32,
    /// Protein residue name
    pub protein_resname: String,
    /// Ligand residue name
    pub ligand_name: String,
    /// Atoms of the aromatic ring
    pub ring_atoms: Vec<String>,
    /// Atoms of the charged group
    pub charged_atoms: Vec<String>,
    /// Distance between the ring centre and the centre of charge (Angstroms)
    pub distance: f64,
    /// Sideways shift of the charge from the ring axis (Angstroms)
    pub offset: f64,
    /// Whether the charged group belongs to the protein (the ring is then the ligand's)
    pub protein_is_charged: bool,
}

/// Complete interaction profile for a ligand.
#[derive(Debug, Clone)]
pub struct LigandInteractionProfile {
    /// Ligand residue name
    pub ligand_name: String,
    /// Chain where ligand is found
    pub ligand_chain: String,
    /// Residue number of ligand
    pub ligand_resid: i32,
    /// Insertion code of the ligand residue (if any)
    pub ligand_ins_code: Option<char>,
    /// Residues with an atom within 6 Å of the ligand
    pub contact_residues: Vec<ContactResidue>,
    /// Hydrogen bonds
    pub hydrogen_bonds: Vec<ProteinLigandHBond>,
    /// Salt bridges
    pub salt_bridges: Vec<SaltBridge>,
    /// Hydrophobic contacts
    pub hydrophobic_contacts: Vec<HydrophobicContact>,
    /// π-stackings
    pub pi_stackings: Vec<PiStacking>,
    /// Cation-π interactions
    pub pi_cations: Vec<PiCation>,
}

impl LigandInteractionProfile {
    /// Returns the total number of interactions.
    pub fn total_interactions(&self) -> usize {
        self.hydrogen_bonds.len()
            + self.salt_bridges.len()
            + self.hydrophobic_contacts.len()
            + self.pi_stackings.len()
            + self.pi_cations.len()
    }

    /// Returns true if there are any interactions detected.
    pub fn has_interactions(&self) -> bool {
        self.total_interactions() > 0
    }
}

/// Binding site definition (residues around a ligand).
#[derive(Debug, Clone)]
pub struct BindingSite {
    /// Ligand residue name
    pub ligand_name: String,
    /// Chain where ligand is found
    pub ligand_chain: String,
    /// Residue number of ligand
    pub ligand_resid: i32,
    /// Distance cutoff used for detection (Angstroms)
    pub distance_cutoff: f64,
    /// Residues within the distance cutoff
    pub contact_residues: Vec<ContactResidue>,
}

impl BindingSite {
    /// Returns the number of contact residues.
    pub fn num_residues(&self) -> usize {
        self.contact_residues.len()
    }

    /// Returns residues sorted by minimum distance to ligand.
    pub fn residues_by_distance(&self) -> Vec<&ContactResidue> {
        let mut sorted: Vec<_> = self.contact_residues.iter().collect();
        sorted.sort_by(|a, b| a.min_distance.total_cmp(&b.min_distance));
        sorted
    }
}

/// Distance within which a residue counts as in contact with the ligand in
/// an interaction profile.
const PROFILE_CONTACT_DISTANCE: f64 = 6.0;

/// One ligand residue: chain, residue number, insertion code, residue name.
#[derive(Debug, Clone, PartialEq)]
struct LigandId {
    chain: String,
    resid: i32,
    ins_code: Option<char>,
    name: String,
}

impl LigandId {
    fn of(atom: &Atom) -> Self {
        Self {
            chain: atom.chain_id.clone(),
            resid: atom.residue_seq,
            ins_code: atom.ins_code,
            name: atom.residue_name.clone(),
        }
    }
    fn holds(&self, atom: &Atom) -> bool {
        atom.is_hetatm
            && atom.residue_seq == self.resid
            && atom.ins_code == self.ins_code
            && atom.chain_id == self.chain
            && atom.residue_name == self.name
    }
}

fn atom_distance(a1: &Atom, a2: &Atom) -> f64 {
    let dx = a1.x - a2.x;
    let dy = a1.y - a2.y;
    let dz = a1.z - a2.z;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// The ligand residues of a structure (HETATM, not water), in file order.
fn ligands(structure: &PdbStructure) -> Vec<LigandId> {
    let mut found: Vec<LigandId> = Vec::new();
    let mut last: Option<LigandId> = None;
    for atom in &structure.atoms {
        if !atom.is_hetatm || is_water(&atom.residue_name) {
            continue;
        }
        if last.as_ref().is_some_and(|l| l.holds(atom)) {
            continue;
        }
        let id = LigandId::of(atom);
        if !found.contains(&id) {
            found.push(id.clone());
        }
        last = Some(id);
    }
    found
}

/// Polymer residues with an atom within `cutoff` of the ligand, in file order.
fn contact_residues(
    structure: &PdbStructure,
    ligand: &LigandId,
    cutoff: f64,
) -> Vec<ContactResidue> {
    let ligand_atoms: Vec<&Atom> = structure.atoms.iter().filter(|a| ligand.holds(a)).collect();
    let mut order: Vec<(String, i32, Option<char>)> = Vec::new();
    let mut contacts: HashMap<(String, i32, Option<char>), ResidueContactInfo> = HashMap::new();
    for atom in structure.atoms.iter().filter(|a| !a.is_hetatm) {
        for ligand_atom in &ligand_atoms {
            let dist = atom_distance(atom, ligand_atom);
            if dist > cutoff {
                continue;
            }
            let key = (atom.chain_id.clone(), atom.residue_seq, atom.ins_code);
            let entry = contacts.entry(key.clone()).or_insert_with(|| {
                order.push(key);
                (f64::MAX, 0, atom.residue_name.clone())
            });
            entry.0 = entry.0.min(dist);
            entry.1 += 1;
        }
    }
    order
        .into_iter()
        .map(|key| {
            let (min_distance, num_contacts, residue_name) = contacts[&key].clone();
            ContactResidue {
                chain_id: key.0,
                residue_seq: key.1,
                residue_name,
                ins_code: key.2,
                min_distance,
                num_contacts,
            }
        })
        .collect()
}

fn profile(structure: &PdbStructure, ligand: &LigandId) -> Option<LigandInteractionProfile> {
    let site = Site::new(structure, |atom| ligand.holds(atom))?;
    let ligand_typing = site.ligand_typing();
    let protein_typing = site.partner_typing();

    let name = |i: usize| site.atoms[i].name.trim().to_string();
    let names = |atoms: &[usize]| atoms.iter().map(|&i| name(i)).collect::<Vec<_>>();
    let residue = |i: usize| {
        let atom = site.atoms[i];
        (
            atom.chain_id.clone(),
            atom.residue_seq,
            atom.residue_name.clone(),
        )
    };

    let bridges = detect::salt_bridges(&protein_typing, &ligand_typing);
    let stackings = detect::pi_stackings(&protein_typing, &ligand_typing);

    let mut hydrogen_bonds: Vec<ProteinLigandHBond> =
        detect::hydrogen_bonds(&site, &protein_typing, &ligand_typing, &bridges)
            .into_iter()
            .map(|bond| {
                let (protein, ligand_atom) = if bond.protein_is_donor {
                    (bond.donor, bond.acceptor)
                } else {
                    (bond.acceptor, bond.donor)
                };
                let (protein_chain, protein_resid, protein_resname) = residue(protein);
                ProteinLigandHBond {
                    protein_chain,
                    protein_resid,
                    protein_resname,
                    protein_atom: name(protein),
                    ligand_name: ligand.name.clone(),
                    ligand_atom: name(ligand_atom),
                    distance: bond.distance,
                    angle: bond.angle,
                    is_protein_donor: bond.protein_is_donor,
                }
            })
            .collect();
    hydrogen_bonds.sort_by(|a, b| {
        (
            &a.protein_chain,
            a.protein_resid,
            &a.protein_atom,
            &a.ligand_atom,
        )
            .cmp(&(
                &b.protein_chain,
                b.protein_resid,
                &b.protein_atom,
                &b.ligand_atom,
            ))
    });

    let mut hydrophobic_contacts: Vec<HydrophobicContact> =
        detect::hydrophobic_contacts(&site, &protein_typing, &ligand_typing, &stackings)
            .into_iter()
            .map(|contact| {
                let (protein_chain, protein_resid, protein_resname) = residue(contact.protein);
                HydrophobicContact {
                    protein_chain,
                    protein_resid,
                    protein_resname,
                    protein_atom: name(contact.protein),
                    ligand_name: ligand.name.clone(),
                    ligand_atom: name(contact.ligand),
                    distance: contact.distance,
                }
            })
            .collect();
    hydrophobic_contacts.sort_by(|a, b| {
        (
            &a.protein_chain,
            a.protein_resid,
            &a.protein_atom,
            &a.ligand_atom,
        )
            .cmp(&(
                &b.protein_chain,
                b.protein_resid,
                &b.protein_atom,
                &b.ligand_atom,
            ))
    });

    let mut pi_cations: Vec<PiCation> =
        detect::pi_cations(&site, &protein_typing, &ligand_typing, &stackings)
            .into_iter()
            .map(|found| {
                let protein_atom = if found.protein_is_charged {
                    found.charge.atoms[0]
                } else {
                    found.ring.atoms[0]
                };
                let (protein_chain, protein_resid, protein_resname) = residue(protein_atom);
                PiCation {
                    protein_chain,
                    protein_resid,
                    protein_resname,
                    ligand_name: ligand.name.clone(),
                    ring_atoms: names(&found.ring.atoms),
                    charged_atoms: names(&found.charge.atoms),
                    distance: found.distance,
                    offset: found.offset,
                    protein_is_charged: found.protein_is_charged,
                }
            })
            .collect();
    pi_cations.sort_by(|a, b| {
        (
            &a.protein_chain,
            a.protein_resid,
            &a.ring_atoms,
            &a.charged_atoms,
        )
            .cmp(&(
                &b.protein_chain,
                b.protein_resid,
                &b.ring_atoms,
                &b.charged_atoms,
            ))
    });

    let mut pi_stackings: Vec<PiStacking> = stackings
        .iter()
        .map(|found| {
            let (protein_chain, protein_resid, protein_resname) = residue(found.protein.atoms[0]);
            PiStacking {
                protein_chain,
                protein_resid,
                protein_resname,
                protein_ring_atoms: names(&found.protein.atoms),
                ligand_name: ligand.name.clone(),
                ligand_ring_atoms: names(&found.ligand.atoms),
                distance: found.distance,
                angle: found.angle,
                offset: found.offset,
                kind: if found.parallel {
                    PiStackingKind::Parallel
                } else {
                    PiStackingKind::TShaped
                },
            }
        })
        .collect();
    pi_stackings.sort_by(|a, b| {
        (
            &a.protein_chain,
            a.protein_resid,
            &a.protein_ring_atoms,
            &a.ligand_ring_atoms,
        )
            .cmp(&(
                &b.protein_chain,
                b.protein_resid,
                &b.protein_ring_atoms,
                &b.ligand_ring_atoms,
            ))
    });

    let mut salt_bridges: Vec<SaltBridge> = bridges
        .iter()
        .map(|bridge| {
            let (protein_chain, protein_resid, protein_resname) = residue(bridge.protein.atoms[0]);
            SaltBridge {
                protein_chain,
                protein_resid,
                protein_resname,
                protein_atoms: names(&bridge.protein.atoms),
                ligand_name: ligand.name.clone(),
                ligand_atoms: names(&bridge.ligand.atoms),
                distance: bridge.distance,
                protein_positive: bridge.protein_is_positive,
            }
        })
        .collect();
    salt_bridges.sort_by(|a, b| {
        (
            &a.protein_chain,
            a.protein_resid,
            &a.protein_atoms,
            &a.ligand_atoms,
        )
            .cmp(&(
                &b.protein_chain,
                b.protein_resid,
                &b.protein_atoms,
                &b.ligand_atoms,
            ))
    });

    Some(LigandInteractionProfile {
        ligand_name: ligand.name.clone(),
        ligand_chain: ligand.chain.clone(),
        ligand_resid: ligand.resid,
        ligand_ins_code: ligand.ins_code,
        contact_residues: contact_residues(structure, ligand, PROFILE_CONTACT_DISTANCE),
        hydrogen_bonds,
        salt_bridges,
        hydrophobic_contacts,
        pi_stackings,
        pi_cations,
    })
}

impl PdbStructure {
    /// Polymer residues around a ligand.
    ///
    /// `ligand_name` refers to the first residue of that name among the
    /// HETATM records. A residue is in contact when one of its atoms is
    /// within `distance_cutoff` (Å) of a ligand atom. Residues are listed in
    /// file order. With alternate locations, the primary conformer is used.
    ///
    /// Returns `None` if there is no such ligand.
    ///
    /// # Example
    ///
    /// ```ignore
    /// let site = structure.binding_site("ATP", 5.0).unwrap();
    /// for res in &site.contact_residues {
    ///     println!("{}{}: {:.2} Å", res.chain_id, res.residue_seq, res.min_distance);
    /// }
    /// ```
    pub fn binding_site(&self, ligand_name: &str, distance_cutoff: f64) -> Option<BindingSite> {
        let structure = self.primary_conformer_cow();
        let ligand = ligands(&structure)
            .into_iter()
            .find(|l| l.name == ligand_name)?;
        Some(BindingSite {
            ligand_name: ligand.name.clone(),
            ligand_chain: ligand.chain.clone(),
            ligand_resid: ligand.resid,
            distance_cutoff,
            contact_residues: contact_residues(&structure, &ligand, distance_cutoff),
        })
    }

    /// Interactions of a ligand with the polymer around it.
    ///
    /// `ligand_name` refers to the first residue of that name among the
    /// HETATM records; use [`ligand_interactions_at`](Self::ligand_interactions_at)
    /// for a particular copy, or [`all_ligand_interactions`](Self::all_ligand_interactions)
    /// for every ligand. See the [module documentation](crate::descriptors::interactions) for the criteria
    /// and their limits.
    ///
    /// Returns `None` if there is no such ligand.
    ///
    /// # Example
    ///
    /// ```ignore
    /// if let Some(profile) = structure.ligand_interactions("ATP") {
    ///     println!("{} hydrogen bonds", profile.hydrogen_bonds.len());
    ///     println!("{} salt bridges", profile.salt_bridges.len());
    /// }
    /// ```
    pub fn ligand_interactions(&self, ligand_name: &str) -> Option<LigandInteractionProfile> {
        let structure = self.primary_conformer_cow();
        let ligand = ligands(&structure)
            .into_iter()
            .find(|l| l.name == ligand_name)?;
        profile(&structure, &ligand)
    }

    /// Interactions of the ligand at a given chain, residue number and
    /// insertion code.
    ///
    /// Returns `None` if no ligand (HETATM residue other than water) is there.
    pub fn ligand_interactions_at(
        &self,
        chain_id: &str,
        residue_seq: i32,
        ins_code: Option<char>,
    ) -> Option<LigandInteractionProfile> {
        let structure = self.primary_conformer_cow();
        let ligand = ligands(&structure)
            .into_iter()
            .find(|l| l.chain == chain_id && l.resid == residue_seq && l.ins_code == ins_code)?;
        profile(&structure, &ligand)
    }

    /// Interactions of every ligand: one profile for each HETATM residue
    /// other than water that has a polymer residue within 6 Å, in file order.
    ///
    /// # Example
    ///
    /// ```ignore
    /// for profile in structure.all_ligand_interactions() {
    ///     println!("{} {}{}: {} interactions", profile.ligand_name,
    ///         profile.ligand_chain, profile.ligand_resid, profile.total_interactions());
    /// }
    /// ```
    pub fn all_ligand_interactions(&self) -> Vec<LigandInteractionProfile> {
        let structure = self.primary_conformer_cow();
        ligands(&structure)
            .iter()
            .filter_map(|ligand| profile(&structure, ligand))
            .filter(|profile| !profile.contact_residues.is_empty())
            .collect()
    }
}
