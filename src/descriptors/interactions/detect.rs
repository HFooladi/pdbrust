//! Geometric criteria for each interaction type. The distance and angle
//! limits are those of PLIP (Salentin et al., 2015).

use super::chemistry::{
    ChargedGroup, DonorKind, Ring, Site, Typing, V3, angle, distance, dot, norm, scale, sub,
};
use std::collections::{HashMap, HashSet};

/// Atoms closer than this are not an interaction (overlapping or bonded).
const MIN_DISTANCE: f64 = 0.5;
pub(super) const HYDROPHOBIC_MAX_DISTANCE: f64 = 4.0;
pub(super) const HBOND_MAX_DISTANCE: f64 = 4.1;
pub(super) const HBOND_MIN_ANGLE: f64 = 100.0;
pub(super) const SALT_BRIDGE_MAX_DISTANCE: f64 = 5.5;
pub(super) const PI_STACKING_MAX_DISTANCE: f64 = 5.5;
pub(super) const PI_STACKING_MAX_ANGLE_DEVIATION: f64 = 30.0;
pub(super) const PI_MAX_OFFSET: f64 = 2.0;
pub(super) const PI_CATION_MAX_DISTANCE: f64 = 6.0;

pub(super) struct HBond {
    pub donor: usize,
    pub acceptor: usize,
    pub distance: f64,
    pub angle: f64,
    pub protein_is_donor: bool,
}

pub(super) struct ChargePair<'t> {
    pub protein: &'t ChargedGroup,
    pub ligand: &'t ChargedGroup,
    pub distance: f64,
    pub protein_is_positive: bool,
}

pub(super) struct Contact {
    pub protein: usize,
    pub ligand: usize,
    pub distance: f64,
}

pub(super) struct Stacking<'t> {
    pub protein: &'t Ring,
    pub ligand: &'t Ring,
    pub distance: f64,
    pub angle: f64,
    pub offset: f64,
    pub parallel: bool,
}

pub(super) struct CationPi<'t> {
    pub ring: &'t Ring,
    pub charge: &'t ChargedGroup,
    pub distance: f64,
    pub offset: f64,
    pub protein_is_charged: bool,
}

fn in_range(d: f64, max: f64) -> bool {
    d > MIN_DISTANCE && d < max
}

/// Distance of `point` from the axis of `ring`.
fn offset(ring: &Ring, point: V3) -> f64 {
    let v = sub(point, ring.center);
    norm(sub(v, scale(ring.normal, dot(v, ring.normal))))
}

pub(super) fn salt_bridges<'t>(protein: &'t Typing, ligand: &'t Typing) -> Vec<ChargePair<'t>> {
    let mut found = Vec::new();
    let mut pairs = |a: &'t [ChargedGroup], b: &'t [ChargedGroup], protein_is_positive: bool| {
        for p in a {
            for l in b {
                let d = distance(p.center, l.center);
                if in_range(d, SALT_BRIDGE_MAX_DISTANCE) {
                    found.push(ChargePair {
                        protein: p,
                        ligand: l,
                        distance: d,
                        protein_is_positive,
                    });
                }
            }
        }
    };
    pairs(&protein.positive, &ligand.negative, true);
    pairs(&protein.negative, &ligand.positive, false);
    found
}

/// Hydrogen bonds: donor and acceptor within the distance limit and the angle
/// at the hydrogen above the limit. A donor atom gives one bond, and atoms of
/// two groups that form a salt bridge are not also reported as hydrogen bonded.
pub(super) fn hydrogen_bonds(
    site: &Site,
    protein: &Typing,
    ligand: &Typing,
    salt_bridges: &[ChargePair],
) -> Vec<HBond> {
    let mut bridged: HashSet<(usize, usize)> = HashSet::new();
    for bridge in salt_bridges {
        for &p in &bridge.protein.atoms {
            for &l in &bridge.ligand.atoms {
                bridged.insert((p, l));
                bridged.insert((l, p));
            }
        }
    }
    let mut best: HashMap<(usize, usize), HBond> = HashMap::new();
    let mut search = |donors: &Typing, acceptors: &Typing, protein_is_donor: bool| {
        for donor in &donors.donors {
            let d = site.position[donor.atom];
            let mut chosen: Option<HBond> = None;
            for &acceptor in &acceptors.acceptors {
                let a = site.position[acceptor];
                let separation = distance(d, a);
                if !in_range(separation, HBOND_MAX_DISTANCE)
                    || bridged.contains(&(donor.atom, acceptor))
                    || site.bonds[donor.atom].contains(&acceptor)
                {
                    continue;
                }
                let at_hydrogen = site
                    .hydrogen_positions(donor, a)
                    .into_iter()
                    .map(|h| angle(sub(d, h), sub(a, h)))
                    .fold(0.0, f64::max);
                if at_hydrogen <= HBOND_MIN_ANGLE {
                    continue;
                }
                // A fixed hydrogen goes to the acceptor it points at best. A hydrogen
                // that can rotate reaches every acceptor at its best angle, so there
                // the nearest acceptor is taken.
                let better = |c: &HBond| match donor.kind {
                    DonorKind::Rotatable => separation < c.distance,
                    _ => at_hydrogen > c.angle,
                };
                if chosen.as_ref().is_none_or(better) {
                    chosen = Some(HBond {
                        donor: donor.atom,
                        acceptor,
                        distance: separation,
                        angle: at_hydrogen,
                        protein_is_donor,
                    });
                }
            }
            if let Some(bond) = chosen {
                // Two hydroxyl groups can each be the donor: report the pair once.
                let key = (bond.donor.min(bond.acceptor), bond.donor.max(bond.acceptor));
                if best.get(&key).is_none_or(|b| bond.angle > b.angle) {
                    best.insert(key, bond);
                }
            }
        }
    };
    search(protein, ligand, true);
    search(ligand, protein, false);
    best.into_values().collect()
}

pub(super) fn pi_stackings<'t>(protein: &'t Typing, ligand: &'t Typing) -> Vec<Stacking<'t>> {
    let mut found = Vec::new();
    for p in &protein.rings {
        for l in &ligand.rings {
            let d = distance(p.center, l.center);
            if !in_range(d, PI_STACKING_MAX_DISTANCE) {
                continue;
            }
            let between = angle(p.normal, l.normal);
            let between = between.min(180.0 - between);
            let shift = offset(l, p.center).min(offset(p, l.center));
            if shift >= PI_MAX_OFFSET {
                continue;
            }
            let parallel = between < PI_STACKING_MAX_ANGLE_DEVIATION;
            let t_shaped = between > 90.0 - PI_STACKING_MAX_ANGLE_DEVIATION;
            if parallel || t_shaped {
                found.push(Stacking {
                    protein: p,
                    ligand: l,
                    distance: d,
                    angle: between,
                    offset: shift,
                    parallel,
                });
            }
        }
    }
    found
}

/// Cation-pi interactions. A histidine that stacks on a ligand ring is not
/// also reported as a cation over that ring.
pub(super) fn pi_cations<'t>(
    site: &Site,
    protein: &'t Typing,
    ligand: &'t Typing,
    stackings: &[Stacking],
) -> Vec<CationPi<'t>> {
    let same_residue = |a: usize, b: usize| {
        let (a, b) = (site.atoms[a], site.atoms[b]);
        a.residue_seq == b.residue_seq && a.ins_code == b.ins_code && a.chain_id == b.chain_id
    };
    let mut found = Vec::new();
    let mut search = |rings: &'t [Ring], charges: &'t [ChargedGroup], protein_is_charged: bool| {
        for ring in rings {
            for charge in charges {
                let d = distance(ring.center, charge.center);
                let shift = offset(ring, charge.center);
                if !in_range(d, PI_CATION_MAX_DISTANCE) || shift >= PI_MAX_OFFSET {
                    continue;
                }
                if charge.tertiary_amine {
                    // The amine must face the ring, not reach it through its own substituents.
                    let n = &site.bonds[charge.atoms[0]];
                    if n.len() >= 3 {
                        let amine_normal = super::chemistry::cross(
                            sub(site.position[n[1]], site.position[n[0]]),
                            sub(site.position[n[0]], site.position[n[2]]),
                        );
                        let between = angle(ring.normal, amine_normal);
                        if between.min(180.0 - between) > 30.0 {
                            continue;
                        }
                    }
                }
                let histidine =
                    protein_is_charged && site.atoms[charge.atoms[0]].residue_name == "HIS";
                if histidine
                    && stackings.iter().any(|stacking| {
                        std::ptr::eq(stacking.ligand, ring)
                            && same_residue(stacking.protein.atoms[0], charge.atoms[0])
                    })
                {
                    continue;
                }
                found.push(CationPi {
                    ring,
                    charge,
                    distance: d,
                    offset: shift,
                    protein_is_charged,
                });
            }
        }
    };
    search(&ligand.rings, &protein.positive, true);
    search(&protein.rings, &ligand.positive, false);
    found
}

/// Hydrophobic contacts, reduced as PLIP does: none between two stacked
/// rings; for a ligand atom, the closest atom of each residue; for a protein
/// atom with several contacts, the closest atom of each group of bonded
/// ligand atoms (a ligand atom without a bonded partner in the group is dropped).
pub(super) fn hydrophobic_contacts(
    site: &Site,
    protein: &Typing,
    ligand: &Typing,
    stackings: &[Stacking],
) -> Vec<Contact> {
    let mut stacked: HashSet<(usize, usize)> = HashSet::new();
    for stacking in stackings {
        for &p in &stacking.protein.atoms {
            for &l in &stacking.ligand.atoms {
                stacked.insert((p, l));
            }
        }
    }
    let residue_of = |i: usize| {
        let atom = site.atoms[i];
        (atom.chain_id.as_str(), atom.residue_seq, atom.ins_code)
    };

    // The closest atom of each residue, for each ligand atom.
    type ResidueKey<'a> = (&'a str, i32, Option<char>);
    let mut per_residue: HashMap<(usize, ResidueKey), Contact> = HashMap::new();
    for &p in &protein.hydrophobic {
        for &l in &ligand.hydrophobic {
            let d = distance(site.position[p], site.position[l]);
            if !in_range(d, HYDROPHOBIC_MAX_DISTANCE) || stacked.contains(&(p, l)) {
                continue;
            }
            let key = (l, residue_of(p));
            if per_residue.get(&key).is_none_or(|c| d < c.distance) {
                per_residue.insert(
                    key,
                    Contact {
                        protein: p,
                        ligand: l,
                        distance: d,
                    },
                );
            }
        }
    }

    // For each protein atom, one contact per group of bonded ligand atoms.
    let mut per_protein_atom: HashMap<usize, Vec<Contact>> = HashMap::new();
    for contact in per_residue.into_values() {
        per_protein_atom
            .entry(contact.protein)
            .or_default()
            .push(contact);
    }
    let mut found = Vec::new();
    for contacts in per_protein_atom.into_values() {
        let by_ligand_atom: HashMap<usize, &Contact> =
            contacts.iter().map(|c| (c.ligand, c)).collect();
        let mut seen: HashSet<usize> = HashSet::new();
        let mut starts: Vec<usize> = by_ligand_atom.keys().copied().collect();
        starts.sort_unstable();
        for start in starts {
            if seen.contains(&start) {
                continue;
            }
            let (mut stack, mut closest, mut size) = (vec![start], by_ligand_atom[&start], 0);
            while let Some(atom) = stack.pop() {
                if !seen.insert(atom) {
                    continue;
                }
                size += 1;
                let contact = by_ligand_atom[&atom];
                if contact.distance < closest.distance {
                    closest = contact;
                }
                stack.extend(
                    site.bonds[atom]
                        .iter()
                        .filter(|n| by_ligand_atom.contains_key(n) && !seen.contains(n)),
                );
            }
            // As in PLIP, a ligand atom with no bonded partner among the contacts
            // of this protein atom is dropped when there are other contacts.
            if size == 1 && contacts.len() > 1 {
                continue;
            }
            found.push(Contact {
                protein: closest.protein,
                ligand: closest.ligand,
                distance: closest.distance,
            });
        }
    }
    found
}
