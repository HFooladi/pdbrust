//! Chemical perception for interaction analysis: bonds from distances, rings,
//! and the role each atom can play (hydrophobic, donor, acceptor, charged,
//! aromatic).
//!
//! Standard amino acids are typed from their atom names. Everything else
//! (ligands, modified residues, nucleotides) is typed from elements and
//! geometry, because a coordinate file carries no bond orders or hydrogens.

use crate::PdbStructure;
use crate::classify::{is_standard_amino_acid, is_water};
use crate::records::Atom;
use std::collections::{HashMap, HashSet};

pub(super) type V3 = [f64; 3];

pub(super) fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub(super) fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub(super) fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub(super) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(super) fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
pub(super) fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n > 0.0 { scale(a, 1.0 / n) } else { a }
}
pub(super) fn distance(a: V3, b: V3) -> f64 {
    norm(sub(a, b))
}
/// Angle between two vectors, in degrees.
pub(super) fn angle(u: V3, v: V3) -> f64 {
    let d = norm(u) * norm(v);
    if d == 0.0 {
        return 0.0;
    }
    (dot(u, v) / d).clamp(-1.0, 1.0).acos().to_degrees()
}
fn centroid(points: impl Iterator<Item = V3>) -> V3 {
    let (mut sum, mut n) = ([0.0; 3], 0.0);
    for p in points {
        sum = add(sum, p);
        n += 1.0;
    }
    if n > 0.0 { scale(sum, 1.0 / n) } else { sum }
}

/// Element symbol in capitals. Without an element column, the first letter of
/// the atom name (two letters for a few elements common in ligands).
pub(super) fn element_of(atom: &Atom) -> String {
    let element = atom.element.trim();
    if !element.is_empty() {
        return element.to_ascii_uppercase();
    }
    let letters: String = atom
        .name
        .trim()
        .chars()
        .skip_while(|c| !c.is_ascii_alphabetic())
        .take_while(|c| c.is_ascii_alphabetic())
        .collect::<String>()
        .to_ascii_uppercase();
    const TWO_LETTER: [&str; 10] = ["CL", "BR", "FE", "ZN", "MG", "MN", "CU", "NI", "SE", "SI"];
    if atom.is_hetatm && letters.len() >= 2 && TWO_LETTER.contains(&&letters[..2]) {
        return letters[..2].to_string();
    }
    letters.chars().take(1).collect()
}

fn is_hydrogen(element: &str) -> bool {
    element == "H" || element == "D"
}

/// Covalent radius of the elements that form the covalent skeleton of
/// biomolecules and ligands. Other elements (metals) get no bonds.
fn covalent_radius(element: &str) -> Option<f64> {
    Some(match element {
        "B" => 0.84,
        "C" => 0.76,
        "N" => 0.71,
        "O" => 0.66,
        "F" => 0.57,
        "SI" => 1.11,
        "P" => 1.07,
        "S" => 1.05,
        "CL" => 1.02,
        "AS" => 1.19,
        "SE" => 1.20,
        "BR" => 1.20,
        "I" => 1.39,
        _ => return None,
    })
}

/// Two atoms are bonded when closer than the sum of their covalent radii
/// plus this tolerance (the rule Open Babel uses).
const BOND_TOLERANCE: f64 = 0.45;
/// A nitrogen this close to a metal has given its lone pair to it.
const METAL_COORDINATION_DISTANCE: f64 = 2.7;
/// Atoms up to this far from the ligand are read, so that every residue that
/// can interact is complete and has its bonded neighbours.
const CONTEXT_RADIUS: f64 = 16.0;
/// Residues with an atom this close to the ligand are typed.
const PARTNER_RADIUS: f64 = 9.0;
/// Largest angle between the local normals of a ring that still counts as
/// planar, in degrees.
const RING_PLANARITY: f64 = 10.0;

/// The atoms around one ligand, without hydrogens and waters.
pub(super) struct Site<'a> {
    pub atoms: Vec<&'a Atom>,
    pub element: Vec<String>,
    pub position: Vec<V3>,
    pub bonds: Vec<Vec<usize>>,
    pub metal_bound: Vec<bool>,
    /// Indices of the ligand's atoms.
    pub ligand: Vec<usize>,
    /// Polymer residues near the ligand, each as indices of its atoms.
    pub partners: Vec<Vec<usize>>,
}

impl<'a> Site<'a> {
    /// `is_ligand_atom` picks the ligand's atoms among the HETATM records.
    pub fn new(
        structure: &'a PdbStructure,
        is_ligand_atom: impl Fn(&Atom) -> bool,
    ) -> Option<Self> {
        let ligand_positions: Vec<V3> = structure
            .atoms
            .iter()
            .filter(|a| is_ligand_atom(a) && !is_hydrogen(&element_of(a)))
            .map(|a| [a.x, a.y, a.z])
            .collect();
        if ligand_positions.is_empty() {
            return None;
        }
        let (mut low, mut high) = ([f64::MAX; 3], [f64::MIN; 3]);
        for p in &ligand_positions {
            for k in 0..3 {
                low[k] = low[k].min(p[k] - CONTEXT_RADIUS);
                high[k] = high[k].max(p[k] + CONTEXT_RADIUS);
            }
        }

        let mut site = Site {
            atoms: Vec::new(),
            element: Vec::new(),
            position: Vec::new(),
            bonds: Vec::new(),
            metal_bound: Vec::new(),
            ligand: Vec::new(),
            partners: Vec::new(),
        };
        let mut near_ligand = Vec::new();
        for atom in &structure.atoms {
            let p = [atom.x, atom.y, atom.z];
            if (0..3).any(|k| p[k] < low[k] || p[k] > high[k]) || is_water(&atom.residue_name) {
                continue;
            }
            let element = element_of(atom);
            if is_hydrogen(&element) {
                continue;
            }
            let nearest = ligand_positions
                .iter()
                .map(|l| distance(*l, p))
                .fold(f64::MAX, f64::min);
            if nearest > CONTEXT_RADIUS {
                continue;
            }
            if is_ligand_atom(atom) {
                site.ligand.push(site.atoms.len());
            }
            near_ligand.push(nearest <= PARTNER_RADIUS);
            site.atoms.push(atom);
            site.element.push(element);
            site.position.push(p);
        }
        site.connect();

        // Polymer residues with an atom near the ligand, in file order.
        let mut index_of: HashMap<(&str, i32, Option<char>, &str), usize> = HashMap::new();
        let mut residues: Vec<(Vec<usize>, bool)> = Vec::new();
        let ligand: HashSet<usize> = site.ligand.iter().copied().collect();
        for (i, atom) in site.atoms.iter().enumerate() {
            if atom.is_hetatm || ligand.contains(&i) {
                continue;
            }
            let key = (
                atom.chain_id.as_str(),
                atom.residue_seq,
                atom.ins_code,
                atom.residue_name.as_str(),
            );
            let slot = *index_of.entry(key).or_insert_with(|| {
                residues.push((Vec::new(), false));
                residues.len() - 1
            });
            residues[slot].0.push(i);
            residues[slot].1 |= near_ligand[i];
        }
        site.partners = residues
            .into_iter()
            .filter(|(_, near)| *near)
            .map(|(atoms, _)| atoms)
            .collect();
        Some(site)
    }

    /// Finds bonds by distance, and nitrogen, oxygen and sulfur atoms next to a metal.
    fn connect(&mut self) {
        const CELL: f64 = 3.3;
        let cell_of = |p: V3| {
            (
                (p[0] / CELL).floor() as i32,
                (p[1] / CELL).floor() as i32,
                (p[2] / CELL).floor() as i32,
            )
        };
        let mut grid: HashMap<(i32, i32, i32), Vec<usize>> = HashMap::new();
        for (i, p) in self.position.iter().enumerate() {
            grid.entry(cell_of(*p)).or_default().push(i);
        }
        let radius: Vec<Option<f64>> = self.element.iter().map(|e| covalent_radius(e)).collect();
        self.bonds = vec![Vec::new(); self.atoms.len()];
        self.metal_bound = vec![false; self.atoms.len()];
        for i in 0..self.atoms.len() {
            let (cx, cy, cz) = cell_of(self.position[i]);
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let Some(cell) = grid.get(&(cx + dx, cy + dy, cz + dz)) else {
                            continue;
                        };
                        for &j in cell {
                            if j <= i {
                                continue;
                            }
                            let d = distance(self.position[i], self.position[j]);
                            match (radius[i], radius[j]) {
                                (Some(ri), Some(rj)) => {
                                    if d > 0.4 && d < ri + rj + BOND_TOLERANCE {
                                        self.bonds[i].push(j);
                                        self.bonds[j].push(i);
                                    }
                                }
                                (None, Some(_)) if d < METAL_COORDINATION_DISTANCE => {
                                    self.metal_bound[j] = true;
                                }
                                (Some(_), None) if d < METAL_COORDINATION_DISTANCE => {
                                    self.metal_bound[i] = true;
                                }
                                _ => {}
                            }
                        }
                    }
                }
            }
        }
    }

    fn degree(&self, i: usize) -> usize {
        self.bonds[i].len()
    }
    fn is(&self, i: usize, element: &str) -> bool {
        self.element[i] == element
    }
    fn bond_length(&self, i: usize, j: usize) -> f64 {
        distance(self.position[i], self.position[j])
    }
    /// Whether the bond is clearly shorter than a single bond between the two elements.
    fn is_shorter_than_single(&self, i: usize, j: usize) -> bool {
        match (
            covalent_radius(&self.element[i]),
            covalent_radius(&self.element[j]),
        ) {
            (Some(a), Some(b)) => self.bond_length(i, j) < a + b - 0.07,
            _ => false,
        }
    }
    /// An oxygen or sulfur with a single bond partner (carbonyl, hydroxyl, oxo).
    fn is_terminal_chalcogen(&self, i: usize) -> bool {
        (self.is(i, "O") || self.is(i, "S")) && self.degree(i) == 1
    }
    /// Whether `i` carries a terminal oxygen or sulfur (a carbonyl-like group).
    fn has_terminal_chalcogen(&self, i: usize) -> bool {
        self.bonds[i].iter().any(|&m| self.is_terminal_chalcogen(m))
    }
    fn terminal_oxygens(&self, i: usize) -> usize {
        self.bonds[i]
            .iter()
            .filter(|&&m| self.is(m, "O") && self.degree(m) == 1)
            .count()
    }

    /// Whether an atom with three bonds lies in the plane of its neighbours.
    fn is_planar(&self, i: usize) -> bool {
        let v: Vec<V3> = self.bonds[i]
            .iter()
            .take(3)
            .map(|&n| unit(sub(self.position[n], self.position[i])))
            .collect();
        dot(v[0], cross(v[1], v[2])).abs() < 0.35
    }

    /// Hybridisation from the geometry of the bonded non-hydrogen atoms:
    /// 3 for sp3, 2 for sp2, 1 for sp.
    fn hybridisation(&self, i: usize, aromatic: &HashSet<usize>) -> u8 {
        if aromatic.contains(&i) {
            return 2;
        }
        let bonds = &self.bonds[i];
        match bonds.len() {
            0 => 3,
            1 => {
                let d = self.bond_length(i, bonds[0]);
                let to_carbon = self.is(bonds[0], "C");
                let (single, double) = match (self.element[i].as_str(), to_carbon) {
                    ("C", _) => (1.42, 1.25),
                    ("N", true) => (1.40, 1.22),
                    ("N", false) => (1.38, 0.0),
                    ("O", true) => (1.31, 0.0),
                    ("O", false) => (1.50, 0.0),
                    _ => return 3,
                };
                if d > single {
                    3
                } else if d > double {
                    2
                } else {
                    1
                }
            }
            2 => {
                let a = angle(
                    sub(self.position[bonds[0]], self.position[i]),
                    sub(self.position[bonds[1]], self.position[i]),
                );
                // A wide angle alone is not enough (old structures have distorted
                // CH2 groups): an sp2 atom also has a bond shorter than a single bond.
                let short = bonds.iter().any(|&n| self.is_shorter_than_single(i, n));
                if a > 155.0 {
                    1
                } else if a > 115.5 && short {
                    2
                } else {
                    3
                }
            }
            3 if self.is_planar(i) => 2,
            _ => 3,
        }
    }

    /// Rings of five or six atoms among `members`, each as a path around the
    /// ring. Rings with a bond across them (fused pairs seen as one) are left out.
    fn rings(&self, members: &HashSet<usize>) -> Vec<Vec<usize>> {
        fn walk(
            site: &Site,
            members: &HashSet<usize>,
            path: &mut Vec<usize>,
            found: &mut Vec<Vec<usize>>,
            seen: &mut HashSet<Vec<usize>>,
        ) {
            let (first, last) = (path[0], path[path.len() - 1]);
            for &next in &site.bonds[last] {
                if !members.contains(&next) {
                    continue;
                }
                if next == first && (path.len() == 5 || path.len() == 6) {
                    let mut key = path.clone();
                    key.sort_unstable();
                    if seen.insert(key) {
                        found.push(path.clone());
                    }
                } else if path.len() < 6 && next > first && !path.contains(&next) {
                    path.push(next);
                    walk(site, members, path, found, seen);
                    path.pop();
                }
            }
        }
        let mut starts: Vec<usize> = members.iter().copied().collect();
        starts.sort_unstable();
        let (mut found, mut seen) = (Vec::new(), HashSet::new());
        for start in starts {
            walk(self, members, &mut vec![start], &mut found, &mut seen);
        }
        found.retain(|path| {
            let n = path.len();
            !path.iter().enumerate().any(|(k, &a)| {
                self.bonds[a].iter().any(|&b| {
                    path.contains(&b) && b != path[(k + n - 1) % n] && b != path[(k + 1) % n]
                })
            })
        });
        found
    }

    /// A ring counts as aromatic when it is planar and made of carbon,
    /// nitrogen, oxygen or sulfur atoms that are not tetrahedral.
    fn is_aromatic_ring(&self, path: &[usize]) -> bool {
        let n = path.len();
        let flat_atoms = path.iter().all(|&a| {
            matches!(self.element[a].as_str(), "C" | "N" | "O" | "S")
                && (self.degree(a) < 3 || (self.degree(a) == 3 && self.is_planar(a)))
        });
        if !flat_atoms {
            return false;
        }
        let normals: Vec<V3> = (0..n)
            .map(|k| {
                let here = self.position[path[k]];
                cross(
                    sub(self.position[path[(k + n - 1) % n]], here),
                    sub(self.position[path[(k + 1) % n]], here),
                )
            })
            .collect();
        normals.iter().enumerate().all(|(k, a)| {
            normals[k + 1..].iter().all(|b| {
                let between = angle(*a, *b);
                between <= RING_PLANARITY || between >= 180.0 - RING_PLANARITY
            })
        })
    }

    fn ring(&self, path: Vec<usize>) -> Ring {
        let center = centroid(path.iter().map(|&a| self.position[a]));
        let n = path.len();
        let mut normal = [0.0; 3];
        for k in 0..n {
            normal = add(
                normal,
                cross(
                    sub(self.position[path[k]], center),
                    sub(self.position[path[(k + 1) % n]], center),
                ),
            );
        }
        Ring {
            atoms: path,
            center,
            normal: unit(normal),
        }
    }
}

/// How the hydrogen of a donor is placed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum DonorKind {
    /// One hydrogen in the plane of the donor's two neighbours (N-H of an
    /// amide, an aromatic ring, the peptide backbone).
    Planar,
    /// Two hydrogens in the plane of an sp2 group (amide or guanidinium NH2).
    PlanarPair,
    /// The hydrogen can rotate (hydroxyl, amine): its best position for the
    /// acceptor in question is used.
    Rotatable,
}

pub(super) struct Donor {
    pub atom: usize,
    pub kind: DonorKind,
}

pub(super) struct ChargedGroup {
    pub atoms: Vec<usize>,
    pub center: V3,
    /// An amine nitrogen with three bonded non-hydrogen atoms.
    pub tertiary_amine: bool,
}

pub(super) struct Ring {
    pub atoms: Vec<usize>,
    pub center: V3,
    pub normal: V3,
}

/// The roles of the atoms of a ligand, or of the residues around it.
#[derive(Default)]
pub(super) struct Typing {
    pub hydrophobic: Vec<usize>,
    pub acceptors: Vec<usize>,
    pub donors: Vec<Donor>,
    pub positive: Vec<ChargedGroup>,
    pub negative: Vec<ChargedGroup>,
    pub rings: Vec<Ring>,
}

impl Typing {
    fn donor(&mut self, atom: usize, kind: DonorKind) {
        self.donors.push(Donor { atom, kind });
    }
    fn charged(
        site: &Site,
        mut atoms: Vec<usize>,
        center: Option<V3>,
        tertiary_amine: bool,
    ) -> ChargedGroup {
        atoms.sort_unstable(); // file order
        let center = center.unwrap_or_else(|| centroid(atoms.iter().map(|&a| site.position[a])));
        ChargedGroup {
            atoms,
            center,
            tertiary_amine,
        }
    }
}

impl Site<'_> {
    pub fn ligand_typing(&self) -> Typing {
        let mut typing = Typing::default();
        self.type_from_geometry(&self.ligand, &mut typing);
        typing
    }

    pub fn partner_typing(&self) -> Typing {
        let mut typing = Typing::default();
        for residue in &self.partners {
            if is_standard_amino_acid(&self.atoms[residue[0]].residue_name) {
                self.type_amino_acid(residue, &mut typing);
            } else {
                self.type_from_geometry(residue, &mut typing);
            }
        }
        typing
    }

    /// Typing from elements and geometry.
    fn type_from_geometry(&self, members: &[usize], typing: &mut Typing) {
        let member_set: HashSet<usize> = members.iter().copied().collect();
        let rings: Vec<Vec<usize>> = self
            .rings(&member_set)
            .into_iter()
            .filter(|path| self.is_aromatic_ring(path))
            .collect();
        let aromatic: HashSet<usize> = rings.iter().flatten().copied().collect();
        let hyb = |i: usize| self.hybridisation(i, &aromatic);

        for &a in members {
            let bonds = &self.bonds[a];
            let degree = bonds.len();
            let count = |element: &str| bonds.iter().filter(|&&n| self.is(n, element)).count();
            match self.element[a].as_str() {
                "C" => {
                    if bonds.iter().all(|&n| self.is(n, "C")) {
                        typing.hydrophobic.push(a);
                    }
                    if degree == 3 && count("O") == 2 && count("C") == 1 {
                        // Carboxylate: both oxygens end here (an ester does not count).
                        let oxygens: Vec<usize> =
                            bonds.iter().copied().filter(|&n| self.is(n, "O")).collect();
                        if oxygens.iter().all(|&o| self.degree(o) == 1) {
                            typing
                                .negative
                                .push(Typing::charged(self, oxygens, None, false));
                        }
                    } else if degree == 3
                        && count("N") == 3
                        && !aromatic.contains(&a)
                        && bonds.iter().any(|&n| self.degree(n) == 1)
                    {
                        // Guanidinium (not the C2 of a guanine base, which is part of a ring)
                        let center = Some(self.position[a]);
                        typing
                            .positive
                            .push(Typing::charged(self, bonds.clone(), center, false));
                    }
                }
                "O" => {
                    let aromatic_neighbours = bonds.iter().filter(|n| aromatic.contains(n)).count();
                    let ester = degree == 2
                        && bonds
                            .iter()
                            .any(|&n| self.is(n, "C") && self.terminal_oxygens(n) > 0);
                    let weak =
                        degree == 2 && (aromatic.contains(&a) || aromatic_neighbours == 2 || ester);
                    if !weak {
                        typing.acceptors.push(a);
                    }
                    if degree == 1 {
                        let b = bonds[0];
                        let hydroxyl = match self.element[b].as_str() {
                            // Not the oxygens of a carboxylate.
                            "C" => hyb(a) == 3 && self.terminal_oxygens(b) < 2,
                            // Phosphates, sulfates, nitro and similar groups are taken as deprotonated.
                            "P" | "S" | "N" | "AS" | "B" => false,
                            _ => true,
                        };
                        if hydroxyl {
                            typing.donor(a, DonorKind::Rotatable);
                        }
                    }
                }
                "N" => {
                    if self.metal_bound[a] {
                        continue;
                    }
                    self.type_nitrogen(a, &rings, &aromatic, typing);
                }
                "S" => {
                    let oxygens: Vec<usize> =
                        bonds.iter().copied().filter(|&n| self.is(n, "O")).collect();
                    let center = Some(self.position[a]);
                    if degree == 3 && oxygens.is_empty() {
                        // Sulfonium
                        typing
                            .positive
                            .push(Typing::charged(self, vec![a], center, false));
                    } else if oxygens.len() >= 3 {
                        // Sulfonate or sulfate
                        let mut atoms = vec![a];
                        atoms.extend(oxygens);
                        typing
                            .negative
                            .push(Typing::charged(self, atoms, center, false));
                    }
                }
                "P" if degree > 0 && count("O") == degree => {
                    let mut atoms = vec![a];
                    atoms.extend(bonds.iter().copied());
                    let center = Some(self.position[a]);
                    typing
                        .negative
                        .push(Typing::charged(self, atoms, center, false));
                }
                _ => {}
            }
        }
        typing
            .rings
            .extend(rings.into_iter().map(|path| self.ring(path)));
    }

    fn type_nitrogen(
        &self,
        a: usize,
        rings: &[Vec<usize>],
        aromatic: &HashSet<usize>,
        typing: &mut Typing,
    ) {
        let bonds = &self.bonds[a];
        let degree = bonds.len();
        let hyb = |i: usize| self.hybridisation(i, aromatic);
        let center = Some(self.position[a]);
        if degree == 0 {
            return;
        }
        if degree >= 4 {
            // Quaternary ammonium
            if !aromatic.contains(&a) {
                typing
                    .positive
                    .push(Typing::charged(self, vec![a], center, false));
            }
            return;
        }
        let shortest = bonds
            .iter()
            .map(|&n| self.bond_length(a, n))
            .fold(f64::MAX, f64::min);

        if aromatic.contains(&a) {
            if degree == 3 {
                return; // substituted ring nitrogen: no hydrogen, lone pair in the ring
            }
            let five_ring = rings.iter().find(|r| r.len() == 5 && r.contains(&a));
            let Some(ring) = five_ring else {
                // Six-membered ring: N-H of a lactam, otherwise like pyridine.
                let carbonyls = bonds
                    .iter()
                    .filter(|&&n| self.has_terminal_chalcogen(n))
                    .count();
                if carbonyls == 2 || (carbonyls == 1 && shortest >= 1.36) {
                    typing.donor(a, DonorKind::Planar);
                } else {
                    typing.acceptors.push(a);
                }
                return;
            };
            // Five-membered ring: one atom gives its lone pair to the ring.
            let other_gives = ring.iter().any(|&x| {
                x != a
                    && (self.is(x, "O")
                        || self.is(x, "S")
                        || (self.is(x, "N") && self.degree(x) == 3))
            });
            if other_gives {
                typing.acceptors.push(a);
                return;
            }
            let free_nitrogens = ring
                .iter()
                .filter(|&&x| self.is(x, "N") && self.degree(x) == 2)
                .count();
            typing.donor(a, DonorKind::Planar);
            if free_nitrogens > 1 {
                // Which nitrogen carries the hydrogen cannot be told (as in imidazole).
                typing.acceptors.push(a);
            }
            return;
        }

        let conjugated = bonds.iter().any(|&n| hyb(n) < 3);
        let hetero_neighbour = bonds
            .iter()
            .any(|&n| matches!(self.element[n].as_str(), "S" | "P" | "N" | "O"));
        let hybridisation = hyb(a);
        let amine = hybridisation == 3 && !conjugated && !hetero_neighbour;
        match degree {
            3 => {
                if amine {
                    typing.acceptors.push(a);
                    typing
                        .positive
                        .push(Typing::charged(self, vec![a], center, true));
                }
            }
            2 => {
                if amine {
                    typing.acceptors.push(a);
                    typing.donor(a, DonorKind::Rotatable);
                    typing
                        .positive
                        .push(Typing::charged(self, vec![a], center, false));
                    return;
                }
                let nearest = *bonds
                    .iter()
                    .min_by(|&&x, &&y| {
                        self.bond_length(a, x)
                            .partial_cmp(&self.bond_length(a, y))
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
                    .unwrap_or(&bonds[0]);
                let carbonyl = bonds.iter().any(|&n| self.has_terminal_chalcogen(n));
                let plain = self.bonds[nearest]
                    .iter()
                    .all(|&m| m == a || self.is(m, "C"));
                let imine = hybridisation == 1
                    || shortest < 1.31
                    || (shortest < 1.35 && plain && !carbonyl);
                if imine {
                    typing.acceptors.push(a);
                } else {
                    typing.donor(a, DonorKind::Planar); // amide-like N-H
                }
            }
            _ => {
                if hybridisation == 1 {
                    typing.acceptors.push(a); // nitrile
                } else if amine {
                    typing.acceptors.push(a);
                    typing.donor(a, DonorKind::Rotatable);
                    typing
                        .positive
                        .push(Typing::charged(self, vec![a], center, false));
                } else {
                    typing.donor(a, DonorKind::PlanarPair); // amide, amidine or aniline NH2
                }
            }
        }
    }

    /// Typing of a standard amino acid from its atom names.
    fn type_amino_acid(&self, residue: &[usize], typing: &mut Typing) {
        let name = self.atoms[residue[0]].residue_name.as_str();
        let find = |atom_name: &str| {
            residue
                .iter()
                .copied()
                .find(|&i| self.atoms[i].name.trim() == atom_name)
        };
        let all =
            |names: &[&str]| -> Option<Vec<usize>> { names.iter().map(|n| find(n)).collect() };
        let present =
            |names: &[&str]| -> Vec<usize> { names.iter().filter_map(|n| find(n)).collect() };

        typing
            .hydrophobic
            .extend(present(hydrophobic_carbons(name)));
        typing.acceptors.extend(present(&["O", "OXT"]));
        typing.acceptors.extend(present(side_chain_acceptors(name)));
        if name != "PRO" {
            if let Some(n) = find("N") {
                // At a chain start the three hydrogens can rotate.
                let kind = if self.degree(n) >= 2 {
                    DonorKind::Planar
                } else {
                    DonorKind::Rotatable
                };
                typing.donor(n, kind);
            }
        }
        for (atom_name, kind) in side_chain_donors(name) {
            if let Some(i) = find(atom_name) {
                typing.donor(i, *kind);
            }
        }
        let (positive, negative): (&[&str], &[&str]) = match name {
            "ARG" => (&["NE", "NH1", "NH2"], &[]),
            "HIS" => (&["ND1", "NE2"], &[]),
            "LYS" => (&["NZ"], &[]),
            "ASP" => (&[], &["OD1", "OD2"]),
            "GLU" => (&[], &["OE1", "OE2"]),
            _ => (&[], &[]),
        };
        let atoms = present(positive);
        if !atoms.is_empty() {
            typing
                .positive
                .push(Typing::charged(self, atoms, None, false));
        }
        let atoms = present(negative);
        if !atoms.is_empty() {
            typing
                .negative
                .push(Typing::charged(self, atoms, None, false));
        }
        let rings: &[&[&str]] = match name {
            "PHE" | "TYR" => &[&["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]],
            "TRP" => &[
                &["CG", "CD1", "NE1", "CE2", "CD2"],
                &["CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"],
            ],
            "HIS" => &[&["CG", "ND1", "CE1", "NE2", "CD2"]],
            _ => &[],
        };
        for names in rings {
            if let Some(path) = all(names) {
                typing.rings.push(self.ring(path));
            }
        }
    }

    /// Where the hydrogen of `donor` can be, for an acceptor at `toward`.
    pub fn hydrogen_positions(&self, donor: &Donor, toward: V3) -> Vec<V3> {
        const N_H: f64 = 1.01;
        let d = self.position[donor.atom];
        let bonds = &self.bonds[donor.atom];
        let away = |n: usize| unit(sub(d, self.position[n]));
        match donor.kind {
            DonorKind::Planar if bonds.len() >= 2 => {
                return vec![add(
                    d,
                    scale(unit(add(away(bonds[0]), away(bonds[1]))), N_H),
                )];
            }
            DonorKind::PlanarPair if bonds.len() == 1 => {
                let x = bonds[0];
                let axis = away(x);
                if let Some(&y) = self.bonds[x].iter().find(|&&y| y != donor.atom) {
                    let side = sub(self.position[y], self.position[x]);
                    let side = unit(sub(side, scale(axis, dot(side, axis))));
                    let (c, s) = (60f64.to_radians().cos(), 60f64.to_radians().sin());
                    return vec![
                        add(d, scale(add(scale(axis, c), scale(side, s)), N_H)),
                        add(d, scale(sub(scale(axis, c), scale(side, s)), N_H)),
                    ];
                }
            }
            _ => {}
        }
        let to = unit(sub(toward, d));
        if bonds.is_empty() {
            return vec![add(d, to)];
        }
        // The hydrogen lies on a cone around the bond (or around the bisector of
        // two bonds); take the point of the cone nearest to the acceptor.
        let axis = unit(bonds.iter().fold([0.0; 3], |sum, &n| add(sum, away(n))));
        let mut side = sub(to, scale(axis, dot(to, axis)));
        if norm(side) < 1e-6 {
            side = cross(axis, [1.0, 0.0, 0.0]);
            if norm(side) < 1e-6 {
                side = cross(axis, [0.0, 1.0, 0.0]);
            }
        }
        let side = unit(side);
        let half_angle: f64 = if bonds.len() == 1 { 70.5 } else { 54.75 };
        let (c, s) = (half_angle.to_radians().cos(), half_angle.to_radians().sin());
        vec![add(d, add(scale(axis, c), scale(side, s)))]
    }
}

/// Carbon atoms bonded only to carbon and hydrogen.
fn hydrophobic_carbons(residue: &str) -> &'static [&'static str] {
    match residue {
        "ALA" | "ASN" | "ASP" | "HIS" | "MET" => &["CB"],
        "ARG" | "GLN" | "GLU" | "PRO" => &["CB", "CG"],
        "ILE" => &["CB", "CG1", "CG2", "CD1"],
        "LEU" => &["CB", "CG", "CD1", "CD2"],
        "LYS" => &["CB", "CG", "CD"],
        "PHE" => &["CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
        "THR" => &["CG2"],
        "TRP" => &["CB", "CG", "CD2", "CE3", "CZ2", "CZ3", "CH2"],
        "TYR" => &["CB", "CG", "CD1", "CD2", "CE1", "CE2"],
        "VAL" => &["CB", "CG1", "CG2"],
        _ => &[],
    }
}

fn side_chain_acceptors(residue: &str) -> &'static [&'static str] {
    match residue {
        "ASP" => &["OD1", "OD2"],
        "GLU" => &["OE1", "OE2"],
        "ASN" => &["OD1"],
        "GLN" => &["OE1"],
        "SER" => &["OG"],
        "THR" => &["OG1"],
        "TYR" => &["OH"],
        "HIS" => &["ND1", "NE2"],
        _ => &[],
    }
}

fn side_chain_donors(residue: &str) -> &'static [(&'static str, DonorKind)] {
    use DonorKind::{Planar, PlanarPair, Rotatable};
    match residue {
        "ARG" => &[("NE", Planar), ("NH1", PlanarPair), ("NH2", PlanarPair)],
        "ASN" => &[("ND2", PlanarPair)],
        "GLN" => &[("NE2", PlanarPair)],
        "HIS" => &[("ND1", Planar), ("NE2", Planar)],
        "LYS" => &[("NZ", Rotatable)],
        "SER" => &[("OG", Rotatable)],
        "THR" => &[("OG1", Rotatable)],
        "TYR" => &[("OH", Rotatable)],
        "TRP" => &[("NE1", Planar)],
        _ => &[],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse_pdb_string;

    /// A ligand built from (atom name, element, position).
    fn ligand(atoms: &[(&str, &str, [f64; 3])]) -> PdbStructure {
        let mut text = String::new();
        for (serial, (name, element, p)) in atoms.iter().enumerate() {
            text.push_str(&format!(
                "HETATM{:5} {name:<4} LIG A   1    {:8.3}{:8.3}{:8.3}  1.00 20.00          {element:>2}\n",
                serial + 1,
                p[0],
                p[1],
                p[2]
            ));
        }
        parse_pdb_string(&text).unwrap()
    }

    /// Names of the atoms in each role: (hydrophobic, acceptors, donors, positive, negative), and the ring count.
    fn roles(structure: &PdbStructure) -> ([Vec<String>; 5], usize) {
        let site = Site::new(structure, |a| a.is_hetatm && a.residue_name == "LIG").unwrap();
        let typing = site.ligand_typing();
        let names = |atoms: Vec<usize>| {
            let mut names: Vec<String> = atoms
                .iter()
                .map(|&i| site.atoms[i].name.trim().to_string())
                .collect();
            names.sort();
            names
        };
        (
            [
                names(typing.hydrophobic.clone()),
                names(typing.acceptors.clone()),
                names(typing.donors.iter().map(|d| d.atom).collect()),
                names(
                    typing
                        .positive
                        .iter()
                        .flat_map(|g| g.atoms.clone())
                        .collect(),
                ),
                names(
                    typing
                        .negative
                        .iter()
                        .flat_map(|g| g.atoms.clone())
                        .collect(),
                ),
            ],
            typing.rings.len(),
        )
    }

    fn polygon(n: usize, radius: f64, pucker: f64) -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| {
                let angle = k as f64 * 2.0 * std::f64::consts::PI / n as f64;
                let z = if k % 2 == 0 { pucker } else { -pucker };
                [radius * angle.cos(), radius * angle.sin(), z]
            })
            .collect()
    }

    fn ring_of<'a>(
        names: &[&'a str],
        elements: &[&'a str],
        at: Vec<[f64; 3]>,
    ) -> Vec<(&'a str, &'a str, [f64; 3])> {
        names
            .iter()
            .zip(elements)
            .zip(at)
            .map(|((n, e), p)| (*n, *e, p))
            .collect()
    }

    #[test]
    fn an_aliphatic_amine_is_a_charged_donor_and_acceptor() {
        let (roles, rings) = roles(&ligand(&[
            ("C1", "C", [0.0, 0.0, 0.0]),
            ("C2", "C", [1.53, 0.0, 0.0]),
            ("N", "N", [2.04, 1.38, 0.0]),
        ]));
        let [hydrophobic, acceptors, donors, positive, negative] = roles;
        assert_eq!(hydrophobic, ["C1"]); // C2 is bonded to nitrogen
        assert_eq!(
            (acceptors, donors, positive),
            (
                vec!["N".to_string()],
                vec!["N".to_string()],
                vec!["N".to_string()]
            )
        );
        assert!(negative.is_empty());
        assert_eq!(rings, 0);
    }

    #[test]
    fn an_amide_donates_from_nitrogen_and_accepts_at_oxygen_without_charge() {
        let (roles, _) = roles(&ligand(&[
            ("CH3", "C", [-1.52, 0.0, 0.0]),
            ("C", "C", [0.0, 0.0, 0.0]),
            ("O", "O", [0.62, 1.06, 0.0]),
            ("N", "N", [0.67, -1.15, 0.0]),
        ]));
        let [_, acceptors, donors, positive, negative] = roles;
        assert_eq!(acceptors, ["O"]);
        assert_eq!(donors, ["N"]);
        assert!(positive.is_empty() && negative.is_empty());
    }

    #[test]
    fn a_phosphate_is_negative_and_its_oxygens_accept_only() {
        let (roles, _) = roles(&ligand(&[
            ("P", "P", [0.0, 0.0, 0.0]),
            ("O1", "O", [1.5, 0.0, 0.0]),
            ("O2", "O", [-0.5, 1.41, 0.0]),
            ("O3", "O", [-0.5, -0.71, 1.22]),
            ("O4", "O", [-0.5, -0.71, -1.22]),
            ("C", "C", [-1.5, -1.71, -1.42]),
        ]));
        let [hydrophobic, acceptors, donors, positive, negative] = roles;
        assert_eq!(acceptors, ["O1", "O2", "O3", "O4"]);
        assert!(donors.is_empty() && positive.is_empty() && hydrophobic.is_empty());
        assert_eq!(negative, ["O1", "O2", "O3", "O4", "P"]);
    }

    #[test]
    fn flat_rings_are_aromatic_and_a_chair_is_not() {
        let carbons = ["C1", "C2", "C3", "C4", "C5", "C6"];
        let (flat, rings) = roles(&ligand(&ring_of(
            &carbons,
            &["C"; 6],
            polygon(6, 1.39, 0.0),
        )));
        assert_eq!(rings, 1);
        assert_eq!(flat[0].len(), 6);
        let (chair, rings) = roles(&ligand(&ring_of(
            &carbons,
            &["C"; 6],
            polygon(6, 1.45, 0.25),
        )));
        assert_eq!(rings, 0);
        assert_eq!(chair[0].len(), 6);
    }

    #[test]
    fn ring_nitrogens_accept_in_pyridine_and_donate_in_pyrrole() {
        let pyridine = ring_of(
            &["N1", "C2", "C3", "C4", "C5", "C6"],
            &["N", "C", "C", "C", "C", "C"],
            polygon(6, 1.39, 0.0),
        );
        let ([_, acceptors, donors, positive, _], rings) = roles(&ligand(&pyridine));
        assert_eq!(
            (acceptors, donors.len(), positive.len(), rings),
            (vec!["N1".to_string()], 0, 0, 1)
        );

        let pyrrole = ring_of(
            &["N1", "C2", "C3", "C4", "C5"],
            &["N", "C", "C", "C", "C"],
            polygon(5, 1.17, 0.0),
        );
        let ([_, acceptors, donors, _, _], rings) = roles(&ligand(&pyrrole));
        assert_eq!(
            (acceptors.len(), donors, rings),
            (0, vec!["N1".to_string()], 1)
        );
    }

    #[test]
    fn a_nitrogen_bound_to_a_metal_neither_donates_nor_accepts() {
        let mut atoms = ring_of(
            &["N1", "C2", "C3", "C4", "C5"],
            &["N", "C", "C", "C", "C"],
            polygon(5, 1.17, 0.0),
        );
        atoms.push(("FE", "FE", [3.2, 0.0, 0.0]));
        let ([_, acceptors, donors, _, _], _) = roles(&ligand(&atoms));
        assert!(acceptors.is_empty() && donors.is_empty());
    }

    /// The four tetrahedral directions, scaled to a bond length.
    fn tetrahedral(length: f64) -> [[f64; 3]; 4] {
        let k = length / 3f64.sqrt();
        [[k, k, k], [k, -k, -k], [-k, k, -k], [-k, -k, k]]
    }

    fn strings(names: &[&str]) -> Vec<String> {
        names.iter().map(|n| n.to_string()).collect()
    }

    #[test]
    fn a_guanidinium_group_is_positive_and_donates() {
        let ([_, acceptors, donors, positive, negative], _) = roles(&ligand(&[
            ("CZ", "C", [0.0, 0.0, 0.0]),
            ("N1", "N", [1.33, 0.0, 0.0]),
            ("N2", "N", [-0.665, 1.152, 0.0]),
            ("N3", "N", [-0.665, -1.152, 0.0]),
            ("CD", "C", [2.06, 1.26, 0.0]),
        ]));
        assert_eq!(positive, strings(&["N1", "N2", "N3"]));
        assert_eq!(donors, strings(&["N1", "N2", "N3"]));
        assert!(acceptors.is_empty() && negative.is_empty());
    }

    #[test]
    fn a_sulfonate_is_negative_and_a_sulfonium_positive() {
        let t = tetrahedral(1.45);
        let c = tetrahedral(1.8)[3];
        let ([_, acceptors, donors, positive, negative], _) = roles(&ligand(&[
            ("S", "S", [0.0; 3]),
            ("O1", "O", t[0]),
            ("O2", "O", t[1]),
            ("O3", "O", t[2]),
            ("C", "C", c),
        ]));
        assert_eq!(negative, strings(&["O1", "O2", "O3", "S"]));
        assert_eq!(acceptors, strings(&["O1", "O2", "O3"]));
        assert!(donors.is_empty() && positive.is_empty());

        let t = tetrahedral(1.8);
        let ([_, _, _, positive, negative], _) = roles(&ligand(&[
            ("S", "S", [0.0; 3]),
            ("C1", "C", t[0]),
            ("C2", "C", t[1]),
            ("C3", "C", t[2]),
        ]));
        assert_eq!(positive, strings(&["S"]));
        assert!(negative.is_empty());
    }

    #[test]
    fn amines_by_number_of_substituents() {
        let t = tetrahedral(1.48);
        let atoms = [
            ("N", "N", [0.0; 3]),
            ("C1", "C", t[0]),
            ("C2", "C", t[1]),
            ("C3", "C", t[2]),
            ("C4", "C", t[3]),
        ];
        // Quaternary: charged, no hydrogen, no lone pair.
        let ([_, acceptors, donors, positive, _], _) = roles(&ligand(&atoms));
        assert_eq!(positive, strings(&["N"]));
        assert!(acceptors.is_empty() && donors.is_empty());
        // Tertiary: charged, accepts, no hydrogen to place.
        let ([_, acceptors, donors, positive, _], _) = roles(&ligand(&atoms[..4]));
        assert_eq!((acceptors, positive), (strings(&["N"]), strings(&["N"])));
        assert!(donors.is_empty());
        // Secondary: charged, accepts and donates.
        let ([_, acceptors, donors, positive, _], _) = roles(&ligand(&atoms[..3]));
        assert_eq!(
            (acceptors, donors, positive),
            (strings(&["N"]), strings(&["N"]), strings(&["N"]))
        );
    }

    #[test]
    fn a_nitrile_nitrogen_accepts_only() {
        let ([_, acceptors, donors, positive, _], _) = roles(&ligand(&[
            ("C1", "C", [0.0, 0.0, 0.0]),
            ("C2", "C", [1.46, 0.0, 0.0]),
            ("N", "N", [2.62, 0.0, 0.0]),
        ]));
        assert_eq!(acceptors, strings(&["N"]));
        assert!(donors.is_empty() && positive.is_empty());
    }

    #[test]
    fn five_membered_rings_with_two_heteroatoms() {
        let names = ["X1", "C2", "N3", "C4", "C5"];
        // Imidazole: which nitrogen has the hydrogen cannot be told.
        let imidazole = ring_of(
            &["N1", "C2", "N3", "C4", "C5"],
            &["N", "C", "N", "C", "C"],
            polygon(5, 1.17, 0.0),
        );
        let ([_, acceptors, donors, positive, _], rings) = roles(&ligand(&imidazole));
        assert_eq!(
            (acceptors, donors),
            (strings(&["N1", "N3"]), strings(&["N1", "N3"]))
        );
        assert!(positive.is_empty());
        assert_eq!(rings, 1);
        // Oxazole: the oxygen gives its lone pair to the ring, the nitrogen accepts.
        let oxazole = ring_of(&names, &["O", "C", "N", "C", "C"], polygon(5, 1.17, 0.0));
        let ([_, acceptors, donors, _, _], rings) = roles(&ligand(&oxazole));
        assert_eq!(acceptors, strings(&["N3"]));
        assert!(donors.is_empty());
        assert_eq!(rings, 1);
    }

    #[test]
    fn a_ring_nitrogen_next_to_a_carbonyl_donates() {
        // 2-pyridone: the ring nitrogen carries the hydrogen, the oxygen accepts.
        let mut atoms = ring_of(
            &["N1", "C2", "C3", "C4", "C5", "C6"],
            &["N", "C", "C", "C", "C", "C"],
            polygon(6, 1.39, 0.0),
        );
        let c2 = atoms[1].2;
        atoms.push((
            "O2",
            "O",
            [c2[0] * (2.62 / 1.39), c2[1] * (2.62 / 1.39), 0.0],
        ));
        let ([_, acceptors, donors, _, negative], _) = roles(&ligand(&atoms));
        assert_eq!(acceptors, strings(&["O2"]));
        assert_eq!(donors, strings(&["N1"]));
        assert!(negative.is_empty());
    }

    #[test]
    fn elements_are_read_from_the_name_when_the_column_is_empty() {
        let mut structure = ligand(&[
            ("CL1", "", [0.0; 3]),
            ("CA", "", [5.0, 0.0, 0.0]),
            ("1HB", "", [9.0, 0.0, 0.0]),
        ]);
        let elements: Vec<String> = structure.atoms.iter().map(element_of).collect();
        assert_eq!(elements, ["CL", "C", "H"]);
        structure.atoms[0].is_hetatm = false;
        assert_eq!(element_of(&structure.atoms[0]), "C");
    }
}
