# Known differences from reference tools

Each entry says what differs, how often, and whether it is accepted or to be fixed. Counts come from
`results/<label>/`.

## Parser vs gemmi 0.7.5 (`results/0.7.1-main-c0c2576`, manifest `parser_v1`)

### Open — to be fixed

**Resolution of entries refined against two data sets.** For joint X-ray and neutron refinements `_refine` has two
rows; pdbrust reports the first, gemmi the smaller value (4LNC 2.19 vs 1.84 Å, 6U58 1.90 vs 1.89 Å, 9YJM 2.4 vs
2.2 Å: 3 of 2,000 mmCIF entries, seen in a one-off check; resolution is not yet part of `run_parser.py`).

**PDB lines that end before the element column.** Files written by docking and modelling programs often end each
ATOM line after the coordinates or after the B-factor. For the missing columns gemmi gives an occupancy of 1.0, a
B-factor of 20.0 and an element guessed from the atom name; pdbrust gives 1.0, 0.0 and an empty element. Seen in
`tests/dockq_validation/model.pdb` (all 4,886 atoms; `test_parser_subset.py` expects exactly this difference). No
file of the PDB archive is affected: all 230,655 agree with gemmi on the element. What the analyses that use the
element (hydrogen detection, radii in the ligand pose checks, interaction typing) do with such files has not been
examined; alpha carbons and calcium ions are told apart without it. Whether pdbrust should guess the element too
is not decided.

### Fixed

**mmCIF chain and residue identifiers were the label identifiers, not the author identifiers.** pdbrust filled
`chain_id` from `label_asym_id` and `residue_seq` from `label_seq_id`; gemmi, the legacy PDB format and the
literature use the author identifiers. Only 236 of 2,000 mmCIF files (11.8%) carried the same chain and residue
numbers as gemmi. Author identifiers are now the default (`results/author-ids-default`): all 2,000 mmCIF files
agree with gemmi on every compared field. Label identifiers remain available (`MmcifIds::Label`, Python
`author_ids=False`).

**mmCIF: one SEQRES record per entity instead of one per chain.** Only one copy of a repeated chain got a SEQRES
record; the set of chains with SEQRES matched the PDB-format file for 1,069 of 1,909 entries. Fixed in
`results/fix-mmcif-seqres/consistency.csv`: chains and sequences are identical for all 1,902 entries that have
SEQRES records.

**mmCIF files never populated `models`** (baseline `0.7.1-main-c0c2576`: model count differed from gemmi for all
283 multi-model mmCIF files). Fixed in `results/fix-mmcif-models`: 0 files differ. A single-model file still
leaves `models` empty in both formats, which `num_models()` reports as 1.

**The mmCIF reader worked line by line** (`results/main-b87fc63/cif_summary.md`). Loop rows were split at spaces and
only double quotes were understood, so in 2,000 mmCIF files 157,157 of 1,460,838 columns (10.8%) differed from
gemmi's reading of the same file, in every file. The affected tables were mostly ones pdbrust does not use, but
`refine` was misread in 109 files and `struct_conn` in 147. With a reader that follows the CIF syntax
(`results/fix-cif-tokenizer`) all 1,460,838 columns are identical in all 2,000 files. The atom-level comparison
(`parser.csv`), the format-consistency check and the unit-cell check give the same results as before.

### Accepted

None yet.

### Not yet compared

The ATOM/HETATM flag, metadata (title, resolution, unit cell), connectivity, and secondary-structure records.

## Secondary structure vs mkdssp 4.6.1 (manifest `dssp_v1`)

### Fixed

Baseline `results/author-ids-default/dssp.csv`: 97.48% agreement on all codes and 99.66% on three states over
493,214 residues; NMR entries 75.36% and 86.88%; no polyproline (P) assigned; 125,114 water and ligand residues
assigned coil. After the fixes (`results/fix-dssp-parity`): 99.92% and 99.94%, NMR 99.93% and 99.95%, and 64
residues assigned by pdbrust only. Causes: water and ligands treated as residues, all models merged, inverted
dihedral sign, hydrogens from the file used in place of mkdssp's placement, and H-bonds skipped between residues
adjacent in the list across a chain boundary.

### Open

- **Isolated bridges (B)** agree less well than the other codes (97.1%): of 5,735 residues mkdssp calls B,
  pdbrust calls 66 T, 49 C and 40 S. Not yet investigated.
- **64 residues** are assigned by pdbrust and not by mkdssp. mkdssp leaves out residues with an incomplete
  backbone; pdbrust keeps a residue that has a C-alpha and gives it C.
- One entry (2CMP, 56 residues) is below 95% three-state agreement. Not yet investigated.

### Not compared

- 4 of 600 entries make mkdssp 4.6.1 stop with an error while reading the mmCIF file (2VUF, 3LG3, 5NL2, 8YX0),
  and 47 have no protein residues.
- Accessibility, bridge partners, sheet labels and H-bond energies.

## DockQ vs DockQ 2.1.3 (manifest `dockq_v1`, 900 synthetic decoys, and DockQ's four example pairs)

### Fixed

Baseline `results/main-88f5e41/dockq.csv`: with the chain correspondence given to both tools, DockQ was within
0.01 of DockQ v2 for 706 of 900 decoys (78.4%) and in the same quality class for 843 (93.7%); LRMSD differed by
up to 16.5 Å, fnat by up to 0.109 and iRMSD by up to 1.06 Å. After the fixes (`results/fix-dockq-parity`): all
900 within 0.01 and in the same class; the largest differences are 0.0012 in DockQ, 0.04 Å in LRMSD, 0.014 Å in
iRMSD and none in fnat. Causes:

- **LRMSD when the two chains have the same number of residues.** The receptor (the chain that is superposed) is
  the larger chain; with equal sizes DockQ v2 takes the second chain and pdbrust took the first. LRMSD is not
  symmetric, so the values differed. This was most of the 194 decoys outside 0.01.
- **Insertion codes.** Residues were identified by chain and number only, so residue 52 and 52A were treated as
  one. Contacts, interface residues and the residue correspondence were wrong for chains with insertion codes
  (6 of the 10 manifest entries that have them were outside 0.01).
- **LRMSD paired atoms by position in the file** and gave no value when the two chains had different numbers of
  backbone atoms. Atoms are now paired by residue and atom name, as for iRMSD.
- **Chain correspondence chosen from sequence alone.** For chains with the same sequence the order in the file
  decided. On DockQ's 1A2K example pdbrust reported a total of 0.335 where DockQ v2 reports 0.653. Every pairing
  of equivalent chains is now scored and the best one kept; all four example pairs give DockQ v2's mapping and
  total.

### Open

- On the example pair `model.pdb`/`native.pdb`, where one residue of the model differs from the native, LRMSD is
  1.486 Å against DockQ v2's 1.516 Å (DockQ 0.7003 against 0.6999). Not yet investigated. The other 19 example
  interfaces agree to 0.001 Å.
- More than 5,000 pairings of equivalent chains (for example a homo-octamer, 8! = 40,320) are not searched:
  the sequence-based correspondence is used as before. DockQ v2 searches these.

### Not compared

- Real docking or structure-prediction models (CAPRI, CASP, AlphaFold-Multimer). The decoys are rigid-body moves
  of native chains plus noise.
- Models that lack residues or atoms present in the native, models with a different sequence, complexes with
  nucleic acids or small molecules, and DockQ's peptide mode.
- fnonnat, F1 and the clash count.

## lDDT vs OpenStructure 2.12.0 (manifest `lddt_v1`, 400 pairs of NMR models)

### Fixed

Baseline `results/main-d361cbe/lddt.csv` (396 pairs scored by both tools): all-atom lDDT within 0.005 of
OpenStructure for 3 pairs, pdbrust 0.050 lower on average; every residue within 0.005 for 1 pair. After the
fixes (`results/fix-lddt-parity`): 393 pairs within 0.005, largest difference 0.0085, no bias; every residue
within 0.005 for 379 pairs. C-alpha lDDT is unchanged (395 pairs within 0.005). Causes:

- **Hydrogens were scored.** lDDT is defined on heavy atoms.
- **Pairs of atoms within one residue were scored**; lDDT leaves them out.
- **Symmetric atoms** (ASP OD1/OD2, GLU OE1/OE2, PHE and TYR ring atoms, LEU CD1/CD2, VAL CG1/CG2, ARG NH1/NH2)
  were compared as named; the naming that fits better is now used, as in OpenStructure.
- **The terminal OXT was scored**; it is left out, as in OpenStructure.
- Atoms were paired by position in the file. They are now paired by chain, residue and atom name, and a
  reference atom the model lacks counts as not kept. Not exercised by this manifest.

### Accepted

- **Modified residues.** OpenStructure replaces a modified residue by its standard parent before scoring
  (phosphoserine is scored as serine) and drops residues it cannot map (terminal caps, unusual amino acids);
  pdbrust scores the atoms that are in the file. All 17 pairs in which some residue differs by more than 0.005,
  and all 3 pairs whose global score does, come from the 10 entries with such residues (14 of the 198 entries
  have any). The largest per-residue difference is 0.15 (phosphoserines in 2RVM); the one C-alpha pair outside
  0.005 (1MQX, a lantibiotic) is the same effect.

### Not compared

- 4 pairs (2 entries) with insertion codes, which OpenStructure rejects when residues are paired by number.
- Predicted models (CASP, AlphaFold), models with missing residues or atoms, complexes with nucleic acids or
  ligands, and OpenStructure's stereochemistry checks.

## Primary conformer (`results/primary-conformer`, PDB-format files of `parser_v1`)

No reference tool uses pdbrust's rule (highest mean occupancy per residue, first on a tie): gemmi keeps the first
alternate location, Biopython chooses per atom. The check is therefore against the same rule written a second
time on gemmi's data model, which tests the implementation and not the choice of rule. All 537 entries with
alternate locations keep the same atoms; the number of atoms kept equals gemmi's in every entry; 6,180 atoms in
201 entries are kept at another position than gemmi's first alternate location.

### Not compared

mmCIF files, and whether analyses give better results on the chosen conformer.

## Analyses on structures with alternate locations (`run_altloc_effect.py`, PDB-format files of `parser_v1`)

A consistency check, not a comparison with a reference tool: each analysis is run on the structure as read and on
`primary_conformer()` of it, for the 533 single-model entries with alternate locations and at most 60,000 atoms.

### Fixed

Baseline `results/before-analyses-primary-conformer`: the two results differed for all-atom lDDT in 196 entries,
DockQ in 94 of 254 entries with two to six chains, ligand pose checks in 44 of 486 entries with ligands, and the
secondary-structure string in 15; C-alpha RMSD failed with an atom-count error in 414 of the 527 entries that
have C-alpha atoms (the baseline table counts 420, which includes 6 nucleic-acid entries where the error is
correct). After the change (`results/fix-analyses-primary-conformer`) the results are the same for every entry
and every analysis. Against mkdssp, 5 entries gain 10 residues of agreement and none loses any; the DockQ and
lDDT comparisons give identical files.

Residue-level descriptors (`results/before-descriptors-primary-conformer` → `results/fix-descriptors-primary-conformer`,
run with `--only-descriptors`): before, the residue count differed from the number of distinct residues with a CA
atom in 414 of 533 entries, and composition, radius of gyration, largest CA distance, compactness, density and
mean CA B-factor differed in the same 414; the per-residue B-factor profile differed in 514. After, all agree in
all 533. Ten of the profile differences were not about alternate locations: residues that share a number
(insertion codes) were returned in an arbitrary order; they now keep file order.

### Not compared

- Per-atom B-factor statistics and the all-atom distance matrix still see every alternate location, by design.
  (Protein-ligand interactions use the primary conformer since the rewrite.)
- Ligand checks were run for at most two ligand types per entry, because the check takes 8 to 13 s on entries of
  2,000 to 4,000 atoms.
- Multi-model entries and mmCIF files.

## Alpha carbons vs gemmi 0.7.5 (`run_alpha_carbons.py`, single-model PDB-format files of `parser_v1`)

### Fixed

A calcium ion has the atom name `CA`, so the CA-based functions took it for an alpha carbon. Baseline
`results/before-alpha-carbon`: of 1,629 entries, `count_ca_residues()`, `get_ca_coords()` and `keep_only_ca()`
gave a different number than gemmi (residues with an atom named `CA` whose element is carbon) for the 91 entries
with such ions (457 ions). After (`results/fix-alpha-carbon`) all 1,629 agree. The DockQ and lDDT comparisons
give identical files.

### Not compared

- Multi-model entries and mmCIF files.
- Files without an element column, where the ion is recognised by its residue name `CA` (covered by a unit test
  only).

## PDB writer vs the original files (`run_writer.py`, PDB-format files of `parser_v1`)

Each file is read and written back; the TER records written are compared with those of the original.

### Fixed

Baseline `results/before-writer-ter`: no TER record was written (12,679 in the 1,909 original files). After
(`results/fix-writer-ter`): 12,677 are written in the same place and none is added; 1,907 entries match in full.

### Open

- 7KZL and 8TM9 each have a chain made only of HETATM residues (a modified oligomer); it gets no TER record.
- The writer writes only the records the parser keeps; HELIX, SHEET, ANISOU, ORIGX, SCALE and others are dropped.

### Not compared

- Files in which several molecules share a chain ID (simulation output): TER positions come from chain IDs, so
  such molecules are not separated.
- Whether other programs read the written files the same way as the originals.

## Unit cell vs gemmi 0.7.5 (`run_unit_cell.py`, `results/unit-cell`, both formats of `parser_v1`)

Lengths, angles, space group and Z agree with gemmi for all 1,902 PDB files and 1,718 mmCIF files that give a
cell. Written back and read again, the cell is unchanged in every file, and the CRYST1 line written is the line
of the original file in all 1,902 PDB files.

### Accepted

- A cell record without numbers (7 PDB files with an empty CRYST1, 2 mmCIF files with `?` for every length):
  pdbrust reports no cell; gemmi substitutes lengths of 1 and angles of 90. When such a file is written back
  the empty CRYST1 record is not written.

### Not compared

- CRYST1 records that do not follow the columns (simulation output); read as six numbers separated by white
  space, covered by a unit test only.
- ORIGX and SCALE records are neither read nor written.

## Ligand pose checks vs PoseBusters 0.6.5 (`run_posebusters.py`, PDB-format files of `parser_v1`)

1,802 ligand types in 1,089 single-model entries of at most 20,000 atoms, up to two ligand types per entry. Both
tools read the primary conformer as written by pdbrust. Only the checks pdbrust implements are compared
(distance to protein, volume overlap with protein, distance to cofactors).

### Fixed

Baseline `results/main-d85af88`: same verdict as PoseBusters for 79.8% of ligand types on distance to protein,
86.6% on volume overlap, 93.5% on distance to cofactors; volume overlap within one percentage point for 24.3%;
5,402 s in total, 1,502 s for the 39 NAG groups of 1Q5B. After (`results/fix-ligand-checks-parity`), with CONECT
records removed so that both tools see the same input: 100% on distance to protein with the same number of
clashing pairs for every ligand type, 99.6% on volume overlap, 99.6% on distance to cofactors; volume overlap
within one percentage point for 98.6%; 36 s in total.

- Hydrogens were counted; PoseBusters leaves them out.
- Radii were Bondi/Alvarez values with small metal radii; PoseBusters uses RDKit's table.
- Metal cofactors were judged at 0.5 × van der Waals radii; PoseBusters uses 0.75 × covalent radii for
  inorganic cofactors.
- The volume overlap used hard spheres; RDKit's shape has two soft shells of 0.25 A around each atom.
- The volume grid spanned every copy of the ligand type at once.

### Accepted

- **CONECT records.** pdbrust leaves out atom pairs that the file lists as bonded (covalent links, metal
  coordination); PoseBusters does not read them. As pdbrust reports, the distance-to-protein verdict agrees for
  87.3% and the cofactor verdict for 95.8%; in every case of disagreement pdbrust passes and PoseBusters fails.
  Docking output has no such records between ligand and protein.
- **Heavy water.** PoseBusters treats only `HOH` as water, so `DOD` counts as an organic cofactor there; this
  accounts for the 9 ligand types whose cofactor clash count still differs, 8 of them with a different verdict
  (in 2GVE, 3INS, 3Q3L, 3TMJ, 4Q49, 4QXK, 4RSG, 5MO1, 6D4L).
- **Volume overlap near the threshold.** RDKit lays its grid along the principal axes of the ligand; pdbrust's
  grid is along the coordinate axes. Values differ by 0.09 percentage points at the median and 2.5 at most,
  which changes the verdict for 8 ligand types close to 7.5%.
- PoseBusters gives no smallest distance for 15 ligand types with no protein atom within 6 A.

### Not compared

- Docking output. The entries are deposited structures; the ligand types that fail are mostly ions, covalently
  attached groups and modified residues.
- PoseBusters' checks of the ligand's own chemistry (bond lengths, angles, ring flatness, energy), which pdbrust
  does not implement.
- Distance to waters.
- 6 ligand types that RDKit could not read from the PDB text (3DWD, 3OW8, 4CPA, 4E74).
- pdbrust checks every residue with the given name together as one ligand; PoseBusters was given the same atoms.

## Protein-ligand interactions vs PLIP 2.4.0 (`run_plip.py`, single-model PDB-format files of `parser_v1`)

PLIP is the reference; a ligand is one residue with at least 6 non-hydrogen atoms; interactions with the 20
standard amino acids are counted. PLIP reports atoms by its own numbering (hydrogens dropped, serial numbers made
consecutive), so the file is written in that numbering first (`plip_input.py`).

### Fixed — the module was rewritten

Before (`results/main-cbe204c/plip_summary.md`) and after (`results/feature-interactions-rewrite/plip_summary.md`),
on the 684 ligands whose residue name occurs once in their entry (the old code could only be asked by name),
as recall / precision:

| Interaction | Before | After |
|---|---|---|
| Hydrogen bonds, protein residues | 82.8% / 59.9% | 92.2% / 80.5% |
| Hydrogen bonds, atom pairs | 67.7% / 36.5% | 83.4% / 69.8% |
| Salt bridges, protein residues | 93.2% / 37.2% | 92.2% / 90.6% |
| Hydrophobic contacts, protein residues | 99.2% / 44.8% | 97.5% / 99.1% |
| Hydrophobic contacts, atom pairs | 99.0% / 18.6% | 96.9% / 98.3% |
| Pi-stacking, protein residues | not reported | 92.0% / 92.9% |
| Cation-pi, protein residues | not reported | 73.8% / 77.5% |

The old code used distances only, took donors, acceptors and charges from atom names, and did not reduce
hydrophobic contacts; it reported 9,076 hydrophobic atom pairs where PLIP reports 1,701. Recall fell slightly for
salt bridges (93.2% to 92.2%) and hydrophobic contacts (99.2% to 97.5%): the old code found nearly everything
because it reported nearly everything. On all 3,858 ligands (every copy, 888 entries) the rewrite has: hydrogen
bonds 93.1% / 78.9% (residues) and 85.2% / 68.9% (atom pairs), salt bridges 89.7% / 93.7%, hydrophobic contacts
98.2% / 99.6% and 97.6% / 99.2%, pi-stacking 87.7% / 96.0%, cation-pi 82.2% / 77.3%.

### Accepted — pdbrust and PLIP differ by design

The remaining differences are mostly hydrogen bonds: of 14,528 atom pairs of pdbrust and 11,748 of PLIP, 10,012
are shared. Causes, counted on the same ligands in a one-off analysis (the counts below are not written by
`run_plip.py`):

- **Hydrogens that can rotate** (hydroxyl groups, amines). PLIP lets Open Babel place the hydrogen, in a position
  that does not depend on the surroundings, and then applies the angle criterion; pdbrust assumes the hydrogen
  turns to the acceptor. About 1,270 hydrogen bonds from Ser, Thr and Tyr hydroxyls and Lys amines and about
  1,240 from ligand oxygens are pdbrust's only. They are possible hydrogen bonds; a file without hydrogens cannot
  say more.
- **One bond per donor, chosen differently.** Both tools give a donor atom one hydrogen bond. In about 900 cases
  each they pick different acceptors for the same donor, which follows from the point above.
- **Trp NE1, Arg NE and His NE2 as donors.** On files without hydrogens PLIP 2.4.0 (Open Babel 3.1.1) types Trp NE1
  and Arg NE as acceptors and never as donors (0 of 1,337 and 10 of 2,944 occurrences in binding sites), and His
  NE2 as a donor in 6 of 1,848. All three carry a hydrogen (His NE2 in one of its tautomers). pdbrust types Trp NE1
  and Arg NE as donors only and both histidine nitrogens as donor and acceptor; about 450 of its hydrogen bonds
  that PLIP lacks come from these atoms.
- **Acid oxygens.** Open Babel adds a hydrogen to one oxygen of a phosphate, sulfate or carboxylate, so PLIP has
  them donate; pdbrust takes these groups as deprotonated, as acceptors only. Part of the about 430 hydrogen bonds
  from ligand oxygens that are PLIP's only.
- **Charged groups.** PLIP takes any carbon with two oxygens and one carbon as a carboxylate, which includes
  esters and the anomeric carbon of sugars; pdbrust requires both oxygens to be terminal. PLIP takes only tertiary
  and quaternary amines as positive; pdbrust also primary and secondary aliphatic amines. Where one tool has a
  salt bridge the other can have a hydrogen bond to the same residue (about 280 and 80 hydrogen bonds).
- **Ligands typed from geometry.** pdbrust reads hybridisation and aromaticity from bond lengths and angles, PLIP
  from Open Babel's perception; a distorted ring can be aromatic for one and not for the other. This is most of
  the difference in pi-stacking and cation-pi.
- **Partners.** pdbrust reports interactions with every polymer residue, nucleic acids and modified residues
  included; PLIP with the protein. Only the 20 standard amino acids are compared.

PLIP's own result varies slightly between runs on the same input: two runs on these files gave 11,750 and
11,748 hydrogen-bond atom pairs.

### Not covered

In the 3,858 ligands PLIP reports 4,195 water bridges, 1,457 metal contacts and 36 halogen bonds; pdbrust has no
such types. Four PLIP sites are residues in ATOM records (nucleotides, UNK, SEC), which pdbrust does not treat as
ligands.
