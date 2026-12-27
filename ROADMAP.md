# PDBRust Roadmap

Development plan for PDBRust. Last updated: 2026-12-27.

## Current Focus: Releasing v0.8.0

Through v0.7.0 PDBRust gained a broad feature set. A code review in September 2026 found issues that could make
results silently wrong on real-world files, so the cycle since then has made the existing features **correct,
robust, and validated against reference tools** before adding new ones. That work is merged on `main` and is not
yet released; what remains is listed under [Left before v0.8.0](#left-before-v080).

The plan had a non-breaking v0.7.2 before the breaking v0.8.0. Reading mmCIF files with author identifiers and the
rewrite of the interaction analysis are breaking changes that could not wait, so there is no v0.7.2: everything
since v0.7.1 is released as v0.8.0. What each breaking change means for existing code is in the
[CHANGELOG](CHANGELOG.md).

### Issues Found by the Review

| Area | Issue | Status |
|------|-------|--------|
| PDB parser | SSBOND symmetry operators misread (`1555` → `15`); panics on some short HEADER/TITLE/REMARK lines; non-numeric REMARKs (e.g. GROMACS output) abort parsing | ✅ Fixed in v0.7.1 |
| Writers | mmCIF writer does not quote values (a blank chain ID corrupts columns); PDB writer column-alignment issues | ✅ Fixed in v0.7.1 |
| Writers | The PDB writer wrote no TER records; CRYST1 and `_cell` were dropped | ✅ Fixed on `main` |
| mmCIF parser | Single-value items after the first `loop_` are dropped (title, resolution, cell missing); no multi-line `;` text fields | ✅ Fixed in v0.7.1 |
| mmCIF parser | Single-quoted values in loop rows are split at spaces; `pdbx_PDB_model_num` ignored; disulfides in `_struct_conn` not read; SEQRES for one copy of a chain only | ✅ Fixed on `main` (the reader follows the CIF syntax) |
| mmCIF IDs | Chain/residue IDs come from `label_*` fields, so they differ from the same entry in PDB format | ✅ Fixed on `main`: author IDs by default, label IDs with `MmcifIds::Label` (breaking) |
| Multi-model files | Analyses run on all NMR models combined | ✅ Fixed on `main` for secondary structure and backbone hydrogen bonds (first model) |
| Multi-model files | Atoms are stored twice (`atoms` and `models`) | Open, see [After v0.8.0](#data-model-and-api-not-scheduled) |
| Selections | `AtomSelection::CaOnly` also matches calcium ions; `Backbone` matches water oxygens | ✅ Fixed on `main` (`Atom::is_alpha_carbon()`) |
| DSSP | Diverges from mkdssp: virtual-H placement, β-bridge patterns, helix-start rule, PPII dihedral sign | ✅ Fixed on `main` |
| DockQ | LRMSD matches atoms by index; interfaces that fail are skipped instead of scored | ✅ Fixed on `main` |
| lDDT | Index-based atom matching; same-residue pairs included; no symmetric-atom handling | ✅ Fixed on `main` |
| Python wheels | Linux wheels are built without the RCSB feature ([#8](https://github.com/HFooladi/pdbrust/issues/8)) | ✅ Fixed in v0.7.1 (switch to rustls) |
| Alternate locations | The parser keeps every altloc, so both conformers are present at once and contacts through altloc pairs are counted twice | ✅ Fixed on `main`: parsing still keeps every alternate location; analyses and residue-level descriptors use `primary_conformer()` |
| Interactions | Salt bridges without a check for opposite charges, the same atom pair reported as hydrogen bond and salt bridge, no angle criteria, atoms typed by name alone (see below) | ✅ Fixed on `main`: rewritten on PLIP's criteria (breaking) |
| Radii | `ligand_quality::is_metal` covers 14 elements, so cisplatin adducts and molybdopterin sites lose their coordination silently | ✅ Fixed on `main`: every metallic element; radii are RDKit's |
| Parallelism | "Parallel processing" was advertised, but no code used `rayon` | ✅ Fixed on `main`: `pdbrust::parallel` |
| Speed and coverage claims | "40-260x faster" came from a comparison with one small Python package; "100% of the PDB" meant that no file returned an error | ✅ Replaced on `main` by measured comparisons (see below) |

### Interaction detection: what was wrong (found 2026-09-21) and what replaced it

Found while building a separate interaction engine against this crate as a reference, by running
`ligand_interactions("MK1")` on `examples/pdb_files/1HSG.pdb` (HIV-1 protease with indinavir) with v0.7.1.

- **Salt bridges.** The test was "the protein atom is charged and the ligand atom might be charged", with no check
  that the two charges are opposite, and a ligand atom "might be charged" if it was a nitrogen named `N…` or an
  oxygen named `O…`, which is nearly every ligand N and O. Indinavir is neutral and has no acidic group, yet eight
  salt bridges were reported, among them `ARG8 NH2 <-> MK1 N5`. All eight were false positives.
- **Double counting.** They were hydrogen bonds, and five of them also appeared in the list of nine hydrogen bonds.
- **Geometry.** Hydrogen bonds used distance only; there was no angle criterion anywhere, no hydrogens and no
  protonation states.
- **Typing.** Any carbon not named `CA` or `C` counted as hydrophobic, including Arg CZ, Asp CG and Glu CD; donors
  and acceptors were matched by atom name alone, ignoring the residue.

The module was rewritten on PLIP's criteria ([#59](https://github.com/HFooladi/pdbrust/pull/59)): chemical groups
instead of atom names, an angle criterion at a hydrogen placed from the heavy atoms, salt bridges between the
centres of two groups of opposite charge, and pi-stacking and cation-pi interactions added. For 1HSG it now reports
the two salt bridges PLIP reports. Agreement with PLIP 2.4.0 is in the table below; where the two differ by design
is in [`validation/known_differences.md`](validation/known_differences.md). Still not done: protonation-state
prediction, water bridges, halogen bonds, metal coordination.

### Validation: targets and results

Every comparison is a script in [`validation/`](validation/README.md); its output is committed under
`validation/results/`.

| Component | Reference | Target | Result on `main` |
|-----------|-----------|--------|------------------|
| Parser, PDB format | gemmi 0.7.5 | 100% agreement | Every atom and compared field equal in all 230,655 files of the archive (2,057,302,767 atoms) |
| Parser, mmCIF | gemmi 0.7.5 | 100% agreement | Every atom and compared field equal in all 264,761 files of the archive (3,212,894,628 atoms); every value of every CIF table equal on 2,000 entries |
| DSSP | mkdssp 4.6.1 | ≥ 99.5% (all codes), ≥ 99.8% (three states) per residue | 99.92% and 99.94% on 549 entries (493,214 residues) |
| lDDT | OpenStructure 2.12.0 | abs(Δ global score) ≤ 0.005 | All-atom lDDT within 0.005 for 393 of 396 pairs of NMR models |
| DockQ | DockQ 2.1.3 | abs(ΔDockQ) ≤ 0.01 for ≥ 99% of interfaces | Within 0.01 for all 900 decoys of 300 native interfaces (rigid-body moves of native chains) |
| Ligand pose checks | PoseBusters 0.6.5 | ≥ 99% pass/fail agreement | With the same input: distance to protein 100%, cofactors 99.6%, volume overlap 99.6% of 1,802 ligand types. As reported by pdbrust, which leaves out pairs bonded by CONECT records, the distance verdict agrees for 87.3% |
| Protein-ligand interactions | PLIP 2.4.0 | none was set | Recall / precision on 3,858 ligands: hydrogen-bonded residues 93.1% / 78.9%, salt bridges 89.7% / 93.7%, hydrophobic contacts 98.2% / 99.6%, pi-stacking 87.7% / 96.0%, cation-pi 82.2% / 77.3% |

Speed is measured against gemmi, pdbtbx, Biotite and Biopython (reading) and against mkdssp, OpenStructure and
DockQ v2 (analyses), on one core and on many; the numbers, losses included, are in the [README](README.md#performance).
For PDB-format files gemmi is faster than pdbrust.

### Milestones

**Maintenance (no release) ✅:** modernized CI (current GitHub Actions, feature-combination checks, a Python test
job), committed `Cargo.lock`, switched `reqwest` to rustls (fixes #8), and merged PR #16.

**v0.7.1 — Safety patch (non-breaking) ✅ released 2026-09-16**
- Panic-free PDB parsing (safe fixed-column access), with tolerant handling of blank or odd fields; hybrid-36
  numbers read and written
- Writer fixes: mmCIF value quoting and PDB column layout; files are checked by reading them back with gemmi
- mmCIF title, resolution and other single-value items read correctly
- No-panic property tests and PDB/mmCIF round-trip tests; first Python test suite; Python 3.14 wheels (3.9 dropped)
- Ships the unreleased molecular inventory

**v0.8.0 — Correctness release (breaking) — merged on `main`, not yet released**
- mmCIF: a reader that follows the CIF syntax (quoting, text fields, continuation lines); author identifiers by
  default; models, disulfide bonds and SEQRES for every chain; 2 to 3 times faster with a quarter of the memory
- A `validation/` harness with comparisons against gemmi, mkdssp, OpenStructure, DockQ v2, PoseBusters and PLIP
- DSSP, lDDT, DockQ and the ligand pose checks brought into agreement with their reference tools
- Protein-ligand interactions rewritten on PLIP's criteria, with pi-stacking and cation-pi
- Alternate locations: `primary_conformer()`, used by every analysis
- Unit cell read and written (CRYST1, `_cell`; closes [#30](https://github.com/HFooladi/pdbrust/issues/30)); TER
  records written
- `pdbrust::parallel` for reading many files on several threads
- A crate-internal spatial grid behind DSSP, lDDT, DockQ and the ligand pose checks; faster PDB reading and
  faster writing, with results unchanged
- Security updates of the TLS stack used for RCSB downloads

#### Left before v0.8.0

- ✅ [`MIGRATION.md`](MIGRATION.md), collected from the "what changes for you" notes in the CHANGELOG
- ✅ CI compares the parser with gemmi on the structure files kept in the repository
  (`validation/test_parser_subset.py`). The Rust tests hold secondary structure and DockQ to stored values from
  mkdssp and DockQ v2; the comparisons on thousands of entries are run by hand
- ✅ [`CONTRIBUTING.md`](CONTRIBUTING.md) and [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md)
- ✅ Dependencies in `Cargo.lock` updated for the open security advisories
- Version numbers, CHANGELOG date, tag; crates.io, PyPI, GitHub release and Zenodo DOI

**v0.9.x — Structure completeness (additive):** see [Future Work](#future-work-after-v080).

**v1.0 — API freeze:** semver checks in CI, a documentation site, an MSRV policy.

### API Stability Policy

v0.8.0 is the single planned breaking release. After it, changes are meant to be additive until 1.0. The items
under [Data model and API](#data-model-and-api-not-scheduled) were planned for v0.8.0 and are not in it; those of
them that cannot be done without breaking existing code wait for 1.0.

## Completed

> Features as first released. Several were corrected since (DSSP, DockQ, lDDT, mmCIF parsing, interactions, ligand
> pose checks): see [Issues Found by the Review](#issues-found-by-the-review) and the [CHANGELOG](CHANGELOG.md).

### Python Bindings (PyO3) ✅
- Created `pdbrust-python` package, published to PyPI (`pip install pdbrust`)
- Full API: parsing, filtering, descriptors, quality, RCSB search/download
- Numpy integration: `get_coords_array()`, `get_ca_coords_array()`
- Multi-platform wheels: Linux, macOS, Windows (Python 3.10-3.14)
- GitHub Actions CI/CD for automated releases

### Contact Maps / Distance Matrices ✅
- `structure.distance_matrix_ca()` → 2D f64 matrix (CA atoms)
- `structure.contact_map_ca(threshold)` → 2D boolean matrix (default: 8.0 Å)
- `structure.distance_matrix()` → 2D f64 matrix (all atoms)
- `structure.contact_map(threshold)` → 2D boolean matrix (default: 4.5 Å)
- Python bindings return numpy arrays (N×N)
- Essential for ML applications (GNNs, protein transformers)

### RMSD / Structure Superposition ✅
- Kabsch algorithm for optimal alignment using nalgebra SVD
- `structure.rmsd_to(other)` → f64 (CA atoms)
- `structure.align_to(target)` → (aligned_structure, AlignmentResult)
- `structure.per_residue_rmsd_to(target)` → Vec<PerResidueRmsd>
- Flexible atom selection: CA only (default), backbone, all atoms, custom
- Python bindings with AtomSelection, AlignmentResult, PerResidueRmsd types
- Under `geometry` feature flag (requires nalgebra)

### mmCIF Writing ✅
- `write_mmcif_file()` function for file output
- `write_mmcif_string()` for string output
- `write_mmcif()` for generic writer output
- `write_gzip_mmcif_file()` for compressed output (gzip feature)
- Full Python bindings included
- Supports ATOM/HETATM, SEQRES, SSBOND data

### Selection Language (Query DSL) ✅
- PyMOL/VMD-style selection syntax: `structure.select("chain A and name CA")`
- Basic selectors: `chain`, `name`, `resname`, `resid`, `element`
- Range selections: `resid 1:100`
- Keywords: `backbone`, `protein`, `nucleic`, `water`, `hetero`, `hydrogen`
- Boolean operators: `and`, `or`, `not`, parentheses for grouping
- Numeric comparisons: `bfactor < 30.0`, `occupancy >= 0.5`
- Zero external dependencies (hand-written recursive descent parser)
- Full Python bindings included

### DSSP 4-like Secondary Structure Assignment ✅
- Implements Kabsch & Sander algorithm with DSSP 4 updates (Hekkelman et al., 2025)
- H-bond detection using electrostatic energy model (E < -0.5 kcal/mol threshold)
- 9-state classification: H (α-helix), G (3₁₀-helix), I (π-helix), P (κ-helix/PPII), E (extended), B (β-bridge), T (turn), S (bend), C (coil)
- PPII/κ-helix detection using backbone dihedral angles (φ = -75° ± 29°, ψ = +145° ± 29°)
- `structure.assign_secondary_structure()` → `SecondaryStructureAssignment`
- `structure.secondary_structure_string()` → String (e.g., "HHHHEEEECCCC")
- `structure.secondary_structure_composition()` → (helix_fraction, sheet_fraction, coil_fraction)
- Full Python bindings with iterator and indexing support
- Under `dssp` feature flag (included in `analysis`)

### Async RCSB Downloads ✅
- Async variants of download functions for efficient bulk downloading
- `download_multiple_async()` with concurrency control via `AsyncDownloadOptions`
- Configurable: max_concurrent (default: 5), rate_limit_ms (default: 100ms), timeout, retries
- Preset options: `conservative()` for rate-limited scenarios, `fast()` for high-throughput
- Automatic retry with exponential backoff on transient failures
- Python bindings: `download_multiple()` with `AsyncDownloadOptions` and `DownloadResult`
- Under `rcsb-async` feature flag (included in `full`)

### B-factor Analysis ✅
- `structure.b_factor_mean()` → mean B-factor across all atoms
- `structure.b_factor_mean_ca()` → mean B-factor for CA atoms only
- `structure.b_factor_min()`, `b_factor_max()`, `b_factor_std()` → basic statistics
- `structure.b_factor_profile()` → per-residue B-factor statistics (mean, min, max)
- `structure.flexible_residues(threshold)` → identify mobile/disordered regions
- `structure.rigid_residues(threshold)` → identify well-ordered regions
- `structure.normalize_b_factors()` → Z-score normalization for cross-structure comparison
- `structure.b_factor_percentile(atom_serial)` → get percentile rank of atom's B-factor
- `ResidueBFactor` struct with chain_id, residue_seq, residue_name, and B-factor stats
- Full Python bindings with `ResidueBFactor` class
- B-factor fields added to `StructureDescriptors`
- Under existing `descriptors` feature flag

### AlphaFold/pLDDT Support ✅
- Detect AlphaFold/ESMFold predicted structures from B-factor range heuristics
- Interpret B-factor column as pLDDT confidence scores (0-100)
- `structure.is_predicted()` → detect AI-predicted structures
- `structure.plddt_mean()` → mean confidence score
- `structure.per_residue_plddt()` → per-residue pLDDT with confidence categories
- `structure.low_confidence_regions(threshold)` → identify disordered regions (pLDDT < threshold)
- `structure.high_confidence_regions(threshold)` → identify well-predicted regions
- `structure.plddt_distribution()` → fraction in each confidence category (VeryHigh, Confident, Low, VeryLow)
- `ConfidenceCategory` enum with `is_reliable()` and `needs_caution()` methods
- `ResiduePlddt` struct with plddt, plddt_min, plddt_max, confidence_category
- Full Python bindings with `ConfidenceCategory`, `ResiduePlddt` classes
- Under existing `descriptors` feature flag

### Phi/Psi Dihedral Angles & Ramachandran Analysis ✅
- Expose DSSP's internal dihedral calculations to users
- `structure.phi_psi_angles()` → Vec<ResidueDihedrals> for all backbone dihedrals
- `structure.ramachandran_outliers()` → residues in unfavored regions
- `structure.ramachandran_statistics()` → RamachandranStats with favored/allowed/outlier counts and fractions
- Cis peptide bond detection via `ResidueDihedrals.is_cis_peptide()` and `is_trans_peptide()`
- `RamachandranRegion` enum: Core, Allowed, Generous, Outlier, Glycine, Proline, PrePro, Unknown
- Proper IUPAC sign convention for phi/psi angles
- Full Python bindings with `ResidueDihedrals`, `RamachandranRegion`, `RamachandranStats` classes
- Requires both `descriptors` and `dssp` feature flags

### Hydrogen Bond Network API ✅
- Expose DSSP's H-bond detection with user-friendly API
- `structure.mainchain_hbonds()` → Vec<MainchainHBond> for all backbone H-bonds
- `structure.hbonds_for_residue(chain, resid)` → ResidueHBonds with donated/accepted lists
- `structure.hbond_statistics()` → HBondStats with counts by type and mean energy
- `HBondType` enum: IntraHelical, BetaSheet, Turn, LongRange, InterChain
- `MainchainHBond` struct with donor/acceptor info, energy, distance, sequence separation
- Methods: `is_strong()` (E < -1.5), `is_helical()`, `is_beta_sheet()`
- Full Python bindings with `MainchainHBond`, `ResidueHBonds`, `HBondStats`, `HBondType` classes
- Requires both `descriptors` and `dssp` feature flags

### Protein-Ligand Interaction Analysis ✅
- `structure.binding_site(ligand_name, distance)` → BindingSite with contact residues
- `structure.ligand_interactions(ligand_name)` → LigandInteractionProfile
- `structure.all_ligand_interactions()` → analyze all ligands in structure
- `structure.ligand_interactions_at(chain, resid, ins_code)` → one copy of a ligand, by position
- PLIP's criteria since the rewrite: hydrogen bonds (≤4.1 Å, >100° at the hydrogen), salt bridges (≤5.5 Å between
  charge centres), hydrophobic contacts (≤4.0 Å), pi-stacking (≤5.5 Å), cation-pi (≤6.0 Å)
- `ContactResidue` with min_distance and num_contacts
- `ProteinLigandHBond` with donor/acceptor identification and angle
- `SaltBridge` with the atoms of the two charged groups
- `HydrophobicContact`, `PiStacking`, `PiCation`
- Full Python bindings with all interaction types
- Under existing `descriptors` feature flag

### Ligand Pose Quality (PoseBusters-style Geometry Checks) ✅
- Validate protein-ligand complex geometry using PoseBusters-inspired criteria
- VDW radii-based clash detection (0.75 × sum of vdW radii threshold)
- Grid-based volume overlap calculation (7.5% threshold, 0.8 vdW scaling)
- Cofactor clash detection (van der Waals radii for organic cofactors, covalent radii for metal ions and other
  inorganic cofactors, as in PoseBusters)
- CONECT record handling for covalent ligands
- `structure.ligand_pose_quality(ligand_name)` → Option<LigandPoseReport>
- `structure.all_ligand_pose_quality()` → Vec<LigandPoseReport>
- `structure.get_ligand_names()` → Vec<String>
- `LigandPoseReport` with clashes, overlap %, and pass/fail verdicts
- `AtomClash` with severity scoring and detailed atom information
- Van der Waals and covalent radii for all 118 elements (RDKit's values, which PoseBusters uses)
- Full Python bindings: `PyLigandPoseReport`, `PyAtomClash` classes
- Under `ligand-quality` feature flag (included in `analysis`)

### LDDT (Local Distance Difference Test) ✅
- `structure.lddt_to(reference)` → f64 (0.0 to 1.0, higher is better)
- `structure.lddt_to_with_options(reference, selection, options)` → LddtResult with detailed statistics
- `structure.per_residue_lddt_to(reference)` → Vec<PerResidueLddt> for quality analysis
- Superposition-free metric (invariant to rotation/translation)
- Configurable inclusion radius (default: 15.0 Å) and thresholds (default: 0.5, 1.0, 2.0, 4.0 Å)
- Same metric used by AlphaFold (pLDDT) and CASP structure prediction evaluations
- `LddtResult` with global score, per-threshold scores, and pair counts
- `PerResidueLddt` for identifying poorly modeled regions
- Full Python bindings: `LddtOptions`, `LddtResult`, `PerResidueLddt` classes
- Under `geometry` feature flag (requires nalgebra)

### Molecular Inventory ✅ (v0.7.1)
- One-call breakdown of structure contents — chains, ligands, water, ions
- `structure.molecular_inventory()` → `MolecularInventory`
- Per-chain summary: `ChainInventory` with type (Protein, NucleicAcid, Mixed, Water, Other), residue/atom counts
- Ligand detection: `LigandInfo` with name, chain, residue sequence, atom count (ions excluded)
- Global counts: protein/nucleic/water/het atoms, chain counts, water molecules
- Pretty-print via `Display` trait
- No feature flags required — works on any `PdbStructure`
- Full Python bindings: `MolecularInventory`, `ChainInventory`, `ChainType`, `LigandInfo`

### DockQ v2 Interface Quality Assessment ✅
- Standard metric for CAPRI/CASP-multimer protein-protein interface evaluation
- `structure.dockq_to(native)` → DockQResult with per-interface scores and overall DockQ
- `structure.dockq_to_with_options(native, options)` → DockQResult with custom thresholds/mapping
- `find_chain_mapping(model, native)` → auto-detect chain correspondence via sequence alignment
- `calculate_interface_dockq(model, native, chains, options)` → score specific interfaces
- Needleman-Wunsch sequence alignment for chain and residue matching
- Interface contact detection: fnat (fraction native contacts), fnonnat, F1 score
- iRMSD (interface RMSD) with Kabsch superposition of interface backbone atoms
- LRMSD (ligand RMSD) after receptor alignment
- DockQ formula: (fnat + 1/(1+(iRMSD/1.5)²) + 1/(1+(LRMSD/8.5)²)) / 3
- Quality classification: Incorrect (<0.23), Acceptable (0.23–0.49), Medium (0.49–0.80), High (≥0.80)
- Multi-interface support with contact-weighted averaging
- Automatic chain permutation search (optimal for ≤8 chains, greedy for larger)
- `DockQResult`, `InterfaceResult`, `DockQOptions`, `DockQQuality`, `ChainMappingStrategy` types
- Under `dockq` feature flag (requires `geometry`/nalgebra, included in `analysis`)

## Future Work (after v0.8.0)

### Data model and API (not scheduled)

Planned for v0.8.0 and not done. The first group is additive; the second changes existing types.

- Multi-member gzip files; `.gz` detection in `parse_structure_file`; `PdbStructure::from_file` for mmCIF as well
  (it reads PDB format only)
- Validate PDB IDs used as download file names; remove unused dependencies
- Fuzzing (cargo-fuzz)
- `ParseOptions` (lenient by default with warnings; strict mode) and error types with line numbers
- Structure metadata (experimental methods, entities, links); Python type stubs
- Runnable documentation examples in place of `ignore`d ones; a larger Python test suite
- `models` as the single atom store (`atoms()` = first model); new atom fields (formal charge, segment ID);
  residue/chain views and a shared `ResidueId`; an API consistency pass

### v0.9.x — Structure Completeness (additive)

Listed in dependency order.

#### Spatial Index and Neighbor Queries
- The cell grid that DSSP, lDDT, DockQ and the ligand pose checks use is crate-internal (done); make it public
- `structure.neighbors_within(point, radius)`, `structure.contacts_between(sel1, sel2, cutoff)`
- Selection language: `within X of ...`, `around`, `byres`

#### Symmetry and Biological Assemblies
- Unit cell and space group are read and written (done in v0.8.0)
- Parse and apply REMARK 350 BIOMT records (PDB) and `_pdbx_struct_assembly_gen` + `_pdbx_struct_oper_list`
  (mmCIF), including operator expressions such as `(1-60)(61-88)`
- `structure.biological_assembly(id)` → full biological unit with deterministic chain naming
- `structure.symmetry_mates()` → crystallographic neighbors
- Critical for homo-oligomers (most proteins function as multimers); validated against gemmi

#### Solvent Accessible Surface Area (SASA)
- Shrake-Rupley algorithm with per-atom and per-residue breakdown
- Relative SASA (Tien et al. 2013 maximum values) and buried/exposed classification
- `structure.sasa()`, `structure.per_residue_sasa()`, `structure.buried_residues(threshold)`
- Validated against FreeSASA

#### Missing Residues, Missing Atoms, and Chain Breaks
- REMARK 465/470 (PDB) and `_pdbx_unobs_or_zero_occ_residues` (mmCIF)
- SEQRES/entity sequence ↔ modeled residue alignment
- Chain-break detection from C–N distances

#### Clashscore / Steric Clashes
- Heavy-atom van der Waals overlap (≥ 0.4 Å, MolProbity-like), documented as an approximation without
  hydrogens/Probe
- `structure.clashscore()` → clashes per 1000 atoms; `structure.steric_clashes()` → atom pairs with overlap
- Shares clash code with `ligand-quality`

#### Author Annotations and Links
- HELIX/SHEET and `_struct_conf`/`_struct_sheet_range` (author-assigned secondary structure)
- LINK and `_struct_conn` covalent/metal links (also gives ligands bond topology)
- MODRES, ANISOU

#### BinaryCIF
- `.bcif` reader behind a `bcif` feature, reusing the CIF data model; BinaryCIF downloads from RCSB/PDBe/AFDB

### Later / Parking Lot

Deferred during the hardening cycle; to be re-prioritized from user feedback.

- **Sequence alignment API**: expose the Needleman-Wunsch used by DockQ as `structure.align_sequence_to(other)` and
  `structure.rmsd_aligned(other)`
- **Ligand chemistry**: Chemical Component Dictionary (bond orders/topology) → the remaining PoseBusters checks
  (bond lengths, angles, planarity, chirality)
- **Electrostatics / partial charges**: residue-template charges (AMBER, CHARMM), potential on a grid
- **mmCIF dictionary validation** against PDBx/mmCIF
- **Trajectory support** (DCD, XTC, TRR), with streaming and per-frame RMSD/lDDT
- **Symmetry-expanded RMSD/lDDT**
- **Domain detection**
- **ML/data pipelines**: featurization, Arrow/Parquet export, interop with Biotite/gemmi
- **Additional sources**: AlphaFold DB and PDB-REDO clients

## Community Requested

- [#8](https://github.com/HFooladi/pdbrust/issues/8) — Enable the RCSB feature in Linux Python wheels ✅ v0.7.1
- [PR #16](https://github.com/HFooladi/pdbrust/pull/16) — Fix a panic on REMARK lines with no content ✅ v0.7.1
- [#30](https://github.com/HFooladi/pdbrust/issues/30) — Unit cell and TER records ✅ on `main`, for v0.8.0
- [PR #31](https://github.com/HFooladi/pdbrust/pull/31) — Security updates of rustls and webpki ✅ on `main`
  (as [#72](https://github.com/HFooladi/pdbrust/pull/72)), for v0.8.0

---

## Contributing

If you'd like to work on any of these features, please:
1. Open an issue to discuss the approach
2. Reference this roadmap in your PR

Feedback and feature requests welcome at: https://github.com/HFooladi/pdbrust/issues
