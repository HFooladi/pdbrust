# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

PDBRust is a Rust library for parsing and analyzing Protein Data Bank (PDB) and mmCIF files. It provides comprehensive support for molecular structure data with robust error handling, structural analysis, quality assessment, and RCSB PDB integration.

### Core Architecture

- **Dual Format Support**: Supports both PDB (legacy text format) and mmCIF (modern dictionary format) with automatic format detection
- **Unified Data Model**: Both formats convert to a common `PdbStructure` representation
- **Feature-Gated Modules**: Optional functionality behind feature flags for minimal compile times
- **Performance**: measured against gemmi, pdbtbx, Biotite and Biopython in `validation/run_benchmark.py` (PDB: slower than gemmi, faster than the others; mmCIF: fastest)

### Module Structure

```
src/
├── core/           # Core data structures
│   ├── pdb.rs          # PdbStructure definition
│   ├── mmcif.rs        # mmCIF parsing
│   └── mmcif_converter.rs
├── parser/         # Format-specific parsers with auto-detection
│   ├── pdb/            # PDB format parser
│   ├── mmcif/          # mmCIF format parser
│   └── gzip.rs         # [feature: gzip] Gzip-compressed file support
├── records/        # Record types (Atom, Residue, Chain, Model, SSBond, etc.)
├── writer/         # PDB file output
├── error.rs        # Error handling with thiserror
├── guide.rs        # Comprehensive user guide (accessible via cargo doc)
├── filter/         # [feature: filter] Filtering and cleaning operations
├── descriptors/    # [feature: descriptors] Structural descriptors
├── quality/        # [feature: quality] Quality assessment
├── summary/        # [feature: summary] Unified structure summaries
├── rcsb/           # [feature: rcsb] RCSB PDB search and download
├── geometry/       # [feature: geometry] RMSD, LDDT, and structure superposition
├── dssp/           # [feature: dssp] Secondary structure assignment
├── ligand_quality/ # [feature: ligand-quality] PoseBusters-style pose validation
└── dockq/          # [feature: dockq] DockQ v2 interface quality assessment

pdbrust-python/     # Python bindings (PyO3)
├── Cargo.toml          # Rust dependencies for Python bindings
├── pyproject.toml      # Python package configuration (maturin)
├── src/
│   ├── lib.rs          # PyO3 module entry point
│   ├── structure.rs    # PyPdbStructure wrapper
│   ├── atom.rs         # PyAtom wrapper
│   ├── records.rs      # PySSBond, PySeqRes, etc.
│   ├── parsing.rs      # Parsing functions
│   ├── error.rs        # Python exception mapping
│   ├── descriptors.rs  # StructureDescriptors bindings
│   ├── quality.rs      # QualityReport bindings
│   ├── summary.rs      # StructureSummary bindings
│   ├── rcsb.rs         # RCSB search/download bindings
│   ├── geometry.rs     # RMSD/alignment bindings
│   ├── dssp.rs         # Secondary structure bindings
│   ├── ligand_quality.rs # Ligand pose quality bindings
│   └── numpy_support.rs # Numpy array integration
└── python/pdbrust/
    ├── __init__.py     # Python exports
    └── py.typed        # PEP 561 type hint marker

docs/
└── GETTING_STARTED.md  # Quick start guide for new users

examples/
├── pdb_files/          # Sample PDB files for testing
├── analysis_workflow.rs
├── filtering_demo.rs
├── rcsb_workflow.rs
├── batch_processing.rs
├── full_pdb_benchmark.rs  # Full PDB archive benchmark
└── ...                 # Additional examples

.github/workflows/
├── rust.yml            # Rust CI/CD
└── python-publish.yml  # Python wheel building and PyPI publishing

validation/             # Comparisons with reference tools; results in validation/results/
```

### Feature Flags

| Feature | Description | Dependencies |
|---------|-------------|--------------|
| `filter` | Filtering, extraction, and cleaning operations | - |
| `descriptors` | Structural descriptors (Rg, composition, geometry) | - |
| `quality` | Quality assessment and reports | - |
| `summary` | Unified summaries combining quality + descriptors | `descriptors`, `quality` |
| `rcsb` | RCSB PDB search API and file download | `reqwest`, `serde`, `serde_json` |
| `rcsb-async` | Async/concurrent bulk downloads with rate limiting | `rcsb`, `tokio`, `futures` |
| `gzip` | Parse gzip-compressed files (.ent.gz, .pdb.gz) | `flate2` |
| `parallel` | Read many files on several threads (`pdbrust::parallel`) | `rayon` |
| `geometry` | RMSD, LDDT, and geometric analysis with nalgebra | `nalgebra` |
| `dssp` | DSSP-like secondary structure assignment | - |
| `ligand-quality` | PoseBusters-style ligand pose validation | - |
| `dockq` | DockQ v2 interface quality for protein-protein complexes | `geometry` |
| `analysis` | All analysis features | `filter`, `descriptors`, `quality`, `summary`, `dssp`, `ligand-quality`, `dockq` |
| `full` | Everything | `parallel`, `geometry`, `analysis`, `rcsb`, `rcsb-async`, `gzip` |

## Development Commands

### Building and Testing
```bash
# Build the project
cargo build

# Run all tests
cargo test

# Run tests with all features
cargo test --all-features

# Run tests for a specific feature
cargo test --features filter
cargo test --features rcsb

# Run network tests (RCSB download/search)
cargo test --features rcsb -- --ignored

# Run benchmarks
cargo bench
```

### Code Quality
```bash
# Format code
cargo fmt

# Run clippy lints (CI uses -D warnings flag)
cargo clippy --all-targets --all-features -- -D warnings

# Check documentation
cargo doc --no-deps --all-features

# Security audit
cargo audit
```

### GitHub Actions / CI

```bash
# List recent workflow runs
gh run list --limit 5

# Watch a specific run (with exit status)
gh run watch <run_id> --exit-status

# View logs for failed jobs
gh run view <run_id> --log-failed

# Rerun failed jobs
gh run rerun <run_id> --failed
```

### Benchmarking
```bash
# Parsing speed against gemmi, pdbtbx, Biotite and Biopython (see validation/README.md)
(cd validation/tools/bench_parse && cargo build --release)
validation/.venv/bin/python validation/run_benchmark.py --label <label>

# Criterion benchmarks of pdbrust alone
cargo bench
```

## Git Workflow (Gitflow)

This project follows Gitflow branching strategy to protect the main branch.

### Branch Structure
- `main` - Production-ready code only. Protected branch.
- `develop` - Integration branch for features (optional)
- `feature/*` - Feature branches for new development

### Workflow for New Features

When starting work on a new feature from the roadmap or a GitHub issue:

1. **Create feature branch from main:**
   ```bash
   git checkout main
   git pull origin main
   # Use descriptive branch name, optionally reference issue number
   git checkout -b feature/feature-name
   # Or with issue reference: git checkout -b feature/123-feature-name
   ```

2. **Develop and commit on feature branch:**
   ```bash
   # Make changes
   git add <files>
   git commit -m "feat: description"
   ```

3. **Run tests locally (optional but recommended):**
   ```bash
   cargo test --all-features
   cargo clippy --all-targets --all-features -- -D warnings
   cargo fmt --check
   ```

4. **Push feature branch and create Pull Request:**
   ```bash
   git push -u origin feature/feature-name
   # Create PR (use "Closes #123" in body to auto-close linked issue)
   gh pr create --title "feat: description" --body "Description of changes

   Closes #123"
   ```

5. **Merge PR after CI passes:**
   - Wait for GitHub Actions CI to complete
   - Review the changes in the PR
   - Merge via GitHub UI or CLI:
   ```bash
   gh pr merge --squash --delete-branch
   ```

6. **Update local main branch:**
   ```bash
   git checkout main
   git pull origin main
   ```

### Branch Naming Convention
- `feature/alphafold-plddt` - New features
- `feature/42-alphafold-plddt` - New feature linked to issue #42
- `fix/parsing-bug` - Bug fixes
- `fix/15-mmcif-parsing` - Bug fix linked to issue #15
- `refactor/dssp-cleanup` - Code refactoring
- `docs/api-examples` - Documentation updates

### Commit Message Convention
- `feat:` - New feature
- `fix:` - Bug fix
- `docs:` - Documentation
- `refactor:` - Code refactoring
- `test:` - Test additions/changes
- `chore:` - Maintenance tasks

## Testing Strategy

- **Unit tests**: In individual modules (`#[cfg(test)]` blocks)
- **Integration tests**: In `tests/` directory, one file per feature module
- **Property-based tests**: Using `proptest` for robust validation
- **Benchmark tests**: Using `criterion` for performance tracking
- **Network tests**: Marked with `#[ignore]` for RCSB API tests

Test files:
- `tests/filter_tests.rs` - 18 tests
- `tests/selection_tests.rs` - 30 tests (selection language)
- `tests/descriptors_tests.rs` - 17 tests
- `tests/quality_tests.rs` - 18 tests
- `tests/summary_tests.rs` - 18 tests
- `tests/rcsb_tests.rs` - 28 tests (11 network tests ignored by default)
- `tests/rcsb_async_tests.rs` - 24 tests (12 unit tests + 12 network tests ignored)
- `tests/dssp_tests.rs` - 34 tests (secondary structure assignment)
- `tests/interaction_tests.rs` - 26 tests (protein-ligand interactions)
- `tests/ligand_quality_tests.rs` - 21 tests (PoseBusters-style pose validation)
- `tests/dockq_tests.rs` - 21 tests (DockQ v2 interface quality assessment)

## Key Data Structures

### Core Types
- `PdbStructure`: Main structure containing all parsed data
- `Atom`: Individual atom records with coordinates and metadata
- `Residue`: Amino acid/nucleotide residue information
- `Chain`: Protein/nucleic acid chain organization
- `Model`: Multi-model structures (NMR ensembles)
- `SSBond`: Disulfide bond connectivity

### Feature-Specific Types
- `SelectionError` (filter): Selection language parsing errors
- `QualityReport` (quality): Structure quality assessment
- `StructureDescriptors` (descriptors): Computed structural metrics
- `ResidueBFactor` (descriptors): Per-residue B-factor statistics (mean, min, max)
- `StructureSummary` (summary): Combined quality + descriptors
- `SearchQuery` (rcsb): RCSB search query builder
- `FileFormat` (rcsb): PDB/CIF format selection
- `AsyncDownloadOptions` (rcsb-async): Concurrency and rate limiting configuration
- `AlignmentResult` (geometry): RMSD and transformation from alignment
- `PerResidueRmsd` (geometry): Per-residue RMSD for flexibility analysis
- `AtomSelection` (geometry): Atom selection for RMSD/alignment/LDDT
- `LddtResult` (geometry): LDDT score and per-threshold statistics
- `LddtOptions` (geometry): LDDT configuration (inclusion radius, thresholds)
- `PerResidueLddt` (geometry): Per-residue LDDT for quality analysis
- `SecondaryStructure` (dssp): 9-state SS classification (H, G, I, P, E, B, T, S, C)
- `ResidueSSAssignment` (dssp): Per-residue secondary structure assignment
- `SecondaryStructureAssignment` (dssp): Complete SS assignment with statistics
- `LigandInteractionProfile` (descriptors): Per-ligand hydrogen bonds, salt bridges, hydrophobic contacts, pi-stacking, cation-pi
- `LigandPoseReport` (ligand-quality): PoseBusters-style ligand pose validation report
- `AtomClash` (ligand-quality): Steric clash between protein and ligand atoms
- `DockQResult` (dockq): Overall DockQ result with per-interface scores
- `InterfaceResult` (dockq): Per-interface fnat, iRMSD, LRMSD, DockQ score
- `DockQOptions` (dockq): Configuration for DockQ calculation
- `DockQQuality` (dockq): Quality classification (Incorrect/Acceptable/Medium/High)
- `ChainMappingStrategy` (dockq): Auto or explicit chain correspondence

## Common Patterns

### Parsing
```rust
// Auto-detect format
let structure = parse_structure_file("file.pdb")?;

// Explicit format
let structure = parse_pdb_file("file.pdb")?;
let structure = parse_mmcif_file("file.cif")?;

// From string
let structure = parse_pdb_string(content)?;

// Gzip-compressed files (feature: gzip)
let structure = parse_gzip_pdb_file("pdb1ubq.ent.gz")?;
let structure = parse_gzip_structure_file("structure.pdb.gz")?;  // Auto-detect
```

### Filtering (feature: filter)
```rust
// Fluent API with method chaining
let cleaned = structure
    .remove_ligands()
    .keep_only_chain("A")
    .keep_only_ca();

// In-place modifications
structure.normalize_chain_ids();
structure.reindex_residues();
structure.center_structure();
```

### Selection Language (feature: filter)
```rust
// PyMOL/VMD-style selection language
let selected = structure.select("chain A and name CA")?;
let backbone = structure.select("backbone and not hydrogen")?;
let residues = structure.select("resid 1:100 and protein")?;
let complex = structure.select("(chain A or chain B) and bfactor < 30.0")?;

// Validate without executing
PdbStructure::validate_selection("chain A and name CA")?;
```

**Selection syntax:**
- Basic: `chain A`, `name CA`, `resname ALA`, `resid 50`, `resid 1:100`, `element C`
- Keywords: `backbone`, `protein`, `nucleic`, `water`, `hetero`, `hydrogen`, `all`
- Numeric: `bfactor < 30.0`, `occupancy >= 0.5`
- Boolean: `and`, `or`, `not`, `()`

### Descriptors (feature: descriptors)
```rust
let rg = structure.radius_of_gyration();
let max_dist = structure.max_ca_distance();
let composition = structure.aa_composition();
let descriptors = structure.structure_descriptors(); // All at once

// B-factor analysis
let mean_b = structure.b_factor_mean();
let profile = structure.b_factor_profile();
let flexible = structure.flexible_residues(50.0);  // B > 50 Å²
let normalized = structure.normalize_b_factors();
```

### Quality (feature: quality)
```rust
let report = structure.quality_report();
if report.is_analysis_ready() {
    // Single model, no altlocs, full atoms
}
```

### RCSB (feature: rcsb)
```rust
// Search
let query = SearchQuery::new()
    .with_text("kinase")
    .with_resolution_max(2.0);
let results = rcsb_search(&query, 10)?;

// Download
let structure = download_structure("1UBQ", FileFormat::Pdb)?;
```

### Async Downloads (feature: rcsb-async)
```rust
use pdbrust::rcsb::{download_multiple_async, AsyncDownloadOptions, FileFormat};

// Download multiple structures concurrently
let pdb_ids = vec!["1UBQ", "8HM2", "4INS"];
let results = download_multiple_async(&pdb_ids, FileFormat::Pdb, None).await;

// With custom options
let options = AsyncDownloadOptions::default()
    .with_max_concurrent(10)
    .with_rate_limit_ms(50);
let results = download_multiple_async(&pdb_ids, FileFormat::Cif, Some(options)).await;

// Preset options
let conservative = AsyncDownloadOptions::conservative(); // 2 concurrent, 500ms delay
let fast = AsyncDownloadOptions::fast();                 // 20 concurrent, 25ms delay

// Handle results
for (pdb_id, result) in results {
    match result {
        Ok(structure) => println!("{}: {} atoms", pdb_id, structure.atoms.len()),
        Err(e) => eprintln!("{}: {}", pdb_id, e),
    }
}
```

### Geometry (feature: geometry)
```rust
use pdbrust::geometry::{AtomSelection, LddtOptions};

// RMSD calculation (without alignment)
let rmsd = structure1.rmsd_to(&structure2)?;  // CA atoms by default

// RMSD with different atom selection
let rmsd = structure1.rmsd_to_with_selection(&structure2, AtomSelection::Backbone)?;

// Structure alignment (Kabsch algorithm)
let (aligned, result) = mobile.align_to(&target)?;
println!("RMSD: {:.4} Angstroms ({} atoms)", result.rmsd, result.num_atoms);

// Per-residue RMSD for flexibility analysis
let per_res = mobile.per_residue_rmsd_to(&target)?;
for r in &per_res {
    if r.rmsd > 2.0 {
        println!("Flexible: {}{} {}", r.residue_id.0, r.residue_id.1, r.rmsd);
    }
}

// LDDT calculation (superposition-free, used in AlphaFold/CASP)
let result = model.lddt_to(&reference)?;
println!("LDDT: {:.4}", result.score);  // 0.0 (poor) to 1.0 (perfect)

// LDDT with custom options
let options = LddtOptions::default()
    .with_inclusion_radius(10.0)
    .with_thresholds(vec![0.5, 1.0, 2.0, 4.0]);
let result = model.lddt_to_with_options(&reference, AtomSelection::Backbone, options)?;

// Per-residue LDDT for quality analysis
let per_res = model.per_residue_lddt_to(&reference)?;
for r in per_res.iter().filter(|r| r.score < 0.7) {
    println!("Low LDDT: {}{} = {:.2}", r.residue_id.0, r.residue_id.1, r.score);
}
```

**LDDT vs RMSD:**
- **LDDT** is superposition-free (invariant to rotation/translation)
- **RMSD** requires alignment for meaningful comparison
- LDDT focuses on local distance preservation (default 15Å radius)
- LDDT uses 4 thresholds: 0.5Å, 1.0Å, 2.0Å, 4.0Å
- LDDT is used in AlphaFold (pLDDT) and CASP evaluations

### Secondary Structure (feature: dssp)
```rust
// Compute DSSP-like secondary structure assignment
let ss = structure.assign_secondary_structure();

// Get summary statistics
println!("Helix: {:.1}%", ss.helix_fraction * 100.0);
println!("Sheet: {:.1}%", ss.sheet_fraction * 100.0);
println!("Coil:  {:.1}%", ss.coil_fraction * 100.0);

// Get as compact string (e.g., "HHHHEEEECCCC")
let ss_string = structure.secondary_structure_string();

// Get composition tuple (helix, sheet, coil)
let (helix, sheet, coil) = structure.secondary_structure_composition();

// Iterate over per-residue assignments
for res in &ss.residue_assignments {
    println!("{}{}: {} ({})",
        res.chain_id, res.residue_seq, res.residue_name, res.ss.code());
}
```

**Secondary Structure Codes (DSSP 4):**
- `H`: α-helix (i → i+4 H-bond pattern)
- `G`: 3₁₀-helix (i → i+3 H-bond pattern)
- `I`: π-helix (i → i+5 H-bond pattern)
- `P`: κ-helix/PPII (polyproline II, dihedral-based)
- `E`: Extended strand (β-sheet)
- `B`: Isolated β-bridge
- `T`: Hydrogen-bonded turn
- `S`: Bend (high backbone curvature)
- `C`: Coil (none of the above)

### Protein-Ligand Interactions (feature: descriptors)
```rust
// First ligand with this residue name; None if there is none
if let Some(profile) = structure.ligand_interactions("MK1") {
    for hb in &profile.hydrogen_bonds { /* protein_atom, ligand_atom, distance, angle, is_protein_donor */ }
    for sb in &profile.salt_bridges { /* protein_atoms, ligand_atoms, distance (charge centres) */ }
    for hc in &profile.hydrophobic_contacts { /* protein_atom, ligand_atom, distance */ }
    for ps in &profile.pi_stackings { /* kind (Parallel | TShaped), distance, angle, offset */ }
    for pc in &profile.pi_cations { /* protein_is_charged, charged_atoms, ring_atoms */ }
}
let one = structure.ligand_interactions_at("B", 902, None); // one copy, by position
let all = structure.all_ligand_interactions();              // one profile per ligand residue
let site = structure.binding_site("MK1", 5.0);              // residues within 5 Å
```

- Criteria are PLIP's (H-bond 4.1 Å and >100° at the hydrogen, salt bridge 5.5 Å between charge centres, hydrophobic 4.0 Å, pi-stacking 5.5 Å, cation-pi 6.0 Å). Details and limits: rustdoc of `pdbrust::descriptors::interactions`.
- Amino acids are typed from tables; ligands from elements and geometry (no CONECT, no hydrogens from the file, no protonation-state prediction).
- Not reported: water bridges, halogen bonds, metal coordination.
- Compared with PLIP in `validation/run_plip.py`; accepted differences in `validation/known_differences.md`.

### Ligand Pose Quality (feature: ligand-quality)
```rust
use pdbrust::PdbStructure;

// Check quality of a specific ligand pose
if let Some(report) = structure.ligand_pose_quality("LIG") {
    println!("Ligand: {} ({}{})",
             report.ligand_name, report.ligand_chain_id, report.ligand_residue_seq);

    // Steric clash detection
    println!("Clashes: {}", report.num_clashes);
    if report.has_protein_clash {
        println!("WARNING: {} clashes detected", report.num_clashes);
        for clash in &report.clashes {
            println!("  {:.2}Å < expected {:.2}Å",
                     clash.distance, clash.expected_min_distance);
        }
    }

    // Volume overlap check (PoseBusters threshold: <7.5%)
    println!("Volume overlap: {:.1}%", report.protein_volume_overlap_pct);

    // Overall verdict
    if report.is_geometry_valid {
        println!("Pose passes geometry checks");
    }
}

// Check all ligands at once
let reports = structure.all_ligand_pose_quality();
for report in &reports {
    let status = if report.is_geometry_valid { "PASS" } else { "FAIL" };
    println!("{}: {}", report.ligand_name, status);
}

// Get list of ligands (excluding water)
let ligands = structure.get_ligand_names();
println!("Found {} ligands: {:?}", ligands.len(), ligands);
```

**PoseBusters-style checks:**
- **Distance check**: Detects atom pairs closer than 0.75 × sum of van der Waals radii
- **Volume overlap**: Calculates percentage of ligand volume overlapping with protein (<7.5% threshold)
- **Cofactor clashes**: Checks for clashes with other HETATM atoms (van der Waals radii for organic cofactors, covalent radii for metal ions and other inorganic cofactors)
- Hydrogens are left out; radii are those of RDKit. Compared with PoseBusters in `validation/run_posebusters.py`

**VdW radii functions:**
```rust
use pdbrust::ligand_quality::{vdw_radius, covalent_radius};

let r_carbon = vdw_radius("C");    // 1.70 Å
let r_oxygen = vdw_radius("O");    // 1.55 Å
let r_cov = covalent_radius("FE"); // 1.32 Å
```

### DockQ Interface Quality (feature: dockq)
```rust
use pdbrust::PdbStructure;
use pdbrust::dockq::{DockQOptions, ChainMappingStrategy};

// Compute DockQ with automatic chain mapping
let result = model.dockq_to(&native)?;
println!("DockQ: {:.4} ({} interfaces)", result.total_dockq, result.num_interfaces);

for iface in &result.interfaces {
    println!("Interface {}-{}: DockQ={:.3} fnat={:.3} iRMSD={:.2} LRMSD={:.2} ({})",
        iface.native_chains.0, iface.native_chains.1,
        iface.dockq, iface.fnat, iface.irmsd, iface.lrmsd, iface.quality);
}

// With explicit chain mapping
let options = DockQOptions {
    chain_mapping: ChainMappingStrategy::Explicit(vec![
        ("A".to_string(), "A".to_string()),
        ("B".to_string(), "B".to_string()),
    ]),
    ..Default::default()
};
let result = model.dockq_to_with_options(&native, options)?;
```

**DockQ score components:**
- **fnat**: Fraction of native contacts (heavy atoms within 5.0 A)
- **iRMSD**: Interface RMSD (backbone atoms at interface, within 10.0 A)
- **LRMSD**: Ligand RMSD (smaller chain RMSD after receptor alignment)
- **DockQ** = (fnat + 1/(1+(iRMSD/1.5)^2) + 1/(1+(LRMSD/8.5)^2)) / 3

**Quality classification:**
- Incorrect: DockQ < 0.23
- Acceptable: 0.23 <= DockQ < 0.49
- Medium: 0.49 <= DockQ < 0.80
- High: DockQ >= 0.80

## Examples

The `examples/` directory contains runnable examples demonstrating common workflows:

| Example | Features Required | Description |
|---------|-------------------|-------------|
| `analysis_workflow.rs` | filter, descriptors, quality, summary | Complete pipeline: load → clean → analyze → export |
| `filtering_demo.rs` | filter | Fluent filtering API, method chaining, in-place modifications |
| `selection_demo.rs` | filter | PyMOL/VMD-style selection language: chain A and name CA |
| `geometry_demo.rs` | geometry | RMSD calculation, Kabsch alignment, per-residue RMSD |
| `lddt_demo.rs` | geometry | LDDT calculation (superposition-free), per-residue LDDT |
| `ligand_quality_demo.rs` | ligand-quality | PoseBusters-style ligand pose validation |
| `dockq_demo.rs` | dockq | DockQ v2 interface quality assessment |
| `rcsb_workflow.rs` | rcsb, descriptors | RCSB search queries, download, analyze (requires network) |
| `async_download_demo.rs` | rcsb-async, descriptors | Concurrent bulk downloads with rate limiting |
| `batch_processing.rs` | descriptors, summary | Process multiple files, compute summaries, export CSV |
| `full_pdb_benchmark.rs` | gzip, parallel, descriptors, quality, summary | Full PDB archive benchmark (230K structures) |
| `read_pdb.rs` | (none) | Basic PDB file reading and structure inspection |
| `write_pdb.rs` | (none) | Creating and writing PDB files |
| `basic_usage.rs` | (none) | Creating structures programmatically |
| `atom_interactive.rs` | (none) | Atom operations, distances, angles |
| `rust_benchmark.rs` | filter, descriptors | Performance benchmarking |

### Python Examples

The `pdbrust-python/examples/` directory contains Python examples:

| Example | Description |
|---------|-------------|
| `basic_usage.py` | Parsing, accessing atoms/residues, basic filtering |
| `writing_files.py` | Write PDB/mmCIF files, round-trip demonstration |
| `geometry_rmsd.py` | RMSD calculation, structure alignment, per-residue RMSD |
| `lddt_demo.py` | LDDT calculation (superposition-free), per-residue LDDT analysis |
| `numpy_integration.py` | Coordinate arrays, distance matrices, contact maps |
| `rcsb_search.py` | RCSB search queries and structure downloads |
| `selection_language.py` | PyMOL/VMD-style selection language with boolean operators |
| `secondary_structure.py` | DSSP secondary structure assignment and analysis |
| `b_factor_analysis.py` | B-factor statistics, flexible/rigid residues, normalization |
| `alphafold_analysis.py` | AlphaFold pLDDT confidence scores, disordered regions |
| `ramachandran_analysis.py` | Phi/Psi dihedrals, Ramachandran validation, H-bond network |
| `ligand_interactions.py` | Protein-ligand binding sites, H-bonds, salt bridges, pi interactions |
| `quality_and_summary.py` | Quality reports, structure summaries, CSV export |
| `batch_processing.py` | Process multiple files, quality filtering, dataset statistics |
| `advanced_filtering.py` | Method chaining, normalization, centering, translation |
| `dockq_demo.py` | DockQ v2 interface quality assessment |

Run Python examples:
```bash
cd pdbrust-python/examples
python basic_usage.py
python geometry_rmsd.py
python numpy_integration.py
python selection_language.py
python secondary_structure.py
python b_factor_analysis.py
python alphafold_analysis.py
python ramachandran_analysis.py
python ligand_interactions.py
```

### Running Rust Examples
```bash
# Complete analysis workflow
cargo run --example analysis_workflow --features "filter,descriptors,quality,summary"

# Filtering operations
cargo run --example filtering_demo --features "filter"

# Geometry: RMSD and alignment
cargo run --example geometry_demo --features "geometry"

# DockQ interface quality
cargo run --example dockq_demo --features "dockq"

# RCSB search and download
cargo run --example rcsb_workflow --features "rcsb,descriptors"

# Async bulk downloads
cargo run --example async_download_demo --features "rcsb-async,descriptors"

# Batch processing
cargo run --example batch_processing --features "descriptors,summary"

# Full PDB archive benchmark
cargo run --release --example full_pdb_benchmark \
    --features "gzip,parallel,descriptors,quality,summary" \
    -- /path/to/pdb/archive --output-dir ./benchmark_results

# Basic file reading
cargo run --example read_pdb -- examples/pdb_files/1UBQ.pdb
```

## File Structure Notes

- Test PDB files: `examples/pdb_files/`
- Examples: `examples/`
- Documentation: `docs/GETTING_STARTED.md`
- Benchmarks: `benchmarks/`
- MSRV: 1.85.0
- CI: Ubuntu, Windows, macOS + stable, MSRV

## Performance Notes

Reading one file on one core (`validation/run_benchmark.py`, results in `validation/results/<label>/benchmark_parse_summary.md`):
- PDB format: gemmi is 1.1-1.3x faster than pdbrust; pdbrust is 4-5x faster than pdbtbx, 10-13x faster than Biotite, 17-24x faster than Biopython (`results/perf-pdb-reader`)
- mmCIF: pdbrust is 1.5-1.9x faster than gemmi, 2-3x faster than pdbtbx, 6-11x faster than Biotite, 20-35x faster than Biopython
- The PDB reader trims fields and parses plain decimal numbers with its own short paths (`utils::trim`, `utils::parse_trimmed_float`), which must give exactly what `str::trim` and `str::parse` give; property tests in `utils.rs` check that
- A CIF table (`core::mmcif::Category`) keeps its values in one text buffer with value offsets, not one `String` per value; that is where the mmCIF speed comes from. Reach values through `rows()`, `row()`, `value()`, `get_column()`

Analyses, from files to result on one core (`validation/run_benchmark_analysis.py`, `results/perf-cell-grid-lookup`):
- DSSP: 0.67 ms (1CRN), 6.9 ms (4HHB), 93 ms (1AON); the mkdssp command takes 1.1-2.1 s
- lDDT all atoms: 10-18x faster than OpenStructure's `lDDTScorer`; DockQ, one interface: 6-8x faster than DockQ v2
- DSSP hydrogen bonds, the bridge search, lDDT, the ligand pose checks and the DockQ contact searches find neighbours through `spatial::CellGrid` and `spatial::Region` (crate-internal); do not add loops over all pairs of residues or atoms. With few pairs, testing every pair is faster than building a grid: choose by the number of pairs and check small inputs too
- DockQ results differ in the last digits (below 1e-14) from run to run, because interface residues are collected from a hash set

Many gzip-compressed files (`validation/run_benchmark_many.py`, `results/perf-pdb-reader`):
- `.pdb.gz`: gemmi is 1.5-1.8x faster than pdbrust
- `.cif.gz`: pdbrust is 1.2x (1 core) to 1.8x (64 cores) faster than gemmi
- `pdbrust::parallel` on 64 cores: 23x (PDB) and 26x (mmCIF) the one-core speed

Do not quote speed numbers that are not in `validation/results/`.

### Whole-archive comparison with gemmi

`validation/run_archive.py` reads every file of a local wwPDB archive copy with pdbrust and gemmi and compares
them atom by atom (`validation/results/archive-pdb-556ddf9/archive_summary.md`,
`validation/results/archive-mmcif-c46a326/archive_summary.md`):

| Metric | PDB format | mmCIF (`--format mmcif`) |
|--------|-------|-------|
| Files compared | 230,655 | 264,761 |
| Files pdbrust or gemmi could not read | 0 | 0 |
| Every atom and compared field equal | 230,655 (100%) | 264,761 (100%) |
| Atoms compared | 2,057,302,767 | 3,212,894,628 |
| Largest file | 2KU2 (1,290,100 atoms) | 36ZA (11,167,649 atoms) |

mmCIF files are read with author identifiers (the default) and compared with gemmi's author identifiers.

## Python Bindings

The Python package is published to PyPI as `pdbrust`. It uses PyO3 for Rust-Python bindings and Maturin for building.

### Python Development Commands

```bash
# Install maturin
pip install maturin

# Build and install in development mode
cd pdbrust-python
maturin develop --release

# Build wheel for distribution
maturin build --release

# Publish to PyPI (requires MATURIN_PYPI_TOKEN or ~/.pypirc)
maturin publish --no-sdist
```

### Python Package Features

All features are enabled by default in the Python package:
- Parsing: PDB, mmCIF, gzip-compressed files
- Filtering: remove_ligands, keep_only_chain, keep_only_ca, etc.
- Descriptors: radius_of_gyration, max_ca_distance, aa_composition, B-factor analysis
- B-factor: b_factor_mean, b_factor_profile, flexible_residues, normalize_b_factors
- Quality: quality_report, has_altlocs, has_multiple_models
- RCSB: download_structure, rcsb_search with SearchQuery
- Numpy: get_coords_array, get_ca_coords_array (returns numpy.ndarray)
- DSSP: assign_secondary_structure, secondary_structure_string, secondary_structure_composition

### Python API Pattern

```python
import pdbrust
import numpy as np

# Parse
structure = pdbrust.parse_pdb_file("protein.pdb")

# Filter (method chaining)
cleaned = structure.remove_ligands().keep_only_chain("A")

# Descriptors
rg = structure.radius_of_gyration()
desc = structure.structure_descriptors()

# Numpy arrays (efficient coordinate access)
coords = structure.get_coords_array()        # Shape: (N, 3)
ca_coords = structure.get_ca_coords_array()  # Shape: (CA, 3)

# RCSB
from pdbrust import download_structure, FileFormat, SearchQuery, rcsb_search
structure = download_structure("1UBQ", FileFormat.pdb())
results = rcsb_search(SearchQuery().with_text("kinase"), 10)

# Secondary structure (DSSP)
ss = structure.assign_secondary_structure()
print(f"Helix: {ss.helix_fraction*100:.1f}%")
print(f"Sheet: {ss.sheet_fraction*100:.1f}%")
ss_string = structure.secondary_structure_string()  # e.g., "HHHHEEEECCCC"

# B-factor analysis
mean_b = structure.b_factor_mean()
profile = structure.b_factor_profile()
flexible = structure.flexible_residues(50.0)
print(f"Mean B-factor: {mean_b:.2f} Å²")
print(f"Found {len(flexible)} flexible residues")
```

### CI/CD for Python

The `.github/workflows/python-publish.yml` workflow:
- Builds wheels for Linux (x86_64, aarch64), macOS (x86_64, aarch64), Windows (x64)
- Supports Python 3.10, 3.11, 3.12, 3.13, 3.14
- Automatically publishes to PyPI on version tags (v*)
- Uses PyPI trusted publishing (no token needed in CI)

### Releasing a New Version

**IMPORTANT:** Always update CHANGELOG.md before releasing!

1. **Update CHANGELOG.md** with new version entry:
   - Move items from `[Unreleased]` to new version section
   - Follow [Keep a Changelog](https://keepachangelog.com/) format
   - Include: Added, Changed, Fixed, etc. sections as needed

2. **Update version numbers** in all files:
   - `Cargo.toml` (main library)
   - `pdbrust-python/Cargo.toml`
   - `pdbrust-python/pyproject.toml`
   - `pdbrust-python/python/pdbrust/__init__.py` (`__version__`)
   - `README.md` (version in dependency examples)

3. **Commit all changes**:
   ```bash
   git add -A
   git commit -m "chore: release vX.Y.Z"
   ```

4. **Wait for CI to pass** on the commit

5. **Create and push tag**:
   ```bash
   git tag vX.Y.Z
   git push origin main vX.Y.Z
   ```

6. **Publish to crates.io** (after GitHub Actions wheel builds pass):
   ```bash
   cargo publish
   ```

7. **Verify releases**:
   - Check https://crates.io/crates/pdbrust
   - Check https://pypi.org/project/pdbrust/
   - GitHub Actions will auto-publish to PyPI on tag push

### Zenodo Integration

PDBRust uses Zenodo for DOI-based academic citations. Once enabled, each GitHub release automatically gets archived with a unique DOI.

**Initial Setup (one-time):**
1. Go to https://zenodo.org and log in with GitHub
2. Navigate to Settings > GitHub
3. Enable the repository (HFooladi/pdbrust)
4. Create a GitHub release - Zenodo will automatically archive it

**After First Zenodo Release:**
1. Get your DOI from https://zenodo.org/account/settings/github/
2. Update `README.md`: uncomment and update the Zenodo badge with your DOI
3. Update `README.md`: uncomment and update the BibTeX citation with your DOI
4. Update `CITATION.cff`: add the `doi:` field with your DOI
5. Commit these changes

**Files for Zenodo:**
- `CITATION.cff` - Machine-readable citation metadata (GitHub recognizes this)
- `.zenodo.json` - Zenodo-specific metadata (keywords, related identifiers, etc.)

**Version-Specific vs Concept DOI:**
- Each release gets a unique version DOI (e.g., `10.5281/zenodo.1234567`)
- There's also a "concept DOI" that always resolves to the latest version
- Use the concept DOI in documentation for always-current citations
