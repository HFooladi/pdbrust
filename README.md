<p align="center">
  <img src="https://raw.githubusercontent.com/HFooladi/pdbrust/main/assets/pdbrust_banner.png" alt="pdbrust: parsing and analysis of PDB and mmCIF protein structures, in Rust and Python" width="100%">
</p>

[![Crates.io](https://img.shields.io/crates/v/pdbrust.svg)](https://crates.io/crates/pdbrust)
[![PyPI](https://img.shields.io/pypi/v/pdbrust.svg)](https://pypi.org/project/pdbrust/)
[![Documentation](https://docs.rs/pdbrust/badge.svg)](https://docs.rs/pdbrust)
[![Rust CI/CD](https://github.com/hfooladi/pdbrust/actions/workflows/rust.yml/badge.svg)](https://github.com/hfooladi/pdbrust/actions/workflows/rust.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.18232203.svg)](https://doi.org/10.5281/zenodo.18232203)

# PDBRust

A fast Rust library for parsing and analyzing PDB and mmCIF protein structure files. Also available as a Python package.

## Installation

### Python

```bash
pip install pdbrust
```

### Rust

```toml
[dependencies]
pdbrust = "0.7"
```

With optional features:

```toml
[dependencies]
pdbrust = { version = "0.7", features = ["filter", "descriptors", "rcsb", "gzip"] }
```

### From Source

#### Rust

```bash
git clone https://github.com/HFooladi/pdbrust.git
cd pdbrust
cargo build --release --all-features
cargo test --all-features
```

#### Python

Requires Rust 1.85+ and [maturin](https://github.com/PyO3/maturin):

```bash
cd pdbrust-python
pip install maturin
maturin develop --release
```

See [pdbrust-python/README.md](pdbrust-python/README.md) for full development setup (virtual environments, uv, etc.).

## Quick Start

### Python

```python
import pdbrust

# Parse a PDB file
structure = pdbrust.parse_pdb_file("protein.pdb")
print(f"Atoms: {structure.num_atoms}")
print(f"Chains: {structure.get_chain_ids()}")

# Filter and analyze
cleaned = structure.remove_ligands().keep_only_chain("A")
rg = cleaned.radius_of_gyration()
print(f"Radius of gyration: {rg:.2f} Å")

# Get coordinates as numpy arrays (fast!)
import numpy as np
coords = structure.get_coords_array()      # Shape: (N, 3)
ca_coords = structure.get_ca_coords_array() # Shape: (CA, 3)

# Download from RCSB PDB
from pdbrust import download_structure, FileFormat
structure = download_structure("1UBQ", FileFormat.pdb())
```

### Rust

```rust
use pdbrust::{parse_pdb_file, PdbStructure};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let structure = parse_pdb_file("protein.pdb")?;

    println!("Atoms: {}", structure.atoms.len());
    println!("Chains: {:?}", structure.get_chain_ids());

    Ok(())
}
```

## Features

| Feature | Description |
|---------|-------------|
| `filter` | Filter atoms, extract chains, remove ligands, clean structures |
| `descriptors` | Radius of gyration, amino acid composition, geometric metrics |
| `quality` | Structure quality assessment (altlocs, missing residues, etc.) |
| `summary` | Combined quality + descriptors in one call |
| `geometry` | RMSD, LDDT (superposition-free), structure alignment (Kabsch) |
| `dssp` | DSSP 4-like secondary structure assignment (H, G, I, P, E, B, T, S, C) |
| `dockq` | DockQ v2 interface quality assessment for protein-protein complexes |
| `rcsb` | Search and download structures from RCSB PDB |
| `rcsb-async` | Async/concurrent bulk downloads with rate limiting |
| `gzip` | Parse gzip-compressed files (.ent.gz, .pdb.gz, .cif.gz) |
| `parallel` | Read many files on several threads (`pdbrust::parallel`, Rayon) |

## Examples

### Molecular Inventory

One-call breakdown of everything in a structure — chains, ligands, water, ions.

#### Rust

```rust
use pdbrust::parse_pdb_file;

let structure = parse_pdb_file("complex.pdb")?;
let inv = structure.molecular_inventory();

println!("Protein chains: {}", inv.num_protein_chains);
println!("Water molecules: {}", inv.num_water_molecules);
for lig in &inv.ligands {
    println!("Ligand: {} (chain {}, {} atoms)", lig.name, lig.chain_id, lig.num_atoms);
}
println!("{}", inv);  // Pretty-printed summary
```

#### Python

```python
import pdbrust

structure = pdbrust.parse_pdb_file("complex.pdb")
inv = structure.molecular_inventory()

print(f"Protein chains: {inv.num_protein_chains}")
print(f"Water molecules: {inv.num_water_molecules}")
for lig in inv.ligands:
    print(f"Ligand: {lig.name} (chain {lig.chain_id}, {lig.num_atoms} atoms)")
print(inv)  # Pretty-printed summary
```

### Filter and Clean Structures

Fluent API for extracting chains, removing ligands, and cleaning structures.

#### Rust

```rust
use pdbrust::parse_pdb_file;

let structure = parse_pdb_file("protein.pdb")?;

// Chain operations with fluent API
let chain_a = structure
    .remove_ligands()
    .keep_only_chain("A")
    .keep_only_ca();

// Extract CA coordinates
let ca_coords = structure.get_ca_coords(None);
```

#### Python

```python
import pdbrust

structure = pdbrust.parse_pdb_file("protein.pdb")

# Same fluent API in Python
chain_a = structure.remove_ligands().keep_only_chain("A").keep_only_ca()
print(f"CA atoms in chain A: {chain_a.num_atoms}")
```

### Selection Language (PyMOL/VMD-style)

Select atoms using familiar PyMOL/VMD syntax with boolean operators.

#### Rust

```rust
use pdbrust::parse_pdb_file;

let structure = parse_pdb_file("protein.pdb")?;

// Basic selections
let chain_a = structure.select("chain A")?;
let ca_atoms = structure.select("name CA")?;
let backbone = structure.select("backbone")?;

// Residue selections
let res_range = structure.select("resid 1:100")?;
let alanines = structure.select("resname ALA")?;

// Boolean operators
let chain_a_ca = structure.select("chain A and name CA")?;
let heavy_atoms = structure.select("protein and not hydrogen")?;
let complex = structure.select("(chain A or chain B) and backbone")?;

// Numeric comparisons
let low_bfactor = structure.select("bfactor < 30.0")?;
let high_occ = structure.select("occupancy >= 0.5")?;

// Validate without executing
pdbrust::PdbStructure::validate_selection("chain A and name CA")?;
```

#### Python

```python
import pdbrust

structure = pdbrust.parse_pdb_file("protein.pdb")

# Select atoms using familiar syntax
chain_a = structure.select("chain A")
ca_atoms = structure.select("name CA")
backbone = structure.select("backbone and not hydrogen")

# Complex selections
active_site = structure.select("resid 50:60 and chain A")
flexible = structure.select("chain A and bfactor > 40.0")
```

### Structural Descriptors

Radius of gyration, amino acid composition, and geometric metrics.

#### Rust

```rust
let structure = parse_pdb_file("protein.pdb")?;

let rg = structure.radius_of_gyration();
let max_dist = structure.max_ca_distance();
let composition = structure.aa_composition();

// Or get everything at once
let descriptors = structure.structure_descriptors();
```

#### Python

```python
import pdbrust

structure = pdbrust.parse_pdb_file("protein.pdb")

rg = structure.radius_of_gyration()
max_dist = structure.max_ca_distance()
composition = structure.aa_composition()
print(f"Rg: {rg:.2f} Å, Max CA dist: {max_dist:.2f} Å")

# Or get everything at once
desc = structure.structure_descriptors()
```

### B-factor Analysis

Per-residue B-factor statistics, flexible/rigid regions, normalization.

#### Rust

```rust
use pdbrust::parse_pdb_file;

let structure = parse_pdb_file("protein.pdb")?;

// B-factor statistics
let mean_b = structure.b_factor_mean();
let mean_b_ca = structure.b_factor_mean_ca();
let std_b = structure.b_factor_std();
println!("Mean B-factor: {:.2} Å²", mean_b);
println!("Std deviation: {:.2} Å²", std_b);

// Per-residue B-factor profile
let profile = structure.b_factor_profile();
for res in &profile {
    println!("{}{}: mean={:.2}, max={:.2}",
        res.chain_id, res.residue_seq, res.mean, res.max);
}

// Identify flexible/rigid regions
let flexible = structure.flexible_residues(50.0);  // B > 50 Å²
let rigid = structure.rigid_residues(15.0);        // B < 15 Å²

// Normalize for cross-structure comparison
let normalized = structure.normalize_b_factors();
```

#### Python

```python
import pdbrust

structure = pdbrust.parse_pdb_file("protein.pdb")

# B-factor statistics
print(f"Mean B-factor: {structure.b_factor_mean():.2f} Å²")
print(f"CA mean: {structure.b_factor_mean_ca():.2f} Å²")

# Per-residue profile
profile = structure.b_factor_profile()
for res in profile:
    print(f"{res.chain_id}{res.residue_seq}: {res.mean:.2f} Å²")

# Flexible regions
flexible = structure.flexible_residues(50.0)
print(f"Found {len(flexible)} flexible residues")
```

### Secondary Structure Assignment (DSSP)

DSSP-like secondary structure assignment with 9-state classification.

#### Rust

```rust
use pdbrust::parse_pdb_file;

let structure = parse_pdb_file("protein.pdb")?;

// Compute DSSP-like secondary structure
let ss = structure.assign_secondary_structure();
println!("Helix: {:.1}%", ss.helix_fraction * 100.0);
println!("Sheet: {:.1}%", ss.sheet_fraction * 100.0);
println!("Coil:  {:.1}%", ss.coil_fraction * 100.0);

// Get as compact string (e.g., "HHHHEEEECCCC")
let ss_string = structure.secondary_structure_string();

// Get composition tuple
let (helix, sheet, coil) = structure.secondary_structure_composition();
```

#### Python

```python
import pdbrust

structure = pdbrust.parse_pdb_file("protein.pdb")

# Get secondary structure assignment
ss = structure.assign_secondary_structure()
print(f"Helix: {ss.helix_fraction*100:.1f}%")
print(f"Sheet: {ss.sheet_fraction*100:.1f}%")

# Compact string representation
ss_string = structure.secondary_structure_string()
print(f"SS: {ss_string}")  # e.g., "CCCCHHHHHHHCCEEEEEECCC"

# Iterate over residue assignments
for res in ss:
    print(f"{res.chain_id}{res.residue_seq}: {res.ss.code()}")
```

### Geometry: RMSD, LDDT, and Alignment

RMSD calculation, Kabsch alignment, and LDDT (superposition-free, used in AlphaFold/CASP).

#### Rust

```rust
use pdbrust::{parse_pdb_file, geometry::{AtomSelection, LddtOptions}};

let model = parse_pdb_file("model.pdb")?;
let reference = parse_pdb_file("reference.pdb")?;

// Calculate RMSD (without alignment)
let rmsd = model.rmsd_to(&reference)?;
println!("RMSD: {:.3} Å", rmsd);

// Calculate LDDT (superposition-free, used in AlphaFold/CASP)
let lddt = model.lddt_to(&reference)?;
println!("LDDT: {:.4}", lddt.score);  // 0.0 (poor) to 1.0 (perfect)

// Align structures using Kabsch algorithm
let (aligned, result) = model.align_to(&reference)?;
println!("Alignment RMSD: {:.3} Å ({} atoms)", result.rmsd, result.num_atoms);

// Per-residue LDDT for quality analysis
let per_res = model.per_residue_lddt_to(&reference)?;
for r in per_res.iter().filter(|r| r.score < 0.7) {
    println!("Low LDDT: {}{} {:.2}", r.residue_id.0, r.residue_id.1, r.score);
}

// Different atom selections
let rmsd_bb = model.rmsd_to_with_selection(&reference, AtomSelection::Backbone)?;
let lddt_bb = model.lddt_to_with_options(&reference, AtomSelection::Backbone, LddtOptions::default())?;
```

#### Python

```python
import pdbrust
from pdbrust import AtomSelection

model = pdbrust.parse_pdb_file("model.pdb")
reference = pdbrust.parse_pdb_file("reference.pdb")

# RMSD (CA atoms by default)
rmsd = model.rmsd_to(reference)
print(f"RMSD: {rmsd:.3f} Å")

# LDDT (superposition-free)
lddt = model.lddt_to(reference)
print(f"LDDT: {lddt.score:.4f}")

# Kabsch alignment
aligned, result = model.align_to(reference)
print(f"Alignment RMSD: {result.rmsd:.3f} Å ({result.num_atoms} atoms)")

# Backbone RMSD
rmsd_bb = model.rmsd_to(reference, selection=AtomSelection.backbone())
```

### DockQ Interface Quality

DockQ v2 scoring for evaluating protein-protein docking quality.

#### Rust

```rust
use pdbrust::parse_pdb_file;

let model = parse_pdb_file("model_complex.pdb")?;
let native = parse_pdb_file("native_complex.pdb")?;

let result = model.dockq_to(&native)?;
println!("DockQ: {:.4} ({} interfaces)", result.total_dockq, result.num_interfaces);

for iface in &result.interfaces {
    println!("  {}-{}: DockQ={:.3} fnat={:.3} iRMSD={:.2} LRMSD={:.2} ({})",
        iface.native_chains.0, iface.native_chains.1,
        iface.dockq, iface.fnat, iface.irmsd, iface.lrmsd, iface.quality);
}
```

#### Python

```python
import pdbrust

model = pdbrust.parse_pdb_file("model_complex.pdb")
native = pdbrust.parse_pdb_file("native_complex.pdb")

result = model.dockq_to(native)
print(f"DockQ: {result.total_dockq:.4f} ({result.num_interfaces} interfaces)")

for iface in result.interfaces:
    print(f"  {iface.native_receptor_chain}-{iface.native_ligand_chain}: "
          f"DockQ={iface.dockq:.3f} fnat={iface.fnat:.3f}")
```

### Download from RCSB PDB

Search and download structures from the RCSB Protein Data Bank.

#### Rust

```rust
use pdbrust::rcsb::{download_structure, rcsb_search, SearchQuery, FileFormat};

// Download a structure
let structure = download_structure("1UBQ", FileFormat::Pdb)?;

// Search RCSB
let query = SearchQuery::new()
    .with_text("kinase")
    .with_organism("Homo sapiens")
    .with_resolution_max(2.0);

let results = rcsb_search(&query, 10)?;
```

#### Python

```python
from pdbrust import download_structure, FileFormat, SearchQuery, rcsb_search

# Download a structure
structure = download_structure("1UBQ", FileFormat.pdb())

# Search RCSB
query = SearchQuery().with_text("kinase").with_resolution_max(2.0)
results = rcsb_search(query, 10)
```

### Bulk Downloads with Async

Concurrent bulk downloads with rate limiting (Rust uses tokio, Python wraps it synchronously).

#### Rust

```rust
use pdbrust::rcsb::{download_multiple_async, AsyncDownloadOptions, FileFormat};

#[tokio::main]
async fn main() {
    let pdb_ids = vec!["1UBQ", "8HM2", "4INS", "1HHB", "2MBP"];

    // Download with default options (5 concurrent, 100ms rate limit)
    let results = download_multiple_async(&pdb_ids, FileFormat::Pdb, None).await;

    // Or with custom options
    let options = AsyncDownloadOptions::default()
        .with_max_concurrent(10)
        .with_rate_limit_ms(50);
    let results = download_multiple_async(&pdb_ids, FileFormat::Cif, Some(options)).await;

    for (pdb_id, result) in results {
        match result {
            Ok(structure) => println!("{}: {} atoms", pdb_id, structure.atoms.len()),
            Err(e) => eprintln!("{}: {}", pdb_id, e),
        }
    }
}
```

#### Python

```python
from pdbrust import download_multiple, AsyncDownloadOptions, FileFormat

# Download multiple structures concurrently
results = download_multiple(["1UBQ", "8HM2", "4INS"], FileFormat.pdb())

# With custom options
options = AsyncDownloadOptions(max_concurrent=10, rate_limit_ms=50)
results = download_multiple(pdb_ids, FileFormat.cif(), options)

for r in results:
    if r.success:
        print(f"{r.pdb_id}: {len(r.get_structure().atoms)} atoms")
    else:
        print(f"{r.pdb_id}: {r.error}")
```

### Parse Gzip-Compressed Files

Parse `.pdb.gz` / `.ent.gz` / `.cif.gz` files directly without manual decompression.

#### Rust

```rust
use pdbrust::parse_gzip_pdb_file;

// Parse gzip-compressed PDB files from the PDB archive
let structure = parse_gzip_pdb_file("pdb1ubq.ent.gz")?;
println!("Atoms: {}", structure.atoms.len());
```

#### Python

```python
from pdbrust import parse_gzip_pdb_file

structure = parse_gzip_pdb_file("pdb1ubq.ent.gz")
print(f"Atoms: {structure.num_atoms}")
```

## Example Files

See the [examples/](examples/) directory for complete Rust examples and [pdbrust-python/examples/](pdbrust-python/examples/) for Python examples.

| Workflow | Rust Example | Python Example |
|----------|-------------|----------------|
| Parsing and structure access | [read_pdb.rs](examples/read_pdb.rs) | [basic_usage.py](pdbrust-python/examples/basic_usage.py) |
| Filtering and cleaning | [filtering_demo.rs](examples/filtering_demo.rs) | [advanced_filtering.py](pdbrust-python/examples/advanced_filtering.py) |
| Selection language | [selection_demo.rs](examples/selection_demo.rs) | [selection_language.py](pdbrust-python/examples/selection_language.py) |
| B-factor analysis | [b_factor_demo.rs](examples/b_factor_demo.rs) | [b_factor_analysis.py](pdbrust-python/examples/b_factor_analysis.py) |
| Secondary structure (DSSP) | [secondary_structure_demo.rs](examples/secondary_structure_demo.rs) | [secondary_structure.py](pdbrust-python/examples/secondary_structure.py) |
| RMSD and alignment | [geometry_demo.rs](examples/geometry_demo.rs) | [geometry_rmsd.py](pdbrust-python/examples/geometry_rmsd.py) |
| LDDT (superposition-free) | [lddt_demo.rs](examples/lddt_demo.rs) | [lddt_demo.py](pdbrust-python/examples/lddt_demo.py) |
| DockQ interface quality | [dockq_demo.rs](examples/dockq_demo.rs) | [dockq_demo.py](pdbrust-python/examples/dockq_demo.py) |
| RCSB search and download | [rcsb_workflow.rs](examples/rcsb_workflow.rs) | [rcsb_search.py](pdbrust-python/examples/rcsb_search.py) |
| Async bulk downloads | [async_download_demo.rs](examples/async_download_demo.rs) | — |
| Numpy arrays and contact maps | — | [numpy_integration.py](pdbrust-python/examples/numpy_integration.py) |
| Quality reports and summaries | [analysis_workflow.rs](examples/analysis_workflow.rs) | [quality_and_summary.py](pdbrust-python/examples/quality_and_summary.py) |
| Batch processing | [batch_processing.rs](examples/batch_processing.rs) | [batch_processing.py](pdbrust-python/examples/batch_processing.py) |

For a complete getting started guide, see [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md).

## Performance

Time to read one uncompressed file on one CPU core (median, milliseconds; AMD EPYC 7713). Lower is faster.

| Library | PDB, 4HHB (4,779 atoms) | PDB, 1AON (58,870 atoms) | mmCIF, 4HHB | mmCIF, 1AON | mmCIF, 4V6X (237,685 atoms) |
|---|---|---|---|---|---|
| **pdbrust** (Rust or Python) | 1.70 | 19.6 | 5.77 | 47.7 | 213 |
| gemmi 0.7.5 (C++, from Python) | 1.37 | 15.1 | 11.0 | 73.7 | 329 |
| pdbtbx 0.12.0 (Rust) | 8.29 | 95.1 | 15.1 | 139 | 656 |
| Biotite 1.6.0 | 21.0 | 245 | 36.7 | 476 | 2295 |
| Biopython 1.89 | 32.5 | 476 | 154 | 1550 | 7365 |

For PDB files gemmi is the fastest: pdbrust takes about 1.1 to 1.3 times as long, and is 4 to 5 times faster than
pdbtbx, 10 to 13 times faster than Biotite and 17 to 24 times faster than Biopython. For mmCIF files pdbrust is the
fastest: 1.5 to 1.9 times faster than gemmi, 2 to 3 times faster than pdbtbx, 6 to 11 times faster than Biotite and 20
to 35 times faster than Biopython. The Python package is as fast as the Rust library.

Method, every repetition and the memory use are in [`validation/results/perf-pdb-reader/benchmark_parse_summary.md`](validation/results/perf-pdb-reader/benchmark_parse_summary.md), written by `validation/run_benchmark.py`.

### Analyses

Time from files on disk to the result, as a function call in a running Python process on one core (median,
milliseconds). mkdssp is a program, so its time is that of the whole command.

| Analysis | Input | pdbrust | Reference tool |
|---|---|---|---|
| Secondary structure | 1CRN (46 residues) | 0.674 | mkdssp 4.6.1: 1146 |
| Secondary structure | 4HHB (574 residues) | 6.92 | mkdssp 4.6.1: 1255 |
| Secondary structure | 1AON (8,015 residues) | 92.7 | mkdssp 4.6.1: 2058 |
| lDDT, all atoms | 1CRN | 1.3 | OpenStructure 2.12.0: 19.8 |
| lDDT, all atoms | 4HHB | 41.3 | OpenStructure 2.12.0: 432 |
| lDDT, all atoms | 1AON | 617 | OpenStructure 2.12.0: 10814 |
| DockQ, one interface | two chains of 4HHB | 4.73 | DockQ 2.1.3: 30.1 |
| DockQ, one interface | two chains of 1AON | 17.6 | DockQ 2.1.3: 136 |

The tools do not do exactly the same work: mkdssp also computes solvent accessibility and writes an annotated file,
and its time includes starting the program. The lDDT and DockQ models are synthetic (noise added to the entry, or a
chain moved as a rigid body), and both tools return the same scores on them. Details and the times of whole commands:
[`validation/results/perf-cell-grid-lookup/benchmark_analysis_summary.md`](validation/results/perf-cell-grid-lookup/benchmark_analysis_summary.md),
written by `validation/run_benchmark_analysis.py`.

### Many compressed files, one and several cores

Time to read the gzip-compressed files of 2,000 PDB entries as downloaded (seconds, median of 3 runs). pdbrust uses
threads (`pdbrust::parallel`, Rust only); the Python rows use one worker process per core.

| Library | PDB format, 1 core | 16 cores | 64 cores | mmCIF, 1 core | 16 cores | 64 cores |
|---|---|---|---|---|---|---|
| **pdbrust** (Rust, threads) | 13.0 | 1.17 | 0.576 | 32.5 | 2.65 | 1.23 |
| pdbrust (Python, processes) | 12.9 | 1.14 | 0.647 | 32.1 | 2.90 | 1.40 |
| gemmi 0.7.5 (Python, processes) | 7.4 | 0.694 | 0.383 | 38.6 | 3.65 | 2.22 |

For compressed PDB-format files gemmi is 1.5 to 1.8 times as fast as pdbrust, a larger gap than for uncompressed
files. For compressed mmCIF files pdbrust is 1.2 times faster on one core and 1.8 times faster on 64.
On 64 cores the set is read 23 (PDB) and 26 (mmCIF) times faster than on one.
Full table: [`validation/results/perf-pdb-reader/benchmark_many_summary.md`](validation/results/perf-pdb-reader/benchmark_many_summary.md),
written by `validation/run_benchmark_many.py`.

### Whole-archive comparison with gemmi

Every file of a copy of the wwPDB archive, in PDB format and in mmCIF, was read with pdbrust and with gemmi 0.7.5,
and the two results were compared atom by atom:

| | PDB format | mmCIF |
|--------|-------|-------|
| Files compared | 230,655 | 264,761 |
| Files pdbrust or gemmi could not read | 0 | 0 |
| Files where every atom and every compared field is equal | **230,655 (100%)** | **264,761 (100%)** |
| Atoms compared | 2,057,302,767 | 3,212,894,628 |
| Largest file | 2KU2 (1,290,100 atoms) | 36ZA (11,167,649 atoms) |

Compared for each atom: coordinates, atom name, residue name, alternate location, element, occupancy, B-factor,
insertion code, chain and residue number (for mmCIF the author identifiers, which pdbrust reads by default). Not
compared: the ATOM/HETATM flag, metadata, connectivity and secondary-structure records. The mmCIF copy is the
newer of the two and holds the entries that are too large for the PDB format.

The reports are [`validation/results/archive-pdb-556ddf9/archive_summary.md`](validation/results/archive-pdb-556ddf9/archive_summary.md)
and [`validation/results/archive-mmcif-c46a326/archive_summary.md`](validation/results/archive-mmcif-c46a326/archive_summary.md),
written by `validation/run_archive.py`.

## Python Package

Pre-built wheels available for Linux, macOS, and Windows (Python 3.10-3.14):

```bash
pip install pdbrust
```

### Platform Notes

The Python package includes full functionality on **macOS** and **Windows**.
On **Linux**, the RCSB download/search features are not available in the pre-built wheels
due to cross-compilation constraints. All other features (parsing, filtering, analysis,
geometry, numpy arrays, etc.) work on all platforms.

| Platform | Parsing | Filtering | Descriptors | Geometry | DSSP | RCSB |
|----------|---------|-----------|-------------|----------|------|------|
| macOS | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Windows | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Linux | ✓ | ✓ | ✓ | ✓ | ✓ | - |

See [pdbrust-python/README.md](pdbrust-python/README.md) for full Python API documentation.

## Documentation

- [API Documentation (Rust)](https://docs.rs/pdbrust)
- [PyPI Package](https://pypi.org/project/pdbrust/)
- [Examples](examples/)

## Citation

If you use PDBRust in your research, please cite it using the metadata in our [CITATION.cff](CITATION.cff) file:

```bibtex
@software{pdbrust,
  author = {Fooladi, Hosein},
  title = {PDBRust: A High-Performance Rust Library for PDB/mmCIF Parsing and Analysis},
  year = {2026},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.18232203},
  url = {https://doi.org/10.5281/zenodo.18232203},
  version = {0.7.1}
}
```

Or in text format:

> Fooladi, H. (2026). PDBRust: A High-Performance Rust Library for PDB/mmCIF Parsing and Analysis. Zenodo. https://doi.org/10.5281/zenodo.18232203

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for how to report a bug, set up a development environment and what a pull
request needs, and the [Code of Conduct](CODE_OF_CONDUCT.md). Upgrading from 0.7 to 0.8: [MIGRATION.md](MIGRATION.md).

## License

MIT
