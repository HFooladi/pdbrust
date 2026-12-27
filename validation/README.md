# Validation harness

Checks pdbrust's results against independent reference tools on real PDB entries. Every number quoted in the
README, the documentation or a publication should come from a file under `results/`, produced by these scripts.

## Components

| Component | Reference | Script | Status |
|-----------|-----------|--------|--------|
| Parser (PDB and mmCIF) | gemmi | `run_parser.py` | available |
| Parser, every PDB-format or mmCIF file of an archive copy | gemmi | `run_archive.py` | available |
| Parser, the structure files kept in the repository (runs in CI) | gemmi | `test_parser_subset.py` | available |
| PDB file vs mmCIF file of the same entry (SEQRES, disulfides) | pdbrust itself | `run_consistency.py` | available |
| Primary conformer (alternate locations) | second implementation on gemmi | `run_conformers.py` | available |
| Analyses with and without the extra conformers | pdbrust itself | `run_altloc_effect.py` | available |
| Alpha carbons (calcium ions share the name `CA`) | gemmi | `run_alpha_carbons.py` | available |
| PDB writer, TER records | the original files | `run_writer.py` | available |
| CIF reader (every category, column and value) | gemmi | `run_cif.py` (needs `tools/cif_dump`) | available |
| Unit cell (CRYST1, `_cell`) | gemmi and the original files | `run_unit_cell.py` | available |
| Secondary structure (DSSP) | mkdssp | `run_dssp.py` | available |
| lDDT | OpenStructure | `run_lddt.py` | available |
| DockQ | DockQ v2 | `run_dockq.py` | available |
| Ligand pose checks | PoseBusters | `run_posebusters.py` | available |
| Protein-ligand interactions | PLIP | `run_plip.py` | available |
| Speed of reading files | gemmi, pdbtbx, Biotite, Biopython | `run_benchmark.py` (needs `tools/bench_parse`) | available |
| Speed of reading many compressed files, 1 to 64 cores | gemmi | `run_benchmark_many.py` (needs `tools/bench_parse`) | available |
| Speed of the analyses (DSSP, lDDT, DockQ) | mkdssp, OpenStructure, DockQ v2 | `run_benchmark_analysis.py` | available |

## Running the parser comparison

```bash
# One-time setup: an environment with the pinned reference tools and this checkout of pdbrust
uv venv validation/.venv --python 3.11
uv pip install --python validation/.venv/bin/python -r validation/env/requirements.txt
(cd pdbrust-python && VIRTUAL_ENV=$PWD/../validation/.venv ../validation/.venv/bin/maturin develop --release)

# Run (downloads about 4,000 files from files.rcsb.org on first use, cached in validation/data/)
validation/.venv/bin/python validation/run_parser.py --label <version>-<commit>
validation/.venv/bin/python validation/summarize.py <version>-<commit>
```

Use `--limit 20` for a quick check.

## Running the whole-archive comparison

`run_archive.py` makes the same comparison as `run_parser.py` on every file of a local copy of the wwPDB archive:
the PDB-format files (`<xy>/pdb<id>.ent.gz`) or, with `--format mmcif`, the mmCIF files (`<xy>/<id>.cif.gz`).
With 96 processes it takes about half an hour for 230,655 PDB-format files and a quarter of an hour for 264,761
mmCIF files (89 GB compressed).

```bash
validation/.venv/bin/python validation/run_archive.py /path/to/pdb --label <label> --jobs 96
validation/.venv/bin/python validation/run_archive.py /path/to/mmCIF --format mmcif --label <label> --jobs 96
```

A copy of the mmCIF files can be made with
`rsync -rlpt rsync.ebi.ac.uk::pub/databases/pdb/data/structures/divided/mmCIF/ /path/to/mmCIF/`.

The rows are committed compressed (`results/<label>/archive.csv.gz`).

## Running the CIF reader comparison

`run_cif.py` compares the tables pdbrust reads from each mmCIF file with gemmi's, value by value. pdbrust's tables
are printed by a small Rust program that is built once:

```bash
cargo build --release --manifest-path validation/tools/cif_dump/Cargo.toml
python validation/run_cif.py --label <label> --jobs 16
```

## Running the secondary-structure comparison

mkdssp is not on PyPI; install it with conda (`mamba create -p validation/data/mkdssp-env -c conda-forge dssp=4.6.1`).

```bash
validation/.venv/bin/python validation/run_dssp.py --label <version>-<commit> \
    --mkdssp validation/data/mkdssp-env/bin/mkdssp
```

`manifests/dssp_v1.tsv` is 600 entries of the parser manifest (400 X-ray, 100 EM, 100 NMR, at most 100,000 atoms),
so the parser comparison has to be run first to download the files.

## Running the lDDT comparison

OpenStructure is not on PyPI; install it with conda
(`mamba create -p validation/data/ost-env -c conda-forge -c bioconda openstructure=2.12.0`).

```bash
validation/.venv/bin/python validation/run_lddt.py --label <version>-<commit> \
    --ost validation/data/ost-env/bin/ost
```

`manifests/lddt_v1.tsv` is 200 NMR entries of the parser manifest (protein chains of at least 20 residues, at
most 400 residues in all). The first model of each ensemble is the reference; the second and the last model are
scored against it, which gives 400 model/reference pairs with the same atoms and real conformational
differences. Global and per-residue lDDT are compared for C-alpha atoms and for all atoms. OpenStructure is run
without its stereochemistry checks, which pdbrust does not have. These are pairs of experimental models, not
predictions: models with missing residues or atoms are not covered.

## Running the DockQ comparison

```bash
validation/.venv/bin/python validation/run_dockq.py --label <version>-<commit>
```

Two sets of model/native pairs are scored by pdbrust and by DockQ v2:

- **Decoys.** `manifests/dockq_v1.tsv` lists 300 pairs of protein chains in contact, taken from X-ray entries of
  the parser manifest (so the parser comparison has to be run first to download the files). For each, the smaller
  chain is moved as a rigid body by three amounts (2° and 0.5 Å, 8° and 2 Å, 20° and 6 Å) and every atom gets
  0.3 Å of noise, which gives 900 models from high quality to incorrect. Both tools are told which chain is which,
  so only the scoring is compared. The decoys are synthetic: they show that the two programs compute the same
  numbers from the same input, not how either behaves on real docking or structure-prediction models.
- **DockQ's example pairs** in `tests/dockq_validation/`, where each tool chooses the chain correspondence itself.

## Running the interactions comparison

PLIP is installed after the other requirements, without its own build step (which tries to install Open Babel
with the system `pip`):

```bash
uv pip install --python validation/.venv/bin/python --no-deps --no-build-isolation plip==2.4.0
python validation/run_plip.py --label <label> --jobs 48    # about 15 minutes
```

## Layout

- `manifests/` — the entry lists. `parser_v1.tsv` is 2,000 entries drawn with a fixed seed from the wwPDB index,
  stratified by experimental method (1,200 X-ray, 400 EM, 300 NMR, 100 other) and spread over deposition-year
  bins. Rebuild with `make_manifest.py`; a manifest is never edited once results depend on it — add a new one.
- `results/<label>/` — one directory per pdbrust version or commit: the per-file CSV, the tool versions
  (`*_run.json`) and a generated summary. These are committed.
- `known_differences.md` — disagreements with a reference tool that are understood and accepted, with the reason.
- `data/` — downloads; not committed.

## What the parser comparison measures

For each entry and each format, atoms read by pdbrust and by gemmi are paired by coordinate and atom name, then
compared field by field: coordinates, atom name, residue name, alternate location, element, occupancy, B-factor,
insertion code, chain and residue number. For mmCIF, chain and residue number are compared against both the
author identifiers (what gemmi and the PDB format use) and the label identifiers.

Not compared yet: the ATOM/HETATM flag, metadata (title, resolution, cell), connectivity and secondary-structure
records.

## Running the parsing benchmark

Times reading the same PDB and mmCIF files with pdbrust (Rust and Python), pdbtbx, gemmi, Biotite and Biopython:
one process per library and file, pinned to one core, at least 10 repetitions and 3 seconds, median reported.
What each library is asked to do is listed at the top of the script. About 5 minutes.

```bash
(cd validation/tools/bench_parse && cargo build --release)     # times pdbrust and pdbtbx from Rust
validation/.venv/bin/python validation/run_benchmark.py --label <label>
```

Run it on an otherwise idle machine; `--core` chooses the core. The results name the CPU, and times from
different machines should not be compared with each other.

## Running the analysis benchmark

Times secondary-structure assignment, lDDT and DockQ in pdbrust and in the tools they are validated against
(mkdssp, OpenStructure, DockQ v2), from files on disk to the result, on one core. Each is timed as a function call
in a running Python process and as a command started anew every time; what the tools do differently is listed in
the script and in the report. About 12 minutes.

```bash
validation/.venv/bin/python validation/run_benchmark_analysis.py --label <label>
```

## Running the many-files benchmark

Times reading the gzip-compressed files of the parser manifest (run `run_parser.py` first to download them) with
pdbrust and gemmi on 1, 2, 4, ... 64 cores: pdbrust from Rust on threads, pdbrust and gemmi from Python in worker
processes. About 25 minutes on a 64-core machine.

```bash
(cd validation/tools/bench_parse && cargo build --release)
validation/.venv/bin/python validation/run_benchmark_many.py --label <label>
```
