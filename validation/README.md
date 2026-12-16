# Validation harness

Checks pdbrust's results against independent reference tools on real PDB entries. Every number quoted in the
README, the documentation or a publication should come from a file under `results/`, produced by these scripts.

## Components

| Component | Reference | Script | Status |
|-----------|-----------|--------|--------|
| Parser (PDB and mmCIF) | gemmi | `run_parser.py` | available |
| PDB file vs mmCIF file of the same entry (SEQRES, disulfides) | pdbrust itself | `run_consistency.py` | available |
| Secondary structure (DSSP) | mkdssp | `run_dssp.py` | available |
| lDDT | OpenStructure | — | planned |
| DockQ | DockQ v2 | — | planned |
| Ligand pose checks | PoseBusters | — | planned |
| Interactions | PLIP | — | planned |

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

## Running the secondary-structure comparison

mkdssp is not on PyPI; install it with conda (`mamba create -p validation/data/mkdssp-env -c conda-forge dssp=4.6.1`).

```bash
validation/.venv/bin/python validation/run_dssp.py --label <version>-<commit> \
    --mkdssp validation/data/mkdssp-env/bin/mkdssp
```

`manifests/dssp_v1.tsv` is 600 entries of the parser manifest (400 X-ray, 100 EM, 100 NMR, at most 100,000 atoms),
so the parser comparison has to be run first to download the files.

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
