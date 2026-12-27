# Contributing to PDBRust

Bug reports, fixes, documentation and new features are welcome. For anything larger than a small fix, please open
an [issue](https://github.com/HFooladi/pdbrust/issues) first, so that the approach can be agreed before you write
the code. The [roadmap](ROADMAP.md) says what is planned and what is deliberately deferred.

By taking part you agree to follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Reporting a bug

A report is most useful with:

- the pdbrust version, and whether you use the Rust crate or the Python package;
- the PDB ID or a small file that shows the problem;
- what you got and what you expected. If another tool (gemmi, mkdssp, DockQ, ...) gives the result you expected,
  say which tool and version.

## Setting up

You need Rust 1.85 or newer (the minimum supported version, which CI tests).

```bash
git clone https://github.com/HFooladi/pdbrust
cd pdbrust
cargo test --all-features
```

For the Python bindings (Python 3.10 or newer):

```bash
pip install maturin pytest gemmi==0.7.5
cd pdbrust-python
maturin develop --release
python -m pytest tests -q
```

## Before you open a pull request

CI runs these; run them locally first:

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
cargo doc --no-deps --all-features
```

- **Tests.** A fix comes with a test that fails without it. Unit tests live in the module (`#[cfg(test)]`),
  integration tests in `tests/`, one file per feature.
- **Feature flags.** Optional functionality is behind a feature (see the table in the [README](README.md)); CI
  checks that every feature compiles on its own.
- **Python.** A new public function or type in Rust gets its binding in `pdbrust-python/` in the same pull
  request, with a test in `pdbrust-python/tests/`.
- **CHANGELOG.** Add an entry under `[Unreleased]` in [CHANGELOG.md](CHANGELOG.md). If results change for existing
  users, say for whom and by how much.

## Changes that affect results

PDBRust is checked against reference tools, and a change to a result must not make that agreement worse.

| Component | Reference | Script in `validation/` |
|-----------|-----------|-------------------------|
| Parsing (PDB, mmCIF) | gemmi | `run_parser.py`, `run_cif.py`, `run_archive.py` |
| Secondary structure | mkdssp | `run_dssp.py` |
| lDDT | OpenStructure | `run_lddt.py` |
| DockQ | DockQ v2 | `run_dockq.py` |
| Ligand pose checks | PoseBusters | `run_posebusters.py` |
| Protein-ligand interactions | PLIP | `run_plip.py` |

If your change touches one of these, run the comparison before and after (see
[`validation/README.md`](validation/README.md)) and put the numbers in the pull request. A difference from the
reference tool that is intended goes in [`validation/known_differences.md`](validation/known_differences.md).

CI runs only a small part of this: the parser is compared with gemmi on the structure files kept in the repository
(`validation/test_parser_subset.py`), and the Rust tests hold secondary structure and DockQ to stored values from
mkdssp and DockQ v2. The comparisons on thousands of entries need downloads and other tools, and are run by hand.

A change that is meant to leave results unchanged (a speed-up, a refactoring) should show that they are: the same
output before and after on a set of real files, not only passing tests.

## Speed claims

Speed is measured with `validation/run_benchmark.py`, `run_benchmark_analysis.py` and `run_benchmark_many.py`,
against other tools and on the same files. Numbers in the README, the documentation or a pull request must come
from those scripts, with their output committed under `validation/results/`, and losses are reported as well as
wins.

## Branches and commits

- Branch from `main`: `feature/<name>`, `fix/<name>`, `docs/<name>`, `refactor/<name>`; put the issue number first
  if there is one (`fix/15-mmcif-parsing`).
- Commit messages start with `feat:`, `fix:`, `docs:`, `refactor:`, `test:`, `perf:` or `chore:`. A breaking
  change is marked with `!` (`feat(interactions)!: ...`).
- Pull requests are squashed when merged, so the pull request title becomes the commit message on `main`.

## Breaking changes

0.8.0 is the one planned breaking release before 1.0. After it, changes to the public API are additive: new
functions, new types, new optional parameters. A pull request that changes or removes something public needs a
reason why it cannot be done additively.

## License

PDBRust is released under the [MIT License](LICENSE). By contributing you agree that your contribution is released
under the same license.
