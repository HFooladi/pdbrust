"""The parser comparison with gemmi on the structure files kept in the repository.

``run_parser.py`` and ``run_archive.py`` make this comparison on 2,000 entries and on the whole archive, which
needs downloads. This is the part of it that can run in CI on every change: the same ``compare_file``, on the
files in ``examples/pdb_files/`` and ``tests/dockq_validation/``. Every atom and every compared field must be
equal to what gemmi reads.

    python -m pytest validation/test_parser_subset.py -q
"""

import gzip
import shutil
from pathlib import Path

import pytest

from run_parser import COLUMNS, FIELDS, compare_file

ROOT = Path(__file__).resolve().parent.parent
TRACKED = [ROOT / "examples" / "pdb_files", ROOT / "tests" / "dockq_validation"]
FORMAT = {".pdb": "pdb", ".cif": "mmcif"}

# Fields in which a file is known to differ from gemmi's reading; every other field must be equal.
# model.pdb (a docking model distributed with DockQ) has lines that end after the coordinates. For the missing
# columns gemmi gives a B-factor of 20.0 and an element guessed from the atom name; pdbrust gives 0.0 and no
# element. See "PDB lines that end before the element column" in known_differences.md.
KNOWN_DIFFERENCES = {"model.pdb": {"element", "bfactor"}}

FILES = sorted(path for folder in TRACKED for path in folder.iterdir() if path.suffix in FORMAT)


@pytest.mark.parametrize("path", FILES, ids=lambda path: path.name)
def test_same_atoms_as_gemmi(path, tmp_path):
    # compare_file reads gzip-compressed files, as the archive has them.
    compressed = tmp_path / (path.name + ".gz")
    with open(path, "rb") as source, gzip.open(compressed, "wb") as target:
        shutil.copyfileobj(source, target)

    row = dict.fromkeys(COLUMNS, "")
    row = compare_file(row, compressed, FORMAT[path.suffix])

    filled = {key: value for key, value in row.items() if value not in ("", 0, "0")}
    assert row["status"] in ("match", "field_mismatch"), filled
    # The label columns compare pdbrust's author identifiers with gemmi's label identifiers; they are not a check.
    compared = [field for field in FIELDS if not field.endswith("_label")]
    differing = {field for field in compared if row[f"mm_{field}"] not in ("", 0, "0")}
    assert differing == KNOWN_DIFFERENCES.get(path.name, set()), filled
    assert int(row["atoms_gemmi"]) > 0
    assert max(1, int(row["models_pdbrust"])) == int(row["models_gemmi"])


def test_files_were_found():
    assert len(FILES) >= 15
    assert {FORMAT[path.suffix] for path in FILES} == {"pdb", "mmcif"}
