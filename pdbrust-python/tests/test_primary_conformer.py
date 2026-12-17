"""Tests for PdbStructure.primary_conformer()."""

import pdbrust

PDB = """\
ATOM      1  N   SER A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  SER A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  CB ASER A   1       2.000   1.400   0.000  0.30 10.00           C
ATOM      4  CB BSER A   1       2.000  -1.400   0.000  0.70 10.00           C
ATOM      5  N   GLY A   2       3.000   0.000   0.000  1.00 10.00           N
END
"""


def test_keeps_the_conformer_with_the_highest_occupancy():
    structure = pdbrust.parse_pdb_string(PDB)
    primary = structure.primary_conformer()

    assert len(structure.atoms) == 5
    assert [a.name.strip() for a in primary.atoms] == ["N", "CA", "CB", "N"]
    cb = primary.atoms[2]
    assert cb.y == -1.4
    assert cb.occupancy == 0.7
    assert not cb.alt_loc


def test_structure_without_alternate_locations_is_unchanged():
    structure = pdbrust.parse_pdb_string(PDB).primary_conformer()
    again = structure.primary_conformer()

    assert [(a.name, a.x, a.y, a.z) for a in again.atoms] == [(a.name, a.x, a.y, a.z) for a in structure.atoms]
