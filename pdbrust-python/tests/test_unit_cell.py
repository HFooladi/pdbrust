"""The unit cell is read from CRYST1 and written back (issue #30)."""

import pdbrust

PDB = """\
CRYST1   79.637   79.637   79.637 109.47 109.47 109.47 P 1           1          
ATOM      1  N   GLU A   1      54.956  34.068  12.167  1.00  0.00           N  
ATOM      2  CA  GLU A   1      55.620  34.900  13.180  1.00  0.00           C  
TER       3      GLU A   1                                                      
END
"""


def test_unit_cell_is_read():
    cell = pdbrust.parse_pdb_string(PDB).unit_cell
    assert (cell.a, cell.b, cell.c) == (79.637, 79.637, 79.637)
    assert (cell.alpha, cell.beta, cell.gamma) == (109.47, 109.47, 109.47)
    assert cell.space_group == "P 1"
    assert cell.z == 1
    assert cell.volume() > 0


def test_unit_cell_is_written_back(tmp_path):
    structure = pdbrust.parse_pdb_string(PDB)
    out = tmp_path / "out.pdb"
    pdbrust.write_pdb_file(structure, str(out))
    written = [line.rstrip() for line in out.read_text().splitlines()]
    assert written == [line.rstrip() for line in PDB.splitlines()]

    cif = pdbrust.write_mmcif_string(structure)
    again = pdbrust.parse_mmcif_string(cif).unit_cell
    assert (again.a, again.gamma, again.space_group, again.z) == (79.637, 109.47, "P 1", 1)


def test_no_unit_cell():
    structure = pdbrust.parse_pdb_string("\n".join(PDB.splitlines()[1:]) + "\n")
    assert structure.unit_cell is None
