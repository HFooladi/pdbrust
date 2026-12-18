"""A calcium ion shares the atom name CA with the alpha carbon."""

import pdbrust

PDB = """\
ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 10.00           N  
ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00 10.00           C  
ATOM      3  C   ALA A   1      10.559   5.739  -4.123  1.00 10.00           C  
ATOM      4  O   ALA A   1       9.415   6.169  -4.250  1.00 10.00           O  
HETATM    5 CA    CA A 101      20.000  20.000  20.000  1.00 30.00          CA  
END
"""


def test_calcium_is_not_an_alpha_carbon():
    structure = pdbrust.parse_pdb_string(PDB)
    assert [a.serial for a in structure.atoms if a.is_alpha_carbon()] == [2]
    assert structure.count_ca_residues() == 1
    assert len(structure.get_ca_coords()) == 1
    assert len(structure.keep_only_ca().atoms) == 1
