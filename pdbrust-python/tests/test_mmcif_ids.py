"""mmCIF files can be read with author (default) or label identifiers."""

from pathlib import Path

import pdbrust

CIF = Path(__file__).resolve().parents[2] / "examples" / "pdb_files" / "5HH6.cif"


def test_label_identifiers_on_request():
    structure = pdbrust.parse_mmcif_file(CIF, author_ids=False)
    assert structure.atoms[0].residue_seq == 4
    assert structure.get_chain_ids() == ["A", "B", "C", "D", "E", "F"]


def test_author_identifiers_are_the_default():
    assert pdbrust.parse_mmcif_file(CIF).atoms[0].residue_seq == 24
    assert pdbrust.parse_structure_file(CIF).atoms[0].residue_seq == 24
    structure = pdbrust.parse_mmcif_file(CIF, author_ids=True)
    assert structure.atoms[0].residue_seq == 24
    assert structure.get_chain_ids() == ["A"]
    bond = structure.ssbonds[0]
    assert (bond.chain1_id, bond.residue1_seq, bond.residue2_seq) == ("A", 256, 296)


def test_author_identifiers_from_string():
    structure = pdbrust.parse_mmcif_string(CIF.read_text(), author_ids=True)
    assert structure.atoms[0].residue_seq == 24
