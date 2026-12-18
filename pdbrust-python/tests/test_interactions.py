"""Protein-ligand interactions through the Python bindings."""

from pathlib import Path

import pytest

import pdbrust

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "pdb_files"


@pytest.fixture(scope="module")
def protease():
    """HIV-1 protease with indinavir (MK1, chain B, residue 902)."""
    return pdbrust.parse_pdb_file(str(EXAMPLES / "1HSG.pdb"))


def test_profile_of_indinavir(protease):
    profile = protease.ligand_interactions("MK1")
    assert (profile.ligand_name, profile.ligand_chain, profile.ligand_resid) == ("MK1", "B", 902)
    assert profile.ligand_ins_code is None

    # PLIP 2.4.0: salt bridges to Asp 25 of both chains, 5.26 and 4.50 A.
    bridges = profile.salt_bridges
    assert [(b.protein_chain, b.protein_resname, b.protein_resid) for b in bridges] == [
        ("A", "ASP", 25),
        ("B", "ASP", 25),
    ]
    assert [b.ligand_atoms for b in bridges] == [["N3"], ["N3"]]
    assert all(set(b.protein_atoms) == {"OD1", "OD2"} and not b.protein_positive for b in bridges)
    assert [round(b.distance, 2) for b in bridges] == [5.26, 4.50]

    pairs = {(h.protein_resid, h.protein_atom, h.ligand_atom) for h in profile.hydrogen_bonds}
    assert {(29, "N", "O4"), (8, "NH2", "N5"), (27, "O", "N4")} <= pairs
    assert all(100.0 < h.angle <= 180.0 and h.distance <= 4.1 for h in profile.hydrogen_bonds)

    assert len(profile.hydrophobic_contacts) == 15
    assert profile.pi_stackings == [] and profile.pi_cations == []
    assert profile.total_interactions() == len(profile.hydrogen_bonds) + 2 + 15
    assert profile.has_interactions()


def test_ligand_by_position(protease):
    by_name = protease.ligand_interactions("MK1")
    by_position = protease.ligand_interactions_at("B", 902)
    assert by_position.ligand_name == "MK1"
    assert len(by_position.hydrogen_bonds) == len(by_name.hydrogen_bonds)
    assert protease.ligand_interactions_at("B", 903) is None
    assert protease.ligand_interactions_at("A", 25) is None  # a protein residue
    assert protease.ligand_interactions("XXX") is None


def test_all_ligands(protease):
    profiles = protease.all_ligand_interactions()
    assert [p.ligand_name for p in profiles] == ["MK1"]


def test_binding_site(protease):
    site = protease.binding_site("MK1", 4.0)
    residues = {(r.chain_id, r.residue_seq) for r in site.contact_residues}
    assert {("A", 25), ("B", 25)} <= residues
    assert all(r.min_distance <= 4.0 for r in site.contact_residues)
    assert protease.binding_site("XXX", 4.0) is None


def test_no_ligand_no_profiles():
    structure = pdbrust.parse_pdb_file(str(EXAMPLES / "1UBQ.pdb"))
    assert structure.all_ligand_interactions() == []
