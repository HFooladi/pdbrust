# Known differences from reference tools

Each entry says what differs, how often, and whether it is accepted or to be fixed. Counts come from
`results/<label>/`.

## Parser vs gemmi 0.7.5 (`results/0.7.1-main-c0c2576`, manifest `parser_v1`)

### Open — to be fixed

**mmCIF chain and residue identifiers are the label identifiers, not the author identifiers.**
pdbrust fills `chain_id` from `label_asym_id` and `residue_seq` from `label_seq_id` (falling back to `auth_seq_id`
only for non-polymer atoms). gemmi, the legacy PDB format and the literature use the author identifiers. As a
result only 236 of 2,000 mmCIF files (11.8%) carry the same chain and residue numbers as gemmi; chain names differ
in 1,582 files and residue numbers in 1,105. Read against the label identifiers, all 2,000 agree, so no atom is
lost or misread — the numbering convention is the whole difference. The same entry read from its PDB file and from
its mmCIF file therefore gets different residue numbers. Fixing this changes results for existing users and is
planned for the next breaking release.

**mmCIF files never populate `models`.** `structure.models` is empty for all 2,000 mmCIF files, including the 283
with more than one model; the atoms of all models are present in `structure.atoms`. For PDB files `models` is
filled only when the file has `MODEL` records, so single-model files report 0 models where gemmi reports 1.

### Accepted

None yet.

### Not yet compared

The ATOM/HETATM flag, metadata (title, resolution, unit cell), connectivity, and secondary-structure records.
