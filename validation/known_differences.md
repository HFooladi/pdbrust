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
its mmCIF file therefore gets different residue numbers. Changing the default changes results for existing users
and is planned for the next breaking release.

Until then the author identifiers are available on request (`MmcifIds::Author`, Python `author_ids=True`). With
them (`results/fix-mmcif-author-ids-author`) all 2,000 mmCIF files agree with gemmi on every compared field, and
the default (`results/fix-mmcif-author-ids-default`) is unchanged.

### Fixed

**mmCIF: one SEQRES record per entity instead of one per chain.** Only one copy of a repeated chain got a SEQRES
record; the set of chains with SEQRES matched the PDB-format file for 1,069 of 1,909 entries. Fixed in
`results/fix-mmcif-seqres/consistency.csv`: chains and sequences are identical for all 1,902 entries that have
SEQRES records.

**mmCIF files never populated `models`** (baseline `0.7.1-main-c0c2576`: model count differed from gemmi for all
283 multi-model mmCIF files). Fixed in `results/fix-mmcif-models`: 0 files differ. A single-model file still
leaves `models` empty in both formats, which `num_models()` reports as 1.

### Accepted

None yet.

### Not yet compared

The ATOM/HETATM flag, metadata (title, resolution, unit cell), connectivity, and secondary-structure records.
