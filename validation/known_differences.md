# Known differences from reference tools

Each entry says what differs, how often, and whether it is accepted or to be fixed. Counts come from
`results/<label>/`.

## Parser vs gemmi 0.7.5 (`results/0.7.1-main-c0c2576`, manifest `parser_v1`)

### Open — to be fixed

None.

### Fixed

**mmCIF chain and residue identifiers were the label identifiers, not the author identifiers.** pdbrust filled
`chain_id` from `label_asym_id` and `residue_seq` from `label_seq_id`; gemmi, the legacy PDB format and the
literature use the author identifiers. Only 236 of 2,000 mmCIF files (11.8%) carried the same chain and residue
numbers as gemmi. Author identifiers are now the default (`results/author-ids-default`): all 2,000 mmCIF files
agree with gemmi on every compared field. Label identifiers remain available (`MmcifIds::Label`, Python
`author_ids=False`).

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

## Secondary structure vs mkdssp 4.6.1 (manifest `dssp_v1`)

### Fixed

Baseline `results/author-ids-default/dssp.csv`: 97.48% agreement on all codes and 99.66% on three states over
493,214 residues; NMR entries 75.36% and 86.88%; no polyproline (P) assigned; 125,114 water and ligand residues
assigned coil. After the fixes (`results/fix-dssp-parity`): 99.92% and 99.94%, NMR 99.93% and 99.95%, and 64
residues assigned by pdbrust only. Causes: water and ligands treated as residues, all models merged, inverted
dihedral sign, hydrogens from the file used in place of mkdssp's placement, and H-bonds skipped between residues
adjacent in the list across a chain boundary.

### Open

- **Isolated bridges (B)** agree less well than the other codes (97.1%): of 5,735 residues mkdssp calls B,
  pdbrust calls 66 T, 49 C and 40 S. Not yet investigated.
- **64 residues** are assigned by pdbrust and not by mkdssp. mkdssp leaves out residues with an incomplete
  backbone; pdbrust keeps a residue that has a C-alpha and gives it C.
- One entry (2CMP, 56 residues) is below 95% three-state agreement. Not yet investigated.

### Not compared

- 4 of 600 entries make mkdssp 4.6.1 stop with an error while reading the mmCIF file (2VUF, 3LG3, 5NL2, 8YX0),
  and 47 have no protein residues.
- Accessibility, bridge partners, sheet labels and H-bond energies.
