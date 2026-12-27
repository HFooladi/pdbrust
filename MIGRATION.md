# Migrating from 0.7 to 0.8

0.8.0 is the correctness release: results were brought into agreement with the reference tools (gemmi, mkdssp,
OpenStructure, DockQ v2, PoseBusters, PLIP), and that changed some types and many results. This page lists what to
check in code written against 0.7. The reasons and the evidence for each change are in the
[CHANGELOG](CHANGELOG.md).

There are three kinds of change:

1. [Code that no longer compiles](#1-code-that-no-longer-compiles) (Rust) or raises `AttributeError` (Python).
2. [Code that runs but gives different identifiers](#2-mmcif-files-are-read-with-author-identifiers): chain IDs and
   residue numbers of structures read from mmCIF.
3. [Code that runs but gives different results](#3-results-that-change), because a bug was fixed.

Structures read from PDB-format files have the same atoms, chain IDs and residue numbers as in 0.7.

## 1. Code that no longer compiles

### `PdbStructure` has a new field, `unit_cell`

Only code that builds a `PdbStructure` with a struct literal is affected; `PdbStructure::new()` is not.

```rust
// 0.7
let structure = PdbStructure { atoms, header, title, /* ... */ };
// 0.8
let structure = PdbStructure { atoms, header, title, /* ... */ unit_cell: None };
```

### Protein-ligand interaction types

| Type | 0.7 | 0.8 |
|------|-----|-----|
| `SaltBridge` | `protein_atom: String`, `ligand_atom: String` | `protein_atoms: Vec<String>`, `ligand_atoms: Vec<String>` (the atoms of the two charged groups) |
| `SaltBridge` | `distance` between two atoms | `distance` between the centres of the two charged groups |
| `ProteinLigandHBond` | | new field `angle` (degrees, at the hydrogen) |
| `LigandInteractionProfile` | | new fields `ligand_ins_code`, `pi_stackings`, `pi_cations` |

The same attributes are renamed and added in Python (`salt_bridge.protein_atoms`, `hbond.angle`,
`profile.pi_stackings`, ...).

```rust
// 0.7
println!("{} - {}", bridge.protein_atom, bridge.ligand_atom);
// 0.8
println!("{} - {}", bridge.protein_atoms.join(","), bridge.ligand_atoms.join(","));
```

### Low-level CIF tables: `Category::rows` is a method

Only code that uses `pdbrust::core::mmcif::MmcifParser` and `Category` directly is affected.

| 0.7 | 0.8 |
|-----|-----|
| `category.rows` (a `Vec<Vec<String>>`) | `category.rows()` (an iterator of `Row`; `row[i]` and `row.get(i)` give `&str`) |
| `category.rows.len()` | `category.num_rows()` |
| `category.rows[i][j]` | `category.value(i, j)` |

`headers`, `get_column` and `get_row` are unchanged. Values are now stored without their quotes, a text field keeps
its line breaks, and only the first data block of a file is read.

### DockQ: `ResidueKey`

`pdbrust::dockq::ResidueKey` is `(chain, residue number, insertion code)`; it was `(chain, residue number)`. Only
code that names this type or builds such keys is affected.

## 2. mmCIF files are read with author identifiers

mmCIF files carry two sets of chain IDs and residue numbers: the label identifiers assigned by the PDB, and the
author identifiers used by the PDB format, by publications and by most other tools. 0.7 read the label identifiers,
so the same entry had different chain IDs and residue numbers depending on the file format. 0.8 reads the author
identifiers, in `parse_mmcif_file`, `parse_mmcif_string`, `parse_mmcif_reader`, `parse_structure_file`, the gzip
variants and RCSB downloads in mmCIF format.

What to check in code that reads mmCIF:

- **Chain IDs.** Ligands and waters now belong to the chain of the polymer they were deposited with, so
  `get_chain_ids()` usually returns fewer chains.
- **Residue numbers.** They follow the deposited numbering: they can start anywhere, be negative, and carry
  insertion codes.
- **Selections and hard-coded residues**, such as `chain B and resid 50`, written against 0.7 output.

To keep the 0.7 numbering:

```rust
use pdbrust::{parse_mmcif_file_with_ids, MmcifIds};

let structure = parse_mmcif_file_with_ids("1abc.cif", MmcifIds::Label)?;
```

```python
structure = pdbrust.parse_mmcif_file("1abc.cif", author_ids=False)
```

Also available: `parse_mmcif_string_with_ids`, `parse_mmcif_reader_with_ids`, `parse_gzip_mmcif_file_with_ids`; in
Python the keyword `author_ids` on `parse_mmcif_string` and `parse_gzip_mmcif_file`.

## 3. Results that change

The function names are the same; the values are not. Each item says when to expect a difference.

### Reading mmCIF

- **Multi-model files fill `models`.** `has_multiple_models()` is now true and `num_models()` correct for NMR
  ensembles read from mmCIF; `quality_report()` no longer treats them as single-model.
- **Disulfide bonds are read from `_struct_conn`.** In 0.7 every RCSB mmCIF file reported none.
- **Every copy of a chain has its sequence.** In 0.7 `get_sequence` returned nothing for all but one copy of a
  chain in a homo-oligomer.
- **Metadata.** Values with quotes, continuation lines or text fields are read correctly; a resolution that was
  missing or wrong in 0.7 can now be present.

### Alternate locations

Parsing still keeps every alternate location. The analyses now use one position per atom, the primary conformer
(`primary_conformer()`: the conformer with the highest mean occupancy per residue). Expect different results for
structures with alternate locations (about 28% of PDB entries) in:

- RMSD, alignment, lDDT, DockQ, ligand pose checks, secondary structure, `phi_psi_angles()`, `mainchain_hbonds()`;
- residue-level descriptors: `count_ca_residues()`, `aa_composition()`, `radius_of_gyration()`,
  `max_ca_distance()`, `distance_matrix_ca()`, `contact_map_ca()`, `b_factor_profile()`, `structure_descriptors()`
  and the others built on alpha carbons. A residue whose alpha carbon has two alternate locations was counted
  twice; the CA distance matrix now has one row per residue.

RMSD between a structure with alternate locations and one without no longer fails with `AtomCountMismatch`. The
per-atom B-factor statistics, `distance_matrix()`, `contact_map()` and `num_atoms` still cover every atom in the
file.

### Calcium ions are not alpha carbons

Both have the atom name `CA`. `get_ca_coords()`, `get_ca_atoms()`, `keep_only_ca()`, the CA-based descriptors and
the `CaOnly` and `Backbone` selections of RMSD, alignment and lDDT now leave calcium ions out. Expect one residue
fewer per calcium ion. The selection `name CA` still returns every atom with that name; use
`Atom::is_alpha_carbon()` to tell them apart.

### Secondary structure (DSSP) and backbone hydrogen bonds

- **Water, ions and ligands are no longer assigned.** They were given the code C. Expect `helix_fraction`,
  `sheet_fraction`, `coil_fraction`, `len()` and `secondary_structure_string()` to change for any structure with
  water or ligands.
- **Only the first model of an ensemble is assigned.**
- **β-sheets, helix starts and turns follow mkdssp**, and polyproline (P) is assigned. Strands that 0.7 missed
  (crambin had none) are found.
- **`mainchain_hbonds()` returns substantially more hydrogen bonds**, and no longer lists water and ligands;
  neither does `phi_psi_angles()`.
- `pdbrust::dssp::calculate_dihedral` returns angles with the IUPAC sign. `phi_psi_angles()` is unchanged in sign.

### lDDT

C-alpha lDDT, the default of `lddt_to`, is unchanged for structures with the same residues. All-atom and backbone
lDDT change, mostly upwards:

- hydrogens, pairs of atoms in the same residue and the terminal OXT are not scored (`num_pairs` is smaller);
- symmetric atoms (such as ASP OD1/OD2 or a flipped PHE ring) are accepted under either naming;
- atoms are paired by chain, residue number, insertion code and atom name, not by position in the file.

`lddt_to` and `per_residue_lddt_to` no longer fail with `AtomCountMismatch` when the atom counts differ: a
reference atom the model lacks counts as not kept. They fail with `NoAtomsSelected` when no atom corresponds.

### DockQ

- **Homodimers and other interfaces between chains of equal size:** LRMSD is computed on the other chain, as in
  DockQ v2, so LRMSD and DockQ change.
- **Chains with insertion codes** (antibodies, proteases): fnat, iRMSD and the contact counts change.
- **Homo-oligomers whose chains are listed in a different order in the model:** `dockq_to` now tries every pairing
  of equivalent chains and keeps the best, so scores are higher. An explicit chain mapping is unaffected.
- LRMSD no longer needs the same atoms in the same order in model and native.

### Ligand pose checks

- Hydrogens are left out of the distance, clash and volume checks.
- `vdw_radius()` and `covalent_radius()` return RDKit's values for all 118 elements (for example N 1.60 was 1.55,
  O 1.55 was 1.52, Zn 2.10 was 1.39).
- Cofactors are judged with 0.75 × the sum of van der Waals radii (organic) or of covalent radii (metal ions and
  other inorganic cofactors).
- The volume overlap follows RDKit's shape model, so `protein_volume_overlap_pct` changes.

### Protein-ligand interactions

The analysis is rewritten on PLIP's criteria, and reports far fewer interactions: 0.7 called any N or O within
3.5 Å a hydrogen bond and any ligand N or O within 4 Å of a charged side chain a salt bridge.

- `all_ligand_interactions()` returns one profile per ligand residue, not one per residue name.
- `ligand_interactions(name)` and `binding_site(name, cutoff)` describe the first residue with that name, not all
  of them together. For one particular copy use `ligand_interactions_at(chain_id, residue_seq, ins_code)`.
- `total_interactions()` counts pi-stacking and cation-pi interactions too.

### Writing

- **PDB files have TER records** after the polymer of each chain; 0.7 wrote none.
- **The unit cell is written** (CRYST1, `_cell`) when the structure has one; 0.7 dropped it.

### Other

- `b_factor_profile()` returns residues that share a number (60, 60A, 60B) in file order.
- The `parallel` feature now provides `pdbrust::parallel`; in 0.7 it only added a dependency.

## Checklist

- [ ] The code compiles (section 1), or the Python tests pass without `AttributeError`.
- [ ] Code that reads mmCIF does not rely on label chain IDs or residue numbers, or asks for them explicitly
      (section 2).
- [ ] Stored reference values (secondary-structure strings, lDDT, DockQ, interaction counts, residue counts) were
      regenerated with 0.8 and the differences are explained by section 3.
