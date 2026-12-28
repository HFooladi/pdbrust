# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.8.0] - 2026-12-28

Upgrading from 0.7: [MIGRATION.md](MIGRATION.md) lists what to check in existing code.

### Security
- **Update rustls 0.23.45 → 0.23.46, rustls-webpki 0.103.15 → 0.103.16 and webpki-roots 1.0.9 → 1.0.10** (Cargo.lock only)
  - Fixes RUSTSEC-2026-0381 and RUSTSEC-2026-0382 (certificate paths through distrusted emSign intermediates, whose private keys are public) and RUSTSEC-2026-0346 to 0349 (rustls) for RCSB downloads (`rcsb` feature) in the Python wheels and any build from this lockfile. Rust users of the crate resolve their own versions and should run `cargo update -p rustls -p rustls-webpki -p webpki-roots`.
- **Update quinn-proto 0.11.18 → 0.11.19, quinn-udp 0.5.15 → 0.5.16, serde_json 1.0.151 → 1.0.157, url 2.5.8 → 2.5.9, rustix 1.1.4 → 1.1.6 and tokio 1.53.1 → 1.53.3** (Cargo.lock only), and replace the yanked serde 1.0.229 and pin-project-lite 0.2.17
  - Fixes RUSTSEC-2026-0523 and 0524 (quinn-proto), 0538 (quinn-udp), 0649, 0650 and 0659 (serde_json), 0592 (url), and the unsoundness advisories 0486 (rustix) and 0386 (tokio), for the Python wheels and any build from this lockfile. `cargo audit` now reports no vulnerability; one notice remains, that `paste` (used by nalgebra) is no longer maintained. Rust users of the crate should run `cargo update`.

### Changed (breaking)
- **`PdbStructure` has a new public field, `unit_cell`.** Code that builds a `PdbStructure` with a struct literal must add `unit_cell: None`; code that uses `PdbStructure::new()` is not affected.
- **mmCIF files are read with author identifiers.** mmCIF files carry two sets of chain IDs and residue numbers: the label identifiers assigned by the PDB (every polymer, ligand and water group has its own chain ID; residues are numbered from 1), and the author identifiers used by the PDB format, by publications and by most other tools. Until now pdbrust read the label identifiers, so the same entry had different chain IDs and residue numbers depending on the file format it was read from. `parse_mmcif_file`, `parse_mmcif_string`, `parse_mmcif_reader`, `parse_structure_file`, the gzip variants and RCSB downloads in mmCIF format now return author identifiers, for atoms, disulfide bonds and SEQRES records alike.
  - **What changes for you:** `chain_id` and `residue_seq` of structures read from mmCIF. Ligands and waters now belong to the chain of the polymer they were deposited with, so `get_chain_ids()` usually returns fewer chains; residue numbers follow the deposited numbering and can start anywhere, be negative, or carry insertion codes. Selections such as `chain B and resid 50` and hard-coded residue numbers written against 0.7 output need checking. Structures read from PDB-format files are unaffected.
  - **To keep the old numbering:** `parse_mmcif_file_with_ids(path, MmcifIds::Label)` (also `parse_mmcif_string_with_ids`, `parse_mmcif_reader_with_ids`, `parse_gzip_mmcif_file_with_ids`); in Python, `parse_mmcif_file(path, author_ids=False)` (also `parse_mmcif_string`, `parse_gzip_mmcif_file`).
  - **Evidence:** on 2,000 PDB entries, chain IDs and residue numbers read from mmCIF agree with gemmi 0.7.5 for all 2,000 files (236 before), and disulfide bonds match the PDB-format file for all 445 entries that have them (190 before).

- **Protein-ligand interactions are rewritten** (`ligand_interactions`, `all_ligand_interactions`, `binding_site`; feature `descriptors`). The old code used distances and atom names only: any N or O within 3.5 Å was a hydrogen bond, any ligand N or O within 4 Å of a charged side chain a salt bridge. Compared with PLIP 2.4.0 on 684 ligands, 37% of the residues it reported as salt-bridged, 60% of those as hydrogen-bonded and 45% of those in hydrophobic contact were PLIP's. The new code uses PLIP's criteria: a hydrogen bond needs a donor and an acceptor within 4.1 Å and an angle above 100° at the hydrogen (placed from the heavy atoms); a salt bridge is between the centres of two groups of opposite charge within 5.5 Å; hydrophobic contacts are between carbons bonded only to carbon and are reduced to the closest ones. Amino acids are typed from tables, ligands from elements and geometry. The criteria and their limits are in the documentation of `pdbrust::descriptors::interactions`, which is now public.
  - **What changes for you:** the interactions reported (far fewer, see below). `SaltBridge` has `protein_atoms` and `ligand_atoms` (lists, the atoms of the two charged groups) in place of `protein_atom` and `ligand_atom`, and `distance` is between the charge centres. `ProteinLigandHBond` has a new field `angle`; `LigandInteractionProfile` has new fields `ligand_ins_code`, `pi_stackings` and `pi_cations`, and `total_interactions()` counts the new types. `all_ligand_interactions()` returns one profile per ligand residue instead of one per residue name; `ligand_interactions(name)` and `binding_site(name, cutoff)` describe the first residue with that name instead of all of them together. Residues with alternate locations are analysed in their primary conformer. The same holds in Python.
  - **Evidence** (`validation/run_plip.py`, recall / precision against PLIP, same 684 ligands before → after): hydrogen-bonded residues 82.8% / 59.9% → 92.2% / 80.5%; hydrogen-bond atom pairs 67.7% / 36.5% → 83.4% / 69.8%; salt-bridge residues 93.2% / 37.2% → 92.2% / 90.6%; hydrophobic-contact residues 99.2% / 44.8% → 97.5% / 99.1%. Recall of salt bridges and hydrophobic contacts is about one point lower than before. On all 3,858 ligands of 888 entries: hydrogen-bonded residues 93.1% / 78.9%, salt bridges 89.7% / 93.7%, hydrophobic contacts 98.2% / 99.6%, pi-stacking 87.7% / 96.0%, cation-pi 82.2% / 77.3%. Where the two tools differ by design is listed in `validation/known_differences.md`. For indinavir in HIV-1 protease (1HSG) the old code reported eight salt-bridge atom pairs; the new one reports the two salt bridges PLIP reports.

- **mmCIF files are read 2 to 3 times faster and with a quarter of the memory; `core::mmcif::Category` no longer has the public field `rows`.** The reader kept every value of every table as a `String` of its own (`rows: Vec<Vec<String>>`), five million small allocations for a ribosome. A table now keeps its values in one piece of text. Reading time on one core falls from 14.6 to 6.0 ms for 4HHB, from 158 to 50 ms for 1AON (58,870 atoms) and from 699 to 216 ms for 4V6X (237,685 atoms); peak memory for 4V6X from 500 to 132 MB (`validation/run_benchmark.py`).
  - **What changes for you:** only code that uses the low-level CIF tables directly (`pdbrust::core::mmcif::MmcifParser` and `Category`). Replace `category.rows` by `category.rows()` (an iterator of `Row`; `row[i]` and `row.get(i)` give `&str`), `category.rows.len()` by `category.num_rows()`, `category.rows[i][j]` by `category.value(i, j)`. `headers`, `get_column` and `get_row` are unchanged. Structures returned by the parsing functions are unchanged.
  - **Evidence:** every value of every table still equals gemmi's in all 2,000 files of the comparison (`validation/run_cif.py`, 1,460,838 columns), and the structures parsed from those 2,000 files (28.7 million atoms, compared whole) are identical to those of the previous reader.

- **DockQ: `pdbrust::dockq::ResidueKey` is `(chain, residue number, insertion code)`.** It was `(chain, residue number)`. Only code that names this type or builds such keys needs changing.

### Changed
- **The speed claim is replaced by a measured comparison.** The README, the crate documentation, the Python package and the citation metadata said "40-260x speedups over pure Python implementations". That came from a comparison with one small Python package and is removed. `validation/run_benchmark.py` now times reading the same files with pdbrust, gemmi 0.7.5, pdbtbx 0.12.0, Biotite 1.6.0 and Biopython 1.89 on one core: for PDB files gemmi is faster than pdbrust (pdbrust takes 1.4 to 1.6 times as long) and pdbrust is 3 to 4 times faster than pdbtbx, 8 to 10 times faster than Biotite and 14 to 19 times faster than Biopython; for mmCIF files, after the change to the reader described below, pdbrust is about 1.5 times faster than gemmi, 2 to 3 times faster than pdbtbx, 6 to 10 times faster than Biotite and 19 to 34 times faster than Biopython. `benchmarks/python_benchmark.py` is removed.
- **The "validated against the entire PDB, 100% success rate" statement is replaced by a comparison with gemmi.** The old figure meant that no file returned an error. `validation/run_archive.py` now reads every PDB-format file of an archive copy with pdbrust and with gemmi 0.7.5 and compares them atom by atom: all 230,655 files (2,057,302,767 atoms) are equal in atom count, model count, coordinates, names, alternate location, element, occupancy, B-factor, insertion code, chain and residue number (`validation/results/archive-pdb-556ddf9/`). The same holds for all 264,761 mmCIF files of the archive (3,212,894,628 atoms, the largest entry 11,167,649), read with author identifiers (`run_archive.py --format mmcif`, `validation/results/archive-mmcif-c46a326/`). The old report in `benchmark_results/` is removed.
- **Secondary structure and lDDT are much faster on large structures; results are unchanged.** Both tested every pair of residues or atoms, so the time grew with the square of the size. They now look only at what is nearby. On the GroEL-GroES complex 1AON (8,015 residues, 58,870 atoms), `assign_secondary_structure()` takes 0.10 s instead of 3.5 s and all-atom `lddt_to()` 0.66 s instead of 5.4 s (file reading included, one core); `mainchain_hbonds()` uses the same search. For a protein of a few hundred residues the times are as before. The complete output of these functions on 1,909 PDB entries (1.7 million residues, 1.05 million backbone hydrogen bonds, 2.8 billion lDDT atom pairs) is identical before and after. `validation/run_benchmark_analysis.py` times these analyses and DockQ against mkdssp, OpenStructure and DockQ v2 (`validation/results/perf-analysis-pair-search/benchmark_analysis_summary.md`).
- **`max_ca_distance` no longer tests every pair of Cα atoms; the value is unchanged.** Two atoms cannot be farther apart than the sum of their distances from the centre of the structure, so the atoms are taken from the outermost inwards and most pairs are never looked at. This is also most of the time of `structure_descriptors` and `summary` for large structures. The value is identical, bit for bit, for all 3,909 files of the sample (PDB format and mmCIF), and so are the other descriptors.
- **PDB files are read about 20% faster; the structures read are unchanged.** Fields were trimmed with the general Unicode routine and every number went through the general number parser. Fields of an all-ASCII line are now trimmed byte by byte, and numbers written as plain digits with a decimal point (all coordinates, occupancies and B-factors of real files) are converted directly, in a way that gives the same `f64` as the standard parser; anything else still goes to the standard parser. Reading time on one core falls from 2.16 to 1.70 ms for 4HHB and from 24.5 to 19.6 ms for 1AON, so gemmi is now 1.1 to 1.3 times faster than pdbrust on PDB files (1.4 to 1.6 before), and 1.5 to 1.8 times on gzip-compressed PDB files (about 2 before) (`validation/run_benchmark.py`, `run_benchmark_many.py`, `results/perf-pdb-reader`). The structures read from all 230,655 PDB-format files of the archive (2,057,302,767 atoms) are identical to those of the previous reader, field by field.
- **Ligand pose checks are faster, most of all with many ligand copies in a large structure; results are unchanged** (`ligand_pose_quality`, `all_ligand_pose_quality`). Every ligand atom was tested against every protein atom three times over, and `all_ligand_pose_quality` repeated the whole calculation for each copy of a ligand type although the report of a type covers all its copies. The checks now look only at protein atoms within 8 Å of the ligand, search through a grid when there are many pairs, and compute each ligand type once. In the comparison with PoseBusters (`validation/run_posebusters.py`, 1,808 ligand types) the total time falls from 31 s to 6 s and the slowest ligand type from 0.8 s to 0.1 s, with every compared value unchanged (`results/main-bf7a2cd` and `results/perf-ligand-pose-grid`). The complete reports, with every clashing pair, are identical before and after for the 1,909 PDB-format files of the sample (14,132 reports, 327,964 clashing pairs).
- **PDB and mmCIF files are written faster; the files written are unchanged.** Coordinates, occupancies and B-factors went through the standard library's number formatting, which is exact for any number and correspondingly slow. A number of ordinary size that is not close to halfway between two neighbouring decimals is now written from integer arithmetic; any other number still goes to the standard formatting, so the digits are the same. The PDB and mmCIF files written from all 230,655 PDB-format files of the archive (2,057,302,767 atoms) are identical, byte for byte, to those written before.
- **DockQ is faster, most of all for complexes of many chains; results are unchanged.** For every pair of chains the atoms of both chains were picked out of the whole structure again and every atom of one chain was tested against every atom of the other, three times over; the backbone atoms were collected again for each interface. Each chain's atoms and backbone are now collected once, atoms outside the box around the other chain are skipped, and large pairs are searched through a grid. One interface, from files to score on one core (`validation/run_benchmark_analysis.py`, `results/perf-analysis-pair-search` → `results/perf-dockq-chain-atoms`): 12.1 → 7.8 ms for two chains of 4HHB and 122 → 22 ms for two chains of 1AON, where DockQ v2 takes 32 and 131 ms. The comparison with DockQ v2 (`validation/run_dockq.py`, 924 interfaces) gives the same values before and after. Scored on the 1,909 PDB-format files of the sample against a copy with noise, with automatic chain mapping (997 complexes, 8,085 interfaces), every count, chain pairing and quality class is the same and the scores differ by at most 5e-15, which is also how much two runs of the old code differ from each other.
- **The neighbour search behind secondary structure, lDDT, DockQ and the ligand pose checks is faster; results are unchanged.** The grid that finds nearby atoms looked its cells up with the standard library's hash function, which is built to withstand hostile keys and is slow for this use, and it allocated memory on every search. It now uses a simple hash of its own and no allocation per search. From files to result on one core (`validation/run_benchmark_analysis.py`, `results/perf-dockq-chain-atoms` → `results/perf-cell-grid-lookup`, 1CRN / 4HHB / 1AON): secondary structure 0.72 / 8.9 / 100 → 0.67 / 6.9 / 93 ms; all-atom lDDT 1.67 / 46 / 680 → 1.3 / 41 / 617 ms; DockQ for one interface 7.8 / 22 → 4.7 / 18 ms. The atoms are visited in the same order as before, so every result is the same to the last digit: secondary structure, hydrogen bonds and lDDT are identical for the 1,909 PDB-format files of the sample, and so are the ligand pose reports.
- **The README reports the speed of the analyses and of reading many compressed files**, from `validation/run_benchmark_analysis.py` and the new `validation/run_benchmark_many.py`. The latter reads the gzip-compressed files of 2,000 entries on 1 to 64 cores: for `.pdb.gz` files gemmi is about twice as fast as pdbrust at every core count; for `.cif.gz` files pdbrust is 1.2 (one core) to 1.8 (64 cores) times faster than gemmi; `pdbrust::parallel` reads the set 23 to 26 times faster on 64 cores than on one.

### Added
- **`pdbrust::parallel`** (feature `parallel`): `parse_structure_files(paths)` and `map_structure_files(paths, function)` read structure files on the Rayon thread pool and return one result per file, in the order given; a file that fails does not stop the others. Until now the `parallel` feature only pulled in Rayon as a dependency and the library had no parallel code, although it was described as "parallel processing". On 3,909 gzip-compressed PDB and mmCIF files (50.7 million atoms, 128-core machine) reading takes 110.9 s on 1 thread, 15.8 s on 8 (7.0×), 7.7 s on 32 (14.9×) and 14.2 s on 128 (7.8×): past 32 threads it gets slower, which has not been investigated. New example `parallel_parsing`.
- **Pi-stacking and cation-pi interactions** in `LigandInteractionProfile` (`pi_stackings`, `pi_cations`; new types `PiStacking`, `PiStackingKind`, `PiCation`), and **`ligand_interactions_at(chain_id, residue_seq, ins_code)`** for one copy of a ligand (Rust and Python).
- `ligand_quality::is_metal` and `ligand_quality::is_inorganic_cofactor` are exported. `is_metal` is true for every metallic element; it knew 14.
- **Unit cell** (closes #30): `PdbStructure::unit_cell` holds the cell lengths, angles, space group and Z as a new `UnitCell` (Rust and Python, with `volume()`). It is read from the CRYST1 record of PDB files and from `_cell` and `_symmetry` in mmCIF, and written back in both formats; filters and selections keep it. Until now CRYST1 was dropped without notice, which lost the periodic box of simulation structures. On 1,909 PDB and 2,000 mmCIF files the cell agrees with gemmi wherever the file gives one (1,902 and 1,718 files), and the CRYST1 line written is identical to the original line in all 1,902. A cell record without numbers (9 files) gives `None`.
- `Atom::is_alpha_carbon()` (Rust and Python): true for the alpha carbon of a residue, false for a calcium ion, which shares the atom name `CA`.
- **`primary_conformer()`** (Rust and Python): the structure with one position per atom. Where a residue has alternate locations, the conformer with the highest mean occupancy is kept (the first listed on a tie) and the alternate-location code of the kept atoms is cleared; an atom with alternatives but none in the chosen conformer is kept once, at its highest occupancy. Parsing is unchanged and still keeps every alternate location. Checked on 1,909 PDB entries: the 537 with alternate locations keep exactly the atoms a second implementation of the rule (written on gemmi) keeps, no atom is kept twice, and the other 1,372 are returned unchanged. In 201 of the 537 the choice differs from simply taking the first alternate location.
- `MmcifIds` and `parse_mmcif_file_with_ids`, `parse_mmcif_string_with_ids`, `parse_mmcif_reader_with_ids`, `parse_gzip_mmcif_file_with_ids`; Python keyword `author_ids` on `parse_mmcif_file`, `parse_mmcif_string` and `parse_gzip_mmcif_file`. They choose between author and label identifiers when reading mmCIF.

### Fixed
- **mmCIF files are read by the CIF syntax instead of line by line.** The reader split loop rows at spaces and understood only double quotes, so a single-quoted value with a space (`'X-RAY DIFFRACTION'`) became two values and shifted the rest of its row; a value on a continuation line, a text field inside a loop and a `#` comment after a value were misread too. Compared with gemmi on 2,000 mmCIF files, 157,157 of 1,460,838 columns (10.8%) had different values and no file was read identically; now every column of every file is identical (`validation/run_cif.py`). Atoms were not affected (the atom comparison with gemmi is unchanged), but in those 2,000 entries the resolution was missing for 8 and wrong for 1 (6BC9: 13.8 Å instead of 1.8 Å), and 2 entries had the default disulfide length instead of the recorded one. Values are now stored without their quotes, a text field keeps its line breaks, and only the first data block of a file is read (before, later blocks were mixed into the first). Parsing speed is unchanged.
- **Ligand pose checks follow PoseBusters.** Compared with PoseBusters 0.6.5 on 1,802 ligand types of 1,089 PDB entries, the verdict on distance to protein agreed for 79.8%, on volume overlap for 86.6% and on distance to cofactors for 93.5%. Four things were different and are changed:
  - hydrogens are left out of the distance, clash and volume checks (they were counted, which reported clashes PoseBusters does not);
  - `vdw_radius()` and `covalent_radius()` return RDKit's values, which PoseBusters uses, for all 118 elements (for example N 1.60 was 1.55, O 1.55 was 1.52, Zn 2.10 was 1.39, covalent Fe 1.32 was 1.52);
  - cofactors are judged as in PoseBusters: 0.75 × the sum of van der Waals radii for organic cofactors, 0.75 × the sum of covalent radii for inorganic ones (metal ions, halides, sulfate, phosphate, iron-sulfur clusters). The rule was 0.5 × van der Waals radii for 14 metals;
  - the volume overlap follows RDKit's shape model (weights 3, 2, 1 in shells around 0.8 × the radius), not hard spheres.

  With the same input (CONECT records removed, see below) the distance-to-protein verdict and the number of clashing atom pairs now agree for all 1,802 ligand types, the cofactor verdict for 99.6% and the volume overlap verdict for 99.6%; the overlap value is within one percentage point for 98.6% (it was 24.3%). pdbrust still leaves out atom pairs that CONECT records list as bonded, which PoseBusters does not do; as reported by pdbrust the distance verdict agrees for 87.3%.
- **Ligand pose checks no longer slow down with many copies of a ligand.** The volume grid covered the box around every copy of a ligand type at once; the 39 NAG groups of 1Q5B took 1,502 s. Only grid points the ligand reaches are visited now: the 1,802 ligand types take 36 s in total, against 5,402 s.
- **The PDB writer writes TER records** (part of #30). It wrote none, so a file read and written back lost the ends of its chains. A TER record now follows the polymer of each chain: the last residue with ATOM records in a run of atoms with one chain ID, or a terminal cap (such as NH2) bonded to it. The positions are worked out from the atoms. On 1,909 PDB entries read and written back, 12,677 of the 12,679 TER records of the original files are written in the same place and none is added; the two that are missing end chains made only of HETATM residues. Molecules that share a chain ID are not separated. `write_pdb` now documents which records it writes.
- **Analyses use one position per atom where a structure has alternate locations.** RMSD, alignment, lDDT, DockQ, ligand pose checks, secondary structure, `phi_psi_angles()` and `mainchain_hbonds()` now work on the primary conformer (see `primary_conformer()` under Added); until now they saw every alternate location at once, as if both conformers were present together. Parsing, writing, filtering, selections and `quality_report()` still see every alternate location. On 533 single-model PDB entries with alternate locations, each analysis now gives the same result on the structure as read and on its primary conformer; before, all-atom lDDT differed for 196 entries, DockQ for 94 of 254 multi-chain entries, ligand pose checks for 44 of 486 entries with ligands, the secondary-structure string for 15, and C-alpha RMSD failed for 414 of 527 protein entries. Agreement with mkdssp is unchanged (99.92% of residues; 10 more residues agree, none fewer), and the DockQ and lDDT comparisons are identical.
- **Residue-level descriptors count each residue once where a structure has alternate locations.** `count_ca_residues()`, `aa_composition()` and the ratios built on it, `missing_residue_ratio()`, `radius_of_gyration()`, `max_ca_distance()`, `secondary_structure_ratio()`, `compactness_index()`, `ca_density()`, `ca_bounding_box()`, `distance_matrix_ca()`, `contact_map_ca()`, `b_factor_mean_ca()`, `b_factor_profile()` (with `flexible_residues()` and `rigid_residues()`) and `structure_descriptors()` now work on the primary conformer. Until now a residue whose alpha carbon has two alternate locations was counted twice, so the CA distance matrix had more rows than there are residues. On 533 single-model PDB entries with alternate locations, the residue count was wrong for 414 and is now right for all of them. `distance_matrix_ca()` rows now correspond to `primary_conformer().get_ca_coords(None)`. The per-atom B-factor statistics (`b_factor_mean()`, `b_factor_min()`, `b_factor_max()`, `b_factor_std()`, `normalize_b_factors()`, `b_factor_percentile()`), `distance_matrix()`, `contact_map()` and `num_atoms` still cover every atom in the file.
- **`b_factor_profile()` returns residues with insertion codes in file order.** Residues that share a number (60, 60A, 60B ...) came out in an arbitrary order that could change from run to run.
- **A calcium ion is no longer taken for an alpha carbon.** Both have the atom name `CA`. `count_ca_residues()`, `aa_composition()`, the radius of gyration and the other CA-based descriptors, `get_ca_coords()`, `get_ca_atoms()`, `keep_only_ca()`, the CA-only quality check, and the `CaOnly` and `Backbone` selections of RMSD, alignment and lDDT now leave calcium ions out. The ion is recognised by its element, or by its residue name `CA` where the file has no element column. On 1,629 single-model PDB entries, the residue count differed from gemmi's for the 91 entries with calcium ions (457 ions) and now agrees for all. The selection `name CA` still returns every atom with that name.
  - **RMSD and alignment** counted an atom once per alternate location, so comparing a structure with alternate locations against one without failed with `AtomCountMismatch`.
  - **Ligand pose checks** reported clashes and overlap with conformers that are not occupied at the same time.
  - **DockQ** counted contacts and clashes through every conformer, and took the first listed position for backbone atoms.
  - **lDDT and secondary structure** took the first listed position; they now take the conformer with the highest occupancy.
  - **Expect results to change for structures with alternate locations** (about 28% of PDB entries); structures without them are unaffected.
- **lDDT: all-atom and backbone scores follow the definition, and agree with OpenStructure.** On 396 pairs of NMR models, all-atom lDDT is within 0.005 of OpenStructure 2.12.0 for 393 pairs (3 before; scores were 0.05 too low on average). C-alpha lDDT, the default of `lddt_to`, already agreed and is unchanged for structures with the same residues.
  - **Hydrogens are not scored.** They were, which lowered all-atom scores for any structure with hydrogens.
  - **Pairs of atoms in the same residue are not scored.** They were, which affected all-atom and backbone lDDT. `num_pairs` is smaller accordingly.
  - **Symmetric atoms** (ASP OD1/OD2, GLU OE1/OE2, PHE and TYR ring atoms, LEU CD1/CD2, VAL CG1/CG2, ARG NH1/NH2) are accepted under either naming, so a flipped ring or carboxylate is no longer counted as an error.
  - **The terminal OXT is left out**, as in OpenStructure; predicted models usually lack it.
  - **Atoms are paired by chain, residue number, insertion code and atom name** instead of position in the file. A model whose atoms are in another order was scored against the wrong atoms; a model with a different number of atoms gave `AtomCountMismatch`. Now a reference atom the model lacks counts as not kept, and atoms only in the model are ignored. **`lddt_to` and `per_residue_lddt_to` no longer fail when the atom counts differ**; they fail with `NoAtomsSelected` when no atom corresponds. If the chains are named differently in the two structures they are paired in order of appearance.
  - Only the first position of an atom is used (first alternate location, first model).
  - **Expect all-atom and backbone lDDT values to change**, mostly upwards. Modified residues are scored with all their atoms, where OpenStructure scores them as their standard parent.
- **DockQ: agreement with DockQ v2, four bugs fixed.** On 900 decoys of 300 native interfaces scored with the same chain correspondence, the DockQ score is within 0.01 of DockQ 2.1.3 for all 900 (706 before) and the quality class is the same for all 900 (843 before). The decoys are rigid-body moves of native chains, not docking predictions.
  - **LRMSD for two chains of equal size** superposed on the first chain; DockQ v2 uses the second. LRMSD depends on which chain is superposed, so values were off by up to 16.5 Å. **Expect LRMSD and DockQ to change for interfaces between chains with the same number of residues** (every homodimer).
  - **Insertion codes were ignored**, so residues such as 52 and 52A were treated as one residue; fnat, iRMSD and the contact counts were wrong for chains that have them (antibodies, proteases).
  - **LRMSD needed the same atoms in the same order in model and native** and otherwise gave no value, which lowered the DockQ score. Atoms are now paired by residue and atom name.
  - **Automatic chain mapping could not tell identical chains apart** and paired them in file order. `dockq_to` now scores every pairing of chains with equivalent sequences and keeps the best, as DockQ v2 does; on DockQ's 1A2K example the total goes from 0.335 to DockQ v2's 0.653. **Expect higher scores for homo-oligomers whose chains are listed in a different order in the model.** This is slower when there are many equivalent chains (1.4 s instead of 0.5 s for a hetero-octamer with two sets of four identical chains); above 5,000 pairings the sequence-based mapping is used as before. An explicit mapping is unaffected, and `find_chain_mapping` still returns the sequence-based mapping.
  - Residues are taken in file order instead of sorted by residue number.
- **Secondary structure (DSSP): closer agreement with mkdssp, and five bugs fixed.** On 549 PDB entries (493,214 residues) compared with mkdssp 4.6.1, per-residue agreement rose from 97.48 % to 99.92 % for all nine codes and from 99.66 % to 99.94 % for three states; for NMR entries from 75.4 % to 99.93 % and from 86.9 % to 99.95 %.
  - **Water, ions and ligands are no longer assigned.** They were given the code C and counted, so `coil_fraction` was too high and `helix_fraction` and `sheet_fraction` too low for any structure with water (in the comparison set, 125,114 such "residues" on top of 493,214 real ones). Only residues with a C-alpha in a peptide chain are assigned now. **Expect fractions, `len()` and `secondary_structure_string()` to change for structures that contain water or ligands.**
  - **Only the first model of an ensemble is assigned.** Atoms of all models were merged into one set of residues.
  - **Polyproline (P) is assigned.** The dihedral angles used internally had the wrong sign, so the polyproline test never matched; the stretch length is now three residues, as in mkdssp. `pdbrust::dssp::calculate_dihedral` now returns angles with the IUPAC sign. `phi_psi_angles()` already corrected for it and is unchanged.
  - **The amide hydrogen is always placed from the previous residue's C=O**, as mkdssp does, even when the file contains hydrogens. Structures with explicit hydrogens (NMR, some X-ray and EM) gave different results from the same structure without them.
  - **Backbone H-bonds between the last residue of one chain and the first of the next were never tested**, which lost β-bridges at chain ends (1HSG: residues 2 and 3 of chain B).
  - Residues are taken in file order instead of sorted by residue number, bends are not assigned across a chain break, and backbone angles are computed across a gap in residue numbers when the residues are bonded.
  - The same changes apply to `mainchain_hbonds()` and `phi_psi_angles()`, which no longer list water and ligands.
- **mmCIF: SEQRES for every copy of a chain.** The mmCIF reader produced one SEQRES record per entity and attached it to the last chain of that entity, so in an entry with several copies of a chain (any homo-oligomer) only one copy had a sequence and `get_sequence` returned nothing for the others. Every chain now gets its record. Compared with the PDB-format file of the same entry on 1,902 entries with SEQRES records, chains and sequences are now identical for all of them (the set of chains matched for 1,069 of 1,909 before).
- **mmCIF: multi-model files fill `models`.** The mmCIF reader ignored `_atom_site.pdbx_PDB_model_num`, so `models` was always empty and `has_multiple_models()` was false for NMR ensembles read from mmCIF (`num_models()` returned 1, and `quality_report()` treated them as single-model). Atoms are now grouped per model as the PDB reader does; writing such a structure back keeps the model numbers. `atoms` is unchanged, and single-model files still leave `models` empty. Checked against gemmi on 2,000 PDB entries: the model count differed for 283 mmCIF files before and for none now.
- **mmCIF: disulfide bonds are read from `_struct_conn`.** RCSB mmCIF files list disulfides as `_struct_conn` rows with `conn_type_id` `disulf`; the reader only looked at `_struct_disulfid`, so every RCSB mmCIF file reported no disulfide bonds (`has_ssbonds` was false). This also means disulfides written by `write_mmcif` now survive a read back. Bond lengths come from `pdbx_dist_value` (previously the reader parsed the symmetry column and always fell back to 2.04 Å), and insertion codes and symmetry operators are kept. A bond listed in both categories is counted once.
- **Secondary structure (DSSP) now agrees with mkdssp.** On 40 PDB entries, per-residue agreement with mkdssp 4.6.1 rose from 62.0 % to 99.5 % (three states) and from 54.5 % to 97.6 % (all eight codes); no entry got worse. Before, β-sheets were often missed entirely (crambin, 1CRN, had none) and spurious π-helices were reported. Fixes:
  - The virtual amide hydrogen is placed along the previous residue's C=O direction (Kabsch & Sander), not along the C→N bond.
  - β-bridge patterns: the second antiparallel pattern was missing (its place taken by shifted copies of the first, which paired the wrong residues), and both parallel patterns tested the H-bonds in the wrong direction.
  - Helices need two consecutive n-turns and start one residue after the first turn; single turns are T, not G. Turns cover the residues inside the turn.
  - Beta ladders are joined across β-bulges, and the mkdssp precedence of E/B, H, G and I is followed.
  - Chain breaks are detected from the C–N peptide-bond distance (2.5 Å), as in mkdssp.
- **Backbone H-bond network (`mainchain_hbonds`) uses the corrected hydrogen position.** It now recovers 99.5 % of the backbone H-bonds mkdssp reports (54.6 % before), with a median energy difference of 0.03 kcal/mol (1.14 before). Expect substantially more H-bonds than 0.7.1 reported.

## [0.7.1] - 2026-09-16

A hardening release: it fixes bugs that could crash the parser or silently give wrong results when reading and writing PDB and mmCIF files. The Rust API has no breaking changes. Three changes can affect existing code:

- **Python 3.10 or newer is required.** Python 3.9 reached end of life; on Python 3.9, `pip` keeps installing 0.7.0.
- **The PDB writer returns an error for values the PDB format cannot hold** (for example chain IDs longer than one character, which are common in large mmCIF structures). Python raises `ValueError`. 0.7.0 wrote a corrupted file instead. Write such structures as mmCIF.
- **Results change where 0.7.0 was wrong**, for example full multi-line titles, SSBOND symmetry operators, and title and resolution read from mmCIF files. Pipelines that compare against output from 0.7.0 may see differences.

### Security
- **Python bindings: upgrade PyO3 0.27 → 0.29 and rust-numpy 0.27 → 0.29**
  - Fixes RUSTSEC-2026-0176 (out-of-bounds read in `PyList`/`PyTuple` iterators' `nth`/`nth_back`) and RUSTSEC-2026-0177 (missing `Sync` bound on `PyCFunction::new_closure` closures)
  - pdbrust's bindings don't call the affected APIs; this upgrade itself doesn't change the Python API or results

### Fixed
- **PDB files written by pdbrust were misread by other tools**
  - Element symbols were written to columns 73–74 instead of 77–78, and atom names were left-aligned. Readers such as gemmi therefore read alpha carbons (`CA`) as calcium and misassigned or lost many other elements. pdbrust itself lost element symbols when re-reading its own output.
  - Atom names now follow the PDB alignment convention: names of one-letter elements start in column 14, and names of two-letter elements start in column 13.
  - Residue names are right-justified, element symbols are in columns 77–78, and an empty chain ID is written as a blank column.
- **SSBOND records** are now written in the standard column layout (previously misaligned) and before the coordinate records. The parser now reads symmetry operators from columns 60–65 and 67–72; previously `1555` was read as `15`.
- **mmCIF writer** now quotes values when needed. Previously a blank or empty chain ID shifted the columns, which corrupted coordinates when the file was read back.
  - Titles containing double quotes are now written with single quotes, and the reader strips either quote style. Previously the writer replaced `"` with `'`, altering the title.
- **PDB parser robustness**: files that previously crashed the parser or failed to load now parse.
  - No panics on short or non-ASCII lines, including REMARK lines with no text such as `REMARK   2` ([#16](https://github.com/HFooladi/pdbrust/pull/16), thanks to @kyclark). Columns are counted in characters, so a non-ASCII character no longer shifts the fields that follow it.
  - Bytes that are not valid UTF-8 (e.g. Latin-1 text in older files) are replaced instead of failing the whole file.
  - Unnumbered REMARK lines, such as GROMACS' `REMARK    GENERATED BY TRJCONV`, are kept as free text (number 0) instead of aborting the parse.
  - Blank occupancy and B-factor fields default to 1.0 and 0.0, as missing fields already did.
  - Hybrid-36 atom serial numbers, residue numbers and CONECT serials (used above 99,999 atoms or 9,999 residues) are decoded.
  - MODEL lines such as `MODEL 1`, or with a blank number, now get the correct (or a sequential) model number. Previously all such models were numbered 1.
  - CONECT records without bonded atoms are skipped, and SSBOND records with blank symmetry fields get the identity operator, instead of aborting the parse.
- **Multi-line TITLE records** are now read completely. Previously only the last continuation line was kept, which truncated the title of 528 of 934 randomly sampled PDB entries.
- **SEQRES serial numbers of 100 and above** are now read correctly, from columns 8–10.
- **PDB writer, large structures**: atom serial numbers above 99,999 and residue numbers above 9,999 are written in hybrid-36 (ATOM/HETATM, CONECT, SSBOND), as gemmi and cctbx do. Previously they overflowed their columns and corrupted the rest of the line.
- **PDB writer, values the format cannot hold**: chain IDs longer than 1 character, residue names longer than 3, atom names longer than 4, element symbols longer than 2, and numbers beyond the hybrid-36 range now return an error (`ValueError` in Python) before anything is written, instead of producing a corrupted file. Write such structures as mmCIF.
- **PDB writer, TITLE and SEQRES**: long titles are wrapped into continuation records, and SEQRES residues are written 13 per line with right-justified names, so no line exceeds 80 columns. Previously, structures read from mmCIF produced a single very long SEQRES line.
- **mmCIF reader lost single-value items**: title, resolution, unit cell and every other single-value item after the first `loop_` were dropped for real wwPDB files. In a random sample of 1,000 entries, the title was missing for 999 and the resolution for 931. They are now read, including values on the line after their tag and `;`-delimited text fields; `?` and `.` are treated as unknown/inapplicable.
  - A text field right after the atom table could be misread as atom data and fail the whole parse (1 of the 1,000 sampled entries).
- **Resolution of cryo-EM mmCIF entries** is now read from `_em_3d_reconstruction.resolution`.
- **SEQRES read from mmCIF**: records now follow the entity order of the file (previously random from run to run), use the correct chain ID when `_struct_asym` is written as single-value items, and no longer include spurious records made from misread text.
- **Python source distribution**: the sdist build failed because of a file clash between the library and the Python bindings, so releases shipped wheels only, and `pip install pdbrust` could not build from source on platforms without a pre-built wheel. The sdist now builds, CI installs from it to check it works, and it is published alongside the wheels.
- **Async downloads to files** (`download_to_file_async`, `download_multiple_to_files_async`, feature `rcsb-async`) could return before the file was completely written, so reading the file right away could give a truncated structure, and an error writing the end of the file (e.g. a full disk) was lost and the call reported success. They now return once the file is fully written and report write errors.

### Added
- **RCSB search and download in Linux Python wheels** ([#8](https://github.com/HFooladi/pdbrust/issues/8)): Linux wheels were built without the `rcsb` feature because of OpenSSL cross-compilation problems. They now include it, as the macOS and Windows wheels do. This also fixes `from pdbrust import *`, which raised `AttributeError` on Linux.
- **Python 3.14 wheels** for Linux, macOS and Windows. The bindings are tested in CI on Python 3.10 and 3.14.
- **Python: file functions accept path objects**: `parse_*_file`, `write_*_file`, `PdbStructure.to_file` and `download_to_file` accept `pathlib.Path` (any `os.PathLike`) as well as `str`.
- **Molecular inventory** — one-call breakdown of structure contents
  - `structure.molecular_inventory()` → `MolecularInventory` with per-chain and per-ligand details
  - `ChainInventory` with chain type (Protein, NucleicAcid, Mixed, Water, Other), residue counts, atom counts
  - `LigandInfo` with name, chain, residue sequence, atom count (ions excluded)
  - Global counts: protein/nucleic/water/het atoms, protein/nucleic chain counts, water molecules
  - Pretty-print via `Display` trait (`println!("{}", inv)`)
  - No feature flags required — works on any `PdbStructure`
  - Full Python bindings: `MolecularInventory`, `ChainInventory`, `ChainType`, `LigandInfo`

### Changed
- **HTTPS for RCSB access uses rustls instead of native-tls/OpenSSL**: building or running pdbrust with the `rcsb` feature no longer needs OpenSSL. Certificates are checked against the operating system's certificate store plus Mozilla's bundled root certificates, so custom or corporate CAs installed in the system store keep working.
- **Python: file errors raise specific exceptions**: a missing file raises `FileNotFoundError` (and other I/O failures their matching `OSError` subclass, e.g. `PermissionError`) instead of a generic `OSError`. These are subclasses of `OSError`/`IOError`, so existing `except IOError:` or `except OSError:` handlers keep working.
- `write_pdb_file` now writes through a buffer, which is faster for large structures, and reports write errors instead of losing them when the file is closed.
- **README polished for consistency**
  - All example sections now use uniform `#### Rust` / `#### Python` subheaders
  - Added missing Python examples for Filter, Descriptors, Geometry, RCSB Download, Gzip
  - Added Molecular Inventory section with Rust + Python examples
  - Added "From Source" installation instructions for both Rust and Python
  - Reordered examples into logical flow (Inventory → Filter → Selection → Descriptors → B-factor → DSSP → Geometry → DockQ → RCSB → Gzip)
  - Replaced bloated Common Workflows section with compact Example Files table

### Removed
- **Python 3.9 support**: Python 3.9 reached end of life on 31 October 2025. The package now requires Python 3.10 or newer, and `pip` on Python 3.9 keeps installing pdbrust 0.7.0.

### Internal
- Centralized `classify` module for consistent molecular classification (`is_standard_amino_acid`, `is_standard_nucleotide`, `is_water`, `COMMON_IONS`)
- `Cargo.lock` is committed, so the minimum supported Rust version (1.85) is tested with compatible dependencies. CI also checks each feature on its own, builds and tests the Python bindings, and builds the sdist.
- New tests: property tests that the PDB parser never panics, PDB and mmCIF round trips, and Python tests that check files written by pdbrust with gemmi.

## [0.7.0] - 2026-02-13

### Added
- **DockQ v2 interface quality assessment** (`dockq` feature)
  - Standard metric for CAPRI/CASP-multimer protein-protein interface evaluation
  - `dockq_to(native)` - Compute DockQ with automatic chain mapping
  - `dockq_to_with_options(native, options)` - Compute with custom options
  - `find_chain_mapping(model, native)` - Auto-detect chain correspondence via sequence alignment
  - `calculate_interface_dockq(model, native, chains, options)` - Score specific interfaces
  - Needleman-Wunsch sequence alignment for chain and residue matching
  - Interface contact detection (fnat, fnonnat, F1)
  - Interface RMSD (iRMSD) with Kabsch superposition of interface backbone atoms
  - Ligand RMSD (LRMSD) after receptor alignment
  - DockQ formula: (fnat + 1/(1+(iRMSD/1.5)^2) + 1/(1+(LRMSD/8.5)^2)) / 3
  - Quality classification: Incorrect (<0.23), Acceptable (0.23-0.49), Medium (0.49-0.80), High (>=0.80)
  - Multi-interface support with contact-weighted averaging
  - Automatic chain permutation search (optimal for <=8 chains, greedy for larger)
  - `DockQResult`, `InterfaceResult`, `DockQOptions`, `DockQQuality` types
  - 21 integration tests + unit tests in each submodule
  - `dockq_demo.rs` example
- **Python bindings for DockQ v2**: `DockQResult`, `InterfaceResult`, `DockQQuality`, `DockQOptions`, `ChainMappingStrategy` types and `dockq_to()`/`dockq_to_with_options()` methods on `PdbStructure`
  - `dockq_demo.py` Python example
- **Ligand pose quality validation** (`ligand-quality` feature)
  - PoseBusters-style geometry checks for protein-ligand complexes
  - `ligand_pose_quality(ligand_name)` - Validate a specific ligand's geometry
  - `all_ligand_pose_quality()` - Validate all ligands in structure
  - `get_ligand_names()` - List all ligand residue names
  - VDW radii-based clash detection with 0.75 × sum(vdW radii) threshold
  - Grid-based volume overlap calculation with 7.5% threshold
  - Cofactor clash detection with metal coordination support (more permissive thresholds)
  - CONECT record handling for covalent ligands (excludes bonded pairs from clash detection)
  - Water molecule exclusion (HOH, WAT, H2O, DOD)
  - `LigandPoseReport` with comprehensive validation results:
    - `min_protein_ligand_distance` - Closest approach in Angstroms
    - `clashes` - List of `AtomClash` with severity scoring
    - `protein_volume_overlap_pct` - Percentage of ligand volume overlapping protein
    - `passes_distance_check`, `passes_overlap_check`, `is_geometry_valid` - Pass/fail verdicts
  - `AtomClash` struct with protein/ligand atom details, distance, expected minimum, severity
  - Van der Waals radii table (Bondi/Alvarez radii for ~30 elements)
  - Covalent radii table (Cordero radii for metal coordination)
  - Helper functions: `vdw_radius()`, `covalent_radius()`, `is_metal()`
  - Full Python bindings: `PyLigandPoseReport`, `PyAtomClash` classes
  - New feature flag: `ligand-quality` (included in `analysis` feature group)

- **LDDT (Local Distance Difference Test) calculation** (`geometry` feature)
  - `lddt_to()` - Calculate LDDT score to a reference structure (superposition-free)
  - `lddt_to_with_options()` - LDDT with custom atom selection and options
  - `per_residue_lddt_to()` - Per-residue LDDT scores for quality analysis
  - `per_residue_lddt_to_with_options()` - Per-residue LDDT with custom options
  - `LddtOptions` struct with configurable `inclusion_radius` (default: 15.0 Å) and `thresholds` (default: [0.5, 1.0, 2.0, 4.0] Å)
  - `LddtResult` struct with global score (0.0-1.0), per-threshold scores, pair counts
  - `PerResidueLddt` struct for identifying poorly modeled regions
  - Same metric used by AlphaFold (pLDDT) and CASP evaluations
  - Translation and rotation invariant (superposition-free)
  - Full Python bindings: `LddtOptions`, `LddtResult`, `PerResidueLddt` classes

- **AlphaFold/pLDDT confidence score support** (`descriptors` feature)
  - `is_predicted()` - Detect AlphaFold/ESMFold predicted structures from metadata or B-factor patterns
  - `plddt_mean()` - Mean pLDDT confidence score across the structure
  - `plddt_scores()` - Raw pLDDT values (B-factors interpreted as confidence)
  - `per_residue_plddt()` - Per-residue pLDDT with confidence categories (VeryHigh >90, Confident 70-90, Low 50-70, VeryLow <50)
  - `low_confidence_regions(threshold)` - Identify disordered/uncertain regions
  - `high_confidence_regions(threshold)` - Identify well-predicted regions
  - `plddt_distribution()` - Fraction of residues in each confidence category
  - `ResiduePlddt` struct with `is_confident()`, `is_disordered()` helper methods
  - `ConfidenceCategory` enum with `is_reliable()`, `needs_caution()` methods
  - Full Python bindings: `PyConfidenceCategory`, `PyResiduePlddt` classes

- **Phi/Psi dihedral angles and Ramachandran analysis** (`descriptors` + `dssp` features)
  - `phi_psi_angles()` - Backbone dihedral angles (φ, ψ, ω) for all residues
  - `ramachandran_outliers()` - Identify residues with strained conformations
  - `ramachandran_statistics()` - Favored/allowed/outlier fractions for structure validation
  - `cis_peptide_bonds()` - Detect cis peptide bonds (ω ≈ 0°)
  - `ResidueDihedrals` struct with phi, psi, omega angles and Ramachandran classification
  - `RamachandranRegion` enum: Core, Allowed, Generous, Outlier, Glycine, Proline, PrePro
  - `RamachandranStats` with favored_fraction, allowed_fraction, outlier_fraction, cis counts
  - Proper IUPAC sign convention for dihedral angles
  - Full Python bindings: `PyRamachandranRegion`, `PyResidueDihedrals`, `PyRamachandranStats`

- **Hydrogen bond network API** (`descriptors` + `dssp` features)
  - `mainchain_hbonds()` - All backbone hydrogen bonds with energy and geometry
  - `hbonds_for_residue(chain, resid)` - H-bonds donated/accepted by specific residue
  - `hbond_statistics()` - Network analysis (total, intra-helical, beta-sheet, turns, long-range)
  - `MainchainHBond` struct with donor/acceptor info, energy (kcal/mol), N-O distance
  - `HBondType` classification: IntraHelical, BetaSheet, Turn, LongRange, InterChain
  - `ResidueHBonds` with donated and accepted H-bond lists
  - `HBondStats` with counts by type and mean energy
  - H-bond classification based on sequence separation and chain identity
  - Full Python bindings: `PyHBondType`, `PyMainchainHBond`, `PyResidueHBonds`, `PyHBondStats`

- **Protein-ligand interaction analysis** (`descriptors` feature)
  - `binding_site(ligand_name, distance)` - Contact residues within distance of ligand
  - `ligand_interactions(ligand_name)` - Full interaction profile with H-bonds, salt bridges, hydrophobic contacts
  - `all_ligand_interactions()` - Analyze all ligands in structure
  - `BindingSite` with contact residues sorted by distance, ligand info
  - `LigandInteractionProfile` with categorized interactions and `total_interactions()`, `has_interactions()` methods
  - `ContactResidue` with min_distance and contact count
  - `ProteinLigandHBond` with donor/acceptor atoms and distance
  - `SaltBridge` with charged residue and ligand atom info
  - `HydrophobicContact` with non-polar atom contacts
  - Detection thresholds: H-bonds ≤3.5Å, salt bridges ≤4.0Å, hydrophobic ≤4.0Å
  - Full Python bindings: `PyBindingSite`, `PyLigandInteractionProfile`, `PyContactResidue`, `PyProteinLigandHBond`, `PySaltBridge`, `PyHydrophobicContact`

### Changed
- Updated PyO3 to 0.27 and numpy to 0.27
- `analysis` feature now includes `dockq` and `ligand-quality` features

### Fixed
- Security fix: updated PyO3 to address RUSTSEC-2025-0020

## [0.6.0] - 2025-01-21

### Added
- **B-factor (temperature factor) analysis** (`descriptors` feature)
  - `b_factor_mean()` - Mean B-factor across all atoms
  - `b_factor_mean_ca()` - Mean B-factor for CA atoms only
  - `b_factor_min()`, `b_factor_max()` - Min/max B-factor values
  - `b_factor_std()` - Standard deviation of B-factors
  - `b_factor_profile()` - Per-residue B-factor statistics (ResidueBFactor struct)
  - `flexible_residues(threshold)` - Identify mobile/disordered regions (B > threshold)
  - `rigid_residues(threshold)` - Identify well-ordered regions (B < threshold)
  - `normalize_b_factors()` - Z-score normalization for cross-structure comparison
  - `b_factor_percentile(atom_serial)` - Get percentile rank of atom's B-factor
  - B-factor fields (mean, mean_ca, min, max, std) added to `StructureDescriptors`
  - Full Python bindings: `ResidueBFactor` class with all statistics
- **Async RCSB Downloads** (`rcsb-async` feature)
  - `download_multiple_async()` for concurrent bulk downloads with rate limiting
  - `download_structure_async()`, `download_pdb_string_async()`, `download_to_file_async()` for single async downloads
  - `AsyncDownloadOptions` for controlling concurrency (max_concurrent), rate limiting (rate_limit_ms), timeout, and retries
  - Preset options: `conservative()` (2 concurrent, 500ms delay) and `fast()` (20 concurrent, 25ms delay)
  - Builder pattern: `.with_max_concurrent()`, `.with_rate_limit_ms()`, `.with_timeout_secs()`, `.with_retries()`
  - Python bindings: `download_multiple()` function with `AsyncDownloadOptions` and `DownloadResult` types
  - Uses tokio for async runtime and futures for concurrent execution
  - Automatic retry with exponential backoff on transient failures
- **DSSP 4-like secondary structure assignment** (`dssp` feature)
  - Implements Kabsch & Sander algorithm with DSSP 4 updates (Hekkelman et al., 2025)
  - 9-state classification: H (α-helix), G (3₁₀-helix), I (π-helix), P (κ-helix/PPII), E (extended strand), B (β-bridge), T (turn), S (bend), C (coil)
  - `assign_secondary_structure()` returns full `SecondaryStructureAssignment` with per-residue details
  - `secondary_structure_string()` returns compact string representation (e.g., "HHHHEEEECCCC")
  - `secondary_structure_composition()` returns (helix_fraction, sheet_fraction, coil_fraction)
  - H-bond detection using Kabsch-Sander electrostatic energy model
  - PPII/κ-helix detection using backbone dihedral angles (φ = -75° ± 29°, ψ = +145° ± 29°)
  - Full Python bindings with `SecondaryStructure`, `ResidueSSAssignment`, `SecondaryStructureAssignment` classes
  - Iterator and indexing support for residue assignments in Python
- **PyMOL/VMD-style selection language** (`filter` feature)
  - `select()` method for flexible atom selection using familiar syntax
  - Supports: `chain A`, `name CA`, `resname ALA`, `resid 50`, `resid 1:100`, `element C`
  - Keywords: `backbone`, `protein`, `nucleic`, `water`, `hetero`, `hydrogen`, `all`
  - Numeric comparisons: `bfactor < 30.0`, `occupancy >= 0.5`
  - Boolean operators: `and`, `or`, `not`, parentheses for grouping
  - Examples: `chain A and name CA`, `(chain A or chain B) and bfactor < 30.0`
  - `validate_selection()` for syntax checking without execution
- **mmCIF writing support**
  - `write_mmcif_file()` for writing structures to mmCIF format files
  - `write_mmcif_string()` for writing to strings
  - `write_mmcif()` for writing to any `Write` implementor
  - `write_gzip_mmcif_file()` for compressed output (`gzip` feature)
  - Proper ATOM/HETATM record distinction based on residue type
  - Support for SEQRES (sequence) and SSBOND (disulfide bonds) categories
  - Full Python bindings: `write_mmcif_file()`, `write_mmcif_string()`, `write_gzip_mmcif_file()`

### Changed
- `analysis` feature now includes `dssp` feature
- **Python 3.13 support** - Pre-built wheels now available for Python 3.9-3.13 (closes #9)

## [0.5.0] - 2025-01-12

### Added
- **Distance matrix and contact map calculations** (`geometry` feature)
  - `distance_matrix()` for all-atom pairwise distance calculations
  - `distance_matrix_ca()` for CA-only distance matrix
  - `contact_map(threshold)` for all-atom contact detection
  - `contact_map_ca(threshold)` for CA contact maps
  - Returns efficient numpy arrays in Python bindings
- **RMSD calculation and structure superposition** (`geometry` feature)
  - `rmsd_to()` for RMSD calculation between structures
  - `align_to()` for structure superposition using Kabsch algorithm
  - `per_residue_rmsd_to()` for per-residue RMSD analysis
  - `AlignmentResult` with RMSD, rotation matrix, and translation vector
  - `PerResidueRmsd` for flexibility analysis
- **Python bindings for geometry features**
  - Full numpy integration for distance matrices and contact maps
  - Structure alignment returns (aligned_structure, AlignmentResult) tuple

### Changed
- **Platform-specific Python builds**
  - Linux wheels built with `core` features (without RCSB) to avoid OpenSSL cross-compilation issues
  - macOS and Windows wheels built with `full` features (including RCSB)
  - All other features (parsing, filtering, descriptors, geometry, numpy) work on all platforms
- Updated dependencies

### Fixed
- Linux wheel builds now work reliably without OpenSSL dependency issues

### Notes
- v0.4.0 and v0.4.1 were skipped (accidentally published during CI debugging)

## [0.3.0] - 2025-01-04

### Added
- **Gzip decompression support** (`gzip` feature)
  - `parse_gzip_pdb_file()` for compressed PDB files (`.pdb.gz`, `.ent.gz`)
  - `parse_gzip_mmcif_file()` for compressed mmCIF files (`.cif.gz`)
  - `parse_gzip_structure_file()` with automatic format detection
  - Reader-based variants for streaming: `parse_gzip_pdb_reader()`, `parse_gzip_mmcif_reader()`
  - Handles PDB archive naming conventions (e.g., `pdb1ubq.ent.gz`)
- **Full PDB archive benchmark example** (`examples/full_pdb_benchmark.rs`)
  - Parallel processing of large datasets with Rayon
  - Detailed error categorization and failure logging
  - Comprehensive timing statistics (mean, median, P99, throughput)
  - Progress reporting with ETA for long-running operations

### Changed
- Updated `full` feature to include `gzip` support

### Validated
- **Full PDB Archive Benchmark**: Successfully parsed 230,655 structures with 100% success rate
  - 2,057,302,767 total atoms processed
  - 92 structures/second throughput (parallel processing)
  - Zero parsing failures across entire RCSB PDB mirror

## [0.2.0] - 2025-01-02

### Added
- **mmCIF format support** with automatic format detection
  - `parse_mmcif_file()` for explicit mmCIF parsing
  - `parse_structure_file()` with auto-detection based on content
  - Full support for `_atom_site`, `_entity_poly_seq`, `_struct_disulfid` categories
- **Filter module** (`filter` feature)
  - Fluent API for structure filtering: `remove_ligands()`, `keep_only_chain()`, `keep_only_ca()`, `keep_only_backbone()`
  - Cleaning operations: `normalize_chain_ids()`, `reindex_residues()`, `center_structure()`
  - Coordinate extraction: `get_ca_coords()`
- **Descriptors module** (`descriptors` feature)
  - Geometric descriptors: `radius_of_gyration()`, `max_ca_distance()`, `ca_density()`, `compactness_index()`
  - Composition analysis: `aa_composition()`, `hydrophobic_ratio()`, `glycine_ratio()`, `polar_ratio()`
  - Secondary structure estimation: `secondary_structure_ratio()`
  - Combined descriptor extraction: `structure_descriptors()`
- **Quality module** (`quality` feature)
  - Structure quality assessment: `quality_report()`
  - Quality checks: `has_altlocs()`, `has_multiple_models()`, `has_ca_only()`, `has_hydrogens()`
  - Resolution parsing from REMARK 2
  - Analysis readiness evaluation: `is_analysis_ready()`
- **Summary module** (`summary` feature)
  - Unified structure summaries combining quality and descriptors
  - Batch processing: `batch_summarize()`
  - CSV export: `summaries_to_csv()`
- **RCSB PDB integration** (`rcsb` feature)
  - Search API with query builder: `SearchQuery`, `rcsb_search()`
  - Structure download: `download_structure()`, `download_pdb_string()`
  - Multiple download: `download_multiple()`
  - Support for both PDB and mmCIF formats
- **Comprehensive documentation**
  - `guide` module with detailed usage examples
  - `docs/GETTING_STARTED.md` quick start guide
  - Example programs for common workflows

### Changed
- Reorganized module structure for feature-gated components
- Enhanced error types with more detailed context

## [0.1.0] - 2024-12-26

### Added
- Initial release
- Complete PDB file parsing support
  - ATOM/HETATM records
  - MODEL/ENDMDL records
  - SEQRES records
  - CONECT records
  - SSBOND records
  - REMARK records
  - HEADER and TITLE metadata
- Utility functions for structure analysis
  - Chain identification
  - Residue sequence extraction
  - Connectivity analysis
  - Model-based structure organization
  - Disulfide bond analysis
- Comprehensive error handling
- Property-based testing
- Performance benchmarks
- Optional parallel processing support
- Optional geometric analysis support
