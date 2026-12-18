"""Compare pdbrust's protein-ligand interactions with PLIP.

For each entry, pdbrust writes the primary conformer to a PDB file, which is
put into the numbering PLIP uses (`plip_input.py`: no hydrogens, consecutive
serial numbers), so both tools see the same atoms and PLIP's atom numbers can
be turned into atom names. PLIP analyses the file and reports its binding
sites. A site is compared when its ligand is one residue with at least
`--min-atoms` non-hydrogen atoms; pdbrust analyses the same residue
(`ligand_interactions_at`). Entries with one model are used.

Compared, per interaction type, for the standard amino acids of the protein:

- hydrogen bonds: protein residues involved, and atom pairs
  (protein atom, ligand atom; which of the two donates is not compared);
- salt bridges: protein residues involved;
- hydrophobic contacts: protein residues involved, and atom pairs;
- pi-stacking and cation-pi interactions: protein residues involved.

PLIP is the reference: recall is the share of PLIP's interactions pdbrust
also reports, precision the share of pdbrust's that PLIP reports. PLIP adds
hydrogens with Open Babel before it looks for hydrogen bonds; pdbrust places
them from the heavy atoms. PLIP's other interaction types (halogen bonds,
water bridges, metal complexes) are counted to show what pdbrust does not
report.

    python validation/run_plip.py --label 0.8.0-dev
"""

import argparse
import csv
import json
import logging
import platform
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from pathlib import Path

import pdbrust
from plip_input import atom_ids, clean_for_plip

HERE = Path(__file__).resolve().parent
TYPES = [
    "hbond_residues", "hbond_pairs", "salt_residues", "hydrophobic_residues", "hydrophobic_pairs",
    "pi_stacking_residues", "pi_cation_residues",
]  # fmt: skip
OTHER = ["halogen", "water_bridges", "metal"]
# pdbrust before 0.8 analyses a ligand by residue name only; such a build is compared on
# the ligands whose name occurs once in their entry.
PER_LIGAND = hasattr(pdbrust.PdbStructure, "ligand_interactions_at")
AMINO_ACIDS = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
COLUMNS = (
    ["pdb_id", "ligand", "chain", "resid", "status", "ligand_atoms", "unique_name"]
    + [f"{t}_{side}" for t in TYPES for side in ("pdbrust", "plip", "both")]
    + [f"plip_{name}" for name in OTHER]
    + ["seconds_pdbrust", "seconds_plip", "note"]
)


def run_entry(job):
    pdb_id, path, min_atoms, max_atoms = job
    logging.disable(logging.CRITICAL)
    from plip.structure.preparation import PDBComplex

    rows = []

    def failed(note):
        row = dict.fromkeys(COLUMNS, "")
        row.update(pdb_id=pdb_id, status="error", note=note[:200])
        return [row]

    try:
        structure = pdbrust.parse_gzip_pdb_file(str(path))
        if structure.has_multiple_models() or len(structure.atoms) > max_atoms:
            return []
        structure = structure.primary_conformer()
        with tempfile.TemporaryDirectory() as tmp:
            pdb_path = Path(tmp) / f"{pdb_id}.pdb"
            pdbrust.write_pdb_file(structure, str(pdb_path))
            # PLIP reports atoms by its own numbering; write the file in that numbering.
            text = clean_for_plip(pdb_path.read_text())
            pdb_path.write_text(text)
            names = {serial: atom[3] for serial, atom in atom_ids(text).items()}
            hetero = {(l[17:20].strip(), l[21], l[22:27]) for l in text.splitlines() if l.startswith("HETATM")}
            counts = {}
            for residue in hetero:
                counts[residue[0]] = counts.get(residue[0], 0) + 1
            structure = pdbrust.parse_pdb_file(str(pdb_path))
            start = time.perf_counter()
            complex_ = PDBComplex()
            complex_.output_path = tmp
            complex_.load_pdb(str(pdb_path))
            complex_.analyze()
            seconds_plip = time.perf_counter() - start
            sites = dict(complex_.interaction_sets)
            ligands = {f"{lig.hetid}:{lig.chain}:{lig.position}": lig for lig in complex_.ligands}

        for key, site in sorted(sites.items()):
            ligand = ligands.get(key)
            if ligand is None or len(ligand.members) != 1:
                continue
            name, chain, resid = ligand.members[0]
            heavy = sum(1 for a in ligand.mol.atoms if a.atomicnum > 1)
            if heavy < min_atoms:
                continue
            row = dict.fromkeys(COLUMNS, "")
            row.update(pdb_id=pdb_id, ligand=name, chain=chain, resid=resid, ligand_atoms=heavy)
            row["unique_name"] = int(counts.get(name) == 1)
            start = time.perf_counter()
            if PER_LIGAND:
                profile = structure.ligand_interactions_at(chain, resid)
            elif counts.get(name) == 1:
                profile = structure.ligand_interactions(name)  # pdbrust before 0.8: by name only
            else:
                continue
            row["seconds_pdbrust"] = f"{time.perf_counter() - start:.4f}"
            row["seconds_plip"] = f"{seconds_plip:.3f}"
            if profile is None or profile.ligand_name != name:
                row.update(status="error", note="pdbrust found no such ligand")
                rows.append(row)
                continue

            def protein(found):
                return [x for x in found if x.restype in AMINO_ACIDS]

            def ours(found):
                return [x for x in found if x.protein_resname in AMINO_ACIDS]

            hbonds = protein(site.hbonds_pdon + site.hbonds_ldon)
            reference = {
                "hbond_residues": {(h.reschain, h.resnr) for h in hbonds},
                "hbond_pairs": {
                    (h.reschain, h.resnr)
                    + ((names.get(h.d_orig_idx), names.get(h.a_orig_idx)) if h.protisdon else (names.get(h.a_orig_idx), names.get(h.d_orig_idx)))
                    for h in hbonds
                },
                "salt_residues": {(s.reschain, s.resnr) for s in protein(site.saltbridge_lneg + site.saltbridge_pneg)},
                "hydrophobic_residues": {(h.reschain, h.resnr) for h in protein(site.hydrophobic_contacts)},
                "hydrophobic_pairs": {
                    (h.reschain, h.resnr, names.get(h.bsatom_orig_idx), names.get(h.ligatom_orig_idx))
                    for h in protein(site.hydrophobic_contacts)
                },
                "pi_stacking_residues": {(h.reschain, h.resnr) for h in protein(site.pistacking)},
                "pi_cation_residues": {(h.reschain, h.resnr) for h in protein(site.pication_laro + site.pication_paro)},
            }
            found = {
                "hbond_residues": {(h.protein_chain, h.protein_resid) for h in ours(profile.hydrogen_bonds)},
                "hbond_pairs": {(h.protein_chain, h.protein_resid, h.protein_atom, h.ligand_atom) for h in ours(profile.hydrogen_bonds)},
                "salt_residues": {(s.protein_chain, s.protein_resid) for s in ours(profile.salt_bridges)},
                "hydrophobic_residues": {(h.protein_chain, h.protein_resid) for h in ours(profile.hydrophobic_contacts)},
                "hydrophobic_pairs": {(h.protein_chain, h.protein_resid, h.protein_atom, h.ligand_atom) for h in ours(profile.hydrophobic_contacts)},
                "pi_stacking_residues": {(h.protein_chain, h.protein_resid) for h in ours(getattr(profile, "pi_stackings", []))},
                "pi_cation_residues": {(h.protein_chain, h.protein_resid) for h in ours(getattr(profile, "pi_cations", []))},
            }
            for kind in TYPES:
                row[f"{kind}_pdbrust"] = len(found[kind])
                row[f"{kind}_plip"] = len(reference[kind])
                row[f"{kind}_both"] = len(found[kind] & reference[kind])
            row["plip_halogen"] = len(site.halogen_bonds)
            row["plip_water_bridges"] = len(site.water_bridges)
            row["plip_metal"] = len(site.metal_complexes)
            row["status"] = "ok"
            rows.append(row)
    except BaseException as error:  # noqa: BLE001
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        return failed(f"{type(error).__name__}: {error}")
    return rows


LABELS = {
    "hbond_residues": "Hydrogen bonds (protein residues)",
    "hbond_pairs": "Hydrogen bonds (atom pairs)",
    "salt_residues": "Salt bridges (protein residues)",
    "hydrophobic_residues": "Hydrophobic contacts (protein residues)",
    "hydrophobic_pairs": "Hydrophobic contacts (atom pairs)",
    "pi_stacking_residues": "Pi-stacking (protein residues)",
    "pi_cation_residues": "Cation-pi (protein residues)",
}


def table(ok):
    lines = [
        "| Interaction | PLIP | pdbrust | Both | Recall | Precision | Ligands with the same set |",
        "|---|---|---|---|---|---|---|",
    ]
    for kind in TYPES:
        plip = sum(int(r[f"{kind}_plip"]) for r in ok)
        ours = sum(int(r[f"{kind}_pdbrust"]) for r in ok)
        both = sum(int(r[f"{kind}_both"]) for r in ok)
        same = sum(r[f"{kind}_plip"] == r[f"{kind}_pdbrust"] == r[f"{kind}_both"] for r in ok)
        lines.append(
            f"| {LABELS[kind]} | {plip} | {ours} | {both} | {100 * both / max(plip, 1):.1f}% | "
            f"{100 * both / max(ours, 1):.1f}% | {same} ({100 * same / max(len(ok), 1):.1f}%) |"
        )
    return lines


def summarize(rows, info):
    ok = [r for r in rows if r["status"] == "ok"]
    unique = [r for r in ok if str(r["unique_name"]) == "1"]
    lines = [
        f"# Protein-ligand interactions vs PLIP: {info['label']}",
        "",
        f"pdbrust ({info['pdbrust_git']}) against PLIP {info['plip']} (Open Babel {info['openbabel']}), "
        f"{len(ok)} ligands in {len({r['pdb_id'] for r in ok})} entries of `{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_plip.py`; do not edit by hand.",
        "",
        "PLIP is the reference. Recall: share of PLIP's interactions that pdbrust reports. "
        "Precision: share of pdbrust's that PLIP reports. Interactions with the 20 standard amino acids are counted.",
        "",
        *table(ok),
        "",
        f"The same for the {len(unique)} ligands whose residue name occurs once in their entry "
        f"({len({r['pdb_id'] for r in unique})} entries), the set of the baseline before the rewrite:",
        "",
        *table(unique),
        "",
        "Interactions PLIP reports that pdbrust has no type for:",
        "",
    ]
    for name in OTHER:
        total = sum(int(r[f"plip_{name}"]) for r in ok)
        ligands = sum(int(r[f"plip_{name}"]) > 0 for r in ok)
        lines.append(f"- {name.replace('_', ' ')}: {total} in {ligands} ligands")
    seconds = lambda key: sum(float(r[key]) for r in ok)  # noqa: E731
    entries_plip = {r["pdb_id"]: float(r["seconds_plip"]) for r in ok}
    lines += [
        "",
        f"Time: pdbrust {seconds('seconds_pdbrust'):.1f} s for these ligands; PLIP {sum(entries_plip.values()):.0f} s "
        "for their entries (PLIP analyses every ligand of an entry, and adds hydrogens; not a like-for-like timing).",
    ]
    errors = [r for r in rows if r["status"] == "error"]
    if errors:
        lines += ["", f"{len(errors)} could not be compared:", ""]
        lines += [f"- {r['pdb_id']} {r['ligand']}: {r['note']}" for r in errors[:15]]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "parser_v1.tsv")
    parser.add_argument("--label", required=True)
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int, help="use only the first N entries of the manifest")
    parser.add_argument("--min-atoms", type=int, default=6, help="smallest ligand, in non-hydrogen atoms")
    parser.add_argument("--max-atoms", type=int, default=30000, help="skip entries with more atoms than this")
    parser.add_argument("--pdbrust-git", help="revision of the installed pdbrust, if it is not built from this checkout")
    args = parser.parse_args()

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))
    jobs = [(e["pdb_id"], args.cache / f"{e['pdb_id']}.pdb.gz", args.min_atoms, args.max_atoms) for e in entries]
    jobs = [j for j in jobs if j[1].exists()]
    if args.limit:
        jobs = jobs[: args.limit]
    rows = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for done, result in enumerate(pool.map(run_entry, jobs, chunksize=2), 1):
            rows.extend(result)
            if done % 200 == 0:
                print(f"{done}/{len(jobs)}", flush=True)

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "plip.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    git = subprocess.run(["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    info = {
        "component": "plip",
        "label": args.label,
        "pdbrust_git": args.pdbrust_git or git or "unknown",
        "plip": version("plip"),
        "openbabel": version("openbabel-wheel"),
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "entries": len(jobs),
        "min_atoms": args.min_atoms,
        "max_atoms": args.max_atoms,
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "plip_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "plip_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
