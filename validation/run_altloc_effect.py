"""Do the analyses give the same result with and without the extra conformers?

For every PDB-format file of the parser manifest that has alternate
locations, each analysis is run twice: on the structure as read (every
alternate location present) and on `primary_conformer()` of it. An analysis
that treats the structure as one molecule should give the same answer both
times. One row per entry says, per analysis, whether it did.

    python validation/run_altloc_effect.py --label 0.8.0-dev

This is a consistency check, not a comparison with a reference tool.
"""

import argparse
import csv
import json
import platform
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pdbrust

HERE = Path(__file__).resolve().parent
ANALYSES = ["dssp", "ca_rmsd", "lddt_all_atom", "ligand_checks", "dockq", "residue_count", "descriptors", "b_profile"]
DESCRIPTORS = ["residue_count", "descriptors", "b_profile"]
COLUMNS = ["pdb_id", "status", "atoms", "atoms_with_altloc"] + ANALYSES + ["note"]


def attempt(function):
    try:
        return function()
    except BaseException as error:  # noqa: BLE001
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        return f"error: {type(error).__name__}"


def analyses(full, primary, row):
    row["dssp"] = "same" if full.secondary_structure_string() == primary.secondary_structure_string() else "differs"

    if not any(a.name.strip() == "CA" and a.element.strip().upper() != "CA" for a in primary.atoms):
        row["ca_rmsd"] = "not run"  # nucleic acid: no C-alpha atoms
    else:
        rmsd = attempt(lambda: full.rmsd_to(primary))
        row["ca_rmsd"] = rmsd if isinstance(rmsd, str) else ("same" if rmsd < 1e-6 else "differs")

    lddt = attempt(lambda: full.lddt_to(primary, pdbrust.AtomSelection.all_atoms()).score)
    row["lddt_all_atom"] = lddt if isinstance(lddt, str) else ("same" if lddt > 1 - 1e-9 else "differs")

    # The pose check is slow, so at most two ligand types per entry are checked.
    ligand_names = full.get_ligand_names()[:2]

    def ligands(structure):
        reports = [structure.ligand_pose_quality(name) for name in ligand_names]
        return [
            (r.ligand_name, r.ligand_chain_id, r.ligand_residue_seq, r.num_clashes, r.is_geometry_valid)
            for r in reports
            if r is not None
        ]

    a, b = attempt(lambda: ligands(full)), attempt(lambda: ligands(primary))
    row["ligand_checks"] = "no ligand" if not ligand_names else ("same" if a == b else "differs")

    def dockq(structure):
        result = structure.dockq_to(primary)
        return sorted(
            (i.native_receptor_chain, i.native_ligand_chain, i.num_native_contacts, i.num_model_contacts, i.num_clashes, round(i.dockq, 6))
            for i in result.interfaces
        )

    if len(primary.get_chain_ids()) < 2 or len(primary.get_chain_ids()) > 6:
        row["dockq"] = "not run"
    else:
        a, b = attempt(lambda: dockq(full)), attempt(lambda: dockq(primary))
        row["dockq"] = "no interface" if isinstance(b, str) else ("same" if a == b else "differs")


def descriptors(full, primary, row):
    with_ca = {(a.chain_id, a.residue_seq, a.ins_code) for a in full.atoms if a.name.strip() == "CA"}
    row["residue_count"] = "same" if full.count_ca_residues() == len(with_ca) else "differs"

    def values(structure):
        d = structure.structure_descriptors()
        return (
            d.num_residues,
            sorted(d.aa_composition.items()),
            d.radius_of_gyration,
            d.max_ca_distance,
            d.missing_residue_ratio,
            d.secondary_structure_ratio,
            d.compactness_index,
            d.ca_density,
            d.b_factor_mean_ca,
        )

    row["descriptors"] = "same" if values(full) == values(primary) else "differs"

    def profile(structure):
        return [
            (r.chain_id, r.residue_seq, r.ins_code, r.atom_count, r.b_factor_mean, r.b_factor_min, r.b_factor_max)
            for r in structure.b_factor_profile()
        ]

    row["b_profile"] = "same" if profile(full) == profile(primary) else "differs"


def run_entry(job):
    pdb_id, path, only_descriptors = job
    row = dict.fromkeys(COLUMNS, "")
    row["pdb_id"] = pdb_id
    try:
        full = pdbrust.parse_gzip_pdb_file(str(path))
        with_altloc = sum(1 for a in full.atoms if a.alt_loc)
        row.update(atoms=len(full.atoms), atoms_with_altloc=with_altloc)
        if with_altloc == 0 or full.has_multiple_models() or len(full.atoms) > 60_000:
            row["status"] = "skipped"
            return row
        primary = full.primary_conformer()

        if not only_descriptors:
            analyses(full, primary, row)
        descriptors(full, primary, row)
        row["status"] = "ok"
    except BaseException as error:  # noqa: BLE001
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        row.update(status="error", note=f"{type(error).__name__}: {error}"[:200])
    return row


def summarize(rows, info):
    ok = [r for r in rows if r["status"] == "ok"]
    lines = [
        f"# Analyses with and without the extra conformers: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}), {len(ok)} single-model PDB-format entries with alternate "
        f"locations (at most 60,000 atoms) of `{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_altloc_effect.py`; do not edit by hand.",
        "",
        "Each analysis is run on the structure as read and on its primary conformer.",
        "",
        "| Analysis | Entries where it applies | Same result | Different result | Error on the structure as read |",
        "|---|---|---|---|---|",
    ]
    names = {
        "dssp": "Secondary structure string",
        "ca_rmsd": "C-alpha RMSD to the primary conformer is 0",
        "lddt_all_atom": "All-atom lDDT to the primary conformer is 1",
        "ligand_checks": "Ligand pose checks, up to two ligand types (clash count, verdict)",
        "dockq": "DockQ against the primary conformer (contacts, clashes, score)",
        "residue_count": "Residue count equals the number of distinct residues with a CA atom",
        "descriptors": "Composition, radius of gyration, largest CA distance, compactness, density, mean CA B-factor",
        "b_profile": "B-factor profile per residue (atom count, mean, lowest, highest)",
    }
    for key in info["analyses"]:
        applies = [r for r in ok if r[key] not in ("no ligand", "not run", "no interface")]
        same = sum(r[key] == "same" for r in applies)
        differs = sum(r[key] == "differs" for r in applies)
        errors = sum(str(r[key]).startswith("error") for r in applies)
        lines.append(f"| {names[key]} | {len(applies)} | {same} | {differs} | {errors} |")
    errors = [r for r in rows if r["status"] == "error"]
    if errors:
        lines += ["", f"{len(errors)} entries could not be processed."]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "parser_v1.tsv")
    parser.add_argument("--label", required=True)
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--only-descriptors", action="store_true", help="skip the slower analyses")
    args = parser.parse_args()

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    jobs = [(e["pdb_id"], args.cache / f"{e['pdb_id']}.pdb.gz", args.only_descriptors) for e in entries]
    jobs = [j for j in jobs if j[1].exists()]
    if args.limit:
        jobs = jobs[: args.limit]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows = [r for r in pool.map(run_entry, jobs, chunksize=4) if r["status"] != "skipped"]

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "altloc_effect.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    git = subprocess.run(["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    info = {
        "component": "altloc_effect",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git or "unknown",
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "entries": len(rows),
        "analyses": DESCRIPTORS if args.only_descriptors else ANALYSES,
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "altloc_effect_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "altloc_effect_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
