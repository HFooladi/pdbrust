"""Compare pdbrust's ligand pose checks with PoseBusters.

For each entry, pdbrust writes the primary conformer to a PDB file, so both
tools see the same atoms. For up to `--ligands` ligand types per entry:

- pdbrust: `ligand_pose_quality(name)`;
- PoseBusters: the same checks called directly (`intermolecular_distance`,
  `volume_overlap`) with the parameters of its `dock` configuration. The
  ligand is every HETATM residue with that name (pdbrust treats all copies of
  a ligand type as one ligand); the rest of the file is the "protein".

Only the checks pdbrust implements are compared: distance to protein, volume
overlap with protein, and distance to cofactors. PoseBusters' checks of the
ligand's own chemistry (bond lengths, angles, energy) need the ligand's bond
orders and are not part of pdbrust.

    python validation/run_posebusters.py --label 0.8.0-dev
"""

import argparse
import csv
import json
import math
import platform
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import posebusters
import rdkit
from posebusters.modules.intermolecular_distance import check_intermolecular_distance
from posebusters.modules.volume_overlap import check_volume_overlap
from rdkit import Chem, RDLogger

import pdbrust

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
WATERS = {"HOH", "DOD", "WAT", "H2O"}
COLUMNS = [
    "pdb_id", "ligand", "status", "copies", "ligand_atoms",
    "min_distance_pdbrust", "min_distance_pb",
    "protein_clashes_pdbrust", "protein_clashes_pb",
    "distance_pass_pdbrust", "distance_pass_pb",
    "overlap_pct_pdbrust", "overlap_pct_pb",
    "overlap_pass_pdbrust", "overlap_pass_pb",
    "cofactor_clashes_pdbrust", "organic_clashes_pb", "inorganic_clashes_pb",
    "cofactor_pass_pdbrust", "cofactor_pass_pb",
    "seconds_pdbrust", "seconds_pb", "note",
    "protein_clashes_no_conect", "distance_pass_no_conect", "cofactor_clashes_no_conect", "cofactor_pass_no_conect",
]  # fmt: skip
PROTEIN_ONLY = {"hydrogens", "organic_cofactors", "inorganic_cofactors", "waters"}
ORGANIC_ONLY = {"hydrogens", "protein", "inorganic_cofactors", "waters"}
INORGANIC_ONLY = {"hydrogens", "protein", "organic_cofactors", "waters"}


def split_pdb(text, name):
    """PDB text of the ligand (every HETATM residue called `name`) and of everything else."""
    ligand, rest = [], []
    for line in text.splitlines():
        if line.startswith("HETATM") and line[17:20].strip() == name:
            ligand.append(line)
        elif line.startswith(("ATOM  ", "HETATM")):
            rest.append(line)
    return "\n".join(ligand) + "\nEND\n", "\n".join(rest) + "\nEND\n"


def read_mol(block):
    return Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False, proximityBonding=False)


def clashes(result):
    return int(result["results"]["num_pairwise_clashes"])


def run_entry(job):
    pdb_id, path, max_ligands, max_atoms = job
    rows = []
    try:
        structure = pdbrust.parse_gzip_pdb_file(str(path))
        if structure.has_multiple_models() or len(structure.atoms) > max_atoms:
            return rows
        structure = structure.primary_conformer()
        names = [n for n in structure.get_ligand_names() if n not in WATERS][:max_ligands]
        if not names:
            return rows
        with tempfile.TemporaryDirectory() as workdir:
            out = Path(workdir) / "primary.pdb"
            pdbrust.write_pdb_file(structure, str(out))
            text = out.read_text()
        if not any(line.startswith("ATOM  ") for line in text.splitlines()):
            return rows
        # PoseBusters does not read CONECT records; pdbrust skips atom pairs they list as bonded.
        without_conect = pdbrust.parse_pdb_string("\n".join(l for l in text.splitlines() if not l.startswith("CONECT")) + "\n")
    except BaseException as error:  # noqa: BLE001
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        return [dict(dict.fromkeys(COLUMNS, ""), pdb_id=pdb_id, status="error", note=f"{type(error).__name__}: {error}"[:200])]

    for name in names:
        row = dict.fromkeys(COLUMNS, "")
        row.update(pdb_id=pdb_id, ligand=name)
        try:
            start = time.perf_counter()
            report = structure.ligand_pose_quality(name)
            row["seconds_pdbrust"] = round(time.perf_counter() - start, 3)
            unbonded = without_conect.ligand_pose_quality(name)

            start = time.perf_counter()
            ligand_block, rest_block = split_pdb(text, name)
            mol_pred, mol_cond = read_mol(ligand_block), read_mol(rest_block)
            if mol_pred is None or mol_cond is None or report is None or unbonded is None:
                row.update(status="error", note="could not be read")
                rows.append(row)
                continue
            common = dict(radius_scale=1.0, clash_cutoff=0.75, max_distance=5.0)
            protein = check_intermolecular_distance(mol_pred, mol_cond, radius_type="vdw", ignore_types=PROTEIN_ONLY, **common)
            organic = check_intermolecular_distance(mol_pred, mol_cond, radius_type="vdw", ignore_types=ORGANIC_ONLY, **common)
            inorganic = check_intermolecular_distance(mol_pred, mol_cond, radius_type="covalent", ignore_types=INORGANIC_ONLY, **common)
            overlap = check_volume_overlap(mol_pred, mol_cond, clash_cutoff=0.075, vdw_scale=0.8, ignore_types=PROTEIN_ONLY)
            row["seconds_pb"] = round(time.perf_counter() - start, 3)

            residues = {line[21:27] for line in ligand_block.splitlines() if line.startswith("HETATM")}
            pb_overlap = overlap["results"]["volume_overlap"]
            pb_overlap = 0.0 if isinstance(pb_overlap, float) and math.isnan(pb_overlap) else float(pb_overlap)
            row.update(
                status="ok",
                copies=len(residues),
                ligand_atoms=report.ligand_atom_count,
                min_distance_pdbrust=round(report.min_protein_ligand_distance, 3),
                min_distance_pb=round(float(protein["results"]["smallest_distance"]), 3),  # nan: no protein atom within 6 A
                protein_clashes_pdbrust=report.num_clashes,
                protein_clashes_pb=clashes(protein),
                distance_pass_pdbrust=report.passes_distance_check,
                distance_pass_pb=bool(protein["results"]["no_clashes"]),
                overlap_pct_pdbrust=round(report.protein_volume_overlap_pct, 3),
                overlap_pct_pb=round(100 * pb_overlap, 3),
                overlap_pass_pdbrust=report.passes_overlap_check,
                overlap_pass_pb=bool(overlap["results"]["no_volume_clash"]),
                cofactor_clashes_pdbrust=report.num_cofactor_clashes,
                organic_clashes_pb=clashes(organic),
                inorganic_clashes_pb=clashes(inorganic),
                cofactor_pass_pdbrust=not report.has_cofactor_clash,
                cofactor_pass_pb=bool(organic["results"]["no_clashes"]) and bool(inorganic["results"]["no_clashes"]),
                protein_clashes_no_conect=unbonded.num_clashes,
                distance_pass_no_conect=unbonded.passes_distance_check,
                cofactor_clashes_no_conect=unbonded.num_cofactor_clashes,
                cofactor_pass_no_conect=not unbonded.has_cofactor_clash,
            )
        except BaseException as error:  # noqa: BLE001
            if isinstance(error, (KeyboardInterrupt, SystemExit)):
                raise
            row.update(status="error", note=f"{type(error).__name__}: {error}"[:200])
        rows.append(row)
    return rows


def summarize(rows, info):
    ok = [r for r in rows if r["status"] == "ok"]
    n = len(ok)

    def pct(x, total=None):
        total = n if total is None else total
        return f"{100 * x / total:.1f}%" if total else "n/a"

    def verdict_row(label, a, b):
        cells = {(x, y): 0 for x in ("True", "False") for y in ("True", "False")}
        for r in ok:
            cells[(str(r[a]), str(r[b]))] += 1
        same = cells[("True", "True")] + cells[("False", "False")]
        return (
            f"| {label} | {cells[('True', 'True')]} | {cells[('False', 'False')]} | {cells[('True', 'False')]} "
            f"| {cells[('False', 'True')]} | {same} ({pct(same)}) |"
        )

    header = [
        "| Check | Both pass | Both fail | pdbrust passes, PoseBusters fails | pdbrust fails, PoseBusters passes | Same verdict |",
        "|---|---|---|---|---|---|",
    ]
    lines = [
        f"# Ligand pose checks vs PoseBusters: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}) against PoseBusters {info['posebusters']} "
        f"(RDKit {info['rdkit']}), {n} ligand types in {len({r['pdb_id'] for r in ok})} single-model PDB-format "
        f"entries of `{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_posebusters.py`; do not edit by hand.",
        "",
        "The entries are deposited structures, not docking output. Ligand types that fail are mostly ions, "
        "covalently attached groups and modified residues, which sit closer to the protein than a docked "
        "ligand would.",
        "",
        "## As pdbrust reports",
        "",
        "pdbrust leaves out atom pairs that the CONECT records of the file list as bonded (covalent links, metal "
        "coordination). PoseBusters does not read CONECT records.",
        "",
        *header,
        verdict_row("Distance to protein", "distance_pass_pdbrust", "distance_pass_pb"),
        verdict_row("Volume overlap with protein", "overlap_pass_pdbrust", "overlap_pass_pb"),
        verdict_row("Distance to cofactors", "cofactor_pass_pdbrust", "cofactor_pass_pb"),
    ]
    if ok and ok[0].get("distance_pass_no_conect") not in (None, ""):
        pairs = sum(int(r["protein_clashes_no_conect"]) == int(r["protein_clashes_pb"]) for r in ok)
        cofactor_pairs = sum(
            int(r["cofactor_clashes_no_conect"]) == int(r["organic_clashes_pb"]) + int(r["inorganic_clashes_pb"]) for r in ok
        )
        lines += [
            "",
            "## Same input: CONECT records removed",
            "",
            *header,
            verdict_row("Distance to protein", "distance_pass_no_conect", "distance_pass_pb"),
            verdict_row("Distance to cofactors", "cofactor_pass_no_conect", "cofactor_pass_pb"),
            "",
            f"Number of clashing atom pairs equal: with protein {pairs} of {n} ({pct(pairs)}), "
            f"with cofactors {cofactor_pairs} of {n} ({pct(cofactor_pairs)}).",
        ]

    def number(value):
        try:
            return float(value)
        except ValueError:
            return float("nan")

    measured = [r for r in ok if not math.isnan(number(r["min_distance_pb"]))]
    distance = sum(abs(number(r["min_distance_pdbrust"]) - number(r["min_distance_pb"])) <= 0.002 for r in measured)
    overlap_diffs = sorted(abs(number(r["overlap_pct_pdbrust"]) - number(r["overlap_pct_pb"])) for r in ok)
    lines += [
        "",
        "## Values",
        "",
        "| Value | Agreement |",
        "|---|---|",
        f"| Smallest ligand-protein distance within 0.002 A | {distance} of {len(measured)} ({pct(distance, len(measured))}); "
        f"PoseBusters gives no value for {n - len(measured)} with no protein atom within 6 A |",
    ]
    if overlap_diffs:
        within = sum(d <= 1.0 for d in overlap_diffs)
        lines.append(
            f"| Volume overlap within 1 percentage point | {within} of {n} ({pct(within)}); "
            f"median difference {overlap_diffs[n // 2]:.2f}, largest {overlap_diffs[-1]:.2f} |"
        )
    for tool in ("pdbrust", "pb"):
        times = sorted(number(r[f"seconds_{tool}"]) for r in ok)
        if times:
            name = "pdbrust" if tool == "pdbrust" else "PoseBusters checks"
            lines.append(
                f"| Time per ligand type, {name} | median {times[len(times) // 2]:.3f} s, "
                f"largest {times[-1]:.1f} s, total {sum(times):.0f} s |"
            )
    errors = [r for r in rows if r["status"] == "error"]
    if errors:
        lines += ["", f"{len(errors)} ligand types could not be compared."]
    return "\n".join(lines) + "\n"

def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "parser_v1.tsv")
    parser.add_argument("--label", required=True)
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int, help="use only the first N entries of the manifest")
    parser.add_argument("--ligands", type=int, default=2, help="ligand types per entry")
    parser.add_argument("--max-atoms", type=int, default=20000)
    parser.add_argument("--summarize-only", action="store_true", help="rewrite the summary from the existing CSV")
    args = parser.parse_args()

    out_dir = HERE / "results" / args.label
    if args.summarize_only:
        with open(out_dir / "posebusters.csv") as handle:
            rows = list(csv.DictReader(handle))
        info = json.loads((out_dir / "posebusters_run.json").read_text())
        text = summarize(rows, info)
        (out_dir / "posebusters_summary.md").write_text(text)
        print(text)
        return

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    if args.limit:
        entries = entries[: args.limit]
    jobs = [(e["pdb_id"], args.cache / f"{e['pdb_id']}.pdb.gz", args.ligands, args.max_atoms) for e in entries]
    jobs = [j for j in jobs if j[1].exists()]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows = [row for result in pool.map(run_entry, jobs, chunksize=2) for row in result]

    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "posebusters.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    git = subprocess.run(["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    info = {
        "component": "posebusters",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git or "unknown",
        "posebusters": posebusters.__version__,
        "rdkit": rdkit.__version__,
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "ligand_types": len(rows),
        "ligands_per_entry": args.ligands,
        "max_atoms": args.max_atoms,
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "posebusters_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "posebusters_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
