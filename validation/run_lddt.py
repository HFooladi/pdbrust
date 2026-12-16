"""Compare pdbrust's lDDT with OpenStructure.

Model/reference pairs are taken from NMR ensembles: the first model of an
entry is the reference, and the second and the last model are scored against
it. Both have the same atoms, and differ the way alternative solutions of
one structure differ.

For each pair the global and per-residue lDDT are compared, for C-alpha atoms
and for all atoms. OpenStructure is run without its stereochemistry checks
(``--lddt-no-stereochecks``), which pdbrust does not have, and with the chain
correspondence given. OpenStructure writes scores with three decimals.

    python validation/run_lddt.py --label 0.8.0-dev --ost validation/data/ost-env/bin/ost

Only protein chains are kept; hydrogens stay in the files as deposited.
These are pairs of experimental models, not predictions: the scores are
mostly high, and models with missing residues are not covered.
"""

import argparse
import csv
import hashlib
import json
import platform
import random
import statistics
import subprocess
import tempfile
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import gemmi

import pdbrust

HERE = Path(__file__).resolve().parent
COLUMNS = [
    "pdb_id",
    "model",
    "status",
    "residues",
    "ca_ost",
    "ca_pdbrust",
    "all_ost",
    "all_pdbrust",
    "all_pdbrust_no_h",
    "local_residues",
    "local_ca_mean_abs",
    "local_ca_max_abs",
    "local_all_mean_abs",
    "local_all_max_abs",
    "note",
]
MIN_RESIDUES = 20
MAX_RESIDUES = 400


def protein_models(path):
    """The entry reduced to its protein chains, all models kept. None when unsuitable."""
    structure = gemmi.read_structure(str(path))
    if len(structure) < 2:
        return None
    structure.setup_entities()
    structure.remove_ligands_and_waters()
    for model in structure:
        for name in [c.name for c in model]:
            polymer = model[name].get_polymer()
            if polymer.check_polymer_type() != gemmi.PolymerType.PeptideL or len(polymer) < MIN_RESIDUES:
                model.remove_chain(name)
    structure.remove_empty_chains()
    if len(structure[0]) == 0 or any(len(c.name) != 1 for c in structure[0]):
        return None
    total = sum(len(c) for c in structure[0])
    if total > MAX_RESIDUES:
        return None
    # Every model must have the residues of the first.
    shape = [(c.name, len(c)) for c in structure[0]]
    if any([(c.name, len(c)) for c in model] != shape for model in structure):
        return None
    return structure


def make_manifest(parser_manifest, cache, out, seed, count):
    with open(parser_manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    pool = sorted(e["pdb_id"] for e in entries if e["method"] == "nmr")
    random.Random(seed).shuffle(pool)
    chosen = []
    for pdb_id in pool:
        path = cache / f"{pdb_id}.pdb.gz"
        if not path.exists():
            continue
        try:
            structure = protein_models(path)
        except Exception:  # noqa: BLE001
            continue
        if structure is not None:
            chosen.append((pdb_id, str(len(structure))))
        if len(chosen) == count:
            break
    with open(out, "w") as handle:
        handle.write(
            f"# seed={seed} source={parser_manifest.name} NMR entries, at least 2 models, protein chains of at "
            f"least {MIN_RESIDUES} residues, at most {MAX_RESIDUES} residues in all\n"
        )
        handle.write("pdb_id\tmodels\n")
        for row in sorted(chosen):
            handle.write("\t".join(row) + "\n")
    print(f"wrote {len(chosen)} entries to {out}")


def write_model(structure, index, path, hydrogens=True):
    single = gemmi.Structure()
    single.add_model(structure[index])
    single.setup_entities()
    if not hydrogens:
        single.remove_hydrogens()
    single.write_pdb(str(path))


def run_ost(ost, model_path, reference_path, chains, workdir):
    out = Path(workdir) / "ost.json"
    command = [
        str(ost),
        "compare-structures",
        "-m",
        str(model_path),
        "-r",
        str(reference_path),
        "-o",
        str(out),
        "--lddt",
        "--local-lddt",
        "--bb-lddt",
        "--bb-local-lddt",
        "--lddt-no-stereochecks",
        "-rna",
        "-c",
        *[f"{c}:{c}" for c in chains],
    ]
    done = subprocess.run(command, capture_output=True, text=True)
    if not out.exists():
        raise RuntimeError((done.stderr or done.stdout)[-200:])
    result = json.loads(out.read_text())
    if result.get("status") != "SUCCESS":
        raise RuntimeError(result.get("exception", "OpenStructure failed")[:200])
    return result


def local_scores(ost_local):
    """OpenStructure keys are 'chain.number.insertion code'."""
    scores = {}
    for key, value in ost_local.items():
        chain, number, icode = key.split(".")
        if value is not None and not icode:
            scores[(chain, int(number))] = value
    return scores


def compare_local(ost_local, ours):
    reference = local_scores(ost_local)
    seen = Counter((r.chain_id, r.residue_seq) for r in ours)
    deltas = [
        abs(r.score - reference[(r.chain_id, r.residue_seq)])
        for r in ours
        if seen[(r.chain_id, r.residue_seq)] == 1 and (r.chain_id, r.residue_seq) in reference
    ]
    return deltas


def run_entry(job):
    pdb_id, cache, ost = job
    rows = []
    try:
        structure = protein_models(cache / f"{pdb_id}.pdb.gz")
        if structure is None:
            raise RuntimeError("entry no longer fits the manifest criteria")
    except Exception as error:  # noqa: BLE001
        row = dict.fromkeys(COLUMNS, "")
        row.update(pdb_id=pdb_id, status="setup_error", note=str(error)[:200])
        return [row]
    chains = [c.name for c in structure[0]]
    residues = sum(len(c) for c in structure[0])
    indices = sorted({1, len(structure) - 1})
    with tempfile.TemporaryDirectory() as workdir:
        work = Path(workdir)
        write_model(structure, 0, work / "ref.pdb")
        write_model(structure, 0, work / "ref_noh.pdb", hydrogens=False)
        reference = pdbrust.parse_pdb_file(str(work / "ref.pdb"))
        reference_noh = pdbrust.parse_pdb_file(str(work / "ref_noh.pdb"))
        for index in indices:
            row = dict.fromkeys(COLUMNS, "")
            row.update(pdb_id=pdb_id, model=index + 1, residues=residues)
            write_model(structure, index, work / "mdl.pdb")
            write_model(structure, index, work / "mdl_noh.pdb", hydrogens=False)
            try:
                ref = run_ost(ost, work / "mdl.pdb", work / "ref.pdb", chains, workdir)
            except Exception as error:  # noqa: BLE001 - a reference failure is recorded, not raised
                row.update(status="ost_error", note=str(error)[:200])
                rows.append(row)
                continue
            row.update(ca_ost=ref["bb_lddt"], all_ost=ref["lddt"])
            try:
                model = pdbrust.parse_pdb_file(str(work / "mdl.pdb"))
                model_noh = pdbrust.parse_pdb_file(str(work / "mdl_noh.pdb"))
                ca = model.lddt_to(reference, pdbrust.AtomSelection.ca_only())
                full = model.lddt_to(reference, pdbrust.AtomSelection.all_atoms())
                full_noh = model_noh.lddt_to(reference_noh, pdbrust.AtomSelection.all_atoms())
                local_ca = compare_local(
                    ref["bb_local_lddt"], model.per_residue_lddt_to(reference, pdbrust.AtomSelection.ca_only())
                )
                local_all = compare_local(
                    ref["local_lddt"], model.per_residue_lddt_to(reference, pdbrust.AtomSelection.all_atoms())
                )
            except BaseException as error:  # noqa: BLE001 - includes Rust panics surfaced by PyO3
                if isinstance(error, (KeyboardInterrupt, SystemExit)):
                    raise
                row.update(status="pdbrust_error", note=f"{type(error).__name__}: {error}"[:200])
                rows.append(row)
                continue
            row.update(
                status="ok",
                ca_pdbrust=f"{ca.score:.4f}",
                all_pdbrust=f"{full.score:.4f}",
                all_pdbrust_no_h=f"{full_noh.score:.4f}",
                local_residues=len(local_all),
            )
            if local_ca:
                row.update(
                    local_ca_mean_abs=f"{statistics.mean(local_ca):.4f}", local_ca_max_abs=f"{max(local_ca):.4f}"
                )
            if local_all:
                row.update(
                    local_all_mean_abs=f"{statistics.mean(local_all):.4f}",
                    local_all_max_abs=f"{max(local_all):.4f}",
                )
            rows.append(row)
    return rows


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


def summarize(rows, info):
    status = Counter(r["status"] for r in rows)
    scored = [r for r in rows if r["status"] == "ok"]
    out = [
        f"# lDDT compared with OpenStructure: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}), OpenStructure {info['ost']}, "
        f"{info['entries']} NMR entries from `{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_lddt.py`; do not edit by hand.",
        "",
        table(
            ["Pairs", "Scored by both", "pdbrust error", "OpenStructure error", "Setup error"],
            [[len(rows), status["ok"], status["pdbrust_error"], status["ost_error"], status["setup_error"]]],
        ),
        "",
    ]
    if not scored:
        return "\n".join(out) + "\n"

    def line(name, ours, theirs):
        deltas = [abs(float(r[ours]) - float(r[theirs])) for r in scored]
        signed = [float(r[ours]) - float(r[theirs]) for r in scored]
        within = sum(d <= 0.005 for d in deltas)
        return [
            name,
            f"{within} ({100 * within / len(deltas):.1f}%)",
            f"{statistics.median(deltas):.4f}",
            f"{max(deltas):.4f}",
            f"{statistics.mean(signed):+.4f}",
        ]

    values = sorted(float(r["all_ost"]) for r in scored)
    out += [
        "## Global score",
        "",
        table(
            ["Atoms", "Within 0.005", "Median abs. difference", "Largest", "Mean difference (pdbrust - OpenStructure)"],
            [
                line("C-alpha", "ca_pdbrust", "ca_ost"),
                line("All atoms", "all_pdbrust", "all_ost"),
                line("All atoms, hydrogens removed before pdbrust", "all_pdbrust_no_h", "all_ost"),
            ],
        ),
        "",
        f"OpenStructure all-atom lDDT of the pairs: lowest {values[0]:.3f}, median {statistics.median(values):.3f}, "
        f"highest {values[-1]:.3f}. OpenStructure reports three decimals.",
        "",
        "## Per-residue score",
        "",
    ]
    body = []
    for name, mean_key, max_key in (
        ("C-alpha", "local_ca_mean_abs", "local_ca_max_abs"),
        ("All atoms", "local_all_mean_abs", "local_all_max_abs"),
    ):
        have = [r for r in scored if r[mean_key]]
        total = sum(int(r["local_residues"]) for r in have)
        weighted = sum(float(r[mean_key]) * int(r["local_residues"]) for r in have) / total
        clean = sum(float(r[max_key]) <= 0.005 for r in have)
        body.append([name, total, f"{weighted:.4f}", f"{max(float(r[max_key]) for r in have):.4f}", f"{clean} of {len(have)}"])
    out += [
        table(["Atoms", "Residues", "Mean abs. difference", "Largest", "Pairs with every residue within 0.005"], body),
        "",
        "## Ten largest all-atom differences",
        "",
        table(
            ["Entry", "Model", "Residues", "OpenStructure", "pdbrust", "pdbrust, no hydrogens"],
            [
                [r["pdb_id"], r["model"], r["residues"], r["all_ost"], r["all_pdbrust"], r["all_pdbrust_no_h"]]
                for r in sorted(scored, key=lambda r: -abs(float(r["all_pdbrust"]) - float(r["all_ost"])))[:10]
            ],
        ),
    ]
    errors = Counter(r["note"][:80] for r in rows if r["status"] in ("pdbrust_error", "ost_error"))
    if errors:
        out += ["", "## Errors", "", table(["Message starts", "Pairs"], errors.most_common(8))]
    return "\n".join(out) + "\n"


def git_revision():
    try:
        out = subprocess.run(
            ["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"],
            cwd=HERE,
            capture_output=True,
            text=True,
            check=True,
        )
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "lddt_v1.tsv")
    parser.add_argument("--label")
    parser.add_argument("--ost", type=Path, default=HERE / "data" / "ost-env" / "bin" / "ost")
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--seed", type=int, default=20261216)
    parser.add_argument("--make-manifest", action="store_true")
    parser.add_argument("--count", type=int, default=200, help="entries in a new manifest")
    args = parser.parse_args()

    if args.make_manifest:
        make_manifest(HERE / "manifests" / "parser_v1.tsv", args.cache, args.manifest, args.seed, args.count)
        return
    if not args.label:
        parser.error("--label is required")

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    if args.limit:
        entries = entries[: args.limit]

    rows = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for group in pool.map(run_entry, [(e["pdb_id"], args.cache, args.ost) for e in entries]):
            rows.extend(group)

    version = subprocess.run([str(args.ost), "--version"], capture_output=True, text=True).stdout.split()[-1]
    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "lddt.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    info = {
        "component": "lddt",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git_revision(),
        "ost": version,
        "gemmi": gemmi.__version__,
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "manifest_sha256": hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
        "entries": len(entries),
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "lddt_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "lddt_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
