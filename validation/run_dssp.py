"""Compare pdbrust's secondary-structure assignment with mkdssp, residue by residue.

Both tools read the same mmCIF file. Residues are paired by label chain ID
and label residue number (the identifiers mkdssp writes), and the
secondary-structure code of each pair is compared. One row per entry is
written to ``results/<label>/dssp.csv``, plus a summary.

    python validation/run_dssp.py --label 0.8.0-dev --mkdssp path/to/mkdssp

The files are the ones ``run_parser.py`` downloads; run it first.

Agreement is reported two ways:

* all codes: H G I P E B T S and C (mkdssp's blank) must be equal;
* three states: helix (H G I), strand (E B), other.
"""

import argparse
import csv
import hashlib
import json
import platform
import random
import shutil
import subprocess
import tempfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import gemmi

import pdbrust

HERE = Path(__file__).resolve().parent
THREE_STATE = {"H": "H", "G": "H", "I": "H", "E": "E", "B": "E"}
CODES = "HGIPEBTSC"
COLUMNS = [
    "pdb_id",
    "status",
    "residues_mkdssp",
    "residues_pdbrust",
    "residues_paired",
    "only_mkdssp",
    "only_pdbrust",
    "agree_all",
    "agree_three",
    "pairs",
    "seconds_mkdssp",
    "seconds_pdbrust",
    "note",
]
# Manifest: entries per method, drawn from the parser manifest.
QUOTAS = {"xray": 400, "em": 100, "nmr": 100}
MAX_ATOMS = 100_000


def make_manifest(parser_manifest, parser_results, out, seed):
    """Seeded sample of the parser manifest, limited to entries mkdssp handles in reasonable time."""
    with open(parser_results) as handle:
        atoms = {r["pdb_id"]: int(r["atoms_gemmi"]) for r in csv.DictReader(handle) if r["format"] == "mmcif"}
    with open(parser_manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    rng = random.Random(seed)
    chosen = []
    for method, quota in QUOTAS.items():
        pool = sorted(e["pdb_id"] for e in entries if e["method"] == method and atoms.get(e["pdb_id"], 0) <= MAX_ATOMS)
        chosen += [(pdb_id, method) for pdb_id in rng.sample(pool, quota)]
    with open(out, "w") as handle:
        handle.write(f"# seed={seed} source={parser_manifest.name} max_atoms={MAX_ATOMS}\n")
        handle.write("pdb_id\tmethod\n")
        for pdb_id, method in sorted(chosen):
            handle.write(f"{pdb_id}\t{method}\n")


def mkdssp_codes(mkdssp, cif_path, workdir):
    """{(label chain, label residue number): code} as assigned by mkdssp."""
    out = Path(workdir) / (cif_path.name.split(".")[0] + "_dssp.cif")
    done = subprocess.run(
        [mkdssp, "--output-format", "mmcif", "--quiet", str(cif_path), str(out)],
        capture_output=True,
        text=True,
        timeout=3600,
    )
    if done.returncode != 0 or not out.exists():
        raise RuntimeError((done.stderr or done.stdout).strip()[-300:] or f"exit {done.returncode}")
    block = gemmi.cif.read(str(out)).sole_block()
    table = block.find("_dssp_struct_summary.", ["label_asym_id", "label_seq_id", "secondary_structure"])
    out.unlink()
    codes = {}
    for chain, seq, code in table:
        code = gemmi.cif.as_string(code) if code not in (".", "?") else "C"
        codes[(chain, int(seq))] = code if code in CODES else "C"
    return codes


def pdbrust_codes(cif_path):
    """({(label chain, label residue number): code}, number of residues pdbrust assigned)."""
    structure = pdbrust.parse_gzip_mmcif_file(cif_path, author_ids=False)
    assignment = structure.assign_secondary_structure()
    codes = {}
    total = 0
    for residue in assignment.residue_assignments:
        total += 1
        # First occurrence wins: a multi-model file repeats every residue.
        codes.setdefault((residue.chain_id, residue.residue_seq), residue.ss.code())
    return codes, total


def run_one(job):
    pdb_id, cache, mkdssp = job
    row = dict.fromkeys(COLUMNS, "")
    row["pdb_id"] = pdb_id
    cif_path = cache / f"{pdb_id}.cif.gz"
    if not cif_path.exists():
        row["status"] = "no_file"
        return row

    with tempfile.TemporaryDirectory() as workdir:
        try:
            start = time.perf_counter()
            reference = mkdssp_codes(mkdssp, cif_path, workdir)
            row["seconds_mkdssp"] = f"{time.perf_counter() - start:.3f}"
        except Exception as error:  # noqa: BLE001 - a reference failure is recorded, not raised
            row.update(status="mkdssp_error", note=str(error)[:300].replace("\n", " "))
            return row
    if not reference:
        row["status"] = "no_protein"
        return row

    try:
        start = time.perf_counter()
        ours, total = pdbrust_codes(cif_path)
        row["seconds_pdbrust"] = f"{time.perf_counter() - start:.3f}"
    except BaseException as error:  # noqa: BLE001 - includes Rust panics surfaced by PyO3
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        row.update(status="pdbrust_error", note=f"{type(error).__name__}: {error}"[:300])
        return row

    paired = reference.keys() & ours.keys()
    pairs = Counter(reference[key] + ours[key] for key in paired)
    three = lambda code: THREE_STATE.get(code, "C")  # noqa: E731
    row.update(
        status="ok",
        residues_mkdssp=len(reference),
        residues_pdbrust=total,
        residues_paired=len(paired),
        only_mkdssp=len(reference.keys() - ours.keys()),
        only_pdbrust=len(ours.keys() - reference.keys()),
        agree_all=sum(n for pair, n in pairs.items() if pair[0] == pair[1]),
        agree_three=sum(n for pair, n in pairs.items() if three(pair[0]) == three(pair[1])),
        # mkdssp code then pdbrust code, with the count: "HH:120;HT:3"
        pairs=";".join(f"{pair}:{n}" for pair, n in sorted(pairs.items())),
    )
    return row


def percent(part, whole, digits=2):
    return f"{100 * part / whole:.{digits}f}%" if whole else "n/a"


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


def summarize(rows, methods, info):
    done = [r for r in rows if r["status"] == "ok"]
    status = Counter(r["status"] for r in rows)

    def totals(group):
        paired = sum(int(r["residues_paired"]) for r in group)
        return (
            len(group),
            paired,
            percent(sum(int(r["agree_all"]) for r in group), paired),
            percent(sum(int(r["agree_three"]) for r in group), paired),
            sum(int(r["only_mkdssp"]) for r in group),
            sum(int(r["only_pdbrust"]) for r in group),
        )

    out = [
        f"# Secondary structure compared with mkdssp: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}), mkdssp {info['mkdssp']}, "
        f"{info['entries']} entries from `{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_dssp.py`; do not edit by hand.",
        "",
        "## Entries",
        "",
        table(
            ["Compared", "No protein residues", "mkdssp error", "pdbrust error", "No file"],
            [[status["ok"], status["no_protein"], status["mkdssp_error"], status["pdbrust_error"], status["no_file"]]],
        ),
        "",
        "## Per-residue agreement",
        "",
    ]
    header = ["Set", "Entries", "Residues paired", "All codes", "Three states", "Only in mkdssp", "Only in pdbrust"]
    body = [["all", *totals(done)]]
    for method in sorted(set(methods.values())):
        body.append([method, *totals([r for r in done if methods[r["pdb_id"]] == method])])
    out += [table(header, body), ""]
    out += [
        "Residues are paired by label chain ID and residue number. \"Only in\" counts residues one tool assigned "
        "and the other did not.",
        "",
        "## Per-entry agreement (three states)",
        "",
    ]
    fractions = [int(r["agree_three"]) / int(r["residues_paired"]) for r in done if int(r["residues_paired"])]
    bins = [("100%", 1.0, 1.01), ("99% to <100%", 0.99, 1.0), ("95% to <99%", 0.95, 0.99), ("below 95%", -1, 0.95)]
    out.append(table(["Agreement", "Entries"], [[name, sum(low <= f < high for f in fractions)] for name, low, high in bins]))

    pairs = Counter()
    for r in done:
        for item in filter(None, r["pairs"].split(";")):
            pair, n = item.split(":")
            pairs[pair] += int(n)
    out += ["", "## Codes: mkdssp (rows) against pdbrust (columns)", ""]
    out.append(
        table(
            ["mkdssp"] + list(CODES) + ["Agreement"],
            [
                [a]
                + [pairs[a + b] for b in CODES]
                + [percent(pairs[a + a], sum(pairs[a + b] for b in CODES), 1)]
                for a in CODES
            ],
        )
    )
    worst = sorted(
        (r for r in done if int(r["residues_paired"])),
        key=lambda r: int(r["agree_three"]) / int(r["residues_paired"]),
    )[:10]
    out += ["", "## Ten entries with the lowest three-state agreement", ""]
    out.append(
        table(
            ["Entry", "Method", "Residues paired", "Three states", "Residues assigned by pdbrust"],
            [
                [
                    r["pdb_id"],
                    methods[r["pdb_id"]],
                    r["residues_paired"],
                    percent(int(r["agree_three"]), int(r["residues_paired"]), 1),
                    r["residues_pdbrust"],
                ]
                for r in worst
            ],
        )
    )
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
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "dssp_v1.tsv")
    parser.add_argument("--label", help="results directory name")
    parser.add_argument("--mkdssp", default=shutil.which("mkdssp") or "mkdssp")
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int)
    parser.add_argument(
        "--make-manifest",
        type=Path,
        metavar="PARSER_CSV",
        help="write the manifest from the parser manifest and a parser results CSV, then exit",
    )
    parser.add_argument("--seed", type=int, default=20261216)
    args = parser.parse_args()

    if args.make_manifest:
        make_manifest(HERE / "manifests" / "parser_v1.tsv", args.make_manifest, args.manifest, args.seed)
        print(f"wrote {args.manifest}")
        return
    if not args.label:
        parser.error("--label is required")

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    if args.limit:
        entries = entries[: args.limit]
    methods = {e["pdb_id"]: e["method"] for e in entries}

    version = subprocess.run([args.mkdssp, "--version"], capture_output=True, text=True).stdout.split()[-1]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(run_one, [(pdb_id, args.cache, args.mkdssp) for pdb_id in methods]))

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "dssp.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    info = {
        "component": "dssp",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git_revision(),
        "mkdssp": version,
        "gemmi": gemmi.__version__,
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "manifest_sha256": hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
        "entries": len(methods),
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "dssp_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, methods, info)
    (out_dir / "dssp_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
