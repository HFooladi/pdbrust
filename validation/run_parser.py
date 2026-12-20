"""Compare what pdbrust reads from PDB and mmCIF files with what gemmi reads.

For every entry in the manifest and for both file formats, the atoms read by
pdbrust and by gemmi are paired up by coordinate and atom name, and every
field is compared. One row per (entry, format) is written to
``results/<label>/parser.csv``.

    python validation/run_parser.py --label 0.7.1-main

The files come from files.rcsb.org and are cached under ``data/structures``.

What "agree" means
------------------
* Atom counts are equal (all models, all alternate locations, all records).
* After pairing, each field is equal: coordinates to 0.001 A, occupancy and
  B-factor to 0.005, names and identifiers exactly (elements ignoring case).
* For mmCIF, chain and residue number are compared twice: against the author
  identifiers (``auth_asym_id`` / ``auth_seq_id``, what gemmi and the PDB
  format use) and against the label identifiers.

Not compared yet: the ATOM/HETATM flag (not exposed by the Python bindings),
metadata, and connectivity.
"""

import argparse
import csv
import hashlib
import json
import platform
import subprocess
import sys
import time
import traceback
import urllib.error
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import gemmi

import pdbrust

HERE = Path(__file__).resolve().parent
URL = "https://files.rcsb.org/download/{pdb_id}.{ext}.gz"
FORMATS = {"pdb": "pdb", "mmcif": "cif"}

# Fields compared after pairing. Index into the atom tuples built below.
FIELDS = [
    "coord",
    "name",
    "resname",
    "altloc",
    "element",
    "occupancy",
    "bfactor",
    "icode",
    "chain_auth",
    "seq_auth",
    "chain_label",
    "seq_label",
]
COLUMNS = (
    ["pdb_id", "format", "status", "atoms_pdbrust", "atoms_gemmi", "models_pdbrust", "models_gemmi"]
    + [f"mm_{field}" for field in FIELDS]
    + ["match_auth", "match_label", "has_altloc", "has_icode", "seconds_pdbrust", "seconds_gemmi", "note"]
)


def fetch(pdb_id, ext, cache):
    """Path of the cached file, downloading it if needed. None if RCSB has no such file."""
    path = cache / f"{pdb_id}.{ext}.gz"
    missing = cache / f"{pdb_id}.{ext}.missing"
    if path.exists():
        return path
    if missing.exists():
        return None
    url = URL.format(pdb_id=pdb_id, ext=ext)
    for attempt in range(4):
        try:
            partial = path.with_suffix(".part")
            urllib.request.urlretrieve(url, partial)
            partial.rename(path)
            return path
        except urllib.error.HTTPError as error:
            if error.code == 404:
                # Large entries have no legacy PDB file.
                missing.touch()
                return None
            time.sleep(2 * (attempt + 1))
        except OSError:
            time.sleep(2 * (attempt + 1))
    raise OSError(f"could not download {url}")


def milli(value):
    return round(value * 1000)


def pdbrust_atoms(path, fmt, author_ids):
    """(atoms, model count). Chain and residue number are whatever pdbrust reports."""
    if fmt == "pdb":
        structure = pdbrust.parse_gzip_pdb_file(path)
    elif author_ids is None:
        structure = pdbrust.parse_gzip_mmcif_file(path)
    else:
        structure = pdbrust.parse_gzip_mmcif_file(path, author_ids=author_ids)
    atoms = [
        (
            (milli(a.x), milli(a.y), milli(a.z)),
            a.name.strip(),
            a.residue_name.strip(),
            a.alt_loc or "",
            a.element.strip().upper(),
            a.occupancy,
            a.temp_factor,
            (a.ins_code or "").strip(),
            a.chain_id,
            a.residue_seq,
        )
        for a in structure.atoms
    ]
    return atoms, len(structure.models)


def gemmi_atoms(path):
    """(atoms, model count). Carries both author and label identifiers."""
    structure = gemmi.read_structure(str(path))
    atoms = []
    for model in structure:
        for chain in model:
            for residue in chain:
                icode = residue.seqid.icode.strip()
                label_seq = residue.label_seq if residue.label_seq is not None else residue.seqid.num
                for a in residue:
                    atoms.append(
                        (
                            (milli(a.pos.x), milli(a.pos.y), milli(a.pos.z)),
                            a.name,
                            residue.name,
                            a.altloc if a.altloc != "\0" else "",
                            a.element.name.upper(),
                            a.occ,
                            a.b_iso,
                            icode,
                            chain.name,
                            residue.seqid.num,
                            residue.subchain,
                            label_seq,
                        )
                    )
    return atoms, len(structure)


def compare(ours, theirs, fmt):
    """Mismatch count per field after pairing atoms by coordinate and name."""
    key = lambda atom: (atom[0], atom[1], atom[3], atom[2], atom[5], atom[6])  # noqa: E731
    ours = sorted(ours, key=key)
    theirs = sorted(theirs, key=key)
    counts = dict.fromkeys(FIELDS, 0)
    for a, b in zip(ours, theirs):
        counts["coord"] += a[0] != b[0]
        counts["name"] += a[1] != b[1]
        counts["resname"] += a[2] != b[2]
        counts["altloc"] += a[3] != b[3]
        counts["element"] += a[4] != b[4]
        counts["occupancy"] += abs(a[5] - b[5]) > 0.005
        counts["bfactor"] += abs(a[6] - b[6]) > 0.005
        counts["icode"] += a[7] != b[7]
        counts["chain_auth"] += a[8] != b[8]
        counts["seq_auth"] += a[9] != b[9]
        if fmt == "mmcif":
            counts["chain_label"] += a[8] != b[10]
            counts["seq_label"] += a[9] != b[11]
    if fmt == "pdb":
        counts["chain_label"] = counts["seq_label"] = ""
    return counts


def count_difference_note(ours, theirs):
    """A few atoms present on one side only, to make a count mismatch diagnosable."""
    from collections import Counter

    mine = Counter((a[0], a[1], a[3]) for a in ours)
    other = Counter((a[0], a[1], a[3]) for a in theirs)
    only_ours = list((mine - other).elements())[:3]
    only_theirs = list((other - mine).elements())[:3]
    return f"only pdbrust: {only_ours}; only gemmi: {only_theirs}"


def run_one(job):
    pdb_id, fmt, cache, author_ids = job
    row = dict.fromkeys(COLUMNS, "")
    row.update(pdb_id=pdb_id, format=fmt)
    try:
        path = fetch(pdb_id, FORMATS[fmt], cache)
    except OSError as error:
        row.update(status="download_error", note=str(error))
        return row
    if path is None:
        row["status"] = "no_file"
        return row
    return compare_file(row, path, fmt, author_ids)


def compare_file(row, path, fmt, author_ids=None):
    """Read one file with both tools and fill in the row."""
    try:
        start = time.perf_counter()
        theirs, their_models = gemmi_atoms(path)
        row["seconds_gemmi"] = f"{time.perf_counter() - start:.3f}"
    except Exception as error:  # noqa: BLE001 - any reference failure is recorded, not raised
        row.update(status="gemmi_error", note=str(error)[:300])
        return row
    row.update(
        atoms_gemmi=len(theirs),
        models_gemmi=their_models,
        has_altloc=int(any(a[3] for a in theirs)),
        has_icode=int(any(a[7] for a in theirs)),
    )

    try:
        start = time.perf_counter()
        ours, our_models = pdbrust_atoms(path, fmt, author_ids)
        row["seconds_pdbrust"] = f"{time.perf_counter() - start:.3f}"
    except BaseException as error:  # noqa: BLE001 - includes Rust panics surfaced by PyO3
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        row.update(status="pdbrust_error", note=f"{type(error).__name__}: {error}"[:300])
        return row
    row.update(atoms_pdbrust=len(ours), models_pdbrust=our_models)

    if len(ours) != len(theirs):
        row.update(status="atom_count", match_auth=0, match_label=0, note=count_difference_note(ours, theirs))
        return row

    counts = compare(ours, theirs, fmt)
    row.update({f"mm_{field}": counts[field] for field in FIELDS})
    shared = sum(counts[f] for f in FIELDS[:8])
    auth = shared + counts["chain_auth"] + counts["seq_auth"]
    row["match_auth"] = int(auth == 0)
    if fmt == "mmcif":
        row["match_label"] = int(shared + counts["chain_label"] + counts["seq_label"] == 0)
    row["status"] = "match" if auth == 0 else "field_mismatch"
    return row


def safe_run_one(job):
    try:
        return run_one(job)
    except Exception:  # noqa: BLE001
        row = dict.fromkeys(COLUMNS, "")
        row.update(pdb_id=job[0], format=job[1], status="harness_error", note=traceback.format_exc()[-300:])
        return row


def git_revision():
    try:
        out = subprocess.run(
            ["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"], cwd=HERE, capture_output=True, text=True, check=True
        )
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "parser_v1.tsv")
    parser.add_argument("--label", required=True, help="results directory name, e.g. 0.7.1-main")
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument(
        "--mmcif-ids",
        choices=["default", "label", "author"],
        default="default",
        help="identifiers pdbrust is asked for when reading mmCIF (default: whatever the library does)",
    )
    parser.add_argument("--limit", type=int, help="only the first N entries (for a quick check)")
    args = parser.parse_args()

    with open(args.manifest) as handle:
        rows = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
        ids = [row["pdb_id"] for row in rows]
    if args.limit:
        ids = ids[: args.limit]

    args.cache.mkdir(parents=True, exist_ok=True)
    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)

    jobs = [(pdb_id, fmt, args.cache, {"default": None, "label": False, "author": True}[args.mmcif_ids]) for pdb_id in ids for fmt in FORMATS]
    results = []
    # One task per worker process, so a crash or a very large entry cannot take others with it.
    with ProcessPoolExecutor(max_workers=args.jobs, max_tasks_per_child=1) as pool:
        for done, row in enumerate(pool.map(safe_run_one, jobs), 1):
            results.append(row)
            if done % 200 == 0:
                print(f"{done}/{len(jobs)}", file=sys.stderr, flush=True)

    with open(out_dir / "parser.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)

    info = {
        "component": "parser",
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git_revision(),
        "mmcif_ids": args.mmcif_ids,
        "gemmi": gemmi.__version__,
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "manifest_sha256": hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
        "entries": len(ids),
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "parser_run.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"wrote {out_dir / 'parser.csv'}")


if __name__ == "__main__":
    main()
