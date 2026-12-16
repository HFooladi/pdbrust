"""Check pdbrust's primary-conformer selection against a second implementation.

`PdbStructure.primary_conformer()` keeps, per residue, the alternate location
with the highest mean occupancy (the first on a tie). No reference tool has
exactly this rule: gemmi keeps the first alternate location. So the rule is
written a second time here, on the structure as gemmi reads it, and the two
sets of atoms are compared. gemmi's own choice is reported next to it.

    python validation/run_conformers.py --label 0.8.0-dev

Uses the PDB-format files of the parser manifest.
"""

import argparse
import csv
import json
import platform
import subprocess
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import gemmi

import pdbrust

HERE = Path(__file__).resolve().parent
COLUMNS = [
    "pdb_id",
    "status",
    "atoms",
    "atoms_with_altloc",
    "kept_pdbrust",
    "kept_reference",
    "only_pdbrust",
    "only_reference",
    "duplicates",
    "kept_gemmi_first",
    "differs_from_first",
    "note",
]


def reference_selection(structure):
    """The rule, written against gemmi's data model. Returns a list of atom keys."""
    kept = []
    for model in structure:
        for chain in model:
            residues = list(chain)
            start = 0
            while start < len(residues):
                end = start + 1
                while end < len(residues) and residues[end].seqid == residues[start].seqid:
                    end += 1
                # (residue name, atom) in file order for one position in the chain
                atoms = [(r.name, a) for r in residues[start:end] for a in r]
                seqid = residues[start].seqid
                start = end

                occupancy = {}
                for _, atom in atoms:
                    if atom.altloc != "\0":
                        occupancy.setdefault(atom.altloc, []).append(atom.occ)
                if not occupancy:
                    chosen, chosen_name = None, None
                else:
                    chosen = None
                    for code, values in occupancy.items():
                        mean = sum(values) / len(values)
                        if chosen is None or mean > best + 1e-6:
                            chosen, best = code, mean
                    chosen_name = next(name for name, a in atoms if a.altloc == chosen)

                selected = [(n, a) for n, a in atoms if a.altloc == "\0" or a.altloc == chosen]
                have = {(n, a.name) for n, a in selected}
                if chosen is not None:
                    fallback = {}
                    for name, atom in atoms:
                        key = (name, atom.name)
                        if name != chosen_name or key in have:
                            continue
                        if key not in fallback or atom.occ > fallback[key].occ + 1e-6:
                            fallback[key] = atom
                    selected += [(key[0], atom) for key, atom in fallback.items()]
                for name, atom in selected:
                    kept.append(
                        (chain.name, seqid.num, seqid.icode.strip(), name, atom.name, round(atom.pos.x, 3), round(atom.pos.y, 3), round(atom.pos.z, 3))
                    )
    return kept


def run_entry(job):
    pdb_id, path = job
    row = dict.fromkeys(COLUMNS, "")
    row["pdb_id"] = pdb_id
    try:
        structure = gemmi.read_structure(str(path))
        reference = Counter(reference_selection(structure))
        ours_structure = pdbrust.parse_gzip_pdb_file(str(path))
        primary = ours_structure.primary_conformer()
        ours = Counter(
            (a.chain_id, a.residue_seq, (a.ins_code or "").strip(), a.residue_name, a.name.strip(), round(a.x, 3), round(a.y, 3), round(a.z, 3))
            for a in primary.atoms
        )
        with_altloc = sum(1 for a in ours_structure.atoms if a.alt_loc)
        total = len(ours_structure.atoms)
        # An atom listed twice in one residue of one model after selection.
        identities = Counter()
        for a in primary.atoms:
            identities[(a.chain_id, a.residue_seq, a.ins_code, a.residue_name, a.name)] += 1
        models = max(len(structure), 1)
        duplicates = sum(1 for count in identities.values() if count > models)
        first = gemmi.read_structure(str(path))
        first.remove_alternative_conformations()
        first_atoms = Counter(
            (ch.name, r.seqid.num, r.seqid.icode.strip(), r.name, a.name, round(a.pos.x, 3), round(a.pos.y, 3), round(a.pos.z, 3))
            for m in first
            for ch in m
            for r in ch
            for a in r
        )
        row.update(
            status="ok",
            atoms=total,
            atoms_with_altloc=with_altloc,
            kept_pdbrust=sum(ours.values()),
            kept_reference=sum(reference.values()),
            only_pdbrust=sum((ours - reference).values()),
            only_reference=sum((reference - ours).values()),
            duplicates=duplicates,
            kept_gemmi_first=sum(first_atoms.values()),
            differs_from_first=sum((ours - first_atoms).values()),
        )
    except BaseException as error:  # noqa: BLE001
        if isinstance(error, (KeyboardInterrupt, SystemExit)):
            raise
        row.update(status="error", note=f"{type(error).__name__}: {error}"[:200])
    return row


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


def summarize(rows, info):
    ok = [r for r in rows if r["status"] == "ok"]
    alt = [r for r in ok if int(r["atoms_with_altloc"]) > 0]
    plain = [r for r in ok if int(r["atoms_with_altloc"]) == 0]
    same = [r for r in alt if int(r["only_pdbrust"]) == 0 and int(r["only_reference"]) == 0]
    unchanged = [r for r in plain if int(r["kept_pdbrust"]) == int(r["atoms"])]
    out = [
        f"# Primary conformer: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}), gemmi {info['gemmi']}, {len(rows)} PDB-format files of "
        f"`{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_conformers.py`; do not edit by hand.",
        "",
        table(
            ["", "Entries"],
            [
                ["Read by both", len(ok)],
                ["Errors", len(rows) - len(ok)],
                ["Without alternate locations", len(plain)],
                ["... returned unchanged", len(unchanged)],
                ["With alternate locations", len(alt)],
                ["... same atoms as the second implementation", len(same)],
                ["... an atom kept twice", sum(1 for r in alt if int(r["duplicates"]) > 0)],
            ],
        ),
        "",
        table(
            ["In entries with alternate locations", "Atoms"],
            [
                ["Read", sum(int(r["atoms"]) for r in alt)],
                ["With an alternate-location code", sum(int(r["atoms_with_altloc"]) for r in alt)],
                ["Kept by pdbrust", sum(int(r["kept_pdbrust"]) for r in alt)],
                ["Kept by pdbrust only", sum(int(r["only_pdbrust"]) for r in alt)],
                ["Kept by the second implementation only", sum(int(r["only_reference"]) for r in alt)],
                ["Kept by gemmi (first alternate location)", sum(int(r["kept_gemmi_first"]) for r in alt)],
                ["Kept by pdbrust at another position than gemmi", sum(int(r["differs_from_first"]) for r in alt)],
            ],
        ),
        "",
        f"Entries where the choice differs from the first alternate location: "
        f"{sum(1 for r in alt if int(r['differs_from_first']) > 0)} of {len(alt)}.",
    ]
    differ = [r for r in alt if r not in same][:10]
    if differ:
        out += ["", "## Entries that differ from the second implementation", ""]
        out.append(table(["Entry", "pdbrust only", "second implementation only"], [[r["pdb_id"], r["only_pdbrust"], r["only_reference"]] for r in differ]))
    errors = Counter(r["note"][:80] for r in rows if r["status"] != "ok")
    if errors:
        out += ["", "## Errors", "", table(["Message starts", "Entries"], errors.most_common(8))]
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "parser_v1.tsv")
    parser.add_argument("--label", required=True)
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    jobs = [(e["pdb_id"], args.cache / f"{e['pdb_id']}.pdb.gz") for e in entries]
    jobs = [j for j in jobs if j[1].exists()]
    if args.limit:
        jobs = jobs[: args.limit]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(run_entry, jobs, chunksize=4))

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "conformers.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    git = subprocess.run(["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    info = {
        "component": "conformers",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git or "unknown",
        "gemmi": gemmi.__version__,
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "entries": len(rows),
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "conformers_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "conformers_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
