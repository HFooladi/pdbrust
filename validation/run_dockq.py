"""Compare pdbrust's DockQ scores with DockQ v2.

Two sets of model/native pairs are scored by both tools:

* **decoys**: for each native two-chain interface taken from a PDB entry, the
  smaller chain is rotated and shifted as a rigid body by three amounts, and
  every atom is given a little noise. The chain correspondence is known, so
  both tools are given it and only the scoring is compared.
* **examples**: the model/native pairs distributed with DockQ
  (``tests/dockq_validation``). Both tools choose the chain correspondence
  themselves, so this also compares the automatic mapping.

One row per interface is written to ``results/<label>/dockq.csv``.

    python validation/run_dockq.py --label 0.8.0-dev

Natives and decoys contain protein atoms only, one alternate location, no
hydrogens; the decoys are synthetic, not docking predictions. Results on
them say that the two programs compute the same numbers from the same
input, not how either behaves on real prediction sets.
"""

import argparse
import csv
import hashlib
import json
import math
import platform
import random
import statistics
import subprocess
import sys
import tempfile
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import gemmi

import pdbrust

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parent / "tests" / "dockq_validation"
# (name, model, native, extra DockQ arguments). In the last pair one residue of
# the model differs from the native, which DockQ accepts only when told to.
EXAMPLE_PAIRS = [
    ("1A2K", "1A2K_model.pdb", "1A2K_native.pdb", []),
    ("1EXB", "1EXB_model.pdb", "1EXB_native.pdb", []),
    ("dimer", "dimer_model.pdb", "dimer_native.pdb", []),
    ("model", "model.pdb", "native.pdb", ["--allowed_mismatches", "1"]),
]
# Rigid-body move of the smaller chain: (name, rotation in degrees, shift in Angstrom).
LEVELS = [("small", 2.0, 0.5), ("medium", 8.0, 2.0), ("large", 20.0, 6.0)]
NOISE = 0.3  # Angstrom, standard deviation per coordinate, every model atom
METRICS = ["fnat", "irmsd", "lrmsd", "dockq"]
COLUMNS = (
    ["case", "kind", "level", "native_chains", "status"]
    + [f"{m}_{tool}" for m in METRICS for tool in ("dockq", "pdbrust")]
    + ["mapping_dockq", "mapping_pdbrust", "note"]
)
MAX_ATOMS = 30_000
MIN_RESIDUES = 30
MIN_CONTACTS = 10


def quality(score):
    return "incorrect" if score < 0.23 else "acceptable" if score < 0.49 else "medium" if score < 0.80 else "high"


# --------------------------------------------------------------------------- natives and decoys


def protein_chains(structure):
    """First model reduced to protein atoms: no water, ligands, hydrogens or second conformers."""
    structure.setup_entities()
    structure.remove_alternative_conformations()
    structure.remove_hydrogens()
    structure.remove_ligands_and_waters()
    structure.remove_empty_chains()
    chains = []
    for chain in structure[0]:
        polymer = chain.get_polymer()
        if polymer.check_polymer_type() in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD):
            if len(polymer) >= MIN_RESIDUES and len(chain.name) == 1:
                chains.append(chain)
    return chains


def ca_contacts(chain_a, chain_b, cutoff=8.0):
    a = [r["CA"][0].pos for r in chain_a if r.find_atom("CA", "*")]
    b = [r["CA"][0].pos for r in chain_b if r.find_atom("CA", "*")]
    return sum(1 for p in a for q in b if p.dist(q) < cutoff)


def find_interface(path):
    """Names of the first pair of protein chains in contact, or None."""
    structure = gemmi.read_structure(str(path))
    if len(structure) == 0:
        return None
    chains = protein_chains(structure)
    for i, chain_a in enumerate(chains):
        for chain_b in chains[i + 1 :]:
            if ca_contacts(chain_a, chain_b) >= MIN_CONTACTS:
                return chain_a.name, chain_b.name
    return None


def make_manifest(parser_manifest, parser_results, cache, out, seed, count):
    with open(parser_results) as handle:
        atoms = {r["pdb_id"]: int(r["atoms_gemmi"]) for r in csv.DictReader(handle) if r["format"] == "pdb" and r["atoms_gemmi"]}
    with open(parser_manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    pool = sorted(e["pdb_id"] for e in entries if e["method"] == "xray" and atoms.get(e["pdb_id"], MAX_ATOMS + 1) <= MAX_ATOMS)
    random.Random(seed).shuffle(pool)
    chosen = []
    for pdb_id in pool:
        pair = find_interface(cache / f"{pdb_id}.pdb.gz")
        if pair:
            chosen.append((pdb_id, *pair))
        if len(chosen) == count:
            break
    with open(out, "w") as handle:
        handle.write(f"# seed={seed} source={parser_manifest.name} max_atoms={MAX_ATOMS} first protein chain pair in contact\n")
        handle.write("pdb_id\tchain_1\tchain_2\n")
        for row in sorted(chosen):
            handle.write("\t".join(row) + "\n")
    print(f"wrote {len(chosen)} interfaces to {out}")


def rotation_matrix(axis, degrees):
    x, y, z = axis
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    t = 1 - c
    return [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]


def random_unit(rng):
    while True:
        v = [rng.gauss(0, 1) for _ in range(3)]
        norm = math.sqrt(sum(c * c for c in v))
        if norm > 1e-6:
            return [c / norm for c in v]


def write_native_and_decoys(pdb_path, chain_1, chain_2, workdir, seed):
    """Writes native.pdb (chains renamed A and B) and one decoy per level. Returns their paths."""
    structure = gemmi.read_structure(str(pdb_path))
    chains = {c.name: c for c in protein_chains(structure)}
    native = gemmi.Structure()
    native.cell = structure.cell
    native.spacegroup_hm = structure.spacegroup_hm
    model = gemmi.Model(1)
    for new_name, old_name in (("A", chain_1), ("B", chain_2)):
        chain = chains[old_name].clone() if hasattr(chains[old_name], "clone") else chains[old_name]
        chain.name = new_name
        model.add_chain(chain)
    native.add_model(model)
    native.setup_entities()
    native_path = Path(workdir) / "native.pdb"
    native.write_pdb(str(native_path))

    paths = {}
    sizes = {c.name: len(c) for c in native[0]}
    moved = "A" if sizes["A"] < sizes["B"] else "B"
    for level, degrees, shift in LEVELS:
        rng = random.Random(f"{seed}:{pdb_path.name}:{level}")
        decoy = native.clone()
        chain = decoy[0][moved]
        positions = [a.pos for r in chain for a in r]
        centre = [sum(p[i] for p in positions) / len(positions) for i in range(3)]
        matrix = rotation_matrix(random_unit(rng), degrees)
        direction = random_unit(rng)
        for residue in chain:
            for atom in residue:
                rel = [atom.pos[i] - centre[i] for i in range(3)]
                new = [sum(matrix[i][j] * rel[j] for j in range(3)) + centre[i] + shift * direction[i] for i in range(3)]
                atom.pos = gemmi.Position(*new)
        for ch in decoy[0]:
            for residue in ch:
                for atom in residue:
                    atom.pos = gemmi.Position(*(atom.pos[i] + rng.gauss(0, NOISE) for i in range(3)))
        path = Path(workdir) / f"decoy_{level}.pdb"
        decoy.write_pdb(str(path))
        paths[level] = path
    return native_path, paths


# --------------------------------------------------------------------------- scoring


def score_dockq_explicit(model_path, native_path):
    from DockQ.DockQ import load_PDB, run_on_all_native_interfaces

    model, native = load_PDB(str(model_path)), load_PDB(str(native_path))
    results, _ = run_on_all_native_interfaces(model, native, chain_map={"A": "A", "B": "B"})
    r = results["AB"]
    return {"fnat": r["fnat"], "irmsd": r["iRMSD"], "lrmsd": r["LRMSD"], "dockq": r["DockQ"]}


def score_pdbrust_explicit(model_path, native_path):
    options = pdbrust.DockQOptions(chain_mapping=pdbrust.ChainMappingStrategy.explicit([("A", "A"), ("B", "B")]))
    result = pdbrust.parse_pdb_file(model_path).dockq_to_with_options(pdbrust.parse_pdb_file(native_path), options)
    if result.num_interfaces != 1:
        raise RuntimeError(f"{result.num_interfaces} interfaces scored, expected 1")
    i = result.interfaces[0]
    return {"fnat": i.fnat, "irmsd": i.irmsd, "lrmsd": i.lrmsd, "dockq": i.dockq}


def run_decoys(job):
    pdb_id, chain_1, chain_2, cache, seed = job
    rows = []
    with tempfile.TemporaryDirectory() as workdir:
        try:
            native_path, decoys = write_native_and_decoys(cache / f"{pdb_id}.pdb.gz", chain_1, chain_2, workdir, seed)
        except Exception as error:  # noqa: BLE001
            row = dict.fromkeys(COLUMNS, "")
            row.update(case=pdb_id, kind="decoy", status="setup_error", note=str(error)[:200])
            return [row]
        for level, path in decoys.items():
            row = dict.fromkeys(COLUMNS, "")
            row.update(case=pdb_id, kind="decoy", level=level, native_chains=f"{chain_1}-{chain_2}")
            try:
                reference = score_dockq_explicit(path, native_path)
            except Exception as error:  # noqa: BLE001 - a reference failure is recorded, not raised
                row.update(status="dockq_error", note=f"{type(error).__name__}: {error}"[:200])
                rows.append(row)
                continue
            row.update({f"{m}_dockq": f"{reference[m]:.4f}" for m in METRICS})
            try:
                ours = score_pdbrust_explicit(path, native_path)
            except BaseException as error:  # noqa: BLE001 - includes Rust panics surfaced by PyO3
                if isinstance(error, (KeyboardInterrupt, SystemExit)):
                    raise
                row.update(status="pdbrust_error", note=f"{type(error).__name__}: {error}"[:200])
                rows.append(row)
                continue
            row.update({f"{m}_pdbrust": f"{ours[m]:.4f}" for m in METRICS})
            row["status"] = "ok"
            rows.append(row)
    return rows


def run_example(name, model_file, native_file, extra_args):
    """Both tools choose the chain mapping. One row per native interface DockQ reports."""
    model_path, native_path = EXAMPLES / model_file, EXAMPLES / native_file
    with tempfile.TemporaryDirectory() as workdir:
        out = Path(workdir) / "dockq.json"
        done = subprocess.run(
            [str(Path(sys.executable).parent / "DockQ"), str(model_path), str(native_path), "--json", str(out), *extra_args],
            capture_output=True,
            text=True,
        )
        if not out.exists():
            row = dict.fromkeys(COLUMNS, "")
            row.update(case=name, kind="example", status="dockq_error", note=(done.stderr or done.stdout)[-200:])
            return [row], None
        reference = json.loads(out.read_text())

    rows = []
    try:
        result = pdbrust.parse_pdb_file(model_path).dockq_to(pdbrust.parse_pdb_file(native_path))
        ours = {frozenset((i.native_receptor_chain, i.native_ligand_chain)): i for i in result.interfaces}
        ours_total, ours_mapping, error = result.total_dockq, result.chain_mapping, ""
    except BaseException as exc:  # noqa: BLE001
        if isinstance(exc, (KeyboardInterrupt, SystemExit)):
            raise
        ours, ours_total, ours_mapping, error = {}, None, [], f"{type(exc).__name__}: {exc}"[:200]

    # DockQ's map is {native chain: model chain}; show both as native:model pairs.
    ref_map = ",".join(f"{n}:{m}" for n, m in sorted(reference["best_mapping"].items()))
    our_map = ",".join(f"{n}:{m}" for n, m in sorted((native, model) for model, native in ours_mapping))
    for key, r in reference["best_result"].items():
        row = dict.fromkeys(COLUMNS, "")
        row.update(case=name, kind="example", native_chains=f"{key[0]}-{key[1]}", mapping_dockq=ref_map, mapping_pdbrust=our_map)
        row.update(
            fnat_dockq=f"{r['fnat']:.4f}",
            irmsd_dockq=f"{r['iRMSD']:.4f}",
            lrmsd_dockq=f"{r['LRMSD']:.4f}",
            dockq_dockq=f"{r['DockQ']:.4f}",
        )
        i = ours.get(frozenset(key))
        if error:
            row.update(status="pdbrust_error", note=error)
        elif i is None:
            row.update(status="interface_missing", note="pdbrust did not score this native interface")
        else:
            row.update(
                status="ok",
                fnat_pdbrust=f"{i.fnat:.4f}",
                irmsd_pdbrust=f"{i.irmsd:.4f}",
                lrmsd_pdbrust=f"{i.lrmsd:.4f}",
                dockq_pdbrust=f"{i.dockq:.4f}",
            )
        rows.append(row)
    total = (name, reference["GlobalDockQ"], ours_total, ref_map, our_map, len(reference["best_result"]), len(ours))
    return rows, total


# --------------------------------------------------------------------------- summary


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


def summarize(rows, totals, info):
    decoys = [r for r in rows if r["kind"] == "decoy"]
    status = Counter(r["status"] for r in decoys)
    scored = [r for r in decoys if r["status"] == "ok"]

    def delta(r, metric):
        return abs(float(r[f"{metric}_pdbrust"]) - float(r[f"{metric}_dockq"]))

    out = [
        f"# DockQ compared with DockQ v2: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}), DockQ {info['dockq']}, "
        f"{info['entries']} native interfaces from `{info['manifest']}`, run {info['date']}.",
        "",
        "Generated by `validation/run_dockq.py`; do not edit by hand.",
        "",
        "## Decoys (chain correspondence given to both tools)",
        "",
        table(
            ["Decoys", "Scored by both", "pdbrust error", "DockQ error", "Setup error"],
            [[len(decoys), status["ok"], status["pdbrust_error"], status["dockq_error"], status["setup_error"]]],
        ),
        "",
    ]
    if scored:
        body = []
        for level in ["all"] + [name for name, _, _ in LEVELS]:
            group = [r for r in scored if level in ("all", r["level"])]
            if not group:
                continue
            within = sum(delta(r, "dockq") <= 0.01 for r in group)
            same_class = sum(quality(float(r["dockq_pdbrust"])) == quality(float(r["dockq_dockq"])) for r in group)
            body.append(
                [
                    level,
                    len(group),
                    f"{within} ({100 * within / len(group):.1f}%)",
                    f"{same_class} ({100 * same_class / len(group):.1f}%)",
                    f"{statistics.median(float(r['dockq_dockq']) for r in group):.3f}",
                ]
                + [f"{statistics.median(delta(r, m) for r in group):.4f} / {max(delta(r, m) for r in group):.4f}" for m in METRICS]
            )
        out += [
            table(
                [
                    "Move",
                    "Decoys",
                    "DockQ within 0.01",
                    "Same quality class",
                    "Median DockQ (DockQ v2)",
                    "fnat: median / max abs. difference",
                    "iRMSD (A)",
                    "LRMSD (A)",
                    "DockQ",
                ],
                body,
            ),
            "",
            "Differences are absolute, pdbrust minus DockQ v2.",
            "",
        ]
        worst = sorted(scored, key=lambda r: -delta(r, "dockq"))[:10]
        out += ["### Ten largest DockQ differences", ""]
        out.append(
            table(
                ["Entry", "Move", "DockQ v2: fnat / iRMSD / LRMSD / DockQ", "pdbrust: fnat / iRMSD / LRMSD / DockQ"],
                [
                    [
                        r["case"],
                        r["level"],
                        " / ".join(r[f"{m}_dockq"] for m in METRICS),
                        " / ".join(r[f"{m}_pdbrust"] for m in METRICS),
                    ]
                    for r in worst
                ],
            )
        )
        errors = Counter(r["note"].split(":")[0][:70] for r in decoys if r["status"] == "pdbrust_error")
        if errors:
            out += ["", "### pdbrust errors", "", table(["Message starts", "Decoys"], errors.most_common(8))]

    out += ["", "## DockQ's example pairs (each tool chooses the chain correspondence)", ""]
    out.append(
        table(
            [
                "Pair",
                "Total DockQ, DockQ v2",
                "Total DockQ, pdbrust",
                "Mapping native:model, DockQ v2",
                "Mapping native:model, pdbrust",
                "Interfaces DockQ v2 / pdbrust",
            ],
            [
                [name, f"{ref:.3f}", "error" if ours is None else f"{ours:.3f}", ref_map, our_map, f"{n_ref} / {n_ours}"]
                for name, ref, ours, ref_map, our_map, n_ref, n_ours in totals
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
    from importlib.metadata import version

    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--manifest", type=Path, default=HERE / "manifests" / "dockq_v1.tsv")
    parser.add_argument("--label")
    parser.add_argument("--cache", type=Path, default=HERE / "data" / "structures")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--seed", type=int, default=20261216)
    parser.add_argument("--make-manifest", type=Path, metavar="PARSER_CSV")
    parser.add_argument("--count", type=int, default=300, help="interfaces in a new manifest")
    args = parser.parse_args()

    if args.make_manifest:
        make_manifest(HERE / "manifests" / "parser_v1.tsv", args.make_manifest, args.cache, args.manifest, args.seed, args.count)
        return
    if not args.label:
        parser.error("--label is required")

    with open(args.manifest) as handle:
        entries = list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))
    if args.limit:
        entries = entries[: args.limit]

    jobs = [(e["pdb_id"], e["chain_1"], e["chain_2"], args.cache, args.seed) for e in entries]
    rows = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for group in pool.map(run_decoys, jobs):
            rows.extend(group)
    totals = []
    for name, model_file, native_file, extra_args in EXAMPLE_PAIRS:
        example_rows, total = run_example(name, model_file, native_file, extra_args)
        rows.extend(example_rows)
        if total:
            totals.append(total)

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "dockq.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    info = {
        "component": "dockq",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": git_revision(),
        "dockq": version("DockQ"),
        "gemmi": gemmi.__version__,
        "python": platform.python_version(),
        "manifest": args.manifest.name,
        "manifest_sha256": hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
        "entries": len(entries),
        "seed": args.seed,
        "levels": LEVELS,
        "noise": NOISE,
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "dockq_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, totals, info)
    (out_dir / "dockq_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
