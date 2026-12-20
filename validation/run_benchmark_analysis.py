"""Time pdbrust's analyses against the reference tools they are validated with.

| Analysis | pdbrust | Reference |
|---|---|---|
| Secondary structure | `assign_secondary_structure()` | mkdssp |
| lDDT, all atoms | `lddt_to()` | OpenStructure (`lDDTScorer`, and `ost compare-structures`) |
| DockQ, one interface | `dockq_to_with_options()` | DockQ v2 (`run_on_all_native_interfaces`, and the `DockQ` command) |

Every measurement starts from files on disk and ends with the result in
memory (or, for a command, written to its output file), so reading the files
is part of every time. Two kinds of time are reported:

* **call**: the files are read and the analysis is run by a function call
  inside a Python process that is already running, repeated at least
  `--repetitions` times and for at least `--seconds` seconds after one
  untimed call. This is what a script that processes many structures pays
  per structure.
* **command**: a new process is started for every repetition (`mkdssp`,
  `ost compare-structures`, `DockQ`, and for pdbrust a Python process that
  imports the package and makes one call). This is what a single use from the
  shell costs, and includes starting the program.

mkdssp is a program only, so it has no "call" time. Everything is pinned to
one CPU core with thread pools limited to one thread.

The tools do not do exactly the same work: mkdssp also computes solvent
accessibility and writes a complete annotated file; `ost compare-structures`
also checks and maps chains. The result each tool returned is recorded next
to its time.

Inputs (built once under `data/benchmark_analysis`):

* secondary structure: the mmCIF files of 1CRN, 4HHB and 1AON;
* lDDT: the protein atoms of the same entries as the reference, and a copy
  with 0.5 A of noise on every coordinate as the model;
* DockQ: two chains in contact (4HHB A and B, 1AON A and B) as the native,
  and the "medium" decoy of `run_dockq.py` as the model; both tools are told
  which chain is which.

    python validation/run_benchmark_analysis.py --label <label>
"""

import argparse
import csv
import json
import os
import platform
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

# OpenStructure runs a script without defining __file__.
SCRIPT = Path(globals().get("__file__", sys.argv[0])).resolve()
HERE = SCRIPT.parent
ENTRIES = ["1CRN", "4HHB", "1AON"]
DOCKQ_PAIRS = [("4HHB", "A", "B"), ("1AON", "A", "B")]
LDDT_NOISE = 0.5
COLUMNS = ["analysis", "input", "tool", "kind", "repetitions", "median_ms", "min_ms", "q1_ms", "q3_ms", "result", "note"]
TITLES = {"dssp": "Secondary structure", "lddt": "lDDT (all atoms)", "dockq": "DockQ (one interface)"}
RESULT_NAMES = {"dssp": "residues assigned", "lddt": "lDDT", "dockq": "DockQ"}
REFERENCE = {"dssp": "mkdssp", "lddt": "OpenStructure", "dockq": "DockQ v2"}


# --------------------------------------------------------------------------- the calls


def call(tool, analysis, files):
    """A function that reads the files and runs the analysis once, returning the result as a number."""
    if tool == "pdbrust":
        import pdbrust

        if analysis == "dssp":
            return lambda: len(pdbrust.parse_mmcif_file(files[0]).assign_secondary_structure().residue_assignments)
        if analysis == "lddt":
            selection = pdbrust.AtomSelection.all_atoms()
            return lambda: pdbrust.parse_pdb_file(files[0]).lddt_to(pdbrust.parse_pdb_file(files[1]), selection).score
        if analysis == "dockq":
            mapping = pdbrust.ChainMappingStrategy.explicit([("A", "A"), ("B", "B")])

            def dockq():
                options = pdbrust.DockQOptions(chain_mapping=mapping)
                result = pdbrust.parse_pdb_file(files[0]).dockq_to_with_options(pdbrust.parse_pdb_file(files[1]), options)
                return result.interfaces[0].dockq

            return dockq
    if tool == "OpenStructure" and analysis == "lddt":
        import ost
        from ost import io
        from ost.mol.alg import lddt

        ost.PushVerbosityLevel(-1)

        def ost_lddt():
            model, reference = io.LoadPDB(files[0]), io.LoadPDB(files[1])
            mapping = {chain.GetName(): chain.GetName() for chain in model.chains}
            return lddt.lDDTScorer(reference).lDDT(model, chain_mapping=mapping)[0]

        return ost_lddt
    if tool == "DockQ v2" and analysis == "dockq":
        from DockQ.DockQ import load_PDB, run_on_all_native_interfaces

        def dockq_v2():
            model, native = load_PDB(files[0]), load_PDB(files[1])
            results, _ = run_on_all_native_interfaces(model, native, chain_map={"A": "A", "B": "B"})
            return results["AB"]["DockQ"]

        return dockq_v2
    raise ValueError(f"{tool} has no call for {analysis}")


def worker(tool, analysis, files, repetitions, seconds):
    """Runs in a process of its own; prints one line of JSON. With zero repetitions: one call and nothing else."""
    function = call(tool, analysis, files)
    result = function()
    times = []
    start = time.perf_counter()
    while repetitions and (len(times) < repetitions or time.perf_counter() - start < seconds):
        t = time.perf_counter()
        function()
        times.append(time.perf_counter() - t)
    print(json.dumps({"result": result, "times": times}))


# --------------------------------------------------------------------------- inputs


def fetch(directory, entry, extension):
    import urllib.request

    path = directory / f"{entry}.{extension}"
    if not path.exists():
        directory.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{path.name}", path)
    return path


def lddt_pair(source, directory):
    """(model, reference): the protein atoms of the entry, and a copy with noise on every coordinate."""
    import gemmi

    model_path, reference_path = directory / f"{source.stem}_lddt_model.pdb", directory / f"{source.stem}_lddt_reference.pdb"
    if model_path.exists() and reference_path.exists():
        return model_path, reference_path
    structure = gemmi.read_structure(str(source))
    del structure[1:]
    structure.remove_hydrogens()
    structure.remove_alternative_conformations()
    structure.remove_ligands_and_waters()
    structure.remove_empty_chains()
    structure.write_pdb(str(reference_path))
    rng = random.Random(f"lddt:{source.stem}")
    for chain in structure[0]:
        for residue in chain:
            for atom in residue:
                atom.pos = gemmi.Position(*(atom.pos[i] + rng.gauss(0, LDDT_NOISE) for i in range(3)))
    structure.write_pdb(str(model_path))
    return model_path, reference_path


def dockq_pair(source, chain_1, chain_2, directory):
    """(model, native): two chains renamed A and B, and the medium decoy of run_dockq.py."""
    from run_dockq import write_native_and_decoys

    model_path, native_path = directory / f"{source.stem}_dockq_model.pdb", directory / f"{source.stem}_dockq_native.pdb"
    if model_path.exists() and native_path.exists():
        return model_path, native_path
    with tempfile.TemporaryDirectory() as workdir:
        native, decoys = write_native_and_decoys(source, chain_1, chain_2, workdir, "benchmark")
        native_path.write_bytes(native.read_bytes())
        model_path.write_bytes(decoys["medium"].read_bytes())
    return model_path, native_path


# --------------------------------------------------------------------------- timing


def environment():
    return dict(os.environ, RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")


def pinned(command, core):
    return command if core is None else ["taskset", "-c", str(core)] + command


def time_call(interpreter, tool, analysis, files, args):
    command = interpreter + [str(SCRIPT), "--worker", tool, analysis, str(args.repetitions), str(args.seconds)]
    done = subprocess.run(pinned(command + [str(f) for f in files], args.core), capture_output=True, text=True, env=environment())
    if done.returncode != 0:
        return None, None, (done.stderr.strip().splitlines() or ["failed"])[-1][:200]
    out = json.loads(done.stdout.strip().splitlines()[-1])
    return out["times"], out["result"], ""


def time_command(command, read_result, args):
    """Wall time of the whole command, a new process each time. The first run is not timed."""
    command = pinned([str(part) for part in command], args.core)
    times, result = [], None
    start = time.perf_counter()
    first = True
    while first or len(times) < args.repetitions or time.perf_counter() - start < args.seconds:
        t = time.perf_counter()
        done = subprocess.run(command, capture_output=True, text=True, env=environment())
        elapsed = time.perf_counter() - t
        if done.returncode != 0:
            return None, None, ((done.stderr or done.stdout).strip().splitlines() or ["failed"])[-1][:200]
        if first:
            first = False
            result = read_result(done)
            start = time.perf_counter()
        else:
            times.append(elapsed)
    return times, result, ""


def measurements(args, inputs, work):
    """Yields (analysis, input, tool, kind, times, result, note)."""
    python = [sys.executable]
    script = str(SCRIPT)
    out = work / "out"

    def worker_result(done):
        return json.loads(done.stdout.strip().splitlines()[-1])["result"]

    def once(tool, analysis, files):
        return python + [script, "--worker", tool, analysis, "0", "0"] + [str(f) for f in files]

    for entry in ENTRIES:
        cif = inputs["dssp"][entry]
        yield "dssp", entry, "pdbrust", "call", *time_call(python, "pdbrust", "dssp", [cif], args)
        yield "dssp", entry, "pdbrust", "command", *time_command(once("pdbrust", "dssp", [cif]), worker_result, args)

        def dssp_residues(_done):
            import gemmi

            return len(gemmi.cif.read(str(out)).sole_block().find("_dssp_struct_summary.", ["label_seq_id"]))

        command = [args.mkdssp, "--output-format", "mmcif", "--quiet", cif, out]
        yield "dssp", entry, "mkdssp", "command", *time_command(command, dssp_residues, args)

    for entry in ENTRIES:
        pair = inputs["lddt"][entry]
        yield "lddt", entry, "pdbrust", "call", *time_call(python, "pdbrust", "lddt", pair, args)
        yield "lddt", entry, "pdbrust", "command", *time_command(once("pdbrust", "lddt", pair), worker_result, args)
        yield "lddt", entry, "OpenStructure", "call", *time_call([str(args.ost)], "OpenStructure", "lddt", pair, args)

        import gemmi

        chains = [chain.name for chain in gemmi.read_structure(str(pair[1]))[0]]
        command = [args.ost, "compare-structures", "-m", pair[0], "-r", pair[1], "-o", out, "--lddt",
                   "--lddt-no-stereochecks", "-rna", "-c", *[f"{c}:{c}" for c in chains]]  # fmt: skip
        yield "lddt", entry, "OpenStructure", "command", *time_command(command, lambda _: json.loads(out.read_text())["lddt"], args)

    for entry, _, _ in DOCKQ_PAIRS:
        pair = inputs["dockq"][entry]
        yield "dockq", entry, "pdbrust", "call", *time_call(python, "pdbrust", "dockq", pair, args)
        yield "dockq", entry, "pdbrust", "command", *time_command(once("pdbrust", "dockq", pair), worker_result, args)
        yield "dockq", entry, "DockQ v2", "call", *time_call(python, "DockQ v2", "dockq", pair, args)
        command = [Path(sys.executable).parent / "DockQ", pair[0], pair[1], "--mapping", "AB:AB", "--json", out]
        yield "dockq", entry, "DockQ v2", "command", *time_command(
            command, lambda _: json.loads(out.read_text())["best_result"]["AB"]["DockQ"], args
        )


# --------------------------------------------------------------------------- report


def milliseconds(value):
    return f"{value:.3g}" if value < 100 else f"{value:.0f}"


def summarize(rows, info):
    lines = [
        f"# Analyses, time per structure: {info['label']}",
        "",
        f"pdbrust {info['pdbrust']} ({info['pdbrust_git']}) against mkdssp {info['mkdssp']}, OpenStructure {info['ost']} "
        f"and DockQ {info['dockq']}; Python {info['python']}; {info['cpu']}, one core; run {info['date']}.",
        "",
        "Generated by `validation/run_benchmark_analysis.py`; do not edit by hand.",
        "",
        f"Median of at least {info['repetitions']} repetitions (and at least {info['seconds']} s), in milliseconds, from "
        "files on disk to the result. **call**: a function call in a Python process that is already running. "
        "**command**: a new process for every repetition, as when the tool is run once from the shell (for pdbrust: "
        "starting Python, importing the package, one call). In brackets: the time relative to pdbrust's time of the "
        "same kind; above 1 is slower than pdbrust.",
    ]
    for analysis, title in TITLES.items():
        group = [r for r in rows if r["analysis"] == analysis]
        inputs = list(dict.fromkeys(r["input"] for r in group))
        lines += ["", f"## {title}", "", "| Tool | Kind | " + " | ".join(inputs) + " |", "|---|---|" + "---|" * len(inputs)]
        for tool, kind in dict.fromkeys((r["tool"], r["kind"]) for r in group):
            cells = []
            for name in inputs:
                row = next(r for r in group if (r["tool"], r["kind"], r["input"]) == (tool, kind, name))
                base = next(r for r in group if (r["tool"], r["kind"], r["input"]) == ("pdbrust", kind, name))
                if row["median_ms"] == "":
                    cells.append("failed")
                elif base["median_ms"] == "" or tool == "pdbrust":
                    cells.append(milliseconds(row["median_ms"]))
                else:
                    cells.append(f"{milliseconds(row['median_ms'])} ({row['median_ms'] / base['median_ms']:.3g}×)")
            lines.append(f"| {tool} | {kind} | " + " | ".join(cells) + " |")
        lines += ["", f"Result returned ({RESULT_NAMES[analysis]}):", "", "| Tool | Kind | " + " | ".join(inputs) + " |"]
        lines.append("|---|---|" + "---|" * len(inputs))
        for tool, kind in dict.fromkeys((r["tool"], r["kind"]) for r in group):
            cells = [
                str(next(r for r in group if (r["tool"], r["kind"], r["input"]) == (tool, kind, name))["result"])
                for name in inputs
            ]
            lines.append(f"| {tool} | {kind} | " + " | ".join(cells) + " |")
    lines += [
        "",
        "## What is and is not the same work",
        "",
        "- mkdssp also computes solvent accessibility and writes a complete annotated mmCIF file; pdbrust assigns the "
        "secondary structure only. mkdssp is a program, so it has no call time.",
        "- lDDT: the reference is the protein atoms of the entry and the model is a copy with "
        f"{LDDT_NOISE} Å of noise on every coordinate. `ost compare-structures` also checks the structures and maps "
        "the chains; OpenStructure's stereochemistry checks are switched off, as pdbrust has none.",
        "- DockQ: two chains as the native and a rigid-body decoy as the model; both tools are told which chain is "
        "which, so no chain mapping is searched for.",
        "- Sizes: 1CRN has 327 atoms, 4HHB 4,779 and 1AON 58,870 in the deposited files; the DockQ inputs are two "
        "chains of 4HHB and of 1AON.",
    ]
    failed = [r for r in rows if r["note"]]
    if failed:
        lines += ["", "## Notes", ""] + [f"- {r['tool']} ({r['kind']}), {r['analysis']} {r['input']}: {r['note']}" for r in failed]
    return "\n".join(lines) + "\n"


def command_output(command):
    try:
        done = subprocess.run([str(part) for part in command], capture_output=True, text=True, cwd=HERE)
        return (done.stdout or done.stderr).strip()
    except OSError:
        return ""


def cpu_model():
    with open("/proc/cpuinfo") as handle:
        for line in handle:
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor()


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        tool, analysis, repetitions, seconds = sys.argv[2:6]
        worker(tool, analysis, sys.argv[6:], int(repetitions), float(seconds))
        return
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--label", required=True)
    parser.add_argument("--data", type=Path, default=HERE / "data" / "benchmark_analysis")
    parser.add_argument("--mkdssp", type=Path, default=HERE / "data" / "mkdssp-env" / "bin" / "mkdssp")
    parser.add_argument("--ost", type=Path, default=HERE / "data" / "ost-env" / "bin" / "ost")
    parser.add_argument("--repetitions", type=int, default=10, help="fewest timed repetitions per measurement")
    parser.add_argument("--seconds", type=float, default=3.0, help="shortest time to keep repeating for")
    parser.add_argument("--core", type=int, default=2, help="CPU core to pin every run to")
    args = parser.parse_args()

    from importlib.metadata import version

    inputs = {"dssp": {}, "lddt": {}, "dockq": {}}
    for entry in ENTRIES:
        inputs["dssp"][entry] = fetch(args.data, entry, "cif")
        inputs["lddt"][entry] = lddt_pair(fetch(args.data, entry, "pdb"), args.data)
    for entry, chain_1, chain_2 in DOCKQ_PAIRS:
        inputs["dockq"][entry] = dockq_pair(fetch(args.data, entry, "pdb"), chain_1, chain_2, args.data)

    rows, raw = [], {}
    with tempfile.TemporaryDirectory() as work:
        for analysis, name, tool, kind, times, result, note in measurements(args, inputs, Path(work)):
            row = dict.fromkeys(COLUMNS, "")
            row.update(analysis=analysis, input=name, tool=tool, kind=kind, note=note)
            if times:
                ms = [1000 * t for t in times]
                quartiles = statistics.quantiles(ms, n=4)
                row.update(repetitions=len(ms), median_ms=statistics.median(ms), min_ms=min(ms), q1_ms=quartiles[0], q3_ms=quartiles[2])
                row["result"] = round(result, 4) if isinstance(result, float) else result
                raw[f"{analysis}|{name}|{tool}|{kind}"] = times
            rows.append(row)
            print(f"{analysis:6} {name:5} {tool:14} {kind:8} {row['median_ms'] and round(row['median_ms'], 2)} ms  {row['result']}  {note}", flush=True)

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "benchmark_analysis.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in row.items()})
    (out_dir / "benchmark_analysis_times.json").write_text(json.dumps(raw) + "\n")
    import pdbrust

    info = {
        "component": "benchmark_analysis",
        "label": args.label,
        "pdbrust": pdbrust.__version__,
        "pdbrust_git": command_output(["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"]) or "unknown",
        "mkdssp": (command_output([args.mkdssp, "--version"]).split() or ["unknown"])[-1],
        "ost": (command_output([args.ost, "--version"]).split() or ["unknown"])[-1],
        "dockq": version("DockQ"),
        "python": platform.python_version(),
        "cpu": cpu_model(),
        "kernel": platform.release(),
        "core": args.core,
        "repetitions": args.repetitions,
        "seconds": args.seconds,
        "lddt_noise": LDDT_NOISE,
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "benchmark_analysis_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "benchmark_analysis_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
