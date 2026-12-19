"""Time how long pdbrust and other libraries take to read a structure file.

Each library reads the same uncompressed PDB and mmCIF files into its own
complete structure (every atom, every model), called the way its
documentation shows:

| Name | Call |
|---|---|
| pdbrust (Rust) | `pdbrust::parse_pdb_file`, `parse_mmcif_file` |
| pdbrust (Python) | `pdbrust.parse_pdb_file`, `parse_mmcif_file` |
| pdbtbx (Rust) | `pdbtbx::ReadOptions`, strictness `Loose` |
| gemmi (Python, C++ inside) | `gemmi.read_structure` |
| Biotite | `PDBFile.read(...).get_structure()`, `pdbx.get_structure(CIFFile.read(...))` |
| Biopython | `PDBParser(QUIET=True)`, `MMCIFParser(QUIET=True)` |
| Biopython (fast) | `FastMMCIFParser(QUIET=True)` (mmCIF only) |

Protocol: every (library, file) pair runs in a process of its own, pinned to
one CPU core (`--core`), with thread pools limited to one thread. The file is
read once first so that it is in the page cache; one untimed call warms the
library up; then the call is repeated at least `--repetitions` times and for
at least `--seconds` seconds, and every time is kept. Reported: the median,
the fastest and the quartiles, and how much the resident memory grew at its
peak during the first call. The Rust libraries are timed by
`tools/bench_parse` (build it first), the Python ones by this script.

The libraries do not build the same thing: Biotite keeps one alternate
location per atom, Biopython builds a hierarchy of Python objects, gemmi and
pdbrust keep everything. The atom count each one reports is recorded.

    (cd validation/tools/bench_parse && cargo build --release)
    python validation/run_benchmark.py --label <label>
"""

import argparse
import csv
import json
import os
import platform
import statistics
import subprocess
import sys
import time
import urllib.request
from importlib.metadata import version
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH_PARSE = HERE / "tools" / "bench_parse" / "target" / "release" / "bench_parse"

# Single-model crystal and cryo-EM structures, from small to large. 4V6X (a ribosome) has
# more atoms than the PDB format holds and exists as mmCIF only.
ENTRIES = [("1CRN", ("pdb", "mmcif")), ("4HHB", ("pdb", "mmcif")), ("1AON", ("pdb", "mmcif")), ("4V6X", ("mmcif",))]
EXTENSION = {"pdb": "pdb", "mmcif": "cif"}

# name, kind (rust: timed by bench_parse; python: timed here), formats
TOOLS = [
    ("pdbrust (Rust)", "rust", ("pdb", "mmcif")),
    ("pdbrust (Python)", "python", ("pdb", "mmcif")),
    ("pdbtbx (Rust)", "rust", ("pdb", "mmcif")),
    ("gemmi (Python)", "python", ("pdb", "mmcif")),
    ("Biotite", "python", ("pdb", "mmcif")),
    ("Biopython", "python", ("pdb", "mmcif")),
    ("Biopython (fast)", "python", ("mmcif",)),
]
COLUMNS = [
    "tool", "format", "entry", "atoms", "repetitions",
    "median_ms", "min_ms", "q1_ms", "q3_ms", "memory_mb", "note",
]  # fmt: skip


def status_kb(key):
    with open("/proc/self/status") as handle:
        for line in handle:
            if line.startswith(key):
                return int(line.split()[1])
    return 0


def reader(tool, fmt):
    """A function that reads a file, and one that counts the atoms of what it returned."""
    if tool == "pdbrust (Python)":
        import pdbrust

        read = pdbrust.parse_pdb_file if fmt == "pdb" else pdbrust.parse_mmcif_file
        return read, lambda s: s.num_atoms
    if tool == "gemmi (Python)":
        import gemmi

        return gemmi.read_structure, lambda s: sum(model.count_atom_sites() for model in s)
    if tool == "Biotite":
        from biotite.structure.io import pdb, pdbx

        if fmt == "pdb":
            read = lambda path: pdb.PDBFile.read(path).get_structure()  # noqa: E731
        else:
            read = lambda path: pdbx.get_structure(pdbx.CIFFile.read(path))  # noqa: E731
        return read, lambda s: s.stack_depth() * s.array_length()
    if tool in ("Biopython", "Biopython (fast)"):
        from Bio.PDB import MMCIFParser, PDBParser
        from Bio.PDB.MMCIFParser import FastMMCIFParser

        if tool == "Biopython (fast)":
            parser = FastMMCIFParser(QUIET=True)
        else:
            parser = PDBParser(QUIET=True) if fmt == "pdb" else MMCIFParser(QUIET=True)
        return (lambda path: parser.get_structure("x", path)), lambda s: sum(1 for _ in s.get_atoms())
    raise ValueError(tool)


def worker(tool, fmt, path, repetitions, seconds):
    """Runs in a process of its own; prints one line of JSON."""
    read, count = reader(tool, fmt)
    Path(path).read_bytes()
    rss_before = status_kb("VmRSS:")
    structure = read(path)  # also the warm-up
    peak_after = status_kb("VmHWM:")
    atoms = count(structure)
    del structure
    times = []
    start = time.perf_counter()
    while len(times) < repetitions or time.perf_counter() - start < seconds:
        t = time.perf_counter()
        read(path)
        times.append(time.perf_counter() - t)
    print(json.dumps({"atoms": atoms, "rss_before_kb": rss_before, "peak_after_kb": peak_after, "times": times}))


def fetch(directory, entry, fmt):
    path = directory / f"{entry}.{EXTENSION[fmt]}"
    if not path.exists():
        directory.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{path.name}", path)
    return path


def measure(tool, kind, fmt, path, args):
    if kind == "rust":
        name = tool.split()[0]
        command = [str(BENCH_PARSE), name, fmt, str(path), str(args.repetitions), str(args.seconds)]
    else:
        command = [sys.executable, __file__, "--worker", tool, fmt, str(path), str(args.repetitions), str(args.seconds)]
    if args.core is not None:
        command = ["taskset", "-c", str(args.core)] + command
    env = dict(os.environ, RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    done = subprocess.run(command, capture_output=True, text=True, env=env)
    if done.returncode != 0:
        return None, (done.stderr.strip().splitlines() or ["failed"])[-1][:200]
    return json.loads(done.stdout.strip().splitlines()[-1]), ""


def command_output(command):
    try:
        return subprocess.run(command, capture_output=True, text=True, cwd=HERE).stdout.strip()
    except OSError:
        return ""


def cpu_model():
    with open("/proc/cpuinfo") as handle:
        for line in handle:
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor()


def milliseconds(value):
    return f"{value:.3g}" if value < 100 else f"{value:.0f}"


def summarize(rows, info):
    lines = [
        f"# Reading structure files, time per file: {info['label']}",
        "",
        f"pdbrust ({info['pdbrust_git']}) against pdbtbx {info['pdbtbx']}, gemmi {info['gemmi']}, "
        f"Biotite {info['biotite']} and Biopython {info['biopython']}; Python {info['python']}, {info['rustc']}; "
        f"{info['cpu']}, one core; run {info['date']}.",
        "",
        "Generated by `validation/run_benchmark.py`; do not edit by hand.",
        "",
        f"Median of at least {info['repetitions']} repetitions (and at least {info['seconds']} s) of reading an "
        "uncompressed file that is in the page cache, in milliseconds. In brackets: the time relative to "
        "pdbrust (Rust); above 1 is slower than pdbrust.",
    ]
    for fmt, title in (("pdb", "PDB format"), ("mmcif", "mmCIF format")):
        entries = [entry for entry, formats in ENTRIES if fmt in formats]
        atoms = {r["entry"]: r["atoms"] for r in rows if r["tool"] == "pdbrust (Rust)" and r["format"] == fmt}
        lines += ["", f"## {title}", ""]
        lines.append("| Library | " + " | ".join(f"{e} ({int(atoms.get(e) or 0):,} atoms)" for e in entries) + " |")
        lines.append("|---|" + "---|" * len(entries))
        base = {r["entry"]: r["median_ms"] for r in rows if r["tool"] == "pdbrust (Rust)" and r["format"] == fmt}
        for tool, _, formats in TOOLS:
            if fmt not in formats:
                continue
            cells = []
            for entry in entries:
                row = next((r for r in rows if (r["tool"], r["format"], r["entry"]) == (tool, fmt, entry)), None)
                if row is None or row["median_ms"] == "":
                    cells.append("failed")
                elif base.get(entry):
                    cells.append(f"{milliseconds(row['median_ms'])} ({row['median_ms'] / base[entry]:.2f}×)")
                else:
                    cells.append(milliseconds(row["median_ms"]))
            lines.append(f"| {tool} | " + " | ".join(cells) + " |")
    lines += [
        "",
        "## Memory",
        "",
        "Growth of the resident memory at its peak during the first read, in MB (largest file of each format).",
        "",
        "| Library | " + " | ".join(f"{entry} ({fmt})" for fmt, entry in (("pdb", "1AON"), ("mmcif", "4V6X"))) + " |",
        "|---|---|---|",
    ]
    for tool, _, formats in TOOLS:
        cells = []
        for fmt, entry in (("pdb", "1AON"), ("mmcif", "4V6X")):
            row = next((r for r in rows if (r["tool"], r["format"], r["entry"]) == (tool, fmt, entry)), None)
            cells.append(f"{row['memory_mb']:.0f}" if row and row["memory_mb"] != "" else "-")
        lines.append(f"| {tool} | " + " | ".join(cells) + " |")
    different = [r for r in rows if r["note"]]
    if different:
        lines += ["", "## Notes", ""]
        lines += [f"- {r['tool']}, {r['entry']} ({r['format']}): {r['note']}" for r in different]
    return "\n".join(lines) + "\n"


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        tool, fmt, path, repetitions, seconds = sys.argv[2:7]
        worker(tool, fmt, path, int(repetitions), float(seconds))
        return
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--label", required=True)
    parser.add_argument("--data", type=Path, default=HERE / "data" / "benchmark")
    parser.add_argument("--repetitions", type=int, default=10, help="fewest timed calls per library and file")
    parser.add_argument("--seconds", type=float, default=3.0, help="shortest time to keep repeating for")
    parser.add_argument("--core", type=int, default=2, help="CPU core to pin every run to")
    parser.add_argument("--pdbrust-git", help="revision of the installed pdbrust, if it is not built from this checkout")
    args = parser.parse_args()
    if not BENCH_PARSE.exists():
        sys.exit(f"{BENCH_PARSE} is missing: run `cargo build --release` in validation/tools/bench_parse")

    rows, raw = [], {}
    for entry, formats in ENTRIES:
        for fmt in formats:
            path = fetch(args.data, entry, fmt)
            expected = None
            for tool, kind, tool_formats in TOOLS:
                if fmt not in tool_formats:
                    continue
                result, error = measure(tool, kind, fmt, path, args)
                row = dict.fromkeys(COLUMNS, "")
                row.update(tool=tool, format=fmt, entry=entry, note=error)
                if result:
                    times = [1000 * t for t in result["times"]]
                    quartiles = statistics.quantiles(times, n=4)
                    row.update(
                        atoms=result["atoms"],
                        repetitions=len(times),
                        median_ms=statistics.median(times),
                        min_ms=min(times),
                        q1_ms=quartiles[0],
                        q3_ms=quartiles[2],
                        memory_mb=(result["peak_after_kb"] - result["rss_before_kb"]) / 1024,
                    )
                    raw[f"{tool}|{fmt}|{entry}"] = result["times"]
                    if expected is None:
                        expected = result["atoms"]
                    elif result["atoms"] != expected:
                        row["note"] = f"reports {result['atoms']:,} atoms (pdbrust {expected:,})"
                rows.append(row)
                print(f"{entry:5} {fmt:5} {tool:18} {row['median_ms'] and round(row['median_ms'], 3)} ms  {row['note']}", flush=True)

    out_dir = HERE / "results" / args.label
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "benchmark_parse.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in row.items()})
    (out_dir / "benchmark_parse_times.json").write_text(json.dumps(raw) + "\n")
    lock = (HERE / "tools" / "bench_parse" / "Cargo.lock").read_text()
    pdbtbx = lock.split('name = "pdbtbx"\nversion = "')[1].split('"')[0] if 'name = "pdbtbx"' in lock else "unknown"
    info = {
        "component": "benchmark_parse",
        "label": args.label,
        "pdbrust_git": args.pdbrust_git
        or command_output(["git", "describe", "--always", "--dirty", "--tags", "--abbrev=7"])
        or "unknown",
        "pdbtbx": pdbtbx,
        "gemmi": version("gemmi"),
        "biotite": version("biotite"),
        "biopython": version("biopython"),
        "numpy": version("numpy"),
        "python": platform.python_version(),
        "rustc": command_output(["rustc", "--version"]),
        "cpu": cpu_model(),
        "kernel": platform.release(),
        "core": args.core,
        "repetitions": args.repetitions,
        "seconds": args.seconds,
        "date": time.strftime("%Y-%m-%d"),
    }
    (out_dir / "benchmark_parse_run.json").write_text(json.dumps(info, indent=2) + "\n")
    text = summarize(rows, info)
    (out_dir / "benchmark_parse_summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
