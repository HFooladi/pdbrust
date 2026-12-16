"""Build the stratified entry manifest used by the parser comparison.

Entries are drawn from the wwPDB index (``entries.idx``) with a fixed seed,
stratified by experimental method and, within each method, spread evenly over
deposition-year bins. Features that the index does not record (alternate
locations, insertion codes, ligands, model count) are measured per entry by
``run_parser.py`` and written to its results, so results can be broken down by
them afterwards.

    python validation/make_manifest.py            # writes manifests/parser_v1.tsv
"""

import argparse
import csv
import random
import urllib.request
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
INDEX_URL = "https://files.wwpdb.org/pub/pdb/derived_data/index/entries.idx"

# Entries per method. X-ray dominates the archive; the other methods are
# over-sampled because they exercise different parts of a parser (multi-model
# NMR files, very large EM assemblies).
QUOTAS = {"xray": 1200, "em": 400, "nmr": 300, "other": 100}
YEAR_BINS = [(1970, 1999), (2000, 2009), (2010, 2017), (2018, 2100)]


def method_group(experiment):
    experiment = experiment.upper()
    if experiment == "X-RAY DIFFRACTION":
        return "xray"
    if experiment == "ELECTRON MICROSCOPY":
        return "em"
    if experiment in ("SOLUTION NMR", "SOLID-STATE NMR"):
        return "nmr"
    return "other"


def year_of(date):
    """Year from the index's MM/DD/YY accession date."""
    yy = int(date.split("/")[2])
    return 1900 + yy if yy >= 70 else 2000 + yy


def year_bin(year):
    for low, high in YEAR_BINS:
        if low <= year <= high:
            return f"{low}-{high}"
    raise ValueError(year)


def read_index(path):
    entries = []
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in list(handle)[2:]:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8 or len(fields[0]) != 4:
                continue
            try:
                year = year_of(fields[2])
            except (ValueError, IndexError):
                continue
            entries.append(
                {
                    "pdb_id": fields[0].upper(),
                    "method": method_group(fields[7]),
                    "experiment": fields[7],
                    "year": year,
                    "year_bin": year_bin(year),
                    "resolution": fields[6],
                }
            )
    return entries


def sample(entries, seed):
    rng = random.Random(seed)
    strata = defaultdict(list)
    for entry in entries:
        strata[(entry["method"], entry["year_bin"])].append(entry)

    chosen = []
    for method, quota in QUOTAS.items():
        bins = sorted(key for key in strata if key[0] == method)
        remaining = quota
        # Smallest bins first, so a bin with too few entries passes its unused
        # share on to the others.
        bins.sort(key=lambda key: len(strata[key]))
        for position, key in enumerate(bins):
            pool = sorted(strata[key], key=lambda e: e["pdb_id"])
            share = min(len(pool), remaining // (len(bins) - position))
            chosen.extend(rng.sample(pool, share))
            remaining -= share
    return sorted(chosen, key=lambda e: e["pdb_id"])


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--index", type=Path, default=HERE / "data" / "entries.idx")
    parser.add_argument("--seed", type=int, default=20261216)
    parser.add_argument("--out", type=Path, default=HERE / "manifests" / "parser_v1.tsv")
    args = parser.parse_args()

    if not args.index.exists():
        args.index.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(INDEX_URL, args.index)

    chosen = sample(read_index(args.index), args.seed)
    columns = ["pdb_id", "method", "experiment", "year", "year_bin", "resolution"]
    with open(args.out, "w", newline="") as handle:
        handle.write(f"# seed={args.seed} source={INDEX_URL}\n")
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(chosen)
    print(f"wrote {len(chosen)} entries to {args.out}")


if __name__ == "__main__":
    main()
