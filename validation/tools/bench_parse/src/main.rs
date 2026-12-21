//! Times reading one structure file with pdbrust or pdbtbx.
//!
//!     bench_parse <pdbrust|pdbtbx> <pdb|mmcif> <file> <min repetitions> <min seconds>
//!
//!     bench_parse many <file with one path per line> <repetitions>
//!
//! The first form prints one line of JSON: the atom count, the resident memory before the
//! first read and the peak after it (kB, structure still alive), and the time
//! of every repetition in seconds. The file is read once beforehand so that it
//! is in the page cache, and that read is not timed.
//!
//! The second form reads every listed file (gzip-compressed or not) with
//! `pdbrust::parallel::map_structure_files` on Rayon's threads
//! (`RAYON_NUM_THREADS`), keeping only the atom count of each, and prints the
//! total atom count, the number of files that failed and the time of every
//! repetition over the whole list.

use std::hint::black_box;
use std::time::Instant;

/// A value of /proc/self/status in kB (Linux), 0 elsewhere.
fn status_kb(key: &str) -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|text| {
            text.lines()
                .find(|line| line.starts_with(key))
                .and_then(|line| line.split_whitespace().nth(1)?.parse().ok())
        })
        .unwrap_or(0)
}

/// Reads the file and drops the structure. The atoms are counted only when
/// asked (pdbtbx walks its hierarchy to count them), outside the timed loop.
fn read(tool: &str, format: &str, path: &str, count: bool) -> usize {
    match (tool, format) {
        ("pdbrust", "pdb") => {
            let structure = pdbrust::parse_pdb_file(path).expect("pdbrust could not read the file");
            let atoms = structure.atoms.len();
            black_box(structure);
            atoms
        }
        ("pdbrust", "mmcif") => {
            let structure =
                pdbrust::parse_mmcif_file(path).expect("pdbrust could not read the file");
            let atoms = structure.atoms.len();
            black_box(structure);
            atoms
        }
        ("pdbtbx", _) => {
            let format = if format == "pdb" {
                pdbtbx::Format::Pdb
            } else {
                pdbtbx::Format::Mmcif
            };
            let (structure, _warnings) = pdbtbx::ReadOptions::default()
                .set_format(format)
                .set_level(pdbtbx::StrictnessLevel::Loose)
                .read(path)
                .expect("pdbtbx could not read the file");
            let atoms = if count {
                structure.total_atom_count()
            } else {
                0
            };
            black_box(structure);
            atoms
        }
        _ => panic!("unknown tool or format"),
    }
}

fn many(list: &str, repetitions: usize) {
    let paths: Vec<String> = std::fs::read_to_string(list)
        .expect("cannot read the list of files")
        .lines()
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect();
    let mut times = Vec::new();
    let (mut atoms, mut failed) = (0usize, 0usize);
    for _ in 0..repetitions {
        let t = Instant::now();
        let counts = pdbrust::parallel::map_structure_files(&paths, |s| s.atoms.len());
        times.push(format!("{:.6}", t.elapsed().as_secs_f64()));
        atoms = counts.iter().filter_map(|c| c.as_ref().ok()).sum();
        failed = counts.iter().filter(|c| c.is_err()).count();
    }
    println!(
        "{{\"files\": {}, \"atoms\": {atoms}, \"failed\": {failed}, \"times\": [{}]}}",
        paths.len(),
        times.join(", ")
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() == 4 && args[1] == "many" {
        many(&args[2], args[3].parse().expect("repetitions"));
        return;
    }
    if args.len() != 6 {
        eprintln!(
            "usage: bench_parse <pdbrust|pdbtbx> <pdb|mmcif> <file> <min repetitions> <min seconds>"
        );
        std::process::exit(2);
    }
    let (tool, format, path) = (args[1].as_str(), args[2].as_str(), args[3].as_str());
    let min_repetitions: usize = args[4].parse().expect("repetitions");
    let min_seconds: f64 = args[5].parse().expect("seconds");

    black_box(std::fs::read(path).expect("cannot read the file"));
    let rss_before = status_kb("VmRSS:");
    let atoms = read(tool, format, path, true); // also the warm-up
    let peak_after = status_kb("VmHWM:");

    let mut times = Vec::new();
    let start = Instant::now();
    while times.len() < min_repetitions || start.elapsed().as_secs_f64() < min_seconds {
        let t = Instant::now();
        black_box(read(tool, format, path, false));
        times.push(t.elapsed().as_secs_f64());
    }
    let times: Vec<String> = times.iter().map(|t| format!("{t:.9}")).collect();
    println!(
        "{{\"atoms\": {atoms}, \"rss_before_kb\": {rss_before}, \"peak_after_kb\": {peak_after}, \"times\": [{}]}}",
        times.join(", ")
    );
}
