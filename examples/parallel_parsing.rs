//! Read every structure file of a directory, on one thread and on all threads.
//!
//! ```bash
//! cargo run --release --example parallel_parsing --features "parallel,gzip" -- /path/to/files
//! ```

use pdbrust::parallel::map_structure_files;
use std::path::PathBuf;
use std::time::Instant;

fn main() {
    let Some(directory) = std::env::args().nth(1) else {
        eprintln!(
            "usage: parallel_parsing <directory with .pdb, .cif, .ent files, optionally .gz>"
        );
        std::process::exit(2);
    };
    let mut paths: Vec<PathBuf> = std::fs::read_dir(&directory)
        .expect("directory can be read")
        .filter_map(|entry| entry.ok().map(|e| e.path()))
        .filter(|path| {
            let name = path.to_string_lossy().to_lowercase();
            let name = name.strip_suffix(".gz").unwrap_or(&name);
            [".pdb", ".cif", ".ent"]
                .iter()
                .any(|ext| name.ends_with(ext))
        })
        .collect();
    paths.sort();
    println!("{} files in {directory}", paths.len());

    // One thread: a pool of one runs the same code.
    let single = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .expect("thread pool");
    let start = Instant::now();
    let one_by_one = single.install(|| map_structure_files(&paths, |s| s.atoms.len()));
    let sequential = start.elapsed();

    let start = Instant::now();
    let in_parallel = map_structure_files(&paths, |s| s.atoms.len());
    let parallel = start.elapsed();

    let atoms: usize = in_parallel.iter().flatten().sum();
    let failed = in_parallel.iter().filter(|r| r.is_err()).count();
    let same = one_by_one
        .iter()
        .zip(&in_parallel)
        .all(|(a, b)| a.as_ref().ok() == b.as_ref().ok());
    println!("{atoms} atoms, {failed} files failed, same results both ways: {same}");
    println!("1 thread:   {:.2} s", sequential.as_secs_f64());
    println!(
        "{} threads: {:.2} s ({:.1}x)",
        rayon::current_num_threads(),
        parallel.as_secs_f64(),
        sequential.as_secs_f64() / parallel.as_secs_f64()
    );
}
