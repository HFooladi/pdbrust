//! Prints every column pdbrust reads from an mmCIF file.
//!
//! One line per column: `category.field`, a record separator (0x1E), then the
//! values separated by unit separators (0x1F). A line feed inside a value is
//! written as 0x1D so that each column stays on one line.

use pdbrust::core::MmcifParser;
use std::io::{BufReader, Write};

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: cif_dump <file.cif[.gz]>");
    let file = std::fs::File::open(&path).expect("file can be opened");
    let mut parser = MmcifParser::new();
    let result = if path.ends_with(".gz") {
        parser.parse_reader(BufReader::new(flate2::read::GzDecoder::new(file)))
    } else {
        parser.parse_reader(BufReader::new(file))
    };
    result.expect("file can be read");

    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    for name in parser.category_names() {
        let category = parser.get_category(name).unwrap();
        for (index, header) in category.headers.iter().enumerate() {
            write!(out, "{name}.{header}\x1e").unwrap();
            for (row_index, row) in category.rows.iter().enumerate() {
                if row_index > 0 {
                    out.write_all(b"\x1f").unwrap();
                }
                let value = row.get(index).map(String::as_str).unwrap_or("\x00missing");
                out.write_all(value.replace('\n', "\x1d").as_bytes())
                    .unwrap();
            }
            out.write_all(b"\n").unwrap();
        }
    }
}
