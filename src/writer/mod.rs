use crate::PdbStructure;
use crate::error::PdbError;
use std::borrow::Cow;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

#[cfg(feature = "gzip")]
use flate2::Compression;
#[cfg(feature = "gzip")]
use flate2::write::GzEncoder;

/// Writes a PDB structure to a file.
///
/// Returns an error, without creating the file, if the structure contains
/// values that the PDB format cannot represent (see [`write_pdb`]).
pub fn write_pdb_file<P: AsRef<Path>>(structure: &PdbStructure, path: P) -> Result<(), PdbError> {
    check_pdb_representable(structure)?;
    let mut writer = BufWriter::new(File::create(path)?);
    write_pdb_records(structure, &mut writer)?;
    writer.flush()?;
    Ok(())
}

/// Writes a PDB structure to a writer.
///
/// Atom serial numbers above 99,999 and residue numbers above 9,999 are
/// written in hybrid-36. Values the fixed-column format cannot hold at all
/// (chain IDs longer than 1 character, residue names longer than 3, atom names
/// longer than 4, element symbols longer than 2, or numbers beyond the
/// hybrid-36 range) return [`PdbError::InvalidRecord`] before anything is
/// written; use mmCIF for such structures.
///
/// # Records written
///
/// HEADER, TITLE, REMARK, SEQRES, SSBOND, CRYST1, MODEL/ENDMDL, ATOM, HETATM,
/// TER, CONECT and END. Other records of a file that was read (HELIX, SHEET,
/// ANISOU, ORIGX, SCALE and the rest) are not kept by the parser and so are
/// not written.
///
/// A TER record is written after the polymer of each chain: after the last
/// residue with ATOM records in a run of atoms with the same chain ID, or
/// after a terminal cap (such as NH2) bonded to it. The positions are worked
/// out from the atoms, not remembered from the file that was read. Molecules
/// that share a chain ID, as in some simulation output, get one TER record
/// between them only where the chain ID changes.
pub fn write_pdb<W: Write>(structure: &PdbStructure, mut writer: W) -> Result<(), PdbError> {
    check_pdb_representable(structure)?;
    write_pdb_records(structure, &mut writer)?;
    writer.flush()?;
    Ok(())
}

/// Fails if any value in `structure` does not fit its PDB column width.
fn check_pdb_representable(structure: &PdbStructure) -> Result<(), PdbError> {
    let atoms: Box<dyn Iterator<Item = &crate::records::Atom>> = if structure.models.is_empty() {
        Box::new(structure.atoms.iter())
    } else {
        Box::new(structure.models.iter().flat_map(|model| model.atoms.iter()))
    };
    for atom in atoms {
        check_width("chain ID", &atom.chain_id, 1)?;
        check_width("residue name", &atom.residue_name, 3)?;
        check_width("atom name", &atom.name, 4)?;
        check_width("element symbol", &atom.element, 2)?;
        pdb_number("atom serial number", atom.serial, 5)?;
        pdb_number("residue number", atom.residue_seq, 4)?;
    }
    if let Some(cell) = &structure.unit_cell {
        cryst1_record(cell)?;
    }
    for seqres in &structure.seqres {
        check_width("SEQRES chain ID", &seqres.chain_id, 1)?;
        for residue in &seqres.residues {
            check_width("SEQRES residue name", residue, 3)?;
        }
    }
    for ssbond in &structure.ssbonds {
        check_width("SSBOND chain ID", &ssbond.chain1_id, 1)?;
        check_width("SSBOND chain ID", &ssbond.chain2_id, 1)?;
        pdb_number("SSBOND residue number", ssbond.residue1_seq, 4)?;
        pdb_number("SSBOND residue number", ssbond.residue2_seq, 4)?;
    }
    for conect in &structure.connects {
        for serial in [
            Some(conect.atom1),
            Some(conect.atom2),
            conect.atom3,
            conect.atom4,
        ]
        .into_iter()
        .flatten()
        {
            pdb_number("CONECT atom serial number", serial, 5)?;
        }
    }
    Ok(())
}

fn check_width(what: &str, value: &str, width: usize) -> Result<(), PdbError> {
    if value.chars().count() > width {
        return Err(PdbError::InvalidRecord(format!(
            "{what} {value:?} does not fit the PDB format (at most {width} characters); \
             write mmCIF instead"
        )));
    }
    Ok(())
}

/// Formats a number for a `width`-column PDB field (decimal or hybrid-36).
fn pdb_number(what: &str, value: i32, width: u32) -> Result<String, PdbError> {
    crate::utils::encode_hybrid36(value, width).ok_or_else(|| {
        PdbError::InvalidRecord(format!(
            "{what} {value} does not fit the PDB format; write mmCIF instead"
        ))
    })
}

/// Formats a CRYST1 record. Space group and Z are left out when not known.
fn cryst1_record(cell: &crate::records::UnitCell) -> Result<String, PdbError> {
    let too_large = |what: &str| {
        PdbError::InvalidRecord(format!(
            "unit cell {what} does not fit the PDB format; write mmCIF instead"
        ))
    };
    let mut record = String::from("CRYST1");
    for length in [cell.a, cell.b, cell.c] {
        let field = format!("{length:9.3}");
        if field.len() > 9 || !length.is_finite() {
            return Err(too_large("length"));
        }
        record.push_str(&field);
    }
    for angle in [cell.alpha, cell.beta, cell.gamma] {
        let field = format!("{angle:7.2}");
        if field.len() > 7 || !angle.is_finite() {
            return Err(too_large("angle"));
        }
        record.push_str(&field);
    }
    let space_group = cell.space_group.as_deref().unwrap_or("").trim();
    if space_group.chars().count() > 11 {
        return Err(too_large("space group"));
    }
    let z = match cell.z {
        Some(z) => {
            let field = format!("{z:>4}");
            if field.len() > 4 {
                return Err(too_large("Z value"));
            }
            field
        }
        None => String::new(),
    };
    if !space_group.is_empty() || !z.is_empty() {
        record.push_str(&format!(" {space_group:<11}{z}"));
    }
    Ok(record.trim_end().to_string())
}

/// Writes all records; values must already have passed `check_pdb_representable`.
fn write_pdb_records<W: Write>(structure: &PdbStructure, writer: &mut W) -> Result<(), PdbError> {
    // Write header
    if let Some(header) = &structure.header {
        writeln!(writer, "HEADER    {}", header)?;
    }

    // Write title, wrapped into continuation records (text in columns 11-80)
    if let Some(title) = &structure.title {
        for (index, line) in wrap_words(title, 70, 69).iter().enumerate() {
            if index == 0 {
                writeln!(writer, "TITLE     {line}")?;
            } else {
                writeln!(writer, "TITLE   {:>2} {line}", index + 1)?;
            }
        }
    }

    // Write remarks
    for remark in &structure.remarks {
        writeln!(writer, "REMARK {:3} {}", remark.number, remark.content)?;
    }

    // Write SEQRES records: 13 right-justified residue names per line,
    // numbered per chain.
    for (chain_id, num_residues, residues) in seqres_by_chain(structure) {
        let chain_id = if chain_id.is_empty() { " " } else { chain_id };
        let lines: Vec<&[&str]> = if residues.is_empty() {
            vec![&[]]
        } else {
            residues.chunks(13).collect()
        };
        for (index, chunk) in lines.into_iter().enumerate() {
            let names: Vec<String> = chunk.iter().map(|name| format!("{name:>3}")).collect();
            writeln!(
                writer,
                "SEQRES {:>3} {} {:>4}  {}",
                index + 1,
                chain_id,
                num_residues,
                names.join(" ")
            )?;
        }
    }

    // Write SSBOND records (header section, before the coordinates)
    for ssbond in &structure.ssbonds {
        let icode1 = ssbond.icode1.unwrap_or(' ');
        let icode2 = ssbond.icode2.unwrap_or(' ');

        writeln!(
            writer,
            "SSBOND {:>3} {:>3} {} {}{}   {:>3} {} {}{}{:23}{:>6} {:>6} {:>5.2}",
            ssbond.serial,
            ssbond.residue1_name,
            ssbond.chain1_id,
            pdb_number("SSBOND residue number", ssbond.residue1_seq, 4)?,
            icode1,
            ssbond.residue2_name,
            ssbond.chain2_id,
            pdb_number("SSBOND residue number", ssbond.residue2_seq, 4)?,
            icode2,
            "",
            ssbond.sym1,
            ssbond.sym2,
            ssbond.length
        )?;
    }

    // Write CRYST1 (after the other header records, before the coordinates)
    if let Some(cell) = &structure.unit_cell {
        writeln!(writer, "{}", cryst1_record(cell)?)?;
    }

    // Write MODEL/ATOM/ENDMDL records
    if !structure.models.is_empty() {
        // Write models if present
        for model in &structure.models {
            writeln!(writer, "MODEL     {:4}", model.serial)?;

            write_coordinate_records(writer, &model.atoms)?;

            writeln!(writer, "ENDMDL")?;
        }
    } else {
        // Write atoms directly if no models
        write_coordinate_records(writer, &structure.atoms)?;
    }

    // Write CONECT records
    for conect in &structure.connects {
        let serial = |value: i32| pdb_number("CONECT atom serial number", value, 5);
        let optional = |value: Option<i32>| value.map_or(Ok("     ".to_string()), serial);

        writeln!(
            writer,
            "CONECT{}{}{}{}",
            serial(conect.atom1)?,
            serial(conect.atom2)?,
            optional(conect.atom3)?,
            optional(conect.atom4)?
        )?;
    }

    // Write END record
    writeln!(writer, "END")?;

    Ok(())
}

/// Writes the ATOM and HETATM records of one model, with a TER record after
/// the end of each polymer chain.
fn write_coordinate_records<W: Write>(
    writer: &mut W,
    atoms: &[crate::records::Atom],
) -> Result<(), PdbError> {
    let mut chain_ends = chain_end_indices(atoms).into_iter().peekable();
    for (index, atom) in atoms.iter().enumerate() {
        write_atom_record(writer, atom)?;
        if chain_ends.next_if_eq(&index).is_some() {
            write_ter_record(writer, atom, atoms.get(index + 1))?;
        }
    }
    Ok(())
}

/// Largest distance, in Angstroms, at which two non-hydrogen atoms of
/// neighbouring residues are taken to be bonded.
const TERMINAL_BOND_DISTANCE: f64 = 1.9;

/// Indices of the atoms that are followed by a TER record.
///
/// A chain is a run of consecutive atoms with the same chain ID. Its polymer
/// ends with the last residue that has ATOM records. HETATM residues that
/// follow directly and are bonded to it (a terminal cap such as NH2) are part
/// of the polymer too. A run with only HETATM records (ions, ligands, water)
/// gets no TER record.
fn chain_end_indices(atoms: &[crate::records::Atom]) -> Vec<usize> {
    use crate::records::Atom;

    let same_residue = |a: &Atom, b: &Atom| {
        a.residue_seq == b.residue_seq
            && a.ins_code == b.ins_code
            && a.residue_name == b.residue_name
    };
    let is_hydrogen = |a: &Atom| {
        let element = a.element.trim();
        if element.is_empty() {
            a.name.trim_start().starts_with(['H', 'D'])
        } else {
            element.eq_ignore_ascii_case("H") || element.eq_ignore_ascii_case("D")
        }
    };
    let bonded = |first: &[Atom], second: &[Atom]| {
        first.iter().filter(|a| !is_hydrogen(a)).any(|a| {
            second.iter().filter(|b| !is_hydrogen(b)).any(|b| {
                let (dx, dy, dz) = (a.x - b.x, a.y - b.y, a.z - b.z);
                dx * dx + dy * dy + dz * dz <= TERMINAL_BOND_DISTANCE * TERMINAL_BOND_DISTANCE
            })
        })
    };

    let mut ends = Vec::new();
    let mut start = 0;
    while start < atoms.len() {
        let mut stop = start + 1;
        while stop < atoms.len() && atoms[stop].chain_id == atoms[start].chain_id {
            stop += 1;
        }

        if let Some(last_atom) = (start..stop).rev().find(|&i| !atoms[i].is_hetatm) {
            // The last residue with ATOM records: [first, last]
            let mut first = last_atom;
            while first > start && same_residue(&atoms[first - 1], &atoms[last_atom]) {
                first -= 1;
            }
            let mut last = last_atom;
            while last + 1 < stop && same_residue(&atoms[last + 1], &atoms[last_atom]) {
                last += 1;
            }
            // Bonded HETATM residues that follow directly
            while last + 1 < stop {
                let next_first = last + 1;
                let mut next_last = next_first;
                while next_last + 1 < stop
                    && same_residue(&atoms[next_last + 1], &atoms[next_first])
                {
                    next_last += 1;
                }
                let name = atoms[next_first].residue_name.trim();
                if name == "HOH"
                    || name == "DOD"
                    || !bonded(&atoms[first..=last], &atoms[next_first..=next_last])
                {
                    break;
                }
                first = next_first;
                last = next_last;
            }
            ends.push(last);
        }
        start = stop;
    }
    ends
}

/// Writes the TER record that follows `last`.
///
/// It takes the serial number after `last`, as in wwPDB files, unless the
/// next atom already has that number; then the serial field is left blank.
fn write_ter_record<W: Write>(
    writer: &mut W,
    last: &crate::records::Atom,
    next: Option<&crate::records::Atom>,
) -> Result<(), PdbError> {
    let serial = last
        .serial
        .checked_add(1)
        .filter(|serial| next.is_none_or(|atom| atom.serial != *serial))
        .and_then(|serial| crate::utils::encode_hybrid36(serial, 5))
        .unwrap_or_else(|| " ".repeat(5));
    let chain_id = if last.chain_id.is_empty() {
        " "
    } else {
        last.chain_id.as_str()
    };
    writeln!(
        writer,
        "TER   {}      {:>3} {}{}{}",
        serial,
        last.residue_name,
        chain_id,
        pdb_number("residue number", last.residue_seq, 4)?,
        last.ins_code.unwrap_or(' ')
    )?;
    Ok(())
}

/// A number written with a fixed number of decimals, right-aligned in a
/// field: `Fixed::new(x, 8, 3)` writes what `{x:8.3}` writes.
///
/// The standard formatting of a `f64` is exact for any number and
/// correspondingly slow; a file has five such numbers per atom. A number of
/// ordinary size that is not close to halfway between two neighbouring
/// decimals is written from integer arithmetic; any other number goes to the
/// standard formatting.
struct Fixed {
    value: f64,
    width: usize,
    decimals: usize,
}

impl Fixed {
    fn new(value: f64, width: usize, decimals: usize) -> Self {
        Self {
            value,
            width,
            decimals,
        }
    }
}

impl std::fmt::Display for Fixed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        const BLANKS: &str = "                ";
        let mut buffer = [0u8; 24];
        match fixed_digits(self.value, self.decimals, &mut buffer) {
            Some(text) if self.width <= BLANKS.len() => {
                f.write_str(&BLANKS[..self.width.saturating_sub(text.len())])?;
                f.write_str(text)
            }
            _ => write!(f, "{:w$.d$}", self.value, w = self.width, d = self.decimals),
        }
    }
}

/// `value` with `decimals` decimals, as `{value:.decimals$}` writes it, or
/// `None` when that cannot be decided here.
///
/// `|value| * 10^decimals` is computed in floating point, with an error far
/// below 0.01 for values below 1e9. If the product is within 0.49 of a whole
/// number, the exact product is within 0.5 of it, so that whole number holds
/// the correctly rounded digits. Otherwise the value is too close to halfway
/// to be decided this way.
fn fixed_digits(value: f64, decimals: usize, buffer: &mut [u8; 24]) -> Option<&str> {
    const SCALES: [f64; 4] = [1.0, 10.0, 100.0, 1000.0];
    let scale = *SCALES.get(decimals)?;
    let size = value.abs();
    if size.is_nan() || size >= 1e9 {
        return None;
    }
    let scaled = size * scale;
    let nearest = scaled.round();
    if (scaled - nearest).abs() > 0.49 {
        return None;
    }

    // Digits from the right: the decimals, the point, the whole part, the sign.
    let mut digits = nearest as u64;
    let mut start = buffer.len();
    let mut put = |byte: u8| {
        start -= 1;
        buffer[start] = byte;
    };
    for _ in 0..decimals {
        put(b'0' + (digits % 10) as u8);
        digits /= 10;
    }
    if decimals > 0 {
        put(b'.');
    }
    loop {
        put(b'0' + (digits % 10) as u8);
        digits /= 10;
        if digits == 0 {
            break;
        }
    }
    if value.is_sign_negative() {
        put(b'-');
    }
    std::str::from_utf8(&buffer[start..]).ok()
}

/// Helper function to write an ATOM or HETATM record
fn write_atom_record<W: Write>(
    writer: &mut W,
    atom: &crate::records::Atom,
) -> Result<(), PdbError> {
    let alt_loc = atom.alt_loc.unwrap_or(' ');
    let ins_code = atom.ins_code.unwrap_or(' ');
    let record_type = if atom.is_hetatm { "HETATM" } else { "ATOM  " };
    let chain_id = if atom.chain_id.is_empty() {
        " "
    } else {
        atom.chain_id.as_str()
    };

    writeln!(
        writer,
        "{}{} {}{}{:>3} {}{}{}   {}{}{}{}{}          {:>2}  ",
        record_type,
        pdb_number("atom serial number", atom.serial, 5)?,
        pdb_atom_name(&atom.name, &atom.element),
        alt_loc,
        atom.residue_name,
        chain_id,
        pdb_number("residue number", atom.residue_seq, 4)?,
        ins_code,
        Fixed::new(atom.x, 8, 3),
        Fixed::new(atom.y, 8, 3),
        Fixed::new(atom.z, 8, 3),
        Fixed::new(atom.occupancy, 6, 2),
        Fixed::new(atom.temp_factor, 6, 2),
        atom.element
    )?;
    Ok(())
}

/// Pads an atom name to the 4-character PDB atom-name field (columns 13-16).
///
/// By convention, names of one-letter elements start in column 14 (`" CA "` is
/// an alpha carbon), while names of two-letter elements and 4-character names
/// start in column 13 (`"CA  "` is calcium, `"HD21"`).
fn pdb_atom_name(name: &str, element: &str) -> String {
    let starts_with_letter = name.chars().next().is_some_and(|c| c.is_ascii_alphabetic());
    if name.chars().count() < 4 && element.chars().count() < 2 && starts_with_letter {
        format!(" {name:<3}")
    } else {
        format!("{name:<4}")
    }
}

/// Greedily wraps `text` at word boundaries into lines of at most `first_width`
/// characters (first line) and `rest_width` characters (following lines).
/// Words longer than a line are split.
fn wrap_words(text: &str, first_width: usize, rest_width: usize) -> Vec<String> {
    let mut lines: Vec<String> = Vec::new();
    let mut current = String::new();
    for word in text.split_whitespace() {
        let mut word = word;
        loop {
            let width = if lines.is_empty() {
                first_width
            } else {
                rest_width
            };
            let used = current.chars().count();
            let needed = word.chars().count() + usize::from(used > 0);
            if used + needed <= width {
                if used > 0 {
                    current.push(' ');
                }
                current.push_str(word);
                break;
            }
            if used > 0 {
                lines.push(std::mem::take(&mut current));
                continue;
            }
            // A single word longer than the line: split it.
            let split = word
                .char_indices()
                .nth(width)
                .map_or(word.len(), |(i, _)| i);
            lines.push(word[..split].to_string());
            word = &word[split..];
            if word.is_empty() {
                break;
            }
        }
    }
    if !current.is_empty() || lines.is_empty() {
        lines.push(current);
    }
    lines
}

/// Collects SEQRES residues per chain, in order of first appearance, with the
/// residue count declared by the chain's first record.
fn seqres_by_chain(structure: &PdbStructure) -> Vec<(&str, i32, Vec<&str>)> {
    let mut chains: Vec<(&str, i32, Vec<&str>)> = Vec::new();
    for record in &structure.seqres {
        let residues = record.residues.iter().map(String::as_str);
        match chains
            .iter_mut()
            .find(|(chain_id, _, _)| *chain_id == record.chain_id)
        {
            Some((_, _, chain_residues)) => chain_residues.extend(residues),
            None => chains.push((&record.chain_id, record.num_residues, residues.collect())),
        }
    }
    chains
}

// ============================================================================
// mmCIF Writing Functions
// ============================================================================

/// Writes a PDB structure to an mmCIF file.
///
/// # Arguments
///
/// * `structure` - The PDB structure to write
/// * `path` - The file path to write to
///
/// # Examples
///
/// ```ignore
/// use pdbrust::{parse_pdb_file, write_mmcif_file};
///
/// let structure = parse_pdb_file("input.pdb")?;
/// write_mmcif_file(&structure, "output.cif")?;
/// ```
pub fn write_mmcif_file<P: AsRef<Path>>(structure: &PdbStructure, path: P) -> Result<(), PdbError> {
    let file = File::create(path)?;
    let writer = BufWriter::new(file);
    write_mmcif(structure, writer)
}

/// Writes a PDB structure to a gzip-compressed mmCIF file.
///
/// # Arguments
///
/// * `structure` - The PDB structure to write
/// * `path` - The file path to write to (typically ending in `.cif.gz`)
///
/// # Examples
///
/// ```ignore
/// use pdbrust::{parse_pdb_file, write_gzip_mmcif_file};
///
/// let structure = parse_pdb_file("input.pdb")?;
/// write_gzip_mmcif_file(&structure, "output.cif.gz")?;
/// ```
#[cfg(feature = "gzip")]
pub fn write_gzip_mmcif_file<P: AsRef<Path>>(
    structure: &PdbStructure,
    path: P,
) -> Result<(), PdbError> {
    let file = File::create(path)?;
    let encoder = GzEncoder::new(file, Compression::default());
    write_mmcif(structure, encoder)
}

/// Writes a PDB structure to a writer in mmCIF format.
///
/// # Arguments
///
/// * `structure` - The PDB structure to write
/// * `writer` - Any type implementing Write
///
/// # Examples
///
/// ```ignore
/// use pdbrust::{parse_pdb_file, write_mmcif};
/// use std::io::BufWriter;
/// use std::fs::File;
///
/// let structure = parse_pdb_file("input.pdb")?;
/// let file = File::create("output.cif")?;
/// write_mmcif(&structure, BufWriter::new(file))?;
/// ```
pub fn write_mmcif<W: Write>(structure: &PdbStructure, mut writer: W) -> Result<(), PdbError> {
    // Extract structure ID from header or use placeholder
    let structure_id = structure
        .header
        .as_ref()
        .and_then(|h| h.split_whitespace().last())
        .unwrap_or("XXXX");

    // Write data block header
    writeln!(writer, "data_{}", structure_id)?;
    writeln!(writer, "#")?;

    // Write _entry category
    write_entry_info(&mut writer, structure_id)?;

    // Write _struct category (title)
    if let Some(title) = &structure.title {
        write_struct_info(&mut writer, title)?;
    }

    // Write _cell and _symmetry (unit cell)
    if let Some(cell) = &structure.unit_cell {
        write_cell_info(&mut writer, cell)?;
    }

    // Write _atom_site loop (main content)
    write_atom_site_loop(&mut writer, structure)?;

    // Write _entity_poly_seq if SEQRES data exists
    if !structure.seqres.is_empty() {
        write_entity_poly_seq(&mut writer, structure)?;
    }

    // Write _struct_conn_type and _struct_disulfid if disulfide bonds exist
    if !structure.ssbonds.is_empty() {
        write_struct_disulfid(&mut writer, structure)?;
    }

    // Final comment
    writeln!(writer, "#")?;

    Ok(())
}

/// Writes a PDB structure to a String in mmCIF format.
///
/// # Arguments
///
/// * `structure` - The PDB structure to write
///
/// # Returns
///
/// A String containing the mmCIF formatted structure
///
/// # Examples
///
/// ```ignore
/// use pdbrust::{parse_pdb_file, write_mmcif_string};
///
/// let structure = parse_pdb_file("input.pdb")?;
/// let mmcif_content = write_mmcif_string(&structure)?;
/// println!("{}", mmcif_content);
/// ```
pub fn write_mmcif_string(structure: &PdbStructure) -> Result<String, PdbError> {
    let mut buffer = Vec::new();
    write_mmcif(structure, &mut buffer)?;
    Ok(String::from_utf8_lossy(&buffer).into_owned())
}

/// Helper function to write the _entry category.
fn write_entry_info<W: Write>(writer: &mut W, structure_id: &str) -> io::Result<()> {
    writeln!(writer, "_entry.id   {}", cif_value(structure_id))?;
    writeln!(writer, "#")?;
    Ok(())
}

/// Helper function to write the _struct category.
fn write_struct_info<W: Write>(writer: &mut W, title: &str) -> io::Result<()> {
    writeln!(writer, "_struct.title   {}", cif_value(title))?;
    writeln!(writer, "#")?;
    Ok(())
}

fn write_cell_info<W: Write>(writer: &mut W, cell: &crate::records::UnitCell) -> io::Result<()> {
    writeln!(writer, "_cell.length_a      {}", cell.a)?;
    writeln!(writer, "_cell.length_b      {}", cell.b)?;
    writeln!(writer, "_cell.length_c      {}", cell.c)?;
    writeln!(writer, "_cell.angle_alpha   {}", cell.alpha)?;
    writeln!(writer, "_cell.angle_beta    {}", cell.beta)?;
    writeln!(writer, "_cell.angle_gamma   {}", cell.gamma)?;
    if let Some(z) = cell.z {
        writeln!(writer, "_cell.Z_PDB         {z}")?;
    }
    writeln!(writer, "#")?;
    if let Some(space_group) = &cell.space_group {
        writeln!(
            writer,
            "_symmetry.space_group_name_H-M   {}",
            cif_value(space_group)
        )?;
        writeln!(writer, "#")?;
    }
    Ok(())
}

/// Helper function to write the _atom_site loop.
fn write_atom_site_loop<W: Write>(writer: &mut W, structure: &PdbStructure) -> io::Result<()> {
    writeln!(writer, "loop_")?;
    writeln!(writer, "_atom_site.group_PDB")?;
    writeln!(writer, "_atom_site.id")?;
    writeln!(writer, "_atom_site.type_symbol")?;
    writeln!(writer, "_atom_site.label_atom_id")?;
    writeln!(writer, "_atom_site.label_alt_id")?;
    writeln!(writer, "_atom_site.label_comp_id")?;
    writeln!(writer, "_atom_site.label_asym_id")?;
    writeln!(writer, "_atom_site.label_seq_id")?;
    writeln!(writer, "_atom_site.auth_seq_id")?;
    writeln!(writer, "_atom_site.pdbx_PDB_ins_code")?;
    writeln!(writer, "_atom_site.Cartn_x")?;
    writeln!(writer, "_atom_site.Cartn_y")?;
    writeln!(writer, "_atom_site.Cartn_z")?;
    writeln!(writer, "_atom_site.occupancy")?;
    writeln!(writer, "_atom_site.B_iso_or_equiv")?;
    writeln!(writer, "_atom_site.pdbx_PDB_model_num")?;

    // Determine which atoms to write
    if !structure.models.is_empty() {
        // Write atoms from all models
        for model in &structure.models {
            for atom in &model.atoms {
                write_mmcif_atom_record(writer, atom, model.serial)?;
            }
        }
    } else {
        // Write atoms directly (single model, model_num = 1)
        for atom in &structure.atoms {
            write_mmcif_atom_record(writer, atom, 1)?;
        }
    }

    writeln!(writer, "#")?;
    Ok(())
}

/// Helper function to write a single atom record in mmCIF format.
fn write_mmcif_atom_record<W: Write>(
    writer: &mut W,
    atom: &crate::records::Atom,
    model_num: i32,
) -> io::Result<()> {
    // Use is_hetatm field to determine record type
    // Per mmCIF convention: HETATM records have "." for label_seq_id
    let (group_pdb, label_seq_id) = if atom.is_hetatm {
        ("HETATM", ".".to_string())
    } else {
        ("ATOM", atom.residue_seq.to_string())
    };

    // auth_seq_id always has the numeric residue sequence
    let auth_seq_id = atom.residue_seq;

    // Handle optional fields
    let alt_loc = atom
        .alt_loc
        .map_or(".".to_string(), |c| cif_value(&c.to_string()).into_owned());
    let ins_code = atom
        .ins_code
        .map_or("?".to_string(), |c| cif_value(&c.to_string()).into_owned());

    // Element symbol (use first character of atom name if element is empty)
    let element = if atom.element.is_empty() {
        atom.name.chars().next().unwrap_or('X').to_string()
    } else {
        atom.element.clone()
    };

    writeln!(
        writer,
        "{} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}",
        group_pdb,
        atom.serial,
        cif_value(&element),
        cif_value(&atom.name),
        alt_loc,
        cif_value(&atom.residue_name),
        cif_value(&atom.chain_id),
        label_seq_id,
        auth_seq_id,
        ins_code,
        Fixed::new(atom.x, 0, 3),
        Fixed::new(atom.y, 0, 3),
        Fixed::new(atom.z, 0, 3),
        Fixed::new(atom.occupancy, 0, 2),
        Fixed::new(atom.temp_factor, 0, 2),
        model_num
    )
}

/// Helper function to write the _entity_poly_seq loop from SEQRES records.
fn write_entity_poly_seq<W: Write>(writer: &mut W, structure: &PdbStructure) -> io::Result<()> {
    writeln!(writer, "loop_")?;
    writeln!(writer, "_entity_poly_seq.entity_id")?;
    writeln!(writer, "_entity_poly_seq.num")?;
    writeln!(writer, "_entity_poly_seq.mon_id")?;

    // Group SEQRES by chain and assign entity IDs
    let mut chain_to_entity: std::collections::HashMap<&str, i32> =
        std::collections::HashMap::new();
    let mut next_entity_id = 1;

    for seqres in &structure.seqres {
        let entity_id = *chain_to_entity.entry(&seqres.chain_id).or_insert_with(|| {
            let id = next_entity_id;
            next_entity_id += 1;
            id
        });

        // Write residues from this SEQRES record
        // SEQRES records are numbered starting at 1 for each chain
        let base_num = (seqres.serial - 1) * 13; // Each SEQRES line has up to 13 residues
        for (i, residue) in seqres.residues.iter().enumerate() {
            writeln!(
                writer,
                "{} {} {}",
                entity_id,
                base_num + i as i32 + 1,
                cif_value(residue)
            )?;
        }
    }

    writeln!(writer, "#")?;
    Ok(())
}

/// Formats a string as a CIF value, quoting it when a CIF reader would
/// otherwise misparse it (empty, containing whitespace, starting with a
/// reserved character, `.`/`?`, or a reserved word).
fn cif_value(value: &str) -> Cow<'_, str> {
    let is_reserved_word = value.get(..5).is_some_and(|prefix| {
        prefix.eq_ignore_ascii_case("data_") || prefix.eq_ignore_ascii_case("save_")
    }) || ["loop_", "stop_", "global_"]
        .iter()
        .any(|word| value.eq_ignore_ascii_case(word));
    let needs_quotes = value.is_empty()
        || value.chars().any(char::is_whitespace)
        || value.starts_with(['_', '#', '$', '\'', '"', '[', ']', ';'])
        || value == "."
        || value == "?"
        || is_reserved_word;

    if !needs_quotes {
        Cow::Borrowed(value)
    } else if !value.contains('"') {
        Cow::Owned(format!("\"{value}\""))
    } else if !value.contains('\'') {
        Cow::Owned(format!("'{value}'"))
    } else {
        Cow::Owned(format!("\"{}\"", value.replace('"', "'")))
    }
}

/// Helper function to write the _struct_conn_type and _struct_disulfid loops.
fn write_struct_disulfid<W: Write>(writer: &mut W, structure: &PdbStructure) -> io::Result<()> {
    // Write connection type
    writeln!(writer, "loop_")?;
    writeln!(writer, "_struct_conn_type.id")?;
    writeln!(writer, "_struct_conn_type.criteria")?;
    writeln!(writer, "disulf ?")?;
    writeln!(writer, "#")?;

    // Write disulfide bonds
    writeln!(writer, "loop_")?;
    writeln!(writer, "_struct_conn.id")?;
    writeln!(writer, "_struct_conn.conn_type_id")?;
    writeln!(writer, "_struct_conn.ptnr1_label_asym_id")?;
    writeln!(writer, "_struct_conn.ptnr1_label_comp_id")?;
    writeln!(writer, "_struct_conn.ptnr1_label_seq_id")?;
    writeln!(writer, "_struct_conn.ptnr2_label_asym_id")?;
    writeln!(writer, "_struct_conn.ptnr2_label_comp_id")?;
    writeln!(writer, "_struct_conn.ptnr2_label_seq_id")?;
    writeln!(writer, "_struct_conn.pdbx_dist_value")?;

    for ssbond in &structure.ssbonds {
        writeln!(
            writer,
            "disulf{} disulf {} {} {} {} {} {} {:.3}",
            ssbond.serial,
            cif_value(&ssbond.chain1_id),
            cif_value(&ssbond.residue1_name),
            ssbond.residue1_seq,
            cif_value(&ssbond.chain2_id),
            cif_value(&ssbond.residue2_name),
            ssbond.residue2_seq,
            ssbond.length
        )?;
    }

    writeln!(writer, "#")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Fixed, cif_value};
    use proptest::prelude::*;

    fn standard(value: f64, width: usize, decimals: usize) -> String {
        format!("{value:width$.decimals$}")
    }

    #[test]
    fn fixed_writes_what_the_standard_formatting_writes() {
        let values = [
            0.0,
            -0.0,
            0.0004,
            -0.0004,
            0.0005,
            -0.0005,
            0.0015,
            0.005,
            0.125,
            1.0005,
            2.675,
            -2.675,
            0.9995,
            9.9995,
            -9.9996,
            99.995,
            1234.5678,
            -999.9995,
            99999.9994,
            123456789.123,
            999_999_999.999,
            1e9,
            -1e9,
            1e15,
            1e300,
            5e-324,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        for value in values {
            for (width, decimals) in [
                (8, 3),
                (6, 2),
                (0, 3),
                (0, 2),
                (9, 3),
                (7, 2),
                (0, 0),
                (20, 3),
            ] {
                assert_eq!(
                    Fixed::new(value, width, decimals).to_string(),
                    standard(value, width, decimals),
                    "{value:?} in {width}.{decimals}"
                );
            }
        }
        // More decimals than the short way knows go to the standard formatting.
        assert_eq!(
            Fixed::new(1.23456789, 12, 6).to_string(),
            standard(1.23456789, 12, 6)
        );
    }

    proptest! {
        /// Any `f64` at all, by its bits.
        #[test]
        fn fixed_equals_the_standard_formatting_for_any_number(bits in any::<u64>(), decimals in 0usize..5) {
            let value = f64::from_bits(bits);
            prop_assert_eq!(Fixed::new(value, 8, decimals).to_string(), standard(value, 8, decimals));
        }

        /// Numbers of the size found in files, including those at and next to
        /// a half of the last decimal, where rounding is decided.
        #[test]
        fn fixed_equals_the_standard_formatting_near_halves(
            thousandths in -99_999_999i64..99_999_999,
            nudge in -3i64..4,
            half in any::<bool>(),
            decimals in 2usize..4,
        ) {
            let scale = if decimals == 3 { 1000.0 } else { 100.0 };
            let exact = (thousandths as f64 + if half { 0.5 } else { 0.0 }) / scale;
            let value = f64::from_bits((exact.to_bits() as i64 + nudge) as u64);
            for width in [0, 6, 8] {
                prop_assert_eq!(Fixed::new(value, width, decimals).to_string(), standard(value, width, decimals));
            }
        }

        /// Numbers read from a file with three decimals and written back.
        #[test]
        fn fixed_equals_the_standard_formatting_for_coordinates(value in -9999.999f64..99999.999) {
            let read: f64 = format!("{value:.3}").parse().unwrap();
            prop_assert_eq!(Fixed::new(read, 8, 3).to_string(), standard(read, 8, 3));
            prop_assert_eq!(Fixed::new(value, 8, 3).to_string(), standard(value, 8, 3));
            prop_assert_eq!(Fixed::new(value, 6, 2).to_string(), standard(value, 6, 2));
        }
    }

    #[test]
    fn cif_value_leaves_plain_values_bare() {
        for value in ["A", "CA", "HOH", "O5'", "1.5", "C1'"] {
            assert_eq!(cif_value(value), value);
        }
    }

    #[test]
    fn cif_value_quotes_values_a_cif_reader_would_misparse() {
        let cases = [
            ("", "\"\""),
            (" ", "\" \""),
            ("a b", "\"a b\""),
            ("a\tb", "\"a\tb\""),
            ("_x", "\"_x\""),
            ("#1", "\"#1\""),
            ("$x", "\"$x\""),
            ("'x", "\"'x\""),
            ("\"x", "'\"x'"),
            ("[x", "\"[x\""),
            ("]x", "\"]x\""),
            (";x", "\";x\""),
            (".", "\".\""),
            ("?", "\"?\""),
            ("data_x", "\"data_x\""),
            ("DATA_x", "\"DATA_x\""),
            ("save_x", "\"save_x\""),
            ("loop_", "\"loop_\""),
            ("stop_", "\"stop_\""),
            ("global_", "\"global_\""),
        ];
        for (value, expected) in cases {
            assert_eq!(cif_value(value), expected, "value {value:?}");
        }
    }

    #[test]
    fn cif_value_picks_a_quote_character_the_value_does_not_contain() {
        assert_eq!(cif_value("say \"hi\""), "'say \"hi\"'");
        assert_eq!(cif_value("it's here"), "\"it's here\"");
        // A value containing both quote characters cannot be quoted safely on
        // one line; double quotes are replaced so the output stays parseable.
        assert_eq!(cif_value("it's \"x\""), "\"it's 'x'\"");
    }
}
