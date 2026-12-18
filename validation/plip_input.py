"""PDB text in the form PLIP needs to report atoms by their serial numbers.

PLIP renumbers the atoms of a file before it analyses it: hydrogens are
dropped, serial numbers are made consecutive and a TER record takes a number.
The atom numbers it reports are these new ones, and CONECT records are not
adjusted. `clean_for_plip` writes the file that way in the first place, so
that PLIP's numbers are the serial numbers of the file.
"""


def clean_for_plip(text):
    """Text without hydrogens, with consecutive serial numbers (TER included) and matching CONECT records."""
    lines, new_serial, serial = [], {}, 0
    for line in text.splitlines():
        record = line[:6]
        if record in ("ATOM  ", "HETATM"):
            element = line[76:78].strip().upper()
            if element in ("H", "D"):
                continue
            serial += 1
            new_serial[line[6:11]] = serial
            lines.append(f"{record}{serial:5d}{line[11:]}")
        elif record.startswith("TER"):
            serial += 1
            lines.append(f"TER   {serial:5d}{line[11:]}")
        elif record == "CONECT":
            fields = [line[6 + 5 * k : 11 + 5 * k] for k in range((len(line) - 6 + 4) // 5)]
            fields = [new_serial.get(f) for f in fields if f.strip()]
            if fields and fields[0] is not None:
                partners = [f for f in fields[1:] if f is not None]
                if partners:
                    lines.append("CONECT" + "".join(f"{f:5d}" for f in [fields[0]] + partners))
        else:
            lines.append(line)
    return "\n".join(lines) + "\n"


def atom_ids(text):
    """(chain, residue number, residue name, atom name) by serial number."""
    ids = {}
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            ids[int(line[6:11])] = (line[21], int(line[22:26]), line[17:20].strip(), line[12:16].strip())
    return ids
