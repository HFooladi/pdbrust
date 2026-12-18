//! mmCIF files are read by the CIF syntax, not line by line.

use pdbrust::parse_mmcif_string;

const ATOM_SITE_TAGS: &str = "loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
";

#[test]
fn atom_rows_may_be_wrapped_and_names_quoted_either_way() {
    let text = format!(
        "data_T\n{ATOM_SITE_TAGS}\
         ATOM 1 O \"O5'\" . A A 1 1 ? 1.0 2.0 3.0 1.00 10.0 1 A 1\n\
         ATOM 2 C 'C5''   . A A 1 1 ?\n   4.0 5.0 6.0 1.00 11.0 1 A 1 # wrapped row\n\
         HETATM 3 N 'N A' . HEM B 2 . ? 7.0 8.0 9.0 1.00 12.0 2 B 1\n"
    );
    let structure = parse_mmcif_string(&text).unwrap();
    let names: Vec<&str> = structure.atoms.iter().map(|a| a.name.as_str()).collect();
    assert_eq!(names, ["O5'", "C5'", "N A"]);
    assert_eq!(structure.atoms[1].x, 4.0);
    assert_eq!(structure.atoms[1].temp_factor, 11.0);
    assert_eq!(structure.atoms[2].residue_name, "HEM");
    assert_eq!(structure.atoms[2].chain_id, "B");
    assert_eq!(structure.atoms[2].z, 9.0);
}

#[test]
fn a_title_is_read_from_any_kind_of_value() {
    let atoms = format!("{ATOM_SITE_TAGS}ATOM 1 N N . ALA A 1 1 ? 1.0 2.0 3.0 1.00 10.0 1 A 1\n");
    let title = |value: &str| {
        parse_mmcif_string(&format!("data_T\n_struct.title {value}\n{atoms}"))
            .unwrap()
            .title
    };
    assert_eq!(title("'HIV-1 protease'").as_deref(), Some("HIV-1 protease"));
    assert_eq!(
        title("\"Crambin at 0.54 A; it's small\"").as_deref(),
        Some("Crambin at 0.54 A; it's small")
    );
    assert_eq!(
        title("\n;Structure of a 5'-nucleotidase\n in two lines\n;").as_deref(),
        Some("Structure of a 5'-nucleotidase in two lines")
    );
    assert_eq!(title("?"), None);
}

#[test]
fn only_the_first_data_block_gives_atoms() {
    let row = "ATOM 1 N N . ALA A 1 1 ? 1.0 2.0 3.0 1.00 10.0 1 A 1\n";
    let text = format!(
        "data_ONE\n_struct.title first\n{ATOM_SITE_TAGS}{row}\
         data_TWO\n_struct.title second\n{ATOM_SITE_TAGS}{row}{row}"
    );
    let structure = parse_mmcif_string(&text).unwrap();
    assert_eq!(structure.atoms.len(), 1);
    assert_eq!(structure.title.as_deref(), Some("first"));
}
