//! Van der Waals and covalent radii tables.
//!
//! The radii are those of RDKit's periodic table, which is what PoseBusters
//! uses, so that the distance and volume checks of this module give the same
//! results as PoseBusters:
//!
//! - van der Waals radii as in RDKit 2026.09 (for example N 1.60, O 1.55,
//!   Zn 2.10);
//! - covalent radii as in RDKit 2026.09 (Cordero et al. 2008).
//!
//! The table was written out from RDKit by script, for all 118 elements.

/// (symbol, van der Waals radius, covalent radius) in Angstroms, by atomic number.
const RADII: [(&str, f64, f64); 118] = [
    ("H", 1.20, 0.31),
    ("HE", 1.40, 0.28),
    ("LI", 2.20, 1.28),
    ("BE", 1.90, 0.96),
    ("B", 1.80, 0.84),
    ("C", 1.70, 0.76),
    ("N", 1.60, 0.71),
    ("O", 1.55, 0.66),
    ("F", 1.50, 0.57),
    ("NE", 1.54, 0.58),
    ("NA", 2.40, 1.66),
    ("MG", 2.20, 1.41),
    ("AL", 2.10, 1.21),
    ("SI", 2.10, 1.11),
    ("P", 1.95, 1.07),
    ("S", 1.80, 1.05),
    ("CL", 1.80, 1.02),
    ("AR", 1.88, 1.06),
    ("K", 2.80, 2.03),
    ("CA", 2.40, 1.76),
    ("SC", 2.30, 1.70),
    ("TI", 2.15, 1.60),
    ("V", 2.05, 1.52),
    ("CR", 2.05, 1.39),
    ("MN", 2.05, 1.39),
    ("FE", 2.05, 1.32),
    ("CO", 2.00, 1.26),
    ("NI", 2.00, 1.24),
    ("CU", 2.00, 1.32),
    ("ZN", 2.10, 1.22),
    ("GA", 2.10, 1.22),
    ("GE", 2.10, 1.20),
    ("AS", 2.05, 1.19),
    ("SE", 1.90, 1.20),
    ("BR", 1.90, 1.20),
    ("KR", 2.02, 1.16),
    ("RB", 2.90, 2.20),
    ("SR", 2.55, 1.95),
    ("Y", 2.40, 1.90),
    ("ZR", 2.30, 1.75),
    ("NB", 2.15, 1.64),
    ("MO", 2.10, 1.54),
    ("TC", 2.05, 1.47),
    ("RU", 2.05, 1.46),
    ("RH", 2.00, 1.42),
    ("PD", 2.05, 1.39),
    ("AG", 2.10, 1.45),
    ("CD", 2.20, 1.44),
    ("IN", 2.20, 1.42),
    ("SN", 2.25, 1.39),
    ("SB", 2.20, 1.39),
    ("TE", 2.10, 1.38),
    ("I", 2.10, 1.39),
    ("XE", 2.16, 1.40),
    ("CS", 3.00, 2.44),
    ("BA", 2.70, 2.15),
    ("LA", 2.50, 2.07),
    ("CE", 2.48, 2.04),
    ("PR", 2.47, 2.03),
    ("ND", 2.45, 2.01),
    ("PM", 2.43, 1.99),
    ("SM", 2.42, 1.98),
    ("EU", 2.40, 1.98),
    ("GD", 2.38, 1.96),
    ("TB", 2.37, 1.94),
    ("DY", 2.35, 1.92),
    ("HO", 2.33, 1.92),
    ("ER", 2.32, 1.89),
    ("TM", 2.30, 1.90),
    ("YB", 2.28, 1.87),
    ("LU", 2.27, 1.87),
    ("HF", 2.25, 1.75),
    ("TA", 2.20, 1.70),
    ("W", 2.10, 1.62),
    ("RE", 2.05, 1.51),
    ("OS", 2.00, 1.44),
    ("IR", 2.00, 1.41),
    ("PT", 2.05, 1.36),
    ("AU", 2.10, 1.36),
    ("HG", 2.05, 1.32),
    ("TL", 2.20, 1.45),
    ("PB", 2.30, 1.46),
    ("BI", 2.30, 1.48),
    ("PO", 2.00, 1.40),
    ("AT", 2.00, 1.50),
    ("RN", 2.00, 1.50),
    ("FR", 2.00, 2.60),
    ("RA", 2.00, 2.20),
    ("AC", 2.00, 2.15),
    ("TH", 2.40, 2.06),
    ("PA", 2.00, 2.00),
    ("U", 2.30, 1.96),
    ("NP", 2.00, 1.90),
    ("PU", 2.00, 1.87),
    ("AM", 2.00, 1.80),
    ("CM", 2.00, 1.69),
    ("BK", 2.00, 1.90),
    ("CF", 2.00, 1.90),
    ("ES", 2.00, 1.90),
    ("FM", 2.00, 1.90),
    ("MD", 2.00, 1.90),
    ("NO", 2.00, 1.90),
    ("LR", 2.00, 1.90),
    ("RF", 2.00, 1.90),
    ("DB", 2.00, 1.90),
    ("SG", 2.00, 1.90),
    ("BH", 2.00, 1.90),
    ("HS", 2.00, 1.90),
    ("MT", 2.00, 1.90),
    ("DS", 2.00, 1.90),
    ("RG", 2.00, 1.90),
    ("CN", 2.00, 1.90),
    ("NH", 2.00, 1.36),
    ("FL", 2.00, 1.43),
    ("MC", 2.00, 1.62),
    ("LV", 2.00, 1.75),
    ("TS", 2.00, 1.65),
    ("OG", 2.00, 1.57),
];

/// Default van der Waals radius for unknown elements (Angstroms).
/// This is a conservative value close to carbon.
pub const DEFAULT_VDW_RADIUS: f64 = 1.70;

/// Default covalent radius for unknown elements (Angstroms).
pub const DEFAULT_COVALENT_RADIUS: f64 = 1.00;

/// Elements PoseBusters counts as inorganic cofactors wherever they occur.
const INORGANIC_COFACTOR_ELEMENTS: [&str; 17] = [
    "LI", "BE", "NA", "MG", "CL", "K", "CA", "MN", "FE", "CO", "NI", "CU", "ZN", "BR", "RB", "MO",
    "CD",
];

/// Residues (chemical component codes) PoseBusters counts as inorganic cofactors.
const INORGANIC_COFACTOR_RESIDUES: [&str; 8] =
    ["FES", "MOS", "PO3", "PO4", "PPK", "SO3", "SO4", "VO4"];

/// Elements that are not metals: non-metals, metalloids and noble gases.
const NOT_METALS: [&str; 26] = [
    "H", "HE", "B", "C", "N", "O", "F", "NE", "SI", "P", "S", "CL", "AR", "GE", "AS", "SE", "BR",
    "KR", "SB", "TE", "I", "XE", "AT", "RN", "TS", "OG",
];

/// The row of the table for an element symbol (any case; `D` and `T` are hydrogen).
fn radii_of(element: &str) -> Option<&'static (&'static str, f64, f64)> {
    let symbol = element.trim();
    if symbol.eq_ignore_ascii_case("D") || symbol.eq_ignore_ascii_case("T") {
        return RADII.first();
    }
    RADII
        .iter()
        .find(|(name, _, _)| name.eq_ignore_ascii_case(symbol))
}

/// Get the van der Waals radius for an element.
///
/// Returns RDKit's radius for known elements, or a conservative default
/// value (1.70 Å) for unknown elements.
///
/// # Arguments
///
/// * `element` - Element symbol (case-insensitive)
///
/// # Returns
///
/// The van der Waals radius in Angstroms.
///
/// # Examples
///
/// ```ignore
/// use pdbrust::ligand_quality::vdw_radius;
///
/// assert_eq!(vdw_radius("C"), 1.70);
/// assert_eq!(vdw_radius("N"), 1.60);
/// assert_eq!(vdw_radius("O"), 1.55);
/// assert_eq!(vdw_radius("h"), 1.20); // case-insensitive
/// ```
pub fn vdw_radius(element: &str) -> f64 {
    radii_of(element).map_or(DEFAULT_VDW_RADIUS, |row| row.1)
}

/// The largest van der Waals radius of the table.
#[cfg(test)]
pub(crate) fn largest_vdw_radius() -> f64 {
    RADII.iter().map(|row| row.1).fold(0.0, f64::max)
}

/// Get the covalent radius for an element.
///
/// Returns RDKit's radius (Cordero et al. 2008) for known elements, or a default
/// value (1.00 Å) for unknown elements.
///
/// # Arguments
///
/// * `element` - Element symbol (case-insensitive)
///
/// # Returns
///
/// The covalent radius in Angstroms.
pub fn covalent_radius(element: &str) -> f64 {
    radii_of(element).map_or(DEFAULT_COVALENT_RADIUS, |row| row.2)
}

/// Check if an element is a metal.
///
/// True for every metallic element of the periodic table; false for
/// non-metals, metalloids, noble gases and unknown symbols.
///
/// # Arguments
///
/// * `element` - Element symbol (case-insensitive)
pub fn is_metal(element: &str) -> bool {
    let symbol = element.trim();
    !symbol.eq_ignore_ascii_case("D")
        && !symbol.eq_ignore_ascii_case("T")
        && radii_of(symbol).is_some()
        && !NOT_METALS
            .iter()
            .any(|name| name.eq_ignore_ascii_case(symbol))
}

/// Check if an atom counts as an inorganic cofactor in PoseBusters' sense:
/// one of a fixed list of elements (metal ions and halides), or part of a
/// small inorganic group such as sulfate or an iron-sulfur cluster.
///
/// Distances to inorganic cofactors are judged by covalent radii, because
/// coordination brings them closer than van der Waals contact.
///
/// # Arguments
///
/// * `element` - Element symbol (case-insensitive)
/// * `residue_name` - Residue name of the atom
pub fn is_inorganic_cofactor(element: &str, residue_name: &str) -> bool {
    let symbol = element.trim();
    INORGANIC_COFACTOR_ELEMENTS
        .iter()
        .any(|name| name.eq_ignore_ascii_case(symbol))
        || INORGANIC_COFACTOR_RESIDUES.contains(&residue_name.trim())
}

/// Check if an element symbol is hydrogen (or deuterium).
pub fn is_hydrogen_element(element: &str) -> bool {
    let symbol = element.trim();
    symbol.eq_ignore_ascii_case("H") || symbol.eq_ignore_ascii_case("D")
}

/// Calculate the expected minimum distance between two atoms.
///
/// Uses the van der Waals radii with a scaling factor to determine
/// the minimum allowed distance (0.75 × sum of vdW radii in PoseBusters).
///
/// # Arguments
///
/// * `element1` - First element symbol
/// * `element2` - Second element symbol
/// * `scale` - Scaling factor (typically 0.75 for clash detection)
///
/// # Returns
///
/// The minimum expected distance in Angstroms.
pub fn min_contact_distance(element1: &str, element2: &str, scale: f64) -> f64 {
    (vdw_radius(element1) + vdw_radius(element2)) * scale
}

/// The same with covalent radii, for contacts with inorganic cofactors.
pub fn min_covalent_contact_distance(element1: &str, element2: &str, scale: f64) -> f64 {
    (covalent_radius(element1) + covalent_radius(element2)) * scale
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_vdw_radius_common_elements() {
        assert_eq!(vdw_radius("H"), 1.20);
        assert_eq!(vdw_radius("C"), 1.70);
        assert_eq!(vdw_radius("N"), 1.60);
        assert_eq!(vdw_radius("O"), 1.55);
        assert_eq!(vdw_radius("S"), 1.80);
    }

    #[test]
    fn test_vdw_radius_case_insensitive() {
        assert_eq!(vdw_radius("C"), vdw_radius("c"));
        assert_eq!(vdw_radius("CL"), vdw_radius("cl"));
        assert_eq!(vdw_radius("CL"), vdw_radius("Cl"));
        assert_eq!(vdw_radius(" ZN"), vdw_radius("Zn"));
    }

    #[test]
    fn test_vdw_radius_unknown_element() {
        assert_eq!(vdw_radius("XX"), DEFAULT_VDW_RADIUS);
        assert_eq!(vdw_radius(""), DEFAULT_VDW_RADIUS);
    }

    #[test]
    fn test_covalent_radius_common_elements() {
        assert_eq!(covalent_radius("C"), 0.76);
        assert_eq!(covalent_radius("N"), 0.71);
        assert_eq!(covalent_radius("O"), 0.66);
        assert_eq!(covalent_radius("FE"), 1.32);
    }

    #[test]
    fn test_covalent_radius_unknown_element() {
        assert_eq!(covalent_radius("XX"), DEFAULT_COVALENT_RADIUS);
    }

    #[test]
    fn test_deuterium_is_hydrogen() {
        assert_eq!(vdw_radius("D"), vdw_radius("H"));
        assert_eq!(covalent_radius("d"), covalent_radius("H"));
        assert!(is_hydrogen_element("D") && is_hydrogen_element(" h "));
        assert!(!is_hydrogen_element("HE") && !is_hydrogen_element(""));
    }

    #[test]
    fn test_is_metal() {
        for metal in [
            "FE", "ZN", "MG", "fe", "CD", "HG", "PT", "W", "LI", "U", "Mo",
        ] {
            assert!(is_metal(metal), "{metal}");
        }
        for other in ["C", "N", "O", "H", "D", "CL", "SE", "SI", "XE", "", "XX"] {
            assert!(!is_metal(other), "{other}");
        }
    }

    #[test]
    fn test_is_inorganic_cofactor() {
        assert!(is_inorganic_cofactor("ZN", "ZN"));
        assert!(is_inorganic_cofactor("Fe", "HEM")); // the iron of a haem
        assert!(!is_inorganic_cofactor("C", "HEM"));
        assert!(is_inorganic_cofactor("O", "SO4"));
        assert!(is_inorganic_cofactor("CL", "CL"));
        assert!(!is_inorganic_cofactor("O", "GOL"));
    }

    #[test]
    fn test_min_contact_distance() {
        // C-C contact: (1.70 + 1.70) * 0.75 = 2.55
        assert!((min_contact_distance("C", "C", 0.75) - 2.55).abs() < 1e-10);
        // C-N contact: (1.70 + 1.60) * 0.75 = 2.475
        assert!((min_contact_distance("C", "N", 0.75) - 2.475).abs() < 1e-10);
        // C-Zn with covalent radii: (0.76 + 1.22) * 0.75 = 1.485
        assert!((min_covalent_contact_distance("C", "ZN", 0.75) - 1.485).abs() < 1e-10);
    }

    #[test]
    fn test_every_element_has_radii() {
        assert_eq!(RADII.len(), 118);
        for (symbol, vdw, covalent) in RADII {
            assert!(vdw > 0.9 && vdw < 4.0, "{symbol}");
            assert!(covalent > 0.2 && covalent < 3.0, "{symbol}");
            assert_eq!(symbol, symbol.to_uppercase());
        }
    }
}
