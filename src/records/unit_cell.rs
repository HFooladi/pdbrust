//! Unit cell (CRYST1 record) structure

/// The unit cell of a crystal structure, or the periodic box of a simulation.
///
/// Read from the CRYST1 record of a PDB file, or from the `_cell` and
/// `_symmetry` categories of an mmCIF file.
///
/// Structures that are not crystals (NMR, electron microscopy) usually carry a
/// placeholder cell with all three lengths equal to 1 Å; it is kept as read.
#[derive(Debug, Clone, PartialEq)]
pub struct UnitCell {
    /// Length of cell edge a, in Angstroms.
    pub a: f64,
    /// Length of cell edge b, in Angstroms.
    pub b: f64,
    /// Length of cell edge c, in Angstroms.
    pub c: f64,
    /// Angle alpha (between b and c), in degrees.
    pub alpha: f64,
    /// Angle beta (between a and c), in degrees.
    pub beta: f64,
    /// Angle gamma (between a and b), in degrees.
    pub gamma: f64,
    /// Hermann-Mauguin space group symbol, such as `P 21 21 21`.
    pub space_group: Option<String>,
    /// Z value: the number of polymer chains in the unit cell.
    pub z: Option<i32>,
}

impl UnitCell {
    /// Volume of the cell, in cubic Angstroms.
    pub fn volume(&self) -> f64 {
        let (ca, cb, cg) = (
            self.alpha.to_radians().cos(),
            self.beta.to_radians().cos(),
            self.gamma.to_radians().cos(),
        );
        let root = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg;
        self.a * self.b * self.c * root.max(0.0).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn volume_of_an_orthogonal_and_a_hexagonal_cell() {
        let mut cell = UnitCell {
            a: 10.0,
            b: 20.0,
            c: 30.0,
            alpha: 90.0,
            beta: 90.0,
            gamma: 90.0,
            space_group: None,
            z: None,
        };
        assert!((cell.volume() - 6000.0).abs() < 1e-9);
        cell.gamma = 120.0;
        assert!((cell.volume() - 6000.0 * (3.0f64).sqrt() / 2.0).abs() < 1e-9);
    }
}
