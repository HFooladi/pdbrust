//! A grid of cubic cells and a bounding box for finding the points near a
//! position without testing every pair. Internal to the crate.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// A fast hash for cell keys. The standard hasher is built to withstand
/// chosen keys, which costs more than the distance tests it saves here; cell
/// keys come from coordinates and are looked up 27 times per search.
#[derive(Default)]
pub(crate) struct CellHasher(u64);

impl CellHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.0 = (self.0.rotate_left(5) ^ word).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl Hasher for CellHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            self.add(u64::from_ne_bytes(
                chunk.try_into().expect("a chunk of 8 bytes"),
            ));
        }
        for &byte in chunks.remainder() {
            self.add(u64::from(byte));
        }
    }

    #[inline]
    fn write_usize(&mut self, word: usize) {
        self.add(word as u64);
    }

    #[inline]
    fn finish(&self) -> u64 {
        // The table takes its bucket from the low bits and its tag from the
        // high bits: mix both halves into each other.
        let mixed = self.0 ^ (self.0 >> 32);
        mixed.wrapping_mul(0x9e37_79b9_7f4a_7c15)
    }
}

type Cells = HashMap<[i64; 3], Vec<usize>, BuildHasherDefault<CellHasher>>;

/// Point indices filed by the cell their position falls in.
///
/// [`CellGrid::for_each_near`] visits every point within `cutoff` of a
/// position and others a little farther away; the caller applies its own
/// distance test. The points of one cell are visited in the order they were
/// given, but the order between cells is not specified.
pub(crate) struct CellGrid {
    cell: f64,
    cells: Cells,
}

impl CellGrid {
    /// Files `points` (index, position) for searches up to `cutoff`.
    ///
    /// Returns `None` when the cutoff is not a positive finite number or a
    /// coordinate is not finite; the caller then has to test every pair.
    pub(crate) fn new(
        points: impl IntoIterator<Item = (usize, [f64; 3])>,
        cutoff: f64,
    ) -> Option<Self> {
        if !cutoff.is_finite() || cutoff <= 0.0 {
            return None;
        }
        // Slightly larger than the cutoff, so that rounding in the division
        // cannot put two points within the cutoff more than one cell apart.
        let cell = cutoff * 1.000_001;
        let mut cells = Cells::default();
        for (index, position) in points {
            if position.iter().any(|c| !c.is_finite()) {
                return None;
            }
            cells
                .entry(Self::key(cell, &position))
                .or_default()
                .push(index);
        }
        Some(Self { cell, cells })
    }

    fn key(cell: f64, position: &[f64; 3]) -> [i64; 3] {
        // `as` saturates, so far-away positions share the outermost cell.
        position.map(|c| (c / cell).floor() as i64)
    }

    /// Calls `visit` with the index of every point in the cell of `position`
    /// and in the 26 cells around it.
    pub(crate) fn for_each_near(&self, position: &[f64; 3], mut visit: impl FnMut(usize)) {
        if position.iter().any(|c| !c.is_finite()) {
            return;
        }
        let [x, y, z] = Self::key(self.cell, position);
        // The cell itself and its neighbours; at the ends of the range of
        // `i64` there is no cell beyond.
        let around = |c: i64| [Some(c), c.checked_sub(1), c.checked_add(1)];
        for cx in around(x).into_iter().flatten() {
            for cy in around(y).into_iter().flatten() {
                for cz in around(z).into_iter().flatten() {
                    if let Some(indices) = self.cells.get(&[cx, cy, cz]) {
                        indices.iter().for_each(|&index| visit(index));
                    }
                }
            }
        }
    }
}

/// A box around a set of points, widened by a reach: a position outside it
/// is farther than the reach from every point of the set, so only positions
/// inside need a distance test.
#[cfg(any(feature = "ligand-quality", feature = "dockq", test))]
pub(crate) struct Region {
    /// Lowest and highest corner; `None` when the box is all of space.
    corners: Option<([f64; 3], [f64; 3])>,
}

#[cfg(any(feature = "ligand-quality", feature = "dockq", test))]
impl Region {
    /// The box around `points` widened by `reach` (its sign is ignored) and a
    /// margin for rounding. All of space when the reach or a coordinate is
    /// not finite; nowhere when there are no points.
    pub(crate) fn around(points: impl IntoIterator<Item = [f64; 3]>, reach: f64) -> Self {
        let everywhere = Self { corners: None };
        if !reach.is_finite() {
            return everywhere;
        }
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        let mut extent = 0.0_f64;
        for point in points {
            for axis in 0..3 {
                let c = point[axis];
                if !c.is_finite() {
                    return everywhere;
                }
                low[axis] = low[axis].min(c);
                high[axis] = high[axis].max(c);
                extent = extent.max(c.abs());
            }
        }
        if low[0] > high[0] {
            return Self {
                corners: Some((low, high)),
            };
        }
        // Far larger than the rounding error of a coordinate difference.
        let pad = reach.abs() * 1.000_001 + 1e-6 * (1.0 + extent);
        Self {
            corners: Some((low.map(|c| c - pad), high.map(|c| c + pad))),
        }
    }

    /// Whether the position is inside the box.
    pub(crate) fn contains(&self, position: &[f64; 3]) -> bool {
        match &self.corners {
            None => true,
            Some((low, high)) => (0..3).all(|k| position[k] >= low[k] && position[k] <= high[k]),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(grid: &CellGrid, position: [f64; 3]) -> Vec<usize> {
        let mut found = Vec::new();
        grid.for_each_near(&position, |index| found.push(index));
        found.sort_unstable();
        found
    }

    #[test]
    fn finds_every_point_within_the_cutoff() {
        // A deterministic scatter of points, some of them on cell boundaries.
        let mut points = Vec::new();
        let mut state = 12345u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) as f64 / (1u64 << 31) as f64) * 40.0 - 20.0
        };
        for _ in 0..400 {
            points.push([next(), next(), next()]);
        }
        for k in -3..=3 {
            points.push([6.0 * k as f64, 0.0, -6.0 * k as f64]);
        }
        let cutoff = 6.0;
        let grid = CellGrid::new(points.iter().copied().enumerate(), cutoff).unwrap();
        for a in &points {
            let found = near(&grid, *a);
            for (index, b) in points.iter().enumerate() {
                let d2: f64 = (0..3).map(|k| (a[k] - b[k]).powi(2)).sum();
                if d2 <= cutoff * cutoff {
                    assert!(found.contains(&index), "missed a point within the cutoff");
                }
            }
        }
    }

    #[test]
    fn refuses_what_it_cannot_file() {
        assert!(CellGrid::new([(0, [0.0; 3])], 0.0).is_none());
        assert!(CellGrid::new([(0, [0.0; 3])], f64::NAN).is_none());
        assert!(CellGrid::new([(0, [0.0; 3])], f64::INFINITY).is_none());
        assert!(CellGrid::new([(0, [f64::NAN, 0.0, 0.0])], 5.0).is_none());
    }

    #[test]
    fn far_away_positions_do_not_overflow() {
        let points = [[1e300, 0.0, 0.0], [-1e300, 0.0, 0.0], [1.0, 2.0, 3.0]];
        let grid = CellGrid::new(points.iter().copied().enumerate(), 5.0).unwrap();
        assert!(near(&grid, [1e300, 0.0, 0.0]).contains(&0));
        assert!(near(&grid, [-1e300, 0.0, 0.0]).contains(&1));
        assert_eq!(near(&grid, [0.0, 0.0, 0.0]), vec![2]);
    }

    #[test]
    fn region_holds_every_position_within_the_reach() {
        let mut state = 99u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) as f64 / (1u64 << 31) as f64) * 60.0 - 30.0
        };
        let points: Vec<[f64; 3]> = (0..50)
            .map(|_| [next() / 4.0, next() / 4.0, next()])
            .collect();
        let reach = 5.0;
        let region = Region::around(points.iter().copied(), reach);
        let mut outside = 0;
        for _ in 0..5000 {
            let p = [next(), next(), next()];
            let within = points.iter().any(|q| {
                let d2: f64 = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum();
                d2 <= reach * reach
            });
            assert!(!within || region.contains(&p));
            outside += usize::from(!region.contains(&p));
        }
        assert!(outside > 1000, "the box should leave most positions out");
        // A position exactly at the reach along one axis is inside.
        let single = Region::around([[1.0, 2.0, 3.0]], 5.0);
        assert!(single.contains(&[6.0, 2.0, 3.0]));
        assert!(single.contains(&[1.0, -3.0, 3.0]));
        assert!(!single.contains(&[6.1, 2.0, 3.0]));
        // The sign of the reach does not matter.
        assert!(Region::around([[1.0, 2.0, 3.0]], -5.0).contains(&[6.0, 2.0, 3.0]));
    }

    #[test]
    fn region_without_bounds_or_points() {
        let anywhere = [1e9, -1e9, 0.0];
        assert!(Region::around([[0.0; 3]], f64::INFINITY).contains(&anywhere));
        assert!(Region::around([[0.0; 3]], f64::NAN).contains(&anywhere));
        assert!(Region::around([[0.0; 3], [f64::INFINITY, 0.0, 0.0]], 5.0).contains(&anywhere));
        assert!(Region::around([[0.0; 3], [f64::NAN, 0.0, 0.0]], 5.0).contains(&anywhere));
        assert!(!Region::around([], 5.0).contains(&[0.0; 3]));
        assert!(!Region::around([[0.0; 3]], 5.0).contains(&[f64::NAN, 0.0, 0.0]));
    }

    #[test]
    fn cell_hashes_are_spread_out() {
        use std::hash::BuildHasher;
        let build = BuildHasherDefault::<CellHasher>::default();
        let mut full = std::collections::HashSet::new();
        let mut low = std::collections::HashSet::new();
        let mut high = std::collections::HashSet::new();
        let side = 40i64;
        for x in -side / 2..side / 2 {
            for y in -side / 2..side / 2 {
                for z in -side / 2..side / 2 {
                    let hash = build.hash_one([x, y, z]);
                    full.insert(hash);
                    low.insert(hash & 0xffff);
                    high.insert(hash >> 57);
                }
            }
        }
        // 64,000 neighbouring cells: no two share a hash, and the bits the
        // table uses (the lowest for the bucket, the highest 7 for the tag)
        // take nearly all their values.
        assert_eq!(full.len(), (side * side * side) as usize);
        assert!(low.len() > 35_000, "{} of 65,536 buckets used", low.len());
        assert_eq!(high.len(), 128);

        // Bytes that do not fill a word of eight are hashed too.
        let hash = |bytes: &[u8]| {
            let mut hasher = CellHasher::default();
            hasher.write(bytes);
            hasher.finish()
        };
        assert_ne!(hash(&[1, 2, 3]), hash(&[1, 2, 4]));
        assert_ne!(hash(&[7; 9]), hash(&[7; 10]));
    }
}
