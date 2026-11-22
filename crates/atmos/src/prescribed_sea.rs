//! A sea whose temperature and ice cover follow given values through the
//! year, for runs that tune the atmosphere and the land against an observed
//! ocean ([`crate::ColumnPhysics::with_prescribed_sea`]).
//!
//! The year is cut into equal slices, slice `s` centred at `(s + ½)/N` of
//! it, counted from the start of the year (model time 0, the northern
//! vernal equinox). Between two slice centres each cell's values are
//! interpolated linearly, cyclically over the year.

/// A year of sea temperatures and ice cover per cell, in equal slices.
#[derive(Clone, Debug, PartialEq)]
pub struct PrescribedSea {
    cells: usize,
    slices: usize,
    /// Sea temperature (K), slice by slice, each `cells` long.
    temperature: Vec<f64>,
    /// Ice cover (0–1 of the cell's ocean), likewise.
    cover: Vec<f64>,
    /// Thickness of the ice wherever there is some (m).
    thickness: f64,
}

impl PrescribedSea {
    /// The sea with `temperature[s]` (K) and `cover[s]` (0–1) for each cell
    /// in slice `s`, and ice `thickness` (m) thick.
    ///
    /// # Panics
    /// With no slice, slices of different lengths, a value that isn't
    /// finite, a cover outside 0–1, or a thickness that isn't positive.
    pub fn new(temperature: Vec<Vec<f64>>, cover: Vec<Vec<f64>>, thickness: f64) -> Self {
        let slices = temperature.len();
        assert!(slices > 0, "a prescribed sea needs at least one slice");
        assert_eq!(cover.len(), slices, "as many cover slices as temperature's");
        let cells = temperature[0].len();
        assert!(
            temperature.iter().chain(&cover).all(|s| s.len() == cells),
            "every slice needs one value per cell"
        );
        assert!(
            temperature.iter().flatten().all(|t| t.is_finite()),
            "sea temperatures must be finite"
        );
        assert!(
            cover.iter().flatten().all(|c| (0.0..=1.0).contains(c)),
            "ice cover must be within 0–1"
        );
        assert!(
            thickness > 0.0 && thickness.is_finite(),
            "the ice needs a thickness"
        );
        Self {
            cells,
            slices,
            temperature: temperature.concat(),
            cover: cover.concat(),
            thickness,
        }
    }

    /// Number of cells.
    pub fn cells(&self) -> usize {
        self.cells
    }

    /// Number of slices of the year.
    pub fn slices(&self) -> usize {
        self.slices
    }

    /// Thickness of the ice (m).
    pub fn thickness(&self) -> f64 {
        self.thickness
    }

    /// Every slice's temperatures, one after the other (K).
    pub fn temperatures(&self) -> &[f64] {
        &self.temperature
    }

    /// Every slice's ice cover, one after the other.
    pub fn covers(&self) -> &[f64] {
        &self.cover
    }

    /// The two slices whose centres bracket `phase` (the share of the year
    /// gone, wrapped into 0–1), and the weight of the second.
    pub fn bracket(&self, phase: f64) -> (usize, usize, f64) {
        let n = self.slices as f64;
        let x = phase.rem_euclid(1.0) * n - 0.5;
        let below = x.floor();
        let weight = x - below;
        let first = (below as i64).rem_euclid(self.slices as i64) as usize;
        (first, (first + 1) % self.slices, weight)
    }

    /// Each cell's sea temperature (K) and ice cover at `phase` of the year
    /// (0–1, wrapped), into `temperature` and `cover`.
    ///
    /// # Panics
    /// If either doesn't have one value per cell.
    pub fn at(&self, phase: f64, temperature: &mut [f64], cover: &mut [f64]) {
        assert_eq!(temperature.len(), self.cells);
        assert_eq!(cover.len(), self.cells);
        let (a, b, w) = self.bracket(phase);
        let n = self.cells;
        let blend = |values: &[f64], out: &mut [f64]| {
            let (from, to) = (&values[a * n..(a + 1) * n], &values[b * n..(b + 1) * n]);
            for ((o, x), y) in out.iter_mut().zip(from).zip(to) {
                *o = (1.0 - w) * x + w * y;
            }
        };
        blend(&self.temperature, temperature);
        blend(&self.cover, cover);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sea() -> PrescribedSea {
        // Four slices of two cells.
        let t = (0..4)
            .map(|s| vec![270.0 + s as f64, 300.0 - s as f64])
            .collect();
        let c = (0..4).map(|s| vec![0.25 * s as f64, 0.0]).collect();
        PrescribedSea::new(t, c, 1.5)
    }

    #[test]
    fn values_are_the_slices_at_their_centres_and_linear_between() {
        let sea = sea();
        let (mut t, mut c) = (vec![0.0; 2], vec![0.0; 2]);
        sea.at(0.125, &mut t, &mut c);
        assert_eq!(t, [270.0, 300.0]);
        assert_eq!(c, [0.0, 0.0]);
        sea.at(0.375 + 0.125, &mut t, &mut c);
        assert_eq!(t, [271.5, 298.5]);
        assert_eq!(c, [0.375, 0.0]);
        sea.at(0.875, &mut t, &mut c);
        assert_eq!(t, [273.0, 297.0]);
    }

    #[test]
    fn the_year_wraps() {
        let sea = sea();
        let (mut t, mut c) = (vec![0.0; 2], vec![0.0; 2]);
        // Midway between the last slice's centre and the first's.
        sea.at(0.0, &mut t, &mut c);
        assert_eq!(t, [271.5, 298.5]);
        assert_eq!(c, [0.375, 0.0]);
        let (mut t2, mut c2) = (vec![0.0; 2], vec![0.0; 2]);
        sea.at(1.0, &mut t2, &mut c2);
        assert_eq!((t2, c2), (t.clone(), c.clone()));
        sea.at(-1.0, &mut t, &mut c);
        assert_eq!(t, [271.5, 298.5]);
        let (a, b, w) = sea.bracket(0.99);
        assert_eq!((a, b), (3, 0));
        assert!((w - 0.46).abs() < 1e-12, "{w}");
    }

    #[test]
    #[should_panic(expected = "ice cover must be within 0–1")]
    fn cover_outside_0_to_1_is_refused() {
        PrescribedSea::new(vec![vec![280.0]], vec![vec![1.5]], 1.5);
    }
}
