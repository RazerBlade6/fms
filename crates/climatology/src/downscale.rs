//! Fields of the climate grid on the terrain grid.
//!
//! Every operator reads the stencils of a [`TwoLevelMap`]: each terrain cell
//! has a parent climate cell (the one containing its centre) and three climate
//! cells around it with barycentric weights. Sums over a stencil run in its
//! order, as in [`TwoLevelMap::prolong`].
//!
//! - [`temperature`]: each terrain cell takes the barycentric mean of its three
//!   climate cells' values, each moved from its own height to the terrain
//!   cell's height along its own lapse rate. With every lapse rate 0 it is
//!   [`TwoLevelMap::prolong`] bit for bit, and a field linear in height is
//!   recovered exactly.
//! - [`spread`]: a field with no height correction, in one of three forms
//!   ([`Spread`]):
//!   - [`Spread::Parent`]: each terrain cell takes its parent's value. Each
//!     climate cell's area-weighted mean over its children is its value, so
//!     the global total is conserved; the result is constant within a climate
//!     cell.
//!   - [`Spread::Interpolated`]: barycentric interpolation. Smooth and within
//!     the range of the stencil's values; conserves neither the climate cells'
//!     means nor the global total.
//!   - [`Spread::Conserving`], for fields that are never negative (rain):
//!     interpolation, then one factor per climate cell on its children so that
//!     their area-weighted mean is the climate cell's value. Conserves each
//!     climate cell's mean and so the global total, and keeps a non-negative
//!     field non-negative. Where the climate cell's value is negative, or its
//!     interpolated children's mean is not positive, every child takes the
//!     parent's value instead.
//! - [`land_tile`]: a quantity the model holds per unit area of the whole
//!   climate cell, read per unit area of land: the barycentric mean of the
//!   quantity over the barycentric mean of the land fraction. Where that land
//!   fraction is not positive, the parent's quantity over its land fraction;
//!   where the parent has no land either, 0.
//!
//! A climate cell's mean is over its children, weighted by their areas, so the
//! global total that [`Spread::Parent`] and [`Spread::Conserving`] conserve
//! counts each climate cell with its children's area, not its own.
//!
//! Every operator works per terrain cell, so results do not depend on the
//! thread count.

use fms_grid::{CellId, TwoLevelMap};
use rayon::prelude::*;

/// Temperature (or any field with a lapse rate) on the terrain grid.
///
/// `fine[f] = Σ_k w_k · (coarse[c_k] + lapse_rate[c_k] · (coarse_height[c_k] −
/// fine_height[f]))` over the stencil of terrain cell `f`. `lapse_rate` is in
/// K m⁻¹, positive where it is colder higher up; `coarse_height` is the height
/// each climate cell's value belongs to and `fine_height` each terrain cell's
/// own height, both in metres.
///
/// # Panics
/// If a slice's length does not match its grid.
pub fn temperature(
    map: &TwoLevelMap,
    coarse: &[f64],
    lapse_rate: &[f64],
    coarse_height: &[f64],
    fine_height: &[f64],
    fine: &mut [f64],
) {
    assert_eq!(coarse.len(), map.n_coarse());
    assert_eq!(lapse_rate.len(), map.n_coarse());
    assert_eq!(coarse_height.len(), map.n_coarse());
    assert_eq!(fine_height.len(), map.n_fine());
    assert_eq!(fine.len(), map.n_fine());
    fine.par_iter_mut()
        .zip(fine_height)
        .enumerate()
        .for_each(|(f, (out, &h))| {
            let (cells, w) = map.interpolation(f as CellId);
            let moved = |k: usize| {
                let c = cells[k] as usize;
                coarse[c] + lapse_rate[c] * (coarse_height[c] - h)
            };
            *out = w[0] * moved(0) + w[1] * moved(1) + w[2] * moved(2);
        });
}

/// How a field with no height correction goes onto the terrain grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spread {
    /// Each terrain cell takes its parent's value.
    Parent,
    /// Barycentric interpolation ([`TwoLevelMap::prolong`]).
    Interpolated,
    /// Interpolation scaled per climate cell to keep its area-weighted mean,
    /// for fields that are never negative.
    Conserving,
}

/// A field with no height correction on the terrain grid, spread as `how`
/// says.
///
/// # Panics
/// If a slice's length does not match its grid.
pub fn spread(map: &TwoLevelMap, how: Spread, coarse: &[f64], fine: &mut [f64]) {
    assert_eq!(coarse.len(), map.n_coarse());
    assert_eq!(fine.len(), map.n_fine());
    match how {
        Spread::Parent => {
            fine.par_iter_mut()
                .zip(map.parents())
                .for_each(|(out, &p)| *out = coarse[p as usize]);
        }
        Spread::Interpolated => map.prolong(coarse, fine),
        Spread::Conserving => {
            map.prolong(coarse, fine);
            let mut mean = vec![0.0; map.n_coarse()];
            map.restrict_mean(fine, &mut mean);
            // `Some(factor)` scales a climate cell's children; `None` gives
            // them the climate cell's value.
            let factor: Vec<Option<f64>> = coarse
                .par_iter()
                .zip(&mean)
                .map(|(&value, &m)| (value >= 0.0 && m > 0.0).then(|| value / m))
                .collect();
            fine.par_iter_mut()
                .zip(map.parents())
                .for_each(|(out, &p)| {
                    let p = p as usize;
                    *out = match factor[p] {
                        Some(s) => *out * s,
                        None => coarse[p],
                    };
                });
        }
    }
}

/// A quantity of the land tile (soil water, snow) that the model holds per
/// unit area of the whole climate cell, on the terrain grid per unit area of
/// land.
///
/// `fine[f] = (Σ_k w_k · coarse[c_k]) / (Σ_k w_k · land_fraction[c_k])` over
/// the stencil of terrain cell `f`. Where that denominator is not positive,
/// the parent's `coarse / land_fraction`; where the parent's land fraction is
/// not positive either, 0. The caller masks the sea.
///
/// It is meant for land terrain cells, where the denominator is at least about
/// a third of the parent's land fraction (the parent is one of the three
/// stencil cells, with a weight of at least about a third). On sea cells whose
/// stencil holds almost no land the value can jump between neighbours, and the
/// caller masks them.
///
/// # Panics
/// If a slice's length does not match its grid.
pub fn land_tile(map: &TwoLevelMap, coarse: &[f64], land_fraction: &[f64], fine: &mut [f64]) {
    assert_eq!(coarse.len(), map.n_coarse());
    assert_eq!(land_fraction.len(), map.n_coarse());
    assert_eq!(fine.len(), map.n_fine());
    fine.par_iter_mut()
        .zip(map.parents())
        .enumerate()
        .for_each(|(f, (out, &p))| {
            let (cells, w) = map.interpolation(f as CellId);
            let [a, b, c] = cells.map(|c| c as usize);
            let quantity = w[0] * coarse[a] + w[1] * coarse[b] + w[2] * coarse[c];
            let land = w[0] * land_fraction[a] + w[1] * land_fraction[b] + w[2] * land_fraction[c];
            let p = p as usize;
            *out = if land > 0.0 {
                quantity / land
            } else if land_fraction[p] > 0.0 {
                coarse[p] / land_fraction[p]
            } else {
                0.0
            };
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_grid::{CellLocator, LloydOptions, MeshGeometry, SphereMesh};
    use std::sync::OnceLock;

    /// The small world: climate frequency 8, terrain frequency 20.
    struct World {
        coarse: SphereMesh,
        fine: SphereMesh,
        fine_areas: Vec<f64>,
        map: TwoLevelMap,
    }

    fn world() -> &'static World {
        static WORLD: OnceLock<World> = OnceLock::new();
        WORLD.get_or_init(|| {
            let (coarse, _) = SphereMesh::centroidal(8, LloydOptions::default());
            let (fine, _) = SphereMesh::centroidal(20, LloydOptions::default());
            let fine_areas = MeshGeometry::new(&fine).cell_areas;
            let map = TwoLevelMap::new(&coarse, &fine, &fine_areas);
            World {
                coarse,
                fine,
                fine_areas,
                map,
            }
        })
    }

    /// Deterministic pseudo-random numbers in [0, 1).
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn random(n: usize, seed: u64, scale: f64) -> Vec<f64> {
        let mut rng = Rng(seed);
        (0..n).map(|_| scale * rng.next()).collect()
    }

    fn of_centres(mesh: &SphereMesh, mut g: impl FnMut(f64, f64, f64) -> f64) -> Vec<f64> {
        mesh.cell_centers()
            .iter()
            .map(|p| g(p.x, p.y, p.z))
            .collect()
    }

    fn down(how: Spread, coarse: &[f64]) -> Vec<f64> {
        let w = world();
        let mut fine = vec![0.0; w.map.n_fine()];
        spread(&w.map, how, coarse, &mut fine);
        fine
    }

    fn down_temperature(coarse: &[f64], rate: &[f64], ch: &[f64], fh: &[f64]) -> Vec<f64> {
        let w = world();
        let mut fine = vec![0.0; w.map.n_fine()];
        temperature(&w.map, coarse, rate, ch, fh, &mut fine);
        fine
    }

    fn down_land(coarse: &[f64], land: &[f64]) -> Vec<f64> {
        let w = world();
        let mut fine = vec![0.0; w.map.n_fine()];
        land_tile(&w.map, coarse, land, &mut fine);
        fine
    }

    fn restrict(fine: &[f64]) -> Vec<f64> {
        let w = world();
        let mut coarse = vec![0.0; w.map.n_coarse()];
        w.map.restrict_mean(fine, &mut coarse);
        coarse
    }

    /// Each climate cell's area: the sum of its children's areas.
    fn coarse_areas() -> Vec<f64> {
        let w = world();
        (0..w.map.n_coarse())
            .map(|c| {
                w.map
                    .children(c as CellId)
                    .iter()
                    .map(|&f| w.fine_areas[f as usize])
                    .sum()
            })
            .collect()
    }

    fn total(values: &[f64], areas: &[f64]) -> f64 {
        values.iter().zip(areas).map(|(v, a)| v * a).sum()
    }

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * a.abs().max(b.abs()).max(f64::MIN_POSITIVE)
    }

    fn rough_heights(mesh: &SphereMesh, seed: u64) -> Vec<f64> {
        let mut rng = Rng(seed);
        of_centres(mesh, |x, y, z| {
            3000.0 * (fms_math::sin(4.0 * x + 1.0) * fms_math::cos(3.0 * y - z)).max(0.0)
                + 800.0 * rng.next()
                - 200.0
        })
    }

    fn bits(values: &[f64]) -> Vec<u64> {
        values.iter().map(|v| v.to_bits()).collect()
    }

    // 1.
    #[test]
    fn a_uniform_field_stays_uniform() {
        let w = world();
        let nc = w.map.n_coarse();
        let x = 287.5;
        let uniform = vec![x; nc];
        for how in [Spread::Parent, Spread::Interpolated, Spread::Conserving] {
            for v in down(how, &uniform) {
                assert!(close(v, x, 1e-12), "{how:?}: {v}");
            }
        }
        // Any heights when every rate is 0.
        let ch = rough_heights(&w.coarse, 1);
        let fh = rough_heights(&w.fine, 2);
        for v in down_temperature(&uniform, &vec![0.0; nc], &ch, &fh) {
            assert!(close(v, x, 1e-12), "{v}");
        }
        // Any one rate when the terrain heights are the interpolated climate
        // heights.
        let mut fh = vec![0.0; w.map.n_fine()];
        w.map.prolong(&ch, &mut fh);
        for rate in [-0.01, 0.0045, 0.0065, 0.0098] {
            for v in down_temperature(&uniform, &vec![rate; nc], &ch, &fh) {
                assert!((v - x).abs() < 1e-9, "rate {rate}: {v}");
            }
        }
    }

    // 2.
    #[test]
    fn with_no_lapse_rate_temperature_is_interpolation_bit_for_bit() {
        let w = world();
        let nc = w.map.n_coarse();
        let t = random(nc, 7, 60.0)
            .into_iter()
            .map(|v| v + 230.0)
            .collect::<Vec<_>>();
        let ch = rough_heights(&w.coarse, 3);
        let fh = rough_heights(&w.fine, 4);
        let a = down_temperature(&t, &vec![0.0; nc], &ch, &fh);
        let b = down(Spread::Interpolated, &t);
        let mut c = vec![0.0; w.map.n_fine()];
        w.map.prolong(&t, &mut c);
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(bits(&a), bits(&c));
    }

    // 3.
    #[test]
    fn a_field_linear_in_height_is_recovered() {
        let w = world();
        let nc = w.map.n_coarse();
        let (t0, gamma) = (295.0, 0.0065);
        let ch = rough_heights(&w.coarse, 5);
        let fh = rough_heights(&w.fine, 6);
        let t: Vec<f64> = ch.iter().map(|h| t0 - gamma * h).collect();
        let fine = down_temperature(&t, &vec![gamma; nc], &ch, &fh);
        let worst = fine
            .iter()
            .zip(&fh)
            .map(|(v, h)| (v - (t0 - gamma * h)).abs())
            .fold(0.0, f64::max);
        assert!(worst < 1e-9, "{worst:e} K");
    }

    // 4.
    #[test]
    fn rates_that_differ_within_a_stencil_follow_the_formula() {
        let w = world();
        let nc = w.map.n_coarse();
        let t: Vec<f64> = random(nc, 11, 40.0).iter().map(|v| v + 250.0).collect();
        let rate: Vec<f64> = random(nc, 12, 0.008).iter().map(|v| v + 0.002).collect();
        let ch = rough_heights(&w.coarse, 13);
        let fh = rough_heights(&w.fine, 14);
        let fine = down_temperature(&t, &rate, &ch, &fh);
        let mut checked = 0;
        for f in (0..w.map.n_fine()).step_by(397) {
            let (cells, wt) = w.map.interpolation(f as CellId);
            let rates = cells.map(|c| rate[c as usize]);
            assert!(rates[0] != rates[1] && rates[1] != rates[2] && rates[0] != rates[2]);
            let mut expected = 0.0;
            for k in 0..3 {
                let c = cells[k] as usize;
                expected += wt[k] * (t[c] + rate[c] * (ch[c] - fh[f]));
            }
            assert!(
                (fine[f] - expected).abs() < 1e-9,
                "{f}: {} {expected}",
                fine[f]
            );
            checked += 1;
        }
        assert!(checked >= 10);
    }

    // 5.
    #[test]
    fn parent_gives_each_terrain_cell_its_parents_value() {
        let w = world();
        let coarse = random(w.map.n_coarse(), 17, 5.0);
        let fine = down(Spread::Parent, &coarse);
        for (v, &p) in fine.iter().zip(w.map.parents()) {
            assert_eq!(v.to_bits(), coarse[p as usize].to_bits());
        }
    }

    // 6.
    #[test]
    fn a_uniform_amount_per_land_area_is_recovered() {
        let w = world();
        let nc = w.map.n_coarse();
        let v = 0.137;
        let mut rng = Rng(19);
        let land: Vec<f64> = (0..nc)
            .map(|_| {
                let r = rng.next();
                if r < 0.3 { 0.0 } else { (r - 0.3) / 0.7 }
            })
            .collect();
        assert!(land.contains(&0.0) && land.iter().any(|&l| l > 0.5));
        let coarse: Vec<f64> = land.iter().map(|l| v * l).collect();
        let fine = down_land(&coarse, &land);
        let (mut with_land, mut without) = (0, 0);
        for (f, &p) in w.map.parents().iter().enumerate() {
            let (cells, wt) = w.map.interpolation(f as CellId);
            let stencil_land: f64 = (0..3).map(|k| wt[k] * land[cells[k] as usize]).sum();
            if stencil_land > 0.0 || land[p as usize] > 0.0 {
                assert!(close(fine[f], v, 1e-12), "{f}: {}", fine[f]);
                with_land += 1;
            } else {
                assert_eq!(fine[f], 0.0);
                without += 1;
            }
        }
        assert!(with_land > 0 && without > 0, "{with_land} {without}");
    }

    fn non_negative_fields() -> Vec<Vec<f64>> {
        let w = world();
        let nc = w.map.n_coarse();
        let mut one_cell = vec![0.0; nc];
        one_cell[nc / 3] = 2.5e-5;
        let mut sparse = random(nc, 23, 1e-4);
        for (i, v) in sparse.iter_mut().enumerate() {
            if i % 3 != 0 {
                *v = 0.0;
            }
        }
        vec![
            random(nc, 21, 1e-4),
            random(nc, 22, 3.0).iter().map(|v| v * v * v).collect(),
            sparse,
            one_cell,
            vec![0.0; nc],
        ]
    }

    // 7.
    #[test]
    fn conserving_and_parent_keep_every_climate_cells_mean() {
        let w = world();
        let areas = coarse_areas();
        for how in [Spread::Conserving, Spread::Parent] {
            for coarse in non_negative_fields() {
                let fine = down(how, &coarse);
                let back = restrict(&fine);
                for (c, (&a, &b)) in coarse.iter().zip(&back).enumerate() {
                    if a == 0.0 {
                        assert_eq!(b, 0.0, "{how:?} {c}");
                        for &f in w.map.children(c as CellId) {
                            assert_eq!(fine[f as usize], 0.0, "{how:?} {c}");
                        }
                    } else {
                        assert!(close(a, b, 1e-12), "{how:?} {c}: {a} {b}");
                    }
                }
                assert!(fine.iter().all(|&v| v >= 0.0), "{how:?}");
                let (tc, tf) = (total(&coarse, &areas), total(&fine, &w.fine_areas));
                if tc == 0.0 {
                    assert_eq!(tf, 0.0);
                } else {
                    assert!(close(tc, tf, 1e-12), "{how:?}: {tc} {tf}");
                }
            }
        }
    }

    // 8.
    #[test]
    fn interpolation_stays_in_range_and_the_totals_errors_are_printed() {
        let w = world();
        let areas = coarse_areas();
        for coarse in non_negative_fields() {
            let fine = down(Spread::Interpolated, &coarse);
            let lo = coarse.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = coarse.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let slack = 1e-12 * hi.abs().max(lo.abs());
            assert!(fine.iter().all(|&v| v >= lo - slack && v <= hi + slack));
        }
        let one_cell = &non_negative_fields()[3];
        let tc = total(one_cell, &areas);
        for how in [Spread::Interpolated, Spread::Conserving] {
            let tf = total(&down(how, one_cell), &w.fine_areas);
            eprintln!(
                "one-cell field, {how:?}: global total's relative error {:.3e}",
                tf / tc - 1.0
            );
        }
    }

    // 9.
    #[test]
    fn every_finite_input_gives_a_finite_result() {
        let w = world();
        let nc = w.map.n_coarse();
        let signed: Vec<f64> = random(nc, 31, 2.0).iter().map(|v| v - 1.0).collect();
        assert!(signed.iter().any(|&v| v < 0.0));
        for how in [Spread::Parent, Spread::Interpolated, Spread::Conserving] {
            assert!(down(how, &signed).iter().all(|v| v.is_finite()), "{how:?}");
        }
        // Negative climate cells fall back to their own value.
        let fine = down(Spread::Conserving, &signed);
        let back = restrict(&fine);
        for (c, (&a, &b)) in signed.iter().zip(&back).enumerate() {
            assert!((a - b).abs() < 1e-12, "{c}: {a} {b}");
        }
        let ch = rough_heights(&w.coarse, 32);
        let fh = rough_heights(&w.fine, 33);
        let rate = random(nc, 34, 0.02);
        let t = down_temperature(&signed, &rate, &ch, &fh);
        assert!(t.iter().all(|v| v.is_finite()));
        let zero_land = down_land(&signed, &vec![0.0; nc]);
        assert!(zero_land.iter().all(|&v| v == 0.0));
        let some_land = random(nc, 35, 1.0);
        assert!(down_land(&signed, &some_land).iter().all(|v| v.is_finite()));
    }

    /// The cell of `mesh` containing each cell centre mirrored by z → −z.
    fn mirror(mesh: &SphereMesh) -> Vec<usize> {
        let locator = CellLocator::new(mesh);
        let perm: Vec<usize> = mesh
            .cell_centers()
            .iter()
            .map(|&p| {
                let mut q = p;
                q.z = -q.z;
                locator.locate(mesh, q) as usize
            })
            .collect();
        let mut seen = vec![false; perm.len()];
        for &i in &perm {
            assert!(!seen[i], "the mirror is not a permutation");
            seen[i] = true;
        }
        perm
    }

    fn permute(values: &[f64], perm: &[usize]) -> Vec<f64> {
        perm.iter().map(|&i| values[i]).collect()
    }

    fn largest_difference(a: &[f64], b: &[f64]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs())
            .fold(0.0, f64::max)
    }

    // 10.
    #[test]
    fn swapping_the_hemispheres_mirrors_the_result() {
        // Downscaling the mirrored inputs gives the mirror of the result. The
        // meshes repeat under z → −z to about 1e-12 rad, not exactly, so the
        // stencils' weights differ slightly. Measured largest differences, with
        // tolerances about ten times them: temperature 2.0e-12 K on a 60 K
        // range (2e-11); Conserving 1.3e-17 on values up to 1e-4
        // (1.5e-16); land_tile 5.3e-13 on values up to 0.2 (5e-12). The cells
        // tested are 95% and 68% of the terrain cells.
        //
        // `TwoLevelMap` breaks a terrain centre's tie between climate centres
        // by a rule that commutes with the mirror, except for a centre on the
        // equator tied between a climate cell and that cell's own mirror
        // image (16 here), so those parents do not mirror. For Conserving,
        // cells whose climate parent, or whose mirror's climate parent, has
        // such a tie-moved child are left out. For land_tile,
        // cells whose stencil holds almost no land (1e-6 or less, here or in
        // the mirror) are left out: there the value jumps with the stencil.
        let w = world();
        let (mc, mf) = (mirror(&w.coarse), mirror(&w.fine));
        let t = of_centres(&w.coarse, |x, y, z| {
            280.0 - 40.0 * z * z + 5.0 * fms_math::sin(2.0 * x + y)
        });
        let rate = of_centres(&w.coarse, |x, _, z| 0.005 + 0.002 * z * z + 0.001 * x);
        let smooth_height = |x: f64, y: f64, z: f64| {
            1500.0 + 1200.0 * fms_math::sin(3.0 * x) * fms_math::cos(2.0 * y) + 400.0 * z * z
        };
        let ch = of_centres(&w.coarse, smooth_height);
        let fh = of_centres(&w.fine, |x, y, z| {
            smooth_height(x, y, z) + 300.0 * fms_math::sin(9.0 * y + 2.0 * z)
        });
        let rain = of_centres(&w.coarse, |x, y, z| {
            let s = 1.0 + fms_math::cos(3.0 * z + x - 0.5 * y);
            1e-4 * s * s / 4.0
        });
        let land = of_centres(&w.coarse, |x, y, _| {
            (0.5 + 0.8 * fms_math::sin(2.0 * x - y)).clamp(0.0, 1.0)
        });
        let snow: Vec<f64> = land.iter().zip(&rain).map(|(l, r)| l * 2e3 * r).collect();
        let n = w.map.n_fine();
        let parents = w.map.parents();
        let differences = |mirrored: &[f64], direct: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|g| (mirrored[g] - direct[mf[g]]).abs())
                .collect()
        };
        let largest = |d: &[f64], keep: &dyn Fn(usize) -> bool| {
            (0..n)
                .filter(|&g| keep(g))
                .fold(0.0, |m: f64, g| m.max(d[g]))
        };

        let direct = down_temperature(&t, &rate, &ch, &fh);
        let mirrored = down_temperature(
            &permute(&t, &mc),
            &permute(&rate, &mc),
            &permute(&ch, &mc),
            &permute(&fh, &mf),
        );
        let dt = largest_difference(&mirrored, &permute(&direct, &mf));

        // Climate cells with a tie-moved child: a terrain cell whose parent is
        // not the mirror of its mirrored cell's parent.
        let mut tied = vec![false; w.map.n_coarse()];
        let mut moved = 0;
        for g in 0..n {
            if mc[parents[g] as usize] != parents[mf[g]] as usize {
                tied[parents[g] as usize] = true;
                moved += 1;
            }
        }
        let untied = |g: usize| !tied[parents[g] as usize] && !tied[parents[mf[g]] as usize];
        let d = differences(
            &down(Spread::Conserving, &permute(&rain, &mc)),
            &down(Spread::Conserving, &rain),
        );
        let (dr_all, dr) = (largest(&d, &|_| true), largest(&d, &untied));
        let share_r = (0..n).filter(|&g| untied(g)).count() as f64 / n as f64;

        let stencil_land = |g: usize, land: &[f64]| -> f64 {
            let (cells, wt) = w.map.interpolation(g as CellId);
            (0..3).map(|k| wt[k] * land[cells[k] as usize]).sum()
        };
        let mirrored_land = permute(&land, &mc);
        let landed =
            |g: usize| stencil_land(g, &mirrored_land) > 1e-6 && stencil_land(mf[g], &land) > 1e-6;
        let d = differences(
            &down_land(&permute(&snow, &mc), &mirrored_land),
            &down_land(&snow, &land),
        );
        let (dl_all, dl) = (largest(&d, &|_| true), largest(&d, &landed));
        let share_l = (0..n).filter(|&g| landed(g)).count() as f64 / n as f64;

        eprintln!(
            "mirror: temperature {dt:.3e} K; Conserving {dr:.3e} on {:.1}% of cells \
             ({dr_all:.3e} on all); land_tile {dl:.3e} on {:.1}% ({dl_all:.3e} on all); \
             tie-moved children {moved} of {n}",
            100.0 * share_r,
            100.0 * share_l
        );
        assert!(dt < 2e-11, "{dt:e}");
        assert!(dr < 1.5e-16, "{dr:e}");
        assert!(dl < 5e-12, "{dl:e}");
        assert!(share_r > 0.9 && share_l > 0.5, "{share_r} {share_l}");
    }

    // 11.
    #[test]
    fn results_do_not_depend_on_the_thread_count() {
        let w = world();
        let nc = w.map.n_coarse();
        let t: Vec<f64> = random(nc, 41, 60.0).iter().map(|v| v + 230.0).collect();
        let rate = random(nc, 42, 0.01);
        let ch = rough_heights(&w.coarse, 43);
        let fh = rough_heights(&w.fine, 44);
        let rain = random(nc, 45, 1e-4);
        let land = random(nc, 46, 1.0);
        let run = || {
            let mut out = vec![down_temperature(&t, &rate, &ch, &fh)];
            for how in [Spread::Parent, Spread::Interpolated, Spread::Conserving] {
                out.push(down(how, &rain));
            }
            out.push(down_land(&rain, &land));
            out.into_iter().map(|v| bits(&v)).collect::<Vec<_>>()
        };
        let pool = |n| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap()
        };
        assert_eq!(pool(1).install(run), pool(4).install(run));
    }

    fn hash(values: &[f64]) -> u64 {
        values.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, v| {
            (h ^ v.to_bits()).wrapping_mul(0x0100_0000_01b3)
        })
    }

    // 12.
    #[test]
    fn the_pinned_results_are_unchanged() {
        // Taken when the operator was built (M3 step 1.1); the conserving
        // spread's re-taken when `TwoLevelMap` began to break parent ties by
        // position (M3, 2026-12-03).
        let w = world();
        let t = of_centres(&w.coarse, |x, y, z| {
            288.0 - 45.0 * z * z + 4.0 * fms_math::sin(3.0 * x - y)
        });
        let rate = of_centres(&w.coarse, |x, y, _| {
            0.0055 + 0.0015 * fms_math::cos(x + 2.0 * y)
        });
        let ch = of_centres(&w.coarse, |x, y, z| {
            (2500.0 * fms_math::sin(2.0 * x + z) * fms_math::cos(3.0 * y)).max(0.0)
        });
        let fh = of_centres(&w.fine, |x, y, z| {
            (2500.0 * fms_math::sin(2.0 * x + z) * fms_math::cos(3.0 * y)
                + 600.0 * fms_math::sin(11.0 * y - 7.0 * z))
            .max(0.0)
        });
        let rain = of_centres(&w.coarse, |x, y, z| {
            let s = fms_math::exp(-8.0 * z * z) + 0.3 * fms_math::sin(5.0 * x + y).max(0.0);
            3e-5 * s
        });
        let ht = hash(&down_temperature(&t, &rate, &ch, &fh));
        let hr = hash(&down(Spread::Conserving, &rain));
        assert_eq!(ht, 0x6642_4e54_1f98_3cab);
        assert_eq!(hr, 0xa0bc_bbaf_1448_853f);
    }
}
