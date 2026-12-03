//! Resampling a raster onto a mesh: the area-weighted mean of the pixels in
//! each cell, or their lowest ([`resample_low`]).
//!
//! A pixel belongs to the cell whose centre is nearest its own centre, which is
//! exactly the Voronoi cell containing it. Each cell tests only the pixels in
//! the bounding box of a cap around it, against its own neighbours, so every
//! pixel is counted in exactly one cell (ties go to the lower cell index) and
//! the work runs in parallel with a fixed summation order per cell.
//!
//! When the raster is coarser than the mesh some cells contain no pixel centre;
//! those take a bilinear sample at their centre instead.
//!
//! A turned terrain ([`Turn`]) is resampled the same way with the mesh taken
//! into the terrain's frame ([`resample_turned`]): each cell's centre and
//! vertices are multiplied by `Rᵀ`, and the pixels are assigned to the
//! turned cells. The raster itself is never re-gridded or interpolated, so
//! every pixel still belongs to exactly one cell.

use std::f64::consts::FRAC_PI_2;

use fms_grid::coords::to_lat_lon;
use fms_grid::spherical::arc_length;
use fms_grid::{CellId, SphereMesh};
use glam::DVec3;
use rayon::prelude::*;

use crate::raster::Raster;
use crate::turn::Turn;

/// The area-weighted mean of `raster` over each cell of `mesh`.
pub fn resample(raster: &Raster, mesh: &SphereMesh) -> Vec<f64> {
    resample_at(raster, mesh, mesh.cell_centers(), mesh.vertices())
}

/// The area-weighted mean of `raster`, a terrain turned by `turn`, over each
/// cell of `mesh`: the mean over the pixels inside the cell taken into the
/// terrain's frame (its centre and vertices multiplied by `Rᵀ`), or, where
/// no pixel centre falls inside it, the bilinear sample at its turned
/// centre.
pub fn resample_turned(raster: &Raster, mesh: &SphereMesh, turn: &Turn) -> Vec<f64> {
    let (centers, vertices) = turn.terrain_mesh_points(mesh);
    resample_at(raster, mesh, &centers, &vertices)
}

/// [`resample`] with `mesh`'s topology on the points `centers` (one per
/// cell) and `vertices` (one per vertex).
fn resample_at(
    raster: &Raster,
    mesh: &SphereMesh,
    centers: &[DVec3],
    vertices: &[DVec3],
) -> Vec<f64> {
    cell_sums(raster, mesh, centers, vertices)
        .into_iter()
        .zip(centers)
        .map(|((sum, weight), &p)| {
            if weight > 0.0 {
                sum / weight
            } else {
                raster.sample(p)
            }
        })
        .collect()
}

/// The lowest pixel of `raster` in each cell of `mesh`, with the same
/// assignment of pixels to cells as [`resample`]; a cell that contains no
/// pixel centre takes the bilinear sample at its centre, as the mean does.
/// Read with [`Reduce::Min`](crate::Reduce::Min), the raster's pixels are
/// the lowest of their blocks, so this is the lowest of the heightmap's own
/// pixels in the cell.
pub fn resample_low(raster: &Raster, mesh: &SphereMesh) -> Vec<f64> {
    resample_low_at(raster, mesh, mesh.cell_centers(), mesh.vertices())
}

/// [`resample_low`] of `raster`, a terrain turned by `turn`, with the
/// cells taken into the terrain's frame as [`resample_turned`] takes them.
pub fn resample_low_turned(raster: &Raster, mesh: &SphereMesh, turn: &Turn) -> Vec<f64> {
    let (centers, vertices) = turn.terrain_mesh_points(mesh);
    resample_low_at(raster, mesh, &centers, &vertices)
}

/// [`resample_low`] with `mesh`'s topology on the points `centers` and
/// `vertices`.
fn resample_low_at(
    raster: &Raster,
    mesh: &SphereMesh,
    centers: &[DVec3],
    vertices: &[DVec3],
) -> Vec<f64> {
    cell_fold(
        raster,
        mesh,
        centers,
        vertices,
        || (f64::INFINITY, false),
        |(low, any), _, z| {
            *low = low.min(z);
            *any = true;
        },
    )
    .into_iter()
    .zip(centers)
    .map(|((low, any), &p)| if any { low } else { raster.sample(p) })
    .collect()
}

/// Per cell: `Σ w·z` and `Σ w` over the pixels it contains, with `w` the
/// pixel's area divided by the column spacing. The cells are `mesh`'s
/// (its neighbours and its cells' vertex lists) on the points `centers`
/// and `vertices`: the mesh's own, or the mesh turned into a terrain's
/// frame.
pub(crate) fn cell_sums(
    raster: &Raster,
    mesh: &SphereMesh,
    centers: &[DVec3],
    vertices: &[DVec3],
) -> Vec<(f64, f64)> {
    cell_fold(
        raster,
        mesh,
        centers,
        vertices,
        || (0.0, 0.0),
        |(sum, weight), w, z| {
            *sum += w * z;
            *weight += w;
        },
    )
}

/// Per cell, `add(&mut state, w, z)` over the pixels it contains, from
/// `start()`, in a fixed order: `w` is the pixel's area divided by the
/// column spacing and `z` its value. The cells as in [`cell_sums`].
fn cell_fold<T: Send>(
    raster: &Raster,
    mesh: &SphereMesh,
    centers: &[DVec3],
    vertices: &[DVec3],
    start: impl Fn() -> T + Sync,
    add: impl Fn(&mut T, f64, f64) + Sync,
) -> Vec<T> {
    assert_eq!(centers.len(), mesh.n_cells(), "one centre per cell");
    assert_eq!(
        vertices.len(),
        mesh.vertices().len(),
        "one point per vertex"
    );
    let rows: Vec<(f64, f64, f64)> = (0..raster.height())
        .map(|r| {
            let (sin, cos) = fms_math::sin_cos(raster.lat(r));
            (sin, cos, raster.row_weight(r))
        })
        .collect();
    let cols: Vec<(f64, f64)> = (0..raster.width())
        .map(|c| fms_math::sin_cos(raster.lon(c)))
        .collect();

    (0..mesh.n_cells() as CellId)
        .into_par_iter()
        .map(|cell| {
            let center = centers[cell as usize];
            let neighbors: Vec<(CellId, DVec3)> = mesh
                .cell_neighbors(cell)
                .iter()
                .map(|&n| (n, centers[n as usize]))
                .collect();
            // The cell lies inside the cap through its farthest vertex.
            let radius = mesh
                .cell_vertices(cell)
                .iter()
                .map(|&v| arc_length(center, vertices[v as usize]))
                .fold(0.0, f64::max)
                * (1.0 + 1e-9)
                + 1e-12;

            let mut state = start();
            for_each_pixel_in_cap(raster, center, radius, |row, col| {
                let (sin_lat, cos_lat, w) = rows[row];
                let (sin_lon, cos_lon) = cols[col];
                let p = DVec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat);
                let d = p.dot(center);
                let inside = neighbors.iter().all(|&(n, q)| {
                    let dn = p.dot(q);
                    d > dn || (d == dn && cell < n)
                });
                if inside {
                    add(&mut state, w, raster.get(row, col));
                }
            });
            state
        })
        .collect()
}

/// Call `f(row, col)` for every pixel whose centre is in the latitude/longitude
/// bounding box of the spherical cap of angular `radius` around `center`.
fn for_each_pixel_in_cap(
    raster: &Raster,
    center: DVec3,
    radius: f64,
    mut f: impl FnMut(usize, usize),
) {
    let (lat, lon) = to_lat_lon(center);
    // Rows count southward, so the cap's north edge gives the first row.
    let first = (raster.row_of(lat + radius).ceil() as i64).max(0);
    let last = (raster.row_of(lat - radius).floor() as i64).min(raster.height() as i64 - 1);
    if first > last {
        return; // The cap fits between two rows of pixel centres.
    }
    let (first, last) = (first as usize, last as usize);

    let width = raster.width();
    let covers_pole = lat + radius >= FRAC_PI_2 || lat - radius <= -FRAC_PI_2;
    let ratio = fms_math::sin(radius) / fms_math::cos(lat);
    let all_columns = covers_pole || ratio >= 1.0;
    let (col_start, n_cols) = if all_columns {
        (0, width)
    } else {
        let half = fms_math::asin(ratio);
        // Unwrapped column indices; `col_of` is periodic so work relative to it.
        let x_center = raster.col_of(lon);
        let span = half / raster.spacing();
        let lo = (x_center - span).ceil() as i64;
        let hi = (x_center + span).floor() as i64;
        let n = (hi - lo + 1).max(0) as usize;
        (lo, n.min(width))
    };

    for row in first..=last {
        for i in 0..n_cols {
            let col = (col_start + i as i64).rem_euclid(width as i64) as usize;
            f(row, col);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_grid::LloydOptions;
    use fms_grid::coords::from_lat_lon;

    #[test]
    fn every_pixel_is_counted_exactly_once() {
        let (mesh, _) = SphereMesh::centroidal(12, LloydOptions::default());
        for (w, h) in [(360, 180), (97, 41), (1440, 720)] {
            let raster = Raster::from_fn(w, h, |_, _| 1.0);
            let total: f64 = (0..h).map(|r| raster.row_weight(r) * w as f64).sum();
            let counted: f64 = cell_sums(&raster, &mesh, mesh.cell_centers(), mesh.vertices())
                .iter()
                .map(|s| s.1)
                .sum();
            assert!(
                ((counted - total) / total).abs() < 1e-12,
                "{w}×{h}: counted {counted}, total {total}"
            );
        }
    }

    #[test]
    fn pixel_weight_in_each_cell_matches_its_area() {
        let (mesh, _) = SphereMesh::centroidal(12, LloydOptions::default());
        let raster = Raster::from_fn(1440, 720, |_, _| 1.0);
        let areas = mesh.cell_areas();
        let dlon = raster.spacing();
        let worst = cell_sums(&raster, &mesh, mesh.cell_centers(), mesh.vertices())
            .iter()
            .zip(&areas)
            .map(|(&(_, w), &a)| (w * dlon / a - 1.0).abs())
            .fold(0.0, f64::max);
        // ~1000 pixels per cell; quantization error ~ perimeter / area.
        assert!(worst < 0.05, "worst relative area error {worst}");
    }

    // -----------------------------------------------------------------------
    // Turned terrains
    // -----------------------------------------------------------------------

    /// [`cell_sums`] of `raster` turned by `turn` (or not turned).
    fn sums(raster: &Raster, mesh: &SphereMesh, turn: Option<&Turn>) -> Vec<(f64, f64)> {
        match turn {
            None => cell_sums(raster, mesh, mesh.cell_centers(), mesh.vertices()),
            Some(t) => {
                let (centers, vertices) = t.terrain_mesh_points(mesh);
                cell_sums(raster, mesh, &centers, &vertices)
            }
        }
    }

    /// The pole that puts the raster's north pole at the centre of `cell`:
    /// the terrain's north pole goes to the world's (LAT, LON + 180°).
    fn pole_in_cell(mesh: &SphereMesh, cell: usize) -> (f64, f64) {
        let (lat, lon) = to_lat_lon(mesh.cell_centers()[cell]);
        (lat.to_degrees(), lon.to_degrees() - 180.0)
    }

    /// The turns the tests use: the turned Earth's, the half turn, a
    /// general one, and one that puts the raster's north pole in the
    /// middle of cell 100.
    fn turns(mesh: &SphereMesh) -> Vec<Turn> {
        let (lat, lon) = pole_in_cell(mesh, 100);
        let in_cell = Turn::new(lat, lon).unwrap().unwrap();
        let centre = in_cell.terrain_from_world(mesh.cell_centers()[100]);
        assert!((centre - DVec3::Z).length() < 1e-12, "{centre:?}");
        [(0.0, 0.0), (-90.0, 0.0), (37.0, -122.0)]
            .into_iter()
            .map(|(lat, lon)| Turn::new(lat, lon).unwrap().unwrap())
            .chain([in_cell])
            .collect()
    }

    /// Fixed pixel values in [−1000, 1000], hashed from their indices.
    fn hashed(w: usize, h: usize) -> Raster {
        let mut values = Vec::with_capacity(w * h);
        for i in 0..(w * h) as u64 {
            let mut x = i.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0x5eed;
            x ^= x >> 29;
            x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            x ^= x >> 32;
            values.push((x >> 11) as f32 / (1u64 << 53) as f32 * 2000.0 - 1000.0);
        }
        Raster::global(w, h, values).unwrap()
    }

    #[test]
    fn every_pixel_is_counted_exactly_once_in_a_turned_mesh() {
        let (mesh, _) = SphereMesh::centroidal(12, LloydOptions::default());
        for turn in turns(&mesh) {
            for (w, h) in [(360, 180), (97, 41), (720, 360)] {
                // Hashed values: a pixel counted twice, or not at all,
                // changes the weighted sum as well as the weight.
                let raster = hashed(w, h);
                let (mut total, mut total_z) = (0.0, 0.0);
                for r in 0..h {
                    for c in 0..w {
                        total += raster.row_weight(r);
                        total_z += raster.row_weight(r) * raster.get(r, c);
                    }
                }
                let s = sums(&raster, &mesh, Some(&turn));
                let counted: f64 = s.iter().map(|s| s.1).sum();
                let counted_z: f64 = s.iter().map(|s| s.0).sum();
                assert!(
                    ((counted - total) / total).abs() < 1e-12,
                    "{turn:?} {w}×{h}: counted {counted}, total {total}"
                );
                // Σ w·|z| ≤ 1000 Σ w = 2000 w bounds the sums' round-off.
                assert!(
                    (counted_z - total_z).abs() < 1e-12 * 1000.0 * total,
                    "{turn:?} {w}×{h}: counted {counted_z}, total {total_z}"
                );
            }
        }
    }

    #[test]
    fn pixel_weight_in_each_turned_cell_matches_its_area() {
        let (mesh, _) = SphereMesh::centroidal(12, LloydOptions::default());
        let raster = Raster::from_fn(1440, 720, |_, _| 1.0);
        let areas = mesh.cell_areas();
        let dlon = raster.spacing();
        for turn in turns(&mesh) {
            let worst = sums(&raster, &mesh, Some(&turn))
                .iter()
                .zip(&areas)
                .map(|(&(_, w), &a)| (w * dlon / a - 1.0).abs())
                .fold(0.0, f64::max);
            // As unturned: ~1000 pixels per cell, the error ~ perimeter / area.
            assert!(worst < 0.05, "{turn:?}: worst relative area error {worst}");
        }
    }

    // A smooth field with a known value everywhere: h(p) = 1000·(u·p) +
    // 400·(v·p)², exactly quadratic in p, so for any points p_i with
    // weighted mean p̄,
    //
    //   mean h(p_i) = h(c) + ∇h(c)·(p̄ − c) + 400·mean (v·(p_i − c))²
    //
    // with ∇h(c) = 1000·u + 800·(v·c)·v, |∇h| ≤ 1800, no further terms.
    const U: DVec3 = DVec3::new(2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0);
    const V: DVec3 = DVec3::new(0.48, 0.6, 0.64);

    fn h(p: DVec3) -> f64 {
        1000.0 * U.dot(p) + 400.0 * V.dot(p).powi(2)
    }

    fn grad_h(p: DVec3) -> DVec3 {
        1000.0 * U + 800.0 * V.dot(p) * V
    }

    /// The raster's f32 values and the f32 coordinate rasters below are
    /// rounded by at most |h|·2⁻²⁴ ≤ 1400·6e-8 = 8e-5 and 6e-8 a
    /// coordinate (1.8e-4 once times |∇h|): 1e-3 covers both.
    const ROUNDING: f64 = 1e-3;

    /// Each cell's largest chord from its centre to its vertices: every
    /// point of the (convex) cell is within it of the centre.
    fn reach(mesh: &SphereMesh) -> Vec<f64> {
        let (centers, vertices) = (mesh.cell_centers(), mesh.vertices());
        (0..mesh.n_cells())
            .map(|c| {
                mesh.cell_vertices(c as CellId)
                    .iter()
                    .map(|&v| (centers[c] - vertices[v as usize]).length())
                    .fold(0.0, f64::max)
            })
            .collect()
    }

    /// Each cell's weighted mean pixel centre, in the raster's frame: the
    /// three coordinates resampled as fields, which takes the same pixels
    /// with the same weights as any other field.
    fn pixel_means(w: usize, h: usize, mesh: &SphereMesh, turn: &Turn) -> Vec<DVec3> {
        let axis = |k: usize| {
            let raster = Raster::from_fn(w, h, |lat, lon| from_lat_lon(lat, lon)[k]);
            resample_turned(&raster, mesh, turn)
        };
        let (x, y, z) = (axis(0), axis(1), axis(2));
        (0..mesh.n_cells())
            .map(|c| DVec3::new(x[c], y[c], z[c]))
            .collect()
    }

    /// The turned resampling of `h` at each cell with pixels is the mean of
    /// `h` over points of the turned cell, read at the turned centre:
    ///
    /// - the pixels' mean position, normalised, is inside the turned cell
    ///   (a mean of points of a convex cell lies in its cone);
    /// - with that mean p̄ and c = Rᵀ·centre, the identity above leaves
    ///   a remainder 400·mean (v·(p_i − c))² within [0, 400·ρ²], ρ the
    ///   cell's reach: the curvature term, and nothing else;
    /// - so |value − h(c)| ≤ |∇h(c)|·ρ + 400·ρ² (all p_i within ρ of c).
    ///
    /// Returns how many cells had no pixel.
    fn check_turned_smooth_field(w: usize, height: usize, mesh: &SphereMesh, turn: &Turn) -> usize {
        let raster = Raster::from_fn(w, height, |lat, lon| h(from_lat_lon(lat, lon)));
        let got = resample_turned(&raster, mesh, turn);
        let weights = sums(&raster, mesh, Some(turn));
        let means = pixel_means(w, height, mesh, turn);
        let reach = reach(mesh);
        let centers: Vec<DVec3> = mesh
            .cell_centers()
            .iter()
            .map(|&p| turn.terrain_from_world(p))
            .collect();
        let mut empty = 0;
        for cell in 0..mesh.n_cells() {
            let c = centers[cell];
            if weights[cell].1 == 0.0 {
                empty += 1;
                continue;
            }
            let rho = reach[cell];
            let mean = means[cell];
            let inside = mean.normalize();
            for &n in mesh.cell_neighbors(cell as CellId) {
                let q = centers[n as usize];
                assert!(
                    inside.dot(c) - inside.dot(q) > -1e-7,
                    "{turn:?} cell {cell}: the pixels' mean is outside the cell"
                );
            }
            let remainder = got[cell] - h(c) - grad_h(c).dot(mean - c);
            assert!(
                remainder > -ROUNDING && remainder < 400.0 * rho * rho + ROUNDING,
                "{turn:?} cell {cell}: remainder {remainder}, curvature bound {}",
                400.0 * rho * rho
            );
            let error = (got[cell] - h(c)).abs();
            let bound = grad_h(c).length() * rho + 400.0 * rho * rho + ROUNDING;
            assert!(error < bound, "{turn:?} cell {cell}: {error} > {bound}");
        }
        empty
    }

    #[test]
    fn a_turned_smooth_field_is_read_at_the_turned_cells() {
        // 642 cells of ~260 pixels each.
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        for turn in turns(&mesh) {
            let empty = check_turned_smooth_field(720, 360, &mesh, &turn);
            assert_eq!(empty, 0, "{turn:?}");
        }
    }

    #[test]
    fn a_coarse_turned_raster_falls_back_to_bilinear_samples_at_the_turned_centres() {
        // 2562 cells on 32×16 pixels: most cells hold no pixel centre.
        let (mesh, _) = SphereMesh::centroidal(16, LloydOptions::default());
        let (w, height) = (32, 16);
        let raster = Raster::from_fn(w, height, |lat, lon| h(from_lat_lon(lat, lon)));
        let spacing = raster.spacing();
        let first_row = raster.lat(0);
        for turn in turns(&mesh) {
            let empty = check_turned_smooth_field(w, height, &mesh, &turn);
            assert!(empty > mesh.n_cells() / 2, "{turn:?}: {empty} empty cells");
            let got = resample_turned(&raster, &mesh, &turn);
            let weights = sums(&raster, &mesh, Some(&turn));
            for (cell, &centre) in mesh.cell_centers().iter().enumerate() {
                if weights[cell].1 > 0.0 {
                    continue;
                }
                let c = turn.terrain_from_world(centre);
                assert_eq!(got[cell].to_bits(), raster.sample(c).to_bits());
                // Bilinear interpolation of f(φ, λ) = h(p(φ, λ)) on pixels
                // Δ apart errs by at most Δ²/8·(max|f_φφ| + max|f_λλ|);
                // |f_φφ| ≤ |∇h|·|p_φφ| + 800·|p_φ|² ≤ 2600, and so is
                // |f_λλ|. Beyond the first or last row's centres the rows
                // are clamped, which adds |f_φ| ≤ 1800 times the distance.
                let (lat, _) = to_lat_lon(c);
                let clamped = (lat.abs() - first_row).max(0.0);
                let bound = 2.0 * spacing * spacing / 8.0 * 2600.0 + 1800.0 * clamped + ROUNDING;
                let error = (got[cell] - h(c)).abs();
                assert!(error < bound, "{turn:?} cell {cell}: {error} > {bound}");
            }
        }
    }

    #[test]
    fn a_turn_keeps_the_rasters_global_mean() {
        // The field's area-weighted mean F = Σ α_c μ_c and the raster's own
        // mean M = Σ β_c μ_c, with α_c a cell's share of the sphere's area
        // and β_c its share of the pixels' weight, μ_c its mean. As
        // Σ (α_c − β_c) = 0, |F − M| ≤ (range / 2)·Σ |α_c − β_c|: the
        // pixel quantisation, with the cells' own weights.
        let (mesh, _) = SphereMesh::centroidal(12, LloydOptions::default());
        let raster = hashed(720, 360);
        let areas = mesh.cell_areas();
        let total_area: f64 = areas.iter().sum();
        let (mut mean, mut weight) = (0.0, 0.0);
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for r in 0..raster.height() {
            for c in 0..raster.width() {
                let z = raster.get(r, c);
                mean += raster.row_weight(r) * z;
                weight += raster.row_weight(r);
                (lo, hi) = (lo.min(z), hi.max(z));
            }
        }
        let mean = mean / weight;
        let global = |turn: Option<&Turn>| {
            let s = sums(&raster, &mesh, turn);
            assert!(s.iter().all(|&(_, w)| w > 0.0), "every cell has pixels");
            let total: f64 = s.iter().map(|&(_, w)| w).sum();
            let field: f64 = s
                .iter()
                .zip(&areas)
                .map(|(&(sum, w), &a)| a / total_area * sum / w)
                .sum();
            let mismatch: f64 = s
                .iter()
                .zip(&areas)
                .map(|(&(_, w), &a)| (a / total_area - w / total).abs())
                .sum();
            (field, 0.5 * (hi - lo) * mismatch + 1e-9)
        };
        let (unturned, bound) = global(None);
        assert!((unturned - mean).abs() < bound, "{unturned} vs {mean}");
        for turn in turns(&mesh) {
            let (turned, turned_bound) = global(Some(&turn));
            assert!(
                (turned - mean).abs() < turned_bound,
                "{turn:?}: {turned} vs {mean}"
            );
            assert!(
                (turned - unturned).abs() < turned_bound + bound,
                "{turn:?}: {turned} vs {unturned}"
            );
        }
    }

    #[test]
    fn a_turned_field_is_the_half_turned_field_of_a_raster_built_turned() {
        // f1: the raster of h turned by T1. f2: a raster of g(q) =
        // h(T1ᵀ·T2·q), built already turned, turned by T2 = (−90, 0). Both
        // read h near c = T1ᵀ·centre: by the identity above,
        // f_k = h(c) + ∇h(c)·(p̄_k − c) + r_k with r_k in [0, 400·ρ²], p̄_k
        // each one's pixel mean in h's frame. So f1 − f2 − ∇h(c)·(p̄1 − p̄2)
        // is within ±400·ρ².
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let (w, height) = (720, 360);
        let t2 = Turn::new(-90.0, 0.0).unwrap().unwrap();
        let reach = reach(&mesh);
        for t1 in turns(&mesh) {
            let to_h = |q: DVec3| t1.terrain_from_world(t2.world_from_terrain(q));
            let raster_h = Raster::from_fn(w, height, |lat, lon| h(from_lat_lon(lat, lon)));
            let raster_g = Raster::from_fn(w, height, |lat, lon| h(to_h(from_lat_lon(lat, lon))));
            let f1 = resample_turned(&raster_h, &mesh, &t1);
            let f2 = resample_turned(&raster_g, &mesh, &t2);
            let m1 = pixel_means(w, height, &mesh, &t1);
            let m2 = pixel_means(w, height, &mesh, &t2);
            for (cell, &centre) in mesh.cell_centers().iter().enumerate() {
                let c = t1.terrain_from_world(centre);
                let rho = reach[cell];
                let difference = f1[cell] - f2[cell] - grad_h(c).dot(m1[cell] - to_h(m2[cell]));
                assert!(
                    difference.abs() < 400.0 * rho * rho + 2.0 * ROUNDING,
                    "{t1:?} cell {cell}: {difference}"
                );
            }
        }
    }

    // -----------------------------------------------------------------------
    // The lowest pixel
    // -----------------------------------------------------------------------

    /// The cell whose centre is nearest `p` among `centers`, by brute force.
    fn nearest(centers: &[DVec3], p: DVec3) -> usize {
        (0..centers.len())
            .max_by(|&a, &b| {
                centers[a]
                    .dot(p)
                    .total_cmp(&centers[b].dot(p))
                    .then(b.cmp(&a))
            })
            .unwrap()
    }

    /// Per cell, the lowest pixel whose centre, taken into the world's frame
    /// by `turn`, is nearest the cell's centre; infinity where none is.
    fn lows_by_hand(raster: &Raster, mesh: &SphereMesh, turn: Option<&Turn>) -> Vec<f64> {
        let mut low = vec![f64::INFINITY; mesh.n_cells()];
        for row in 0..raster.height() {
            for col in 0..raster.width() {
                let p = from_lat_lon(raster.lat(row), raster.lon(col));
                let p = turn.map_or(p, |t| t.world_from_terrain(p));
                let c = nearest(mesh.cell_centers(), p);
                low[c] = low[c].min(raster.get(row, col));
            }
        }
        low
    }

    #[test]
    fn the_low_is_the_lowest_pixel_of_each_cell_turned_or_not() {
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let raster = hashed(360, 180);
        let check = |got: &[f64], turn: Option<&Turn>| {
            let want = lows_by_hand(&raster, &mesh, turn);
            for (cell, (&g, &w)) in got.iter().zip(&want).enumerate() {
                assert!(w.is_finite(), "{turn:?} cell {cell} holds no pixel");
                assert_eq!(g, w, "{turn:?} cell {cell}");
            }
        };
        check(&resample_low(&raster, &mesh), None);
        for turn in turns(&mesh) {
            check(&resample_low_turned(&raster, &mesh, &turn), Some(&turn));
        }
    }

    #[test]
    fn one_deep_pixel_is_its_cells_low_and_no_neighbours() {
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let (w, h) = (720, 360);
        let (row, col) = (101, 377);
        let mut values = vec![100.0f32; w * h];
        values[row * w + col] = -5000.0;
        let raster = Raster::global(w, h, values).unwrap();
        let low = resample_low(&raster, &mesh);
        let mean = resample(&raster, &mesh);
        let cell = nearest(
            mesh.cell_centers(),
            from_lat_lon(raster.lat(row), raster.lon(col)),
        );
        for (c, (&l, &m)) in low.iter().zip(&mean).enumerate() {
            if c == cell {
                assert_eq!(l, -5000.0);
                // The mean spreads the pixel over the cell's ~260.
                assert!(m > -100.0 && m < 100.0, "{m}");
            } else {
                assert_eq!(l, 100.0, "cell {c}");
            }
        }
        assert!(
            mesh.cell_neighbors(cell as CellId)
                .iter()
                .all(|&n| low[n as usize] == 100.0)
        );
    }

    #[test]
    fn the_low_is_at_most_the_mean() {
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let raster = hashed(720, 360);
        let low = resample_low(&raster, &mesh);
        let mean = resample(&raster, &mesh);
        for (c, (&l, &m)) in low.iter().zip(&mean).enumerate() {
            assert!(l <= m, "cell {c}: low {l}, mean {m}");
        }
        for turn in turns(&mesh) {
            let low = resample_low_turned(&raster, &mesh, &turn);
            let mean = resample_turned(&raster, &mesh, &turn);
            assert!(low.iter().zip(&mean).all(|(l, m)| l <= m), "{turn:?}");
        }
    }

    #[test]
    fn low_and_mean_agree_where_the_raster_is_coarser_than_the_mesh() {
        // 10° pixels on cells about 4.5° across: most cells hold no pixel
        // centre and take the bilinear sample in both, bit for bit. A cell
        // that holds one pixel has it as its low, bit for bit; its mean is
        // `(w·z)/w`, which can round to a neighbour of `z`: within one unit
        // in the last place. Near the poles the rows' pixels crowd, and
        // cells there hold several.
        let (mesh, _) = SphereMesh::centroidal(16, LloydOptions::default());
        let raster = hashed(36, 18);
        let low = resample_low(&raster, &mesh);
        let mean = resample(&raster, &mesh);
        let counts = cell_fold(
            &raster,
            &mesh,
            mesh.cell_centers(),
            mesh.vertices(),
            || 0usize,
            |n, _, _| *n += 1,
        );
        let pixel = cell_fold(
            &raster,
            &mesh,
            mesh.cell_centers(),
            mesh.vertices(),
            || f64::NAN,
            |z, _, v| *z = v,
        );
        let (mut none, mut one, mut ulp) = (0, 0, 0);
        for (c, &n) in counts.iter().enumerate() {
            match n {
                0 => {
                    none += 1;
                    assert_eq!(low[c].to_bits(), mean[c].to_bits(), "cell {c}");
                }
                1 => {
                    one += 1;
                    assert_eq!(low[c].to_bits(), pixel[c].to_bits(), "cell {c}");
                    let apart = low[c].to_bits().abs_diff(mean[c].to_bits());
                    assert!(apart <= 1, "cell {c}: {apart} units apart");
                    ulp += usize::from(apart == 1);
                }
                _ => assert!(low[c] <= mean[c]),
            }
        }
        eprintln!(
            "{none} cells with no pixel, {one} with one ({ulp} of whose means are one unit \
             in the last place from the pixel), of {}",
            counts.len()
        );
        assert!(none > counts.len() / 2 && one > 100, "{none}, {one}");
    }
}
