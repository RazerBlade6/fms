//! The layers' winds, temperature and humidity at cell centres, and the
//! time-mean eddy fluxes they carry by latitude band.
//!
//! With `[·]` the area-weighted band mean and an overbar the time mean of a
//! cell's samples, the northward flux of eastward momentum splits as
//! `[mean(uv)] = [ū][v̄] + ([ū v̄] − [ū][v̄]) + [mean(uv) − ū v̄]`: the mean
//! flow, the stationary eddies and the transient eddies; likewise `vT` and
//! `vq`. The transient eddy kinetic energy is
//! `½[mean(u²) − ū² + mean(v²) − v̄²]`.

use fms_grid::mesh::CellId;
use fms_grid::zonal::east_north;
use fms_grid::{LatitudeBands, MeshGeometry};
use rayon::prelude::*;

use crate::layered::{LayeredModel, LayeredState};
use crate::levels::MAX_LAYERS;

/// One sample of the layers at cell centres, `[layer][cell]`, top first.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LayerSample {
    /// Eastward and northward wind (m s⁻¹): the Perot reconstruction of
    /// the edge winds.
    pub east: Vec<Vec<f64>>,
    /// See `east`.
    pub north: Vec<Vec<f64>>,
    /// Temperature (K), `θ Πₖ`.
    pub temperature: Vec<Vec<f64>>,
    /// Specific humidity (kg kg⁻¹); empty for a dry state.
    pub humidity: Vec<Vec<f64>>,
}

impl LayerSample {
    /// The layers of `state`.
    pub fn of(model: &LayeredModel, state: &LayeredState) -> Self {
        let ops = model.operators();
        let (mesh, geometry) = (ops.mesh(), ops.geometry());
        let centers = mesh.cell_centers();
        let (levels, gas, n) = (model.levels(), model.gas(), model.layers());
        let cells = state.ps.len();
        let moist = state.is_moist();
        // Per cell, every layer: (east, north, T, q), in chunks of cells
        // side by side.
        let mut values = vec![[0.0; 4]; cells * n];
        values
            .par_chunks_mut(n * CHUNK)
            .enumerate()
            .for_each(|(c, chunk)| {
                let mut exner = [0.0; MAX_LAYERS];
                for (j, cell) in chunk.chunks_mut(n).enumerate() {
                    let i = c * CHUNK + j;
                    let ps = state.ps[i];
                    levels.layer_exner_into(gas, ps, &mut exner[..n]);
                    for (k, v) in cell.iter_mut().enumerate() {
                        let wind = geometry
                            .reconstruct_vector(mesh, i as CellId, |e| state.u[k][e as usize]);
                        let (east, north) = east_north(centers[i], wind);
                        let q = if moist { state.q_ps[k][i] / ps } else { 0.0 };
                        *v = [east, north, state.theta_ps[k][i] / ps * exner[k], q];
                    }
                }
            });
        let layer = |j: usize| -> Vec<Vec<f64>> {
            (0..n)
                .map(|k| (0..cells).map(|i| values[i * n + k][j]).collect())
                .collect()
        };
        Self {
            east: layer(0),
            north: layer(1),
            temperature: layer(2),
            humidity: if moist { layer(3) } else { Vec::new() },
        }
    }
}

/// Cells per piece of work of [`LayerSample::of`].
const CHUNK: usize = 128;

/// The time means summed per cell and layer.
const SUMS: usize = 9;
const U: usize = 0;
const V: usize = 1;
const T: usize = 2;
const Q: usize = 3;
const UV: usize = 4;
const VT: usize = 5;
const VQ: usize = 6;
const UU: usize = 7;
const VV: usize = 8;

/// Sums, per cell and layer, of the samples of `u`, `v`, `T`, `q` and the
/// products `uv`, `vT`, `vq`, `u²`, `v²`.
#[derive(Clone, Debug, Default)]
pub struct EddyStatistics {
    samples: u64,
    /// `[layer][sum][cell]`.
    sums: Vec<Vec<Vec<f64>>>,
}

/// One band and layer of [`EddyStatistics::rows`]: the band means of the
/// time means, the three parts of each flux and their total
/// (`[total, mean flow, stationary, transient]`), and the transient eddy
/// kinetic energy (m² s⁻²). The humidity's are zero for a dry run.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EddyRow {
    /// Band-centre latitude (degrees).
    pub latitude: f64,
    /// Layer, top first from 0.
    pub layer: usize,
    /// `[ū]`, `[v̄]`, `[T̄]`, `[q̄]`.
    pub mean: [f64; 4],
    /// Northward flux of eastward momentum (m² s⁻²).
    pub uv: [f64; 4],
    /// Northward heat flux (K m s⁻¹).
    pub vt: [f64; 4],
    /// Northward moisture flux (kg kg⁻¹ m s⁻¹).
    pub vq: [f64; 4],
    /// See the type.
    pub eddy_kinetic_energy: f64,
}

impl EddyStatistics {
    /// No samples yet.
    pub fn new() -> Self {
        Self::default()
    }

    /// Samples added.
    pub fn samples(&self) -> u64 {
        self.samples
    }

    /// Add one sample.
    ///
    /// # Panics
    /// If the sample has more layers than [`MAX_LAYERS`] or differs in size
    /// from the earlier ones.
    pub fn add(&mut self, s: &LayerSample) {
        let (n, cells) = (s.east.len(), s.east.first().map_or(0, Vec::len));
        assert!(n <= MAX_LAYERS);
        if self.sums.is_empty() {
            self.sums = vec![vec![vec![0.0; cells]; SUMS]; n];
        }
        assert_eq!(self.sums.len(), n, "the samples' layers");
        let moist = !s.humidity.is_empty();
        // The layers side by side.
        self.sums.par_iter_mut().enumerate().for_each(|(k, sums)| {
            let (u, v, t) = (&s.east[k], &s.north[k], &s.temperature[k]);
            assert_eq!(sums[U].len(), u.len(), "the samples' cells");
            let [su, sv, st, sq, suv, svt, svq, suu, svv] = &mut sums[..] else {
                unreachable!("{SUMS} sums")
            };
            for i in 0..u.len() {
                let q = if moist { s.humidity[k][i] } else { 0.0 };
                su[i] += u[i];
                sv[i] += v[i];
                st[i] += t[i];
                sq[i] += q;
                suv[i] += u[i] * v[i];
                svt[i] += v[i] * t[i];
                svq[i] += v[i] * q;
                suu[i] += u[i] * u[i];
                svv[i] += v[i] * v[i];
            }
        });
        self.samples += 1;
    }

    /// The time mean of each cell's sum `j` in layer `k`.
    fn mean(&self, j: usize, k: usize) -> Vec<f64> {
        let n = self.samples.max(1) as f64;
        self.sums[k][j].iter().map(|s| s / n).collect()
    }

    /// The decomposition for every band of `bands` and layer, band by band
    /// south to north, each band's layers top first. Empty without samples.
    pub fn rows(&self, bands: &LatitudeBands, geometry: &MeshGeometry) -> Vec<EddyRow> {
        if self.samples == 0 {
            return Vec::new();
        }
        let layers = self.sums.len();
        let band = |v: &[f64]| bands.mean(geometry, v);
        let product = |a: &[f64], b: &[f64]| -> Vec<f64> {
            band(&a.iter().zip(b).map(|(a, b)| a * b).collect::<Vec<_>>())
        };
        let latitudes = bands.latitudes();
        let mut per_layer = Vec::with_capacity(layers);
        for k in 0..layers {
            let (u, v, t, q) = (
                self.mean(U, k),
                self.mean(V, k),
                self.mean(T, k),
                self.mean(Q, k),
            );
            let means = [band(&u), band(&v), band(&t), band(&q)];
            // A flux of `v` and `a` (time mean `a_bar`) from the sum `j` of
            // the products.
            let flux = |a_bar: &[f64], a_band: &[f64], j: usize| -> [Vec<f64>; 4] {
                let total = band(&self.mean(j, k));
                let stationary_all = product(a_bar, &v);
                let mean_flow: Vec<f64> =
                    a_band.iter().zip(&means[1]).map(|(a, v)| a * v).collect();
                let stationary = stationary_all
                    .iter()
                    .zip(&mean_flow)
                    .map(|(s, m)| s - m)
                    .collect();
                let transient = total
                    .iter()
                    .zip(&stationary_all)
                    .map(|(t, s)| t - s)
                    .collect();
                [total, mean_flow, stationary, transient]
            };
            let uv = flux(&u, &means[0], UV);
            let vt = flux(&t, &means[2], VT);
            let vq = flux(&q, &means[3], VQ);
            let (uu, vv) = (band(&self.mean(UU, k)), band(&self.mean(VV, k)));
            let (u2, v2) = (product(&u, &u), product(&v, &v));
            let eke: Vec<f64> = (0..latitudes.len())
                .map(|b| 0.5 * (uu[b] - u2[b] + vv[b] - v2[b]))
                .collect();
            per_layer.push((means, uv, vt, vq, eke));
        }
        let mut rows = Vec::with_capacity(latitudes.len() * layers);
        for (b, latitude) in latitudes.iter().enumerate() {
            for (k, (means, uv, vt, vq, eke)) in per_layer.iter().enumerate() {
                let pick = |f: &[Vec<f64>; 4]| std::array::from_fn(|j| f[j][b]);
                rows.push(EddyRow {
                    latitude: latitude.to_degrees(),
                    layer: k,
                    mean: std::array::from_fn(|j| means[j][b]),
                    uv: pick(uv),
                    vt: pick(vt),
                    vq: pick(vq),
                    eddy_kinetic_energy: eke[b],
                });
            }
        }
        rows
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_grid::{LloydOptions, SphereMesh};

    /// A sample of `n` layers with each cell's values from `f(sample, k, i)`
    /// as `(u, v, T, q)`.
    fn sample(
        cells: usize,
        n: usize,
        s: usize,
        f: impl Fn(usize, usize, usize) -> [f64; 4],
    ) -> LayerSample {
        let field = |j: usize| -> Vec<Vec<f64>> {
            (0..n)
                .map(|k| (0..cells).map(|i| f(s, k, i)[j]).collect())
                .collect()
        };
        LayerSample {
            east: field(0),
            north: field(1),
            temperature: field(2),
            humidity: field(3),
        }
    }

    #[test]
    fn the_eddy_parts_sum_to_the_total() {
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let geometry = MeshGeometry::new(&mesh);
        let bands = LatitudeBands::new(&mesh, &geometry, 12);
        let cells = mesh.n_cells();
        let mut stats = EddyStatistics::new();
        // Mean flow, stationary waves along the longitude and transients.
        let lon: Vec<f64> = mesh
            .cell_centers()
            .iter()
            .map(|p| fms_math::atan2(p.y, p.x))
            .collect();
        let lat: Vec<f64> = mesh
            .cell_centers()
            .iter()
            .map(|p| fms_math::asin(p.z))
            .collect();
        for s in 0..40 {
            stats.add(&sample(cells, 3, s, |s, k, i| {
                let phase = 0.7 * s as f64 + (k as f64);
                let wave = fms_math::cos(2.0 * lon[i]);
                let transient = fms_math::sin(3.0 * lon[i] + phase);
                [
                    10.0 * fms_math::cos(lat[i]) + 3.0 * wave + 2.0 * transient,
                    fms_math::sin(lat[i]) + 1.5 * wave + transient * (1.0 + k as f64),
                    280.0 - 30.0 * fms_math::sin(lat[i]).powi(2) + 2.0 * wave - 3.0 * transient,
                    0.01 * fms_math::cos(lat[i]) + 0.001 * transient,
                ]
            }));
        }
        let rows = stats.rows(&bands, &geometry);
        assert_eq!(rows.len(), 12 * 3);
        let mut transient_seen = 0.0f64;
        for r in &rows {
            for f in [r.uv, r.vt, r.vq] {
                let scale = f.iter().map(|x| x.abs()).fold(1e-12, f64::max);
                assert!((f[1] + f[2] + f[3] - f[0]).abs() <= 1e-12 * scale, "{r:?}");
            }
            assert!(r.eddy_kinetic_energy > 0.0, "{r:?}");
            transient_seen = transient_seen.max(r.uv[3].abs());
        }
        assert!(transient_seen > 0.1);
    }

    #[test]
    fn steady_flow_has_no_transient_eddies() {
        let (mesh, _) = SphereMesh::centroidal(4, LloydOptions::default());
        let geometry = MeshGeometry::new(&mesh);
        let bands = LatitudeBands::new(&mesh, &geometry, 6);
        let cells = mesh.n_cells();
        let mut stats = EddyStatistics::new();
        for s in 0..5 {
            stats.add(&sample(cells, 2, s, |_, k, i| {
                let x = i as f64 * 0.37;
                [
                    fms_math::sin(x) + k as f64,
                    fms_math::cos(x),
                    250.0 + fms_math::sin(x),
                    0.0,
                ]
            }));
        }
        for r in stats.rows(&bands, &geometry) {
            assert!(r.uv[3].abs() < 1e-12 && r.vt[3].abs() < 1e-9, "{r:?}");
            assert!(r.eddy_kinetic_energy.abs() < 1e-12, "{r:?}");
            assert_eq!(r.vq, [0.0; 4]);
        }
    }
}
