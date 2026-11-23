//! The bottom layer's heat budget, on request (`fms-climate run
//! --bottom-budget LAT,LON,RADIUS`; docs/climate/OBSERVATIONS.md O-56,
//! O-58): every step, for each cell whose centre is within RADIUS degrees
//! of the point, a row of `bottom_budget.csv` with the bottom layer's
//! heating by each term, in W m⁻² of the column.
//!
//! # The terms
//!
//! With `L` the bottom layer, `P_L` its Exner function, `δσ_L` its thickness
//! and `c = c_p P_L / g`, the row of step `n`:
//!
//! - `tendency`: the centred change `(θ_L(n+1) − θ_L(n−1)) / 2Δt × c δσ_L p_s`,
//!   with `θ(m)` the state after step `m`; so the row is written once step
//!   `n + 1` exists, and the run's first and last steps have none.
//! - `horizontal` and `vertical`: the adiabatic dynamics at step `n`, the
//!   level the leapfrog step from `n − 1` to `n + 1` takes them at
//!   ([`fms_atmos::BottomLayerAdvection`]), times `c`; beside them the
//!   ascent out of the layer, `−W_{L−1} / g` (kg m⁻² s⁻¹).
//! - `hyperdiffusion`: the model's own hyperdiffusion (a copy of it, with
//!   its dissipative heating) of the older level the stepper carries, which
//!   that step lags it to, times `c δσ_L`.
//! - the physics, as that step's forcing tendency used them: the radiation,
//!   sensible heat, entrainment (its mass flux times
//!   `c_p Π(σ_{L−1} p_s) (θ_{L−1} − θ_L)` of the lagged level, with
//!   `surface_layer.top_profile` the layer above's θ at the interface in
//!   place of `θ_{L−1}`) and the land and
//!   ice tiles' emission beyond the last radiation call's count, from the
//!   cell fields after step `n` (the forcing's step `n + 1` reads them before
//!   changing them); and the moist physics' heating from the cell fields
//!   after step `n + 1` (the step runs it), converted with the lagged level's
//!   surface pressure.
//! - `interface`: the heat the bound on the transport across the layer's
//!   top returns beyond the dynamics' centred value
//!   (`--boundary-top-excess`; [`fms_atmos::surface_layer::TopCorrection`]),
//!   of the lagged level as the forcing forms it; zero with the bound off
//!   (`inf`) and wherever it does not bind.
//! - `residual`: the tendency less all of these. It holds what they leave
//!   out: the semi-implicit correction (the gravity-wave terms averaged over
//!   `n − 1` and `n + 1` instead of taken at `n`), the time filter, the heat
//!   from the surface drag's lost kinetic energy, and round-off.
//!
//! The context columns are the state after step `n` and the cell fields
//! read with the physics (the clouds and snowfall with the moist physics).

use std::fmt::Write as _;
use std::io::{BufWriter, Write as _};
use std::path::Path;

use fms_atmos::levels::MAX_LAYERS;
use fms_atmos::surface_layer::TopCorrection;
use fms_atmos::{CellField, Hyperdiffusion, LayeredSemiImplicit, LayeredState, PhysicsParams};
use fms_grid::coords::to_lat_lon;
use glam::DVec3;

/// Seconds in the day of the physics' "per day" units.
const DAY: f64 = 86_400.0;

/// The physics' cell fields read after step `n` for its row: the
/// radiation, sensible heat, entrainment's mass flux and the emission lag,
/// then the context.
const AFTER_STEP: [&str; 9] = [
    "rad.boundary_layer_heating",
    "atm.sensible_heat_flux",
    "atm.entrainment_mass_flux",
    "rad.emission_lag_heating",
    "rad.surface_temperature",
    "atm.surface_air_temperature",
    "ocean.ice_fraction",
    "land.snow",
    "atm.surface_wind",
];
/// Read after step `n + 1`: the moist physics' heating, then the context.
const AFTER_NEXT: [&str; 4] = [
    "atm.boundary_layer_moist_heating",
    "atm.low_cloud",
    "atm.high_cloud",
    "atm.snowfall",
];
/// The context columns of each group, in the file's order.
const CONTEXT: [&str; 8] = [
    "rad.surface_temperature",
    "atm.surface_air_temperature",
    "ocean.ice_fraction",
    "land.snow",
    "atm.low_cloud",
    "atm.high_cloud",
    "atm.snowfall",
    "atm.surface_wind",
];

/// One probed cell's row, from step `n` until step `n + 1` completes it.
#[derive(Clone, Copy, Debug, Default)]
struct Row {
    ps: f64,
    theta: [f64; MAX_LAYERS],
    q: f64,
    /// `c δσ_L p_s`, which turns `∂θ_L/∂t` into W m⁻².
    scale: f64,
    /// `θ_L(n − 1)`.
    theta_before: f64,
    /// The lagged level's surface pressure (Pa).
    lagged_ps: f64,
    horizontal: f64,
    vertical: f64,
    ascent: f64,
    hyperdiffusion: f64,
    radiation: f64,
    sensible: f64,
    entrainment: f64,
    interface: f64,
    emission_lag: f64,
    /// [`AFTER_STEP`]'s context.
    context: [f64; 5],
}

/// The probe: its cells, its file and the rows waiting for the next step.
pub struct BottomBudget {
    /// The probed cells, and their latitude and longitude (degrees).
    cells: Vec<usize>,
    places: Vec<(f64, f64)>,
    /// A copy of the model's hyperdiffusion, and the tendency it writes.
    diffusion: Option<Hyperdiffusion>,
    diffused: LayeredState,
    /// The physics' bound on the transport across the bottom layer's top.
    top: TopCorrection,
    /// Where each of [`AFTER_STEP`] and [`AFTER_NEXT`] is in the forcing's
    /// cell fields.
    after_step: [usize; AFTER_STEP.len()],
    after_next: [usize; AFTER_NEXT.len()],
    /// `θ_L` after the last step seen, per probed cell, and that step.
    last_theta: Vec<f64>,
    last_step: Option<u64>,
    /// The rows of step `pending_step`, one per probed cell.
    rows: Vec<Row>,
    pending_step: Option<u64>,
    file: BufWriter<std::fs::File>,
    /// The first write error, after which nothing more is written.
    result: std::io::Result<()>,
}

impl BottomBudget {
    /// A probe of the cells of `si`'s grid whose centres are within `radius`
    /// degrees (great-circle) of `lat`, `lon` (degrees), writing to
    /// `dir/bottom_budget.csv`, for physics whose bound on the transport
    /// across the bottom layer's top and whose entrained air are those of
    /// `physics` ([`TopCorrection::from_params`]).
    pub fn new(
        si: &LayeredSemiImplicit,
        centers: &[DVec3],
        (lat, lon, radius): (f64, f64, f64),
        physics: &PhysicsParams,
        dir: &Path,
    ) -> Result<Self, String> {
        if !(-90.0..=90.0).contains(&lat) || !lon.is_finite() || radius.is_nan() || radius <= 0.0 {
            return Err(
                "--bottom-budget needs a latitude within ±90°, a longitude and a radius above 0"
                    .into(),
            );
        }
        let (sin_lat, cos_lat) = fms_math::sin_cos(lat.to_radians());
        let (sin_lon, cos_lon) = fms_math::sin_cos(lon.to_radians());
        let point = DVec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat);
        let cells: Vec<usize> = (0..centers.len())
            .filter(|&i| {
                let c = centers[i].normalize();
                let angle = fms_math::atan2(c.cross(point).length(), c.dot(point));
                angle.to_degrees() <= radius
            })
            .collect();
        if cells.is_empty() {
            return Err(format!(
                "--bottom-budget: no cell centre within {radius}° of {lat}, {lon}"
            ));
        }
        let places = cells
            .iter()
            .map(|&i| {
                let (lat, lon) = to_lat_lon(centers[i]);
                (lat.to_degrees(), lon.to_degrees())
            })
            .collect();
        let model = si.model();
        let fields = model
            .forcing()
            .ok_or("--bottom-budget needs the physics")?
            .cell_fields();
        let find = |name: &str| {
            fields
                .iter()
                .position(|f| f.name == name)
                .ok_or_else(|| format!("the physics has no field {name}"))
        };
        let mut after_step = [0; AFTER_STEP.len()];
        for (slot, name) in after_step.iter_mut().zip(AFTER_STEP) {
            *slot = find(name)?;
        }
        let mut after_next = [0; AFTER_NEXT.len()];
        for (slot, name) in after_next.iter_mut().zip(AFTER_NEXT) {
            *slot = find(name)?;
        }
        let state = si.state();
        let n = state.layers();
        let path = dir.join("bottom_budget.csv");
        let file = std::fs::File::create(&path)
            .map_err(|e| format!("cannot create {}: {e}", path.display()))?;
        let mut file = BufWriter::new(file);
        let mut header = String::from("step,cell,latitude_deg,longitude_deg,ps_pa");
        for k in 0..n {
            let _ = write!(header, ",theta{k}_k");
        }
        header.push_str(
            ",q_bottom_kg_kg,tendency,horizontal,vertical,ascent_kg_m2_s,hyperdiffusion,\
             radiation,sensible,entrainment,interface,emission_lag,moist,residual",
        );
        for name in CONTEXT {
            let _ = write!(header, ",{name}");
        }
        writeln!(file, "{header}")
            .and_then(|()| file.flush())
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        eprintln!(
            "climate: the bottom layer's heat budget of {} cells within {radius}° of {lat}, {lon} -> {}",
            cells.len(),
            path.display()
        );
        let zeros = |len: usize| vec![vec![0.0; len]; n];
        Ok(Self {
            rows: vec![Row::default(); cells.len()],
            last_theta: vec![0.0; cells.len()],
            cells,
            places,
            diffusion: model.hyperdiffusion().cloned(),
            top: TopCorrection::from_params(
                &physics.surface_layer,
                physics.radiation.lapse_rate,
                model.levels(),
                model.gas(),
                model.gravity(),
            ),
            diffused: LayeredState::new(
                vec![0.0; state.ps.len()],
                zeros(state.u[0].len()),
                zeros(state.ps.len()),
            ),
            after_step,
            after_next,
            last_step: None,
            pending_step: None,
            file,
            result: Ok(()),
        })
    }

    /// Takes in the state after a step: completes and writes the last
    /// step's rows, then (if the state is `healthy`, and the step before it
    /// was seen) starts this step's.
    pub fn record(&mut self, si: &LayeredSemiImplicit, healthy: bool) {
        let step = si.steps();
        let model = si.model();
        let state = si.state();
        let n = state.layers();
        let lowest = n - 1;
        let ds = model.dsigma()[lowest];
        let (cp, g) = (model.gas().heat_capacity, model.gravity());
        let fields = model
            .forcing()
            .expect("the probe needs the physics")
            .cell_fields();
        let theta = |s: &LayeredState, k: usize, i: usize| s.theta_ps[k][i] / s.ps[i];
        if self.pending_step.is_some_and(|p| p + 1 == step) {
            let next = self.after_next.map(|f| &fields[f].values);
            let mut out = String::new();
            for (j, row) in self.rows.iter().enumerate() {
                let i = self.cells[j];
                let tendency =
                    (theta(state, lowest, i) - row.theta_before) / (2.0 * si.dt()) * row.scale;
                let moist = next[0][i] / DAY * cp * ds * row.lagged_ps / g;
                let explained = row.horizontal
                    + row.vertical
                    + row.hyperdiffusion
                    + row.radiation
                    + row.sensible
                    + row.entrainment
                    + row.interface
                    + row.emission_lag
                    + moist;
                let (lat, lon) = self.places[j];
                let _ = write!(out, "{},{i},{lat:.3},{lon:.3},{:.2}", step - 1, row.ps);
                for t in &row.theta[..n] {
                    let _ = write!(out, ",{t:.4}");
                }
                let _ = write!(
                    out,
                    ",{:.4e},{tendency:.4},{:.4},{:.4},{:.4e},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{moist:.4},{:.4}",
                    row.q,
                    row.horizontal,
                    row.vertical,
                    row.ascent,
                    row.hyperdiffusion,
                    row.radiation,
                    row.sensible,
                    row.entrainment,
                    row.interface,
                    row.emission_lag,
                    tendency - explained,
                );
                // CONTEXT's order: four read after step n, three after n + 1,
                // then one after n.
                let context = [
                    row.context[0],
                    row.context[1],
                    row.context[2],
                    row.context[3],
                    next[1][i],
                    next[2][i],
                    next[3][i],
                    row.context[4],
                ];
                for v in context {
                    let _ = write!(out, ",{v:.6}");
                }
                out.push('\n');
            }
            if self.result.is_ok() {
                self.result = self
                    .file
                    .write_all(out.as_bytes())
                    .and_then(|()| self.file.flush());
            }
        }
        self.pending_step = None;
        if healthy && self.last_step.is_some_and(|s| s + 1 == step) {
            self.start_rows(si, &fields);
            self.pending_step = Some(step);
        }
        for (t, &i) in self.last_theta.iter_mut().zip(&self.cells) {
            *t = theta(state, lowest, i);
        }
        self.last_step = Some(step);
    }

    /// This step's rows: everything but the tendency and the moist physics.
    fn start_rows(&mut self, si: &LayeredSemiImplicit, fields: &[CellField]) {
        let model = si.model();
        let (state, lagged) = (si.state(), si.previous_state());
        let n = state.layers();
        let lowest = n - 1;
        let ds = model.dsigma()[lowest];
        let (gas, g, levels) = (model.gas(), model.gravity(), model.levels());
        let cp = gas.heat_capacity;
        if let Some(d) = &mut self.diffusion {
            for x in self
                .diffused
                .u
                .iter_mut()
                .chain(self.diffused.theta_ps.iter_mut())
            {
                x.fill(0.0);
            }
            d.add_tendency(model.operators(), lagged, &mut self.diffused);
        }
        let after = self.after_step.map(|f| &fields[f].values);
        for (j, row) in self.rows.iter_mut().enumerate() {
            let i = self.cells[j];
            let ps = state.ps[i];
            let mut exner = [0.0; MAX_LAYERS];
            levels.layer_exner_into(gas, ps, &mut exner[..n]);
            let c = cp * exner[lowest] / g;
            let mut theta = [0.0; MAX_LAYERS];
            for (t, layer) in theta.iter_mut().zip(&state.theta_ps) {
                *t = layer[i] / ps;
            }
            let parts = model.bottom_layer_advection(state, i);
            // The entrainment's heating as the forcing forms it, at the
            // lagged level.
            let lagged_ps = lagged.ps[i];
            let (mut layer, mut bottom) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
            levels.exner_into(gas, lagged_ps, &mut layer[..n], &mut bottom[..n]);
            let lagged_theta = |k: usize| lagged.theta_ps[k][i] / lagged_ps;
            let entrainment = after[2][i]
                * cp
                * bottom[lowest - 1]
                * (self.top.entrained_theta(lagged_theta(lowest - 1)) - lagged_theta(lowest));
            // And the transport across the layer's top, from the lagged
            // level's Exner function.
            let interface = self.top.heat(model.operators(), lagged, i, layer[lowest]);
            *row = Row {
                ps,
                theta,
                q: state.q_ps.get(lowest).map_or(0.0, |q| q[i] / ps),
                scale: c * ds * ps,
                theta_before: self.last_theta[j],
                lagged_ps,
                horizontal: c * parts.horizontal,
                vertical: c * parts.vertical,
                ascent: -parts.mass_flux / g,
                hyperdiffusion: if self.diffusion.is_some() {
                    c * ds * self.diffused.theta_ps[lowest][i]
                } else {
                    0.0
                },
                radiation: after[0][i],
                sensible: after[1][i],
                entrainment,
                interface,
                emission_lag: after[3][i],
                context: [
                    after[4][i],
                    after[5][i],
                    after[6][i],
                    after[7][i],
                    after[8][i],
                ],
            };
        }
    }

    /// The first error writing the file, if any (every row is flushed as
    /// it is written).
    pub fn finish(self) -> Result<(), String> {
        self.result
            .map_err(|e| format!("cannot write bottom_budget.csv: {e}"))
    }
}
