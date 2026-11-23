//! Layered dry primitive-equation model in sigma coordinates: the dynamical
//! core of the GCM, with any number of layers ([`Levels`]) on the TRiSK
//! C-grid. With two layers it is the Phillips two-level model.
//!
//! # Vertical structure
//!
//! `σ = p / p_s` runs from 0 at the model top (p = 0) to 1 at the surface.
//! Layer `k` (0 at the top) spans `[σ_{k−½}, σ_{k+½}]`, with pressure
//! thickness `δpₖ = δσₖ p_s`. Interface `j` (between layers `j` and `j + 1`)
//! is at `σⱼ = σ_{j+½}`.
//!
//! # Prognostic variables
//!
//! - `p_s` surface pressure at cells (Pa)
//! - `uₖ` normal wind at edges in each layer (m s⁻¹)
//! - `Θₖ = p_s θₖ`, mass-weighted potential temperature at cells (Pa K)
//! - optionally `Qₖ = p_s qₖ`, mass-weighted specific humidity at cells (Pa),
//!   carried like `Θ` (see [`crate::transport`] for the semi-implicit
//!   stepper's positive-definite scheme)
//!
//! Mass, `Θ` and `Q` are linear invariants of the equations, so RK4 conserves
//! their totals to round-off.
//!
//! # Equations (per layer k)
//!
//! ```text
//! Fₖ = δpₖ,ₑ uₖ,   Dₖ = ∇·Fₖ
//! ∂p_s/∂t      = −Σₖ Dₖ
//! Wⱼ           = σⱼ Σ_{k>j} Dₖ − (1 − σⱼ) Σ_{k≤j} Dₖ     (p_s σ̇ at interface j, downward)
//! δσₖ ∂Θₖ/∂t   = −∇·(Fₖ θₖ,ₑ) + W_{k−1} θ̂_{k−1} − Wₖ θ̂ₖ
//! δσₖ ∂Qₖ/∂t   = −∇·(Fₖ qₖ,ₑ) + W_{k−1} q̂_{k−1} − Wₖ q̂ₖ   (q̂: see below)
//! ∂uₖ/∂t       = qₖ F⊥ₖ − ∇(Kₖ + Φₖ) − c_p θₖ,ₑ ∇Pₖ + Vₖ
//! Vₖ           = −[Wₖ,ₑ (u_{k+1} − uₖ) + W_{k−1},ₑ (uₖ − u_{k−1})] / (2 δpₖ,ₑ)
//! ```
//!
//! with `qₖ = (ζₖ + f)/δpₖ` the potential vorticity, `Kₖ` the TRiSK kinetic
//! energy, `θ̂ⱼ = (θⱼ + θ_{j+1})/2` the interface potential temperature, and
//! terms at the model top and the surface (`W_{−1}`, `W_{N−1}`) zero.
//!
//! The vertical discretization follows Arakawa & Suarez (1983). Layer Exner
//! functions `Pₖ` are the mass-weighted means of `Π = (p/p₀)^κ` over each
//! layer ([`Levels::layer_exner`]). The geopotentials satisfy the hydrostatic
//! relation across each interface, with the same `θ̂` as the vertical
//! advection of θ,
//!
//! ```text
//! Φⱼ − Φ_{j+1} = c_p θ̂ⱼ (P_{j+1} − Pⱼ)
//! ```
//!
//! and their mass-weighted mean is fixed by integrating `Φ dp` by parts,
//!
//! ```text
//! Σₖ δσₖ Φₖ = Φ_s + c_p κ Σₖ δσₖ θₖ Pₖ
//! ```
//!
//! These are exactly the choices that make the spatial scheme conserve total
//! energy `Σ Aᵢ [Σₖ δpₖ (Kₖ + c_p θₖ Pₖ) + p_s Φ_s] / g`; for constant θ they
//! reduce to the exact layer-mean geopotential. With them an isentropic
//! atmosphere at rest over any terrain stays exactly at rest.
//!
//! Humidity is concentrated low in each layer, so across an interface it is
//! carried at the interface values of the two layers' own profiles
//! ([`crate::radiation::interface_humidity_ratios`]): the mean of the two
//! here, the upwind one in the semi-implicit stepper's positive scheme.

use std::time::{Duration, Instant};

use fms_grid::Operators;
use fms_grid::operators::{
    MIN_CHUNK, MIN_COLUMNS, SPLIT_CHUNK, for_each_mut, for_each_mut2, splits,
};
use rayon::prelude::*;

use crate::diffusion::{Hyperdiffusion, HyperdiffusionOptions};
use crate::dissipation::KineticHeating;
use crate::forcing::{EnergyTerms, Forcing};
use crate::helmholtz::{dot, sum_of};
pub use crate::levels::Levels;
use crate::levels::{Eigen, MAX_LAYERS};
use crate::radiation::{RadiationParams, interface_humidity_ratios};

/// Smallest number of columns handed to one thread in the loops that only
/// take each column's Exner functions (and geopotentials): about 70 ns a
/// column, so a task of 256 is ~20 µs, worth more than the wake-up it costs.
const EXNER_COLUMNS: usize = 256;

/// Reference pressure for potential temperature (Pa).
pub const REFERENCE_PRESSURE: f64 = 1.0e5;

/// Thermodynamic constants of the (dry) air.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    /// Specific gas constant `R` (J kg⁻¹ K⁻¹).
    pub gas_constant: f64,
    /// Specific heat at constant pressure `c_p` (J kg⁻¹ K⁻¹).
    pub heat_capacity: f64,
}

impl Gas {
    /// Earth's dry air.
    pub const EARTH_AIR: Self = Self {
        gas_constant: 287.04,
        heat_capacity: 1004.64,
    };

    /// `κ = R / c_p`.
    pub fn kappa(&self) -> f64 {
        self.gas_constant / self.heat_capacity
    }

    /// Exner function `Π = (p/p₀)^κ`.
    pub fn exner(&self, p: f64) -> f64 {
        fms_math::pow(p / REFERENCE_PRESSURE, self.kappa())
    }
}

/// The prognostic state. Layer 0 is the top.
#[derive(Clone, Debug, PartialEq)]
pub struct LayeredState {
    /// Surface pressure at cells (Pa).
    pub ps: Vec<f64>,
    /// Normal wind at edges, per layer (m s⁻¹).
    pub u: Vec<Vec<f64>>,
    /// Mass-weighted potential temperature `p_s θ` at cells, per layer (Pa K).
    pub theta_ps: Vec<Vec<f64>>,
    /// Mass-weighted specific humidity `p_s q` at cells, per layer (Pa);
    /// no layers for a dry atmosphere.
    pub q_ps: Vec<Vec<f64>>,
}

impl LayeredState {
    /// A dry state from surface pressure, winds and potential temperatures
    /// (one of each per layer).
    ///
    /// # Panics
    /// If the winds and temperatures have different numbers of layers.
    pub fn new(ps: Vec<f64>, u: Vec<Vec<f64>>, theta: Vec<Vec<f64>>) -> Self {
        assert_eq!(u.len(), theta.len(), "one wind and one θ per layer");
        let theta_ps = theta
            .into_iter()
            .map(|t| t.iter().zip(&ps).map(|(t, p)| t * p).collect())
            .collect();
        Self {
            ps,
            u,
            theta_ps,
            q_ps: Vec::new(),
        }
    }

    /// The state with specific humidity `q` per layer (kg kg⁻¹).
    ///
    /// # Panics
    /// If there isn't one humidity per layer and cell.
    pub fn with_humidity(mut self, q: Vec<Vec<f64>>) -> Self {
        assert_eq!(q.len(), self.layers(), "one humidity per layer");
        for q in &q {
            assert_eq!(q.len(), self.ps.len(), "one humidity per cell");
        }
        self.q_ps = q
            .into_iter()
            .map(|q| q.iter().zip(&self.ps).map(|(q, p)| q * p).collect())
            .collect();
        self
    }

    /// Number of layers.
    pub fn layers(&self) -> usize {
        self.u.len()
    }

    /// Whether the state carries humidity.
    pub fn is_moist(&self) -> bool {
        !self.q_ps.is_empty()
    }

    /// Specific humidity of layer `k` (kg kg⁻¹).
    ///
    /// # Panics
    /// If the state is dry.
    pub fn humidity(&self, k: usize) -> Vec<f64> {
        self.q_ps[k]
            .iter()
            .zip(&self.ps)
            .map(|(q, p)| q / p)
            .collect()
    }

    /// The same state without humidity.
    pub fn dry(&self) -> Self {
        Self {
            ps: self.ps.clone(),
            u: self.u.clone(),
            theta_ps: self.theta_ps.clone(),
            q_ps: Vec::new(),
        }
    }

    /// Potential temperature of layer `k` (K).
    pub fn theta(&self, k: usize) -> Vec<f64> {
        self.theta_ps[k]
            .iter()
            .zip(&self.ps)
            .map(|(t, p)| t / p)
            .collect()
    }

    /// A dry state of zeros.
    pub(crate) fn dry_zeros(layers: usize, n_cells: usize, n_edges: usize) -> Self {
        Self {
            ps: vec![0.0; n_cells],
            u: vec![vec![0.0; n_edges]; layers],
            theta_ps: vec![vec![0.0; n_cells]; layers],
            q_ps: Vec::new(),
        }
    }

    /// Zeros shaped like `like` (moist if it is).
    pub(crate) fn zeros_like(like: &Self) -> Self {
        let z = |v: &Vec<Vec<f64>>| v.iter().map(|x| vec![0.0; x.len()]).collect();
        Self {
            ps: vec![0.0; like.ps.len()],
            u: z(&like.u),
            theta_ps: z(&like.theta_ps),
            q_ps: z(&like.q_ps),
        }
    }

    /// Every field: `p_s`, then the winds, `Θ` and `Q` of each layer.
    pub(crate) fn parts(&self) -> Vec<&[f64]> {
        let mut parts: Vec<&[f64]> = vec![&self.ps];
        parts.extend(self.u.iter().map(Vec::as_slice));
        parts.extend(self.theta_ps.iter().map(Vec::as_slice));
        parts.extend(self.q_ps.iter().map(Vec::as_slice));
        parts
    }

    /// [`parts`](Self::parts), mutably.
    pub(crate) fn parts_mut(&mut self) -> Vec<&mut [f64]> {
        let mut parts: Vec<&mut [f64]> = vec![&mut self.ps];
        parts.extend(self.u.iter_mut().map(Vec::as_mut_slice));
        parts.extend(self.theta_ps.iter_mut().map(Vec::as_mut_slice));
        parts.extend(self.q_ps.iter_mut().map(Vec::as_mut_slice));
        parts
    }

    /// `f` on every field in [`parts_mut`](Self::parts_mut)'s order,
    /// without collecting them.
    pub(crate) fn for_each_part_mut(&mut self, mut f: impl FnMut(&mut [f64])) {
        f(&mut self.ps);
        for x in self
            .u
            .iter_mut()
            .chain(&mut self.theta_ps)
            .chain(&mut self.q_ps)
        {
            f(x);
        }
    }

    /// `f` on each field and `other`'s field of the same kind and layer, in
    /// [`parts_mut`](Self::parts_mut)'s order, as far as both have it.
    pub(crate) fn zip_parts_mut(&mut self, other: &Self, mut f: impl FnMut(&mut [f64], &[f64])) {
        f(&mut self.ps, &other.ps);
        for (x, y) in self.u.iter_mut().zip(&other.u) {
            f(x, y);
        }
        for (x, y) in self.theta_ps.iter_mut().zip(&other.theta_ps) {
            f(x, y);
        }
        for (x, y) in self.q_ps.iter_mut().zip(&other.q_ps) {
            f(x, y);
        }
    }

    /// `f` on each field and `other`'s field of the same kind and layer, as
    /// [`zip_parts_mut`](Self::zip_parts_mut), with the fields side by side.
    pub(crate) fn par_zip_parts_mut(
        &mut self,
        other: &Self,
        f: impl Fn(&mut [f64], &[f64]) + Sync + Send,
    ) {
        let layers = |x: &mut Vec<Vec<f64>>, y: &Vec<Vec<f64>>| {
            x.par_iter_mut().zip(y).for_each(|(x, y)| f(x, y));
        };
        rayon::join(
            || f(&mut self.ps, &other.ps),
            || {
                rayon::join(
                    || layers(&mut self.u, &other.u),
                    || {
                        rayon::join(
                            || layers(&mut self.theta_ps, &other.theta_ps),
                            || layers(&mut self.q_ps, &other.q_ps),
                        )
                    },
                )
            },
        );
    }

    /// `self = base + a · tendency`.
    fn set_axpy(&mut self, base: &Self, a: f64, tendency: &Self) {
        for ((out, x), y) in self
            .parts_mut()
            .into_iter()
            .zip(base.parts())
            .zip(tendency.parts())
        {
            out.par_iter_mut()
                .with_min_len(MIN_CHUNK)
                .zip(x)
                .zip(y)
                .for_each(|((o, &x), &y)| *o = x + a * y);
        }
    }
}

/// Linear gravity-wave terms about a resting, flat reference state, in the
/// variables `y = (p_s', θ₀', …, θ_{N−1}')` and layer divergences
/// `δ = (δ₀, …, δ_{N−1})`: `∂y/∂t = B δ` and `∂uₖ/∂t = −∇(J y)ₖ`. Their
/// product `A = J B` is the gravity-wave matrix.
#[derive(Clone, Debug, PartialEq)]
pub struct Linearization {
    /// `J` (`N × (N+1)`): rows `Mₖ`, columns `(p_s', θ₀', …)`, where
    /// `Mₖ = Φₖ + c_p θ̄ₖ Pₖ` is the layer's pressure-gradient potential.
    pub j: Vec<Vec<f64>>,
    /// `B` (`(N+1) × N`): rows `(p_s', θ₀', …)`, columns `(δ₀, …)`.
    pub b: Vec<Vec<f64>>,
}

/// How long each part of [`LayeredModel::step_tendencies`] took. The
/// forcing ran beside the dynamics and then the hyperdiffusion.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TendencyTimes {
    /// The forcing's tendency and energy rate; `None` without forcing.
    pub physics: Option<Duration>,
    /// The adiabatic dynamics' tendency.
    pub dynamics: Duration,
    /// The hyperdiffusion's tendency and energy rate; `None` without
    /// hyperdiffusion.
    pub hyperdiffusion: Option<Duration>,
}

/// Global integrals for checking conservation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LayeredDiagnostics {
    /// Total mass `Σ Aᵢ p_s / g` (kg).
    pub mass: f64,
    /// Total mass-weighted potential temperature `Σₖ Σ Aᵢ δpₖ θₖ / g` (kg K).
    pub theta: f64,
    /// Total kinetic energy (J).
    pub kinetic_energy: f64,
    /// Total energy: kinetic + enthalpy + surface potential (J). Conserved by
    /// the spatial scheme.
    pub energy: f64,
    /// Total water vapour `Σₖ Σ Aᵢ δσₖ Qₖ / g` (kg; 0 when dry).
    pub water: f64,
}

/// The adiabatic dynamics' change of the lowest layer's θ at one cell, split
/// into its parts ([`LayeredModel::bottom_layer_advection`]): each is
/// `δσ_L p_s ∂θ_L/∂t` (Pa K s⁻¹), and their sum is the core's
/// `δσ_L (∂Θ_L/∂t − θ_L ∂p_s/∂t)`. Times `c_p P_L / g` each is a heating of
/// the layer in W m⁻².
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BottomLayerAdvection {
    /// The advective part of the flux-form horizontal term,
    /// `−∇·(F_L θ_L,ₑ) + θ_L D_L`.
    pub horizontal: f64,
    /// The vertical term, `W_{L−1} (θ̂_{L−1} − θ_L)`: what the mass crossing
    /// the layer's top carries at the interface value `θ̂_{L−1}`, less the
    /// layer's own θ.
    pub vertical: f64,
    /// The mass flux across the layer's top, `W_{L−1} = p_s σ̇` (Pa s⁻¹,
    /// downward positive).
    pub mass_flux: f64,
}

/// Diagnostic fields for one layer.
#[derive(Clone, Debug, Default)]
struct LayerWork {
    dp_edge: Vec<f64>,
    flux: Vec<f64>,
    divergence: Vec<f64>,
    theta: Vec<f64>,
    theta_edge: Vec<f64>,
    bernoulli: Vec<f64>,
    q_vertex: Vec<f64>,
    q_edge: Vec<f64>,
    cell_scratch: Vec<f64>,
    edge_scratch: Vec<f64>,
}

#[derive(Clone, Debug, Default)]
struct Work {
    layers: Vec<LayerWork>,
    /// `p_s σ̇` at each interface (cells and edges), and `θ̂` there.
    w: Vec<Vec<f64>>,
    w_edge: Vec<Vec<f64>>,
    theta_interface: Vec<Vec<f64>>,
    /// Per cell, every layer's Exner function then geopotential.
    column: Vec<f64>,
    edge_scratch: Vec<f64>,
}

/// The layered dry dynamical core on one mesh.
pub struct LayeredModel<'a> {
    ops: Operators<'a>,
    gravity: f64,
    gas: Gas,
    levels: Levels,
    /// Coriolis parameter at vertices (s⁻¹).
    coriolis: Vec<f64>,
    /// Surface geopotential `g · z_s` at cells (m² s⁻²).
    surface_geopotential: Vec<f64>,
    /// Edge areas `Aₑ` (m²), for the energy rates.
    edge_areas: Vec<f64>,
    work: Work,
    /// The old level's layer Exner functions (`n` per cell), for
    /// [`step_tendencies`](Self::step_tendencies).
    old_exner: Vec<f64>,
    stages: [LayeredState; 4],
    stage_state: LayeredState,
    diffusion: Option<Hyperdiffusion>,
    forcing: Option<Box<dyn Forcing + 'a>>,
    /// Profile within the layers that sets humidity at the interfaces.
    humidity_profile: RadiationParams,
    /// Whether diffusion returns lost kinetic energy as heat.
    heat_dissipation: bool,
}

impl<'a> LayeredModel<'a> {
    /// A model with gravity (m s⁻²), gas constants, vertical `levels`,
    /// Coriolis parameter at vertices (s⁻¹) and surface geopotential at
    /// cells (m² s⁻²).
    ///
    /// # Panics
    /// If field lengths don't match the mesh.
    pub fn new(
        ops: Operators<'a>,
        gravity: f64,
        gas: Gas,
        levels: Levels,
        coriolis: Vec<f64>,
        surface_geopotential: Vec<f64>,
    ) -> Self {
        let m = ops.mesh();
        let (nc, ne, nv) = (m.n_cells(), m.n_edges(), m.n_vertices());
        assert_eq!(coriolis.len(), nv, "one Coriolis value per vertex");
        assert_eq!(surface_geopotential.len(), nc, "one geopotential per cell");
        let n = levels.count();
        let layer = || LayerWork {
            dp_edge: vec![0.0; ne],
            flux: vec![0.0; ne],
            divergence: vec![0.0; nc],
            theta: vec![0.0; nc],
            theta_edge: vec![0.0; ne],
            bernoulli: vec![0.0; nc],
            q_vertex: vec![0.0; nv],
            q_edge: vec![0.0; ne],
            cell_scratch: vec![0.0; nc],
            edge_scratch: vec![0.0; ne],
        };
        Self {
            ops,
            gravity,
            gas,
            levels,
            coriolis,
            surface_geopotential,
            edge_areas: ops.edge_areas(),
            old_exner: vec![0.0; n * nc],
            work: Work {
                layers: (0..n).map(|_| layer()).collect(),
                w: vec![vec![0.0; nc]; n - 1],
                w_edge: vec![vec![0.0; ne]; n - 1],
                theta_interface: vec![vec![0.0; nc]; n - 1],
                column: vec![0.0; 2 * n * nc],
                edge_scratch: vec![0.0; ne],
            },
            stages: std::array::from_fn(|_| LayeredState::dry_zeros(n, nc, ne)),
            stage_state: LayeredState::dry_zeros(n, nc, ne),
            diffusion: None,
            forcing: None,
            humidity_profile: RadiationParams::default(),
            heat_dissipation: false,
        }
    }

    /// The model with humidity profiles within the layers following the
    /// radiation's (its lapse rate and humidity shape): use the forcing's
    /// radiation parameters. Default: [`RadiationParams::default`].
    pub fn with_humidity_profile(mut self, radiation: RadiationParams) -> Self {
        self.humidity_profile = radiation;
        self
    }

    fn parameters(&self) -> Parameters<'_, 'a> {
        Parameters {
            ops: &self.ops,
            gas: self.gas,
            levels: &self.levels,
            gravity: self.gravity,
            coriolis: &self.coriolis,
            surface_geopotential: &self.surface_geopotential,
            humidity_profile: &self.humidity_profile,
            edge_areas: &self.edge_areas,
        }
    }

    /// Per interface and cell: humidity at the interface relative to each
    /// adjacent layer's mean (`[upper layer at its bottom, lower layer at
    /// its top]`; [`crate::radiation::interface_humidity_ratios`]).
    pub fn interface_ratios(&self, state: &LayeredState) -> Vec<[Vec<f64>; 2]> {
        interface_ratios(&self.parameters(), state)
    }

    /// [`interface_ratios`](Self::interface_ratios) of the state the last
    /// [`step_tendencies`](Self::step_tendencies) or
    /// [`tendency`](Self::tendency) took its dynamics tendency of, with the
    /// Exner functions that computed (the same values, without computing
    /// them again), into `out` (`N − 1` interfaces), with `cells`
    /// (`2 (N − 1)` per cell) as scratch.
    pub(crate) fn interface_ratios_of_tendency_state(
        &self,
        state: &LayeredState,
        cells: &mut [f64],
        out: &mut [[Vec<f64>; 2]],
    ) {
        interface_ratios_into(
            &self.parameters(),
            state,
            Some(&self.work.column),
            cells,
            out,
        );
    }

    /// The model with hyperdiffusion ([`crate::diffusion`]). Without it the
    /// core is inviscid and collapses to the grid scale once eddies mature.
    pub fn with_hyperdiffusion(mut self, options: HyperdiffusionOptions) -> Self {
        let mut diffusion = Hyperdiffusion::new(&self.ops, options);
        if self.heat_dissipation {
            diffusion.set_heating(Some(self.kinetic_heating()));
        }
        self.diffusion = Some(diffusion);
        self
    }

    /// The model with the kinetic energy hyperdiffusion removes returned as
    /// heat where it is lost ([`crate::dissipation`]), so it conserves total
    /// energy. Off by default (Held–Suarez leaves it out).
    pub fn with_dissipative_heating(mut self) -> Self {
        self.heat_dissipation = true;
        let heating = self.kinetic_heating();
        if let Some(d) = &mut self.diffusion {
            d.set_heating(Some(heating));
        }
        self
    }

    /// A [`KineticHeating`] for this model's mesh, gas and layers.
    pub fn kinetic_heating(&self) -> KineticHeating {
        KineticHeating::new(&self.ops, self.gas, self.levels.clone())
    }

    /// The hyperdiffusion, if any.
    pub fn hyperdiffusion(&self) -> Option<&Hyperdiffusion> {
        self.diffusion.as_ref()
    }

    /// The model with external forcing ([`crate::forcing`]), e.g.
    /// [`crate::HeldSuarez`].
    pub fn with_forcing(mut self, forcing: Box<dyn Forcing + 'a>) -> Self {
        self.forcing = Some(forcing);
        self
    }

    /// Whether the model has external forcing.
    pub fn has_forcing(&self) -> bool {
        self.forcing.is_some()
    }

    /// The external forcing, if any.
    pub fn forcing(&self) -> Option<&(dyn Forcing + 'a)> {
        self.forcing.as_deref()
    }

    /// The external forcing, if any, to change (for loading a restart).
    pub(crate) fn forcing_mut(&mut self) -> Option<&mut (dyn Forcing + 'a)> {
        self.forcing.as_deref_mut()
    }

    /// Tell the forcing a step of `dt` seconds has completed with `state`
    /// ([`Forcing::advance`]). The steppers call this; call it yourself only
    /// when stepping by other means.
    pub fn advance_forcing(&mut self, state: &LayeredState, dt: f64) {
        if let Some(f) = &mut self.forcing {
            f.advance(state, dt);
        }
    }

    /// The operators.
    pub fn operators(&self) -> &Operators<'a> {
        &self.ops
    }

    /// Gas constants.
    pub fn gas(&self) -> Gas {
        self.gas
    }

    /// Gravity (m s⁻²).
    pub fn gravity(&self) -> f64 {
        self.gravity
    }

    /// The vertical levels.
    pub fn levels(&self) -> &Levels {
        &self.levels
    }

    /// Number of layers.
    pub fn layers(&self) -> usize {
        self.levels.count()
    }

    /// Coriolis parameter at vertices (s⁻¹).
    pub fn coriolis(&self) -> &[f64] {
        &self.coriolis
    }

    /// Surface geopotential at cells (m² s⁻²).
    pub fn surface_geopotential(&self) -> &[f64] {
        &self.surface_geopotential
    }

    /// Layer pressure-thickness fractions `δσₖ`.
    pub fn dsigma(&self) -> &[f64] {
        self.levels.dsigma()
    }

    /// Layer Exner functions `Pₖ` for surface pressure `ps`.
    pub fn layer_exner(&self, ps: f64) -> Vec<f64> {
        self.levels.layer_exner(self.gas, ps)
    }

    /// Layer geopotentials `Φₖ` (m² s⁻²) for one column with surface
    /// pressure `ps`, layer potential temperatures `theta` and surface
    /// geopotential `phi_s`.
    pub fn geopotentials_at(&self, ps: f64, theta: &[f64], phi_s: f64) -> Vec<f64> {
        let exner = self.layer_exner(ps);
        let mut phi = vec![0.0; self.layers()];
        geopotentials(self.gas, &self.levels, theta, &exner, phi_s, &mut phi);
        phi
    }

    /// The vertical-structure matrix of linear gravity waves about a resting,
    /// flat state with surface pressure `ps` and layer potential temperatures
    /// `theta`: `∂²δ/∂t² = −∇²(A δ)` for the layer divergences `δ`.
    ///
    /// `A = J B`, where `B` gives the tendencies of `(p_s', θₖ')` from the
    /// divergences (linearized continuity, thermodynamics and interface
    /// fluxes) and `J` the change of each layer's pressure-gradient
    /// potential `Mₖ = Φₖ + c_p θ̄ₖ Pₖ`. Its eigenvalues are `−c²` of the
    /// external and internal modes ([`LayeredModel::gravity_wave_speeds`]);
    /// the semi-implicit scheme treats exactly these terms implicitly.
    pub fn gravity_wave_matrix(&self, ps: f64, theta: &[f64]) -> Vec<Vec<f64>> {
        let Linearization { j, b } = self.linearization(ps, theta);
        let n = self.layers();
        (0..n)
            .map(|r| {
                (0..n)
                    .map(|c| (0..=n).map(|i| j[r][i] * b[i][c]).sum())
                    .collect()
            })
            .collect()
    }

    /// The linear gravity-wave terms about a resting, flat state with surface
    /// pressure `ps` and layer potential temperatures `theta` (see
    /// [`Linearization`]).
    pub fn linearization(&self, ps: f64, theta: &[f64]) -> Linearization {
        let n = self.layers();
        let ds = self.dsigma();
        let sigma = self.levels.interior();
        // The interface mass flux per unit p̄ from each layer's divergence:
        // Wⱼ/p̄ = Σₗ m[j][l] δₗ.
        let m: Vec<Vec<f64>> = sigma
            .iter()
            .enumerate()
            .map(|(j, &s)| {
                (0..n)
                    .map(|l| if l > j { s * ds[l] } else { -(1.0 - s) * ds[l] })
                    .collect()
            })
            .collect();
        let th_hat: Vec<f64> = (0..n - 1)
            .map(|j| 0.5 * (theta[j] + theta[j + 1]))
            .collect();
        // Continuity: ∂p_s/∂t = −p̄ Σ δσₗ δₗ. Thermodynamics, in advective
        // form (continuity removed): ∂θₖ'/∂t = −[W_{k−1} (θₖ − θ̂_{k−1})
        // + Wₖ (θ̂ₖ − θₖ)] / (δσₖ p̄).
        let mut b = vec![vec![0.0; n]; n + 1];
        for l in 0..n {
            b[0][l] = -ps * ds[l];
        }
        for k in 0..n {
            for l in 0..n {
                let mut v = 0.0;
                if k > 0 {
                    v += (theta[k] - th_hat[k - 1]) * m[k - 1][l];
                }
                if k + 1 < n {
                    v += (th_hat[k] - theta[k]) * m[k][l];
                }
                b[k + 1][l] = -v / ds[k];
            }
        }
        // J by central differences of Mₖ = Φₖ + c_p θ̄ₖ Pₖ (θ̄ frozen in the
        // second term, as in the pressure-gradient force).
        let cp = self.gas.heat_capacity;
        let potential = |ps: f64, th: &[f64]| -> Vec<f64> {
            let phi = self.geopotentials_at(ps, th, 0.0);
            let exner = self.layer_exner(ps);
            (0..n).map(|k| phi[k] + cp * theta[k] * exner[k]).collect()
        };
        let (ep, et) = (1.0e-5 * ps.abs().max(1.0), 1.0e-3);
        let mut j = vec![vec![0.0; n + 1]; n];
        let (hi, lo) = (potential(ps + ep, theta), potential(ps - ep, theta));
        for k in 0..n {
            j[k][0] = (hi[k] - lo[k]) / (2.0 * ep);
        }
        for l in 0..n {
            let (mut up, mut down) = (theta.to_vec(), theta.to_vec());
            up[l] += et;
            down[l] -= et;
            let (hi, lo) = (potential(ps, &up), potential(ps, &down));
            for k in 0..n {
                j[k][1 + l] = (hi[k] - lo[k]) / (2.0 * et);
            }
        }
        Linearization { j, b }
    }

    /// Phase speeds (m s⁻¹) of linear gravity waves about a resting, flat
    /// state, fastest (external) first: `c² = −eigenvalues` of
    /// [`LayeredModel::gravity_wave_matrix`].
    pub fn gravity_wave_speeds(&self, ps: f64, theta: &[f64]) -> Vec<f64> {
        Eigen::of(&self.gravity_wave_matrix(ps, theta))
            .values
            .iter()
            .map(|l| (-l).max(0.0).sqrt())
            .collect()
    }

    /// Geopotential of each layer (m² s⁻²) at every cell.
    // Cells and layers index several arrays together.
    #[allow(clippy::needless_range_loop)]
    pub fn geopotential(&self, state: &LayeredState) -> Vec<Vec<f64>> {
        let n = self.layers();
        let mut phi = vec![vec![0.0; state.ps.len()]; n];
        let (mut exner, mut theta, mut out) =
            ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
        for i in 0..state.ps.len() {
            let ps = state.ps[i];
            self.levels.layer_exner_into(self.gas, ps, &mut exner[..n]);
            for k in 0..n {
                theta[k] = state.theta_ps[k][i] / ps;
            }
            geopotentials(
                self.gas,
                &self.levels,
                &theta[..n],
                &exner[..n],
                self.surface_geopotential[i],
                &mut out[..n],
            );
            for k in 0..n {
                phi[k][i] = out[k];
            }
        }
        phi
    }

    /// The lowest layer's θ tendency from the adiabatic dynamics at `cell`,
    /// split into horizontal and vertical advection, from that cell's
    /// neighbourhood alone: for a diagnostic of a few cells. Each part is
    /// formed as [`tendency`](Self::tendency) forms it, with the same edge
    /// values `θₑ` and `p_s,ₑ` and the same interface `θ̂`, so their sum is
    /// its `δσ_L (∂Θ_L/∂t − θ_L ∂p_s/∂t)` to round-off.
    ///
    /// # Panics
    /// With fewer than two layers.
    pub fn bottom_layer_advection(
        &self,
        state: &LayeredState,
        cell: usize,
    ) -> BottomLayerAdvection {
        let n = self.layers();
        assert!(n >= 2, "the lowest layer's top is an interior interface");
        let (ops, ds) = (&self.ops, self.levels.dsigma());
        let lowest = n - 1;
        let sigma = self.levels.interior()[lowest - 1];
        let theta = |k: usize, c: usize| state.theta_ps[k][c] / state.ps[c];
        let flux = |k: usize, e: usize| layer_flux(ops, ds, state, k, e);
        let below = ops.divergence_at(cell, |e| flux(lowest, e));
        let w = bottom_interface_mass_flux(ops, ds, sigma, state, cell);
        let theta_hat = 0.5 * (theta(lowest - 1, cell) + theta(lowest, cell));
        let advected = ops.divergence_at(cell, |e| {
            flux(lowest, e) * ops.cell_to_edge_at(e, |c| theta(lowest, c))
        });
        let own = theta(lowest, cell);
        BottomLayerAdvection {
            horizontal: -advected + own * below,
            vertical: w * (theta_hat - own),
            mass_flux: w,
        }
    }

    /// Adiabatic, inviscid time tendencies of `state` into `out` (no
    /// diffusion: see [`diffusion_tendency`](Self::diffusion_tendency)).
    pub fn tendency(&mut self, state: &LayeredState, out: &mut LayeredState) {
        let params = Parameters {
            ops: &self.ops,
            gas: self.gas,
            levels: &self.levels,
            gravity: self.gravity,
            coriolis: &self.coriolis,
            surface_geopotential: &self.surface_geopotential,
            humidity_profile: &self.humidity_profile,
            edge_areas: &self.edge_areas,
        };
        compute_tendency(params, &mut self.work, state, out);
    }

    /// Hyperdiffusion tendencies of `state` into `out` (zero without
    /// hyperdiffusion; `out.ps` is always zero).
    pub fn diffusion_tendency(&mut self, state: &LayeredState, out: &mut LayeredState) {
        for x in out.parts_mut() {
            x.fill(0.0);
        }
        if let Some(d) = &mut self.diffusion {
            d.add_tendency(&self.ops, state, out);
        }
    }

    /// Forcing tendencies of `state` into `out` (zero without forcing;
    /// `out.ps` is always zero).
    pub fn forcing_tendency(&mut self, state: &LayeredState, out: &mut LayeredState) {
        for x in out.parts_mut() {
            x.fill(0.0);
        }
        if let Some(f) = &mut self.forcing {
            f.add_tendency(state, out);
        }
    }

    /// Rate of change of total energy (W) caused by a tendency of the winds
    /// and `Θ` at fixed surface pressure, such as
    /// [`diffusion_tendency`](Self::diffusion_tendency): the exact derivative
    /// of the energy in [`diagnostics`](Self::diagnostics) along it, split
    /// into the part through the winds and the part through `Θ`.
    /// `tendency.ps` is ignored.
    pub fn energy_tendency(&self, state: &LayeredState, tendency: &LayeredState) -> EnergyTerms {
        let params = self.parameters();
        let mut exner = vec![0.0; self.layers() * state.ps.len()];
        layer_exners(&params, &state.ps, &mut exner);
        energy_rate(&params, state, &exner, tendency)
    }

    /// The step's three tendencies at once, computed side by side:
    /// [`tendency`](Self::tendency) of `now` into `out`, and, where the
    /// model has them, the diffusion and forcing tendencies of `old` into
    /// `diffusion` and `forcing` (as
    /// [`diffusion_tendency`](Self::diffusion_tendency) and
    /// [`forcing_tendency`](Self::forcing_tendency); otherwise untouched),
    /// each with its [`energy_tendency`](Self::energy_tendency). Returns the
    /// diffusion's and the forcing's energy rates, and how long each part
    /// took.
    pub fn step_tendencies(
        &mut self,
        now: &LayeredState,
        old: &LayeredState,
        out: &mut LayeredState,
        diffusion: &mut LayeredState,
        forcing: &mut LayeredState,
    ) -> (Option<EnergyTerms>, Option<EnergyTerms>, TendencyTimes) {
        let params = Parameters {
            ops: &self.ops,
            gas: self.gas,
            levels: &self.levels,
            gravity: self.gravity,
            coriolis: &self.coriolis,
            surface_geopotential: &self.surface_geopotential,
            humidity_profile: &self.humidity_profile,
            edge_areas: &self.edge_areas,
        };
        let (work, diffuser, forcer) = (&mut self.work, &mut self.diffusion, &mut self.forcing);
        // The old level's Exner functions, once for both energy rates and
        // the dissipative heating.
        if diffuser.is_some() || forcer.is_some() {
            layer_exners(&params, &old.ps, &mut self.old_exner);
        }
        let old_exner = &self.old_exner;
        // The forcing beside the dynamics and the hyperdiffusion, which run
        // beside each other. This thread takes the forcing; the dynamics'
        // branch is the first job it pushes, so the first thief takes it
        // before any of the forcing's column tasks (measured: the other way
        // round, the dynamics take 4% longer).
        let physics_branch = || {
            let t = Instant::now();
            let rate = forcer.as_mut().map(|f| {
                forcing.for_each_part_mut(|x| x.fill(0.0));
                f.add_tendency(old, forcing);
                energy_rate(&params, old, old_exner, forcing)
            });
            (rate, rate.map(|_| t.elapsed()))
        };
        let dynamics_branch = || {
            let mut dynamics = || {
                let t = Instant::now();
                compute_tendency(params, work, now, out);
                t.elapsed()
            };
            match diffuser.as_mut() {
                None => (dynamics(), (None, None)),
                Some(d) => rayon::join(dynamics, || {
                    let t = Instant::now();
                    diffusion.for_each_part_mut(|x| x.fill(0.0));
                    d.add_tendency_with_exner(params.ops, old, old_exner, diffusion);
                    let rate = energy_rate(&params, old, old_exner, diffusion);
                    (Some(rate), Some(t.elapsed()))
                }),
            }
        };
        let ((forcing_rate, physics), (dynamics, (diffusion_rate, hyperdiffusion))) =
            rayon::join(physics_branch, dynamics_branch);
        let times = TendencyTimes {
            physics,
            dynamics,
            hyperdiffusion,
        };
        (diffusion_rate, forcing_rate, times)
    }

    /// Advance `state` by `dt` seconds with classic fourth-order Runge–Kutta,
    /// including hyperdiffusion and forcing (and [`Forcing::advance`] at the
    /// end).
    pub fn step(&mut self, state: &mut LayeredState, dt: f64) {
        if self.stage_state.is_moist() != state.is_moist() {
            self.stages = std::array::from_fn(|_| LayeredState::zeros_like(state));
            self.stage_state = LayeredState::zeros_like(state);
        }
        let Self {
            ops,
            gas,
            levels,
            gravity,
            coriolis,
            surface_geopotential,
            edge_areas,
            work,
            old_exner: _,
            stages,
            stage_state,
            diffusion,
            forcing,
            humidity_profile,
            heat_dissipation: _,
        } = self;
        let params = Parameters {
            ops,
            gas: *gas,
            levels,
            gravity: *gravity,
            coriolis,
            surface_geopotential,
            humidity_profile,
            edge_areas,
        };
        let mut full = |x: &LayeredState, out: &mut LayeredState| {
            compute_tendency(params, work, x, out);
            if let Some(d) = diffusion.as_mut() {
                d.add_tendency(ops, x, out);
            }
            if let Some(f) = forcing.as_mut() {
                f.add_tendency(x, out);
            }
        };
        let [k1, k2, k3, k4] = stages;
        full(state, k1);
        stage_state.set_axpy(state, 0.5 * dt, k1);
        full(stage_state, k2);
        stage_state.set_axpy(state, 0.5 * dt, k2);
        full(stage_state, k3);
        stage_state.set_axpy(state, dt, k3);
        full(stage_state, k4);
        let tendencies = [k1.parts(), k2.parts(), k3.parts(), k4.parts()];
        for (j, x) in state.parts_mut().into_iter().enumerate() {
            let [a, b, c, d] = [
                tendencies[0][j],
                tendencies[1][j],
                tendencies[2][j],
                tendencies[3][j],
            ];
            x.par_iter_mut()
                .with_min_len(MIN_CHUNK)
                .enumerate()
                .for_each(|(i, x)| *x += dt / 6.0 * (a[i] + 2.0 * b[i] + 2.0 * c[i] + d[i]));
        }
        if let Some(f) = forcing.as_mut() {
            f.advance(state, dt);
        }
    }

    /// Relative vorticity of layer `k` at vertices (s⁻¹).
    pub fn vorticity(&self, state: &LayeredState, k: usize) -> Vec<f64> {
        let mut zeta = vec![0.0; self.ops.mesh().n_vertices()];
        self.ops.curl(&state.u[k], &mut zeta);
        zeta
    }

    /// Mass, θ, kinetic and total energy of `state`.
    pub fn diagnostics(&self, state: &LayeredState) -> LayeredDiagnostics {
        // On a grid whose loops are split, in one piece of work on the pool:
        // its parallel loops then start without a hand-off from the
        // caller's thread each.
        if splits(state.ps.len()) && rayon::current_thread_index().is_none() {
            rayon::scope(|_| self.diagnostics_here(state))
        } else {
            self.diagnostics_here(state)
        }
    }

    /// [`diagnostics`](Self::diagnostics) on this thread.
    fn diagnostics_here(&self, state: &LayeredState) -> LayeredDiagnostics {
        let ops = &self.ops;
        let (m, g) = (ops.mesh(), ops.geometry());
        let r2 = ops.radius() * ops.radius();
        let ds = self.dsigma();
        let n = self.layers();
        let cells = m.n_cells();
        // Per cell and layer, side by side; then the sums, in order.
        let mut theta = vec![vec![0.0; cells]; n];
        let mut kinetic = vec![vec![0.0; cells]; n];
        for (k, (theta, ke)) in theta.iter_mut().zip(&mut kinetic).enumerate() {
            let (theta_ps, ps) = (&state.theta_ps[k], &state.ps);
            for_each_mut(theta, |i, t| *t = theta_ps[i] / ps[i]);
            ops.kinetic_energy(&state.u[k], ke);
        }
        let mut exners = vec![0.0; n * cells];
        let exner_of = |(exner, &ps): (&mut [f64], &f64)| {
            self.levels.layer_exner_into(self.gas, ps, exner);
        };
        if splits(cells) {
            exners
                .par_chunks_mut(n)
                .zip(&state.ps)
                .with_min_len(SPLIT_CHUNK)
                .for_each(exner_of);
        } else {
            exners.chunks_mut(n).zip(&state.ps).for_each(exner_of);
        }
        let (mut mass, mut th, mut ke, mut energy) = (0.0, 0.0, 0.0, 0.0);
        let water = self.water(state);
        for i in 0..cells {
            let a = g.cell_areas[i] * r2 / self.gravity;
            let ps = state.ps[i];
            let exner = &exners[i * n..(i + 1) * n];
            mass += a * ps;
            energy += a * ps * self.surface_geopotential[i];
            for k in 0..n {
                let dp = ds[k] * ps;
                th += a * dp * theta[k][i];
                ke += a * dp * kinetic[k][i];
                energy +=
                    a * dp * (kinetic[k][i] + self.gas.heat_capacity * theta[k][i] * exner[k]);
            }
        }
        LayeredDiagnostics {
            mass,
            theta: th,
            kinetic_energy: ke,
            energy,
            water,
        }
    }

    /// Total water vapour of `state` (kg; 0 when dry).
    pub fn water(&self, state: &LayeredState) -> f64 {
        self.water_tendency(state)
    }

    /// Global integral `Σₖ Σ Aᵢ δσₖ xₖ / g` of a humidity field or tendency
    /// (`x.q_ps`): water in kg, or its rate of change in kg s⁻¹.
    pub fn water_tendency(&self, x: &LayeredState) -> f64 {
        if !x.is_moist() {
            return 0.0;
        }
        (0..x.q_ps.len())
            .map(|k| self.layer_water(k, &x.q_ps[k]))
            .sum()
    }

    /// Layer `k`'s term of [`water_tendency`](Self::water_tendency), of
    /// its humidity field or tendency `q_ps`.
    pub(crate) fn layer_water(&self, k: usize, q_ps: &[f64]) -> f64 {
        let ops = &self.ops;
        let a = &ops.geometry().cell_areas;
        let scale = ops.radius() * ops.radius() / self.gravity;
        self.dsigma()[k] * scale * dot(a, q_ps)
    }

    /// An RK4 time step (s) at Courant number `courant` for the fastest
    /// signal: the external (Lamb) gravity wave plus the wind,
    /// `courant · min dₑ / (max |u| + √(γ R T_max))`.
    pub fn stable_dt(&self, state: &LayeredState, courant: f64) -> f64 {
        let g = self.ops.geometry();
        let min_d = g.dual_edge_lengths.iter().fold(f64::MAX, |a, &b| a.min(b)) * self.ops.radius();
        let max_u = state
            .u
            .iter()
            .flatten()
            .fold(0.0f64, |a, &u| a.max(u.abs()));
        let mut max_t = 0.0f64;
        for (k, theta_ps) in state.theta_ps.iter().enumerate() {
            for (tp, &ps) in theta_ps.iter().zip(&state.ps) {
                max_t = max_t.max(tp / ps * self.layer_exner(ps)[k]);
            }
        }
        let gamma = 1.0 / (1.0 - self.gas.kappa());
        courant * min_d / (max_u + (gamma * self.gas.gas_constant * max_t).sqrt())
    }
}

#[derive(Clone, Copy)]
struct Parameters<'p, 'a> {
    ops: &'p Operators<'a>,
    gas: Gas,
    levels: &'p Levels,
    gravity: f64,
    coriolis: &'p [f64],
    surface_geopotential: &'p [f64],
    humidity_profile: &'p RadiationParams,
    edge_areas: &'p [f64],
}

/// The thickness flux `Fₖ = δσₖ p_s,ₑ uₖ` of layer `k` at edge `e`, formed
/// as [`compute_tendency`] forms it.
fn layer_flux(ops: &Operators, ds: &[f64], state: &LayeredState, k: usize, e: usize) -> f64 {
    ds[k] * ops.cell_to_edge_at(e, |c| state.ps[c]) * state.u[k][e]
}

/// The mass flux across the lowest layer's top at `cell`,
/// `W_{L−1} = p_s σ̇ = σ D_L − (1 − σ) Σ_{k<L} Dₖ` (Pa s⁻¹, downward
/// positive), from that cell's neighbourhood alone: the layers' thicknesses
/// `ds` and the interface `sigma`, with each divergence `Dₖ = ∇·Fₖ` formed
/// and summed in [`compute_tendency`]'s order, so it is the core's `W` to
/// round-off. For [`LayeredModel::bottom_layer_advection`] and the column
/// physics' bound on the transport across the boundary layer's top
/// ([`crate::surface_layer::TopCorrection`]). [`interface_mass_flux`] at
/// the lowest interface, bit for bit.
pub(crate) fn bottom_interface_mass_flux(
    ops: &Operators,
    ds: &[f64],
    sigma: f64,
    state: &LayeredState,
    cell: usize,
) -> f64 {
    interface_mass_flux(ops, ds, sigma, state, ds.len() - 2, cell)
}

/// The mass flux across interface `j` (below layer `j`, at `sigma`) at
/// `cell`, `Wⱼ = p_s σ̇ = σⱼ Σ_{k>j} Dₖ − (1 − σⱼ) Σ_{k≤j} Dₖ` (Pa s⁻¹,
/// downward positive), from that cell's neighbourhood alone: the layers'
/// thicknesses `ds`, with each divergence `Dₖ = ∇·Fₖ` formed and summed in
/// [`compute_tendency`]'s order, so it is the core's `Wⱼ` to round-off.
/// For [`bottom_interface_mass_flux`] and the transport across the top
/// layer's base ([`crate::radiation::TopInterface`]).
///
/// # Panics
/// If `j` is not an interior interface (`j + 1 < ds.len()`).
pub(crate) fn interface_mass_flux(
    ops: &Operators,
    ds: &[f64],
    sigma: f64,
    state: &LayeredState,
    j: usize,
    cell: usize,
) -> f64 {
    let n = ds.len();
    assert!(j + 1 < n, "interface {j} is not between two of {n} layers");
    let divergence = |k: usize| ops.divergence_at(cell, |e| layer_flux(ops, ds, state, k, e));
    let mut above = divergence(0);
    for k in 1..=j {
        above += divergence(k);
    }
    let mut below = divergence(j + 1);
    for k in j + 2..n {
        below += divergence(k);
    }
    sigma * below - (1.0 - sigma) * above
}

/// Layer Exner functions (`n` per cell) for surface pressures `ps`.
fn layer_exners(params: &Parameters, ps: &[f64], out: &mut [f64]) {
    let (gas, levels) = (params.gas, params.levels);
    out.par_chunks_mut(levels.count())
        .with_min_len(EXNER_COLUMNS)
        .zip(ps.par_iter())
        .for_each(|(e, &ps)| levels.layer_exner_into(gas, ps, e));
}

/// [`LayeredModel::energy_tendency`], with the state's layer Exner
/// functions `exner` (`n` per cell).
fn energy_rate(
    params: &Parameters,
    state: &LayeredState,
    exner: &[f64],
    tendency: &LayeredState,
) -> EnergyTerms {
    let Parameters {
        ops,
        gas,
        levels,
        gravity,
        edge_areas,
        ..
    } = *params;
    let r2 = ops.radius() * ops.radius();
    let g = ops.geometry();
    let ds = levels.dsigma();
    let n = levels.count();
    let edges = ops.mesh().edges();
    let cp = gas.heat_capacity;
    let mut terms = [(0.0, 0.0); MAX_LAYERS];
    terms[..n].iter_mut().enumerate().for_each(|(k, terms)| {
        let dsk = ds[k];
        // ∂E/∂uₑ = 2 Aₑ δpₑ uₑ / g, with δpₑ the mean of the two cells.
        let (u, du) = (&state.u[k], &tendency.u[k]);
        let kinetic = sum_of(edges.len(), |e| {
            let [a, b] = edges[e].cells;
            let dp = dsk * (state.ps[a as usize] + state.ps[b as usize]);
            edge_areas[e] * dp * u[e] / gravity * du[e]
        });
        // ∂E/∂Θₖ = Aᵢ δσₖ c_p Πₖ / g.
        let dtheta = &tendency.theta_ps[k];
        let thermal = sum_of(state.ps.len(), |i| {
            g.cell_areas[i] * r2 * dsk * cp * exner[i * n + k] / gravity * dtheta[i]
        });
        *terms = (kinetic, thermal);
    });
    let mut rate = EnergyTerms::default();
    for &(kinetic, thermal) in &terms[..n] {
        rate.kinetic += kinetic;
        rate.thermal += thermal;
    }
    rate
}

/// [`LayeredModel::interface_ratios`].
fn interface_ratios(params: &Parameters, state: &LayeredState) -> Vec<[Vec<f64>; 2]> {
    let (n, nc) = (params.levels.count(), state.ps.len());
    let mut out = vec![[vec![0.0; nc], vec![0.0; nc]]; n - 1];
    let mut cells = vec![0.0; 2 * (n - 1) * nc];
    interface_ratios_into(params, state, None, &mut cells, &mut out);
    out
}

/// [`LayeredModel::interface_ratios`] into `out`, with `cells` (`2 (N − 1)`
/// per cell) as scratch; with `column` (as in [`Work`]), the Exner
/// functions stored there for this state.
fn interface_ratios_into(
    params: &Parameters,
    state: &LayeredState,
    column: Option<&[f64]>,
    cells: &mut [f64],
    out: &mut [[Vec<f64>; 2]],
) {
    let n = params.levels.count();
    let stride = 2 * (n - 1);
    cells
        .par_chunks_mut(stride)
        .with_min_len(MIN_COLUMNS)
        .enumerate()
        .for_each(|(i, c)| {
            let ps = state.ps[i];
            let mut exner = [0.0; MAX_LAYERS];
            match column {
                Some(column) => exner[..n].copy_from_slice(&column[2 * n * i..2 * n * i + n]),
                None => params
                    .levels
                    .layer_exner_into(params.gas, ps, &mut exner[..n]),
            }
            let mut t = [0.0; MAX_LAYERS];
            for k in 0..n {
                t[k] = state.theta_ps[k][i] / ps * exner[k];
            }
            let ratios = interface_humidity_ratios(
                params.humidity_profile,
                params.gas,
                params.levels,
                ps,
                params.gravity,
                &t[..n],
            );
            for (j, r) in ratios.iter().enumerate() {
                c[2 * j] = r[0];
                c[2 * j + 1] = r[1];
            }
        });
    let cells = &*cells;
    for (j, sides) in out.iter_mut().enumerate() {
        for (side, out) in sides.iter_mut().enumerate() {
            for_each_mut(out, |i, x| *x = cells[i * stride + 2 * j + side]);
        }
    }
}

/// Layer geopotentials `Φₖ` at one cell (see the module docs), from layer
/// potential temperatures `theta` and Exner functions `exner`, into `out`.
fn geopotentials(
    gas: Gas,
    levels: &Levels,
    theta: &[f64],
    exner: &[f64],
    phi_s: f64,
    out: &mut [f64],
) {
    let n = levels.count();
    let ds = levels.dsigma();
    let cp = gas.heat_capacity;
    // X = c_p κ Σ δσₖ θₖ Pₖ.
    let mut sum = 0.0;
    for k in 0..n {
        sum += ds[k] * theta[k] * exner[k];
    }
    let x = cp * gas.kappa() * sum;
    // Offsets above the lowest layer: cₖ = Φₖ − Φ_{N−1}, from the
    // hydrostatic jumps across the interfaces below k.
    let mut offset = [0.0; MAX_LAYERS];
    for j in (0..n - 1).rev() {
        let theta_hat = 0.5 * (theta[j] + theta[j + 1]);
        let jump = cp * theta_hat * (exner[j + 1] - exner[j]);
        offset[j] = offset[j + 1] + jump;
    }
    // The lowest layer from the mass-weighted mean: Σ δσₖ Φₖ = Φ_s + X.
    let mut mean_offset = 0.0;
    for k in 0..n {
        mean_offset += ds[k] * offset[k];
    }
    let lowest = phi_s + x - mean_offset;
    for k in 0..n {
        out[k] = lowest + offset[k];
    }
}

// Layers index several per-layer arrays together.
#[allow(clippy::needless_range_loop)]
fn compute_tendency(
    params: Parameters,
    work: &mut Work,
    state: &LayeredState,
    out: &mut LayeredState,
) {
    let Parameters {
        ops,
        gas,
        levels,
        coriolis,
        surface_geopotential,
        ..
    } = params;
    let n = levels.count();
    let ds = levels.dsigma();
    let sigma = levels.interior();
    let cp = gas.heat_capacity;
    let Work {
        layers,
        w,
        w_edge,
        theta_interface,
        column,
        edge_scratch,
    } = work;

    // Thickness fluxes, divergence and θ per layer; beside them, each
    // column's Exner functions and geopotentials, which need every layer's
    // θ (taken from Θ/p_s, as the layers' own are).
    ops.cell_to_edge(&state.ps, edge_scratch);
    {
        let ps_edge = &*edge_scratch;
        rayon::join(
            || {
                layers.par_iter_mut().enumerate().for_each(|(k, l)| {
                    for_each_mut2(&mut l.dp_edge, &mut l.flux, |e, d, f| {
                        *d = ds[k] * ps_edge[e];
                        *f = *d * state.u[k][e];
                    });
                    ops.divergence(&l.flux, &mut l.divergence);
                    for_each_mut(&mut l.theta, |i, t| {
                        *t = state.theta_ps[k][i] / state.ps[i];
                    });
                });
            },
            || {
                column
                    .par_chunks_mut(2 * n)
                    .with_min_len(EXNER_COLUMNS)
                    .enumerate()
                    .for_each(|(i, c)| {
                        let (exner, phi) = c.split_at_mut(n);
                        levels.layer_exner_into(gas, state.ps[i], exner);
                        let mut theta = [0.0; MAX_LAYERS];
                        for k in 0..n {
                            theta[k] = state.theta_ps[k][i] / state.ps[i];
                        }
                        geopotentials(
                            gas,
                            levels,
                            &theta[..n],
                            exner,
                            surface_geopotential[i],
                            phi,
                        );
                    });
            },
        );
    }

    // Interface mass fluxes Wⱼ = σⱼ Σ_{k>j} Dₖ − (1 − σⱼ) Σ_{k≤j} Dₖ, and θ̂ⱼ;
    // the surface pressure. Cheap, and they need every layer: on this
    // thread.
    let layers_now = &*layers;
    for j in 0..n - 1 {
        let s = sigma[j];
        for_each_mut2(&mut w[j], &mut theta_interface[j], |i, w, t| {
            let mut above = layers_now[0].divergence[i];
            for l in &layers_now[1..=j] {
                above += l.divergence[i];
            }
            let mut below = layers_now[j + 1].divergence[i];
            for l in &layers_now[j + 2..] {
                below += l.divergence[i];
            }
            *w = s * below - (1.0 - s) * above;
            *t = 0.5 * (layers_now[j].theta[i] + layers_now[j + 1].theta[i]);
        });
        ops.cell_to_edge(&w[j], &mut w_edge[j]);
    }
    for_each_mut(&mut out.ps, |i, d| {
        let mut total = layers_now[0].divergence[i];
        for l in &layers_now[1..] {
            total += l.divergence[i];
        }
        *d = -total;
    });

    // Humidity (only where both the state and the output carry it): its
    // value per layer and q̂ⱼ, the mean of the two layers' profiles at the
    // interface.
    let moist = state.is_moist() && out.is_moist();
    let humidity = moist.then(|| {
        let ratio = interface_ratios(&params, state);
        let q: Vec<Vec<f64>> = (0..n)
            .map(|k| {
                state.q_ps[k]
                    .par_iter()
                    .with_min_len(MIN_CHUNK)
                    .zip(state.ps.par_iter())
                    .map(|(q, p)| q / p)
                    .collect()
            })
            .collect();
        let q_hat: Vec<Vec<f64>> = (0..n - 1)
            .map(|j| {
                let (q, r) = (&q, &ratio[j]);
                (0..state.ps.len())
                    .into_par_iter()
                    .with_min_len(MIN_CHUNK)
                    .map(|i| 0.5 * (r[0][i] * q[j][i] + r[1][i] * q[j + 1][i]))
                    .collect()
            })
            .collect();
        (q, q_hat)
    });
    let mut out_q: [Option<&mut Vec<f64>>; MAX_LAYERS] = {
        let mut q = out.q_ps.iter_mut().filter(|_| moist);
        std::array::from_fn(|_| q.next())
    };

    // Per layer, everything else: θ (and Q), then the winds.
    let (w, theta_interface, w_edge, column) = (&*w, &*theta_interface, &*w_edge, &*column);
    let humidity = humidity.as_ref();
    layers
        .par_iter_mut()
        .zip(out.theta_ps.par_iter_mut())
        .zip(out.u.par_iter_mut())
        .zip(out_q[..n].par_iter_mut())
        .enumerate()
        .for_each(|(k, (((l, out_theta), out_u), out_q))| {
            // Each column's Exner function and geopotential in this layer.
            let exner = |i: usize| column[2 * n * i + k];
            // Thermodynamics: δσₖ ∂Θₖ/∂t = −∇·(Fₖ θₖ,ₑ) + W_{k−1} θ̂_{k−1} − Wₖ θ̂ₖ.
            {
                let (theta, flux) = (&l.theta, &l.flux);
                for_each_mut2(&mut l.theta_edge, &mut l.edge_scratch, |e, t, f| {
                    *t = ops.cell_to_edge_at(e, |c| theta[c]);
                    *f = flux[e] * *t;
                });
            }
            {
                let theta_flux = &l.edge_scratch;
                for_each_mut(out_theta, |i, d| {
                    let divergence = ops.divergence_at(i, |e| theta_flux[e]);
                    let mut vertical = 0.0;
                    if k > 0 {
                        vertical += w[k - 1][i] * theta_interface[k - 1][i];
                    }
                    if k + 1 < n {
                        vertical -= w[k][i] * theta_interface[k][i];
                    }
                    *d = (-divergence + vertical) / ds[k];
                });
            }

            // Momentum: the Bernoulli function, and the potential vorticity at
            // vertices and edges (the rest at the end).
            for_each_mut(&mut l.bernoulli, |i, b| {
                *b = ops.kinetic_energy_at(i, &state.u[k]) + column[2 * n * i + n + k];
            });
            for_each_mut(&mut l.q_vertex, |v, q| {
                let vorticity = ops.curl_at(v, |e| state.u[k][e]);
                let dp_vertex = ops.cell_to_vertex_at(v, |c| ds[k] * state.ps[c]);
                *q = (vorticity + coriolis[v]) / dp_vertex;
            });
            {
                let q_vertex = &l.q_vertex;
                for_each_mut(&mut l.q_edge, |e, q| {
                    *q = ops.vertex_to_edge_at(e, |v| q_vertex[v])
                });
            }

            // Humidity, centred like θ:
            // δσₖ ∂Qₖ/∂t = −∇·(Fₖ qₖ,ₑ) + W_{k−1} q̂_{k−1} − Wₖ q̂ₖ.
            if let (Some(out_q), Some((q, q_hat))) = (out_q.as_deref_mut(), humidity) {
                ops.cell_to_edge(&q[k], &mut l.edge_scratch);
                let flux = &l.flux;
                for_each_mut(&mut l.edge_scratch, |e, f| *f *= flux[e]);
                ops.divergence(&l.edge_scratch, &mut l.cell_scratch);
                let cells = &l.cell_scratch;
                for_each_mut(out_q, |i, d| {
                    let mut vertical = 0.0;
                    if k > 0 {
                        vertical += w[k - 1][i] * q_hat[k - 1][i];
                    }
                    if k + 1 < n {
                        vertical -= w[k][i] * q_hat[k][i];
                    }
                    *d = (-cells[i] + vertical) / ds[k];
                });
            }

            // The wind tendency: PV flux, Bernoulli gradient, Exner-gradient
            // term and vertical advection.
            let l = &*l;
            let u = &state.u;
            for_each_mut(out_u, |e, d| {
                let mut vertical = 0.0;
                if k + 1 < n {
                    vertical += w_edge[k][e] * (u[k + 1][e] - u[k][e]);
                }
                if k > 0 {
                    vertical += w_edge[k - 1][e] * (u[k][e] - u[k - 1][e]);
                }
                let pv_flux = ops.pv_flux_at(e, &l.q_edge, &l.flux);
                let gradient = ops.gradient_at(e, |c| l.bernoulli[c]);
                let exner_gradient = ops.gradient_at(e, exner);
                *d = pv_flux
                    - gradient
                    - cp * l.theta_edge[e] * exner_gradient
                    - vertical / (2.0 * l.dp_edge[e]);
            });
        });
}

#[cfg(test)]
mod tests {
    use fms_grid::{LloydOptions, MeshGeometry, SphereMesh};

    use super::*;
    use crate::williamson::{GRAVITY, OMEGA, RADIUS};

    /// Uniform noise in [−1, 1) (xorshift, seeded by `seed`).
    fn noise(n: usize, seed: u64) -> Vec<f64> {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                (x >> 11) as f64 / (1u64 << 52) as f64 - 1.0
            })
            .collect()
    }

    #[test]
    fn each_interfaces_mass_flux_is_the_cores() {
        // For a random state over random terrain on two, three, five and six
        // layers: at the lowest interface the general mass flux is the
        // bottom one's, bit for bit; and at every interface it is the core's
        // `Wⱼ`, recovered from each layer's θ tendency from the top down,
        // `Wⱼ θ̂ⱼ = −∇·(Fⱼ θⱼ,ₑ) + W_{j−1} θ̂_{j−1} − δσⱼ ∂Θⱼ/∂t`.
        let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let geometry = MeshGeometry::new(&mesh);
        let (nc, ne) = (mesh.n_cells(), mesh.n_edges());
        for levels in [
            Levels::two(0.5),
            Levels::new(&[0.4, 0.85]),
            Levels::equal_mass(5),
            Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]),
        ] {
            let n = levels.count();
            let phi_s = noise(nc, 4).iter().map(|x| 1.0e4 * (1.0 + x)).collect();
            let coriolis = mesh.vertices().iter().map(|p| 2.0 * OMEGA * p.z).collect();
            let mut model = LayeredModel::new(
                Operators::new(&mesh, &geometry, RADIUS),
                GRAVITY,
                Gas::EARTH_AIR,
                levels,
                coriolis,
                phi_s,
            );
            let ps = noise(nc, 5).iter().map(|x| 9.5e4 + 5.0e3 * x).collect();
            let u = (0..n)
                .map(|k| noise(ne, 30 + k as u64).iter().map(|x| 25.0 * x).collect())
                .collect();
            let theta = (0..n)
                .map(|k| {
                    let mean = 400.0 - 100.0 * k as f64 / n as f64;
                    noise(nc, 60 + k as u64)
                        .iter()
                        .map(|x| mean + 10.0 * x)
                        .collect()
                })
                .collect();
            let state = LayeredState::new(ps, u, theta);
            let mut d = state.clone();
            model.tendency(&state, &mut d);
            let (ops, ds) = (&model.ops, model.levels.dsigma());
            let sigma = model.levels.interior();
            let theta = |k: usize, c: usize| state.theta_ps[k][c] / state.ps[c];
            let mut worst: f64 = 0.0;
            for i in 0..nc {
                assert_eq!(
                    interface_mass_flux(ops, ds, sigma[n - 2], &state, n - 2, i).to_bits(),
                    bottom_interface_mass_flux(ops, ds, sigma[n - 2], &state, i).to_bits()
                );
                // What comes in from above, `W_{j−1} θ̂_{j−1}`.
                let mut from_above = 0.0;
                for j in 0..n - 1 {
                    let advected = ops.divergence_at(i, |e| {
                        layer_flux(ops, ds, &state, j, e) * ops.cell_to_edge_at(e, |c| theta(j, c))
                    });
                    let stored = ds[j] * d.theta_ps[j][i];
                    let hat = 0.5 * (theta(j, i) + theta(j + 1, i));
                    let core = (-advected + from_above - stored) / hat;
                    let w = interface_mass_flux(ops, ds, sigma[j], &state, j, i);
                    let scale = (advected.abs() + from_above.abs() + stored.abs()) / hat;
                    worst = worst.max((w - core).abs() / scale);
                    from_above = w * hat;
                }
            }
            assert!(worst < 1e-12, "{n} layers: relative error {worst:e}");
        }
    }
}
