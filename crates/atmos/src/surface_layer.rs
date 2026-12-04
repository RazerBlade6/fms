//! The surface layer: drag, heat and moisture exchange between the surface
//! and the bottom model layer, the 10 m wind, and entrainment at the top of
//! the boundary layer.
//!
//! The bottom layer is treated as a boundary layer whose wind and specific
//! humidity hold from the top of a thin surface layer up to its top. The
//! surface air's temperature is the layer's mean temperature brought down
//! to the surface along [`SurfaceLayerParams::air_lapse_rate`]
//! ([`surface_air`]): by default along the dry adiabat, so that the layer's
//! potential temperature too holds down to the surface, the layer well
//! mixed. Below, the wind follows the neutral log profile `V(z) ∝ ln(z/z₀)`,
//! so the 10 m wind is the layer's wind times `ln(10/z₀)/ln(z_b/z₀)`, with
//! `z_b` the height of the layer's mean level. Fluxes use bulk formulas at
//! 10 m, with `ρ` the surface air's density:
//!
//! - stress `τ = ρ C_D V V₁₀`, sensible heat `ρ c_p C_H V (θ_s − θ_a) Π_s`
//!   with `θ_a` the surface air's potential temperature, and
//!   evaporation `ρ C_E V (q*(T_s) − q_b)`, with `V` the 10 m wind plus a
//!   gust from the boundary layer's convective velocity `w*` (Beljaars 1995)
//!   and a calm-air minimum, both in quadrature;
//! - neutral coefficients from the roughness lengths,
//!   `C_D = k²/ln²(10/z₀)` and `C_H = k²/(ln(10/z₀) ln(10/z₀ₕ))`; over the
//!   ocean `z₀` follows Charnock's relation plus a smooth-flow term, and the
//!   heat and moisture lengths are ECMWF's (`0.40ν/u*`, `0.62ν/u*`);
//! - stability from the bulk Richardson number at 10 m: Louis (1979) in
//!   unstable air, the long-tailed `1/(1 + 10 Ri)` in stable air.
//!
//! A diagnostic reads the exchange too: the 2 m air temperature over a
//! surface ([`screen_temperature`]), interpolated between the skin and the
//! surface air along the surface layer's heat profile (Geleyn 1988, with the
//! heat's own roughness length in its neutral limit, [`screen_share`]).
//! Nothing in the physics reads it.
//!
//! The boundary layer exchanges air with the layer above at the entrainment
//! velocity of mixed-layer theory, `w_e = A w*³/(h Δb)` (Lilly 1968; Deardorff
//! 1979), with `Δb` the buoyancy jump at its top. Where surface air saturates
//! below the top and is still buoyant there, shallow cumulus also carry its
//! water and momentum up with a cloud-base mass flux `0.03 ρ w*` (Grant
//! 2001); they reach the inversion at neutral buoyancy, so they carry no
//! heat across it.
//!
//! The potential temperature the resolved flow carries across the boundary
//! layer's top is kept within 4% of the leaving layer's own wherever the
//! dynamics' centred value is further from it, the difference returned as
//! heat between the two lowest layers ([`SurfaceLayerParams::top_excess`],
//! [`TopCorrection`]): under the strongest polar inversions the centred
//! value would otherwise cool the boundary layer away from the air above.
//! With [`SurfaceLayerParams::top_profile`] that bound, and the air
//! entrainment brings down, are instead the leaving layer's at the
//! interface, along its in-layer profile.

use fms_grid::Operators;

use crate::layered::{Gas, LayeredState, bottom_interface_mass_flux};
use crate::levels::{Levels, MAX_LAYERS};
use crate::radiation::SaturationTable;
#[cfg(test)]
use crate::radiation::saturation_humidity;

/// Von Kármán's constant.
pub const KARMAN: f64 = 0.4;
/// Kinematic viscosity of air (m² s⁻¹).
const VISCOSITY: f64 = 1.5e-5;
/// Height of the surface wind (m).
pub const WIND_HEIGHT: f64 = 10.0;
/// Water's molar mass over dry air's, as `1/ε − 1` for virtual temperature.
const VIRTUAL: f64 = 0.608;

/// Surface-layer parameters. [`Default`] is Earth-like.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceLayerParams {
    /// Charnock's constant: ocean roughness `α u*²/g`.
    pub charnock: f64,
    /// Gust factor: `β w*` added in quadrature to the wind (Beljaars 1995).
    pub gust: f64,
    /// Calm-air wind (m s⁻¹) added in quadrature: the wind's variability
    /// the model does not resolve. Over open water, and over land, ice
    /// sheets and sea ice too unless
    /// [`calm_over_land`](Self::calm_over_land) is zero or more. 4.0 by
    /// default since 2026-11-28 (the user's decision, the working set
    /// `reference/earth/working.params`; docs/climate/OBSERVATIONS.md O-87,
    /// O-88), with `calm_over_land` 1.3; it was 1.0, over every surface
    /// (the defaults before are `reference/earth/anchored.params` at commit
    /// c276b7e, with this one and the next two at their code defaults).
    pub calm: f64,
    /// The unresolved wind's share of the exchange's speed over land, ice
    /// sheets and sea ice, the surfaces of a fixed roughness (m s⁻¹, in
    /// quadrature as [`calm`](Self::calm)); negative: `calm` everywhere,
    /// the model before. The wind a coarse model resolves over the sea is
    /// about a fifth slower than the observed mean speed (ERA5: 7.25 m s⁻¹
    /// over the oceans against the model's 5.7), while over land it is only
    /// 7% short (3.52 against 3.26), so the two need different shares. 1.3
    /// by default since 2026-11-28 (the user's decision, the working set;
    /// docs/climate/OBSERVATIONS.md O-87, O-88); it was -1, off.
    pub calm_over_land: f64,
    /// Entrainment efficiency `A` of mixed-layer theory.
    pub entrainment: f64,
    /// Largest entrainment velocity (m s⁻¹): keeps the explicit exchange
    /// well below the time step's limit.
    pub max_entrainment: f64,
    /// Shallow cumulus mass flux at cloud base per unit `ρ w*` (Grant 2001).
    pub cumulus: f64,
    /// Factor on the drag coefficient, for sensitivity experiments (1).
    pub drag_factor: f64,
    /// Factor on the lapse rate used to extrapolate the layer above down to
    /// the boundary layer's top, for sensitivity experiments (1).
    pub top_lapse_factor: f64,
    /// The largest share of its own potential temperature by which the air
    /// crossing the boundary layer's top may differ from the mean of the
    /// layer it leaves ([`TopCorrection`]; 0.04): 0 carries the leaving
    /// layer's own (upwind), and infinity the dynamics' centred value
    /// everywhere, adding nothing (the model before the bound).
    pub top_excess: f64,
    /// Whether what crosses the boundary layer's top carries the properties
    /// of the layer it leaves at that interface, along the in-layer profile
    /// the model assumes (false: the model before; docs/climate/OBSERVATIONS.md
    /// O-72, O-58). Then (A) [`TopCorrection`]'s shares are derived, not
    /// [`top_excess`](Self::top_excess) (whose infinity still switches the
    /// bound off): sinking air leaves the layer above at `θ_{L−1} f_s`,
    /// `f_s = (σ_top/σ̄_{L−1})^{β−κ}` with `β = RΓ f/g` (the radiation's lapse
    /// rate and [`top_lapse_factor`](Self::top_lapse_factor)), so its share
    /// is `max(1 − f_s, 0)`; rising air leaves the bottom layer at
    /// `θ_L f_r`, `f_r = (σ_top/σ̄_L)^{β_a−κ}` with `β_a = R Γ_a/g` from
    /// [`air_lapse_rate`](Self::air_lapse_rate) (`f_r = 1` at 0), so its
    /// share is `max(f_r − 1, 0)`. (B) The entrained air (and the air
    /// coming down in exchange for shallow cumulus) brings the layer above's
    /// air at the interface: `θ⁺ = θ_{L−1} f_s`, and
    /// `q⁺ = min(RH_{L−1}, 1) q*(θ⁺ Π_top, σ_top p_s)`, not the layer's means.
    pub top_profile: bool,
    /// Whether the surface's virtual temperature in the Richardson number
    /// takes the humidity the surface can supply,
    /// `q_a + β (q*_s − q_a)` with `β` its evaporation's [`supply`]
    /// (false: saturated at the surface's temperature whatever it holds,
    /// the model before; O-32).
    pub wetness_in_buoyancy: bool,
    /// The lapse rate `Γ` (K m⁻¹) along which the bottom layer's mean
    /// temperature is brought down to the surface air ([`surface_air`]);
    /// 0 for the dry adiabat, the layer well mixed down to the surface
    /// (0.0065, the standard atmosphere's).
    pub air_lapse_rate: f64,
    /// Whether the surface air's specific humidity in the surface exchange
    /// is the bottom layer's relative humidity at the surface air's
    /// temperature and pressure ([`surface_air_humidity`]; false: the
    /// layer's mean specific humidity, the model before). A layer 150 hPa
    /// thick is drier in the mean than the air at its bottom, so with the
    /// mean the evaporation sees air that is too dry. The convective parcel
    /// still takes the layer's humidity. Only where
    /// [`air_lapse_rate`](Self::air_lapse_rate) is not 0 (at 0 the layer is
    /// well mixed and its humidity is the surface air's). A test of
    /// 2026-11-26 (docs/climate/OBSERVATIONS.md O-85, section 7, and O-86),
    /// on by default since 2026-11-28 (the user's decision, the working
    /// set); it was off.
    pub air_humidity_profile: bool,
}

impl Default for SurfaceLayerParams {
    fn default() -> Self {
        Self {
            charnock: 0.018,
            gust: 1.2,
            calm: 4.0,
            calm_over_land: 1.3,
            entrainment: 0.2,
            max_entrainment: 0.05,
            cumulus: 0.03,
            drag_factor: 1.0,
            top_lapse_factor: 1.0,
            top_excess: 0.04,
            top_profile: true,
            wetness_in_buoyancy: true,
            air_lapse_rate: 0.0065,
            air_humidity_profile: true,
        }
    }
}

/// A bound on the potential temperature the air crossing the bottom layer's
/// top carries ([`SurfaceLayerParams::top_excess`]), for one model's layers:
/// what the physics adds, and what a diagnostic of it reports.
///
/// The dynamics carry θ across the interface at the centred
/// `θ̂ = (θ_{L−1} + θ_L)/2` ([`crate::layered`]). Under a strong jump
/// `J = θ_{L−1} − θ_L` that takes rising air out of the well-mixed boundary
/// layer `J/2` warmer than any of it, and sinking air out of the layer above
/// `J/2` colder. With `θ_U` the layer the air leaves (`θ_L` where the mass
/// flux `W = p_s σ̇` across the interface is negative, rising; `θ_{L−1}`
/// where it sinks) and `ε` the share, the air carries
/// `θ_face = θ_U + (θ̂ − θ_U)` limited to `±ε θ_U`: where `|J|/2 ≤ ε θ_U`
/// nothing changes. Where the limit binds, the heat
/// `H = c_p P_L W (θ_face − θ̂) / g` goes into the bottom layer and comes out
/// of the layer above, every step, from the state the physics is given. It
/// moves heat only.
///
/// With [`SurfaceLayerParams::top_profile`] ([`from_params`](Self::from_params))
/// the share is the rising air's `ε_r` or the sinking air's `ε_s`, from the
/// in-layer profiles of the layer each leaves, and the correction also
/// carries what the entrained air brings down
/// ([`entrained_theta`](Self::entrained_theta),
/// [`entrained_humidity`](Self::entrained_humidity)).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TopCorrection {
    /// The shares `ε` for rising and for sinking air (both the single
    /// share without [`SurfaceLayerParams::top_profile`]).
    rising: f64,
    sinking: f64,
    /// With [`SurfaceLayerParams::top_profile`], `f_s`: the layer above's
    /// potential temperature at the interface as a factor on its mean.
    profile: Option<f64>,
    /// Layer thicknesses `δσₖ` (the first `layers`).
    dsigma: [f64; MAX_LAYERS],
    layers: usize,
    /// The lowest interface `σ_{L−½}`.
    sigma: f64,
    heat_capacity: f64,
    gravity: f64,
}

/// `(f_s, f_r)` of [`SurfaceLayerParams::top_profile`] for a model on
/// `levels` with gas `gas`, gravity `gravity` (m s⁻²) and the radiation's
/// lapse rate `lapse_rate` (K m⁻¹): the potential temperature at the bottom
/// layer's top of the layer above, `f_s = (σ_top/σ̄_{L−1})^{β−κ}` (the
/// profile of [`boundary_top_factor`](crate::column_physics) brought to θ by
/// the ratio of the layer's mean Exner function to the interface's), and of
/// the bottom layer, `f_r = (σ_top/σ̄_L)^{β_a−κ}` with `β_a = R Γ_a / g` from
/// [`SurfaceLayerParams::air_lapse_rate`] (1 where that is 0, the layer well
/// mixed), each as a factor on its layer's mean.
///
/// # Panics
/// With fewer than two layers.
pub fn top_profile_factors(
    params: &SurfaceLayerParams,
    lapse_rate: f64,
    levels: &Levels,
    gas: Gas,
    gravity: f64,
) -> (f64, f64) {
    let n = levels.count();
    assert!(n >= 2, "the bottom layer's top is an interior interface");
    let top = levels.interior()[n - 2];
    let mean = levels.mean_sigma(gas);
    let kappa = gas.kappa();
    let sinking = crate::column_physics::boundary_top_factor(
        gas,
        gravity,
        lapse_rate,
        params,
        top,
        mean[n - 2],
    ) * fms_math::pow(mean[n - 2] / top, kappa);
    let rising = if params.air_lapse_rate == 0.0 {
        1.0
    } else {
        let beta = gas.gas_constant * params.air_lapse_rate / gravity;
        fms_math::pow(top / mean[n - 1], beta - kappa)
    };
    (sinking, rising)
}

impl TopCorrection {
    /// The bound of share `excess` for a model on `levels` with gas `gas`
    /// and gravity `gravity` (m s⁻²).
    ///
    /// # Panics
    /// With fewer than two layers.
    pub fn new(excess: f64, levels: &Levels, gas: Gas, gravity: f64) -> Self {
        let layers = levels.count();
        assert!(
            layers >= 2,
            "the bottom layer's top is an interior interface"
        );
        let mut dsigma = [0.0; MAX_LAYERS];
        dsigma[..layers].copy_from_slice(levels.dsigma());
        Self {
            rising: excess,
            sinking: excess,
            profile: None,
            dsigma,
            layers,
            sigma: levels.interior()[layers - 2],
            heat_capacity: gas.heat_capacity,
            gravity,
        }
    }

    /// The correction the physics with surface-layer parameters `params`
    /// and the radiation's lapse rate `lapse_rate` (K m⁻¹) makes: as
    /// [`new`](Self::new) with [`SurfaceLayerParams::top_excess`], or with
    /// [`SurfaceLayerParams::top_profile`] the shares
    /// `ε_s = max(1 − f_s, 0)` and `ε_r = max(f_r − 1, 0)` of
    /// [`top_profile_factors`] (both infinite, no bound, where `top_excess`
    /// is).
    ///
    /// # Panics
    /// With fewer than two layers.
    pub fn from_params(
        params: &SurfaceLayerParams,
        lapse_rate: f64,
        levels: &Levels,
        gas: Gas,
        gravity: f64,
    ) -> Self {
        let mut top = Self::new(params.top_excess, levels, gas, gravity);
        if params.top_profile {
            let (sinking, rising) = top_profile_factors(params, lapse_rate, levels, gas, gravity);
            if top.is_active() {
                top.sinking = (1.0 - sinking).max(0.0);
                top.rising = (rising - 1.0).max(0.0);
            }
            top.profile = Some(sinking);
        }
        top
    }

    /// The shares `ε` for rising and for sinking air, `(ε_r, ε_s)`.
    pub fn shares(&self) -> (f64, f64) {
        (self.rising, self.sinking)
    }

    /// Whether the bound can ever bind: not for an infinite share.
    pub fn is_active(&self) -> bool {
        self.rising < f64::INFINITY || self.sinking < f64::INFINITY
    }

    /// The potential temperature (K) of the air entrained into the boundary
    /// layer from the layer above, whose potential temperature is `above`:
    /// `above` itself, or with [`SurfaceLayerParams::top_profile`] the layer
    /// above's at the interface, `θ⁺ = f_s above`.
    pub fn entrained_theta(&self, above: f64) -> f64 {
        match self.profile {
            None => above,
            Some(f) => above * f,
        }
    }

    /// The specific humidity of the air the boundary layer takes in from
    /// the layer above (by entrainment and in exchange for shallow cumulus),
    /// whose potential temperature, specific humidity and relative humidity
    /// are `theta`, `humidity` and `relative_humidity`, for an Exner
    /// function `exner_top` and pressure `p_top` (Pa) at the boundary
    /// layer's top: `humidity` itself, or with
    /// [`SurfaceLayerParams::top_profile`]
    /// `q⁺ = min(RH q*(T⁺, p_top), q*(T⁺, p_top))` with
    /// `T⁺ = θ⁺ Π_top` ([`entrained_theta`](Self::entrained_theta)).
    pub fn entrained_humidity(
        &self,
        theta: f64,
        humidity: f64,
        relative_humidity: f64,
        exner_top: f64,
        p_top: f64,
    ) -> f64 {
        match self.profile {
            None => humidity,
            Some(f) => {
                let saturation = SaturationTable::get().humidity(theta * f * exner_top, p_top);
                (relative_humidity * saturation).min(saturation)
            }
        }
    }

    /// The heat (W m⁻²) and the water (`g` times kg m⁻² s⁻¹) the boundary
    /// layer gains from the layer above across its top, and the layer above
    /// loses, where `mass` is the air entrained and the shallow cumulus mass
    /// flux (kg m⁻² s⁻¹), `exner_top` and `p_top` (Pa) the Exner function
    /// and pressure at the top, `above` and `lowest` the two layers'
    /// potential temperatures and specific humidities, and
    /// `relative_humidity` the layer above's relative humidity (read only
    /// with [`SurfaceLayerParams::top_profile`]). Entrained air brings
    /// [`entrained_theta`](Self::entrained_theta) down for the boundary
    /// layer's own: `w_e ρ c_p Π_top (θ⁺ − θ_L)`; and both masses bring
    /// [`entrained_humidity`](Self::entrained_humidity) down for its water:
    /// `g (w_e ρ + M_cu) (q⁺ − q_L)`.
    pub fn exchange(
        &self,
        (entrainment, cumulus): (f64, f64),
        exner_top: f64,
        p_top: f64,
        (theta_above, q_above): (f64, f64),
        (theta_lowest, q_lowest): (f64, f64),
        relative_humidity: impl FnOnce() -> f64,
    ) -> (f64, f64) {
        let heat = entrainment
            * self.heat_capacity
            * exner_top
            * (self.entrained_theta(theta_above) - theta_lowest);
        let entrained = match self.profile {
            None => q_above,
            Some(_) => {
                self.entrained_humidity(theta_above, q_above, relative_humidity(), exner_top, p_top)
            }
        };
        let moisture = self.gravity * (entrainment + cumulus) * (entrained - q_lowest);
        (heat, moisture)
    }

    /// `θ_face` where the bound binds for a mass flux `mass_flux` across the
    /// interface between layers of potential temperatures `above` and
    /// `lowest`; `None` where the air carries the centred `θ̂`.
    fn bound(&self, mass_flux: f64, above: f64, lowest: f64) -> Option<f64> {
        // As the dynamics form it.
        let centred = 0.5 * (above + lowest);
        let (leaving, share) = if mass_flux < 0.0 {
            (lowest, self.rising)
        } else {
            (above, self.sinking)
        };
        let excess = centred - leaving;
        let limit = share * leaving;
        // Not `clamp`, which panics on the NaN of a failed state before the
        // stepper can report it; a NaN binds, and so carries on.
        if excess.abs() <= limit {
            None
        } else {
            Some(leaving + excess.max(-limit).min(limit))
        }
    }

    /// The potential temperature (K) the air crossing the bottom layer's
    /// top carries, for a column whose layers' potential temperatures are
    /// `theta` (top first; at least two) and a mass flux `mass_flux` across
    /// that top (`p_s σ̇`, Pa s⁻¹, downward positive).
    pub fn face_theta(&self, mass_flux: f64, theta: &[f64]) -> f64 {
        let n = theta.len();
        let (above, lowest) = (theta[n - 2], theta[n - 1]);
        self.bound(mass_flux, above, lowest)
            .unwrap_or(0.5 * (above + lowest))
    }

    /// The heat `H` (W m⁻²) into the bottom layer at `cell` of `state` (and
    /// out of the layer above), for a bottom-layer Exner function `exner`:
    /// `H = c_p P_L W (θ_face − θ̂) / g`, with `W` the dynamics' mass flux
    /// across the layer's top and `θ_face` from
    /// [`face_theta`](Self::face_theta), so that the bottom layer's
    /// `δσ_L ∂Θ_L/∂t` changes by `W (θ_face − θ̂)`. Exactly zero where the
    /// bound does not bind, and for an infinite share.
    pub fn heat(&self, ops: &Operators, state: &LayeredState, cell: usize, exner: f64) -> f64 {
        if !self.is_active() {
            return 0.0;
        }
        let n = self.layers;
        let ps = state.ps[cell];
        let (above, lowest) = (
            state.theta_ps[n - 2][cell] / ps,
            state.theta_ps[n - 1][cell] / ps,
        );
        let w = bottom_interface_mass_flux(ops, &self.dsigma[..n], self.sigma, state, cell);
        match self.bound(w, above, lowest) {
            None => 0.0,
            Some(face) => {
                let d = w * (face - 0.5 * (above + lowest));
                self.heat_capacity * exner * d / self.gravity
            }
        }
    }
}

/// What lies under the boundary layer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Surface {
    /// Open water: roughness from the wind (Charnock).
    Ocean,
    /// A fixed momentum roughness length (m); heat and moisture use a tenth.
    Rough(f64),
}

/// The surface air's temperature and potential temperature (K), `(T_a, θ_a)`,
/// under a bottom layer of potential temperature `theta` (`θ_L`) whose mean
/// Exner function is `layer_exner` (`Π̄_L`) and whose mean level is
/// `mean_sigma` (`p̄_L / p_s`, [`Levels::mean_sigma`]), over a surface whose
/// Exner function is `surface_exner` (`Π_s`), for gas `gas` and gravity
/// `gravity` (m s⁻²). Every use of the surface air in the 3-D physics takes
/// it from here.
///
/// With [`SurfaceLayerParams::air_lapse_rate`] `Γ` at 0 the layer is well
/// mixed down to the surface: `T_a = θ_L Π_s` and `θ_a = θ_L`. Otherwise the
/// layer's mean temperature `T_L = θ_L Π̄_L` is brought down to the surface
/// along `Γ`, `T_a = T_L (p_s / p̄_L)^{RΓ/g}`, and `θ_a = T_a / Π_s`, below
/// `θ_L` where `Γ` is below the dry adiabat's `g/c_p` (with which it is the
/// dry adiabat again). With `Γ` the radiation's lapse rate,
/// [`crate::radiation::RadiationParams::lapse_rate`], `T_a` is the
/// radiation's temperature at the layer's bottom edge. The air's specific
/// humidity is the layer's, or with
/// [`SurfaceLayerParams::air_humidity_profile`] the layer's relative humidity
/// at `T_a` ([`surface_air_humidity`]).
pub fn surface_air(
    params: &SurfaceLayerParams,
    gas: Gas,
    gravity: f64,
    theta: f64,
    layer_exner: f64,
    mean_sigma: f64,
    surface_exner: f64,
) -> (f64, f64) {
    if params.air_lapse_rate == 0.0 {
        return (theta * surface_exner, theta);
    }
    let beta = gas.gas_constant * params.air_lapse_rate / gravity;
    let air = theta * layer_exner * fms_math::pow(1.0 / mean_sigma, beta);
    (air, air / surface_exner)
}

/// The surface air's specific humidity (kg kg⁻¹) under a bottom layer of
/// specific humidity `humidity` (`q_L`), mean temperature
/// `layer_temperature` (`T_L = θ_L Π̄_L`) and mean pressure `layer_pressure`
/// (`p̄_L = σ̄_L p_s`, Pa), for surface air at `air_temperature` (`T_a` of
/// [`surface_air`], K) and surface pressure `ps` (Pa). The surface exchange
/// takes it as the air's humidity.
///
/// With [`SurfaceLayerParams::air_humidity_profile`] and
/// [`SurfaceLayerParams::air_lapse_rate`] not 0, the layer's relative
/// humidity `RH_L = q_L / q*(T_L, p̄_L)` holds down to the surface along the
/// in-layer temperature profile: `q_a = min(RH_L, 1) q*(T_a, p_s)`, and 0
/// where `q_L` is not above 0. On the standard lapse rate that is moister
/// than `q_L`, as the air at a layer's bottom is. Otherwise
/// (the switch off, or the layer well mixed) it is `humidity` itself.
pub fn surface_air_humidity(
    params: &SurfaceLayerParams,
    humidity: f64,
    layer_temperature: f64,
    layer_pressure: f64,
    air_temperature: f64,
    ps: f64,
) -> f64 {
    if !params.air_humidity_profile || params.air_lapse_rate == 0.0 {
        return humidity;
    }
    if humidity <= 0.0 {
        return 0.0;
    }
    let table = SaturationTable::get();
    let relative = humidity / table.humidity(layer_temperature, layer_pressure);
    relative.min(1.0) * table.humidity(air_temperature, ps)
}

/// The air at the bottom model layer and the surface under it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceAir {
    /// Speed of the bottom layer's wind (m s⁻¹).
    pub wind: f64,
    /// Height of the bottom layer's mean level above the surface (m).
    pub height: f64,
    /// The surface air's potential temperature (K), `θ_a` of
    /// [`surface_air`]: the bottom layer's where it is well mixed down to
    /// the surface.
    pub theta: f64,
    /// The surface air's specific humidity, [`surface_air_humidity`]: the
    /// bottom layer's by default.
    pub humidity: f64,
    /// Surface temperature (K).
    pub surface_temperature: f64,
    /// Surface pressure (Pa).
    pub ps: f64,
    /// Exner function at the surface, `(p_s/p₀)^κ`.
    pub surface_exner: f64,
    /// The boundary layer's convective velocity `w*` (m s⁻¹).
    pub convective_velocity: f64,
    /// Gravity (m s⁻²).
    pub gravity: f64,
    /// The share (0–1) of the potential evaporation the surface supplies
    /// where it is drier than saturation: 1 over water and ice, the soil's
    /// wetness over land ([`supply`]). Used only with
    /// [`SurfaceLayerParams::wetness_in_buoyancy`].
    pub wetness: f64,
}

/// The share of the potential evaporation a surface of `wetness` supplies
/// under a humidity `deficit` (saturation at the surface less the air's):
/// its wetness, and all of it when dew condenses.
pub fn supply(deficit: f64, wetness: f64) -> f64 {
    if deficit > 0.0 { wetness } else { 1.0 }
}

/// The conductance (m s⁻¹) for water vapour leaving a surface whose own
/// `resistance` (s m⁻¹) is in series with the air's `conductance`, under a
/// humidity `deficit` (as [`supply`]'s): `g / (1 + r g)` while it
/// evaporates, and the air's alone with no resistance or when dew
/// condenses. Scaling `conductance` by `k` and `resistance` by `1 / k`
/// scales the result by `k`, so a flux coefficient may stand in for it.
pub fn vapour_conductance(conductance: f64, resistance: f64, deficit: f64) -> f64 {
    if resistance == 0.0 || deficit <= 0.0 {
        return conductance;
    }
    conductance / (1.0 + resistance * conductance)
}

/// Exchange between the surface and the bottom layer.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Exchange {
    /// 10 m wind over the bottom layer's wind.
    pub wind_ratio: f64,
    /// 10 m wind speed (m s⁻¹), without gusts.
    pub wind: f64,
    /// Effective speed for the fluxes, with gusts (m s⁻¹).
    pub speed: f64,
    /// Drag coefficient at 10 m, with stability.
    pub drag: f64,
    /// Heat exchange coefficient at 10 m, with stability.
    pub heat: f64,
    /// Moisture exchange coefficient at 10 m, with stability.
    pub moisture: f64,
    /// Momentum roughness length (m).
    pub roughness: f64,
    /// Bulk Richardson number at 10 m.
    pub richardson: f64,
    /// Friction velocity (m s⁻¹).
    pub friction_velocity: f64,
    /// Saturation specific humidity at the surface's temperature and
    /// pressure (kg kg⁻¹).
    pub surface_saturation: f64,
    /// Neutral drag coefficient at 10 m, `C_DN`: [`drag`](Self::drag)
    /// without its stability factor. Read only by diagnostics
    /// ([`screen_temperature`]).
    pub neutral_drag: f64,
    /// Neutral heat exchange coefficient at 10 m, `C_HN`:
    /// [`heat`](Self::heat) without its stability factor (zero where the
    /// heat coefficient is). Read only by diagnostics
    /// ([`screen_temperature`]).
    pub neutral_heat: f64,
}

impl Exchange {
    /// Momentum exchange `ρ C_D V` (kg m⁻² s⁻¹) per unit of 10 m wind.
    pub fn momentum(&self, density: f64) -> f64 {
        density * self.drag * self.speed
    }

    /// The heat profile's parameters of the surface layer up to 10 m,
    /// `(b_NH, b_H)` of [`screen_share`]: `b_NH = κ √C_DN / C_HN`, which is
    /// `ln(10/z₀ₕ)`, from the neutral coefficients, and
    /// `b_H = κ √C_D / C_H` from the coefficients with stability, the ones
    /// the fluxes use.
    pub fn heat_profile(&self) -> (f64, f64) {
        (
            KARMAN * self.neutral_drag.sqrt() / self.neutral_heat,
            KARMAN * self.drag.sqrt() / self.heat,
        )
    }
}

/// The height of the screen temperature (m): the 2 m air temperature of
/// [`screen_temperature`].
pub const SCREEN_HEIGHT: f64 = 2.0;

/// The share `G` of the difference in dry static energy between the surface
/// and the height `z1` that lies between the surface and the height `z`
/// (`0 < z ≤ z1`), in a surface layer whose heat profile has the parameters
/// `b_nh` (neutral) and `b_h` (with stability) of
/// [`Exchange::heat_profile`]: `s(z) − s̃ = G (s(z1) − s̃)`.
///
/// Geleyn (1988), Tellus A 40(4), 347, doi:10.3402/tellusa.v40i4.11805,
/// with `r = z/z1`, in stable air (`b_h ≥ b_nh`, its eq. 14)
///
/// `G = [ln(1 + r(e^{b_nh} − 1)) − r(b_nh − b_h)] / b_h`
///
/// and in unstable air (its eq. 20)
///
/// `G = [ln(1 + r(e^{b_nh} − 1)) − ln(1 + r(e^{b_nh − b_h} − 1))] / b_h`.
///
/// Geleyn has one roughness length, and his `b_N = κ/√C_N` from the neutral
/// drag alone. In its place this takes `b_nh = κ √C_DN / C_HN`, which is
/// `ln(z1/z₀ₕ)`, so that in neutral air (`b_h = b_nh`) the profile is the
/// log profile over the heat's own roughness length:
/// `G = ln(1 + r(z1/z₀ₕ − 1)) / ln(z1/z₀ₕ)` (Claude's extension, M3 step 9).
///
/// `G` is 1 at `z = z1`, falls to 0 as `z → 0` and rises with `z`; it tends
/// to `r` as `b_h → ∞` (the most stable air) and to
/// `r e^{b_nh} / (1 + r(e^{b_nh} − 1))` as `b_h → 0`. An infinite `b_h` (no
/// heat exchange) gives that limit, `r`.
pub fn screen_share(z: f64, z1: f64, b_nh: f64, b_h: f64) -> f64 {
    let r = z / z1;
    if b_h == f64::INFINITY {
        return r;
    }
    let neutral = fms_math::ln_1p(r * fms_math::exp_m1(b_nh));
    if b_h >= b_nh {
        (neutral - r * (b_nh - b_h)) / b_h
    } else {
        (neutral - fms_math::ln_1p(r * fms_math::exp_m1(b_nh - b_h))) / b_h
    }
}

/// The air temperature (K) [`SCREEN_HEIGHT`] above a surface at `skin` (K)
/// under surface air at `air` (K), the air the bulk formulas at
/// [`WIND_HEIGHT`] see (already at the surface's height, so that its dry
/// static energy is `c_p T_air`), with `exchange` the surface's exchange
/// with that air, for gravity `gravity` (m s⁻²) and the air's heat capacity
/// `heat_capacity` (J kg⁻¹ K⁻¹):
///
/// `T_2m = T_skin + G (T_air − T_skin) − (g/c_p) 2 m`,
///
/// with `G` the [`screen_share`] of 2 m in 10 m for the exchange's
/// [`heat_profile`](Exchange::heat_profile). A diagnostic: nothing in the
/// physics reads it.
pub fn screen_temperature(
    skin: f64,
    air: f64,
    exchange: &Exchange,
    gravity: f64,
    heat_capacity: f64,
) -> f64 {
    let (b_nh, b_h) = exchange.heat_profile();
    let share = screen_share(SCREEN_HEIGHT, WIND_HEIGHT, b_nh, b_h);
    skin + share * (air - skin) - gravity / heat_capacity * SCREEN_HEIGHT
}

/// The neutral exchange coefficient between heights `z` over roughness
/// lengths `a` and `b`, given `ln(z/a)` and `ln(z/b)`.
fn neutral_of_logs(log_a: f64, log_b: f64) -> f64 {
    KARMAN * KARMAN / (log_a * log_b)
}

/// Louis (1979) stability factors `(f_m, f_h)` for bulk Richardson number
/// `ri` at height `z` over roughness `z0`, with neutral drag `cn`; in stable
/// air the long-tailed `1/(1 + 10 Ri)`.
pub fn stability(ri: f64, z: f64, z0: f64, cn: f64) -> (f64, f64) {
    if ri >= 0.0 {
        let f = 1.0 / (1.0 + 10.0 * ri);
        (f, f)
    } else {
        // b = c = 5.
        let c = 75.0 * cn * (-ri * z / z0).sqrt();
        (1.0 - 10.0 * ri / (1.0 + c), 1.0 - 15.0 * ri / (1.0 + c))
    }
}

/// Surface exchange for `air` over `surface`.
pub fn exchange(params: &SurfaceLayerParams, surface: Surface, air: &SurfaceAir) -> Exchange {
    match surface {
        Surface::Ocean => {
            // Roughness and drag depend on each other over water: a few
            // fixed-point passes from a moderate sea converge to well under
            // a percent.
            let z = WIND_HEIGHT;
            let height = air.height.max(2.0 * z);
            let mut u_star = 0.25;
            for i in 0..4 {
                let u = f64::max(u_star, 1e-3);
                let z0 = params.charnock * u * u / air.gravity + 0.11 * VISCOSITY / u;
                let lengths = RoughnessLogs {
                    z0,
                    log_z0: fms_math::ln(z / z0),
                    log_height: fms_math::ln(height / z0),
                    fixed: false,
                    heat: (i == 3).then(|| {
                        let (z0h, z0q) = (0.40 * VISCOSITY / u, 0.62 * VISCOSITY / u);
                        let log_h = fms_math::ln(z / z0h);
                        // Equal lengths have equal logarithms.
                        let log_q = if z0q == z0h {
                            log_h
                        } else {
                            fms_math::ln(z / z0q)
                        };
                        (log_h, log_q)
                    }),
                };
                let result = exchange_over(params, &lengths, air);
                if i == 3 {
                    return result;
                }
                u_star = result.friction_velocity;
            }
            unreachable!("the last pass returns")
        }
        // Fixed lengths: every pass of the fixed point gives the same
        // exchange.
        Surface::Rough(z0) => exchange_over(params, &RoughnessLogs::rough(z0, air.height), air),
    }
}

/// Roughness lengths as the exchange uses them: `z₀`, `ln(z/z₀)` at the
/// wind's height `z` and `ln(h/z₀)` at the layer's (`h`, at least `2z`),
/// and, when the heat and moisture coefficients are wanted, `ln(z/z₀ₕ)` and
/// `ln(z/z₀q)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct RoughnessLogs {
    z0: f64,
    log_z0: f64,
    log_height: f64,
    /// Whether the roughness is fixed ([`RoughnessLogs::rough`]: land, ice
    /// sheets and sea ice), not the open water's, which follows the wind;
    /// picks the calm-air wind ([`SurfaceLayerParams::calm_over_land`]).
    fixed: bool,
    heat: Option<(f64, f64)>,
}

impl RoughnessLogs {
    /// A fixed roughness length `z0` ([`Surface::Rough`]; a tenth of it for
    /// heat and moisture) under a layer whose mean level is `height` m up
    /// ([`SurfaceAir::height`]): the same for any surface temperature.
    pub(crate) fn rough(z0: f64, height: f64) -> Self {
        let z = WIND_HEIGHT;
        let height = height.max(2.0 * z);
        let (z0h, z0q) = (0.1 * z0, 0.1 * z0);
        let log_h = fms_math::ln(z / z0h);
        let log_q = if z0q == z0h {
            log_h
        } else {
            fms_math::ln(z / z0q)
        };
        Self {
            z0,
            log_z0: fms_math::ln(z / z0),
            log_height: fms_math::ln(height / z0),
            fixed: true,
            heat: Some((log_h, log_q)),
        }
    }
}

/// One pass of the exchange's fixed point over roughness `lengths` (for
/// [`SurfaceAir::height`] `air.height`); the heat and moisture coefficients
/// are zero unless `lengths` has them.
pub(crate) fn exchange_over(
    params: &SurfaceLayerParams,
    lengths: &RoughnessLogs,
    air: &SurfaceAir,
) -> Exchange {
    let z = WIND_HEIGHT;
    // The unresolved wind: `calm` over open water, and over a fixed
    // roughness unless `calm_over_land` is zero or more.
    let calm = if lengths.fixed && params.calm_over_land >= 0.0 {
        params.calm_over_land
    } else {
        params.calm
    };
    let gust2 = (params.gust * air.convective_velocity).powi(2) + calm * calm;
    // Virtual potential temperatures of the air and of the air at the
    // surface: saturated, or as moist as the surface can make it.
    let theta_s = air.surface_temperature / air.surface_exner;
    let q_s = SaturationTable::get().humidity(air.surface_temperature, air.ps);
    let tv_air = air.theta * (1.0 + VIRTUAL * air.humidity);
    let q_buoyancy = if params.wetness_in_buoyancy {
        let deficit = q_s - air.humidity;
        let beta = supply(deficit, air.wetness);
        if beta >= 1.0 {
            q_s
        } else {
            air.humidity + beta * deficit
        }
    } else {
        q_s
    };
    let tv_surface = theta_s * (1.0 + VIRTUAL * q_buoyancy);
    let RoughnessLogs {
        z0,
        log_z0,
        log_height,
        fixed: _,
        heat,
    } = *lengths;
    let ratio = log_z0 / log_height;
    let wind = ratio * air.wind;
    let speed = (wind * wind + gust2).sqrt();
    let ri =
        air.gravity * z * (tv_air - tv_surface) / (0.5 * (tv_air + tv_surface) * speed * speed);
    let cn = neutral_of_logs(log_z0, log_z0);
    let (fm, fh) = stability(ri, z, z0, cn);
    let drag = params.drag_factor * cn * fm;
    let u_star = drag.sqrt() * speed;
    let (heat, moisture, neutral_heat) = heat.map_or((0.0, 0.0, 0.0), |(log_h, log_q)| {
        let neutral_heat = neutral_of_logs(log_z0, log_h);
        (
            neutral_heat * fh,
            neutral_of_logs(log_z0, log_q) * fh,
            neutral_heat,
        )
    });
    Exchange {
        wind_ratio: ratio,
        wind,
        speed,
        drag,
        heat,
        moisture,
        roughness: z0,
        richardson: ri,
        friction_velocity: u_star,
        surface_saturation: q_s,
        neutral_drag: params.drag_factor * cn,
        neutral_heat,
    }
}

/// Convective velocity `w*` (m s⁻¹) of a boundary layer `depth` m deep with
/// surface sensible heat flux `sensible` (W m⁻²) and evaporation
/// `evaporation` (kg m⁻² s⁻¹) under air of potential temperature `theta`,
/// density `density` and heat capacity `cp`, plus the turbulence driven from
/// above by `cloud_top_cooling` (W m⁻²), the longwave cooling of clouds at
/// its top (Lock et al. 2000); zero in stable air.
#[allow(clippy::too_many_arguments)]
pub fn convective_velocity(
    gravity: f64,
    depth: f64,
    theta: f64,
    density: f64,
    cp: f64,
    sensible: f64,
    evaporation: f64,
    cloud_top_cooling: f64,
) -> f64 {
    let buoyancy = gravity / theta
        * ((sensible + cloud_top_cooling.max(0.0)) / (density * cp)
            + VIRTUAL * theta * evaporation / density);
    if buoyancy > 0.0 {
        fms_math::pow(buoyancy * depth, 1.0 / 3.0)
    } else {
        0.0
    }
}

/// Entrainment velocity (m s⁻¹) at the top of a boundary layer `depth` m
/// deep with convective velocity `w_star`, under a jump in virtual potential
/// temperature `jump` (K) above air of virtual potential temperature
/// `theta_v`.
pub fn entrainment_velocity(
    params: &SurfaceLayerParams,
    gravity: f64,
    depth: f64,
    w_star: f64,
    theta_v: f64,
    jump: f64,
) -> f64 {
    let db = gravity * jump.max(0.0) / theta_v;
    let rising = params.entrainment * w_star.powi(3);
    if rising <= 0.0 {
        0.0
    } else if db * depth <= rising / params.max_entrainment {
        params.max_entrainment
    } else {
        rising / (depth * db)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vapour_conductance_adds_the_resistance_in_series() {
        let g = 0.0123;
        // No resistance: the air's conductance, exactly.
        assert_eq!(vapour_conductance(g, 0.0, 1.0e-3).to_bits(), g.to_bits());
        // Evaporating: in series.
        let r = 70.0;
        assert_eq!(vapour_conductance(g, r, 1.0e-3), g / (1.0 + r * g));
        assert!((1.0 / vapour_conductance(g, r, 1.0e-3) - (1.0 / g + r)).abs() < 1e-9);
        // Dew, or no difference: unchanged.
        assert_eq!(vapour_conductance(g, r, -1.0e-3).to_bits(), g.to_bits());
        assert_eq!(vapour_conductance(g, r, 0.0).to_bits(), g.to_bits());
        // A flux coefficient stands in for the conductance.
        let k = 1.2 * 2.5e6;
        let scaled = vapour_conductance(k * g, r / k, 1.0e-3);
        assert!((scaled / (k * vapour_conductance(g, r, 1.0e-3)) - 1.0).abs() < 1e-12);
    }

    fn air(wind: f64, theta: f64, ts: f64) -> SurfaceAir {
        let ps = 1.0e5;
        SurfaceAir {
            wind,
            height: 650.0,
            theta,
            humidity: 0.8 * saturation_humidity(theta, ps),
            surface_temperature: ts,
            ps,
            surface_exner: 1.0,
            convective_velocity: 0.0,
            gravity: 9.81,
            wetness: 1.0,
        }
    }

    #[test]
    fn neutral_ocean_drag_matches_observations() {
        // Over the sea, C_D at 10 m rises with the wind: ~1.0e-3 at 5 m/s
        // to ~1.5e-3 at 15 m/s (Large & Pond 1981; Smith 1988), and C_H,
        // C_E ~1.1–1.2e-3. Neutral: air at the sea's θ, dry enough not to
        // matter.
        let p = SurfaceLayerParams {
            calm: 0.0,
            ..Default::default()
        };
        let neutral = |v10: f64| {
            // Find the layer wind that gives the 10 m wind.
            let mut a = air(v10 / 0.7, 290.0, 290.0);
            a.humidity = saturation_humidity(290.0, a.ps);
            let mut e = exchange(&p, Surface::Ocean, &a);
            a.wind = v10 / e.wind_ratio;
            e = exchange(&p, Surface::Ocean, &a);
            e
        };
        let (slow, fast) = (neutral(5.0), neutral(15.0));
        assert!((slow.wind - 5.0).abs() < 0.1 && (fast.wind - 15.0).abs() < 0.2);
        assert!(slow.drag > 0.9e-3 && slow.drag < 1.25e-3, "{slow:?}");
        assert!(fast.drag > 1.4e-3 && fast.drag < 1.9e-3, "{fast:?}");
        for e in [slow, fast] {
            assert!(e.richardson.abs() < 1e-3);
            assert!(e.heat > 0.9e-3 && e.heat < 1.3e-3, "{e:?}");
            assert!(e.moisture > e.heat);
            // The 10 m wind is ~70% of the boundary layer's over the sea.
            assert!(e.wind_ratio > 0.65 && e.wind_ratio < 0.8, "{e:?}");
        }
    }

    #[test]
    fn stability_damps_and_convection_enhances_the_exchange() {
        let p = SurfaceLayerParams::default();
        let neutral = exchange(&p, Surface::Ocean, &air(8.0, 290.0, 290.0));
        // Warm air over a cold sea: stable, weaker exchange.
        let stable = exchange(&p, Surface::Ocean, &air(8.0, 295.0, 285.0));
        // Cold air over a warm sea: unstable, stronger.
        let unstable = exchange(&p, Surface::Ocean, &air(8.0, 285.0, 295.0));
        assert!(stable.richardson > 0.0 && unstable.richardson < 0.0);
        assert!(stable.heat < 0.7 * neutral.heat, "{stable:?} {neutral:?}");
        assert!(
            unstable.heat > 1.1 * neutral.heat,
            "{unstable:?} {neutral:?}"
        );
        // Over rough land the drag is several times the sea's and the 10 m
        // wind a smaller share of the layer's.
        let land = exchange(&p, Surface::Rough(0.1), &air(8.0, 290.0, 290.0));
        assert!(
            land.drag > 3.0 * neutral.drag && land.wind_ratio < 0.6,
            "{land:?}"
        );
        // Gusts keep the exchange going in calm, convecting air.
        let mut calm = air(0.0, 290.0, 290.0);
        calm.convective_velocity = 1.5;
        let e = exchange(&p, Surface::Ocean, &calm);
        assert!((e.speed - (1.8f64.powi(2) + 16.0).sqrt()).abs() < 1e-9);
    }

    /// A few states of the air for the calm-air wind's tests: calm and
    /// windy, neutral, stable and convecting.
    fn calm_states() -> Vec<SurfaceAir> {
        let mut states = vec![
            air(0.0, 290.0, 290.0),
            air(8.0, 295.0, 285.0),
            air(3.0, 285.0, 295.0),
        ];
        for (a, w) in states.iter_mut().zip([1.5, 0.0, 0.8]) {
            a.convective_velocity = w;
        }
        states
    }

    #[test]
    fn a_negative_calm_over_land_is_calm_over_every_surface() {
        assert_eq!(SurfaceLayerParams::default().calm_over_land, 1.3);
        let p = SurfaceLayerParams {
            calm_over_land: -1.0,
            ..SurfaceLayerParams::default()
        };
        // Negative: `calm` over a fixed roughness too, the same exchange as
        // with `calm_over_land` at `calm` itself.
        let same = SurfaceLayerParams {
            calm_over_land: p.calm,
            ..p
        };
        // Open water never takes `calm_over_land`.
        let other = SurfaceLayerParams {
            calm_over_land: 0.3,
            ..p
        };
        for a in calm_states() {
            for surface in [Surface::Rough(0.1), Surface::Rough(1.0e-3)] {
                let e = exchange(&p, surface, &a);
                let gust2 = (p.gust * a.convective_velocity).powi(2) + p.calm * p.calm;
                assert_eq!(e.speed, (e.wind * e.wind + gust2).sqrt());
                assert_eq!(e, exchange(&same, surface, &a));
            }
            let e = exchange(&p, Surface::Ocean, &a);
            let gust2 = (p.gust * a.convective_velocity).powi(2) + p.calm * p.calm;
            assert_eq!(e.speed, (e.wind * e.wind + gust2).sqrt());
            assert_eq!(e, exchange(&other, Surface::Ocean, &a));
        }
    }

    #[test]
    fn calm_over_land_sets_the_calm_air_wind_over_a_fixed_roughness_only() {
        let p = SurfaceLayerParams {
            calm: 4.0,
            calm_over_land: 1.0,
            ..SurfaceLayerParams::default()
        };
        let still = SurfaceLayerParams {
            calm_over_land: 0.0,
            ..p
        };
        let close = |speed: f64, expected: f64| {
            assert!(
                (speed - expected).abs() <= 1e-12 * expected,
                "{speed} {expected}"
            );
        };
        for a in calm_states() {
            let gust2 = (p.gust * a.convective_velocity).powi(2);
            let sea = exchange(&p, Surface::Ocean, &a);
            close(sea.speed, (sea.wind.powi(2) + gust2 + 16.0).sqrt());
            let land = exchange(&p, Surface::Rough(0.1), &a);
            close(land.speed, (land.wind.powi(2) + gust2 + 1.0).sqrt());
            let bare = exchange(&still, Surface::Rough(0.1), &a);
            close(bare.speed, (bare.wind.powi(2) + gust2).sqrt());
        }
    }

    #[test]
    fn entrainment_follows_mixed_layer_theory() {
        let p = SurfaceLayerParams::default();
        // Subtropical trade-wind layer: w* ~1 m/s, 1 km deep, a 5 K jump:
        // w_e = 0.2 / (1000 · 9.81 · 5 / 300) ≈ 1.2 cm/s.
        let w = entrainment_velocity(&p, 9.81, 1000.0, 1.0, 300.0, 5.0);
        assert!((w - 0.2 / (1000.0 * 9.81 * 5.0 / 300.0)).abs() < 1e-12);
        // No convection, no entrainment; no jump, the cap.
        assert_eq!(entrainment_velocity(&p, 9.81, 1000.0, 0.0, 300.0, 5.0), 0.0);
        assert_eq!(
            entrainment_velocity(&p, 9.81, 1000.0, 1.0, 300.0, 0.0),
            p.max_entrainment
        );
        // w* from a typical ocean flux: 15 W/m² sensible, 120 W/m² latent.
        let w_star =
            convective_velocity(9.81, 1000.0, 300.0, 1.15, 1004.0, 15.0, 120.0 / 2.5e6, 0.0);
        assert!(w_star > 0.4 && w_star < 0.9, "{w_star}");
        assert_eq!(
            convective_velocity(9.81, 1000.0, 300.0, 1.15, 1004.0, -10.0, 0.0, 0.0),
            0.0
        );
        // A cloud top cooling by 40 W/m² stirs a layer the surface doesn't.
        let cloudy = convective_velocity(9.81, 1000.0, 300.0, 1.15, 1004.0, 0.0, 0.0, 40.0);
        assert!(cloudy > 0.7 && cloudy < 1.3, "{cloudy}");
    }

    #[test]
    fn the_face_value_keeps_within_its_share_of_the_leaving_layer() {
        let gas = Gas::EARTH_AIR;
        let levels = Levels::new(&crate::column_physics::CLIMATE_LEVELS);
        let at = |excess: f64| TopCorrection::new(excess, &levels, gas, 9.81);
        let (upwind, bounded, free) = (at(0.0), at(0.04), at(f64::INFINITY));
        assert!(!free.is_active() && bounded.is_active() && upwind.is_active());
        // Random columns, both signs of the jump.
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut random = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut binding, mut free_columns) = (0, 0);
        for _ in 0..1000 {
            let theta: Vec<f64> = (0..4).map(|_| 220.0 + 60.0 * random()).collect();
            let (above, lowest) = (theta[2], theta[3]);
            let hat = 0.5 * (above + lowest);
            for (w, leaving) in [(-1.0, lowest), (1.0, above)] {
                // No bound: the centred value; none at all: upwind.
                assert_eq!(free.face_theta(w, &theta), hat);
                assert_eq!(upwind.face_theta(w, &theta), leaving);
                let face = bounded.face_theta(w, &theta);
                if (hat - leaving).abs() <= 0.04 * leaving {
                    assert_eq!(face, hat);
                    free_columns += 1;
                } else {
                    // At the bound, on θ̂'s side of the leaving layer.
                    let limit = 0.04 * leaving;
                    assert_eq!(face, leaving + limit.copysign(hat - leaving));
                    binding += 1;
                }
            }
        }
        assert!(
            binding > 200 && free_columns > 200,
            "{binding} {free_columns}"
        );
    }

    /// The surface-layer parameters with `top_profile` on and the air
    /// brought down to the surface at `air_lapse_rate`.
    fn top_profile_params(air_lapse_rate: f64) -> SurfaceLayerParams {
        SurfaceLayerParams {
            top_profile: true,
            air_lapse_rate,
            ..SurfaceLayerParams::default()
        }
    }

    #[test]
    fn the_top_profiles_shares_follow_the_in_layer_profiles() {
        let gas = Gas::EARTH_AIR;
        let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
        let g = 9.81;
        let top = TopCorrection::from_params(&top_profile_params(0.0065), 6.5e-3, &levels, gas, g);
        let (rising, sinking) = top.shares();
        eprintln!("ε_r {rising:.6}, ε_s {sinking:.6}");
        assert!((sinking - 0.0089).abs() < 2e-4, "{sinking}");
        assert!((rising - 0.0080).abs() < 2e-4, "{rising}");
        // The shares are the factors' distances from 1.
        let (f_s, f_r) = top_profile_factors(&top_profile_params(0.0065), 6.5e-3, &levels, gas, g);
        assert_eq!((rising, sinking), (f_r - 1.0, 1.0 - f_s));
        assert_eq!(top.entrained_theta(280.0), 280.0 * f_s);
        // The bottom layer well mixed: rising air carries its own θ.
        let mixed = TopCorrection::from_params(&top_profile_params(0.0), 6.5e-3, &levels, gas, g);
        assert_eq!(mixed.shares(), (0.0, sinking));
        // An infinite `top_excess` still switches the bound off, but not
        // the entrained air's profile.
        let off = SurfaceLayerParams {
            top_excess: f64::INFINITY,
            ..top_profile_params(0.0065)
        };
        let off = TopCorrection::from_params(&off, 6.5e-3, &levels, gas, g);
        assert!(!off.is_active());
        assert_eq!(off.entrained_theta(280.0), 280.0 * f_s);
    }

    #[test]
    fn with_the_top_profile_the_face_value_is_the_leaving_layers_at_the_interface() {
        let gas = Gas::EARTH_AIR;
        let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
        let p = top_profile_params(0.0065);
        let top = TopCorrection::from_params(&p, 6.5e-3, &levels, gas, 9.81);
        let (f_s, f_r) = top_profile_factors(&p, 6.5e-3, &levels, gas, 9.81);
        let (rising, sinking) = top.shares();
        // A strong inversion, and a strong lapse: the leaving layer's θ at
        // the interface.
        for theta in [
            [300.0, 290.0, 280.0, 275.0, 285.0, 260.0],
            [300.0, 290.0, 280.0, 275.0, 270.0, 290.0],
        ] {
            let (above, lowest) = (theta[4], theta[5]);
            let sinking_face = top.face_theta(1.0, &theta);
            let rising_face = top.face_theta(-1.0, &theta);
            if above > lowest {
                assert_eq!(sinking_face, above - sinking * above);
                assert!((sinking_face - above * f_s).abs() < 1e-12 * above);
                assert_eq!(rising_face, lowest + rising * lowest);
                assert!((rising_face - lowest * f_r).abs() < 1e-12 * lowest);
            } else {
                assert_eq!(sinking_face, above + sinking * above);
                assert_eq!(rising_face, lowest - rising * lowest);
            }
        }
        // A jump within both shares: the centred value.
        let theta = [300.0, 290.0, 280.0, 275.0, 270.5, 270.0];
        for w in [-1.0, 1.0] {
            assert_eq!(top.face_theta(w, &theta), 0.5 * (270.5 + 270.0));
        }
    }

    #[test]
    fn without_the_top_profile_the_correction_is_as_it_was() {
        // `from_params` with the flag off is `new` of `top_excess`, bit for
        // bit, and carries the layer above's own air.
        let gas = Gas::EARTH_AIR;
        for levels in [
            Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]),
            Levels::new(&crate::column_physics::CLIMATE_LEVELS),
        ] {
            for excess in [0.0, 0.04, f64::INFINITY] {
                let p = SurfaceLayerParams {
                    top_excess: excess,
                    air_lapse_rate: 0.0065,
                    top_profile: false,
                    ..SurfaceLayerParams::default()
                };
                let top = TopCorrection::from_params(&p, 6.5e-3, &levels, gas, 9.81);
                let before = TopCorrection::new(excess, &levels, gas, 9.81);
                assert_eq!(top, before);
                let n = levels.count();
                let mut theta = vec![300.0; n];
                for (above, lowest) in [(285.0, 260.0), (271.0, 270.0), (260.0, 290.0)] {
                    theta[n - 2] = above;
                    theta[n - 1] = lowest;
                    for w in [-1.0, 1.0] {
                        assert_eq!(
                            top.face_theta(w, &theta).to_bits(),
                            before.face_theta(w, &theta).to_bits()
                        );
                    }
                }
                let theta = 281.234_567_890_123;
                assert_eq!(top.entrained_theta(theta).to_bits(), theta.to_bits());
                let q = 3.456_789e-3;
                assert_eq!(
                    top.entrained_humidity(theta, q, 0.7, 0.95, 85_000.0)
                        .to_bits(),
                    q.to_bits()
                );
            }
        }
    }

    #[test]
    fn the_entrained_air_is_the_layer_aboves_at_the_interface() {
        let gas = Gas::EARTH_AIR;
        let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
        let p = top_profile_params(0.0065);
        let top = TopCorrection::from_params(&p, 6.5e-3, &levels, gas, 9.81);
        let (ps, sigma_top) = (1e5, 0.85);
        let exner_top = gas.exner(sigma_top * ps);
        let (theta, q) = (290.0, 4e-3);
        let t = top.entrained_theta(theta) * exner_top;
        let qs = SaturationTable::get().humidity(t, sigma_top * ps);
        // Its relative humidity at the interface's temperature and pressure,
        // and saturated at most.
        let q_in = top.entrained_humidity(theta, q, 0.5, exner_top, sigma_top * ps);
        assert_eq!(q_in, 0.5 * qs);
        let q_in = top.entrained_humidity(theta, q, 1.3, exner_top, sigma_top * ps);
        assert_eq!(q_in, qs);
    }

    #[test]
    fn on_the_standard_lapse_rate_the_top_profile_entrains_less_heat() {
        // A column on 6.5 K/km from 288 K at 1000 hPa, each layer's mean
        // temperature that at its mean level; the bottom layer its own mean
        // θ, well mixed or not.
        let gas = Gas::EARTH_AIR;
        let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
        let (g, lapse, ps) = (9.81, 6.5e-3, 1e5);
        let n = levels.count();
        let (mut exner, mut interface) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
        levels.exner_into(gas, ps, &mut exner[..n], &mut interface[..n]);
        let mean = levels.mean_sigma(gas);
        let beta = gas.gas_constant * lapse / g;
        let theta = |k: usize| 288.0 * fms_math::pow(mean[k], beta) / exner[k];
        let (exner_top, p_top) = (interface[n - 2], levels.interior()[n - 2] * ps);
        let rh = 0.6;
        let q = |k: usize| rh * SaturationTable::get().humidity(theta(k) * exner[k], mean[k] * ps);
        let (above, lowest) = ((theta(n - 2), q(n - 2)), (theta(n - 1), q(n - 1)));
        let mass = (0.01, 0.005);
        let air_lapse_rate = 0.0065;
        let off = SurfaceLayerParams {
            air_lapse_rate,
            top_profile: false,
            ..SurfaceLayerParams::default()
        };
        let off = TopCorrection::from_params(&off, lapse, &levels, gas, g);
        let on =
            TopCorrection::from_params(&top_profile_params(air_lapse_rate), lapse, &levels, gas, g);
        let (heat_off, water_off) =
            off.exchange(mass, exner_top, p_top, above, lowest, || unreachable!());
        let (heat_on, water_on) = on.exchange(mass, exner_top, p_top, above, lowest, || rh);
        eprintln!(
            "air lapse rate {air_lapse_rate}: heat {heat_off:.3} -> {heat_on:.3} W/m², \
             water {:.4} -> {:.4} mm/day",
            water_off / g * 86_400.0,
            water_on / g * 86_400.0,
        );
        assert!(heat_off > 0.0 && heat_on > 0.0 && heat_on < heat_off);
        // Without the flag the means' differences, bit for bit.
        assert_eq!(
            heat_off.to_bits(),
            (mass.0 * gas.heat_capacity * exner_top * (above.0 - lowest.0)).to_bits()
        );
        assert_eq!(
            water_off.to_bits(),
            (g * (mass.0 + mass.1) * (above.1 - lowest.1)).to_bits()
        );
        // The air at the interface is warmer than the layer's mean
        // temperature, so at the layer's relative humidity it holds more.
        assert!(water_on > water_off, "{water_on} {water_off}");
    }

    /// Six layers (σ 0.25, 0.4, 0.55, 0.7, 0.85) and the climate's six.
    fn surface_air_levels() -> [Levels; 2] {
        [
            Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]),
            Levels::new(&crate::column_physics::CLIMATE_LEVELS),
        ]
    }

    /// `surface_air` for the bottom layer of `levels` at surface pressure
    /// `ps` under `theta`, with its Exner functions.
    fn bottom_air(p: &SurfaceLayerParams, levels: &Levels, ps: f64, theta: f64) -> (f64, f64) {
        let gas = Gas::EARTH_AIR;
        let n = levels.count();
        let (mut layer, mut bottom) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
        levels.exner_into(gas, ps, &mut layer[..n], &mut bottom[..n]);
        surface_air(
            p,
            gas,
            crate::williamson::GRAVITY,
            theta,
            layer[n - 1],
            levels.mean_sigma(gas)[n - 1],
            bottom[n - 1],
        )
    }

    #[test]
    fn at_a_zero_lapse_rate_the_surface_air_is_the_bottom_layer_on_the_dry_adiabat() {
        assert_eq!(SurfaceLayerParams::default().air_lapse_rate, 0.0065);
        let p = SurfaceLayerParams {
            air_lapse_rate: 0.0,
            ..SurfaceLayerParams::default()
        };
        let gas = Gas::EARTH_AIR;
        for levels in surface_air_levels() {
            for ps in [1.0e5, 9.0e4, 6.5e4] {
                let surface_exner = gas.exner(ps);
                for theta in [250.0, 288.3, 310.0] {
                    let (t, th) = bottom_air(&p, &levels, ps, theta);
                    assert_eq!(t, theta * surface_exner);
                    assert_eq!(th, theta);
                }
            }
        }
    }

    #[test]
    fn the_surface_air_on_the_dry_adiabats_lapse_rate_is_the_dry_adiabat() {
        let gas = Gas::EARTH_AIR;
        let p = SurfaceLayerParams {
            air_lapse_rate: crate::williamson::GRAVITY / gas.heat_capacity,
            ..SurfaceLayerParams::default()
        };
        let dry = SurfaceLayerParams {
            air_lapse_rate: 0.0,
            ..SurfaceLayerParams::default()
        };
        for levels in surface_air_levels() {
            for ps in [1.0e5, 9.0e4, 6.5e4] {
                for theta in [250.0, 288.3, 310.0] {
                    let (t, th) = bottom_air(&p, &levels, ps, theta);
                    let (t0, th0) = bottom_air(&dry, &levels, ps, theta);
                    assert!((t / t0 - 1.0).abs() < 1e-12, "{t} {t0}");
                    assert!((th / th0 - 1.0).abs() < 1e-12, "{th} {th0}");
                }
            }
        }
    }

    #[test]
    fn the_surface_air_on_the_radiations_lapse_rate_is_its_bottom_edge() {
        use crate::radiation::{Profile, RadiationParams};
        let radiation = RadiationParams::default();
        assert_eq!(radiation.lapse_rate, 6.5e-3);
        let p = SurfaceLayerParams {
            air_lapse_rate: radiation.lapse_rate,
            ..SurfaceLayerParams::default()
        };
        let dry = SurfaceLayerParams {
            air_lapse_rate: 0.0,
            ..SurfaceLayerParams::default()
        };
        let (gas, g) = (Gas::EARTH_AIR, crate::williamson::GRAVITY);
        let exponent = gas.gas_constant * radiation.lapse_rate / g - gas.kappa();
        for levels in surface_air_levels() {
            let n = levels.count();
            let mean_sigma = levels.mean_sigma(gas)[n - 1];
            for ps in [1.0e5, 9.0e4, 6.5e4] {
                let exner = levels.layer_exner(gas, ps);
                // A column cooling upward, its bottom layer at 282.07 K.
                let temperature: Vec<f64> =
                    (0..n).map(|k| 282.07 - 12.0 * (n - 1 - k) as f64).collect();
                let theta = temperature[n - 1] / exner[n - 1];
                let (t, th) = bottom_air(&p, &levels, ps, theta);
                let (t0, _) = bottom_air(&dry, &levels, ps, theta);
                let profile = Profile::new(&radiation, gas, &levels, ps, g, &temperature);
                let edge = profile.in_layer(n - 1, 1.0);
                assert!((t / edge - 1.0).abs() < 1e-12, "{t} {edge}");
                // Colder than the dry adiabat by (p_s/p̄_L)^(RΓ/g − κ).
                let factor = fms_math::pow(1.0 / mean_sigma, exponent);
                assert!(t < t0 && th < theta, "{t} {t0}");
                assert!((t / t0 / factor - 1.0).abs() < 1e-12, "{t} {t0} {factor}");
                assert!((th * gas.exner(ps) / t - 1.0).abs() < 1e-12);
                if ps == 1.0e5 {
                    eprintln!(
                        "{n} layers, T_L 282.07 K at 1000 hPa: surface air {t0:.4} K on the dry adiabat, {t:.4} K on 6.5 K/km"
                    );
                }
            }
        }
    }

    /// For the bottom layer of `levels` at `ps` under `theta`: its mean
    /// temperature and pressure, and the surface air's temperature under
    /// `p`, `(T_L, p̄_L, T_a)`.
    fn bottom_layer_and_air(
        p: &SurfaceLayerParams,
        levels: &Levels,
        ps: f64,
        theta: f64,
    ) -> (f64, f64, f64) {
        let gas = Gas::EARTH_AIR;
        let n = levels.count();
        let exner = levels.layer_exner(gas, ps);
        let (air, _) = bottom_air(p, levels, ps, theta);
        (
            theta * exner[n - 1],
            levels.mean_sigma(gas)[n - 1] * ps,
            air,
        )
    }

    #[test]
    fn off_or_well_mixed_the_surface_airs_humidity_is_the_layers_itself() {
        assert!(SurfaceLayerParams::default().air_humidity_profile);
        let off = SurfaceLayerParams {
            air_humidity_profile: false,
            ..SurfaceLayerParams::default()
        };
        let mixed = SurfaceLayerParams {
            air_humidity_profile: true,
            air_lapse_rate: 0.0,
            ..SurfaceLayerParams::default()
        };
        for p in [off, mixed] {
            for levels in surface_air_levels() {
                for ps in [1.0e5, 9.0e4, 6.5e4] {
                    for theta in [250.0, 288.3, 310.0] {
                        let (t_l, p_l, t_a) = bottom_layer_and_air(&p, &levels, ps, theta);
                        let saturation = SaturationTable::get().humidity(t_l, p_l);
                        for q in [0.0, 1.0e-4, 0.3 * saturation, 1.2 * saturation, -1.0e-6] {
                            assert_eq!(surface_air_humidity(&p, q, t_l, p_l, t_a, ps), q);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn with_the_profile_an_unsaturated_layer_keeps_its_relative_humidity_at_the_surface() {
        let p = SurfaceLayerParams {
            air_humidity_profile: true,
            ..SurfaceLayerParams::default()
        };
        assert_eq!(p.air_lapse_rate, 0.0065);
        let table = SaturationTable::get();
        for levels in surface_air_levels() {
            for ps in [1.0e5, 9.0e4, 6.5e4] {
                for theta in [250.0, 288.3, 310.0] {
                    let (t_l, p_l, t_a) = bottom_layer_and_air(&p, &levels, ps, theta);
                    assert!(t_a > t_l, "{t_a} {t_l}");
                    for relative in [0.05, 0.5, 0.8, 0.99] {
                        let q = relative * table.humidity(t_l, p_l);
                        let q_a = surface_air_humidity(&p, q, t_l, p_l, t_a, ps);
                        let at_surface = q_a / table.humidity(t_a, ps);
                        let in_layer = q / table.humidity(t_l, p_l);
                        assert!(
                            (at_surface / in_layer - 1.0).abs() < 1e-12,
                            "{at_surface} {in_layer}"
                        );
                        assert!(q_a > q, "{q_a} {q}");
                    }
                    assert_eq!(surface_air_humidity(&p, 0.0, t_l, p_l, t_a, ps), 0.0);
                    assert_eq!(surface_air_humidity(&p, -1.0e-6, t_l, p_l, t_a, ps), 0.0);
                }
            }
        }
    }

    #[test]
    fn with_the_profile_a_supersaturated_layer_gives_saturated_surface_air() {
        let p = SurfaceLayerParams {
            air_humidity_profile: true,
            ..SurfaceLayerParams::default()
        };
        let table = SaturationTable::get();
        for levels in surface_air_levels() {
            for ps in [1.0e5, 9.0e4, 6.5e4] {
                for theta in [250.0, 288.3, 310.0] {
                    let (t_l, p_l, t_a) = bottom_layer_and_air(&p, &levels, ps, theta);
                    let q = 1.2 * table.humidity(t_l, p_l);
                    assert_eq!(
                        surface_air_humidity(&p, q, t_l, p_l, t_a, ps),
                        table.humidity(t_a, ps)
                    );
                }
            }
        }
    }

    #[test]
    fn the_surface_buoyancy_takes_the_humidity_the_surface_supplies() {
        let off = SurfaceLayerParams {
            wetness_in_buoyancy: false,
            ..SurfaceLayerParams::default()
        };
        let on = SurfaceLayerParams {
            wetness_in_buoyancy: true,
            ..off
        };
        // A wet surface (or water, or ice): exactly as before, over the sea
        // and over land, stable, unstable, and with dew.
        for (theta, ts) in [
            (290.0, 290.0),
            (295.0, 285.0),
            (285.0, 300.0),
            (300.0, 280.0),
        ] {
            for surface in [Surface::Ocean, Surface::Rough(0.1)] {
                let a = air(6.0, theta, ts);
                assert_eq!(exchange(&off, surface, &a), exchange(&on, surface, &a));
            }
        }
        // Hot dry soil under air of the same virtual temperature: neutral,
        // where saturated it was unstable.
        let mut a = air(4.0, 320.0, 320.0);
        a.humidity = 0.005;
        a.wetness = 0.0;
        let dry = exchange(&on, Surface::Rough(0.1), &a);
        let saturated = exchange(&off, Surface::Rough(0.1), &a);
        assert_eq!(dry.richardson, 0.0);
        assert!(saturated.richardson < -0.01, "{saturated:?}");
        // Wetter soil, more buoyant surface air: Ri falls with the wetness
        // to the saturated value.
        let mut last = dry.richardson;
        for i in 1..=10 {
            a.wetness = 0.1 * f64::from(i);
            let ri = exchange(&on, Surface::Rough(0.1), &a).richardson;
            assert!(ri < last, "{i}: {ri} {last}");
            last = ri;
        }
        assert_eq!(last, saturated.richardson);
        // Dew condenses whatever the soil holds: the surface is saturated.
        let mut dew = air(4.0, 290.0, 280.0);
        dew.humidity = 0.012;
        dew.wetness = 0.0;
        assert_eq!(
            exchange(&on, Surface::Rough(0.1), &dew),
            exchange(&off, Surface::Rough(0.1), &dew)
        );
    }
}

#[cfg(test)]
mod screen_tests {
    use super::*;

    const R: f64 = SCREEN_HEIGHT / WIND_HEIGHT;

    fn share(b_nh: f64, b_h: f64) -> f64 {
        screen_share(SCREEN_HEIGHT, WIND_HEIGHT, b_nh, b_h)
    }

    #[test]
    fn the_screen_share_has_geleyns_values_and_limits() {
        let b = fms_math::ln(1000.0);
        // Neutral: ln(1 + r(e^b − 1))/b, with e^b = 1000 and r = 0.2,
        // ln(200.8)/ln(1000).
        let neutral = share(b, b);
        assert!(
            (neutral - fms_math::ln(200.8) / b).abs() < 1e-12,
            "{neutral}"
        );
        assert!((neutral - 0.767_588).abs() < 1e-6, "{neutral}");
        // Stable, b_H = 2 b_NH: (ln(200.8) + r b)/(2b) = neutral/2 + r/2.
        let stable = share(b, 2.0 * b);
        assert!((stable - 0.5 * (neutral + R)).abs() < 1e-12, "{stable}");
        assert!((stable - 0.483_794).abs() < 1e-6, "{stable}");
        // Unstable, b_H = b_NH/2: (ln(200.8) − ln(1 + r(√1000 − 1)))/(b/2).
        let unstable = share(b, 0.5 * b);
        let expected =
            (fms_math::ln(200.8) - fms_math::ln(1.0 + R * (1000f64.sqrt() - 1.0))) / (0.5 * b);
        assert!((unstable - expected).abs() < 1e-12, "{unstable}");
        assert!((unstable - 0.966_671).abs() < 1e-6, "{unstable}");
        // The most stable air: r; no heat exchange at all gives that limit.
        assert!((share(b, 1e9) - R).abs() < 1e-8);
        assert_eq!(share(b, f64::INFINITY), R);
        // The most unstable: r e^b / (1 + r(e^b − 1)) = 200/200.8, below 1.
        let limit = R * 1000.0 / (1.0 + R * 999.0);
        assert!((limit - 0.996_016).abs() < 1e-6);
        assert!((share(b, 1e-7) - limit).abs() < 1e-6, "{}", share(b, 1e-7));
        assert!(share(b, 1e-7) < 1.0);
        // The two forms meet at b_H = b_NH.
        for b_nh in [2.0, b, 13.0] {
            let at = share(b_nh, b_nh);
            for eps in [1e-6, 1e-9] {
                assert!((share(b_nh, b_nh * (1.0 + eps)) - at).abs() < 10.0 * eps);
                assert!((share(b_nh, b_nh * (1.0 - eps)) - at).abs() < 10.0 * eps);
            }
        }
    }

    #[test]
    fn the_screen_share_is_one_at_the_top_none_at_the_surface_and_rises_between() {
        for b_nh in [2.0, 5.0, 7.0, 10.0, 14.0, 18.0] {
            for f in [0.02, 0.1, 0.3, 0.7, 0.99, 1.0, 1.01, 1.5, 3.0, 10.0, 100.0] {
                let b_h = f * b_nh;
                let at = |z: f64| screen_share(z, WIND_HEIGHT, b_nh, b_h);
                assert!((at(WIND_HEIGHT) - 1.0).abs() < 1e-12, "{b_nh} {b_h}");
                assert!(at(1e-15) < 1e-6, "{b_nh} {b_h}: {}", at(1e-15));
                let mut last = 0.0;
                for k in 1..=100 {
                    let g = at(0.1 * f64::from(k));
                    assert!(g > last && g <= 1.0 + 1e-12, "{b_nh} {b_h} {k}: {g}");
                    last = g;
                }
            }
        }
    }

    fn air(wind: f64, theta: f64, ts: f64) -> SurfaceAir {
        let ps = 1.0e5;
        SurfaceAir {
            wind,
            height: 650.0,
            theta,
            humidity: 0.8 * saturation_humidity(theta.min(ts), ps),
            surface_temperature: ts,
            ps,
            surface_exner: 1.0,
            convective_velocity: 0.0,
            gravity: 9.81,
            wetness: 1.0,
        }
    }

    /// The surfaces of the model: open water, land, an ice sheet and sea
    /// ice, each with the heat's roughness length where it is fixed.
    fn surfaces() -> Vec<(Surface, Option<f64>)> {
        let land = crate::column_physics::LandParams::default();
        let ice = fms_ocean::IceParams::default();
        let mut out = vec![(Surface::Ocean, None)];
        for z0 in [land.roughness, land.ice_sheet_roughness, ice.roughness] {
            out.push((Surface::Rough(z0), Some(0.1 * z0)));
        }
        out
    }

    const CP: f64 = 1004.0;
    const LAPSE: f64 = 9.81 / CP * SCREEN_HEIGHT;

    #[test]
    fn in_neutral_air_the_screen_temperature_is_the_log_profiles() {
        let p = SurfaceLayerParams::default();
        for (surface, z0h) in surfaces() {
            for wind in [1.0, 5.0, 15.0] {
                // Saturated air at the surface's temperature: Ri is 0.
                let mut a = air(wind, 280.0, 280.0);
                a.humidity = SaturationTable::get().humidity(280.0, a.ps);
                let x = exchange(&p, surface, &a);
                assert_eq!(x.richardson, 0.0);
                let (b_nh, b_h) = x.heat_profile();
                assert!((b_h - b_nh).abs() <= 1e-12 * b_nh, "{surface:?}");
                // b_NH is ln(10/z₀ₕ), with z₀ₕ a tenth of z₀ over a fixed
                // roughness (over open water it follows the wind).
                assert!(b_nh > 0.0 && b_nh.is_finite(), "{surface:?}: {b_nh}");
                if let Some(z0h) = z0h {
                    assert!((b_nh - fms_math::ln(WIND_HEIGHT / z0h)).abs() < 1e-12);
                }
                let z0h = WIND_HEIGHT / fms_math::exp(b_nh);
                // The log profile over z₀ₕ, 0 at the surface and 1 at 10 m.
                let log = fms_math::ln(1.0 + SCREEN_HEIGHT / z0h - R) / b_nh;
                for (skin, above) in [(280.0, 285.0), (275.0, 262.0)] {
                    let t = screen_temperature(skin, above, &x, 9.81, CP);
                    let expected = skin + log * (above - skin) - LAPSE;
                    assert!((t - expected).abs() < 1e-9, "{surface:?}: {t} {expected}");
                }
            }
        }
    }

    #[test]
    fn stable_air_keeps_the_screen_nearer_the_skin_and_unstable_nearer_the_air() {
        let p = SurfaceLayerParams::default();
        for (surface, _) in surfaces() {
            for wind in [1.0, 4.0, 12.0] {
                for (theta, ts) in [
                    (295.0, 285.0),
                    (285.0, 295.0),
                    (250.0, 230.0),
                    (240.0, 255.0),
                ] {
                    let x = exchange(&p, surface, &air(wind, theta, ts));
                    let (b_nh, _) = x.heat_profile();
                    let t = screen_temperature(ts, theta, &x, 9.81, CP) + LAPSE;
                    let neutral = ts + share(b_nh, b_nh) * (theta - ts);
                    // Between the skin and the air.
                    assert!(
                        t >= theta.min(ts) && t <= theta.max(ts),
                        "{surface:?} {wind} {theta} {ts}: {t}"
                    );
                    let (from_skin, neutral_from_skin) = ((t - ts).abs(), (neutral - ts).abs());
                    if x.richardson > 0.0 {
                        assert!(from_skin < neutral_from_skin, "{surface:?} {wind}: {x:?}");
                    } else {
                        assert!(x.richardson < 0.0);
                        assert!(from_skin > neutral_from_skin, "{surface:?} {wind}: {x:?}");
                    }
                }
            }
        }
    }
}
