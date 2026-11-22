//! The surface layer: drag, heat and moisture exchange between the surface
//! and the bottom model layer, the 10 m wind, and entrainment at the top of
//! the boundary layer.
//!
//! The bottom layer is treated as a well-mixed boundary layer: its wind,
//! potential temperature and specific humidity hold from the top of a thin
//! surface layer up to its top. Below, the wind follows the neutral log
//! profile `V(z) ∝ ln(z/z₀)`, so the 10 m wind is the layer's wind times
//! `ln(10/z₀)/ln(z_b/z₀)`, with `z_b` the height of the layer's mean level.
//! Fluxes use bulk formulas at 10 m:
//!
//! - stress `τ = ρ C_D V V₁₀`, sensible heat `ρ c_p C_H V (θ_s − θ_b) Π_s` and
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
//! The boundary layer exchanges air with the layer above at the entrainment
//! velocity of mixed-layer theory, `w_e = A w*³/(h Δb)` (Lilly 1968; Deardorff
//! 1979), with `Δb` the buoyancy jump at its top. Where surface air saturates
//! below the top and is still buoyant there, shallow cumulus also carry its
//! water and momentum up with a cloud-base mass flux `0.03 ρ w*` (Grant
//! 2001); they reach the inversion at neutral buoyancy, so they carry no
//! heat across it.
//!
//! As an experiment, off by default, the potential temperature the
//! resolved flow carries across the boundary layer's top can be taken
//! upwind or from the well-mixed layer instead of the dynamics' centred
//! value, the difference returned as heat between the two lowest layers
//! ([`TopTransport`]).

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
#[derive(Clone, Copy, PartialEq)]
pub struct SurfaceLayerParams {
    /// Charnock's constant: ocean roughness `α u*²/g`.
    pub charnock: f64,
    /// Gust factor: `β w*` added in quadrature to the wind (Beljaars 1995).
    pub gust: f64,
    /// Calm-air wind (m s⁻¹) added in quadrature: mesoscale variability.
    pub calm: f64,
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
    /// The potential temperature the air crossing the boundary layer's top
    /// carries, for experiments ([`TopTransport::Centred`], the dynamics'
    /// own, adds nothing).
    pub top_transport: TopTransport,
}

impl Default for SurfaceLayerParams {
    fn default() -> Self {
        Self {
            charnock: 0.018,
            gust: 1.2,
            calm: 1.0,
            entrainment: 0.2,
            max_entrainment: 0.05,
            cumulus: 0.03,
            drag_factor: 1.0,
            top_lapse_factor: 1.0,
            top_transport: TopTransport::Centred,
        }
    }
}

// As derived, except that `top_transport` is left out at its default: a
// run's settings fingerprint is its parameters' `Debug` text, so runs with
// the dynamics' own transport keep the fingerprint they had before it was
// a setting.
impl std::fmt::Debug for SurfaceLayerParams {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self {
            charnock,
            gust,
            calm,
            entrainment,
            max_entrainment,
            cumulus,
            drag_factor,
            top_lapse_factor,
            top_transport,
        } = self;
        let mut s = f.debug_struct("SurfaceLayerParams");
        s.field("charnock", charnock)
            .field("gust", gust)
            .field("calm", calm)
            .field("entrainment", entrainment)
            .field("max_entrainment", max_entrainment)
            .field("cumulus", cumulus)
            .field("drag_factor", drag_factor)
            .field("top_lapse_factor", top_lapse_factor);
        if *top_transport != TopTransport::Centred {
            s.field("top_transport", top_transport);
        }
        s.finish()
    }
}

/// What potential temperature the air crossing the bottom layer's top
/// carries. The dynamics carry it at the centred `θ̂ = (θ_{L−1} + θ_L)/2`
/// ([`crate::layered`]), which under a strong jump `J = θ_{L−1} − θ_L` takes
/// rising air out of the well-mixed boundary layer `J/2` warmer than any of
/// it, cooling the layer by `|W| J/2`, and warms the layer above by the
/// same under descent. The other choices return the difference: with
/// `θ_face` the value chosen and `W` the dynamics' mass flux across the
/// interface (`p_s σ̇`, downward positive), the heat
/// `H = c_p P_L W (θ_face − θ̂) / g` goes into the bottom layer and comes
/// out of the layer above ([`TopCorrection`]), every step, from the state
/// the physics is given. It moves heat only.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TopTransport {
    /// The dynamics' own centred value: nothing is added.
    #[default]
    Centred,
    /// Upwind: rising air (`W < 0`) carries `θ_L`, sinking air `θ_{L−1}`.
    Upwind,
    /// Rising air carries `θ_L`, the well-mixed layer's own; sinking air
    /// carries the layer above's value at its base, on the straight line in
    /// σ through the mean levels of layers `L−2` and `L−1`
    /// ([`Levels::mean_sigma`]), clamped to between `θ̂` and `θ_{L−1}`. With
    /// two layers sinking air carries `θ̂`.
    WellMixed,
}

/// The heat [`TopTransport`] exchanges between the two lowest layers, for
/// one model's layers: what the physics adds, and what a diagnostic of it
/// reports.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TopCorrection {
    transport: TopTransport,
    /// Layer thicknesses `δσₖ` (the first `layers`).
    dsigma: [f64; MAX_LAYERS],
    layers: usize,
    /// The lowest interface `σ_{L−½}`.
    sigma: f64,
    /// `s = (σ_{L−½} − σ̄_{L−1}) / (σ̄_{L−1} − σ̄_{L−2})`, the extrapolation of
    /// [`TopTransport::WellMixed`] (0 with two layers).
    slope: f64,
    heat_capacity: f64,
    gravity: f64,
}

impl TopCorrection {
    /// The correction of `transport` for a model on `levels` with gas `gas`
    /// and gravity `gravity` (m s⁻²).
    ///
    /// # Panics
    /// With fewer than two layers.
    pub fn new(transport: TopTransport, levels: &Levels, gas: Gas, gravity: f64) -> Self {
        let layers = levels.count();
        assert!(
            layers >= 2,
            "the bottom layer's top is an interior interface"
        );
        let lowest = layers - 1;
        let sigma = levels.interior()[lowest - 1];
        let slope = if layers >= 3 {
            let mean = levels.mean_sigma(gas);
            (sigma - mean[lowest - 1]) / (mean[lowest - 1] - mean[lowest - 2])
        } else {
            0.0
        };
        let mut dsigma = [0.0; MAX_LAYERS];
        dsigma[..layers].copy_from_slice(levels.dsigma());
        Self {
            transport,
            dsigma,
            layers,
            sigma,
            slope,
            heat_capacity: gas.heat_capacity,
            gravity,
        }
    }

    /// The transport.
    pub fn transport(&self) -> TopTransport {
        self.transport
    }

    /// The potential temperature (K) the air crossing the bottom layer's
    /// top carries, for a column whose layers' potential temperatures are
    /// `theta` (top first) and a mass flux `mass_flux` across that top
    /// (`p_s σ̇`, Pa s⁻¹, downward positive). [`TopTransport::Centred`]
    /// gives `θ̂`.
    pub fn face_theta(&self, mass_flux: f64, theta: &[f64]) -> f64 {
        let n = theta.len();
        let (above, lowest) = (theta[n - 2], theta[n - 1]);
        // As the dynamics form it.
        let centred = 0.5 * (above + lowest);
        match self.transport {
            TopTransport::Centred => centred,
            TopTransport::Upwind => {
                if mass_flux < 0.0 {
                    lowest
                } else {
                    above
                }
            }
            TopTransport::WellMixed => {
                if mass_flux < 0.0 {
                    lowest
                } else if n < 3 {
                    centred
                } else {
                    let base = above - self.slope * (theta[n - 3] - above);
                    // Not `clamp`, which panics on the NaN of a failed state
                    // before the stepper can report it.
                    base.max(centred.min(above)).min(centred.max(above))
                }
            }
        }
    }

    /// The heat `H` (W m⁻²) into the bottom layer at `cell` of `state` (and
    /// out of the layer above), for a bottom-layer Exner function `exner`:
    /// `H = c_p P_L W (θ_face − θ̂) / g`, with `W` the dynamics' mass flux
    /// across the layer's top and `θ_face` from
    /// [`face_theta`](Self::face_theta), so that the bottom layer's
    /// `δσ_L ∂Θ_L/∂t` changes by `W (θ_face − θ̂)`. Zero for
    /// [`TopTransport::Centred`].
    pub fn heat(&self, ops: &Operators, state: &LayeredState, cell: usize, exner: f64) -> f64 {
        if self.transport == TopTransport::Centred {
            return 0.0;
        }
        let n = self.layers;
        let ps = state.ps[cell];
        let mut theta = [0.0; MAX_LAYERS];
        for (t, layer) in theta.iter_mut().zip(&state.theta_ps[..n]) {
            *t = layer[cell] / ps;
        }
        let theta = &theta[..n];
        let w = bottom_interface_mass_flux(ops, &self.dsigma[..n], self.sigma, state, cell);
        let centred = 0.5 * (theta[n - 2] + theta[n - 1]);
        let d = w * (self.face_theta(w, theta) - centred);
        self.heat_capacity * exner * d / self.gravity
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

/// The air at the bottom model layer and the surface under it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceAir {
    /// Speed of the bottom layer's wind (m s⁻¹).
    pub wind: f64,
    /// Height of the bottom layer's mean level above the surface (m).
    pub height: f64,
    /// The bottom layer's potential temperature (K).
    pub theta: f64,
    /// The bottom layer's specific humidity.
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
}

impl Exchange {
    /// Momentum exchange `ρ C_D V` (kg m⁻² s⁻¹) per unit of 10 m wind.
    pub fn momentum(&self, density: f64) -> f64 {
        density * self.drag * self.speed
    }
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
    let gust2 = (params.gust * air.convective_velocity).powi(2) + params.calm * params.calm;
    // Virtual potential temperatures of the air and of saturated air at the
    // surface.
    let theta_s = air.surface_temperature / air.surface_exner;
    let q_s = SaturationTable::get().humidity(air.surface_temperature, air.ps);
    let tv_air = air.theta * (1.0 + VIRTUAL * air.humidity);
    let tv_surface = theta_s * (1.0 + VIRTUAL * q_s);
    let RoughnessLogs {
        z0,
        log_z0,
        log_height,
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
    let (heat, moisture) = heat.map_or((0.0, 0.0), |(log_h, log_q)| {
        (
            neutral_of_logs(log_z0, log_h) * fh,
            neutral_of_logs(log_z0, log_q) * fh,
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
        assert!((e.speed - (1.8f64.powi(2) + 1.0).sqrt()).abs() < 1e-9);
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
    fn the_default_parameters_read_as_before_the_top_transport_was_a_setting() {
        // A run's settings fingerprint is this text: the dynamics' own
        // transport leaves it as it was, and any other is in it.
        assert_eq!(
            format!("{:?}", SurfaceLayerParams::default()),
            "SurfaceLayerParams { charnock: 0.018, gust: 1.2, calm: 1.0, entrainment: 0.2, \
             max_entrainment: 0.05, cumulus: 0.03, drag_factor: 1.0, top_lapse_factor: 1.0 }"
        );
        let mixed = SurfaceLayerParams {
            top_transport: TopTransport::WellMixed,
            ..Default::default()
        };
        assert!(
            format!("{mixed:?}").ends_with("top_lapse_factor: 1.0, top_transport: WellMixed }"),
            "{mixed:?}"
        );
    }

    #[test]
    fn the_face_value_follows_the_air_and_the_profile_above() {
        let gas = Gas::EARTH_AIR;
        let sets = [
            Levels::new(&[0.4, 0.85]),
            Levels::new(&crate::column_physics::CLIMATE_LEVELS),
        ];
        // Random columns, both signs of the jump.
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut random = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 53) as f64
        };
        for levels in &sets {
            let n = levels.count();
            let at = |t: TopTransport| TopCorrection::new(t, levels, gas, 9.81);
            let (upwind, mixed) = (at(TopTransport::Upwind), at(TopTransport::WellMixed));
            let centred = at(TopTransport::Centred);
            for _ in 0..1000 {
                let theta: Vec<f64> = (0..n).map(|_| 220.0 + 120.0 * random()).collect();
                let (above, lowest) = (theta[n - 2], theta[n - 1]);
                let hat = 0.5 * (above + lowest);
                assert_eq!(centred.face_theta(1.0, &theta), hat);
                // Rising air leaves the well-mixed layer with its θ.
                for c in [upwind, mixed] {
                    assert_eq!(c.face_theta(-1.0, &theta), lowest);
                }
                assert_eq!(upwind.face_theta(1.0, &theta), above);
                // Sinking air: between θ̂ and the layer above's mean.
                let face = mixed.face_theta(1.0, &theta);
                assert!(
                    face >= hat.min(above) && face <= hat.max(above),
                    "{theta:?}: {face}"
                );
            }
            // A profile linear in σ through the mean levels, θ falling
            // downward: the layer above's base is no warmer than θ̂ on these
            // levels (the interface lies below the midpoint of the two
            // lowest mean levels), so sinking air carries θ̂ and nothing is
            // added.
            let mean = levels.mean_sigma(gas);
            let sigma = levels.interior()[n - 2];
            assert!(sigma > 0.5 * (mean[n - 2] + mean[n - 1]));
            let linear: Vec<f64> = (0..n).map(|k| 400.0 - 150.0 * mean[k]).collect();
            let hat = 0.5 * (linear[n - 2] + linear[n - 1]);
            assert_eq!(mixed.face_theta(1.0, &linear), hat);
            // A top-heavy pair above: no warmer than the layer above's mean.
            let mut top_heavy = linear.clone();
            top_heavy[n - 3] = top_heavy[n - 2] - 5.0;
            assert_eq!(mixed.face_theta(1.0, &top_heavy), top_heavy[n - 2]);
        }
        // Two layers have nothing to extrapolate from.
        let two = TopCorrection::new(TopTransport::WellMixed, &Levels::two(0.8), gas, 9.81);
        assert_eq!(two.face_theta(1.0, &[300.0, 260.0]), 280.0);
        assert_eq!(two.face_theta(-1.0, &[300.0, 260.0]), 260.0);
    }
}
