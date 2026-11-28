//! Moist physics of one layered column: convection, large-scale
//! condensation, re-evaporation of falling rain, rain or snow, and the
//! clouds the radiation sees. Pure functions of the column's state, so the
//! 3-D model ([`crate::ColumnPhysics`]) and tests share them.
//!
//! # Humidity within a layer
//!
//! Each layer carries its mean specific humidity `qₖ`. Within the layer,
//! relative humidity follows the Manabe–Wetherald shape (moistest at the
//! bottom) scaled to hold `qₖ`, and temperature follows the radiation's
//! in-layer lapse rate ([`crate::radiation::layer_saturation`]; in the top
//! layer, with [`RadiationParams::capped_top_profile`], the profile of the
//! layer below continued upward, no colder than the top layer's own
//! temperature). The layer's relative humidity is `qₖ / q̄*ₖ`, its water
//! over its saturation capacity.
//!
//! # Convection: Betts–Miller relaxation
//!
//! A parcel of surface air (the lowest layer extrapolated to the ground,
//! with the profile's surface humidity) is lifted: dry-adiabatically to its
//! condensation level, then along the pseudo-adiabat. Its temperature,
//! averaged over each layer, is the reference profile; in the top layer it
//! is bounded below by [`MoistureParams::stratosphere_factor`] times the
//! stratosphere's temperature, taken as the skin temperature
//! `(OLR/2σ)^{1/4}` of the column. If a layer above the lowest is colder
//! than its reference, the column is unstable: every layer from the highest
//! such one (the cloud top) down to the surface relaxes towards the
//! reference temperature and a reference humidity over
//! [`MoistureParams::convection_time`] (Betts 1986; Frierson 2007). With
//! [`MoistureParams::convection_below_top_layer`] and at least three layers,
//! the cloud top is sought from the second layer down, so the top layer
//! never convects. The reference humidity has the in-layer profile's shape
//! with [`MoistureParams::convection_humidity`] at the surface, so a layer that
//! includes the dry stratosphere is referred to a far lower mean relative
//! humidity than one near the surface:
//!
//!
//! Temperature relaxes only in the cloud layers, all but the lowest: the
//! subcloud layer (the boundary layer) keeps its temperature, as in Betts
//! (1986), and only its humidity relaxes.
//!
//! - **Deep** (the relaxation removes water): it rains out, and the
//!   cloud layers' reference temperature shifts uniformly so their heating
//!   is exactly the latent heat released (enthalpy plus latent energy is
//!   conserved).
//! - **Shallow** (it would add water): no rain. Temperature is only
//!   redistributed between the cloud layers (enthalpy conserved), and
//!   water only moves from layers above their reference humidity to those
//!   below it, at the rate the givers supply: none is created, and no layer
//!   dries faster than its own relaxation, so none is drawn below zero.
//!
//! The moist adiabat's lapse rate falls as the climate warms, so the upper
//! layers warm more than the surface: the lapse-rate feedback.
//!
//! # Large-scale condensation
//!
//! A layer more humid than its condensation threshold
//! ([`MoistureParams::condensation_humidity`]) condenses the excess over
//! [`MoistureParams::condensation_time`], with its latent heat warming the
//! layer (allowing for the warming raising the saturation, as an implicit
//! step would). The rain falls through the layers below, each of which
//! re-evaporates a share proportional to its dryness.
//!
//! # Rain or snow
//!
//! Precipitation reaching the ground is snow below freezing at the surface
//! air temperature (a linear ramp over a few kelvin). Snow releases its
//! latent heat of fusion in the lowest layer; the surface pays it back when
//! the snow melts.
//!
//! # Clouds
//!
//! Two sheets, high and low ([`CloudParams::sigma`]), each diagnosed from
//! the relative humidity of the layer it lies in. Stratiform cover grows
//! linearly with that humidity between two bounds,
//! `c = (RH − RH₁)/(RH₂ − RH₁)` clamped to [0, 1] (SPEEDY (Molteni 2003)
//! uses the square, for the most humid level; layer means vary less, and
//! the square can't give Earth's ~0.5 low cloud at its layer-mean humidity
//! ~0.63 while still leaving a condensing layer short of overcast). As in
//! SPEEDY, deep convection adds anvil cloud to the high sheet, growing with
//! the square root of its rain.
//!
//! The cover is always that of the layer of the sheet's own level. With
//! [`CloudParams::anvil_temperature`] the radiation places the high sheet
//! not at its own level but where the air, followed upward from it, is at
//! that temperature ([`crate::radiation`]), so that in a warmer column it
//! radiates from higher up at the same temperature; the low sheet stays at
//! its level.

use crate::layered::Gas;
use crate::levels::{Levels, MAX_LAYERS};
use crate::radiation::{
    LayerSaturation, RadiationParams, SaturationTable, layer_saturation, layer_saturation_into,
    saturation_humidity, specific_humidity,
};

/// Latent heat of vaporization (J kg⁻¹).
pub const LATENT_HEAT: f64 = 2.5e6;
/// Latent heat of fusion (J kg⁻¹).
pub const FUSION_HEAT: f64 = 3.34e5;
/// Gas constant of water vapour (J kg⁻¹ K⁻¹).
pub const VAPOUR_GAS_CONSTANT: f64 = 461.5;
/// Seconds per day, for rain in mm/day.
const DAY: f64 = 86_400.0;

/// Cloud parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CloudParams {
    /// Level σ of the high and low cloud sheets; each takes its cover from
    /// the layer it lies in, and the radiation places it there (the high
    /// sheet elsewhere with [`anvil_temperature`](Self::anvil_temperature)).
    /// Keep them off the layer interfaces: a sheet on one belongs to the
    /// layer above it, which at the climate's σ = 0.25 is the thin, dry
    /// layer σ 0.125–0.25, below the top one.
    pub sigma: [f64; 2],
    /// Albedo of overcast high and low cloud (0.5369, 0.2783 by default
    /// since 2026-11-28).
    pub albedo: [f64; 2],
    /// Longwave emissivity of overcast high and low cloud.
    pub emissivity: [f64; 2],
    /// Layer relative humidities at which stratiform cloud starts, high
    /// and low sheet (0.6525, 0.3485 by default since 2026-11-28).
    pub critical_humidity: [f64; 2],
    /// Layer relative humidities at which stratiform cover is complete.
    pub overcast_humidity: [f64; 2],
    /// Anvil cover per √(mm/day) of convective rain (0.04702 by default
    /// since 2026-11-28).
    pub convective: f64,
    /// Largest anvil cover.
    pub max_convective: f64,
    /// Specific humidity (kg kg⁻¹) below which low cloud thins in proportion,
    /// down to [`FREEZE_DRY_FLOOR`] of its cover; 0 for none. Vavrus &
    /// Waliser (2008)'s "freeze-dry": cold, dry air can't hold an overcast of
    /// thick cloud however near saturation it is.
    pub freeze_dry_humidity: f64,
    /// Whether the low sheet's cover also follows the inversion above the
    /// boundary layer (docs/climate/OBSERVATIONS.md O-71): its humidity's
    /// cover times `L = clamp(0.14 + 0.06 EIS, 0, 1)`, Wood & Bretherton's
    /// (2006) regression of low cloud on the column's
    /// [`estimated_inversion_strength`] (K), so that a weak lid (the
    /// tropics) holds less low cloud than a strong one (the middle and high
    /// latitudes, the cold eastern oceans) at the same humidity. `L = 1` for
    /// layers whose mean levels don't bracket σ = 0.7. False: humidity
    /// alone.
    pub inversion_cover: bool,
    /// Temperature (K) of the high sheet's top for the radiation; 0 for
    /// none. When positive, the radiation places the high sheet (its level,
    /// its layer and its temperature) where the column's in-layer
    /// temperature profile, followed upward from
    /// [`sigma`](Self::sigma)`[0]`, reaches this temperature, never below
    /// that level ([`crate::radiation::Cloud::anvil_temperature`] has the
    /// details). Its cover is still the layer's at `sigma[0]`.
    pub anvil_temperature: f64,
}

/// The least share of its cover that low cloud keeps in very dry air.
pub const FREEZE_DRY_FLOOR: f64 = 0.15;

impl Default for CloudParams {
    /// The working set for Earth on the climate's six layers: the fitted
    /// albedo, critical humidities and anvil cover are the switch of
    /// 2026-11-28's (the user's decision, `reference/earth/working.params`;
    /// the values before are `reference/earth/anchored.params` at commit
    /// c276b7e).
    fn default() -> Self {
        Self {
            sigma: [0.3, 0.9],
            albedo: [0.5369, 0.2783],
            emissivity: [1.0, 1.0],
            critical_humidity: [0.6525, 0.3485],
            overcast_humidity: [0.85, 1.0],
            convective: 0.04702,
            max_convective: 0.6,
            freeze_dry_humidity: 3.0e-3,
            inversion_cover: false,
            anvil_temperature: 0.0,
        }
    }
}

/// σ at the centre of the climate's boundary layer (σ 0.85–1).
pub const BOUNDARY_LAYER_CENTRE: f64 = 0.925;

/// Moist-physics parameters. [`Default`] is Earth-like.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MoistureParams {
    /// Layer relative humidity above which water condenses (below 1: a
    /// layer saturates in places before its mean does), for layers centred
    /// at σ = ¼, ¾ and [`BOUNDARY_LAYER_CENTRE`] (the climate's boundary
    /// layer, which holds near 0.7 without raining); layers in between
    /// interpolate linearly in the σ of their centre, and layers beyond take
    /// the nearer value. Two equal-mass layers get exactly the first two.
    /// 0.89, 0.73, 0.82 by default since 2026-11-28.
    pub condensation_humidity: [f64; 3],
    /// Large-scale condensation time (s).
    pub condensation_time: f64,
    /// Bottom-layer relative humidity below which air climbing a slope
    /// doesn't rain.
    pub orographic_humidity: f64,
    /// Surface relative humidity of convection's reference profile (the
    /// Manabe–Wetherald shape above it).
    pub convection_humidity: f64,
    /// Convective relaxation time (s).
    pub convection_time: f64,
    /// Share of the rain falling into it that a bone-dry layer re-evaporates.
    pub reevaporation: f64,
    /// Surface air temperatures (K) below which all precipitation is snow,
    /// and above which all is rain.
    pub snow_temperature: (f64, f64),
    /// Clouds.
    pub clouds: CloudParams,
    /// Whether the convective parcel finds its lifting condensation level
    /// inside the step that crosses it (false: the model before, whose
    /// crossing step is taken dry or wholly moist; O-57). See [`lift`].
    pub exact_condensation_level: bool,
    /// Factor on the stratosphere's temperature ([`MoistColumn::stratosphere`])
    /// where it bounds the top layer's convective reference from below: the
    /// lifted parcel's temperature in the top layer is no colder than
    /// `stratosphere_factor × stratosphere`. Nothing else uses it. 0.926 by
    /// default since 2026-11-28 (the top layer's temperature on its aim at
    /// 2,562 cells, O-88; it was 0.921, and 1.0 before 2026-11-24).
    pub stratosphere_factor: f64,
    /// Whether, with at least three layers, convection leaves the top layer
    /// out: the cloud top is the highest layer below the top one that is
    /// colder than its reference, and the top layer gets no convective
    /// tendency (large-scale condensation still acts on it). With fewer
    /// layers, or false, the cloud top may be the top layer.
    pub convection_below_top_layer: bool,
}

impl MoistureParams {
    /// The condensation threshold of a layer spanning `[top, bottom]` in σ
    /// ([`condensation_humidity`](Self::condensation_humidity)).
    pub fn condensation_threshold(&self, top: f64, bottom: f64) -> f64 {
        let centre = 0.5 * (top + bottom);
        let [upper, lower, boundary] = self.condensation_humidity;
        if centre <= 0.75 {
            let x = ((centre - 0.25) / 0.5).clamp(0.0, 1.0);
            upper * (1.0 - x) + lower * x
        } else {
            let x = ((centre - 0.75) / (BOUNDARY_LAYER_CENTRE - 0.75)).min(1.0);
            lower * (1.0 - x) + boundary * x
        }
    }
}

impl Default for MoistureParams {
    /// The working set for Earth on the climate's six layers: the
    /// condensation thresholds and the stratosphere factor are the switch
    /// of 2026-11-28's (the user's decision, `reference/earth/working.params`;
    /// the values before are `reference/earth/anchored.params` at commit
    /// c276b7e).
    fn default() -> Self {
        Self {
            condensation_humidity: [0.89, 0.73, 0.82],
            condensation_time: 4.0 * 3600.0,
            orographic_humidity: 0.5,
            convection_humidity: 0.7,
            convection_time: 2.0 * 3600.0,
            reevaporation: 0.5,
            snow_temperature: (271.15, 275.15),
            clouds: CloudParams::default(),
            exact_condensation_level: true,
            stratosphere_factor: 0.926,
            convection_below_top_layer: false,
        }
    }
}

/// One column's state, as the moist physics sees it.
#[derive(Clone, Debug)]
pub struct MoistColumn {
    /// Surface pressure (Pa).
    pub ps: f64,
    /// Layer temperatures, top first (K).
    pub temperature: Vec<f64>,
    /// Layer specific humidities (kg kg⁻¹).
    pub humidity: Vec<f64>,
    /// Surface air temperature (K).
    pub surface_air: f64,
    /// Surface air specific humidity (kg kg⁻¹): the convective parcel's.
    pub surface_humidity: f64,
    /// Stratosphere temperature (K): times
    /// [`MoistureParams::stratosphere_factor`], the floor of the top layer's
    /// convective reference.
    pub stratosphere: f64,
    /// Upslope ascent forcing rain out of the bottom layer's air (m s⁻¹; zero
    /// on a lee slope, or over smooth terrain).
    pub orographic_ascent: f64,
}

impl MoistColumn {
    fn view(&self) -> ColumnView<'_> {
        ColumnView {
            ps: self.ps,
            temperature: &self.temperature,
            humidity: &self.humidity,
            surface_air: self.surface_air,
            surface_humidity: self.surface_humidity,
            surface_saturation: SaturationTable::get().humidity(self.surface_air, self.ps),
            stratosphere: self.stratosphere,
            orographic_ascent: self.orographic_ascent,
        }
    }
}

/// A [`MoistColumn`] borrowed, with the surface air's saturation.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ColumnView<'a> {
    pub ps: f64,
    pub temperature: &'a [f64],
    pub humidity: &'a [f64],
    pub surface_air: f64,
    pub surface_humidity: f64,
    /// Saturation specific humidity of the surface air (kg kg⁻¹),
    /// [`SaturationTable::humidity`] at `(surface_air, ps)`.
    pub surface_saturation: f64,
    pub stratosphere: f64,
    pub orographic_ascent: f64,
}

impl ColumnView<'_> {
    /// The convective parcel's humidity: the surface air's, at most
    /// saturated.
    pub(crate) fn parcel_humidity(&self) -> f64 {
        self.surface_humidity.clamp(0.0, self.surface_saturation)
    }
}

/// The moist physics' tendencies and diagnostics for one column.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MoistTendency {
    /// Temperature tendency per layer (K s⁻¹).
    pub temperature: Vec<f64>,
    /// Specific-humidity tendency per layer (s⁻¹).
    pub humidity: Vec<f64>,
    /// Rain and snow reaching the surface (kg m⁻² s⁻¹).
    pub rain: f64,
    /// See `rain`.
    pub snow: f64,
    /// The part of the precipitation from convection (kg m⁻² s⁻¹).
    pub convective: f64,
    /// The part of the precipitation from air forced over sub-grid hills
    /// (kg m⁻² s⁻¹).
    pub orographic: f64,
    /// Water the convection adds to the lowest layer (negative if it
    /// dries it; kg m⁻² s⁻¹).
    pub convective_boundary: f64,
    /// Large-scale condensation per layer (kg m⁻² s⁻¹).
    pub condensed: Vec<f64>,
    /// Re-evaporation of falling rain per layer (kg m⁻² s⁻¹).
    pub reevaporated: Vec<f64>,
    /// Cloud cover of the high and low sheets.
    pub clouds: [f64; 2],
    /// Layer relative humidities.
    pub relative_humidity: Vec<f64>,
}

impl MoistTendency {
    /// Values in a restart row of a column with `layers` layers.
    pub(crate) fn restart_width(layers: usize) -> usize {
        7 + 5 * layers
    }

    /// Append the tendency to `row` as a restart row, in declaration order
    /// with each per-layer field written in full.
    ///
    /// # Panics
    /// If a per-layer field doesn't have `layers` values.
    pub(crate) fn push_restart_row(&self, layers: usize, row: &mut Vec<f64>) {
        let Self {
            temperature,
            humidity,
            rain,
            snow,
            convective,
            orographic,
            convective_boundary,
            condensed,
            reevaporated,
            clouds,
            relative_humidity,
        } = self;
        for field in [
            temperature,
            humidity,
            condensed,
            reevaporated,
            relative_humidity,
        ] {
            assert_eq!(field.len(), layers, "a moist tendency's layers");
        }
        row.extend(temperature);
        row.extend(humidity);
        row.extend([*rain, *snow, *convective, *orographic, *convective_boundary]);
        row.extend(condensed);
        row.extend(reevaporated);
        row.extend(clouds);
        row.extend(relative_humidity);
    }

    /// The tendency of a row written by
    /// [`push_restart_row`](Self::push_restart_row), which has
    /// [`restart_width`](Self::restart_width) values.
    pub(crate) fn from_restart_row(row: &[f64], layers: usize) -> Self {
        let (temperature, rest) = row.split_at(layers);
        let (humidity, rest) = rest.split_at(layers);
        let (scalars, rest) = rest.split_at(5);
        let (condensed, rest) = rest.split_at(layers);
        let (reevaporated, rest) = rest.split_at(layers);
        let (clouds, relative_humidity) = rest.split_at(2);
        Self {
            temperature: temperature.to_vec(),
            humidity: humidity.to_vec(),
            rain: scalars[0],
            snow: scalars[1],
            convective: scalars[2],
            orographic: scalars[3],
            convective_boundary: scalars[4],
            condensed: condensed.to_vec(),
            reevaporated: reevaporated.to_vec(),
            clouds: [clouds[0], clouds[1]],
            relative_humidity: relative_humidity.to_vec(),
        }
    }
}

/// Geometry and constants the column physics needs.
#[derive(Clone, Copy, Debug)]
pub struct Setting<'p> {
    /// Moisture parameters.
    pub params: &'p MoistureParams,
    /// Radiation parameters (for the in-layer profile).
    pub radiation: &'p RadiationParams,
    /// Gas constants.
    pub gas: Gas,
    /// The layers.
    pub levels: &'p Levels,
    /// Gravity (m s⁻²).
    pub gravity: f64,
}

impl Setting<'_> {
    fn saturation(&self, ps: f64, t: &[f64]) -> Vec<LayerSaturation> {
        layer_saturation(self.radiation, self.gas, self.levels, ps, self.gravity, t)
    }

    fn saturation_into(&self, ps: f64, t: &[f64], out: &mut [LayerSaturation]) {
        layer_saturation_into(
            self.radiation,
            self.gas,
            self.levels,
            ps,
            self.gravity,
            t,
            out,
        );
    }

    #[cfg(test)]
    fn masses(&self, ps: f64) -> Vec<f64> {
        self.levels
            .dsigma()
            .iter()
            .map(|ds| ds * ps / self.gravity)
            .collect()
    }
}

/// `dq*/dT` (K⁻¹) at temperature `t` with saturation humidity `q`
/// (Clausius–Clapeyron).
fn saturation_slope(t: f64, q: f64) -> f64 {
    LATENT_HEAT * q / (VAPOUR_GAS_CONSTANT * t * t)
}

/// Gauss–Legendre nodes on [−1, 1] (as the radiation's layer quadrature).
const GAUSS: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
];

/// Temperature of a parcel lifted from `(t, q)` at pressure `p` to pressure
/// `p_to < p`: dry adiabat (q conserved) until saturated, then the
/// pseudo-adiabat `dT/d ln p = (R T + L q*)/(c_p + L² q*/(R_v T²))`
/// (midpoint steps of at most 0.05 in ln p). Returns the temperature and
/// humidity at `p_to`.
///
/// The step in which the parcel saturates is taken dry, or wholly moist if
/// its midpoint is saturated, and the next step clips `q` to `q*` without
/// releasing that vapour's heat (O-57). [`lift_exact`] instead finds the
/// saturation point inside that step.
pub fn lift(gas: Gas, t: f64, q: f64, p: f64, p_to: f64) -> (f64, f64) {
    let (t, q, _) = lift_from(gas, t, q, p, p_to, None, false);
    (t, q)
}

/// [`lift`] with the lifting condensation level found inside its step
/// ([`MoistureParams::exact_condensation_level`]): a step that starts
/// unsaturated follows the dry adiabat exactly, `T(x) = T e^{−κx}` at
/// `p e^{−x}`; if that leaves the parcel supersaturated at the step's end,
/// the point `x*` where `q = q*` is found (to 1e-7 in `ln p`) and the rest
/// of the step, `h − x*`, is one moist midpoint step from there, ending
/// saturated. Steps that start saturated are as in [`lift`].
pub fn lift_exact(gas: Gas, t: f64, q: f64, p: f64, p_to: f64) -> (f64, f64) {
    let (t, q, _) = lift_from(gas, t, q, p, p_to, None, true);
    (t, q)
}

/// [`lift`] or [`lift_exact`] (`exact`), given the saturation humidity at
/// the start if it is known, and returning the one at the end if the last
/// step computed it.
fn lift_from(
    gas: Gas,
    t: f64,
    q: f64,
    p: f64,
    p_to: f64,
    known: Option<f64>,
    exact: bool,
) -> (f64, f64, Option<f64>) {
    lift_stepped(gas, t, q, p, p_to, known, LIFT_STEP, exact)
}

/// [`lift_from`] with steps of at most `max_step` in `ln p`.
#[allow(clippy::too_many_arguments)]
fn lift_stepped(
    gas: Gas,
    t: f64,
    q: f64,
    p: f64,
    p_to: f64,
    known: Option<f64>,
    max_step: f64,
    exact: bool,
) -> (f64, f64, Option<f64>) {
    let mut parcel = Lift::with_step(t, q, p, p_to, known, max_step, exact);
    let table = SaturationTable::get();
    while parcel.running() {
        parcel.step(gas, table);
    }
    parcel.end()
}

/// The parcel's largest step in `ln p`.
const LIFT_STEP: f64 = 0.05;

/// How closely (in `ln p`) [`lift_exact`] finds the saturation point.
const CONDENSATION_LEVEL_TOLERANCE: f64 = 1e-7;

/// A parcel part way through [`lift_from`]: its state and its steps.
#[derive(Clone, Copy, Debug)]
struct Lift {
    t: f64,
    q: f64,
    p: f64,
    p_to: f64,
    known: Option<f64>,
    /// Step in `ln p`, and the factor pressure falls by every half step.
    h: f64,
    half: f64,
    steps: u64,
    done: u64,
    /// Whether the condensation level is found inside its step
    /// ([`lift_exact`]), and then the factor `e^{−κh}` temperature falls by
    /// over a dry step (0 until a dry step needs it).
    exact: bool,
    dry: f64,
}

impl Lift {
    /// Nothing to lift.
    const IDLE: Self = Self {
        t: 0.0,
        q: 0.0,
        p: 0.0,
        p_to: 0.0,
        known: None,
        h: 0.0,
        half: 0.0,
        steps: 0,
        done: 0,
        exact: false,
        dry: 0.0,
    };

    /// A parcel at `(t, q)` and pressure `p` to lift to `p_to`, with the
    /// saturation humidity at the start if it is `known`, its condensation
    /// level found inside its step if `exact`.
    fn new(t: f64, q: f64, p: f64, p_to: f64, known: Option<f64>, exact: bool) -> Self {
        Self::with_step(t, q, p, p_to, known, LIFT_STEP, exact)
    }

    /// [`new`](Self::new) with steps of at most `max_step` in `ln p`.
    #[allow(clippy::too_many_arguments)]
    fn with_step(
        t: f64,
        q: f64,
        p: f64,
        p_to: f64,
        known: Option<f64>,
        max_step: f64,
        exact: bool,
    ) -> Self {
        let span = fms_math::ln(p / p_to);
        if span <= 0.0 {
            return Self {
                t,
                q,
                known,
                ..Self::IDLE
            };
        }
        let steps = (span / max_step).ceil().max(1.0);
        let h = span / steps;
        // Pressure falls by this factor every half step.
        let half = fms_math::exp(-0.5 * h);
        Self {
            t,
            q,
            p,
            p_to,
            known,
            h,
            half,
            steps: steps as u64,
            done: 0,
            exact,
            dry: 0.0,
        }
    }

    fn running(&self) -> bool {
        self.done < self.steps
    }

    /// One midpoint step.
    fn step(&mut self, gas: Gas, table: &SaturationTable) {
        let (r, cp) = (gas.gas_constant, gas.heat_capacity);
        let saturation_humidity = |t: f64, p: f64| specific_humidity(table.pressure(t), p);
        let moist_slope = |t: f64, qs: f64| -> f64 {
            (r * t + LATENT_HEAT * qs)
                / (cp + LATENT_HEAT * LATENT_HEAT * qs / (VAPOUR_GAS_CONSTANT * t * t))
        };
        let slope = |t: f64, qs: f64, q: f64| -> (f64, bool) {
            if q < qs {
                // Dry: θ conserved, dT/d ln p = κ T.
                (r * t / cp, false)
            } else {
                (moist_slope(t, qs), true)
            }
        };
        let (h, half) = (self.h, self.half);
        let qs = self
            .known
            .take()
            .unwrap_or_else(|| saturation_humidity(self.t, self.p));
        if self.exact && self.q < qs {
            self.exact_dry_step(gas, qs, saturation_humidity, moist_slope);
            self.done += 1;
            return;
        }
        let (s1, _) = slope(self.t, qs, self.q);
        let (t_mid, p_mid) = (self.t - 0.5 * h * s1, self.p * half);
        let (s2, saturated) = slope(t_mid, saturation_humidity(t_mid, p_mid), self.q);
        self.t -= h * s2;
        // The last step ends exactly at `p_to`.
        self.p = if self.done + 1 == self.steps {
            self.p_to
        } else {
            p_mid * half
        };
        if saturated {
            let qs = saturation_humidity(self.t, self.p);
            self.q = self.q.min(qs);
            self.known = Some(qs);
        }
        self.done += 1;
    }

    /// A step of [`lift_exact`] from an unsaturated start (saturation
    /// humidity `qs` there): exactly the dry adiabat, or, if that would end
    /// supersaturated, the dry adiabat to the saturation point and one moist
    /// midpoint step from there to the step's end.
    fn exact_dry_step(
        &mut self,
        gas: Gas,
        qs: f64,
        saturation_humidity: impl Fn(f64, f64) -> f64,
        moist_slope: impl Fn(f64, f64) -> f64,
    ) {
        let (t, q, p, h) = (self.t, self.q, self.p, self.h);
        let p_end = if self.done + 1 == self.steps {
            self.p_to
        } else {
            p * self.half * self.half
        };
        let kappa = gas.kappa();
        if self.dry == 0.0 {
            self.dry = fms_math::exp(-kappa * h);
        }
        let t_end = t * self.dry;
        let qs_end = saturation_humidity(t_end, p_end);
        if q <= qs_end {
            self.t = t_end;
            self.p = p_end;
            self.known = Some(qs_end);
            return;
        }
        // q − q* along the dry adiabat, at `x` in ln p into the step: rising
        // (q* falls) from below zero at 0 to above it at h.
        let excess =
            |x: f64| q - saturation_humidity(t * fms_math::exp(-kappa * x), p * fms_math::exp(-x));
        let x = saturation_point(excess, q - qs, h, q - qs_end);
        let (t_lcl, p_lcl) = (t * fms_math::exp(-kappa * x), p * fms_math::exp(-x));
        let qs_lcl = saturation_humidity(t_lcl, p_lcl);
        // The rest of the step, moist.
        let m = h - x;
        let t_mid = t_lcl - 0.5 * m * moist_slope(t_lcl, qs_lcl);
        let p_mid = p_lcl * fms_math::exp(-0.5 * m);
        let t_end = t_lcl - m * moist_slope(t_mid, saturation_humidity(t_mid, p_mid));
        let qs_end = saturation_humidity(t_end, p_end);
        self.t = t_end;
        self.p = p_end;
        self.q = q.min(qs_end);
        self.known = Some(qs_end);
    }

    /// Temperature, humidity and the known saturation humidity at the end.
    fn end(self) -> (f64, f64, Option<f64>) {
        (self.t, self.q, self.known)
    }
}

/// Where in `[0, b]` (in `ln p` above a dry parcel's start) the parcel
/// saturates: the root of `excess`, its `q − q*` along the dry adiabat,
/// which is `fa < 0` at 0 and `fb > 0` at `b`, found to
/// [`CONDENSATION_LEVEL_TOLERANCE`] ([`lift_exact`]'s search).
fn saturation_point(excess: impl Fn(f64) -> f64, fa: f64, b: f64, fb: f64) -> f64 {
    // Illinois (a bracketed secant). Each trial keeps half the tolerance
    // from either end, so that once the estimate is that close the next
    // trial closes the bracket; a bisection whenever four trials have
    // not halved it.
    let tolerance = CONDENSATION_LEVEL_TOLERANCE;
    let (mut a, mut fa, mut b, mut fb) = (0.0, fa, b, fb);
    let mut kept = 0i8;
    let (mut trials, mut width) = (0u32, b - a);
    while b - a > tolerance {
        let x = if trials == 4 {
            (trials, width) = (0, b - a);
            0.5 * (a + b)
        } else {
            trials += 1;
            let secant = (a * fb - b * fa) / (fb - fa);
            secant.clamp(a + 0.5 * tolerance, b - 0.5 * tolerance)
        };
        let fx = excess(x);
        if fx == 0.0 {
            (a, b) = (x, x);
            break;
        }
        if fx < 0.0 {
            (a, fa) = (x, fx);
            if kept < 0 {
                fb *= 0.5;
            }
            kept = -1;
        } else {
            (b, fb) = (x, fx);
            if kept > 0 {
                fa *= 0.5;
            }
            kept = 1;
        }
        if b - a <= 0.5 * width {
            (trials, width) = (0, b - a);
        }
    }
    0.5 * (a + b)
}

/// The pressure (Pa) of the lifting condensation level of air at
/// temperature `t` (K), specific humidity `q` and pressure `p`, no higher
/// than `p_top`: the convective parcel's, found as [`lift_exact`] finds it
/// (the dry adiabat `T e^{−κx}` at `p e^{−x}` until `q = q*`, by the
/// saturation table). `p` itself if the air is saturated, and `p_top` if it
/// is still unsaturated there.
pub fn condensation_pressure(gas: Gas, t: f64, q: f64, p: f64, p_top: f64) -> f64 {
    let table = SaturationTable::get();
    let kappa = gas.kappa();
    let excess = |x: f64| q - table.humidity(t * fms_math::exp(-kappa * x), p * fms_math::exp(-x));
    let fa = q - table.humidity(t, p);
    if fa >= 0.0 {
        return p;
    }
    let b = fms_math::ln(p / p_top);
    let fb = excess(b);
    if b <= 0.0 || fb <= 0.0 {
        return p_top.min(p);
    }
    p * fms_math::exp(-saturation_point(excess, fa, b, fb))
}

/// The moist adiabat's potential-temperature gradient `Γ_m` (K m⁻¹) at
/// temperature `t` (K) and pressure `p` (Pa), `(g/c_p) [1 − (1 + L q*/(R T))
/// / (1 + L² q*/(c_p R_v T²))]`, with `q*` from the saturation table (Wood
/// & Bretherton 2006).
pub fn moist_potential_temperature_gradient(gas: Gas, gravity: f64, t: f64, p: f64) -> f64 {
    let (r, cp, l) = (gas.gas_constant, gas.heat_capacity, LATENT_HEAT);
    let qs = SaturationTable::get().humidity(t, p);
    gravity / cp
        * (1.0 - (1.0 + l * qs / (r * t)) / (1.0 + l * l * qs / (cp * VAPOUR_GAS_CONSTANT * t * t)))
}

/// The level σ (fraction of the surface pressure) at which
/// [`estimated_inversion_strength`] takes the free troposphere's
/// temperature (700 hPa over a 1000 hPa surface).
pub const INVERSION_SIGMA: f64 = 0.7;

/// The estimated inversion strength (K) of Wood & Bretherton (2006,
/// J. Climate 19, 6425): `EIS = LTS − Γ_m (z₀.₇ − z_LCL)`,
/// clipped below at no depth, where
///
/// - `LTS = T₀.₇ (1/0.7)^κ − T_a` is the lower-tropospheric stability, the
///   potential temperature at σ = 0.7 (`t_07`, K) less the surface air's
///   (`surface_air`, K), both referred to the surface pressure `ps` (Pa);
/// - `Γ_m` is [`moist_potential_temperature_gradient`] at
///   `(T_a + T₀.₇)/2` and `0.85 ps`;
/// - `z₀.₇ = (R T_a/g) ln(1/0.7)` and `z_LCL = (R T_a/g) ln(ps/p_lcl)`
///   are the heights of σ = 0.7 and of the surface air's lifting
///   condensation level (`p_lcl`, Pa; [`condensation_pressure`]).
pub fn estimated_inversion_strength(
    gas: Gas,
    gravity: f64,
    ps: f64,
    surface_air: f64,
    t_07: f64,
    p_lcl: f64,
) -> f64 {
    let kappa = gas.kappa();
    let lts = t_07 * fms_math::pow(1.0 / INVERSION_SIGMA, kappa) - surface_air;
    let t_85 = 0.5 * (surface_air + t_07);
    let gradient = moist_potential_temperature_gradient(gas, gravity, t_85, 0.85 * ps);
    let scale_height = gas.gas_constant * surface_air / gravity;
    let z_07 = scale_height * fms_math::ln(1.0 / INVERSION_SIGMA);
    let z_lcl = scale_height * fms_math::ln(ps / p_lcl);
    lts - gradient * (z_07 - z_lcl).max(0.0)
}

/// Low cloud fraction at no inversion in Wood & Bretherton's (2006,
/// J. Climate 19, 6425) regression of low cloud on the estimated inversion
/// strength, `0.14 + 0.06 EIS`.
pub const LOW_CLOUD_AT_NO_INVERSION: f64 = 0.14;
/// Low cloud fraction per kelvin of estimated inversion strength (K⁻¹) in
/// Wood & Bretherton's (2006, J. Climate 19, 6425) regression,
/// `0.14 + 0.06 EIS`.
pub const LOW_CLOUD_PER_INVERSION: f64 = 0.06;

/// The share of its humidity's cover the low sheet keeps under an
/// inversion of strength `eis` (K) ([`CloudParams::inversion_cover`]):
/// Wood & Bretherton's regression clamped to [0, 1].
pub fn inversion_share(eis: f64) -> f64 {
    (LOW_CLOUD_AT_NO_INVERSION + LOW_CLOUD_PER_INVERSION * eis).clamp(0.0, 1.0)
}

/// The temperature (K) at σ = [`INVERSION_SIGMA`] of a column with layer
/// temperatures `t` (top first): the layers' potential temperatures
/// interpolated linearly in σ between the two layers whose mean levels
/// ([`Levels::mean_sigma`], the level whose Exner function is the layer's
/// mean) bracket it. `None` if no two do.
pub fn inversion_level_temperature(gas: Gas, levels: &Levels, t: &[f64]) -> Option<f64> {
    let kappa = gas.kappa();
    let mean = levels.mean_sigma(gas);
    let n = levels.count();
    let j = (0..n.saturating_sub(1))
        .find(|&j| mean[j] <= INVERSION_SIGMA && INVERSION_SIGMA <= mean[j + 1])?;
    // Potential temperatures referred to the surface pressure, `T σ̄^{−κ}`.
    let theta = |k: usize| t[k] / fms_math::pow(mean[k], kappa);
    let x = (INVERSION_SIGMA - mean[j]) / (mean[j + 1] - mean[j]);
    let theta_07 = theta(j) + (theta(j + 1) - theta(j)) * x;
    Some(theta_07 * fms_math::pow(INVERSION_SIGMA, kappa))
}

/// The share of the low sheet's cover the inversion leaves a column
/// ([`CloudParams::inversion_cover`]): [`inversion_share`] of its
/// [`estimated_inversion_strength`], from its layer temperatures `t`, its
/// surface air and the convective parcel's humidity; 1 if its layers'
/// mean levels don't bracket σ = 0.7.
pub(crate) fn column_inversion_share(setting: &Setting, column: &ColumnView, t: &[f64]) -> f64 {
    let gas = setting.gas;
    let Some(t_07) = inversion_level_temperature(gas, setting.levels, t) else {
        return 1.0;
    };
    let (ps, t_a) = (column.ps, column.surface_air);
    let p_lcl = condensation_pressure(gas, t_a, column.parcel_humidity(), ps, INVERSION_SIGMA * ps);
    inversion_share(estimated_inversion_strength(
        gas,
        setting.gravity,
        ps,
        t_a,
        t_07,
        p_lcl,
    ))
}

/// Columns whose convective parcels [`convective_references`] lifts side
/// by side (each still exactly as alone: interleaving their steps only
/// overlaps their latencies).
pub(crate) const LANES: usize = 4;

/// The convective reference: layer-mean temperatures of a surface-air
/// parcel lifted through the column (the top layer's bounded below by
/// [`MoistureParams::stratosphere_factor`] × `column.stratosphere`).
pub fn convective_reference(setting: &Setting, column: &MoistColumn, surface_q: f64) -> Vec<f64> {
    let mut reference = [[0.0; MAX_LAYERS]; 1];
    convective_references(setting, &[column.view()], &[surface_q], &mut reference);
    reference[0][..setting.levels.count()].to_vec()
}

/// [`convective_reference`] of up to [`LANES`] columns, with surface parcel
/// humidities `surface_q`, into `reference` (one per column).
pub(crate) fn convective_references(
    setting: &Setting,
    columns: &[ColumnView],
    surface_q: &[f64],
    reference: &mut [[f64; MAX_LAYERS]],
) {
    let lanes = columns.len();
    assert!(lanes <= LANES && surface_q.len() == lanes && reference.len() == lanes);
    let n = setting.levels.count();
    // Every layer's nodes, lifted through bottom up: the same for every
    // column.
    let nodes = setting.levels.quadrature_nodes(|| {
        let mut nodes = Vec::with_capacity(4 * n);
        for k in 0..n {
            let (a, b) = setting.levels.bounds(k);
            for (x, w) in GAUSS {
                nodes.push((k, 0.5 * (a + b) + 0.5 * (b - a) * x, 0.5 * w));
            }
        }
        nodes.sort_by(|a, b| b.1.total_cmp(&a.1));
        nodes
    });
    let table = SaturationTable::get();
    // Each parcel: temperature, humidity, pressure, the saturation humidity
    // if known, and whether it is at the stratosphere's floor. The parcel
    // only cools as it rises: once it is colder than the floor, the rest of
    // the top layer is at the floor.
    let mut parcels = [(0.0, 0.0, 0.0, None, false); LANES];
    // Each column's floor in the top layer.
    let mut floors = [0.0; LANES];
    for (lane, column) in columns.iter().enumerate() {
        parcels[lane] = (column.surface_air, surface_q[lane], column.ps, None, false);
        floors[lane] = setting.params.stratosphere_factor * column.stratosphere;
        reference[lane][..n].fill(0.0);
    }
    let mut lifts = [Lift::IDLE; LANES];
    for &(k, s, w) in nodes {
        for (lift, (column, &(t, q, p, known, floored))) in
            lifts.iter_mut().zip(columns.iter().zip(&parcels))
        {
            *lift = if floored {
                Lift::IDLE
            } else {
                Lift::new(
                    t,
                    q,
                    p,
                    s * column.ps,
                    known,
                    setting.params.exact_condensation_level,
                )
            };
        }
        // Side by side, each parcel's steps in its own order.
        loop {
            let mut running = false;
            for lift in &mut lifts[..lanes] {
                if lift.running() {
                    lift.step(setting.gas, table);
                    running = true;
                }
            }
            if !running {
                break;
            }
        }
        for (lane, (column, &floor)) in columns.iter().zip(&floors).enumerate() {
            let parcel = &mut parcels[lane];
            if parcel.4 {
                reference[lane][k] += w * floor;
                continue;
            }
            let (t, q, known) = lifts[lane].end();
            let floored = k == 0 && t <= floor;
            *parcel = (t, q, s * column.ps, known, floored);
            let value = if k == 0 { t.max(floor) } else { t };
            reference[lane][k] += w * value;
        }
    }
}

/// Stratiform cloud cover for layer relative humidity `rh`, from none at
/// `rh_c` to overcast at `rh_o`.
pub fn stratiform_cover(rh: f64, rh_c: f64, rh_o: f64) -> f64 {
    ((rh - rh_c) / (rh_o - rh_c)).clamp(0.0, 1.0)
}

/// The share of its cover low cloud keeps at specific humidity `q`.
fn freeze_dry_share(q: f64, freeze_dry_humidity: f64) -> f64 {
    if freeze_dry_humidity > 0.0 {
        (q / freeze_dry_humidity).clamp(FREEZE_DRY_FLOOR, 1.0)
    } else {
        1.0
    }
}

/// The moist physics of one column.
pub fn moist_physics(setting: &Setting, column: &MoistColumn) -> MoistTendency {
    let mut out = MoistTendency::default();
    moist_physics_into(setting, &column.view(), &mut out);
    out
}

/// Clear `v` and fill it with `n` zeros (keeping its storage).
fn zeroed(v: &mut Vec<f64>, n: usize) {
    v.clear();
    v.resize(n, 0.0);
}

/// [`moist_physics`] into `out`, reusing its storage.
pub(crate) fn moist_physics_into(setting: &Setting, column: &ColumnView, out: &mut MoistTendency) {
    let mut reference = [[0.0; MAX_LAYERS]; 1];
    convective_references(
        setting,
        std::slice::from_ref(column),
        &[column.parcel_humidity()],
        &mut reference,
    );
    moist_physics_with(setting, column, &reference[0], out);
}

/// [`moist_physics_into`] given the column's convective reference
/// ([`convective_references`] with [`ColumnView::parcel_humidity`]).
pub(crate) fn moist_physics_with(
    setting: &Setting,
    column: &ColumnView,
    reference: &[f64; MAX_LAYERS],
    out: &mut MoistTendency,
) {
    let p = setting.params;
    let (gas, ps) = (setting.gas, column.ps);
    let (cp, l) = (gas.heat_capacity, LATENT_HEAT);
    let levels = setting.levels;
    let n = levels.count();
    let bottom = n - 1;
    let mut m = [0.0; MAX_LAYERS];
    for (m, ds) in m.iter_mut().zip(levels.dsigma()) {
        *m = ds * ps / setting.gravity;
    }
    let m = &m[..n];
    let t = column.temperature;
    let mut q = [0.0; MAX_LAYERS];
    for (q, h) in q.iter_mut().zip(&column.humidity[..n]) {
        *q = h.max(0.0);
    }
    let q = &q[..n];
    let mut sat = [LayerSaturation::default(); MAX_LAYERS];
    setting.saturation_into(ps, t, &mut sat[..n]);
    let mut rh = [0.0; MAX_LAYERS];
    for k in 0..n {
        rh[k] = q[k] / sat[k].mean;
    }
    let rh = &rh[..n];
    zeroed(&mut out.temperature, n);
    zeroed(&mut out.humidity, n);
    out.relative_humidity.clear();
    out.relative_humidity.extend_from_slice(rh);
    out.rain = 0.0;
    out.snow = 0.0;
    out.convective = 0.0;
    out.orographic = 0.0;
    out.convective_boundary = 0.0;

    // Convection, from the highest layer colder than the parcel down (below
    // the top layer, with `convection_below_top_layer` and three layers or
    // more).
    let highest = usize::from(p.convection_below_top_layer && n >= 3);
    if let Some(top) = (highest..bottom).find(|&k| reference[k] > t[k]) {
        let tau = p.convection_time;
        let mut ref_sat = [LayerSaturation::default(); MAX_LAYERS];
        setting.saturation_into(ps, &reference[..n], &mut ref_sat[..n]);
        // The subcloud (lowest) layer keeps its temperature: its reference
        // includes moist-adiabatic warming above the condensation level
        // that the well-mixed layer doesn't have.
        let (mut dt, mut dq) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
        let (dt, dq) = (&mut dt[..n - top], &mut dq[..n - top]);
        for (j, k) in (top..n).enumerate() {
            dt[j] = if k == bottom {
                0.0
            } else {
                (reference[k] - t[k]) / tau
            };
            dq[j] = (p.convection_humidity * ref_sat[k].shaped - q[k]) / tau;
        }
        let mc = &m[top..];
        let weighted = |x: &[f64]| -> f64 {
            let mut s = x[0] * mc[0];
            for (x, m) in x.iter().zip(mc).skip(1) {
                s += x * m;
            }
            s
        };
        let rain = -weighted(dq);
        let mut total = mc[0];
        for m in &mc[1..] {
            total += m;
        }
        if rain > 0.0 {
            // Deep: heating equals the latent heat released, all of it in
            // the cloud layers above the lowest (the subcloud layer keeps
            // its own relaxation; Betts 1986).
            let cloud = total - mc[mc.len() - 1];
            let c = (l * rain - cp * weighted(dt)) / (cp * cloud);
            let last = dt.len() - 1;
            dt[..last].iter_mut().for_each(|d| *d += c);
            out.convective = rain;
        } else {
            // Shallow: redistribute heat and water, conserving both. Water
            // moves only from layers above their reference to those below
            // it, at the rate the givers supply, so no layer dries faster
            // than its own relaxation (and none is drawn below zero).
            let (mut give, mut take) = (0.0, 0.0);
            for (d, m) in dq.iter().zip(mc) {
                if *d < 0.0 {
                    give -= d * m;
                } else {
                    take += d * m;
                }
            }
            let scale = if take > 0.0 { give / take } else { 0.0 };
            dq.iter_mut()
                .filter(|d| **d > 0.0)
                .for_each(|d| *d *= scale);
            let ct = -weighted(dt) / (total - mc[mc.len() - 1]);
            let last = dt.len() - 1;
            dt[..last].iter_mut().for_each(|d| *d += ct);
        }
        out.convective_boundary = dq[dq.len() - 1] * mc[mc.len() - 1];
        out.temperature[top..].copy_from_slice(dt);
        out.humidity[top..].copy_from_slice(dq);
    }

    // Large-scale condensation, per layer.
    let mut threshold = [0.0; MAX_LAYERS];
    for (k, threshold) in threshold.iter_mut().enumerate().take(n) {
        let (a, b) = levels.bounds(k);
        *threshold = p.condensation_threshold(a, b);
    }
    let mut condensed = [0.0; MAX_LAYERS];
    for k in 0..n {
        let rh_c = threshold[k];
        let excess = q[k] - rh_c * sat[k].mean;
        if excess > 0.0 {
            let gain = 1.0 + rh_c * l / cp * saturation_slope(t[k], sat[k].mean);
            let rate = excess / gain / p.condensation_time;
            condensed[k] = rate * m[k];
            out.humidity[k] -= rate;
            out.temperature[k] += l * rate / cp;
        }
    }
    // Air forced up a slope rains out in proportion to the moisture it
    // carries up, `ε ρ q w` (Smith 1979), once it's humid enough, and no
    // faster than the large-scale condensation.
    if column.orographic_ascent > 0.0 {
        let density = ps / (gas.gas_constant * column.surface_air);
        let humid =
            ((rh[bottom] - p.orographic_humidity) / (1.0 - p.orographic_humidity)).clamp(0.0, 1.0);
        let rate = q[bottom]
            * humid
            * (column.orographic_ascent * density / m[bottom]).min(1.0 / p.condensation_time);
        out.orographic = rate * m[bottom];
        out.humidity[bottom] -= rate;
        out.temperature[bottom] += l * rate / cp;
    }
    // Rain from above re-evaporates partly in each layer it falls through,
    // up to that layer's condensation threshold.
    let mut evaporated = [0.0; MAX_LAYERS];
    let mut falling = condensed[0];
    for k in 1..n {
        let room = ((threshold[k] * sat[k].mean - q[k]) * m[k] / p.condensation_time).max(0.0);
        evaporated[k] = (p.reevaporation * (1.0 - rh[k]).clamp(0.0, 1.0) * falling).min(room);
        out.humidity[k] += evaporated[k] / m[k];
        out.temperature[k] -= l * evaporated[k] / (cp * m[k]);
        falling += condensed[k] - evaporated[k];
    }

    // Rain or snow.
    let mut total = out.convective + out.orographic;
    for c in &condensed[..n] {
        total += c;
    }
    for e in &evaporated[..n] {
        total -= e;
    }
    let (cold, warm) = p.snow_temperature;
    let snow_share = ((warm - column.surface_air) / (warm - cold)).clamp(0.0, 1.0);
    out.snow = snow_share * total;
    out.rain = total - out.snow;
    out.temperature[bottom] += FUSION_HEAT * out.snow / (cp * m[bottom]);
    out.condensed.clear();
    out.condensed.extend_from_slice(&condensed[..n]);
    out.reevaporated.clear();
    out.reevaporated.extend_from_slice(&evaporated[..n]);

    // Clouds.
    let c = &p.clouds;
    let anvil = (c.convective * (out.convective * DAY).sqrt()).min(c.max_convective);
    let cover = |sheet: usize| {
        let k = levels.layer_of(c.sigma[sheet]);
        stratiform_cover(
            rh[k],
            c.critical_humidity[sheet],
            c.overcast_humidity[sheet],
        )
    };
    let low_share = freeze_dry_share(q[levels.layer_of(c.sigma[1])], c.freeze_dry_humidity);
    let low = if c.inversion_cover {
        cover(1) * column_inversion_share(setting, column, t) * low_share
    } else {
        cover(1) * low_share
    };
    out.clouds = [1.0 - (1.0 - cover(0)) * (1.0 - anvil), low];
}

/// The surface humidity (kg kg⁻¹) of the lowest layer's profile for surface
/// air at temperature `surface_air`, capped at saturation.
pub fn surface_humidity(
    setting: &Setting,
    ps: f64,
    temperature: &[f64],
    q_lowest: f64,
    surface_air: f64,
) -> f64 {
    let sat = setting.saturation(ps, temperature);
    let q_star = saturation_humidity(surface_air, ps);
    (q_lowest.max(0.0) / sat[sat.len() - 1].shaped * q_star).min(q_star)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two() -> &'static Levels {
        static L: std::sync::OnceLock<Levels> = std::sync::OnceLock::new();
        L.get_or_init(|| Levels::two(0.5))
    }

    fn setting<'p>(
        params: &'p MoistureParams,
        radiation: &'p RadiationParams,
        levels: &'p Levels,
    ) -> Setting<'p> {
        Setting {
            params,
            radiation,
            gas: Gas::EARTH_AIR,
            levels,
            gravity: 9.81,
        }
    }

    /// A column with layer temperatures `temperature` and relative
    /// humidities interpolated from `rh` (at σ = ¼ and ¾) at each layer's
    /// centre.
    fn column(temperature: Vec<f64>, rh: [f64; 2], surface_air: f64, s: &Setting) -> MoistColumn {
        let levels = s.levels;
        let sat = s.saturation(1e5, &temperature);
        let humidity = (0..levels.count())
            .map(|k| {
                let (a, b) = levels.bounds(k);
                let x = ((0.5 * (a + b) - 0.25) / 0.5).clamp(0.0, 1.0);
                (rh[0] * (1.0 - x) + rh[1] * x) * sat[k].mean
            })
            .collect::<Vec<f64>>();
        let bottom = levels.count() - 1;
        MoistColumn {
            ps: 1e5,
            surface_humidity: surface_humidity(s, 1e5, &temperature, humidity[bottom], surface_air),
            humidity,
            temperature,
            surface_air,
            stratosphere: 210.0,
            orographic_ascent: 0.0,
        }
    }

    /// Layer means of the temperature profile `T_s σ^β`, no colder than
    /// `floor`.
    fn profile(s: &Setting, surface: f64, beta: f64, floor: f64) -> Vec<f64> {
        (0..s.levels.count())
            .map(|k| {
                let (a, b) = s.levels.bounds(k);
                GAUSS
                    .iter()
                    .map(|&(x, w)| {
                        let sigma = 0.5 * (a + b) + 0.5 * (b - a) * x;
                        0.5 * w * (surface * fms_math::pow(sigma, beta)).max(floor)
                    })
                    .sum()
            })
            .collect()
    }

    /// Tropical, unstable (every layer 3 K colder than the lifted surface
    /// parcel); midlatitude, stable and saturated; polar, snowing.
    fn columns(s: &Setting) -> [MoistColumn; 3] {
        let tropical = {
            let (rh, surface_air) = ([0.3, 0.8], 300.0);
            let c = column(profile(s, 300.0, 0.19, 200.0), rh, surface_air, s);
            let reference = convective_reference(s, &c, c.surface_humidity);
            column(
                reference.iter().map(|t| t - 3.0).collect(),
                rh,
                surface_air,
                s,
            )
        };
        [
            tropical,
            column(profile(s, 285.0, 0.1, 215.0), [0.6, 0.9], 285.0, s),
            column(profile(s, 262.0, 0.08, 205.0), [0.5, 0.85], 262.0, s),
        ]
    }

    fn layer_sets() -> Vec<Levels> {
        vec![
            Levels::two(0.5),
            Levels::new(&[0.4, 0.85]),
            Levels::equal_mass(5),
        ]
    }

    /// The climate's six layers, and six others (σ 0.25, 0.4, 0.55, 0.7, 0.85).
    fn deep_layer_sets() -> Vec<Levels> {
        vec![
            Levels::new(&crate::column_physics::CLIMATE_LEVELS),
            Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]),
        ]
    }

    fn with_factor(stratosphere_factor: f64) -> MoistureParams {
        MoistureParams {
            stratosphere_factor,
            ..MoistureParams::default()
        }
    }

    fn below_top() -> MoistureParams {
        MoistureParams {
            convection_below_top_layer: true,
            ..MoistureParams::default()
        }
    }

    #[test]
    // Layers index the masses and both tendencies together.
    #[allow(clippy::needless_range_loop)]
    fn columns_conserve_energy_and_water() {
        let capped = RadiationParams {
            capped_top_profile: true,
            ..RadiationParams::default()
        };
        let moistures = [
            MoistureParams::default(),
            with_factor(0.9),
            below_top(),
            MoistureParams {
                stratosphere_factor: 0.9,
                ..below_top()
            },
        ];
        for (p, r, levels) in moistures.into_iter().flat_map(|p| {
            [RadiationParams::default(), capped]
                .into_iter()
                .flat_map(move |r| layer_sets().into_iter().map(move |l| (p, r, l)))
        }) {
            let s = setting(&p, &r, &levels);
            let cp = s.gas.heat_capacity;
            for c in columns(&s) {
                let out = moist_physics(&s, &c);
                let m = s.masses(c.ps);
                let (mut heating, mut water, mut heat_scale, mut water_scale) =
                    (0.0, 0.0, 0.0, 0.0);
                for k in 0..levels.count() {
                    heating += cp * m[k] * out.temperature[k];
                    water += m[k] * out.humidity[k];
                    heat_scale += cp * m[k] * out.temperature[k].abs();
                    water_scale += m[k] * out.humidity[k].abs();
                }
                let precipitation = out.rain + out.snow;
                let latent = LATENT_HEAT * precipitation + FUSION_HEAT * out.snow;
                assert!(precipitation >= 0.0 && out.rain >= 0.0 && out.snow >= 0.0);
                // To round-off of the layers' (partly cancelling) terms.
                assert!(
                    (heating - latent).abs() < 1e-12 * heat_scale.max(1e-3),
                    "{} layers: {heating} vs {latent}",
                    levels.count()
                );
                assert!(
                    (water + precipitation).abs() < 1e-12 * water_scale.max(1e-12),
                    "{} layers: {water} vs {precipitation}",
                    levels.count()
                );
            }
        }
    }

    #[test]
    fn orographic_rain_takes_its_water_and_heat_from_the_bottom_layer() {
        let (p, r) = (MoistureParams::default(), RadiationParams::default());
        for levels in layer_sets() {
            let s = setting(&p, &r, &levels);
            let [_, base, _] = columns(&s);
            let bottom = levels.count() - 1;
            let mass = levels.dsigma()[bottom] * base.ps / s.gravity;
            let lifted = MoistColumn {
                orographic_ascent: 0.02,
                ..base.clone()
            };
            let (with, without) = (moist_physics(&s, &lifted), moist_physics(&s, &base));
            assert_eq!(without.orographic, 0.0);
            assert!(with.orographic > 0.0);
            let total = |t: &MoistTendency| t.rain + t.snow;
            assert!((total(&with) - total(&without) - with.orographic).abs() < 1e-15);
            let dried = (without.humidity[bottom] - with.humidity[bottom]) * mass;
            assert!((dried - with.orographic).abs() < 1e-15 * mass);
            let warmed = (with.temperature[bottom] - without.temperature[bottom])
                * s.gas.heat_capacity
                * mass;
            let expected = (LATENT_HEAT
                + FUSION_HEAT * (with.snow - without.snow) / with.orographic)
                * with.orographic;
            assert!((warmed - expected).abs() < 1e-9 * expected.abs());
            // Too dry to rain, however hard it climbs.
            let t = base.temperature.clone();
            let air = base.surface_air;
            let dry = MoistColumn {
                orographic_ascent: 0.02,
                ..column(t, [0.1, 0.3], air, &s)
            };
            assert_eq!(moist_physics(&s, &dry).orographic, 0.0);
        }
    }

    #[test]
    fn convection_rains_where_the_column_is_unstable() {
        let (p, r) = (MoistureParams::default(), RadiationParams::default());
        for levels in layer_sets() {
            let s = setting(&p, &r, &levels);
            let [tropical, midlatitude, polar] = columns(&s).map(|c| moist_physics(&s, &c));
            let n = levels.count();
            // Warm, moist surface air under cold upper layers: deep
            // convection dries the column, warms the cloud layers and
            // rains; convection only dries the subcloud layer.
            assert!(tropical.convective > 0.0, "{n}");
            assert!(
                tropical.temperature[..n - 1].iter().all(|&t| t > 0.0),
                "{n}"
            );
            assert!(tropical.humidity[n - 1] < 0.0, "{n}");
            assert!(tropical.clouds[0] > 0.0);
            // A stable column doesn't convect; saturated layers condense.
            assert_eq!(midlatitude.convective, 0.0, "{n}");
            assert!(midlatitude.rain > 0.0 && midlatitude.clouds[1] > 0.5, "{n}");
            // Below freezing at the surface, it snows.
            assert!(polar.snow > 0.0 && polar.rain == 0.0, "{n}");
        }
    }

    /// The factor is 0.926 by default; at 1 the floor is the stratosphere's
    /// temperature itself: only the product of the two matters.
    #[test]
    fn the_stratosphere_factor_is_0_926_by_default_and_only_the_product_matters() {
        assert_eq!(MoistureParams::default().stratosphere_factor, 0.926);
        let p = with_factor(1.0);
        let r = RadiationParams::default();
        let (one, half) = (with_factor(1.0), with_factor(0.5));
        for levels in layer_sets().into_iter().chain(deep_layer_sets()) {
            let s = setting(&p, &r, &levels);
            let (s_one, s_half) = (setting(&one, &r, &levels), setting(&half, &r, &levels));
            for c in columns(&s) {
                let reference = convective_reference(&s, &c, c.surface_humidity);
                assert_eq!(
                    convective_reference(&s_one, &c, c.surface_humidity),
                    reference
                );
                // 0.5 × 2S is S exactly.
                let doubled = MoistColumn {
                    stratosphere: 2.0 * c.stratosphere,
                    ..c.clone()
                };
                assert_eq!(
                    convective_reference(&s_half, &doubled, c.surface_humidity),
                    reference
                );
            }
        }
    }

    /// A tropical parcel reaches the floor inside the top layer: a smaller
    /// factor lowers that layer's reference, no further than the lowered
    /// floor, and leaves every other layer's.
    #[test]
    fn a_smaller_stratosphere_factor_lowers_only_the_top_layers_reference() {
        let r = RadiationParams::default();
        let (one, low) = (with_factor(1.0), with_factor(0.9));
        for levels in deep_layer_sets() {
            let (s_one, s_low) = (setting(&one, &r, &levels), setting(&low, &r, &levels));
            let [tropical, ..] = columns(&s_one);
            let q = tropical.surface_humidity;
            let a = convective_reference(&s_one, &tropical, q);
            let b = convective_reference(&s_low, &tropical, q);
            let n = levels.count();
            assert!(b[0] < a[0], "{n} layers: {} vs {}", b[0], a[0]);
            assert!(b[0] >= 0.9 * tropical.stratosphere, "{n} layers: {}", b[0]);
            assert_eq!(a[1..], b[1..], "{n} layers");
        }
    }

    /// A floor far colder than the parcel anywhere: the factor changes
    /// nothing, and the reference is the one without a floor.
    #[test]
    fn a_floor_the_parcel_never_reaches_changes_nothing() {
        let r = RadiationParams::default();
        let (one, low) = (with_factor(1.0), with_factor(0.9));
        for levels in layer_sets().into_iter().chain(deep_layer_sets()) {
            let (s_one, s_low) = (setting(&one, &r, &levels), setting(&low, &r, &levels));
            for c in columns(&s_one) {
                let q = c.surface_humidity;
                let cold = MoistColumn {
                    stratosphere: 50.0,
                    ..c.clone()
                };
                let none = MoistColumn {
                    stratosphere: 0.0,
                    ..c
                };
                let unfloored = convective_reference(&s_one, &none, q);
                assert_eq!(convective_reference(&s_one, &cold, q), unfloored);
                assert_eq!(convective_reference(&s_low, &cold, q), unfloored);
            }
        }
    }

    /// Convection may reach the top layer by default.
    #[test]
    fn convection_reaches_the_top_layer_by_default() {
        let p = MoistureParams::default();
        assert!(!p.convection_below_top_layer);
        let off = MoistureParams {
            convection_below_top_layer: false,
            ..MoistureParams::default()
        };
        let r = RadiationParams::default();
        for levels in layer_sets().into_iter().chain(deep_layer_sets()) {
            let (s, s_off) = (setting(&p, &r, &levels), setting(&off, &r, &levels));
            for c in columns(&s) {
                assert_eq!(moist_physics(&s_off, &c), moist_physics(&s, &c));
            }
        }
    }

    /// A tropical column that convects up to the top layer, where
    /// large-scale condensation doesn't act: with convection below the top
    /// layer, the top layer gets no tendency at all and the layers below
    /// still convect.
    #[test]
    fn convection_below_the_top_layer_leaves_the_top_layer_alone() {
        let r = RadiationParams::default();
        let (off, on) = (MoistureParams::default(), below_top());
        let sets = deep_layer_sets()
            .into_iter()
            .chain([Levels::new(&[0.4, 0.85]), Levels::equal_mass(5)]);
        for levels in sets {
            let n = levels.count();
            let (s_off, s_on) = (setting(&off, &r, &levels), setting(&on, &r, &levels));
            let [tropical, ..] = columns(&s_off);
            let (a, b) = (
                moist_physics(&s_off, &tropical),
                moist_physics(&s_on, &tropical),
            );
            // All of the top layer's tendency is convection's.
            assert_eq!(a.condensed[0], 0.0, "{n} layers");
            assert_eq!(b.condensed[0], 0.0, "{n} layers");
            assert!(a.temperature[0] != 0.0, "{n} layers");
            assert!(a.humidity[0] != 0.0, "{n} layers");
            assert_eq!(b.temperature[0], 0.0, "{n} layers");
            assert_eq!(b.humidity[0], 0.0, "{n} layers");
            // Below it, deep convection as before: the cloud layers warm and
            // the subcloud layer dries.
            assert!(b.convective > 0.0, "{n} layers");
            assert!(
                b.temperature[1..n - 1].iter().all(|&t| t > 0.0),
                "{n} layers"
            );
            assert!(b.humidity[n - 1] < 0.0, "{n} layers");
        }
    }

    /// With two layers the top layer may still convect.
    #[test]
    fn two_layers_convect_into_the_top_layer_either_way() {
        let r = RadiationParams::default();
        let (off, on) = (MoistureParams::default(), below_top());
        for levels in [Levels::two(0.5), Levels::new(&[0.4])] {
            let (s_off, s_on) = (setting(&off, &r, &levels), setting(&on, &r, &levels));
            let [tropical, ..] = columns(&s_off);
            assert!(moist_physics(&s_off, &tropical).convective > 0.0);
            for c in columns(&s_off) {
                assert_eq!(moist_physics(&s_on, &c), moist_physics(&s_off, &c));
            }
        }
    }

    #[test]
    fn two_equal_layers_get_the_condensation_thresholds_exactly() {
        let p = MoistureParams::default();
        let l = two();
        let [upper, lower, boundary] = p.condensation_humidity;
        assert_eq!(
            p.condensation_threshold(l.bounds(0).0, l.bounds(0).1),
            upper
        );
        assert_eq!(
            p.condensation_threshold(l.bounds(1).0, l.bounds(1).1),
            lower
        );
        // In between, linear in σ; beyond, the nearer value.
        let mid = p.condensation_threshold(0.4, 0.6);
        assert!((mid - 0.5 * (upper + lower)).abs() < 1e-15);
        assert_eq!(p.condensation_threshold(0.85, 1.0), boundary);
        assert_eq!(p.condensation_threshold(0.0, 0.1), upper);
    }

    #[test]
    fn parcels_follow_the_dry_then_the_moist_adiabat() {
        let gas = Gas::EARTH_AIR;
        // Dry: θ conserved.
        let (t, q) = lift(gas, 300.0, 0.0, 1e5, 5e4);
        assert!((t / gas.exner(5e4) - 300.0).abs() < 0.01, "{t}");
        assert_eq!(q, 0.0);
        // Saturated from the start: warmer than the dry adiabat, and keeps
        // only what saturation allows.
        let q0 = saturation_humidity(300.0, 1e5);
        let (t, q) = lift(gas, 300.0, q0, 1e5, 5e4);
        assert!(t > 300.0 * gas.exner(5e4) + 15.0, "{t}");
        assert!((q - saturation_humidity(t, 5e4)).abs() < 1e-4 * q0);
        // Saturated at 300 K and 1000 hPa (θₑ ≈ 360 K): ~274 K at 500 hPa.
        assert!((270.0..280.0).contains(&t), "{t}");
    }

    #[test]
    fn cloud_cover_grows_with_humidity() {
        let c = CloudParams::default();
        let cover = |rh| stratiform_cover(rh, c.critical_humidity[1], c.overcast_humidity[1]);
        assert_eq!(cover(0.2), 0.0);
        assert!(cover(0.5) < cover(0.7) && cover(0.7) < 1.0);
        assert_eq!(cover(1.2), 1.0);
    }

    /// The anvil temperature moves the high sheet only for the radiation:
    /// the moist physics, its cover included, is the same with it on.
    #[test]
    fn the_anvil_temperature_leaves_the_cover_alone() {
        // The critical humidities the test was written with: the defaults
        // since 2026-11-28 (0.6525, 0.3485) leave these columns without high
        // cloud.
        let off = MoistureParams {
            clouds: CloudParams {
                critical_humidity: [0.312, 0.6064],
                ..CloudParams::default()
            },
            ..MoistureParams::default()
        };
        let on = MoistureParams {
            clouds: CloudParams {
                anvil_temperature: 220.0,
                ..off.clouds
            },
            ..off
        };
        for radiation in [
            RadiationParams::default(),
            RadiationParams {
                capped_top_profile: true,
                ..RadiationParams::default()
            },
        ] {
            for levels in deep_layer_sets() {
                let (a, b) = (
                    setting(&off, &radiation, &levels),
                    setting(&on, &radiation, &levels),
                );
                for c in columns(&a) {
                    let (without, with) = (moist_physics(&a, &c), moist_physics(&b, &c));
                    assert!(without.clouds[0] > 0.0, "{:?}", without.clouds);
                    assert_eq!(with.clouds, without.clouds);
                    assert_eq!(with, without);
                }
            }
        }
    }

    #[test]
    fn low_cloud_thins_only_in_dry_air() {
        // Off, whatever the humidity.
        assert_eq!(freeze_dry_share(1e-5, 0.0), 1.0);
        assert_eq!(freeze_dry_share(4e-3, 3e-3), 1.0);
        assert!((freeze_dry_share(1.5e-3, 3e-3) - 0.5).abs() < 1e-12);
        assert_eq!(freeze_dry_share(1e-5, 3e-3), FREEZE_DRY_FLOOR);
    }

    fn inversion_on() -> MoistureParams {
        MoistureParams {
            clouds: CloudParams {
                inversion_cover: true,
                ..CloudParams::default()
            },
            ..MoistureParams::default()
        }
    }

    /// Surface air at `t` (K) and 1000 hPa, 80% saturated, and its
    /// condensation level's pressure (Pa) up to σ = 0.7.
    fn humid_surface_air(t: f64) -> (f64, f64) {
        let gas = Gas::EARTH_AIR;
        let q = 0.8 * SaturationTable::get().humidity(t, 1e5);
        (q, condensation_pressure(gas, t, q, 1e5, 0.7e5))
    }

    #[test]
    fn the_estimated_inversion_strength_of_a_standard_lapse_rate() {
        let gas = Gas::EARTH_AIR;
        let g = 9.81;
        let (ps, t_a) = (1e5, 288.0);
        let (r, cp) = (gas.gas_constant, gas.heat_capacity);
        let t_07 = t_a * fms_math::pow(0.7, r * 0.0065 / g);
        let (_, p_lcl) = humid_surface_air(t_a);
        assert!(p_lcl < ps && p_lcl > 0.7 * ps, "{p_lcl}");
        // Longhand.
        let kappa = r / cp;
        let lts = t_07 * fms_math::pow(1.0 / 0.7, kappa) - t_a;
        let t_85 = 0.5 * (t_a + t_07);
        let qs = SaturationTable::get().humidity(t_85, 0.85 * ps);
        let numerator = 1.0 + LATENT_HEAT * qs / (r * t_85);
        let denominator =
            1.0 + LATENT_HEAT * LATENT_HEAT * qs / (cp * VAPOUR_GAS_CONSTANT * t_85 * t_85);
        let gamma = g / cp * (1.0 - numerator / denominator);
        let z_07 = r * t_a / g * fms_math::ln(1.0 / 0.7);
        let z_lcl = r * t_a / g * fms_math::ln(ps / p_lcl);
        let expected = lts - gamma * (z_07 - z_lcl).max(0.0);
        let eis = estimated_inversion_strength(gas, g, ps, t_a, t_07, p_lcl);
        assert!(
            ((eis - expected) / expected).abs() < 1e-9,
            "{eis} {expected}"
        );
        assert!(-2.0 < eis && eis < 6.0, "{eis}");
    }

    #[test]
    fn the_condensation_level_is_where_the_dry_adiabat_saturates() {
        let gas = Gas::EARTH_AIR;
        let table = SaturationTable::get();
        let (t, ps) = (288.0, 1e5);
        let (q, p_lcl) = humid_surface_air(t);
        // The dry adiabat a little below and above it.
        let excess = |p: f64| q - table.humidity(t * fms_math::pow(p / ps, gas.kappa()), p);
        assert!(excess(p_lcl * (1.0 + 1e-6)) < 0.0 && excess(p_lcl * (1.0 - 1e-6)) > 0.0);
        // Saturated air condenses where it is; air too dry to saturate
        // below the top stops there.
        let qs = table.humidity(t, ps);
        assert_eq!(condensation_pressure(gas, t, qs, ps, 0.7e5), ps);
        assert_eq!(condensation_pressure(gas, t, 1e-4, ps, 0.7e5), 0.7e5);
    }

    #[test]
    fn the_inversion_strength_follows_the_air_above_and_below() {
        let (gas, g) = (Gas::EARTH_AIR, 9.81);
        let (ps, t_a, t_07, d) = (1e5, 288.0, 270.0, 0.1);
        let (_, p_lcl) = humid_surface_air(t_a);
        let eis = |t_a: f64, t_07: f64| estimated_inversion_strength(gas, g, ps, t_a, t_07, p_lcl);
        // Raising T₀.₇ raises EIS by its potential temperature's rise, once
        // the moist gradient's own change (at T₈₅ up by half as much) is
        // put back.
        let rise = eis(t_a, t_07 + d) - eis(t_a, t_07);
        let depth = gas.gas_constant * t_a / g * fms_math::ln(1e5 / 0.7e5)
            - gas.gas_constant * t_a / g * fms_math::ln(ps / p_lcl);
        let gradient = |t: f64| moist_potential_temperature_gradient(gas, g, t, 0.85 * ps);
        let t_85 = 0.5 * (t_a + t_07);
        let held = rise + (gradient(t_85 + 0.5 * d) - gradient(t_85)) * depth;
        let theta_rise = d * fms_math::pow(1.0 / 0.7, gas.kappa());
        assert!(
            ((held - theta_rise) / theta_rise).abs() < 1e-9,
            "{held} {theta_rise}"
        );
        assert!(rise > 0.0);
        assert!(eis(t_a + d, t_07) < eis(t_a, t_07));
    }

    #[test]
    fn a_strong_lid_holds_more_low_cloud_than_a_weak_one() {
        assert_eq!(inversion_share(-10.0), 0.0);
        assert_eq!(inversion_share(50.0), 1.0);
        assert!((inversion_share(5.0) - 0.44).abs() < 1e-15);
        let (radiation, levels) = (RadiationParams::default(), Levels::new(&[0.25, 0.5, 0.85]));
        let (on, off) = (inversion_on(), MoistureParams::default());
        let (s_on, s_off) = (
            setting(&on, &radiation, &levels),
            setting(&off, &radiation, &levels),
        );
        // The same bottom layer and surface air, with warm or cold air in
        // the layer at σ 0.7.
        let rh = [0.5, 0.8];
        let lid = |above: f64| column(vec![220.0, 245.0, above, 284.0], rh, 288.0, &s_on);
        let (strong, weak) = (lid(275.0), lid(268.0));
        let cover = |s: &Setting, c: &MoistColumn| moist_physics(s, c).clouds[1];
        let (low_strong, low_weak) = (cover(&s_on, &strong), cover(&s_on, &weak));
        assert!(low_strong > low_weak, "{low_strong} {low_weak}");
        for c in [&strong, &weak] {
            let share = column_inversion_share(&s_on, &c.view(), &c.temperature);
            assert!(share > 0.0 && share < 1.0, "{share}");
            let (with, without) = (cover(&s_on, c), cover(&s_off, c));
            assert!(without > 0.0 && without < 1.0, "{without}");
            assert!((with - without * share).abs() < 1e-15, "{with} {without}");
        }
        // Clamped: a deep inversion keeps all the cover, a column cooling
        // fast with height none.
        let share = |c: &MoistColumn| column_inversion_share(&s_on, &c.view(), &c.temperature);
        assert_eq!(share(&lid(300.0)), 1.0);
        assert_eq!(share(&lid(240.0)), 0.0);
    }

    #[test]
    fn without_the_inversion_the_low_cover_is_as_before() {
        let radiation = RadiationParams::default();
        let p = MoistureParams::default();
        let c = p.clouds;
        for levels in layer_sets().into_iter().chain(deep_layer_sets()) {
            let s = setting(&p, &radiation, &levels);
            for column in columns(&s) {
                let out = moist_physics(&s, &column);
                let (high, low) = (levels.layer_of(c.sigma[0]), levels.layer_of(c.sigma[1]));
                let rh = &out.relative_humidity;
                let anvil = (c.convective * (out.convective * DAY).sqrt()).min(c.max_convective);
                let expected = [
                    1.0 - (1.0
                        - stratiform_cover(
                            rh[high],
                            c.critical_humidity[0],
                            c.overcast_humidity[0],
                        ))
                        * (1.0 - anvil),
                    stratiform_cover(rh[low], c.critical_humidity[1], c.overcast_humidity[1])
                        * freeze_dry_share(column.humidity[low].max(0.0), c.freeze_dry_humidity),
                ];
                assert_eq!(out.clouds.map(f64::to_bits), expected.map(f64::to_bits));
            }
        }
    }

    #[test]
    fn layers_that_do_not_bracket_the_lid_keep_their_cover() {
        let radiation = RadiationParams::default();
        let (on, off) = (inversion_on(), MoistureParams::default());
        for levels in [Levels::new(&[]), Levels::new(&[0.2])] {
            assert_eq!(
                inversion_level_temperature(Gas::EARTH_AIR, &levels, &[250.0, 280.0]),
                None
            );
            let (s_on, s_off) = (
                setting(&on, &radiation, &levels),
                setting(&off, &radiation, &levels),
            );
            for c in columns(&s_on) {
                assert_eq!(
                    column_inversion_share(&s_on, &c.view(), &c.temperature),
                    1.0
                );
                let (with, without) = (moist_physics(&s_on, &c), moist_physics(&s_off, &c));
                assert_eq!(
                    with.clouds.map(f64::to_bits),
                    without.clouds.map(f64::to_bits)
                );
            }
        }
    }

    /// The largest temperature error (K) of parcels from 1000 hPa at
    /// `temperatures` (K) with starting relative humidity `rh`, lifted to
    /// `pressures` (Pa) in steps of at most `step` (the condensation level
    /// found inside its step if `exact`), against steps of 0.0005 (`exact`
    /// as `exact_reference`).
    fn lift_error(
        temperatures: &[f64],
        pressures: &[f64],
        rh: f64,
        step: f64,
        exact: bool,
        exact_reference: bool,
    ) -> f64 {
        let gas = Gas::EARTH_AIR;
        let table = SaturationTable::get();
        let mut worst = 0.0f64;
        for &t in temperatures {
            let q = rh * specific_humidity(table.pressure(t), 1e5);
            for &p_to in pressures {
                let (a, ..) = lift_stepped(gas, t, q, 1e5, p_to, None, step, exact);
                let (b, ..) = lift_stepped(gas, t, q, 1e5, p_to, None, 0.0005, exact_reference);
                worst = worst.max((a - b).abs());
            }
        }
        worst
    }

    #[test]
    fn the_condensation_level_inside_its_step_removes_the_crossing_error() {
        // O-57: at the model's step the crossing step's error was 1 to 4 K
        // for unsaturated parcels; found inside its step, every starting
        // humidity is as accurate as a parcel saturated from the start.
        let (temperatures, pressures) = ([260.0, 285.0, 310.0], [8e4, 5e4, 2e4]);
        let saturated = lift_error(&temperatures, &pressures, 1.0, LIFT_STEP, true, true);
        assert!(saturated < 0.08, "{saturated}");
        for rh in [0.3, 0.6, 0.9] {
            let error = lift_error(&temperatures, &pressures, rh, LIFT_STEP, true, true);
            assert!(error < 0.08, "RH {rh}: {error} K");
            let before = lift_error(&temperatures, &pressures, rh, LIFT_STEP, false, false);
            assert!(before > 0.3, "RH {rh}: {before} K before");
        }
        // Saturated parcels, and dry ones, are lifted as before.
        let gas = Gas::EARTH_AIR;
        let table = SaturationTable::get();
        let q0 = specific_humidity(table.pressure(300.0), 1e5);
        assert_eq!(
            lift(gas, 300.0, q0, 1e5, 5e4),
            lift_exact(gas, 300.0, q0, 1e5, 5e4)
        );
        let (t, q) = lift_exact(gas, 300.0, 0.0, 1e5, 5e4);
        assert!((t / gas.exner(5e4) - 300.0).abs() < 1e-9, "{t}");
        assert_eq!(q, 0.0);
        // A parcel that saturates on the way ends saturated.
        let q = 0.6 * specific_humidity(table.pressure(300.0), 1e5);
        let (t, q_end) = lift_exact(gas, 300.0, q, 1e5, 5e4);
        assert_eq!(q_end, specific_humidity(table.pressure(t), 5e4));
    }

    /// O-57's table, before and after the condensation level is found inside
    /// its step: `cargo test -p fms-atmos --release lift_error_table --
    /// --ignored --nocapture`.
    #[test]
    #[ignore = "prints a table"]
    fn lift_error_table() {
        let temperatures: Vec<f64> = (0..=12).map(|i| 250.0 + 5.0 * f64::from(i)).collect();
        let pressures: Vec<f64> = (0..=14).map(|i| 9e4 - 5e3 * f64::from(i)).collect();
        for (name, exact, exact_reference) in [
            ("before (reference: before at 0.0005)", false, false),
            ("before (reference: exact at 0.0005)", false, true),
            ("exact (reference: exact at 0.0005)", true, true),
        ] {
            println!("{name}");
            println!("| RH | 0.1 | 0.05 | 0.005 | 0.001 |");
            for rh in [0.3, 0.6, 0.9, 1.0] {
                let row: Vec<String> = [0.1, 0.05, 0.005, 0.001]
                    .iter()
                    .map(|&step| {
                        let e =
                            lift_error(&temperatures, &pressures, rh, step, exact, exact_reference);
                        format!("{e:.3} K")
                    })
                    .collect();
                println!("| {rh} | {} |", row.join(" | "));
            }
        }
    }

    /// The convective reference's cost with the condensation level found
    /// inside its step against without, on the climate's six layers:
    /// `cargo test -p fms-atmos --release convective_reference_cost --
    /// --ignored --nocapture`. Rough: a shared machine.
    #[test]
    #[ignore = "a timing"]
    fn convective_reference_cost() {
        let levels = Levels::new(&crate::column_physics::CLIMATE_LEVELS);
        let radiation = RadiationParams::default();
        let table = SaturationTable::get();
        // Surface air from 250 to 310 K at 50 to 95% humidity, under a
        // profile 6.5 K/km-like: 64 columns.
        let columns: Vec<(MoistColumn, f64)> = (0..64)
            .map(|i| {
                let t = 250.0 + 60.0 * f64::from(i % 16) / 15.0;
                let rh = 0.5 + 0.15 * f64::from(i / 16);
                let temperature = (0..levels.count())
                    .map(|k| {
                        let (a, b) = levels.bounds(k);
                        t * fms_math::pow(0.5 * (a + b), 0.19)
                    })
                    .collect();
                let column = MoistColumn {
                    ps: 1e5,
                    temperature,
                    humidity: vec![0.0; levels.count()],
                    surface_air: t,
                    surface_humidity: 0.0,
                    stratosphere: 200.0,
                    orographic_ascent: 0.0,
                };
                (column, rh * specific_humidity(table.pressure(t), 1e5))
            })
            .collect();
        let time = |exact: bool| {
            let params = MoistureParams {
                exact_condensation_level: exact,
                ..MoistureParams::default()
            };
            let s = setting(&params, &radiation, &levels);
            let mut reference = [[0.0; MAX_LAYERS]; LANES];
            let mut best = f64::INFINITY;
            let mut sum = 0.0;
            for _ in 0..20 {
                let start = std::time::Instant::now();
                for _ in 0..200 {
                    for chunk in columns.chunks(LANES) {
                        let views: Vec<ColumnView> = chunk.iter().map(|(c, _)| c.view()).collect();
                        let q: Vec<f64> = chunk.iter().map(|&(_, q)| q).collect();
                        convective_references(&s, &views, &q, &mut reference[..chunk.len()]);
                        sum += reference[0][0];
                    }
                }
                best = best.min(start.elapsed().as_secs_f64() / (200.0 * columns.len() as f64));
            }
            std::hint::black_box(sum);
            best
        };
        for _ in 0..3 {
            let (off, on) = (time(false), time(true));
            println!(
                "per column: off {:.0} ns, on {:.0} ns ({:+.1}%)",
                off * 1e9,
                on * 1e9,
                100.0 * (on / off - 1.0)
            );
        }
    }
}
