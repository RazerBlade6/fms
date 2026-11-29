//! Semi-grey radiation for one column: shortwave absorption and reflection,
//! and two-stream longwave transfer in three spectral intervals.
//!
//! # Longwave
//!
//! The thermal spectrum (wavenumber `ν`, cm⁻¹) is split into intervals, each
//! grey:
//!
//! - **CO₂ band**: `667 ± W/2`, opaque. Its width follows the
//!   exponential-wing band model. CO₂ line strength falls off as
//!   `exp(−|ν − ν₀|/l)` away from the band centre, so the band is opaque out to
//!   where `κ(ν) · u = 1`, with `u` the pressure-broadened absorber amount
//!   `∝ C p_s² / g`. Hence `W ≈ W₀ + 2l ln(C p_s² g₀ / (C₀ p₀² g))`
//!   ([`co2_band_width`]), and the forcing is logarithmic in CO₂ because the
//!   band edges move outward into regions that emit from the warm lower
//!   atmosphere or surface (Wilson & Gea-Banacloche 2012; Jeevanjee et al.
//!   2021). `l` is fitted, not the spectroscopic 10.2 cm⁻¹ (its default:
//!   `reference/earth/anchored.params`, docs/climate/OBSERVATIONS.md O-80).
//! - **Window**: 800–1200 cm⁻¹ (less any CO₂ band), absorbed only by the
//!   water-vapour continuum (self-broadened, `∝ q e`).
//! - **Water vapour**: the rest, in two parts: the cores of the rotation and
//!   vibration bands (below 550 and above 1400 cm⁻¹), and their much weaker
//!   edges either side of the window (550–800, 1200–1400), where the CO₂
//!   band's wings also lie. Within each, water's lines span orders of magnitude in
//!   strength, so the band is split into four parts whose absorption
//!   coefficients are [`RadiationParams::water_spread`] apart and whose
//!   shares of the band are [`RadiationParams::water_weights`]
//!   ([`water_terms`]; a minimal k-distribution), each acting on the
//!   pressure-weighted water column `∫ q (p/p₀) dp/g`.
//!   As water increases the strong parts saturate and the weak ones take
//!   over, so outgoing longwave falls roughly with `ln w`, as observed,
//!   rather than collapsing once a single grey band turns opaque.
//!   With [`RadiationParams::water_rotation`] other than 1, the pure
//!   rotation band below [`RadiationParams::water_rotation_edge`] (350 cm⁻¹
//!   by default) is its own interval, as opaque as the cores times that
//!   factor.
//!
//! Each layer's Planck emission `B` (the interval's share of `σT⁴`, from
//! the exact series for the Planck integral) is treated as linear in optical
//! depth between its edges. An interface's temperature is that of the layer
//! below it, along the convective lapse rate through that layer's mean
//! temperature; the lowest layer's bottom edge is the surface air, and the
//! top layer's top is at its own mean temperature (an isothermal,
//! stratosphere-like cap). So in an opaque band a layer emits upward from its
//! top and downward from its bottom: the lowest layer warms the surface from
//! its warm base, and neighbouring layers don't spuriously exchange heat at
//! their mean temperatures. The surface is black. Optical depths are diffuse (the 1.66
//! factor is absorbed into the coefficients).
//!
//! # Water vapour
//!
//! Relative humidity is fixed (Manabe & Wetherald 1967):
//! `RH(σ) = RH_s (σ − 0.02)/0.98`. Saturation vapour pressure is Magnus over
//! water above freezing and over ice below. Within a layer, temperature
//! follows the convective lapse rate Γ through the layer's mean temperature,
//! `T(p) = Tₖ (p/pₖ)^{RΓ/g}` (pₖ: the pressure whose Exner function is the
//! layer mean). With [`RadiationParams::capped_top_profile`] the top layer
//! instead continues the profile of the layer below it upward, no colder
//! than its own mean temperature: `T(p) = max(T₁ (p/p₁)^{RΓ/g}, T₀)`.
//! Columns are integrated by Gauss–Legendre quadrature.
//!
//! # Cloud sheets
//!
//! A cloud sheet ([`Cloud`]) is infinitely thin and grey: it reflects a
//! share of sunlight without absorbing it, and absorbs and emits longwave at
//! the in-layer profile's temperature at its level. The layers are cut into
//! slabs at each sheet. A sheet with an anvil temperature
//! ([`Cloud::anvil_temperature`]; the climate's high sheet with
//! [`crate::CloudParams::anvil_temperature`]) is placed where the profile,
//! followed upward from its nominal level, reaches that temperature (in its
//! own layer, or in a capped top layer above it, no higher than where the
//! capped profile meets the top layer's temperature; at the top of its own
//! layer where the profile doesn't reach it there), so that in a warmer
//! column it sits higher at the same temperature; where the air at the
//! nominal level is no warmer, it stays there.
//!
//! # Shortwave
//!
//! Two bands, each absorbed on the way down (slant path `1/μ`) and again
//! after reflection (diffuse path): the visible, absorbed by ozone at the
//! top, and the near-infrared (a fixed share of sunlight), absorbed by water
//! vapour. Water's absorption saturates with the slant path `u` from the
//! top (transmissivity `exp(−a√u)`), so each slab absorbs what's left of the
//! band between its top and bottom paths and the column's absorption
//! doesn't depend on how it's layered. With
//! [`RadiationParams::shortwave_pressure_path`] the path is the
//! pressure-weighted water `∫ q (p/p₀) dp/g` that the longwave uses, so thin
//! air absorbs less sunlight per kilogram of water. A cloud deck at the layer interface reflects a fixed share (a
//! stand-in until the model diagnoses clouds), and the surface reflects its
//! own albedo; reflections between the two are summed exactly. Putting the
//! clouds' reflection at the surface instead, below the water vapour, would
//! make water's shortwave absorption feedback several times too strong.
//!
//! Every flux is in W m⁻² and every flux budget closes exactly: absorbed
//! sunlight minus outgoing longwave equals the net heating of the layers and
//! the surface.

use crate::layered::{Gas, REFERENCE_PRESSURE};
use crate::levels::{Levels, MAX_LAYERS};

/// Stefan–Boltzmann constant (W m⁻² K⁻⁴).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;
/// Second radiation constant `hc/k` (cm K).
const C2: f64 = 1.438_776_877;
/// Index of the visible band of sunlight.
pub const VISIBLE: usize = 0;
/// Index of the near-infrared band of sunlight.
pub const NEAR_INFRARED: usize = 1;

/// CO₂ band centre (cm⁻¹).
const CO2_CENTRE: f64 = 667.0;
/// Window edges (cm⁻¹).
const WINDOW: (f64, f64) = (800.0, 1200.0);
/// Water's molar mass over dry air's.
const EPSILON: f64 = 0.622;
/// Earth's gravity (m s⁻²): the reference for the CO₂ absorber amount, and
/// for the single column's lapse rate when it scales with gravity
/// ([`PhysicsParams::lapse_rate_with_gravity`](crate::PhysicsParams::lapse_rate_with_gravity)).
pub(crate) const G0: f64 = 9.81;

/// Radiation parameters. [`Default`] is calibrated to Earth.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RadiationParams {
    /// CO₂ band width `W₀` (cm⁻¹) at the reference CO₂ and pressure.
    pub co2_width: f64,
    /// Band-wing decay length `l` (cm⁻¹): each band edge moves out by `l`
    /// per e-fold of CO₂.
    pub co2_wing: f64,
    /// Reference CO₂ (ppm) for `W₀`.
    pub co2_reference: f64,
    /// Optical depth of the CO₂ band per unit σ (large: opaque).
    pub co2_opacity: f64,
    /// Water-vapour band absorption coefficient (m² kg⁻¹ of
    /// pressure-weighted water).
    pub water_opacity: f64,
    /// Water's opacity at the band edges (550–800 and 1200–1400 cm⁻¹)
    /// relative to the cores.
    pub water_edge: f64,
    /// Water's opacity in its pure rotation band, below
    /// [`water_rotation_edge`](Self::water_rotation_edge), relative to the
    /// cores ([`water_opacity`](Self::water_opacity)). At exactly 1 the
    /// spectrum is not cut there and the longwave is bit for bit as before.
    pub water_rotation: f64,
    /// The upper edge (cm⁻¹) of the rotation band that
    /// [`water_rotation`](Self::water_rotation) acts on. Unused when
    /// `water_rotation` is exactly 1; must lie strictly between 0 and 550
    /// (the cores' lower edge; [`check`](Self::check)).
    pub water_rotation_edge: f64,
    /// Ratio between the absorption coefficients of successive parts of the
    /// water bands' k-distribution ([`water_terms`]), in the cores and the
    /// edges alike: the strongest is `10 ×` [`water_opacity`](Self::water_opacity)
    /// whatever the spread. Must be greater than 1 (nothing checks it).
    pub water_spread: f64,
    /// Shares of the water bands taken by the four parts of their
    /// k-distribution ([`water_terms`]), strongest first, in the cores and
    /// the edges alike. Each must be at least 0 and together they must sum to
    /// 1 (within [`WATER_WEIGHTS_TOLERANCE`]; [`check`](Self::check)).
    pub water_weights: [f64; 4],
    /// Window continuum coefficient (m² kg⁻¹ of water, per 1 kPa of vapour
    /// pressure).
    pub continuum_opacity: f64,
    /// Surface relative humidity `RH_s` of the Manabe–Wetherald profile.
    pub surface_humidity: f64,
    /// Shortwave absorption by ozone: optical depth of the visible band, at
    /// the top.
    pub ozone_absorption: f64,
    /// Near-infrared absorption by water vapour: optical depth per
    /// `√(kg m⁻²)` of slant water path from the top (0.1383 by default
    /// since 2026-11-28; it was 0.14).
    pub water_absorption: f64,
    /// Share of sunlight in the near-infrared water-vapour bands.
    pub near_infrared: f64,
    /// Lapse rate assumed within a layer for the water-vapour profile
    /// (K m⁻¹).
    pub lapse_rate: f64,
    /// Whether the top layer's in-layer temperature profile is the profile
    /// of the layer below it continued upward, no colder than the top
    /// layer's own temperature: `T(σ) = max(T₁ (σ/σ̄₁)^β, T₀)` (`σ̄₁` the
    /// level whose Exner function is layer 1's mean, `β = RΓ/g` with Γ the
    /// [`lapse_rate`](Self::lapse_rate)), a troposphere up to where it meets
    /// `T₀` and isothermal above. Every use of the in-layer profile follows
    /// it: the water's saturation ([`layer_saturation`],
    /// [`interface_humidity_ratios`]), the longwave's water and the cloud
    /// sheets' temperature. Otherwise the top layer follows the lapse rate
    /// through its own mean, as every other layer does. With one layer it
    /// changes nothing. The longwave's edge temperatures are the same either
    /// way: the top edge is the top layer's own temperature and each
    /// interface the layer below's profile.
    pub capped_top_profile: bool,
    /// Whether the heat the dynamics carry across the top layer's base
    /// (interface 0) at the centred `θ̂ = (θ₀ + θ₁)/2` is replaced by the
    /// in-layer profile's value there, for the layer the air leaves
    /// ([`TopInterface`]; docs/climate/OBSERVATIONS.md O-73): the column
    /// physics moves the difference between the top layer and layer 1 as
    /// heat, every tendency evaluation. It follows [`lapse_rate`](Self::lapse_rate)
    /// and [`capped_top_profile`](Self::capped_top_profile) as the
    /// radiation's profile does. With one layer it changes nothing. Off,
    /// nothing changes, bit for bit.
    pub top_interface_profile: bool,
    /// Effective cosine of the solar zenith angle for the downward beam.
    pub mu: f64,
    /// Whether the shortwave knows how high the sun is (O-70 in
    /// docs/climate/OBSERVATIONS.md). Each column's beam then has its own
    /// cosine ([`Column::sun_cosine`]) in place of [`mu`](Self::mu): its
    /// slant path through ozone and water vapour is `1/μ̄`, and each sheet
    /// reflects the beam by delta-Eddington ([`beam_optics`]), more of a low
    /// sun than of a high one, while the beam carries the share of it not yet
    /// scattered (the scattered rest is reflected and absorbed as diffuse
    /// light). Open water reflects the beam by Taylor et al. (1996)
    /// ([`open_water_direct_albedo`], through [`Column::direct_albedo`]).
    /// The clear-sky pass does the same, so every shortwave diagnostic comes
    /// from one computation. Off, the shortwave is the fixed-cosine one, bit
    /// for bit.
    pub sun_angle: bool,
    /// Whether the shortwave's water path is the pressure-weighted one,
    /// `∫ q (p/p₀) dp/g`, the one the longwave uses (Lacis & Hansen 1974's
    /// effective water amount, without their temperature factor), in place
    /// of the plain water path. Thin air then absorbs less sunlight per
    /// kilogram of water. [`water_absorption`](Self::water_absorption) is
    /// then per `√(kg m⁻²)` of pressure-weighted water and needs refitting.
    /// Off, the shortwave is as before, bit for bit.
    pub shortwave_pressure_path: bool,
    /// Surface albedo in each band of sunlight ([`VISIBLE`],
    /// [`NEAR_INFRARED`]).
    pub albedo: [f64; 2],
    /// Albedo of the fixed cloud deck at mid-level that the single column
    /// (fixed relative humidity) uses in place of clouds.
    pub cloud_albedo: f64,
    /// Reflectance of the clear air (Rayleigh scattering), applied as a
    /// non-absorbing sheet at the atmosphere's mass centre (σ = ½); 0.07726
    /// by default since 2026-11-28 (it was 0.08103).
    pub rayleigh: f64,
}

impl Default for RadiationParams {
    /// The working set tuned for Earth on the climate's six layers
    /// (`reference/earth/anchored.params`, docs/climate/OBSERVATIONS.md O-80);
    /// the Rayleigh reflectance and the near-infrared's water absorption
    /// are the switch of 2026-11-28's (the user's decision,
    /// `reference/earth/working.params`; the values before are
    /// `reference/earth/anchored.params` at commit c276b7e).
    fn default() -> Self {
        Self {
            co2_width: 179.459,
            co2_wing: 16.2872,
            co2_reference: 400.0,
            co2_opacity: 50.0,
            water_opacity: 51.5335,
            water_edge: 0.3,
            water_rotation: 1.0,
            water_rotation_edge: 350.0,
            water_spread: 9.34552,
            water_weights: [0.0260684499, 0.0769300909, 0.2270268820, 0.6699745773],
            continuum_opacity: 0.0118026,
            surface_humidity: 0.77,
            ozone_absorption: 0.030,
            water_absorption: 0.1383,
            near_infrared: 0.35,
            lapse_rate: 6.5e-3,
            capped_top_profile: true,
            top_interface_profile: false,
            mu: 0.5,
            sun_angle: false,
            shortwave_pressure_path: true,
            albedo: [0.08; 2],
            cloud_albedo: 0.33,
            rayleigh: 0.07726,
        }
    }
}

/// One column's inputs.
#[derive(Clone, Copy, Debug)]
pub struct Column<'c> {
    /// Surface pressure (Pa).
    pub ps: f64,
    /// Surface temperature (K).
    pub surface_temperature: f64,
    /// Layer potential temperatures, top first (K).
    pub theta: &'c [f64],
    /// The layers.
    pub levels: &'c Levels,
    /// Gravity (m s⁻²).
    pub gravity: f64,
    /// Top-of-atmosphere insolation (W m⁻²).
    pub insolation: f64,
    /// CO₂ (ppm).
    pub co2: f64,
    /// Water vapour.
    pub humidity: Humidity<'c>,
    /// Cloud sheets (unused ones have zero reflectance and emissivity).
    pub clouds: &'c [Cloud],
    /// The insolation-weighted mean cosine of the solar zenith angle over
    /// the interval the insolation is averaged over, `μ̄ = Σ sₖ cₖ / Σ sₖ`
    /// (0.5 where there is no light). Used only with
    /// [`RadiationParams::sun_angle`]; columns built outside the 3-D
    /// radiation set it to [`RadiationParams::mu`].
    pub sun_cosine: f64,
    /// Surface albedo for the direct beam in each band ([`VISIBLE`],
    /// [`NEAR_INFRARED`]): the tiles' mean with open water's replaced by
    /// [`open_water_direct_albedo`]. Used only with
    /// [`RadiationParams::sun_angle`], where the beam's share not yet
    /// scattered meets it (the rest meets [`RadiationParams::albedo`]);
    /// elsewhere it is set to [`RadiationParams::albedo`].
    pub direct_albedo: [f64; 2],
}

/// Where a column's water vapour comes from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Humidity<'c> {
    /// Fixed relative humidity: the Manabe–Wetherald profile
    /// `RH(σ) = RH_s (σ − 0.02)/0.98` with
    /// [`RadiationParams::surface_humidity`].
    Fixed,
    /// Each layer's mean specific humidity (kg kg⁻¹), distributed within the
    /// layer with the same profile shape.
    Layers(&'c [f64]),
}

/// A cloud sheet: an infinitely thin, grey layer of partial cloud at one
/// level, reflecting sunlight (without absorbing it) and absorbing and
/// emitting longwave at the local air temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cloud {
    /// Level σ: where the sheet is, or with an
    /// [`anvil_temperature`](Self::anvil_temperature) where the search for
    /// its level starts.
    pub sigma: f64,
    /// Share of sunlight reflected (cloud fraction × cloud albedo).
    pub reflectance: f64,
    /// Longwave emissivity (cloud fraction × cloud emissivity).
    pub emissivity: f64,
    /// Temperature (K) the sheet's top keeps; 0 for none. When positive,
    /// the radiation places the sheet (its level for the slabs, its layer
    /// and its temperature) where the column's in-layer temperature profile,
    /// followed upward from [`sigma`](Self::sigma), reaches this
    /// temperature: within `sigma`'s layer, or in a capped top layer
    /// ([`RadiationParams::capped_top_profile`]) above it, no higher than
    /// where that profile meets the top layer's own temperature; at the top
    /// of `sigma`'s layer if the profile doesn't reach it there. Never below
    /// `sigma`, and at `sigma` where the profile there is already no warmer.
    pub anvil_temperature: f64,
    /// Diffuse albedo `a` of the cloud itself, so that the sheet covers
    /// `reflectance / a` of the column; 0 when unused. Only
    /// [`RadiationParams::sun_angle`] reads it, for the sheet's reflectance
    /// of the direct beam (`cover × R(a, μ̄)`, [`beam_optics`]); a sheet with
    /// reflectance but no albedo is taken as overcast, of albedo
    /// `reflectance`.
    pub albedo: f64,
}

impl Cloud {
    /// No cloud.
    pub const NONE: Self = Self {
        sigma: 0.5,
        reflectance: 0.0,
        emissivity: 0.0,
        anvil_temperature: 0.0,
        albedo: 0.0,
    };

    /// A deck at `sigma` reflecting `albedo` of sunlight, transparent to
    /// longwave (the fixed stand-in for clouds of M2 step 8): an overcast
    /// sheet of that albedo.
    pub fn deck(sigma: f64, albedo: f64) -> Self {
        Self {
            sigma,
            reflectance: albedo,
            emissivity: 0.0,
            anvil_temperature: 0.0,
            albedo,
        }
    }

    /// The sheet's cover and the albedo of its cloud: `reflectance / albedo`
    /// and `albedo`, or overcast (1 and `reflectance`) without an albedo.
    fn cover_and_albedo(&self) -> (f64, f64) {
        if self.albedo > 0.0 {
            (self.reflectance / self.albedo, self.albedo)
        } else {
            (1.0, self.reflectance)
        }
    }

    fn is_empty(&self) -> bool {
        self.reflectance == 0.0 && self.emissivity == 0.0
    }
}

/// One column's fluxes (W m⁻²) and water (kg m⁻²).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Fluxes {
    /// Absorbed sunlight (insolation minus reflected).
    pub absorbed: f64,
    /// Outgoing longwave.
    pub outgoing: f64,
    /// Net radiative heating of each layer (shortwave + longwave).
    pub layers: Vec<f64>,
    /// Shortwave absorbed by the surface.
    pub surface_shortwave: f64,
    /// The visible band's part of `surface_shortwave`.
    pub surface_visible: f64,
    /// Downward longwave at the surface.
    pub surface_down: f64,
    /// Upward longwave from the surface.
    pub surface_up: f64,
    /// Water vapour in each layer (kg m⁻²).
    pub water: Vec<f64>,
    /// Width of the opaque CO₂ band (cm⁻¹).
    pub co2_width: f64,
}

impl Fluxes {
    /// Net radiative heating of the surface.
    pub fn surface(&self) -> f64 {
        self.surface_shortwave + self.surface_down - self.surface_up
    }

    /// Water vapour in the whole column (kg m⁻²).
    pub fn total_water(&self) -> f64 {
        self.water.iter().sum()
    }

    /// Values in a restart row of a column with `layers` layers.
    pub(crate) fn restart_width(layers: usize) -> usize {
        7 + 2 * layers
    }

    /// Append the fluxes to `row` as a restart row, in declaration order
    /// with each per-layer field written in full.
    ///
    /// # Panics
    /// If a per-layer field doesn't have `layers` values.
    pub(crate) fn push_restart_row(&self, layers: usize, row: &mut Vec<f64>) {
        let Self {
            absorbed,
            outgoing,
            layers: heating,
            surface_shortwave,
            surface_visible,
            surface_down,
            surface_up,
            water,
            co2_width,
        } = self;
        assert!(heating.len() == layers && water.len() == layers);
        row.extend([*absorbed, *outgoing]);
        row.extend(heating);
        row.extend([
            *surface_shortwave,
            *surface_visible,
            *surface_down,
            *surface_up,
        ]);
        row.extend(water);
        row.push(*co2_width);
    }

    /// The fluxes of a row written by [`push_restart_row`](Self::push_restart_row),
    /// which has [`restart_width`](Self::restart_width) values.
    pub(crate) fn from_restart_row(row: &[f64], layers: usize) -> Self {
        let (head, rest) = row.split_at(2);
        let (heating, rest) = rest.split_at(layers);
        let (surface, rest) = rest.split_at(4);
        let (water, rest) = rest.split_at(layers);
        Self {
            absorbed: head[0],
            outgoing: head[1],
            layers: heating.to_vec(),
            surface_shortwave: surface[0],
            surface_visible: surface[1],
            surface_down: surface[2],
            surface_up: surface[3],
            water: water.to_vec(),
            co2_width: rest[0],
        }
    }
}

/// Saturation vapour pressure (Pa): Magnus over water at or above 0 °C, over
/// ice below.
pub fn saturation_pressure(t: f64) -> f64 {
    let c = t - 273.15;
    if c >= 0.0 {
        610.94 * fms_math::exp(17.625 * c / (c + 243.04))
    } else {
        611.21 * fms_math::exp(22.587 * c / (c + 273.86))
    }
}

/// Specific humidity (kg kg⁻¹) at vapour pressure `e` and pressure `p`. The
/// vapour pressure is capped at a quarter of `p`: beyond that the dry-air
/// model this rests on stops making sense.
pub fn specific_humidity(e: f64, p: f64) -> f64 {
    let e = e.min(0.25 * p);
    EPSILON * e / (p - (1.0 - EPSILON) * e)
}

/// `∫ₓ^∞ t³/(eᵗ − 1) dt`: exponential series above 1, Bernoulli series
/// below (both converge to round-off).
fn planck_tail(x: f64) -> f64 {
    const TOTAL: f64 =
        std::f64::consts::PI * std::f64::consts::PI * std::f64::consts::PI * std::f64::consts::PI
            / 15.0;
    if x <= 0.0 {
        return TOTAL;
    }
    if x >= 1.0 {
        let terms = (2.0 + 40.0 / x) as usize;
        // e^{−nx}, by repeated multiplication.
        let step = fms_math::exp(-x);
        let mut decay = 1.0;
        (1..=terms)
            .map(|n| {
                let n = n as f64;
                decay *= step;
                decay
                    * (x * x * x / n
                        + 3.0 * x * x / (n * n)
                        + 6.0 * x / (n * n * n)
                        + 6.0 / (n * n * n * n))
            })
            .sum()
    } else {
        // t/(eᵗ − 1) = Σ Bₖ tᵏ/k!, so ∫₀ˣ t² · that = Σ Bₖ x^{k+3}/(k! (k+3)).
        const B: [(f64, i32); 10] = [
            (1.0, 0),
            (-0.5, 1),
            (1.0 / 12.0, 2),
            (-1.0 / 720.0, 4),
            (1.0 / 30_240.0, 6),
            (-1.0 / 1_209_600.0, 8),
            (1.0 / 47_900_160.0, 10),
            (-691.0 / 1_307_674_368_000.0, 12),
            (1.338_253_653_068_467_9e-11, 14),
            (-3.389_680_296_322_583e-13, 16),
        ];
        let head: f64 = B
            .iter()
            .map(|&(b, k)| b * x.powi(k + 3) / f64::from(k + 3))
            .sum();
        TOTAL - head
    }
}

/// Intervals of [`PlanckTable`] and their width in `x = c₂ν/T`: 0 to 32,
/// beyond which the tail is below 10⁻⁹ of the total. The step is a power of
/// two, so multiplying by `PLANCK_SCALE` is dividing by it, exactly.
const PLANCK_INTERVALS: usize = 512;
const PLANCK_STEP: f64 = 0.0625;
const PLANCK_SCALE: f64 = 1.0 / PLANCK_STEP;
const _: () = assert!(PLANCK_STEP * PLANCK_SCALE == 1.0 && PLANCK_STEP == 0.0625);

/// [`planck_tail`] tabulated for the longwave's every column and step
/// ([`Spectrum::planck`]): per interval, the values and (scaled) slopes at
/// its ends, for cubic Hermite interpolation, as [`SaturationTable`]. The
/// band fractions are differences of the tail at their edges, which move
/// with each column's CO₂ band, so the table is of the tail in
/// `x = c₂ν/T` rather than of each band against `T`. The tail is within
/// 2·10⁻⁸ of the total of the formula's, and each band's fraction within
/// 10⁻⁸ from 150 to 350 K (the test `the_planck_table_matches_the_formula`).
struct PlanckTable(Vec<[f64; 4]>);

impl PlanckTable {
    fn get() -> &'static Self {
        static TABLE: std::sync::OnceLock<PlanckTable> = std::sync::OnceLock::new();
        TABLE.get_or_init(|| {
            // The tail and its slope, −x³/(eˣ − 1).
            let end = |i: usize| -> (f64, f64) {
                let x = PLANCK_STEP * i as f64;
                let slope = if x == 0.0 {
                    0.0
                } else {
                    -x * x * x / fms_math::exp_m1(x)
                };
                (planck_tail(x), PLANCK_STEP * slope)
            };
            Self(
                (0..PLANCK_INTERVALS)
                    .map(|i| {
                        let ((f0, d0), (f1, d1)) = (end(i), end(i + 1));
                        [f0, f1, d0, d1]
                    })
                    .collect(),
            )
        })
    }

    /// [`planck_tail`] at `x`; the formula itself beyond the table.
    fn tail(&self, x: f64) -> f64 {
        let y = x * PLANCK_SCALE;
        if !(y >= 0.0 && y < PLANCK_INTERVALS as f64) {
            return planck_tail(x);
        }
        let i = y as usize;
        let u = y - i as f64;
        let [f0, f1, d0, d1] = self.0[i];
        let (u2, u3) = (u * u, u * u * u);
        f0 * (2.0 * u3 - 3.0 * u2 + 1.0)
            + d0 * (u3 - 2.0 * u2 + u)
            + f1 * (3.0 * u2 - 2.0 * u3)
            + d1 * (u3 - u2)
    }

    /// [`planck_tail_at`] from the table.
    fn tail_at(&self, nu: f64, t: f64) -> f64 {
        if nu.is_infinite() {
            0.0
        } else {
            self.tail(C2 * nu / t)
        }
    }
}

/// Fraction of black-body emission at temperature `t` between wavenumbers
/// `a` and `b` (cm⁻¹).
pub fn planck_fraction(a: f64, b: f64, t: f64) -> f64 {
    let total = planck_tail(0.0);
    ((planck_tail_at(a, t) - planck_tail_at(b, t)) / total).max(0.0)
}

/// [`planck_tail`] above wavenumber `nu` (cm⁻¹) at temperature `t`.
fn planck_tail_at(nu: f64, t: f64) -> f64 {
    if nu.is_infinite() {
        0.0
    } else {
        planck_tail(C2 * nu / t)
    }
}

/// Which absorber controls an interval.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Co2,
    Window,
    /// The cores of water's rotation (< 550 cm⁻¹) and vibration
    /// (> 1400 cm⁻¹) bands.
    Water,
    /// The weak edges of those bands either side of the window, where the
    /// CO₂ band's wings lie.
    WaterEdge,
    /// The pure rotation band, below
    /// [`RadiationParams::water_rotation_edge`], far stronger than the rest
    /// of the cores; its own interval only when
    /// [`RadiationParams::water_rotation`] isn't 1.
    WaterRotation,
}

/// Where water's band cores end (cm⁻¹).
const WATER_CORES: (f64, f64) = (550.0, 1400.0);

/// Most cloud sheets a column may have ([`Column::clouds`]).
pub const MAX_CLOUDS: usize = 4;
/// The clouds and the clear air's Rayleigh sheet.
const MAX_SHEETS: usize = MAX_CLOUDS + 1;
/// The layers, cut at each sheet.
const MAX_SLABS: usize = MAX_LAYERS + MAX_SHEETS;
/// The slabs and the sheets between them.
const MAX_ELEMENTS: usize = MAX_SLABS + MAX_SHEETS;
/// Spectral intervals: the pieces between at most [`MAX_CUTS`] breakpoints.
const MAX_INTERVALS: usize = 8;
/// Breakpoints of the spectrum: 0, the cores' and the window's edges,
/// infinity, the CO₂ band's two edges and the rotation band's edge.
const MAX_CUTS: usize = MAX_INTERVALS + 1;

/// A list of at most `N` values, kept on the stack.
#[derive(Clone, Copy, Debug)]
struct Fixed<T, const N: usize> {
    items: [T; N],
    len: usize,
}

impl<T: Copy, const N: usize> Fixed<T, N> {
    /// Empty, with every slot holding `value`.
    fn filled(value: T) -> Self {
        Self {
            items: [value; N],
            len: 0,
        }
    }

    /// Append `value`.
    ///
    /// # Panics
    /// If the list is full.
    fn push(&mut self, value: T) {
        self.items[self.len] = value;
        self.len += 1;
    }

    fn clear(&mut self) {
        self.len = 0;
    }
}

impl<T, const N: usize> std::ops::Deref for Fixed<T, N> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        &self.items[..self.len]
    }
}

impl<T, const N: usize> std::ops::DerefMut for Fixed<T, N> {
    fn deref_mut(&mut self) -> &mut [T] {
        &mut self.items[..self.len]
    }
}

/// The spectral intervals for a CO₂ band of width `w`.
#[cfg(test)]
fn intervals(w: f64) -> Fixed<(f64, f64, Kind), MAX_INTERVALS> {
    spectrum(w).intervals
}

/// The spectral intervals for a CO₂ band of width `w`, and their
/// breakpoints: each interval lies between two of them.
#[derive(Clone, Copy, Debug)]
struct Spectrum {
    /// Sorted, without repeats.
    cuts: Fixed<f64, MAX_CUTS>,
    intervals: Fixed<(f64, f64, Kind), MAX_INTERVALS>,
    /// The cuts each interval lies between.
    bounds: Fixed<(usize, usize), MAX_INTERVALS>,
}

impl Spectrum {
    /// `black(t) · planck_fraction(a, b, t)` of each interval `(a, b)` at
    /// temperature `t`, into `out`, the tails from [`PlanckTable`]; each
    /// breakpoint's tail is computed once for the two intervals it bounds.
    fn planck(&self, t: f64, out: &mut [f64]) {
        let table = PlanckTable::get();
        let mut tail = [0.0; MAX_CUTS];
        for (g, &nu) in tail.iter_mut().zip(self.cuts.iter()) {
            *g = table.tail_at(nu, t);
        }
        let total = planck_tail(0.0);
        let emission = black(t);
        for (o, &(a, b)) in out.iter_mut().zip(self.bounds.iter()) {
            *o = emission * ((tail[a] - tail[b]) / total).max(0.0);
        }
    }
}

/// [`spectrum_with`] without a rotation band of its own.
fn spectrum(w: f64) -> Spectrum {
    spectrum_with(w, None)
}

/// The spectrum for a CO₂ band of width `w` and, if `rotation` is some, the
/// upper edge (cm⁻¹) of water's rotation band, cut there: a piece below it
/// is [`Kind::WaterRotation`] unless the CO₂ band covers it.
fn spectrum_with(w: f64, rotation: Option<f64>) -> Spectrum {
    let (lo, hi) = ((CO2_CENTRE - 0.5 * w).max(0.0), CO2_CENTRE + 0.5 * w);
    // Breakpoints, then classify each piece by its midpoint.
    let mut cuts = Fixed::<f64, MAX_CUTS>::filled(0.0);
    for cut in [
        0.0,
        WATER_CORES.0,
        WINDOW.0,
        WINDOW.1,
        WATER_CORES.1,
        f64::INFINITY,
    ] {
        cuts.push(cut);
    }
    if w > 0.0 {
        cuts.push(lo);
        cuts.push(hi);
    }
    if let Some(edge) = rotation {
        cuts.push(edge);
    }
    cuts.sort_by(f64::total_cmp);
    let mut unique = Fixed::<f64, MAX_CUTS>::filled(0.0);
    for &cut in cuts.iter() {
        if unique.last() != Some(&cut) {
            unique.push(cut);
        }
    }
    let mut intervals = Fixed::filled((0.0, 0.0, Kind::Water));
    let mut bounds = Fixed::filled((0, 0));
    for (j, c) in unique.windows(2).enumerate().filter(|(_, c)| c[1] > c[0]) {
        let mid = if c[1].is_infinite() {
            c[0] + 1.0
        } else {
            0.5 * (c[0] + c[1])
        };
        let kind = if w > 0.0 && (lo..hi).contains(&mid) {
            Kind::Co2
        } else if rotation.is_some_and(|edge| mid < edge) {
            Kind::WaterRotation
        } else if (WINDOW.0..WINDOW.1).contains(&mid) {
            Kind::Window
        } else if (WATER_CORES.0..WATER_CORES.1).contains(&mid) {
            Kind::WaterEdge
        } else {
            Kind::Water
        };
        intervals.push((c[0], c[1], kind));
        bounds.push((j, j + 1));
    }
    Spectrum {
        cuts: unique,
        intervals,
        bounds,
    }
}

/// The water band's k-distribution at a spread of 10 and equal weights (the
/// defaults before 2026-11-24): (share of the band, absorption coefficient
/// relative to [`RadiationParams::water_opacity`]). [`water_terms`] of 10
/// and four quarters is this, bit for bit.
pub const WATER_TERMS: [(f64, f64); 4] = [(0.25, 10.0), (0.25, 1.0), (0.25, 0.1), (0.25, 0.01)];

/// How far [`RadiationParams::water_weights`] may sum from 1.
pub const WATER_WEIGHTS_TOLERANCE: f64 = 1e-9;

/// The water band's k-distribution for a spread `s` (> 1) and `weights`
/// (strongest first): four parts, the j-th with share `weights[j]` of the
/// band and coefficient `10 / sʲ`, j = 0…3, relative to
/// [`RadiationParams::water_opacity`]. The weights are taken as given
/// ([`RadiationParams::check`] checks them).
pub fn water_terms(spread: f64, weights: [f64; 4]) -> [(f64, f64); 4] {
    let s2 = spread * spread;
    [
        (weights[0], 10.0),
        (weights[1], 10.0 / spread),
        (weights[2], 10.0 / s2),
        (weights[3], 10.0 / (s2 * spread)),
    ]
}

impl RadiationParams {
    /// Whether the parameters are ones the radiation can use: the water
    /// weights each at least 0 (and finite) and summing to 1 within
    /// [`WATER_WEIGHTS_TOLERANCE`] (they are not renormalised); the rotation
    /// band's opacity above 0 and, when it isn't 1, its edge strictly between
    /// 0 and the cores' lower edge (550 cm⁻¹).
    ///
    /// # Errors
    /// What is wrong, naming the parameter.
    pub fn check(&self) -> Result<(), String> {
        let w = self.water_weights;
        let sum: f64 = w.iter().sum();
        if w.iter().any(|x| !(x.is_finite() && *x >= 0.0)) {
            return Err(format!(
                "radiation.water_weights must each be at least 0: {w:?}"
            ));
        }
        if (sum - 1.0).abs() > WATER_WEIGHTS_TOLERANCE {
            return Err(format!(
                "radiation.water_weights must sum to 1 (within {WATER_WEIGHTS_TOLERANCE:e}): \
                 {w:?} sum to {sum}"
            ));
        }
        let rotation = self.water_rotation;
        if rotation <= 0.0 {
            return Err(format!(
                "radiation.water_rotation must be greater than 0: {rotation}"
            ));
        }
        let edge = self.water_rotation_edge;
        if rotation != 1.0 && !(edge > 0.0 && edge < WATER_CORES.0) {
            return Err(format!(
                "radiation.water_rotation_edge must lie strictly between 0 and {} \
                 (the cores' lower edge) when radiation.water_rotation isn't 1: {edge}",
                WATER_CORES.0
            ));
        }
        Ok(())
    }

    /// The upper edge of water's rotation band as an interval of its own
    /// ([`spectrum_with`]): [`water_rotation_edge`](Self::water_rotation_edge)
    /// when [`water_rotation`](Self::water_rotation) isn't exactly 1, else
    /// none.
    fn rotation_edge(&self) -> Option<f64> {
        (self.water_rotation != 1.0).then_some(self.water_rotation_edge)
    }
}

/// `(1 − e^{−τ}(1 + τ))/τ`: the extra emission from a source that varies
/// linearly across a layer of optical depth `τ` (transmissivity `t`), per
/// unit difference between its far and near edges.
fn linear_source_term(tau: f64, t: f64) -> f64 {
    if tau < 1e-4 {
        tau * (0.5 - tau / 3.0)
    } else {
        (1.0 - t * (1.0 + tau)) / tau
    }
}

/// Width of the opaque CO₂ band (cm⁻¹):
/// `W = 2l ln(1 + (e^{W₀/2l} − 1) u)`, with `u` the pressure-broadened CO₂
/// amount relative to the reference (`C p_s² g₀ / (C₀ p₀² g)`). For a thick
/// band this is the band-wing law `W₀ + 2l ln u`; for traces of CO₂ it
/// narrows in proportion to the amount (the weak-line limit) instead of
/// vanishing.
pub fn co2_band_width(params: &RadiationParams, column: &Column) -> f64 {
    let p0 = REFERENCE_PRESSURE;
    let u =
        column.co2.max(0.0) / params.co2_reference * (column.ps / p0).powi(2) * G0 / column.gravity;
    let l2 = 2.0 * params.co2_wing;
    let scale = fms_math::exp(params.co2_width / l2) - 1.0;
    l2 * fms_math::ln(1.0 + scale * u)
}

/// Gauss–Legendre nodes on [−1, 1].
const GAUSS: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
];

/// Shape of relative humidity in σ (Manabe & Wetherald 1967): moistest at
/// the surface, dry at the top.
fn humidity_shape(sigma: f64) -> f64 {
    ((sigma - 0.02) / 0.98).max(0.0)
}

/// Constants of the in-layer profile for one set of levels, gas and
/// exponent `β = RΓ/g`: `(σ/σ̄ₖ)^β` where the model always needs it. `σ̄ₖ` is
/// the level whose Exner function is layer `k`'s mean, as a fraction of the
/// surface pressure (the same for every column).
#[derive(Clone, Debug)]
pub(crate) struct ProfileShape {
    kappa: f64,
    beta: f64,
    mean_sigma: Vec<f64>,
    /// At each layer's Gauss nodes.
    nodes: Vec<[f64; 4]>,
    /// At each interface, for the layer above it and the one below.
    interfaces: Vec<[f64; 2]>,
    /// Layer 1's at the top layer's Gauss nodes (for
    /// [`RadiationParams::capped_top_profile`]; unused, and 0, with one
    /// layer).
    top_nodes: [f64; 4],
}

impl ProfileShape {
    fn new(levels: &Levels, gas: Gas, beta: f64) -> Self {
        let kappa = gas.kappa();
        let mean_sigma: Vec<f64> = levels
            .layer_exner(gas, REFERENCE_PRESSURE)
            .into_iter()
            .map(|e| fms_math::pow(e, 1.0 / kappa))
            .collect();
        let factor = |k: usize, s: f64| fms_math::pow(s / mean_sigma[k], beta);
        let node = |k: usize, x: f64| {
            let (a, b) = levels.bounds(k);
            0.5 * (a + b) + 0.5 * (b - a) * x
        };
        let nodes = (0..levels.count())
            .map(|k| GAUSS.map(|(x, _)| factor(k, node(k, x))))
            .collect();
        let interfaces = levels
            .interior()
            .iter()
            .enumerate()
            .map(|(j, &s)| [factor(j, s), factor(j + 1, s)])
            .collect();
        let top_nodes = if levels.count() >= 2 {
            GAUSS.map(|(x, _)| factor(1, node(0, x)))
        } else {
            [0.0; 4]
        };
        Self {
            kappa,
            beta,
            mean_sigma,
            nodes,
            interfaces,
            top_nodes,
        }
    }

    /// The levels' memoized constants if they are for this gas and `β`,
    /// otherwise the same values computed afresh.
    fn of(levels: &Levels, gas: Gas, beta: f64) -> std::borrow::Cow<'_, Self> {
        let shape = levels.profile_shape(|| Self::new(levels, gas, beta));
        if shape.kappa == gas.kappa() && shape.beta == beta {
            std::borrow::Cow::Borrowed(shape)
        } else {
            std::borrow::Cow::Owned(Self::new(levels, gas, beta))
        }
    }
}

/// The temperature profile within the layers: each follows the lapse rate
/// `Γ` through its mean temperature `Tₖ` at `pₖ` (the pressure whose Exner
/// function is the layer mean): `T(p) = Tₖ (p/pₖ)^{RΓ/g}`. With
/// [`RadiationParams::capped_top_profile`] and at least two layers, the top
/// layer's is instead layer 1's continued upward and no colder than the top
/// layer's own temperature, `T(p) = max(T₁ (p/p₁)^{RΓ/g}, T₀)`: continuous
/// with layer 1's at their interface while `T₀` is colder than that, and
/// isothermal at `T₀` above where they meet.
#[derive(Clone, Debug)]
pub(crate) struct Profile<'l> {
    temperature: &'l [f64],
    shape: std::borrow::Cow<'l, ProfileShape>,
    beta: f64,
    ps: f64,
    levels: &'l Levels,
    /// Whether the top layer's profile is capped (the parameter, with at
    /// least two layers).
    capped: bool,
}

impl<'l> Profile<'l> {
    pub(crate) fn new(
        params: &RadiationParams,
        gas: Gas,
        levels: &'l Levels,
        ps: f64,
        gravity: f64,
        t: &'l [f64],
    ) -> Self {
        let beta = gas.gas_constant * params.lapse_rate / gravity;
        Self {
            temperature: t,
            shape: ProfileShape::of(levels, gas, beta),
            beta,
            ps,
            levels,
            capped: params.capped_top_profile && levels.count() >= 2,
        }
    }

    pub(crate) fn at(&self, s: f64) -> f64 {
        self.in_layer(self.levels.layer_of(s), s)
    }

    /// Layer `k`'s profile at `s` (extended beyond the layer if need be).
    pub(crate) fn in_layer(&self, k: usize, s: f64) -> f64 {
        if self.capped && k == 0 {
            return self
                .top(self.temperature[1] * fms_math::pow(s / self.shape.mean_sigma[1], self.beta));
        }
        self.temperature[k] * fms_math::pow(s / self.shape.mean_sigma[k], self.beta)
    }

    /// The capped top layer's temperature where layer 1's profile is
    /// `below`.
    fn top(&self, below: f64) -> f64 {
        below.max(self.temperature[0])
    }

    /// Layer `k`'s profile at its Gauss node `g`: [`at`](Self::at) that
    /// node, from the memoized constants.
    fn at_node(&self, k: usize, g: usize) -> f64 {
        if self.capped && k == 0 {
            return self.top(self.temperature[1] * self.shape.top_nodes[g]);
        }
        self.temperature[k] * self.shape.nodes[k][g]
    }

    /// At interface `j`, the profile of the layer above it (`side` 0) or
    /// below it (1).
    pub(crate) fn at_interface(&self, j: usize, side: usize) -> f64 {
        if self.capped && j == 0 && side == 0 {
            return self.top(self.temperature[1] * self.shape.interfaces[0][1]);
        }
        self.temperature[j + side] * self.shape.interfaces[j][side]
    }

    /// Temperature at interface `j` (below layer `j`): the layer below's
    /// profile there.
    fn interface(&self, j: usize) -> f64 {
        self.at_interface(j, 1)
    }

    /// The level σₐ of a cloud sheet whose nominal level is `sigma` and
    /// whose top keeps the temperature `anvil` (K)
    /// ([`Cloud::anvil_temperature`]): where this profile, followed upward
    /// from `sigma`, equals `anvil`.
    ///
    /// `sigma` itself if `anvil` isn't positive, if the profile at `sigma` is
    /// no warmer than `anvil`, or if the profile is flat within its layers
    /// (`β = 0`, no level to find). Otherwise, with `k` the layer of
    /// `sigma`, `Tₖ` its temperature, `σ̄ₖ` its mean level and
    /// `σ* = σ̄ₖ (anvil/Tₖ)^{1/β}` where layer `k`'s profile equals `anvil`:
    ///
    /// - if `σ*` lies inside layer `k`, `σ*`;
    /// - with the top layer's profile capped and `k` the layer below the top
    ///   one (or the top one itself), the profile above `sigma` is layer 1's
    ///   continued, no colder than the top layer's `T₀`: layer 1's `σ*` if
    ///   `anvil` is warmer than `T₀`, otherwise `σ̄₁ (T₀/T₁)^{1/β}`, where the
    ///   continued profile meets `T₀` (the sheet then has `T₀`);
    /// - otherwise just inside the top of layer `k`: the next number above
    ///   its top bound, since a level on an interface belongs to the layer
    ///   above it.
    ///
    /// Never below `sigma` (the result is at most `sigma`), and always
    /// above 0.
    pub(crate) fn anvil_level(&self, sigma: f64, anvil: f64) -> f64 {
        if anvil <= 0.0 || self.beta <= 0.0 || self.at(sigma) <= anvil {
            return sigma;
        }
        let k = self.levels.layer_of(sigma);
        let inverse = 1.0 / self.beta;
        let level = |j: usize, t: f64| {
            self.shape.mean_sigma[j] * fms_math::pow(t / self.temperature[j], inverse)
        };
        let top = self.levels.interfaces()[k];
        let found = if self.capped && k <= 1 {
            let crossing = level(1, anvil);
            let t0 = self.temperature[0];
            if (k == 1 && crossing > top) || anvil > t0 {
                crossing
            } else {
                level(1, t0)
            }
        } else {
            let crossing = level(k, anvil);
            if crossing > top {
                crossing
            } else {
                top.next_up()
            }
        };
        found.min(sigma)
    }
}

/// The transport across the top layer's base at the in-layer profile's
/// value ([`RadiationParams::top_interface_profile`];
/// docs/climate/OBSERVATIONS.md O-73), for one model's layers: the
/// arithmetic of one column.
///
/// The dynamics carry θ across interface 0, between the top layer (0) and
/// layer 1, at the centred `θ̂ = (θ₀ + θ₁)/2` ([`crate::layered`]). The top
/// layer's mean holds the stratosphere, so `θ̂` lies far above what the air
/// at the interface has. In its place the air carries the potential
/// temperature, at the interface, of the in-layer profile
/// the radiation's own, with [`RadiationParams::lapse_rate`] and
/// [`RadiationParams::capped_top_profile`]) of the layer it leaves, from
/// the layers' temperatures `Tₖ = θₖ Πₖ`. With `W = p_s σ̇` the mass flux
/// across the interface (Pa s⁻¹, downward positive):
///
/// - rising air (`W < 0`) leaves layer 1: `T_face` is layer 1's profile at
///   the interface;
/// - sinking air (`W > 0`) leaves the top layer: `T_face` is the top
///   layer's profile at its base (with the capped profile,
///   `max(layer 1's continued, T₀)`, the rising value unless the top layer
///   is the warmer);
/// - `W = 0`: no correction.
///
/// `θ_face = T_face / Π_i`, with `Π_i` the Exner function at the
/// interface's pressure `σ₀ p_s`, and the heat
/// `H = c_p Π_i W (θ_face − θ̂) / g` (W m⁻²) goes into layer 1 and comes
/// out of the top layer: heat only, the two layers' enthalpy conserved. It
/// replaces `θ̂` whether `θ_face` lies nearer to the leaving layer's mean or
/// further from it; it is not a bound. With two or three layers layer 1
/// (or the top layer) is also one of the two the bound on the boundary
/// layer's top touches ([`crate::surface_layer::TopCorrection`]); the two
/// heats then just add.
#[derive(Clone, Copy, Debug)]
pub struct TopInterface<'l> {
    params: &'l RadiationParams,
    gas: Gas,
    levels: &'l Levels,
    gravity: f64,
}

impl<'l> TopInterface<'l> {
    /// The correction for a model on `levels` with gas `gas` and gravity
    /// `gravity` (m s⁻²) under the radiation's `params` (whose
    /// [`RadiationParams::top_interface_profile`] it does not read).
    ///
    /// # Panics
    /// With fewer than two layers.
    pub fn new(params: &'l RadiationParams, gas: Gas, levels: &'l Levels, gravity: f64) -> Self {
        assert!(
            levels.count() >= 2,
            "the top layer's base is an interior interface"
        );
        Self {
            params,
            gas,
            levels,
            gravity,
        }
    }

    /// The levels it is for.
    pub fn levels(&self) -> &'l Levels {
        self.levels
    }

    /// `T_face` (K): the temperature at interface 0 of the in-layer profile
    /// of the layer the air crossing it leaves, for a column of surface
    /// pressure `ps` (Pa) whose layers' temperatures are `temperature` (top
    /// first, one per layer) and a mass flux `mass_flux` across the
    /// interface (Pa s⁻¹, downward positive): layer 1's where it rises, the
    /// top layer's where it sinks; `None` where it is 0.
    pub fn face_temperature(&self, ps: f64, temperature: &[f64], mass_flux: f64) -> Option<f64> {
        if mass_flux == 0.0 {
            return None;
        }
        let profile = Profile::new(
            self.params,
            self.gas,
            self.levels,
            ps,
            self.gravity,
            temperature,
        );
        let side = if mass_flux < 0.0 { 1 } else { 0 };
        Some(profile.at_interface(0, side))
    }

    /// The heat `H = c_p Π_i W (θ_face − θ̂) / g` (W m⁻²) into layer 1 (and
    /// out of the top layer) for a column of surface pressure `ps` (Pa)
    /// whose layers' potential temperatures and mean Exner functions are
    /// `theta` and `exner` (top first, one per layer), whose Exner function
    /// at interface 0 is `interface_exner` (`Π_i`), and a mass flux
    /// `mass_flux` across that interface (`W`, Pa s⁻¹, downward positive):
    /// `θ_face = T_face / Π_i` from
    /// [`face_temperature`](Self::face_temperature) with `Tₖ = θₖ Πₖ`, and
    /// `θ̂ = (θ₀ + θ₁)/2` as the dynamics form it. Exactly 0 for `W = 0`.
    pub fn heat(
        &self,
        ps: f64,
        (theta, exner): (&[f64], &[f64]),
        interface_exner: f64,
        mass_flux: f64,
    ) -> f64 {
        let n = self.levels.count();
        let mut temperature = [0.0; MAX_LAYERS];
        for k in 0..n {
            temperature[k] = theta[k] * exner[k];
        }
        match self.face_temperature(ps, &temperature[..n], mass_flux) {
            None => 0.0,
            Some(face) => {
                // As the dynamics form it.
                let centred = 0.5 * (theta[0] + theta[1]);
                let face = face / interface_exner;
                self.gas.heat_capacity * interface_exner * mass_flux * (face - centred)
                    / self.gravity
            }
        }
    }
}

/// Saturation specific humidity (kg kg⁻¹) at temperature `t` and pressure
/// `p`.
pub fn saturation_humidity(t: f64, p: f64) -> f64 {
    specific_humidity(saturation_pressure(t), p)
}

/// Intervals of [`SaturationTable`], their width (K) and where they start:
/// 148.15 to 353.15 K, with 0 °C on a boundary, where the formula changes.
const TABLE_INTERVALS: usize = 1640;
const TABLE_STEP: f64 = 0.125;
/// Intervals below 0 °C.
const TABLE_ICE: usize = 1000;
const TABLE_START: f64 = 273.15 - TABLE_ICE as f64 * TABLE_STEP;
/// `1 / TABLE_STEP`; the step is a power of two, so multiplying by this is
/// dividing by the step, exactly.
const TABLE_SCALE: f64 = 1.0 / TABLE_STEP;
const _: () = assert!(TABLE_STEP * TABLE_SCALE == 1.0 && TABLE_STEP == 0.125);

/// [`saturation_pressure`] tabulated for the physics' every column and
/// step (the convective parcels' lift, the moist physics, the surface
/// fluxes, the radiation's water): per interval, the values and (scaled)
/// slopes at its ends, for cubic Hermite interpolation. Agrees with the
/// formula to a few parts in 10⁹ (at the cold end; closer when warmer).
/// Diagnostics, set-up and tests keep the formula.
pub(crate) struct SaturationTable(Vec<[f64; 4]>);

impl SaturationTable {
    pub(crate) fn get() -> &'static Self {
        static TABLE: std::sync::OnceLock<SaturationTable> = std::sync::OnceLock::new();
        TABLE.get_or_init(|| {
            // The Magnus forms of `saturation_pressure` and their slopes,
            // each interval with the branch it lies in.
            let end = |i: usize, ice: bool| -> (f64, f64) {
                let c = TABLE_START + TABLE_STEP * i as f64 - 273.15;
                let (e0, a, b) = if ice {
                    (611.21, 22.587, 273.86)
                } else {
                    (610.94, 17.625, 243.04)
                };
                let e = e0 * fms_math::exp(a * c / (c + b));
                (e, TABLE_STEP * e * a * b / ((c + b) * (c + b)))
            };
            Self(
                (0..TABLE_INTERVALS)
                    .map(|i| {
                        let ice = i < TABLE_ICE;
                        let ((f0, d0), (f1, d1)) = (end(i, ice), end(i + 1, ice));
                        [f0, f1, d0, d1]
                    })
                    .collect(),
            )
        })
    }

    /// Saturation vapour pressure (Pa) at `t` (K); the formula itself
    /// outside the table.
    pub(crate) fn pressure(&self, t: f64) -> f64 {
        let x = (t - TABLE_START) * TABLE_SCALE;
        if !(x >= 0.0 && x < TABLE_INTERVALS as f64) {
            return saturation_pressure(t);
        }
        let i = x as usize;
        let u = x - i as f64;
        let [f0, f1, d0, d1] = self.0[i];
        let (u2, u3) = (u * u, u * u * u);
        f0 * (2.0 * u3 - 3.0 * u2 + 1.0)
            + d0 * (u3 - 2.0 * u2 + u)
            + f1 * (3.0 * u2 - 2.0 * u3)
            + d1 * (u3 - u2)
    }

    /// Saturation specific humidity (kg kg⁻¹) at `t` (K) and pressure `p`
    /// (Pa): [`saturation_humidity`] from the table.
    pub(crate) fn humidity(&self, t: f64, p: f64) -> f64 {
        specific_humidity(self.pressure(t), p)
    }
}

/// Each layer's saturation, for the moist physics.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LayerSaturation {
    /// Mass-weighted mean saturation specific humidity `q̄*` (kg kg⁻¹).
    pub mean: f64,
    /// Mass-weighted mean of the humidity profile shape times saturation:
    /// a layer holding `qₖ` has relative humidity `(qₖ / shaped) ·
    /// shape(σ)` at each level.
    pub shaped: f64,
}

/// Saturation of each layer at layer-mean temperatures `t` (K, top first),
/// along the in-layer temperature profile (by Gauss–Legendre quadrature).
pub fn layer_saturation(
    params: &RadiationParams,
    gas: Gas,
    levels: &Levels,
    ps: f64,
    gravity: f64,
    t: &[f64],
) -> Vec<LayerSaturation> {
    let mut out = vec![LayerSaturation::default(); levels.count()];
    layer_saturation_into(params, gas, levels, ps, gravity, t, &mut out);
    out
}

/// [`layer_saturation`] into `out` (one per layer).
pub fn layer_saturation_into(
    params: &RadiationParams,
    gas: Gas,
    levels: &Levels,
    ps: f64,
    gravity: f64,
    t: &[f64],
    out: &mut [LayerSaturation],
) {
    let profile = Profile::new(params, gas, levels, ps, gravity, t);
    saturation_into(&profile, out);
}

fn saturation_into(profile: &Profile, out: &mut [LayerSaturation]) {
    let ps = profile.ps;
    let table = SaturationTable::get();
    let layers = (0..profile.levels.count()).map(|k| {
        let (a, b) = profile.levels.bounds(k);
        let (mut mean, mut shaped) = (0.0, 0.0);
        for (g, (x, w)) in GAUSS.into_iter().enumerate() {
            let s = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let q = table.humidity(profile.at_node(k, g), s * ps);
            mean += 0.5 * w * q;
            shaped += 0.5 * w * humidity_shape(s) * q;
        }
        LayerSaturation { mean, shaped }
    });
    for (out, sat) in out.iter_mut().zip(layers) {
        *out = sat;
    }
}

/// Per interface, specific humidity there relative to each adjacent layer's
/// mean, along each layer's in-layer profile (that of [`layer_saturation`]):
/// `[upper layer at its bottom, lower layer at its top]`. Water is concentrated low in each layer, so the lower
/// layer's air at the interface holds far less than its mean, and the upper
/// layer's far more. The dynamics carries humidity across the interfaces at
/// these values.
pub fn interface_humidity_ratios(
    params: &RadiationParams,
    gas: Gas,
    levels: &Levels,
    ps: f64,
    gravity: f64,
    t: &[f64],
) -> Vec<[f64; 2]> {
    let mut out = vec![[0.0; 2]; levels.count() - 1];
    interface_humidity_ratios_into(params, gas, levels, ps, gravity, t, &mut out);
    out
}

/// [`interface_humidity_ratios`] into `out` (one per interior interface).
pub fn interface_humidity_ratios_into(
    params: &RadiationParams,
    gas: Gas,
    levels: &Levels,
    ps: f64,
    gravity: f64,
    t: &[f64],
    out: &mut [[f64; 2]],
) {
    let profile = Profile::new(params, gas, levels, ps, gravity, t);
    let mut sat = [LayerSaturation::default(); MAX_LAYERS];
    saturation_into(&profile, &mut sat[..levels.count()]);
    for ((j, &sigma), ratios) in levels.interior().iter().enumerate().zip(out) {
        *ratios = std::array::from_fn(|side| {
            let k = j + side;
            let at = humidity_shape(sigma)
                * SaturationTable::get().humidity(profile.at_interface(j, side), sigma * ps);
            if sat[k].shaped > 0.0 {
                at / sat[k].shaped
            } else {
                1.0
            }
        });
    }
}

/// A slab of gas between two levels, within one layer.
#[derive(Clone, Copy, Debug, Default)]
struct Slab {
    layer: usize,
    top: f64,
    bottom: f64,
    /// Water (kg m⁻²), pressure-weighted water and continuum absorber.
    water: f64,
    weighted: f64,
    continuum: f64,
}

impl Slab {
    /// Whether `other` has the same optical depths in every interval.
    fn same_optics(&self, other: &Self) -> bool {
        self.top.to_bits() == other.top.to_bits()
            && self.bottom.to_bits() == other.bottom.to_bits()
            && self.weighted.to_bits() == other.weighted.to_bits()
            && self.continuum.to_bits() == other.continuum.to_bits()
    }
}

/// One element of the column, top to bottom.
#[derive(Clone, Copy, Debug)]
enum Element {
    Slab(usize),
    Sheet(usize),
}

/// Diffusivity factor: the mean slant path of diffuse light (air masses).
const DIFFUSIVITY: f64 = 1.66;

/// Asymmetry factor `g` of cloud droplets' scattering of sunlight, for the
/// beam's reflectance off a cloud sheet ([`beam_optics`], with
/// [`RadiationParams::sun_angle`]); the clear air's Rayleigh scattering is
/// symmetric (`g = 0`).
pub const CLOUD_ASYMMETRY: f64 = 0.85;

/// The delta-scaled asymmetry `g' = g/(1 + g)` of cloud.
const CLOUD_SCALED_ASYMMETRY: f64 = CLOUD_ASYMMETRY / (1.0 + CLOUD_ASYMMETRY);

/// The cosine of the zenith angle at which a layer reflects a direct beam as
/// it reflects diffuse light, `R(r, 2/3) = r` ([`beam_optics`]): the
/// delta-Eddington mean cosine of diffuse light.
pub const DIFFUSE_COSINE: f64 = 2.0 / 3.0;

/// The smallest sun's cosine the beam formulas use ([`beam_optics`] and the
/// slant path `1/μ̄`).
const MIN_SUN_COSINE: f64 = 0.05;

/// Delta-Eddington optics of a conservatively scattering layer for a direct
/// beam at cosine `mu`: the layer's reflectance for the beam, and the share
/// of the beam that passes it unscattered, given `r` (0 ≤ r < 1), its
/// reflectance for diffuse light, and `g_scaled`, the delta-scaled asymmetry
/// `g' = g/(1 + g)` of its scattering:
///
/// `R(r, μ) = r + (1 − r)(1/2 − 3μ/4)(1 − e^{−τ'/μ})`, `u(r, μ) = e^{−τ'/μ}`,
/// with `τ' = 4r / (3(1 − g')(1 − r))`; the middle factor is written
/// `(3/4)(2/3 − μ)` with [`DIFFUSE_COSINE`], so `R(r, 2/3) = r` exactly.
/// `μ` is taken no smaller than 0.05. For `r = 0` (or less), `R = 0` and
/// `u = 1`; for `r ≥ 1`, `R = r` and `u = 0`.
pub fn beam_optics(r: f64, mu: f64, g_scaled: f64) -> (f64, f64) {
    if r <= 0.0 {
        return (0.0, 1.0);
    }
    if r >= 1.0 {
        return (r, 0.0);
    }
    let mu = mu.max(MIN_SUN_COSINE);
    let tau = 4.0 * r / (3.0 * (1.0 - g_scaled) * (1.0 - r));
    let u = fms_math::exp(-tau / mu);
    (
        r + (1.0 - r) * (0.75 * (DIFFUSE_COSINE - mu)) * (1.0 - u),
        u,
    )
}

/// Open water's albedo for a direct beam at cosine `mu` (capped at 1), for
/// water of diffuse albedo `albedo`: Taylor et al. (1996)'s
/// `0.037 / (1.1 μ^1.4 + 0.15)`, scaled so that a water albedo of 0.06
/// reproduces it, `α · 0.037 / (0.06 (1.1 μ^1.4 + 0.15))`.
pub fn open_water_direct_albedo(albedo: f64, mu: f64) -> f64 {
    (albedo * 0.037 / (0.06 * (1.1 * fms_math::pow(mu, 1.4) + 0.15))).min(1.0)
}

/// What a column's fluxes share whatever its clouds: its temperatures, its
/// CO₂ band, and in each spectral interval the Planck emission of the
/// layers' edges, of the surface and of the Rayleigh sheet.
#[derive(Clone, Copy, Debug)]
struct Shared {
    width: f64,
    spectrum: Spectrum,
    /// Per interval: at the top layer's top, each interface and the
    /// surface air (`N + 1`).
    edges: [[f64; MAX_LAYERS + 1]; MAX_INTERVALS],
    /// Per interval: the surface's and the Rayleigh sheet's.
    surface: [f64; MAX_INTERVALS],
    rayleigh: [f64; MAX_INTERVALS],
    /// The top slab's ozone transmissivities: direct and diffuse.
    ozone: [f64; 2],
    /// The temperatures (K) the edges' emission is of: the top layer's
    /// top, each interface and the surface air (`N + 1`).
    edge_temperature: [f64; MAX_LAYERS + 1],
}

/// One sky's work through a column: its sheets, slabs and elements, and the
/// fluxes as they add up.
#[derive(Clone, Copy, Debug)]
struct Sky {
    /// The clouds, then the clear air's Rayleigh sheet.
    sheets: Fixed<Cloud, MAX_SHEETS>,
    sheet_layer: [usize; MAX_SHEETS],
    /// Each sheet's temperature (the profile's at its level; unset for
    /// empty sheets, which aren't elements, and the Rayleigh sheet, whose
    /// emission is shared), and its Planck emission in the current interval.
    sheet_temperature: [f64; MAX_SHEETS],
    sheet_planck: [[f64; MAX_INTERVALS]; MAX_SHEETS],
    slabs: Fixed<Slab, MAX_SLABS>,
    elements: Fixed<Element, MAX_ELEMENTS>,
    /// Per slab: a slab of the reference sky with the same optics (whose
    /// transmissivities are this one's), if any.
    twin: [Option<usize>; MAX_SLABS],
    /// Per Gauss node of each slab: mass, σ and `shape × q*`.
    nodes: Fixed<(f64, f64, f64), { 4 * MAX_SLABS }>,
    shaped: [f64; MAX_LAYERS],
    amplitude: [f64; MAX_LAYERS],
    // Work arrays.
    optics: [(f64, f64, f64, f64); MAX_ELEMENTS],
    direct: [f64; MAX_ELEMENTS + 1],
    reflect: [f64; MAX_ELEMENTS + 1],
    rising: [f64; MAX_ELEMENTS + 1],
    down: [f64; MAX_ELEMENTS + 1],
    absorbed: [f64; MAX_ELEMENTS],
    tau: [f64; MAX_SLABS],
    clear: [f64; MAX_SLABS],
    layer_tau: [f64; MAX_LAYERS],
    above: [f64; MAX_LAYERS],
    emit: [(f64, f64); MAX_ELEMENTS],
    rise: [f64; MAX_ELEMENTS + 1],
    fall: [f64; MAX_ELEMENTS + 1],
    // The fluxes.
    water: [f64; MAX_LAYERS],
    layers: [f64; MAX_LAYERS],
    surface_shortwave: f64,
    surface_visible: f64,
    escaped: f64,
    outgoing: f64,
    surface_down: f64,
    surface_up: f64,
    /// Diagnostics: each layer's shortwave heating alone (W m⁻²) and the
    /// sunlight reaching the surface (W m⁻², before its albedo), from the
    /// last [`sky_shortwave`].
    shortwave_layers: [f64; MAX_LAYERS],
    surface_incident: f64,
    /// Per band of sunlight, from the last [`sky_shortwave`]: the diffuse
    /// light and the beam reaching the surface (W m⁻², before its albedo),
    /// and the beam's share not yet scattered there (1 without
    /// [`RadiationParams::sun_angle`]).
    surface_light: [[f64; 3]; 2],
}

impl Sky {
    const EMPTY: Self = Self {
        sheets: Fixed {
            items: [Cloud::NONE; MAX_SHEETS],
            len: 0,
        },
        sheet_layer: [0; MAX_SHEETS],
        sheet_temperature: [0.0; MAX_SHEETS],
        sheet_planck: [[0.0; MAX_INTERVALS]; MAX_SHEETS],
        slabs: Fixed {
            items: [Slab {
                layer: 0,
                top: 0.0,
                bottom: 0.0,
                water: 0.0,
                weighted: 0.0,
                continuum: 0.0,
            }; MAX_SLABS],
            len: 0,
        },
        elements: Fixed {
            items: [Element::Slab(0); MAX_ELEMENTS],
            len: 0,
        },
        twin: [None; MAX_SLABS],
        nodes: Fixed {
            items: [(0.0, 0.0, 0.0); 4 * MAX_SLABS],
            len: 0,
        },
        shaped: [0.0; MAX_LAYERS],
        amplitude: [0.0; MAX_LAYERS],
        optics: [(0.0, 0.0, 0.0, 0.0); MAX_ELEMENTS],
        direct: [0.0; MAX_ELEMENTS + 1],
        reflect: [0.0; MAX_ELEMENTS + 1],
        rising: [0.0; MAX_ELEMENTS + 1],
        down: [0.0; MAX_ELEMENTS + 1],
        absorbed: [0.0; MAX_ELEMENTS],
        tau: [0.0; MAX_SLABS],
        clear: [0.0; MAX_SLABS],
        layer_tau: [0.0; MAX_LAYERS],
        above: [0.0; MAX_LAYERS],
        emit: [(0.0, 0.0); MAX_ELEMENTS],
        rise: [0.0; MAX_ELEMENTS + 1],
        fall: [0.0; MAX_ELEMENTS + 1],
        water: [0.0; MAX_LAYERS],
        layers: [0.0; MAX_LAYERS],
        surface_shortwave: 0.0,
        surface_visible: 0.0,
        escaped: 0.0,
        outgoing: 0.0,
        surface_down: 0.0,
        surface_up: 0.0,
        shortwave_layers: [0.0; MAX_LAYERS],
        surface_incident: 0.0,
        surface_light: [[0.0; 3]; 2],
    };
}

/// Working storage for the radiation of one column at a time, reused from
/// column to column (each call sets everything it reads).
#[derive(Clone, Debug)]
pub(crate) struct RadiationScratch {
    shared: Shared,
    /// The clear sky (the reference), and the sky with the column's clouds.
    skies: [Sky; 2],
}

/// The shortwave parts of the last [`sky_fluxes_into`]: per sky (all-sky
/// first, then clear), each layer's shortwave heating (W m⁻²), and the
/// sunlight reaching the surface before its albedo (W m⁻²). Diagnostics
/// only: the fluxes don't use them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct ShortwaveSplit {
    pub layers: [[f64; MAX_LAYERS]; 2],
    pub surface_down: [f64; 2],
}

impl Default for ShortwaveSplit {
    fn default() -> Self {
        Self {
            layers: [[0.0; MAX_LAYERS]; 2],
            surface_down: [0.0; 2],
        }
    }
}

impl RadiationScratch {
    /// The shortwave parts of the last [`sky_fluxes_into`] with this scratch.
    pub(crate) fn shortwave_split(&self) -> ShortwaveSplit {
        let [reference, sky] = &self.skies;
        ShortwaveSplit {
            layers: [sky.shortwave_layers, reference.shortwave_layers],
            surface_down: [sky.surface_incident, reference.surface_incident],
        }
    }

    /// Per band of sunlight ([`VISIBLE`], [`NEAR_INFRARED`]), the all-sky
    /// light reaching the surface in the last [`sky_fluxes_into`] with this
    /// scratch: diffuse (W m⁻²), the beam (W m⁻²), and the beam's share not
    /// yet scattered (1 without [`RadiationParams::sun_angle`]).
    pub(crate) fn surface_light(&self) -> [[f64; 3]; 2] {
        self.skies[1].surface_light
    }

    pub(crate) fn new() -> Self {
        Self {
            shared: Shared {
                width: 0.0,
                spectrum: spectrum(0.0),
                edges: [[0.0; MAX_LAYERS + 1]; MAX_INTERVALS],
                surface: [0.0; MAX_INTERVALS],
                rayleigh: [0.0; MAX_INTERVALS],
                ozone: [0.0; 2],
                edge_temperature: [0.0; MAX_LAYERS + 1],
            },
            skies: [Sky::EMPTY; 2],
        }
    }
}

/// Radiative fluxes of one column.
///
/// # Panics
/// If the column has more than [`MAX_CLOUDS`] cloud sheets.
pub fn column_fluxes(params: &RadiationParams, gas: Gas, column: &Column) -> Fluxes {
    let mut out = Fluxes::default();
    let mut scratch = RadiationScratch::new();
    let [_, sky] = &mut scratch.skies;
    let shared = &mut scratch.shared;
    let profile_t = shared_values(params, gas, column, shared);
    let profile = Profile::new(
        params,
        gas,
        column.levels,
        column.ps,
        column.gravity,
        &profile_t,
    );
    sky_setup(params, column, column.clouds, &profile, None, sky);
    sky_shortwave(params, column, shared, sky);
    sky_planck(shared, sky);
    let levels = column.levels;
    for (index, &(_, _, kind)) in shared.spectrum.intervals.iter().enumerate() {
        for &(share, scale) in terms(kind, params).iter() {
            sky_longwave(params, levels, shared, index, kind, share, scale, None, sky);
        }
    }
    sky_fluxes(levels.count(), column, shared, sky, &mut out);
    out
}

/// The fluxes of `column` with its clouds, into `all`, and with none
/// (clear sky), into `clear`: the same values as [`column_fluxes`] of each,
/// sharing what doesn't depend on the clouds.
///
/// # Panics
/// If the column has more than [`MAX_CLOUDS`] cloud sheets.
pub(crate) fn sky_fluxes_into(
    params: &RadiationParams,
    gas: Gas,
    column: &Column,
    scratch: &mut RadiationScratch,
    all: &mut Fluxes,
    clear: &mut Fluxes,
) {
    let RadiationScratch { shared, skies } = scratch;
    let [reference, sky] = skies;
    let profile_t = shared_values(params, gas, column, shared);
    let profile = Profile::new(
        params,
        gas,
        column.levels,
        column.ps,
        column.gravity,
        &profile_t,
    );
    let none = [Cloud::NONE; MAX_CLOUDS];
    assert!(
        column.clouds.len() <= MAX_CLOUDS,
        "at most {MAX_CLOUDS} clouds"
    );
    sky_setup(
        params,
        column,
        &none[..column.clouds.len()],
        &profile,
        None,
        reference,
    );
    sky_setup(
        params,
        column,
        column.clouds,
        &profile,
        Some(reference),
        sky,
    );
    sky_shortwave(params, column, shared, reference);
    sky_shortwave(params, column, shared, sky);
    sky_planck(shared, reference);
    sky_planck(shared, sky);
    let levels = column.levels;
    for (index, &(_, _, kind)) in shared.spectrum.intervals.iter().enumerate() {
        for &(share, scale) in terms(kind, params).iter() {
            sky_longwave(
                params, levels, shared, index, kind, share, scale, None, reference,
            );
            sky_longwave(
                params,
                levels,
                shared,
                index,
                kind,
                share,
                scale,
                Some(&reference.clear),
                sky,
            );
        }
    }
    let n = levels.count();
    sky_fluxes(n, column, shared, sky, all);
    sky_fluxes(n, column, shared, reference, clear);
}

/// The spectral groups of [`LongwaveSplit::intervals`], in its order.
pub const INTERVAL_GROUPS: [&str; 5] = [
    "co2_band",
    "window",
    "water_cores",
    "water_edges",
    "water_rotation",
];

/// A clear sky's longwave split for diagnosis ([`clear_sky_split`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LongwaveSplit {
    /// Outgoing longwave (W m⁻²) by spectral group ([`INTERVAL_GROUPS`]):
    /// the CO₂ band, the window, water's band cores, their edges, and the
    /// rotation band (0 unless [`RadiationParams::water_rotation`] isn't 1,
    /// when it is taken from the cores).
    pub intervals: [f64; 5],
    /// Downward longwave at the surface (W m⁻²) by the same groups.
    pub surface_down: [f64; 5],
    /// Outgoing longwave (W m⁻²) by where it is emitted: each layer, top
    /// first (what it emits upward that reaches space).
    pub layers: Vec<f64>,
    /// The surface's emission that reaches space (W m⁻²).
    pub surface: f64,
    /// The edge temperatures (K) the longwave uses: the top layer's top,
    /// each interface and the surface air (σ = 1).
    pub edges: Vec<f64>,
}

impl Kind {
    /// Its place in [`INTERVAL_GROUPS`].
    fn group(self) -> usize {
        match self {
            Kind::Co2 => 0,
            Kind::Window => 1,
            Kind::Water => 2,
            Kind::WaterEdge => 3,
            Kind::WaterRotation => 4,
        }
    }
}

/// The clear-sky fluxes of `column` (its clouds left out) as the model's
/// radiation computes them (the clear sky of a run's radiation, which the test
/// `the_split_is_the_models_clear_sky` pins bit for bit), with the outgoing
/// longwave split by spectral group and by source, and the downward
/// longwave at the surface by spectral group. A diagnostic: the model's
/// steps don't call it.
pub fn clear_sky_split(
    params: &RadiationParams,
    gas: Gas,
    column: &Column,
) -> (Fluxes, LongwaveSplit) {
    let column = Column {
        clouds: &[],
        ..*column
    };
    let mut out = Fluxes::default();
    let mut scratch = RadiationScratch::new();
    let [sky, _] = &mut scratch.skies;
    let shared = &mut scratch.shared;
    let profile_t = shared_values(params, gas, &column, shared);
    let profile = Profile::new(
        params,
        gas,
        column.levels,
        column.ps,
        column.gravity,
        &profile_t,
    );
    sky_setup(params, &column, &[], &profile, None, sky);
    sky_shortwave(params, &column, shared, sky);
    sky_planck(shared, sky);
    let levels = column.levels;
    let n = levels.count();
    let mut split = LongwaveSplit {
        layers: vec![0.0; n],
        edges: shared.edge_temperature[..=n].to_vec(),
        ..LongwaveSplit::default()
    };
    for (index, &(_, _, kind)) in shared.spectrum.intervals.iter().enumerate() {
        for &(share, scale) in terms(kind, params).iter() {
            let (outgoing, down) = (sky.outgoing, sky.surface_down);
            sky_longwave(params, levels, shared, index, kind, share, scale, None, sky);
            split.intervals[kind.group()] += sky.outgoing - outgoing;
            split.surface_down[kind.group()] += sky.surface_down - down;
            // What each element emits upward, through everything above it.
            let mut through = 1.0;
            for (j, e) in sky.elements.iter().enumerate() {
                let (layer, transmit) = match *e {
                    Element::Slab(i) => (sky.slabs[i].layer, sky.clear[i]),
                    Element::Sheet(c) => (sky.sheet_layer[c], 1.0 - sky.sheets[c].emissivity),
                };
                split.layers[layer] += through * sky.emit[j].0;
                through *= transmit;
            }
            split.surface += through * share * shared.surface[index];
        }
    }
    sky_fluxes(n, &column, shared, sky, &mut out);
    (out, split)
}

/// The parts of an interval's band and their absorption coefficients.
fn terms(kind: Kind, params: &RadiationParams) -> Fixed<(f64, f64), 4> {
    let mut out = Fixed::filled((0.0, 0.0));
    match kind {
        Kind::Water | Kind::WaterEdge | Kind::WaterRotation => {
            for term in water_terms(params.water_spread, params.water_weights) {
                out.push(term);
            }
        }
        _ => out.push((1.0, 1.0)),
    }
    out
}

/// Fill `shared` for `column`, and return its layer temperatures (for the
/// profile).
fn shared_values(
    params: &RadiationParams,
    gas: Gas,
    column: &Column,
    shared: &mut Shared,
) -> [f64; MAX_LAYERS] {
    let levels = column.levels;
    let n_layers = levels.count();
    let mut exner = [0.0; MAX_LAYERS];
    levels.layer_exner_into(gas, column.ps, &mut exner[..n_layers]);
    let mut temperature = [0.0; MAX_LAYERS];
    for k in 0..n_layers {
        temperature[k] = column.theta[k] * exner[k];
    }
    let profile = Profile::new(params, gas, levels, column.ps, column.gravity, &temperature);
    // Edge temperatures: each interface that of the layer below it, along
    // the convective lapse rate through its mean; the lowest layer's bottom
    // the surface air; the top layer's top its own mean temperature (an
    // isothermal, stratosphere-like cap). The same whether or not the top
    // layer's in-layer profile is capped: neither uses it.
    let mut edge_temperature = [0.0; MAX_LAYERS + 1];
    edge_temperature[0] = temperature[0];
    for j in 0..n_layers - 1 {
        edge_temperature[j + 1] = profile.interface(j);
    }
    edge_temperature[n_layers] = profile.in_layer(n_layers - 1, 1.0);
    let rayleigh = profile.at(RAYLEIGH_SIGMA);
    let ts = column.surface_temperature;
    shared.width = co2_band_width(params, column);
    shared.spectrum = spectrum_with(shared.width, params.rotation_edge());
    let spectrum = &shared.spectrum;
    let mut planck = [0.0; MAX_INTERVALS];
    for (k, &t) in edge_temperature[..=n_layers].iter().enumerate() {
        spectrum.planck(t, &mut planck);
        for (edges, &p) in shared
            .edges
            .iter_mut()
            .zip(&planck[..spectrum.intervals.len()])
        {
            edges[k] = p;
        }
    }
    spectrum.planck(rayleigh, &mut shared.rayleigh);
    spectrum.planck(ts, &mut shared.surface);
    shared.ozone =
        [1.0 / params.mu, DIFFUSIVITY].map(|m| fms_math::exp(-m * params.ozone_absorption));
    shared.edge_temperature = edge_temperature;
    temperature
}

/// Black-body emission (W m⁻²) at `t`.
fn black(t: f64) -> f64 {
    STEFAN_BOLTZMANN * t * t * t * t
}

/// Level of the clear air's Rayleigh sheet: the atmosphere's mass centre.
const RAYLEIGH_SIGMA: f64 = 0.5;

/// Set up `sky` with cloud sheets `clouds`: its sheets, its slabs (the
/// layers cut at the sheets) with each slab's water, `q(p) = Aₖ · shape(σ) ·
/// q*(T(p), p)` where `Aₖ` is fixed ([`Humidity::Fixed`]) or set so the
/// layer holds its humidity, and its elements top to bottom. A slab with
/// the same edges as one of the `reference` sky has the same water at its
/// nodes.
fn sky_setup(
    params: &RadiationParams,
    column: &Column,
    clouds: &[Cloud],
    profile: &Profile,
    reference: Option<&Sky>,
    sky: &mut Sky,
) {
    let levels = column.levels;
    let n = levels.count();
    assert!(clouds.len() <= MAX_CLOUDS, "at most {MAX_CLOUDS} clouds");
    // The clouds, each at its level (a sheet with an anvil temperature
    // where the profile reaches it; that level is the sheet's for its
    // layer, its temperature, the cuts and the elements' order alike), then
    // the clear air's Rayleigh scattering.
    sky.sheets.clear();
    for &c in clouds {
        sky.sheets.push(Cloud {
            sigma: profile.anvil_level(c.sigma, c.anvil_temperature),
            ..c
        });
    }
    sky.sheets.push(Cloud {
        sigma: RAYLEIGH_SIGMA,
        reflectance: params.rayleigh,
        emissivity: 0.0,
        anvil_temperature: 0.0,
        albedo: params.rayleigh,
    });
    let rayleigh = sky.sheets.len() - 1;
    for (c, sheet) in sky.sheets.iter().enumerate() {
        sky.sheet_layer[c] = levels.layer_of(sheet.sigma);
        sky.sheet_temperature[c] = if c == rayleigh || sheet.is_empty() {
            0.0
        } else {
            profile.at(sheet.sigma)
        };
    }
    let sheets = &sky.sheets;
    let mut cuts = Fixed::<f64, { MAX_LAYERS + 1 + MAX_SHEETS }>::filled(0.0);
    for &s in levels.interfaces() {
        cuts.push(s);
    }
    for c in sheets.iter() {
        if !c.is_empty() && c.sigma > 0.0 && c.sigma < 1.0 {
            cuts.push(c.sigma);
        }
    }
    cuts.sort_by(f64::total_cmp);
    sky.slabs.clear();
    let mut last: Option<f64> = None;
    for &cut in cuts.iter() {
        if let Some(top) = last {
            if top == cut {
                continue;
            }
            // The layer of the slab's bottom: a slab lies within one layer,
            // and its bottom, on that layer's lower interface or above it,
            // belongs to it (a level on an interface is the layer above's)
            // even for a slab one number thick below an interface, whose
            // mid-level may round onto the interface.
            sky.slabs.push(Slab {
                layer: levels.layer_of(cut),
                top,
                bottom: cut,
                ..Slab::default()
            });
        }
        last = Some(cut);
    }
    // Nodes: (mass, σ, shape × q*).
    sky.nodes.clear();
    sky.shaped[..n].fill(0.0);
    let interfaces = levels.interfaces();
    for slab in sky.slabs.iter() {
        let (a, b) = (slab.top, slab.bottom);
        // The same nodes in the reference sky (the same values), or a
        // whole layer's (whose profile there is memoized).
        let twin = reference.and_then(|r| {
            r.slabs
                .iter()
                .position(|s| s.top.to_bits() == a.to_bits() && s.bottom.to_bits() == b.to_bits())
        });
        let whole = a == interfaces[slab.layer] && b == interfaces[slab.layer + 1];
        for (g, (x, w)) in GAUSS.into_iter().enumerate() {
            let s = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let mass = 0.5 * w * (b - a) * column.ps / column.gravity;
            let q = match (twin, reference) {
                (Some(j), Some(r)) => r.nodes[4 * j + g].2,
                _ => {
                    let t = if whole {
                        profile.at_node(slab.layer, g)
                    } else {
                        profile.in_layer(slab.layer, s)
                    };
                    humidity_shape(s) * SaturationTable::get().humidity(t, s * column.ps)
                }
            };
            sky.shaped[slab.layer] += mass * q;
            sky.nodes.push((mass, s, q));
        }
    }
    let ds = levels.dsigma();
    for k in 0..n {
        sky.amplitude[k] = match column.humidity {
            Humidity::Fixed => params.surface_humidity,
            Humidity::Layers(q) => {
                let water = q[k].max(0.0) * ds[k] * column.ps / column.gravity;
                if sky.shaped[k] > 0.0 {
                    water / sky.shaped[k]
                } else {
                    0.0
                }
            }
        };
    }
    let p0 = REFERENCE_PRESSURE;
    for (j, slab) in sky.slabs.iter_mut().enumerate() {
        for &(mass, s, q) in &sky.nodes[4 * j..4 * j + 4] {
            let q = sky.amplitude[slab.layer] * q;
            let p = s * column.ps;
            let e = (q * p / (EPSILON + (1.0 - EPSILON) * q)).min(0.25 * p);
            slab.water += mass * q;
            slab.weighted += mass * q * p / p0;
            slab.continuum += mass * q * e / 1000.0;
        }
    }
    for (j, slab) in sky.slabs.iter().enumerate() {
        sky.twin[j] = reference.and_then(|r| r.slabs.iter().position(|s| s.same_optics(slab)));
    }
    // Elements: slabs, with each cloud sheet at its level (sorted by level,
    // in sheet order where levels are equal).
    let mut order = Fixed::<usize, MAX_SHEETS>::filled(0);
    for c in 0..sheets.len() {
        if !sheets[c].is_empty() {
            order.push(c);
        }
    }
    order.sort_by(|&a, &b| sheets[a].sigma.total_cmp(&sheets[b].sigma));
    sky.elements.clear();
    let mut next = order.iter().copied().peekable();
    for (j, slab) in sky.slabs.iter().enumerate() {
        while let Some(&c) = next.peek() {
            if sheets[c].sigma <= slab.top {
                sky.elements.push(Element::Sheet(c));
                next.next();
            } else {
                break;
            }
        }
        sky.elements.push(Element::Slab(j));
    }
    for c in next {
        sky.elements.push(Element::Sheet(c));
    }
    sky.water[..n].fill(0.0);
    for slab in sky.slabs.iter() {
        sky.water[slab.layer] += slab.water;
    }
    sky.layers[..n].fill(0.0);
    sky.outgoing = 0.0;
    sky.surface_down = 0.0;
    sky.surface_up = 0.0;
}

/// Shortwave, in two bands: the visible (ozone at the top) and the
/// near-infrared (water vapour). Each band runs the adding method through
/// the same sheets and surface. Water's absorption saturates with the path
/// from the top: transmissivity `exp(−a√(mW))` along `m` air masses through
/// `W` of water (pressure-weighted with
/// [`RadiationParams::shortwave_pressure_path`]), so a slab between cumulative paths `W₁` and `W₂` transmits
/// `exp(−a(√(mW₂) − √(mW₁)))` and the column's absorption doesn't depend on
/// how it's cut into slabs.
fn sky_shortwave(params: &RadiationParams, column: &Column, shared: &Shared, sky: &mut Sky) {
    let mut path = [0.0; MAX_SLABS + 1];
    for (j, slab) in sky.slabs.iter().enumerate() {
        let water = if params.shortwave_pressure_path {
            slab.weighted
        } else {
            slab.water
        };
        path[j + 1] = path[j] + water;
    }
    let s = column.insolation.max(0.0);
    sky.surface_shortwave = 0.0;
    sky.surface_visible = 0.0;
    sky.escaped = 0.0;
    sky.surface_incident = 0.0;
    for (b, share) in [
        (VISIBLE, 1.0 - params.near_infrared),
        (NEAR_INFRARED, params.near_infrared),
    ] {
        let transmit = |j: usize, m: f64, diffuse: usize| {
            if b == VISIBLE {
                if j == 0 { shared.ozone[diffuse] } else { 1.0 }
            } else {
                let a = params.water_absorption;
                fms_math::exp(-a * ((m * path[j + 1]).sqrt() - (m * path[j]).sqrt()))
            }
        };
        let (surface, escaped, unscattered) = if params.sun_angle {
            // The beam's slant path at the column's own sun, through the
            // ozone at the top as through the water.
            let mu = column.sun_cosine;
            let m = 1.0 / mu.max(MIN_SUN_COSINE);
            let ozone = fms_math::exp(-m * params.ozone_absorption);
            let beam = |j: usize| {
                if b == VISIBLE {
                    if j == 0 { ozone } else { 1.0 }
                } else {
                    transmit(j, m, 0)
                }
            };
            shortwave_band_beam(
                sky,
                params.albedo[b],
                column.direct_albedo[b],
                mu,
                share * s,
                |j| (beam(j), transmit(j, DIFFUSIVITY, 1)),
            )
        } else {
            let (surface, escaped) = shortwave_band(sky, params.albedo[b], share * s, |j| {
                (transmit(j, 1.0 / params.mu, 0), transmit(j, DIFFUSIVITY, 1))
            });
            (surface, escaped, 1.0)
        };
        if b == VISIBLE {
            sky.surface_visible = surface;
        }
        for (j, e) in sky.elements.iter().enumerate() {
            if let Element::Slab(i) = *e {
                sky.layers[sky.slabs[i].layer] += sky.absorbed[j];
            }
        }
        sky.surface_shortwave += surface;
        sky.escaped += escaped;
        // Diagnostics: what reached the surface, direct and diffuse.
        let bottom = sky.elements.len();
        sky.surface_incident += sky.down[bottom] + sky.direct[bottom];
        sky.surface_light[b] = [sky.down[bottom], sky.direct[bottom], unscattered];
    }
    sky.shortwave_layers = sky.layers;
}

/// The adding method for one band of sunlight `s` (W m⁻²) through `sky`'s
/// elements: sheets reflect and transmit without absorbing; `slab(j)` gives
/// slab `j`'s direct and diffuse transmissivities; reflections between
/// everything are summed exactly. Each element's absorption goes into
/// `sky.absorbed` (zero for sheets); returns what the surface absorbs and
/// what escapes to space.
fn shortwave_band(
    sky: &mut Sky,
    albedo: f64,
    s: f64,
    slab: impl Fn(usize) -> (f64, f64),
) -> (f64, f64) {
    // Per element: reflectance (diffuse, and of the beam, the same here)
    // and direct and diffuse transmissivities.
    for (o, e) in sky.optics.iter_mut().zip(sky.elements.iter()) {
        *o = match *e {
            Element::Slab(j) => {
                let (direct, diffuse) = slab(j);
                (0.0, 0.0, direct, diffuse)
            }
            Element::Sheet(c) => {
                let r = sky.sheets[c].reflectance;
                (r, r, 1.0 - r, 1.0 - r)
            }
        };
    }
    adding(sky, albedo, albedo, s, false)
}

/// [`shortwave_band`] for a sun at cosine `mu`
/// ([`RadiationParams::sun_angle`]). Going down, the beam carries `f`, its
/// share not yet scattered (1 at the top). A slab doesn't scatter: it
/// passes `f` of the beam along the beam's slant path and the rest along
/// the diffuse one (`slab(j)`: its transmissivities along the two). A sheet
/// covering `c` of the column with cloud of diffuse albedo `a`
/// ([`Cloud::cover_and_albedo`]; the Rayleigh sheet overcast, of
/// [`RadiationParams::rayleigh`] and symmetric scattering) reflects
/// `f · c R(a, μ) + (1 − f) · c a` of the beam ([`beam_optics`]) and leaves
/// `f (1 − c + c u(a, μ))` of what it passes unscattered. The surface
/// reflects `f · direct_albedo + (1 − f) · albedo` of the beam. Diffuse
/// light is reflected and transmitted as in [`shortwave_band`]. Returns what
/// the surface absorbs, what escapes, and `f` at the surface.
fn shortwave_band_beam(
    sky: &mut Sky,
    albedo: f64,
    direct_albedo: f64,
    mu: f64,
    s: f64,
    slab: impl Fn(usize) -> (f64, f64),
) -> (f64, f64, f64) {
    let rayleigh = sky.sheets.len() - 1;
    let mut f = 1.0;
    for (o, e) in sky.optics.iter_mut().zip(sky.elements.iter()) {
        *o = match *e {
            Element::Slab(j) => {
                let (beam, diffuse) = slab(j);
                let through = f * beam + (1.0 - f) * diffuse;
                // Each part of the beam is absorbed along its own path, so
                // the unscattered share changes across the slab; the
                // column's absorption then does not depend on how it is
                // cut into slabs.
                if through > 0.0 {
                    f = f * beam / through;
                }
                (0.0, 0.0, through, diffuse)
            }
            Element::Sheet(c) => {
                let sheet = &sky.sheets[c];
                let r = sheet.reflectance;
                let (cover, a) = sheet.cover_and_albedo();
                let g = if c == rayleigh {
                    0.0
                } else {
                    CLOUD_SCALED_ASYMMETRY
                };
                let (big_r, u) = beam_optics(a, mu, g);
                let r_beam = f * (cover * big_r) + (1.0 - f) * r;
                let denom = f * (1.0 - cover * big_r) + (1.0 - f) * (1.0 - r);
                f = if denom == 0.0 {
                    0.0
                } else {
                    f * (1.0 - cover + cover * u) / denom
                };
                (r, r_beam, 1.0 - r_beam, 1.0 - r)
            }
        };
    }
    let beam_albedo = f * direct_albedo + (1.0 - f) * albedo;
    let (surface, escaped) = adding(sky, albedo, beam_albedo, s, true);
    (surface, escaped, f)
}

/// The adding method through `sky`'s elements with their optics set
/// (`sky.optics`: diffuse reflectance, reflectance of the beam, and the
/// beam's and diffuse light's transmissivities), over a surface of diffuse
/// albedo `albedo` and albedo `beam_albedo` for the beam. With `beam` the
/// surface absorbs the two separately; otherwise (the two albedos equal) as
/// one.
fn adding(sky: &mut Sky, albedo: f64, beam_albedo: f64, s: f64, beam: bool) -> (f64, f64) {
    let n = sky.elements.len();
    let optics = &sky.optics[..n];
    // Direct beam down; diffuse reflectance R̃ of everything below each
    // interface, and the diffuse light U leaving each interface upward that
    // the direct beam generates below it.
    let direct = &mut sky.direct;
    direct[0] = s;
    for (j, &(_, _, t_dir, _)) in optics.iter().enumerate() {
        direct[j + 1] = direct[j] * t_dir;
    }
    let (reflect, rising) = (&mut sky.reflect, &mut sky.rising);
    reflect[n] = albedo;
    rising[n] = beam_albedo * direct[n];
    for j in (0..n).rev() {
        let (r, r_dir, _, t) = optics[j];
        let denom = 1.0 - r * reflect[j + 1];
        reflect[j] = r + t * t * reflect[j + 1] / denom;
        rising[j] = t * rising[j + 1] / denom + r_dir * direct[j];
    }
    let down = &mut sky.down;
    down[0] = 0.0;
    for j in 0..n {
        let (r, _, _, t) = optics[j];
        down[j + 1] = (t * down[j] + r * rising[j + 1]) / (1.0 - r * reflect[j + 1]);
    }
    let up = |j: usize| reflect[j] * down[j] + rising[j];
    for (j, absorbed) in sky.absorbed[..n].iter_mut().enumerate() {
        let (r, _, _, t) = optics[j];
        *absorbed = if r > 0.0 {
            0.0
        } else {
            (direct[j] - direct[j + 1]) + (1.0 - t) * (down[j] + up(j + 1))
        };
    }
    let surface = if beam {
        (1.0 - albedo) * down[n] + (1.0 - beam_albedo) * direct[n]
    } else {
        (1.0 - albedo) * (down[n] + direct[n])
    };
    (surface, up(0))
}

/// The Planck emission of `sky`'s cloud sheets in each interval (the
/// Rayleigh sheet's is shared; empty sheets aren't elements).
fn sky_planck(shared: &Shared, sky: &mut Sky) {
    let rayleigh = sky.sheets.len() - 1;
    for (c, sheet) in sky.sheets.iter().enumerate() {
        if c != rayleigh && !sheet.is_empty() {
            shared
                .spectrum
                .planck(sky.sheet_temperature[c], &mut sky.sheet_planck[c]);
        }
    }
}

/// One part (`share` of the band, absorption coefficient `scale`) of
/// longwave interval `index` (of absorber `kind`) through `sky`, top to
/// bottom and back. Slabs with a twin take their transmissivities from
/// `reference` (the reference sky's, in this part).
#[allow(clippy::too_many_arguments)]
fn sky_longwave(
    params: &RadiationParams,
    levels: &Levels,
    shared: &Shared,
    index: usize,
    kind: Kind,
    share: f64,
    scale: f64,
    reference: Option<&[f64; MAX_SLABS]>,
    sky: &mut Sky,
) {
    let n_layers = levels.count();
    let ds = levels.dsigma();
    let edges = &shared.edges[index];
    let Sky {
        sheets,
        sheet_layer,
        sheet_planck,
        slabs,
        elements,
        twin,
        tau,
        clear,
        layer_tau,
        above,
        emit,
        rise,
        fall,
        layers,
        outgoing,
        surface_down,
        surface_up,
        ..
    } = sky;
    layer_tau[..n_layers].fill(0.0);
    for (t, slab) in tau.iter_mut().zip(slabs.iter()) {
        *t = match kind {
            Kind::Co2 => params.co2_opacity * (slab.bottom - slab.top),
            Kind::Window => params.continuum_opacity * slab.continuum,
            Kind::Water => scale * params.water_opacity * slab.weighted,
            Kind::WaterEdge => scale * params.water_edge * params.water_opacity * slab.weighted,
            Kind::WaterRotation => {
                scale * params.water_rotation * params.water_opacity * slab.weighted
            }
        };
        layer_tau[slab.layer] += *t;
    }
    for (i, (c, t)) in clear.iter_mut().zip(&tau[..slabs.len()]).enumerate() {
        *c = match (twin[i], reference) {
            (Some(j), Some(r)) => r[j],
            _ => fms_math::exp(-t),
        };
    }
    // Emission of each element up (from its top) and down (from its
    // bottom). A slab's source is linear in optical depth across its layer,
    // so its edges' values are interpolated in τ.
    above[..n_layers].fill(0.0);
    for (j, e) in elements.iter().enumerate() {
        emit[j] = match *e {
            Element::Slab(i) => {
                let slab = &slabs[i];
                let k = slab.layer;
                let (b_top, b_bottom) = (edges[k], edges[k + 1]);
                // Position of the slab's edges within its layer, in optical
                // depth (or σ, if the layer is transparent).
                let (x0, x1) = if layer_tau[k] > 1e-12 {
                    (above[k] / layer_tau[k], (above[k] + tau[i]) / layer_tau[k])
                } else {
                    let top = levels.bounds(k).0;
                    ((slab.top - top) / ds[k], (slab.bottom - top) / ds[k])
                };
                above[k] += tau[i];
                let (top, bottom) = (
                    b_top + (b_bottom - b_top) * x0,
                    b_top + (b_bottom - b_top) * x1,
                );
                let t = clear[i];
                let slope = linear_source_term(tau[i], t) * (bottom - top);
                (
                    share * ((1.0 - t) * top + slope),
                    share * ((1.0 - t) * bottom - slope),
                )
            }
            Element::Sheet(c) => {
                let planck = if c == sheets.len() - 1 {
                    shared.rayleigh[index]
                } else {
                    sheet_planck[c][index]
                };
                let e = sheets[c].emissivity * share * planck;
                (e, e)
            }
        };
    }
    let transmit = |j: usize| match elements[j] {
        Element::Slab(i) => clear[i],
        Element::Sheet(c) => 1.0 - sheets[c].emissivity,
    };
    // Upward: surface → … → space; downward: space → … → surface.
    let n = elements.len();
    let u_surface = share * shared.surface[index];
    rise[n] = u_surface;
    for j in (0..n).rev() {
        rise[j] = rise[j + 1] * transmit(j) + emit[j].0;
    }
    fall[0] = 0.0;
    for j in 0..n {
        fall[j + 1] = fall[j] * transmit(j) + emit[j].1;
    }
    for (j, e) in elements.iter().enumerate() {
        let k = match *e {
            Element::Slab(i) => slabs[i].layer,
            Element::Sheet(c) => sheet_layer[c],
        };
        layers[k] += (1.0 - transmit(j)) * (rise[j + 1] + fall[j]) - emit[j].0 - emit[j].1;
    }
    *outgoing += rise[0];
    *surface_down += fall[n];
    *surface_up += u_surface;
}

/// `sky`'s fluxes into `out`.
fn sky_fluxes(n: usize, column: &Column, shared: &Shared, sky: &Sky, out: &mut Fluxes) {
    let s = column.insolation.max(0.0);
    out.absorbed = s - sky.escaped;
    out.outgoing = sky.outgoing;
    out.layers.clear();
    out.layers.extend_from_slice(&sky.layers[..n]);
    out.surface_shortwave = sky.surface_shortwave;
    out.surface_visible = sky.surface_visible;
    out.surface_down = sky.surface_down;
    out.surface_up = sky.surface_up;
    out.water.clear();
    out.water.extend_from_slice(&sky.water[..n]);
    out.co2_width = shared.width;
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each band's fraction from [`PlanckTable`] against the formula's,
    /// from 150 to 350 K, for the fixed breakpoints and CO₂ bands of 0 to
    /// 400 cm⁻¹; and the tail itself over the table and beyond.
    #[test]
    fn the_planck_table_matches_the_formula() {
        let table = PlanckTable::get();
        let total = planck_tail(0.0);
        let mut worst_tail = 0.0f64;
        for i in 0..=400_000 {
            let x = 40.0 * f64::from(i) / 400_000.0;
            worst_tail = worst_tail.max((table.tail(x) - planck_tail(x)).abs() / total);
        }
        let mut worst = 0.0f64;
        for w in 0..=40 {
            let spectrum = spectrum(10.0 * f64::from(w));
            for i in 0..=2000 {
                let t = 150.0 + 0.1 * f64::from(i);
                let tail = |nu: f64, tabled: bool| {
                    if tabled {
                        table.tail_at(nu, t)
                    } else {
                        planck_tail_at(nu, t)
                    }
                };
                for &(a, b) in spectrum.bounds.iter() {
                    let (a, b) = (spectrum.cuts[a], spectrum.cuts[b]);
                    let fraction =
                        |tabled: bool| ((tail(a, tabled) - tail(b, tabled)) / total).max(0.0);
                    worst = worst.max((fraction(true) - fraction(false)).abs());
                }
            }
        }
        eprintln!(
            "Planck table: largest error in a band's fraction {worst:e}, in the tail {worst_tail:e} \
             of the total"
        );
        assert!(
            worst < 1e-8 && worst_tail < 1e-7,
            "{worst:e} {worst_tail:e}"
        );
    }

    #[test]
    fn the_saturation_table_matches_the_formula() {
        let table = SaturationTable::get();
        let mut worst = 0.0f64;
        for i in 0..=250_000 {
            let t = 140.0 + 220.0 * f64::from(i) / 250_000.0;
            let exact = saturation_pressure(t);
            worst = worst.max(((table.pressure(t) - exact) / exact).abs());
        }
        eprintln!("saturation table: largest relative error {worst:e}");
        assert!(worst < 1e-8, "{worst:e}");
        assert_eq!(table.pressure(273.15), saturation_pressure(273.15));
    }

    const THETA: [f64; 2] = [330.0, 290.0];
    const DECK: [Cloud; 2] = [
        Cloud {
            sigma: 0.5,
            reflectance: 0.33,
            emissivity: 0.0,
            anvil_temperature: 0.0,
            albedo: 0.0,
        },
        Cloud::NONE,
    ];

    fn two() -> &'static Levels {
        static L: std::sync::OnceLock<Levels> = std::sync::OnceLock::new();
        L.get_or_init(|| Levels::two(0.5))
    }

    fn earthlike() -> Column<'static> {
        Column {
            ps: 1.0e5,
            surface_temperature: 288.0,
            theta: &THETA,
            levels: two(),
            gravity: 9.81,
            insolation: 340.0,
            co2: 400.0,
            humidity: Humidity::Fixed,
            clouds: &DECK,
            sun_cosine: RadiationParams::default().mu,
            direct_albedo: RadiationParams::default().albedo,
        }
    }

    #[test]
    fn planck_fractions_are_exact() {
        // The whole spectrum, and the classic Wien-peak split: half of the
        // emission lies above x = hcν/kT ≈ 3.503.
        assert!((planck_fraction(0.0, f64::INFINITY, 288.0) - 1.0).abs() < 1e-14);
        let half = 3.503_018 * 288.0 / C2;
        assert!((planck_fraction(half, f64::INFINITY, 288.0) - 0.5).abs() < 1e-5);
        // Both series agree where they meet.
        let (a, b) = (planck_tail(1.0 - 1e-12), planck_tail(1.0));
        assert!((a - b).abs() < 1e-12, "{a} vs {b}");
        // Fractions over a partition sum to 1.
        let sum: f64 = intervals(160.0)
            .iter()
            .map(|&(a, b, _)| planck_fraction(a, b, 250.0))
            .sum();
        assert!((sum - 1.0).abs() < 1e-13);
    }

    #[test]
    fn spectral_intervals_follow_the_band() {
        let kinds = |w| intervals(w).iter().map(|i| i.2).collect::<Vec<_>>();
        use Kind::*;
        assert_eq!(kinds(0.0), [Water, WaterEdge, Window, WaterEdge, Water]);
        assert_eq!(
            kinds(160.0),
            [Water, WaterEdge, Co2, WaterEdge, Window, WaterEdge, Water]
        );
        // A band wide enough to eat into the window.
        let wide = intervals(400.0);
        assert!(wide.iter().any(|i| i.2 == Kind::Co2 && i.1 > WINDOW.0));
    }

    #[test]
    fn the_budget_closes() {
        let params = RadiationParams::default();
        let f = column_fluxes(&params, Gas::EARTH_AIR, &earthlike());
        let net = f.absorbed - f.outgoing;
        let heating = f.layers[0] + f.layers[1] + f.surface();
        assert!((net - heating).abs() < 1e-10, "{net} vs {heating}");
    }

    /// The two-layer column of fixed relative humidity under `params`, and
    /// the same atmosphere (each layer at the two-layer profile's
    /// temperature there) cut into four layers and into six.
    fn resampled(params: &RadiationParams) -> (Fluxes, [Fluxes; 2]) {
        let gas = Gas::EARTH_AIR;
        let base = earthlike();
        let reference = column_fluxes(params, gas, &base);
        let t2: Vec<f64> = two()
            .layer_exner(gas, base.ps)
            .iter()
            .zip(THETA)
            .map(|(e, th)| e * th)
            .collect();
        let profile = Profile::new(params, gas, two(), base.ps, base.gravity, &t2);
        let cut = |levels: Levels| {
            // Layer means of the two-layer profile (an isothermal cap above
            // the upper layer's mean level).
            let p_mean = two().mean_pressures(gas, base.ps);
            let exner = levels.layer_exner(gas, base.ps);
            let theta: Vec<f64> = (0..levels.count())
                .map(|k| {
                    let (a, b) = levels.bounds(k);
                    let t: f64 = GAUSS
                        .iter()
                        .map(|&(x, w)| {
                            let s = 0.5 * (a + b) + 0.5 * (b - a) * x;
                            let t = if s * base.ps < p_mean[0] {
                                t2[0]
                            } else {
                                profile.at(s)
                            };
                            0.5 * w * t
                        })
                        .sum();
                    t / exner[k]
                })
                .collect();
            let column = Column {
                theta: &theta,
                levels: &levels,
                ..base
            };
            let f = column_fluxes(params, gas, &column);
            let heating: f64 = f.layers.iter().sum::<f64>() + f.surface();
            assert!((f.absorbed - f.outgoing - heating).abs() < 1e-10);
            f
        };
        (
            reference,
            [
                cut(Levels::new(&[0.2, 0.5, 0.8])),
                cut(Levels::new(&[0.1, 0.3, 0.5, 0.7, 0.85])),
            ],
        )
    }

    #[test]
    fn more_layers_resolve_the_same_column() {
        // The same atmosphere cut into more layers: the budget closes, the
        // water is the same, and the longwave and shortwave agree to within
        // the resampled profile. With the constants from before the switch
        // of 2026-11-24, the ones the two-layer single column keeps, measured
        // against two layers: OLR +2.3 and +4.9 W/m², surface longwave +4.0
        // and +4.5, water +0.5% and +0.3%, surface sunlight −0.03 and −0.01
        // (the atmosphere's +0.6 and +0.4, mostly the resampled water; O-27).
        let (reference, cuts) = resampled(&pre_switch_radiation());
        for f in &cuts {
            assert!((f.total_water() / reference.total_water() - 1.0).abs() < 0.01);
            assert!((f.outgoing - reference.outgoing).abs() < 6.0, "{f:?}");
            assert!(
                (f.surface_down - reference.surface_down).abs() < 6.0,
                "{f:?}"
            );
            assert!(
                (f.surface_shortwave - reference.surface_shortwave).abs() < 0.2,
                "{f:?}"
            );
            assert!((f.absorbed - reference.absorbed).abs() < 1.5, "{f:?}");
        }
        // At the defaults two layers are further off (OLR +8.3 and +11.1
        // W/m², surface longwave +5.7 and +6.5), which is why the two-layer
        // column keeps its own constants; four and six layers, the counts
        // the climate model runs on, still agree with each other.
        let (_, [four, six]) = resampled(&RadiationParams::default());
        assert!(
            (four.outgoing - six.outgoing).abs() < 6.0,
            "{four:?} {six:?}"
        );
        assert!(
            (four.surface_down - six.surface_down).abs() < 6.0,
            "{four:?} {six:?}"
        );
    }

    #[test]
    fn an_isothermal_column_radiates_as_a_black_body() {
        // Everything at one temperature, no sunlight: the planet radiates as
        // a black body, and that is exactly what the column loses (the top
        // cools to space).
        let gas = Gas::EARTH_AIR;
        let t = 260.0;
        let mut c = earthlike();
        c.insolation = 0.0;
        c.surface_temperature = t;
        let exner = two().layer_exner(gas, c.ps);
        let theta = [t / exner[0], t / exner[1]];
        c.theta = &theta;
        // No lapse rate within the layers either.
        let params = RadiationParams {
            lapse_rate: 0.0,
            ..RadiationParams::default()
        };
        let f = column_fluxes(&params, gas, &c);
        let scale = STEFAN_BOLTZMANN * t.powi(4);
        assert!((f.outgoing - scale).abs() < 1e-9 * scale);
        let net = f.layers[0] + f.layers[1] + f.surface();
        assert!((net + f.outgoing).abs() < 1e-9 * scale);
        // The surface, under an atmosphere at its own temperature, only
        // loses what escapes through both layers.
        assert!(f.surface() < 0.0 && f.surface() > -0.5 * scale);
    }

    #[test]
    fn more_co2_traps_more_heat() {
        let params = RadiationParams::default();
        let olr = |co2| {
            let mut c = earthlike();
            c.co2 = co2;
            column_fluxes(&params, Gas::EARTH_AIR, &c).outgoing
        };
        let values: Vec<f64> = [0.0, 1.0, 100.0, 400.0, 800.0, 1e4, 1e5].map(olr).to_vec();
        assert!(values.windows(2).all(|w| w[1] <= w[0]), "{values:?}");
        // Logarithmic while the band is thick and clear of the window:
        // nearly equal steps per doubling.
        let (a, b, c) = (olr(200.0), olr(400.0), olr(800.0));
        assert!(((a - b) / (b - c) - 1.0).abs() < 0.1, "{a} {b} {c}");
    }

    #[test]
    fn each_band_of_sunlight_reflects_off_its_own_albedo() {
        let params = RadiationParams {
            ozone_absorption: 0.0,
            rayleigh: 0.0,
            albedo: [0.5, 0.1],
            ..RadiationParams::default()
        };
        let column = Column {
            clouds: &[Cloud::NONE; 2],
            ..earthlike()
        };
        let base = column_fluxes(&params, Gas::EARTH_AIR, &column);
        let expected = (1.0 - 0.5) * (1.0 - params.near_infrared) * column.insolation;
        assert!((base.surface_visible - expected).abs() < 1e-9);
        let bright = RadiationParams {
            albedo: [0.5, 0.6],
            ..params
        };
        let more = column_fluxes(&bright, Gas::EARTH_AIR, &column);
        assert_eq!(more.surface_visible, base.surface_visible);
        assert!(more.surface_shortwave < base.surface_shortwave - 1.0);
        assert!(more.absorbed < base.absorbed - 1.0);
    }

    #[test]
    fn an_invisible_sheet_changes_nothing() {
        // Cutting the layers at extra levels changes only the quadrature of
        // the water profile: the slabs' sources are linear in optical depth
        // across each layer either way.
        let params = RadiationParams::default();
        let mut c = earthlike();
        c.humidity = Humidity::Layers(&[3e-4, 6e-3]);
        c.clouds = &[Cloud::NONE; 2];
        let plain = column_fluxes(&params, Gas::EARTH_AIR, &c);
        let faint = |sigma| Cloud {
            sigma,
            reflectance: 1e-300,
            emissivity: 1e-300,
            anvil_temperature: 0.0,
            albedo: 0.0,
        };
        let sheets = [faint(0.25), faint(0.8)];
        c.clouds = &sheets;
        let cut = column_fluxes(&params, Gas::EARTH_AIR, &c);
        for (a, b) in [
            (plain.outgoing, cut.outgoing),
            (plain.absorbed, cut.absorbed),
            (plain.surface_down, cut.surface_down),
            (plain.layers[0], cut.layers[0]),
            (plain.layers[1], cut.layers[1]),
            (plain.water[1], cut.water[1]),
        ] {
            assert!((a - b).abs() < 0.05 + 1e-3 * a.abs(), "{a} vs {b}");
        }
        // The layer holds exactly the water it was given.
        assert!((cut.water[1] - 6e-3 * 0.5 * c.ps / c.gravity).abs() < 1e-9);
    }

    #[test]
    fn clouds_reflect_trap_and_keep_the_budget() {
        let params = RadiationParams::default();
        let mut c = earthlike();
        c.humidity = Humidity::Layers(&[3e-4, 6e-3]);
        c.clouds = &[Cloud::NONE; 2];
        let clear = column_fluxes(&params, Gas::EARTH_AIR, &c);
        let sheets = [
            Cloud {
                sigma: 0.25,
                reflectance: 0.2,
                emissivity: 0.6,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
            Cloud {
                sigma: 0.8,
                reflectance: 0.3,
                emissivity: 0.7,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
        ];
        c.clouds = &sheets;
        let cloudy = column_fluxes(&params, Gas::EARTH_AIR, &c);
        assert!(cloudy.absorbed < clear.absorbed - 50.0);
        assert!(cloudy.outgoing < clear.outgoing - 10.0);
        // Low cloud radiates down onto the surface.
        assert!(cloudy.surface_down > clear.surface_down);
        let net = cloudy.absorbed - cloudy.outgoing;
        let heating = cloudy.layers[0] + cloudy.layers[1] + cloudy.surface();
        assert!((net - heating).abs() < 1e-10, "{net} vs {heating}");
    }

    /// The diagnostic split's fluxes are the model's clear sky bit for bit
    /// (four layers, two cloud sheets as the model has), and its parts add
    /// up to the outgoing and downward longwave.
    #[test]
    fn the_split_is_the_models_clear_sky() {
        let params = RadiationParams::default();
        let levels = Levels::new(&[0.25, 0.5, 0.85]);
        let theta = [340.0, 300.0, 290.0, 287.0];
        let q = [3e-5, 5e-4, 3e-3, 8e-3];
        let sheets = [
            Cloud {
                sigma: 0.3,
                reflectance: 0.2,
                emissivity: 0.6,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
            Cloud {
                sigma: 0.85,
                reflectance: 0.3,
                emissivity: 0.7,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
        ];
        let column = Column {
            ps: 98_000.0,
            surface_temperature: 289.0,
            theta: &theta,
            levels: &levels,
            gravity: 9.81,
            insolation: 340.0,
            co2: 420.0,
            humidity: Humidity::Layers(&q),
            clouds: &sheets,
            sun_cosine: RadiationParams::default().mu,
            direct_albedo: RadiationParams::default().albedo,
        };
        let mut scratch = RadiationScratch::new();
        let (mut all, mut clear) = (Fluxes::default(), Fluxes::default());
        sky_fluxes_into(
            &params,
            Gas::EARTH_AIR,
            &column,
            &mut scratch,
            &mut all,
            &mut clear,
        );
        let (fluxes, split) = clear_sky_split(&params, Gas::EARTH_AIR, &column);
        assert_eq!(fluxes, clear);
        let close = |a: f64, b: f64| (a - b).abs() < 1e-9 * b.abs();
        assert!(close(split.intervals.iter().sum(), clear.outgoing));
        assert!(close(split.surface_down.iter().sum(), clear.surface_down));
        let sources: f64 = split.layers.iter().sum::<f64>() + split.surface;
        assert!(
            close(sources, clear.outgoing),
            "{sources} vs {}",
            clear.outgoing
        );
        assert_eq!(split.edges.len(), 5);
        assert_eq!(
            split.edges[0],
            theta[0] * levels.layer_exner(Gas::EARTH_AIR, column.ps)[0]
        );
        // The CO₂ band emits from high up, the window mostly from the surface.
        assert!(split.surface > 0.3 * split.intervals[1]);
    }

    /// A spread of 10 and equal weights give the literals bit for bit.
    #[test]
    fn a_spread_of_ten_with_equal_weights_is_a_decade_exactly() {
        let p = RadiationParams {
            water_spread: 10.0,
            water_weights: [0.25; 4],
            ..RadiationParams::default()
        };
        for (a, b) in water_terms(p.water_spread, p.water_weights)
            .iter()
            .zip(&WATER_TERMS)
        {
            assert_eq!(a.0.to_bits(), b.0.to_bits());
            assert_eq!(a.1.to_bits(), b.1.to_bits());
        }
        // A narrower spread keeps the strongest term.
        let equal = [0.25; 4];
        assert_eq!(water_terms(4.0, equal)[0].1, 10.0);
        assert_eq!(water_terms(4.0, equal)[3].1, 10.0 / 64.0);
        // The weights are the shares, in order, and leave the coefficients.
        let weights = [0.1, 0.2, 0.3, 0.4];
        for (j, (a, b)) in water_terms(10.0, weights)
            .iter()
            .zip(&WATER_TERMS)
            .enumerate()
        {
            assert_eq!(a.0, weights[j]);
            assert_eq!(a.1.to_bits(), b.1.to_bits());
        }
        assert!(p.check().is_ok());
    }

    /// Weights that are negative or don't sum to 1 are refused, not
    /// renormalised.
    #[test]
    fn the_water_weights_are_checked() {
        let with = |w: [f64; 4]| RadiationParams {
            water_weights: w,
            ..RadiationParams::default()
        };
        assert!(with([0.1, 0.2, 0.3, 0.4]).check().is_ok());
        assert!(with([1.0, 0.0, 0.0, 0.0]).check().is_ok());
        assert!(with([0.25, 0.25, 0.25, 0.25 + 5e-10]).check().is_ok());
        let e = with([0.1, 0.2, 0.3, 0.5]).check().unwrap_err();
        assert!(e.contains("water_weights") && e.contains("sum to 1"), "{e}");
        assert!(with([0.25, 0.25, 0.25, 0.25 + 2e-9]).check().is_err());
        let e = with([0.5, 0.5, 0.1, -0.1]).check().unwrap_err();
        assert!(e.contains("at least 0"), "{e}");
        assert!(with([0.5, 0.5, f64::INFINITY, 0.0]).check().is_err());
    }

    /// More of the water bands in their strongest part makes a moist
    /// column more opaque, so it radiates less to space; more in the weakest,
    /// more.
    #[test]
    fn weight_on_the_strongest_part_lowers_the_outgoing_longwave() {
        let levels = Levels::new(&[0.25, 0.5, 0.85]);
        let theta = [340.0, 300.0, 290.0, 287.0];
        let q = [3e-5, 5e-4, 3e-3, 8e-3];
        let column = Column {
            ps: 98_000.0,
            surface_temperature: 289.0,
            theta: &theta,
            levels: &levels,
            gravity: 9.81,
            insolation: 0.0,
            co2: 420.0,
            humidity: Humidity::Layers(&q),
            clouds: &[],
            sun_cosine: RadiationParams::default().mu,
            direct_albedo: RadiationParams::default().albedo,
        };
        let olr = |w: [f64; 4]| {
            let params = RadiationParams {
                water_weights: w,
                ..RadiationParams::default()
            };
            clear_sky_split(&params, Gas::EARTH_AIR, &column).0.outgoing
        };
        let equal = olr([0.25; 4]);
        let strong = olr([0.4, 0.3, 0.2, 0.1]);
        let weak = olr([0.1, 0.2, 0.3, 0.4]);
        assert!(strong < equal && equal < weak, "{strong} {equal} {weak}");
    }

    /// Six layers and a column's temperatures on them, top first (K).
    fn six() -> (Levels, [f64; 6]) {
        (
            Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]),
            [225.7, 245.2, 258.0, 268.0, 276.0, 283.0],
        )
    }

    fn capped() -> RadiationParams {
        RadiationParams {
            capped_top_profile: true,
            ..RadiationParams::default()
        }
    }

    /// The defaults with the top profile not capped (the default before
    /// 2026-11-24), the "off" of the tests of the cap.
    fn uncapped() -> RadiationParams {
        RadiationParams {
            capped_top_profile: false,
            ..RadiationParams::default()
        }
    }

    /// The radiation's constants from before the switch of the defaults on
    /// 2026-11-24 (M2.16.5): the ones the two-layer single column keeps
    /// (`keep_single_column_constants` in `column_physics`).
    fn pre_switch_radiation() -> RadiationParams {
        RadiationParams {
            co2_width: 160.0,
            co2_wing: 30.0,
            water_opacity: 60.0,
            water_edge: 0.02,
            water_spread: 10.0,
            water_weights: [0.25; 4],
            continuum_opacity: 0.03,
            ozone_absorption: 0.046,
            water_absorption: 0.062,
            capped_top_profile: false,
            shortwave_pressure_path: false,
            rayleigh: 0.06,
            ..RadiationParams::default()
        }
    }

    /// The level whose Exner function is layer `k`'s mean, as the profile
    /// computes it.
    fn mean_sigma(levels: &Levels, gas: Gas, k: usize) -> f64 {
        let e = levels.layer_exner(gas, REFERENCE_PRESSURE)[k];
        fms_math::pow(e, 1.0 / gas.kappa())
    }

    /// σ of layer `k`'s Gauss node `g`.
    fn node(levels: &Levels, k: usize, g: usize) -> f64 {
        let (a, b) = levels.bounds(k);
        0.5 * (a + b) + 0.5 * (b - a) * GAUSS[g].0
    }

    /// On by default; off, the top layer follows the lapse rate through its
    /// own mean, bit for bit.
    #[test]
    fn the_top_profile_is_capped_by_default_and_off_follows_its_own_mean() {
        assert!(RadiationParams::default().capped_top_profile);
        let params = uncapped();
        assert!(!params.capped_top_profile);
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let (ps, g0) = (1.0e5, 9.81);
        let profile = Profile::new(&params, gas, &levels, ps, g0, &t);
        let beta = gas.gas_constant * params.lapse_rate / g0;
        let own = |s: f64| t[0] * fms_math::pow(s / mean_sigma(&levels, gas, 0), beta);
        for g in 0..4 {
            let s = node(&levels, 0, g);
            assert_eq!(profile.in_layer(0, s), own(s));
            assert_eq!(profile.at(s), own(s));
            assert_eq!(profile.at_node(0, g), own(s));
        }
        assert_eq!(profile.at_interface(0, 0), own(0.25));
        assert_eq!(profile.at(0.25), own(0.25));
    }

    /// Capped, with the top layer colder than layer 1's profile at their
    /// interface: continuous there, never below `T₀`, and isothermal near
    /// the top; every other layer and every interface's lower side as
    /// without the cap.
    #[test]
    fn the_capped_top_profile_continues_the_layer_below() {
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let (ps, g0) = (1.0e5, 9.81);
        let params = capped();
        let on = Profile::new(&params, gas, &levels, ps, g0, &t);
        let off = Profile::new(&uncapped(), gas, &levels, ps, g0, &t);
        let beta = gas.gas_constant * params.lapse_rate / g0;
        let s1 = mean_sigma(&levels, gas, 1);
        let formula = |s: f64| (t[1] * fms_math::pow(s / s1, beta)).max(t[0]);
        assert!(t[0] < off.at_interface(0, 1), "the case is the cold top's");
        assert_eq!(on.at_interface(0, 0), on.at_interface(0, 1));
        assert_eq!(on.at_interface(0, 0), off.at_interface(0, 1));
        assert_eq!(on.at(0.25), on.at_interface(0, 0));
        for g in 0..4 {
            let s = node(&levels, 0, g);
            assert_eq!(on.at_node(0, g), formula(s));
            assert_eq!(on.in_layer(0, s), formula(s));
            assert_eq!(on.at(s), formula(s));
        }
        let mut isothermal = false;
        for i in 0..=1000 {
            let s = 0.25 * f64::from(i) / 1000.0;
            let at = on.in_layer(0, s);
            assert!(at >= t[0], "{s}: {at}");
            isothermal |= at == t[0];
        }
        assert!(isothermal, "the cap meets T₀ within the layer");
        // Nothing else changes.
        for k in 1..levels.count() {
            for g in 0..4 {
                assert_eq!(on.at_node(k, g), off.at_node(k, g));
                let s = node(&levels, k, g);
                assert_eq!(on.in_layer(k, s), off.in_layer(k, s));
                assert_eq!(on.at(s), off.at(s));
            }
        }
        for j in 0..levels.count() - 1 {
            assert_eq!(on.at_interface(j, 1), off.at_interface(j, 1));
            assert_eq!(on.interface(j), off.interface(j));
            if j > 0 {
                assert_eq!(on.at_interface(j, 0), off.at_interface(j, 0));
            }
        }
    }

    /// Capped, with the top layer at or above layer 1's profile at their
    /// interface: isothermal at `T₀` throughout.
    #[test]
    fn a_warm_capped_top_is_isothermal() {
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let (ps, g0) = (1.0e5, 9.81);
        let off = Profile::new(&uncapped(), gas, &levels, ps, g0, &t);
        let meets = off.at_interface(0, 1);
        for t0 in [meets, meets + 10.0] {
            let mut warm = t;
            warm[0] = t0;
            let on = Profile::new(&capped(), gas, &levels, ps, g0, &warm);
            for g in 0..4 {
                assert_eq!(on.at_node(0, g), t0);
                assert_eq!(on.in_layer(0, node(&levels, 0, g)), t0);
            }
            assert_eq!(on.at_interface(0, 0), t0);
            assert_eq!(on.at(0.25), t0);
        }
    }

    /// The transport across the top layer's base carries the profile of the
    /// layer it leaves at the interface (docs/climate/OBSERVATIONS.md
    /// O-73), against a longhand column: capped, a top layer colder than
    /// layer 1's continued profile gives layer 1's either way and a warmer
    /// one its own `T₀` to sinking air; uncapped, sinking air has the top
    /// layer's own profile at its base; and no flux, no face.
    #[test]
    fn the_top_interface_face_is_the_leaving_layers_profile() {
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let g0 = 9.81;
        for ps in [1.0e5, 7.5e4] {
            for lapse_rate in [6.5e-3, 4.0e-3, 0.0] {
                let beta = gas.gas_constant * lapse_rate / g0;
                let at =
                    |k: usize, t: f64| t * fms_math::pow(0.25 / mean_sigma(&levels, gas, k), beta);
                let close = |a: f64, b: f64| (a - b).abs() <= 1e-13 * b;
                let uncapped = RadiationParams {
                    lapse_rate,
                    capped_top_profile: false,
                    ..RadiationParams::default()
                };
                let capped = RadiationParams {
                    capped_top_profile: true,
                    ..uncapped
                };
                let below = at(1, t[1]);
                assert!(t[0] < below, "the case is the cold top's");
                let warm = {
                    let mut warm = t;
                    warm[0] = below + 10.0;
                    warm
                };
                let face = |params: &RadiationParams, t: &[f64], w: f64| {
                    TopInterface::new(params, gas, &levels, g0).face_temperature(ps, t, w)
                };
                for w in [-0.3, 0.3] {
                    let rising = w < 0.0;
                    // Capped, cold top: layer 1's continued profile.
                    let f = face(&capped, &t, w).unwrap();
                    assert!(close(f, below), "{ps} {lapse_rate} {w}: {f} {below}");
                    // Capped, warm top: rising air still layer 1's, sinking T₀.
                    let f = face(&capped, &warm, w).unwrap();
                    if rising {
                        assert!(close(f, below), "{f} {below}");
                    } else {
                        assert_eq!(f, warm[0]);
                    }
                    // Uncapped: sinking air the top layer's own profile.
                    let f = face(&uncapped, &t, w).unwrap();
                    let expected = if rising { below } else { at(0, t[0]) };
                    assert!(close(f, expected), "{f} {expected}");
                }
                for params in [&capped, &uncapped] {
                    assert_eq!(face(params, &t, 0.0), None);
                }
                if lapse_rate == 0.0 {
                    // Isothermal layers: each layer's own temperature.
                    assert_eq!(face(&uncapped, &t, -0.3), Some(t[1]));
                    assert_eq!(face(&uncapped, &t, 0.3), Some(t[0]));
                }
            }
        }
    }

    /// The heat across the top layer's base is
    /// `c_p Π_i W (T_face/Π_i − θ̂)/g`, zero without a flux, with the sign of
    /// `W (θ_face − θ̂)`: with the capped profile, on a column whose top
    /// layer holds the stratosphere, out of layer 1 where the air sinks (the
    /// centred value brings it too much heat) and into it where the air
    /// rises.
    #[test]
    fn the_top_interface_heat_is_the_face_values_difference_from_the_centred() {
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let n = levels.count();
        let g0 = 9.81;
        let ps = 9.8e4;
        let (mut exner, mut bottom) = ([0.0; 6], [0.0; 6]);
        levels.exner_into(gas, ps, &mut exner, &mut bottom);
        let theta: Vec<f64> = (0..n).map(|k| t[k] / exner[k]).collect();
        let temperature: Vec<f64> = (0..n).map(|k| theta[k] * exner[k]).collect();
        let centred = 0.5 * (theta[0] + theta[1]);
        for params in [capped(), uncapped()] {
            let interface = TopInterface::new(&params, gas, &levels, g0);
            assert_eq!(
                interface.heat(ps, (&theta, &exner[..n]), bottom[0], 0.0),
                0.0
            );
            for w in [-0.5, -0.01, 0.01, 0.5] {
                let face = interface.face_temperature(ps, &temperature, w).unwrap();
                let face_theta = face / bottom[0];
                let h = interface.heat(ps, (&theta, &exner[..n]), bottom[0], w);
                let longhand = gas.heat_capacity * bottom[0] * w * (face_theta - centred) / g0;
                assert!(
                    (h - longhand).abs() <= 1e-13 * longhand.abs(),
                    "{h} {longhand}"
                );
                assert_eq!(h.signum(), (w * (face_theta - centred)).signum());
                if params.capped_top_profile {
                    // Layer 1's profile at the interface, below the centred
                    // value either way.
                    assert!(face_theta < centred);
                    assert_eq!(h.signum(), -w.signum());
                }
            }
        }
    }

    /// With one layer the cap changes nothing.
    #[test]
    fn one_layer_is_not_capped() {
        let gas = Gas::EARTH_AIR;
        let levels = Levels::new(&[]);
        let t = [255.0];
        let (ps, g0) = (1.0e5, 9.81);
        let on = Profile::new(&capped(), gas, &levels, ps, g0, &t);
        let off = Profile::new(&uncapped(), gas, &levels, ps, g0, &t);
        for g in 0..4 {
            assert_eq!(on.at_node(0, g), off.at_node(0, g));
            let s = node(&levels, 0, g);
            assert_eq!(on.in_layer(0, s), off.in_layer(0, s));
        }
        assert_eq!(
            layer_saturation(&capped(), gas, &levels, ps, g0, &t),
            layer_saturation(&uncapped(), gas, &levels, ps, g0, &t)
        );
    }

    /// Capped, the budgets still close (the model's skies and the single
    /// column's, clear and cloudy, two to six layers), the top layer's
    /// water changes, and the longwave's edge temperatures don't.
    #[test]
    fn the_budget_closes_with_the_capped_top_profile() {
        let gas = Gas::EARTH_AIR;
        let (six_levels, six_t) = six();
        let six_exner = six_levels.layer_exner(gas, 1.0e5);
        let six_theta: Vec<f64> = six_t.iter().zip(&six_exner).map(|(t, e)| t / e).collect();
        let four = Levels::new(&[0.25, 0.5, 0.85]);
        let three = Levels::new(&[0.2, 0.5, 0.8]);
        let sheets = [
            Cloud {
                sigma: 0.2,
                reflectance: 0.2,
                emissivity: 0.6,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
            Cloud {
                sigma: 0.8,
                reflectance: 0.3,
                emissivity: 0.7,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
        ];
        let base = earthlike();
        let columns = [
            base,
            Column {
                humidity: Humidity::Layers(&[3e-4, 6e-3]),
                clouds: &sheets,
                ..base
            },
            Column {
                theta: &[340.0, 310.0, 295.0, 290.0],
                levels: &three,
                clouds: &sheets,
                ..base
            },
            Column {
                ps: 98_000.0,
                theta: &[340.0, 300.0, 290.0, 287.0],
                levels: &four,
                humidity: Humidity::Layers(&[3e-5, 5e-4, 3e-3, 8e-3]),
                clouds: &sheets,
                ..base
            },
            Column {
                theta: &six_theta,
                levels: &six_levels,
                humidity: Humidity::Layers(&[1e-5, 2e-4, 1e-3, 3e-3, 6e-3, 9e-3]),
                clouds: &sheets,
                ..base
            },
        ];
        let closes = |f: &Fluxes| {
            let net = f.absorbed - f.outgoing;
            let heating = f.layers.iter().sum::<f64>() + f.surface();
            assert!((net - heating).abs() < 1e-10, "{net} vs {heating}");
        };
        for column in &columns {
            let n = column.levels.count();
            let f = column_fluxes(&capped(), gas, column);
            closes(&f);
            let mut scratch = RadiationScratch::new();
            let (mut all, mut clear) = (Fluxes::default(), Fluxes::default());
            sky_fluxes_into(&capped(), gas, column, &mut scratch, &mut all, &mut clear);
            closes(&all);
            closes(&clear);
            assert_eq!(all, f);
            let (_, on) = clear_sky_split(&capped(), gas, column);
            let (_, off) = clear_sky_split(&uncapped(), gas, column);
            assert_eq!(on.edges, off.edges);
            let uncapped = column_fluxes(&uncapped(), gas, column);
            if let Humidity::Layers(q) = column.humidity {
                // Each layer holds exactly the water it was given.
                let ds = column.levels.dsigma();
                for k in 0..n {
                    let given = q[k] * ds[k] * column.ps / column.gravity;
                    assert!((f.water[k] - given).abs() < 1e-9, "{k}");
                }
            } else {
                assert_ne!(f.water[0], uncapped.water[0]);
            }
            assert_ne!(f.outgoing, uncapped.outgoing);
        }
    }

    /// Six layers' profile (temperatures top first) with or without the
    /// capped top profile.
    fn six_profile<'l>(levels: &'l Levels, t: &'l [f64], capped_top: bool) -> Profile<'l> {
        let params = if capped_top { capped() } else { uncapped() };
        Profile::new(&params, Gas::EARTH_AIR, levels, 1.0e5, 9.81, t)
    }

    /// The nominal level of the high sheet in the anvil tests.
    const NOMINAL: f64 = 0.3;

    /// Off by default (0), and then a cloudy column's fluxes are what they
    /// were before sheets had an anvil temperature, bit for bit (pinned, with
    /// the radiation's constants from before the switch of 2026-11-24).
    #[test]
    fn no_anvil_temperature_by_default_changes_nothing() {
        assert_eq!(crate::CloudParams::default().anvil_temperature, 0.0);
        assert_eq!(Cloud::NONE.anvil_temperature, 0.0);
        assert_eq!(Cloud::deck(0.5, 0.3).anvil_temperature, 0.0);
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let exner = levels.layer_exner(gas, 1.0e5);
        let theta: Vec<f64> = t.iter().zip(&exner).map(|(t, e)| t / e).collect();
        let sheets = [
            Cloud {
                sigma: NOMINAL,
                reflectance: 0.2,
                emissivity: 0.6,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
            Cloud {
                sigma: 0.8,
                reflectance: 0.3,
                emissivity: 0.7,
                anvil_temperature: 0.0,
                albedo: 0.0,
            },
        ];
        let column = Column {
            theta: &theta,
            levels: &levels,
            humidity: Humidity::Layers(&[1e-5, 2e-4, 1e-3, 3e-3, 6e-3, 9e-3]),
            clouds: &sheets,
            ..earthlike()
        };
        let pinned: [(bool, f64, [f64; 6]); 2] = [
            (
                false,
                207.26389339296236,
                [
                    -20.257729059176025,
                    -41.53806332874492,
                    -7.138733648370049,
                    -3.926675848751428,
                    -36.628230850470516,
                    -0.5227248843063871,
                ],
            ),
            (
                true,
                207.58827333754854,
                [
                    -18.220596176065428,
                    -43.85132364688188,
                    -7.181665268315649,
                    -3.931115856266413,
                    -36.62907602810874,
                    -0.5227479010886024,
                ],
            ),
        ];
        for (capped_top, outgoing, layers) in pinned {
            let params = RadiationParams {
                capped_top_profile: capped_top,
                ..pre_switch_radiation()
            };
            let mut scratch = RadiationScratch::new();
            let (mut all, mut clear) = (Fluxes::default(), Fluxes::default());
            sky_fluxes_into(&params, gas, &column, &mut scratch, &mut all, &mut clear);
            assert_eq!(all.absorbed, 215.30007087637972);
            assert_eq!(all.surface_shortwave, 148.97855672826515);
            assert_eq!(all.outgoing, outgoing);
            assert_eq!(all.layers, layers);
            // With 0 the sheet stays at its level whatever the column.
            let profile = six_profile(&levels, &t, capped_top);
            assert_eq!(
                profile.anvil_level(NOMINAL, 0.0).to_bits(),
                NOMINAL.to_bits()
            );
        }
    }

    /// The anvil level on six layers, the high sheet nominally at σ = 0.3
    /// (in layer 1, σ 0.25–0.4), in each of its cases.
    #[test]
    fn the_anvil_level_is_where_the_profile_reaches_the_anvil_temperature() {
        let (levels, t) = six();
        let close = |a: f64, b: f64| (a - b).abs() < 1e-9;
        for capped_top in [false, true] {
            let profile = six_profile(&levels, &t, capped_top);
            assert_eq!(levels.layer_of(NOMINAL), 1);
            let at_nominal = profile.at(NOMINAL);
            // a. A cold column: the sheet stays, exactly.
            for anvil in [at_nominal, at_nominal + 5.0] {
                assert_eq!(
                    profile.anvil_level(NOMINAL, anvil).to_bits(),
                    NOMINAL.to_bits()
                );
            }
            // b. The level lies in layer 1, above the nominal one.
            let layer_top = profile.at_interface(0, 1);
            let anvil = 0.5 * (layer_top + at_nominal);
            let s = profile.anvil_level(NOMINAL, anvil);
            assert!(0.25 < s && s < NOMINAL, "{s}");
            assert!(close(profile.at(s), anvil), "{} vs {anvil}", profile.at(s));
        }
        // c. Capped and warm: the level lies in the top layer, the anvil
        // temperature above T₀.
        let capped_profile = six_profile(&levels, &t, true);
        let layer_top = capped_profile.at_interface(0, 1);
        assert!(t[0] < layer_top, "the case is the cold top's");
        let anvil = 0.5 * (t[0] + layer_top);
        let s = capped_profile.anvil_level(NOMINAL, anvil);
        assert!(s < 0.25, "{s}");
        assert_eq!(levels.layer_of(s), 0);
        assert!(
            close(capped_profile.at(s), anvil),
            "{} vs {anvil}",
            capped_profile.at(s)
        );
        // d. Capped, the anvil temperature below T₀: where the continued
        // profile meets T₀.
        let gas = Gas::EARTH_AIR;
        let beta = gas.gas_constant * capped().lapse_rate / 9.81;
        let meets = mean_sigma(&levels, gas, 1) * fms_math::pow(t[0] / t[1], 1.0 / beta);
        let s = capped_profile.anvil_level(NOMINAL, t[0] - 5.0);
        assert_eq!(s, meets);
        assert!(s < 0.25, "{s}");
        assert!(
            close(capped_profile.at(s), t[0]),
            "{}",
            capped_profile.at(s)
        );
        // e. Uncapped and warm: the sheet stays in layer 1, at its top.
        let uncapped = six_profile(&levels, &t, false);
        let s = uncapped.anvil_level(NOMINAL, anvil);
        assert_eq!(levels.layer_of(s), 1);
        assert_eq!(s, 0.25f64.next_up());
        assert!(
            close(uncapped.at(s), uncapped.at_interface(0, 1)),
            "{}",
            uncapped.at(s)
        );
        // f. A warmer column (every layer 3 K) puts the sheet higher at the
        // same temperature, in cases b and c.
        let warm: Vec<f64> = t.iter().map(|t| t + 3.0).collect();
        let warm_profile = six_profile(&levels, &warm, true);
        let case_b = 0.5 * (layer_top + capped_profile.at(NOMINAL));
        for (anvil, layer) in [(case_b, 1), (0.5 * (t[0] + layer_top), 0)] {
            let cold = capped_profile.anvil_level(NOMINAL, anvil);
            let warmer = warm_profile.anvil_level(NOMINAL, anvil);
            assert_eq!(levels.layer_of(cold), layer);
            assert!(warmer < cold, "{warmer} vs {cold}");
            assert!(close(warm_profile.at(warmer), anvil));
            assert!(close(capped_profile.at(cold), anvil));
        }
    }

    /// With the high sheet moved to its anvil level (in layer 1, and in the
    /// capped top layer), the budgets close all-sky and clear, the model's
    /// two skies agree with the single sky bit for bit, the clear sky is
    /// as without the anvil temperature, and the colder cloud top lowers
    /// the outgoing longwave.
    #[test]
    fn the_budget_closes_with_the_sheet_at_its_anvil_level() {
        let gas = Gas::EARTH_AIR;
        let (levels, t) = six();
        let exner = levels.layer_exner(gas, 1.0e5);
        let theta: Vec<f64> = t.iter().zip(&exner).map(|(t, e)| t / e).collect();
        let profile = six_profile(&levels, &t, true);
        let layer_top = profile.at_interface(0, 1);
        let closes = |f: &Fluxes| {
            let net = f.absorbed - f.outgoing;
            let heating = f.layers.iter().sum::<f64>() + f.surface();
            assert!((net - heating).abs() < 1e-10, "{net} vs {heating}");
        };
        let sheets = |anvil: f64| {
            [
                Cloud {
                    sigma: NOMINAL,
                    reflectance: 0.2,
                    emissivity: 0.6,
                    anvil_temperature: anvil,
                    albedo: 0.0,
                },
                Cloud {
                    sigma: 0.8,
                    reflectance: 0.3,
                    emissivity: 0.7,
                    anvil_temperature: 0.0,
                    albedo: 0.0,
                },
            ]
        };
        let cases = [
            (0.5 * (layer_top + profile.at(NOMINAL)), 1),
            (0.5 * (t[0] + layer_top), 0),
        ];
        let fixed = sheets(0.0);
        let moved = cases.map(|(anvil, _)| sheets(anvil));
        let column = |clouds| Column {
            theta: &theta,
            levels: &levels,
            humidity: Humidity::Layers(&[1e-5, 2e-4, 1e-3, 3e-3, 6e-3, 9e-3]),
            clouds,
            ..earthlike()
        };
        let both = |column: &Column| {
            let mut scratch = RadiationScratch::new();
            let (mut all, mut clear) = (Fluxes::default(), Fluxes::default());
            sky_fluxes_into(&capped(), gas, column, &mut scratch, &mut all, &mut clear);
            (all, clear)
        };
        let (at_nominal, clear_nominal) = both(&column(&fixed));
        for ((anvil, layer), moved) in cases.iter().zip(&moved) {
            assert_eq!(
                levels.layer_of(profile.anvil_level(NOMINAL, *anvil)),
                *layer
            );
            let column = column(moved);
            let single = column_fluxes(&capped(), gas, &column);
            closes(&single);
            let (all, clear) = both(&column);
            closes(&all);
            closes(&clear);
            assert_eq!(all, single);
            assert_eq!(clear, clear_nominal);
            assert!(
                all.outgoing < at_nominal.outgoing,
                "{} vs {}",
                all.outgoing,
                at_nominal.outgoing
            );
            let (split_fluxes, _) = clear_sky_split(&capped(), gas, &column);
            assert_eq!(split_fluxes, clear);
        }
        // Uncapped, the sheet held at the top of layer 1 (a slab one number
        // thick above it): the budgets still close and the slab is layer 1's.
        let column = column(&moved[1]);
        let params = uncapped();
        let single = column_fluxes(&params, gas, &column);
        closes(&single);
        let mut scratch = RadiationScratch::new();
        let (mut all, mut clear) = (Fluxes::default(), Fluxes::default());
        sky_fluxes_into(&params, gas, &column, &mut scratch, &mut all, &mut clear);
        closes(&all);
        closes(&clear);
        assert_eq!(all, single);
        let sky = &scratch.skies[1];
        let thin = sky
            .slabs
            .iter()
            .find(|s| s.top == 0.25)
            .expect("a slab below the interface");
        assert_eq!(thin.bottom, 0.25f64.next_up());
        assert_eq!(thin.layer, 1);
        assert_eq!(sky.sheet_layer[0], 1);
    }

    /// No cloud, as the 3-D model's two sheets without cover.
    const NO_SHEETS: [Cloud; 2] = [Cloud::NONE; 2];

    /// The 3-D model's two sheets: a high one covering 0.3 of the column with
    /// cloud of albedo 0.5, a low one covering 0.5 with cloud of albedo 0.3.
    const SUN_SHEETS: [Cloud; 2] = [
        Cloud {
            sigma: 0.3,
            reflectance: 0.3 * 0.5,
            emissivity: 0.3 * 0.8,
            anvil_temperature: 0.0,
            albedo: 0.5,
        },
        Cloud {
            sigma: 0.9,
            reflectance: 0.5 * 0.3,
            emissivity: 0.5,
            anvil_temperature: 0.0,
            albedo: 0.3,
        },
    ];

    const FOUR_THETA: [f64; 4] = [340.0, 300.0, 290.0, 287.0];
    const FOUR_Q: [f64; 4] = [3e-5, 5e-4, 3e-3, 8e-3];

    fn four() -> &'static Levels {
        static L: std::sync::OnceLock<Levels> = std::sync::OnceLock::new();
        L.get_or_init(|| Levels::new(&[0.25, 0.5, 0.85]))
    }

    fn sun_params() -> RadiationParams {
        RadiationParams {
            sun_angle: true,
            // The sun angle is exact in the cut on the plain water path; the
            // pressure-weighted path is exact only to its quadrature and has
            // its own cut test at 1e-7.
            shortwave_pressure_path: false,
            ..RadiationParams::default()
        }
    }

    /// A moist four-layer column over open water (of `params`' albedo) with
    /// the sun at cosine `mu`.
    fn over_water<'c>(params: &RadiationParams, clouds: &'c [Cloud], mu: f64) -> Column<'c> {
        Column {
            ps: 98_000.0,
            surface_temperature: 289.0,
            theta: &FOUR_THETA,
            levels: four(),
            gravity: 9.81,
            insolation: 400.0,
            co2: 420.0,
            humidity: Humidity::Layers(&FOUR_Q),
            clouds,
            sun_cosine: mu,
            direct_albedo: params.albedo.map(|a| open_water_direct_albedo(a, mu)),
        }
    }

    /// The all-sky and clear-sky fluxes of `column` and the scratch they
    /// leave.
    fn both_skies(params: &RadiationParams, column: &Column) -> (Fluxes, Fluxes, RadiationScratch) {
        let mut scratch = RadiationScratch::new();
        let (mut all, mut clear) = (Fluxes::default(), Fluxes::default());
        sky_fluxes_into(
            params,
            Gas::EARTH_AIR,
            column,
            &mut scratch,
            &mut all,
            &mut clear,
        );
        (all, clear, scratch)
    }

    #[test]
    fn the_beam_reflectance_is_the_diffuse_one_at_two_thirds_and_rises_as_the_sun_sinks() {
        for g in [0.0, CLOUD_SCALED_ASYMMETRY] {
            for r in [1e-6, 0.01, 0.06, 0.2, 0.33, 0.5, 0.8, 0.99] {
                let (at_diffuse, _) = beam_optics(r, DIFFUSE_COSINE, g);
                assert!(
                    (at_diffuse - r).abs() <= 2.0 * f64::EPSILON * r,
                    "{r}: {at_diffuse}"
                );
                let mut last = f64::INFINITY;
                for i in 1..=95 {
                    let mu = 0.05 + 0.01 * f64::from(i);
                    let (big_r, u) = beam_optics(r, mu, g);
                    assert!(big_r < last, "r {r}, g' {g}, μ {mu}: {big_r} after {last}");
                    assert!((0.0..1.0).contains(&big_r), "r {r}, μ {mu}: {big_r}");
                    assert!((0.0..1.0).contains(&u));
                    last = big_r;
                }
            }
            for mu in [0.01, 0.3, 1.0] {
                assert_eq!(beam_optics(0.0, mu, g), (0.0, 1.0));
                assert_eq!(beam_optics(1.0, mu, g), (1.0, 0.0));
            }
            // Below 0.05 the sun is taken at 0.05.
            assert_eq!(beam_optics(0.3, 0.01, g), beam_optics(0.3, 0.05, g));
        }
        assert_eq!(CLOUD_SCALED_ASYMMETRY, 0.85 / 1.85);
    }

    #[test]
    fn with_the_sun_angle_the_shortwave_conserves_energy_at_every_sun() {
        let params = sun_params();
        for clouds in [&NO_SHEETS, &SUN_SHEETS] {
            for mu in [0.1, 0.3, 0.5, DIFFUSE_COSINE, 1.0] {
                let column = over_water(&params, clouds, mu);
                let (all, clear, scratch) = both_skies(&params, &column);
                let split = scratch.shortwave_split();
                for (f, layers) in [(&all, &split.layers[0]), (&clear, &split.layers[1])] {
                    // What the layers and the surface absorb plus what
                    // escapes is the insolation.
                    let absorbed = layers[..4].iter().sum::<f64>() + f.surface_shortwave;
                    assert!(
                        (absorbed - f.absorbed).abs() < 1e-10,
                        "μ̄ {mu}: {absorbed} vs {}",
                        f.absorbed
                    );
                    assert!(f.absorbed > 0.0 && f.absorbed < column.insolation);
                    let heating = f.layers.iter().sum::<f64>() + f.surface();
                    assert!((f.absorbed - f.outgoing - heating).abs() < 1e-10);
                }
                // The one sky's fluxes are column_fluxes' of it.
                assert_eq!(column_fluxes(&params, Gas::EARTH_AIR, &column), all);
            }
        }
    }

    #[test]
    fn with_the_sun_angle_the_absorption_does_not_depend_on_how_the_column_is_cut() {
        let params = sun_params();
        // A sheet that reflects and emits nothing still cuts the slabs it
        // sits in, below the clear air's sheet, where part of the beam is
        // already scattered.
        let cut = |sigma: f64| {
            [
                Cloud::NONE,
                Cloud {
                    sigma,
                    reflectance: 1e-300,
                    emissivity: 0.0,
                    anvil_temperature: 0.0,
                    albedo: 0.0,
                },
            ]
        };
        for mu in [0.1, 0.3, 0.5, DIFFUSE_COSINE, 1.0] {
            let whole = column_fluxes(
                &params,
                Gas::EARTH_AIR,
                &over_water(&params, &NO_SHEETS, mu),
            );
            for sigma in [0.6, 0.7, 0.9] {
                let sheets = cut(sigma);
                let parts =
                    column_fluxes(&params, Gas::EARTH_AIR, &over_water(&params, &sheets, mu));
                assert!(
                    (parts.absorbed - whole.absorbed).abs() < 1e-9,
                    "μ̄ {mu}, cut at {sigma}: {} vs {}",
                    parts.absorbed,
                    whole.absorbed
                );
                assert!((parts.surface_shortwave - whole.surface_shortwave).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn with_the_sun_angle_a_low_sun_is_reflected_more() {
        let params = sun_params();
        for clouds in [&NO_SHEETS, &SUN_SHEETS] {
            let reflected = |mu: f64| {
                let column = over_water(&params, clouds, mu);
                let f = column_fluxes(&params, Gas::EARTH_AIR, &column);
                column.insolation - f.absorbed
            };
            let (low, high) = (reflected(0.3), reflected(0.8));
            assert!(low > high, "{low} vs {high}");
        }
    }

    #[test]
    fn without_the_sun_angle_the_suns_cosine_changes_nothing() {
        let params = RadiationParams::default();
        let bits = |mu: f64, direct: [f64; 2], albedo: [f64; 2]| {
            let sheets = [0, 1].map(|c| Cloud {
                albedo: albedo[c],
                ..SUN_SHEETS[c]
            });
            let column = Column {
                direct_albedo: direct,
                ..over_water(&params, &sheets, mu)
            };
            let (all, clear, scratch) = both_skies(&params, &column);
            let mut row = Vec::new();
            all.push_restart_row(4, &mut row);
            clear.push_restart_row(4, &mut row);
            let split = scratch.shortwave_split();
            row.extend(split.layers.iter().flatten());
            row.extend(split.surface_down);
            column_fluxes(&params, Gas::EARTH_AIR, &column).push_restart_row(4, &mut row);
            row.into_iter().map(f64::to_bits).collect::<Vec<u64>>()
        };
        let a = bits(0.2, [0.3, 0.4], [0.5, 0.3]);
        let b = bits(0.9, [0.05, 0.01], [0.0, 0.0]);
        assert_eq!(a, b);
    }

    #[test]
    fn the_shortwave_pressure_path_is_on_by_default() {
        assert!(RadiationParams::default().shortwave_pressure_path);
    }

    /// [`RadiationParams`] with the shortwave's pressure-weighted water path
    /// and the sun angle as given.
    fn pressure_path_params(sun_angle: bool) -> RadiationParams {
        RadiationParams {
            sun_angle,
            shortwave_pressure_path: true,
            ..RadiationParams::default()
        }
    }

    #[test]
    fn with_the_shortwave_pressure_path_thin_air_absorbs_less_sunlight() {
        // Four humid layers, the surface at the reference pressure, so the
        // pressure-weighted water is less than the plain water in every
        // slab, the more so the higher it is. The visible doesn't see the
        // water, so every difference is the near-infrared's.
        for sun_angle in [false, true] {
            let on = pressure_path_params(sun_angle);
            let off = RadiationParams {
                shortwave_pressure_path: false,
                ..on
            };
            let column = Column {
                ps: REFERENCE_PRESSURE,
                ..over_water(&off, &NO_SHEETS, 0.5)
            };
            let heating = |params: &RadiationParams| {
                let (all, _, scratch) = both_skies(params, &column);
                (all, scratch.shortwave_split().layers[0])
            };
            let ((f_off, layers_off), (f_on, layers_on)) = (heating(&off), heating(&on));
            let total_off: f64 = layers_off[..4].iter().sum();
            let total_on: f64 = layers_on[..4].iter().sum();
            assert!(
                total_on <= total_off,
                "sun angle {sun_angle}: {total_on} vs {total_off}"
            );
            assert!(f_on.absorbed <= f_off.absorbed);
            assert!(
                layers_on[0] < layers_off[0],
                "sun angle {sun_angle}: {} vs {}",
                layers_on[0],
                layers_off[0]
            );
            let (share_on, share_off) = (layers_on[3] / total_on, layers_off[3] / total_off);
            assert!(
                share_on > share_off,
                "sun angle {sun_angle}: {share_on} vs {share_off}"
            );
        }
    }

    #[test]
    fn with_the_shortwave_pressure_path_the_absorption_does_not_depend_on_how_the_column_is_cut() {
        let params = pressure_path_params(true);
        // As in
        // `with_the_sun_angle_the_absorption_does_not_depend_on_how_the_column_is_cut`,
        // but to 1e-7 W/m²: the pressure-weighted path is a 4-point Gauss
        // quadrature over each slab, not rescaled per layer as the plain
        // water is (which makes the plain path exact), so cutting a layer
        // moves the nodes and the path changes at the quadrature's level
        // (about 1e-11 relative; 2.5e-9 W/m² seen).
        let cut = |sigma: f64| {
            [
                Cloud::NONE,
                Cloud {
                    sigma,
                    reflectance: 1e-300,
                    emissivity: 0.0,
                    anvil_temperature: 0.0,
                    albedo: 0.0,
                },
            ]
        };
        for mu in [0.1, 0.3, 0.5, DIFFUSE_COSINE, 1.0] {
            let whole = column_fluxes(
                &params,
                Gas::EARTH_AIR,
                &over_water(&params, &NO_SHEETS, mu),
            );
            for sigma in [0.6, 0.7, 0.9] {
                let sheets = cut(sigma);
                let parts =
                    column_fluxes(&params, Gas::EARTH_AIR, &over_water(&params, &sheets, mu));
                assert!(
                    (parts.absorbed - whole.absorbed).abs() < 1e-7,
                    "μ̄ {mu}, cut at {sigma}: {} vs {}",
                    parts.absorbed,
                    whole.absorbed
                );
                assert!((parts.surface_shortwave - whole.surface_shortwave).abs() < 1e-7);
            }
        }
    }

    #[test]
    fn with_the_shortwave_pressure_path_every_budget_closes() {
        // `the_budget_closes`, on the two-layer column of fixed relative
        // humidity.
        for sun_angle in [false, true] {
            let params = pressure_path_params(sun_angle);
            let f = column_fluxes(&params, Gas::EARTH_AIR, &earthlike());
            let net = f.absorbed - f.outgoing;
            let heating = f.layers[0] + f.layers[1] + f.surface();
            assert!((net - heating).abs() < 1e-10, "{net} vs {heating}");
        }
        // `with_the_sun_angle_the_shortwave_conserves_energy_at_every_sun`,
        // with and without the sun angle.
        for sun_angle in [false, true] {
            let params = pressure_path_params(sun_angle);
            for clouds in [&NO_SHEETS, &SUN_SHEETS] {
                for mu in [0.1, 0.3, 0.5, DIFFUSE_COSINE, 1.0] {
                    let column = over_water(&params, clouds, mu);
                    let (all, clear, scratch) = both_skies(&params, &column);
                    let split = scratch.shortwave_split();
                    for (f, layers) in [(&all, &split.layers[0]), (&clear, &split.layers[1])] {
                        let absorbed = layers[..4].iter().sum::<f64>() + f.surface_shortwave;
                        assert!(
                            (absorbed - f.absorbed).abs() < 1e-10,
                            "sun angle {sun_angle}, μ̄ {mu}: {absorbed} vs {}",
                            f.absorbed
                        );
                        assert!(f.absorbed > 0.0 && f.absorbed < column.insolation);
                        let heating = f.layers.iter().sum::<f64>() + f.surface();
                        assert!((f.absorbed - f.outgoing - heating).abs() < 1e-10);
                    }
                    assert_eq!(column_fluxes(&params, Gas::EARTH_AIR, &column), all);
                }
            }
        }
    }

    /// [`RadiationParams`] with water's rotation band `rotation` times as
    /// opaque as the cores, below `edge`.
    fn rotation_params(rotation: f64, edge: f64) -> RadiationParams {
        RadiationParams {
            water_rotation: rotation,
            water_rotation_edge: edge,
            ..RadiationParams::default()
        }
    }

    /// The six layers of [`six`] with layered humidity, a cloud-free sky
    /// or `clouds`.
    fn six_humid<'c>(levels: &'c Levels, theta: &'c [f64], clouds: &'c [Cloud]) -> Column<'c> {
        Column {
            theta,
            levels,
            humidity: Humidity::Layers(&[1e-5, 2e-4, 1e-3, 3e-3, 6e-3, 9e-3]),
            clouds,
            ..earthlike()
        }
    }

    /// Every flux of a column, all-sky, clear-sky and alone, with the
    /// clear sky's split, as bits.
    fn longwave_bits(params: &RadiationParams, column: &Column) -> Vec<u64> {
        let n = column.levels.count();
        let (all, clear, _) = both_skies(params, column);
        let (split_fluxes, split) = clear_sky_split(params, Gas::EARTH_AIR, column);
        let mut row = Vec::new();
        all.push_restart_row(n, &mut row);
        clear.push_restart_row(n, &mut row);
        column_fluxes(params, Gas::EARTH_AIR, column).push_restart_row(n, &mut row);
        split_fluxes.push_restart_row(n, &mut row);
        row.extend(split.intervals);
        row.extend(split.surface_down);
        row.extend(&split.layers);
        row.push(split.surface);
        row.into_iter().map(f64::to_bits).collect()
    }

    #[test]
    fn the_water_rotation_is_off_by_default_and_then_changes_nothing() {
        let params = RadiationParams::default();
        assert_eq!(params.water_rotation, 1.0);
        assert_eq!(params.water_rotation_edge, 350.0);
        assert!(params.check().is_ok());
        assert_eq!(params.rotation_edge(), None);
        use Kind::*;
        let kinds = |s: Spectrum| s.intervals.iter().map(|i| i.2).collect::<Vec<_>>();
        for w in [0.0, 150.0, 400.0] {
            let (default, fixed) = (spectrum_with(w, params.rotation_edge()), spectrum(w));
            assert_eq!(kinds(default), kinds(fixed));
            assert_eq!(&default.cuts[..], &fixed.cuts[..]);
            assert!(!kinds(default).contains(&WaterRotation));
        }
        assert_eq!(
            kinds(spectrum(150.0)),
            [Water, WaterEdge, Co2, WaterEdge, Window, WaterEdge, Water]
        );
        // A reference column: the default's longwave, bit for bit, is that
        // with the fields set to their defaults.
        let (levels, t) = six();
        let exner = levels.layer_exner(Gas::EARTH_AIR, 1.0e5);
        let theta: Vec<f64> = t.iter().zip(&exner).map(|(t, e)| t / e).collect();
        let column = six_humid(&levels, &theta, &DECK);
        assert_eq!(
            longwave_bits(&params, &column),
            longwave_bits(&rotation_params(1.0, 350.0), &column)
        );
    }

    #[test]
    fn at_a_rotation_of_one_the_edge_changes_nothing() {
        let (levels, t) = six();
        let exner = levels.layer_exner(Gas::EARTH_AIR, 1.0e5);
        let theta: Vec<f64> = t.iter().zip(&exner).map(|(t, e)| t / e).collect();
        for clouds in [&[][..], &DECK[..]] {
            let column = six_humid(&levels, &theta, clouds);
            let default = longwave_bits(&RadiationParams::default(), &column);
            for edge in [300.0, 100.0, 0.0, 600.0] {
                assert_eq!(
                    longwave_bits(&rotation_params(1.0, edge), &column),
                    default,
                    "edge {edge}"
                );
            }
        }
        assert_eq!(
            longwave_bits(&rotation_params(1.0, 300.0), &earthlike()),
            longwave_bits(&RadiationParams::default(), &earthlike())
        );
    }

    /// Whether `s`'s intervals tile 0 to infinity with neither gaps nor
    /// overlaps, each between its own cuts.
    fn tiles(s: &Spectrum) -> bool {
        let i = &s.intervals;
        i.len() == s.bounds.len()
            && i.first().is_some_and(|f| f.0 == 0.0)
            && i.last().is_some_and(|l| l.1 == f64::INFINITY)
            && i.windows(2).all(|p| p[0].1 == p[1].0)
            && i.iter().all(|x| x.1 > x.0)
            && i.iter()
                .zip(s.bounds.iter())
                .all(|(x, &(a, b))| s.cuts[a] == x.0 && s.cuts[b] == x.1)
    }

    #[test]
    fn the_rotation_band_is_its_own_interval() {
        let params = rotation_params(20.0, 350.0);
        assert!(params.check().is_ok());
        for w in [0.0, 150.0, 160.0, 400.0] {
            let (on, off) = (spectrum_with(w, params.rotation_edge()), spectrum(w));
            assert_eq!(on.intervals.len(), off.intervals.len() + 1, "{w}");
            assert_eq!(on.intervals[0], (0.0, 350.0, Kind::WaterRotation), "{w}");
            assert_eq!(
                on.intervals
                    .iter()
                    .filter(|i| i.2 == Kind::WaterRotation)
                    .count(),
                1
            );
            assert!(tiles(&on), "{w}: {:?}", on.intervals);
            // The Planck shares sum to the black body's emission (the
            // tolerance of `planck_fractions_are_exact`).
            for t in [200.0, 250.0, 300.0] {
                let mut planck = [0.0; MAX_INTERVALS];
                on.planck(t, &mut planck);
                let sum: f64 = planck[..on.intervals.len()].iter().sum();
                assert!((sum / black(t) - 1.0).abs() < 1e-13, "{w} {t}: {sum}");
                let fractions: f64 = on
                    .intervals
                    .iter()
                    .map(|&(a, b, _)| planck_fraction(a, b, t))
                    .sum();
                assert!((fractions - 1.0).abs() < 1e-13, "{w} {t}: {fractions}");
            }
        }
    }

    #[test]
    fn a_wide_co2_band_keeps_the_piece_it_covers_below_the_rotation_edge() {
        // 667 − 700/2 = 317 cm⁻¹: the band's lower edge is under 350, so
        // every cut is in use (0, 317, 350, 550, 800, 1017, 1200, 1400, ∞).
        let params = rotation_params(20.0, 350.0);
        let s = spectrum_with(700.0, params.rotation_edge());
        assert!(tiles(&s), "{:?}", s.intervals);
        assert_eq!(s.cuts.len(), MAX_CUTS);
        assert_eq!(s.intervals.len(), MAX_INTERVALS);
        use Kind::*;
        assert_eq!(
            s.intervals.iter().map(|i| i.2).collect::<Vec<_>>(),
            [WaterRotation, Co2, Co2, Co2, Co2, Window, WaterEdge, Water]
        );
        assert_eq!(s.intervals[0], (0.0, 317.0, WaterRotation));
        assert_eq!(s.intervals[1], (317.0, 350.0, Co2));
        // A band reaching 0 leaves no rotation band.
        let s = spectrum_with(1400.0, params.rotation_edge());
        assert!(tiles(&s), "{:?}", s.intervals);
        assert_eq!(s.intervals[0].2, Co2);
        assert!(!s.intervals.iter().any(|i| i.2 == WaterRotation));
    }

    #[test]
    fn the_water_rotation_and_its_edge_are_checked() {
        let e = rotation_params(0.0, 350.0).check().unwrap_err();
        assert!(e.contains("water_rotation"), "{e}");
        assert!(rotation_params(-1.0, 350.0).check().is_err());
        for edge in [0.0, 550.0] {
            let e = rotation_params(2.0, edge).check().unwrap_err();
            assert!(e.contains("water_rotation_edge"), "{e}");
        }
        assert!(rotation_params(2.0, 549.0).check().is_ok());
        assert!(rotation_params(2.0, 1.0).check().is_ok());
        // At 1 the edge is unused.
        assert!(rotation_params(1.0, 0.0).check().is_ok());
    }

    #[test]
    fn a_stronger_rotation_band_cools_the_upper_air() {
        let (levels, t) = six();
        let exner = levels.layer_exner(Gas::EARTH_AIR, 1.0e5);
        let theta: Vec<f64> = t.iter().zip(&exner).map(|(t, e)| t / e).collect();
        let (on, off) = (rotation_params(20.0, 350.0), RadiationParams::default());
        let closes = |f: &Fluxes| {
            let net = f.absorbed - f.outgoing;
            let heating = f.layers.iter().sum::<f64>() + f.surface();
            assert!((net - heating).abs() < 1e-10, "{net} vs {heating}");
        };
        for clouds in [&[][..], &DECK[..]] {
            let column = six_humid(&levels, &theta, clouds);
            let f = column_fluxes(&on, Gas::EARTH_AIR, &column);
            closes(&f);
            let (all, clear, scratch) = both_skies(&on, &column);
            closes(&all);
            closes(&clear);
            assert_eq!(all, f);
            let (split_fluxes, split) = clear_sky_split(&on, Gas::EARTH_AIR, &column);
            assert_eq!(split_fluxes, clear);
            let parts: f64 = split.intervals.iter().sum();
            assert!((parts - clear.outgoing).abs() < 1e-9);
            assert!(split.intervals[4] > 0.0 && split.surface_down[4] > 0.0);
            // Longwave heating: the net less the shortwave's.
            let longwave = |f: &Fluxes, shortwave: &[f64; MAX_LAYERS]| {
                f.layers[0] - shortwave[0] + f.layers[1] - shortwave[1]
            };
            let (all_off, _, scratch_off) = both_skies(&off, &column);
            let (sw_on, sw_off) = (
                scratch.shortwave_split().layers[0],
                scratch_off.shortwave_split().layers[0],
            );
            assert_eq!(sw_on, sw_off);
            assert!(
                all.outgoing <= all_off.outgoing,
                "{} vs {}",
                all.outgoing,
                all_off.outgoing
            );
            let (top_on, top_off) = (longwave(&all, &sw_on), longwave(&all_off, &sw_off));
            assert!(top_on < top_off, "{top_on} vs {top_off}");
            eprintln!(
                "rotation ×20, {} clouds: OLR {:.3} (was {:.3}), top two layers' longwave \
                 {top_on:.3} (was {top_off:.3}) W/m²",
                clouds.len(),
                all.outgoing,
                all_off.outgoing
            );
        }
    }
}
