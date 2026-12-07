//! Column physics for a radiatively driven planet: [`crate::radiation`],
//! [`crate::moisture`], and a surface of ocean and land tiles with bulk
//! sensible and latent heat fluxes. [`ColumnPhysics`] is the 3-D forcing; [`SingleColumn`]
//! is a 1-D radiative–convective model with fixed relative humidity, kept
//! to check the radiation against Earth's global-mean column.
//!
//! # Pieces (3-D)
//!
//! - **Surface**: each cell has an ocean, a sea-ice and a land tile, weighted
//!   by its land fraction and ice cover, each with its own temperature,
//!   albedo, roughness and fluxes. The ocean tile is the mixed layer of
//!   [`fms_ocean::Ocean`], which moves heat sideways and down (with the
//!   open water's wind stress, if it has Ekman transport), and the ice
//!   tile is its ice; the land tile is a skin with no heat
//!   capacity over a soil heat store, with a bucket of soil water and a pack
//!   of snow. Each absorbs sunlight and longwave, emits as a black
//!   body, and pays the latent heat of what evaporates; open water also pays
//!   the fusion of the snow that falls on it and melts. The radiation sees one surface per
//!   cell, with the tiles' mean albedo and mean σT⁴, and splits its fluxes
//!   between them so nothing is lost.
//! - **Skin and soil**: each physics step the skin temperature is solved,
//!   for that step's length, so that
//!   what the skin absorbs balances emission, the turbulent fluxes and
//!   conduction into the soil, implicitly with the soil's own update
//!   (`solve_skin`). The soil then takes exactly the net flux the
//!   atmosphere was given, so a skin solved inexactly loses no energy.
//!   Radiation runs less often than the skin changes: the land tile emits at
//!   its current skin temperature, and the difference from what the last
//!   radiation call counted goes into the bottom layer, which is where most
//!   of the surface's longwave is absorbed.
//! - **Soil water**: Manabe's (1969) bucket. Rain and snow fill it, and what
//!   overflows its capacity runs off; evaporation falls in proportion to its
//!   water below a critical level. Runoff leaves the planet's water until
//!   rivers (M3).
//! - **Open water at land** (a diagnostic, for lakes): at each cell with
//!   land, open water with no heat store, the ocean tile's albedo and
//!   exchange, is balanced against the cell's radiation and air on every
//!   surface-flux step (`open_water`), and its evaporation is summed since
//!   the run's start. Nothing in the physics reads it.
//! - **2 m air temperature** (a diagnostic, for the maps; on request,
//!   [`ColumnPhysics::with_temperature_2m`]): on every surface-flux step each
//!   tile's, from its skin and the surface air along the surface layer's
//!   heat profile under the exchange its fluxes used
//!   ([`crate::surface_layer::screen_temperature`]), and per cell the tiles'
//!   mean, blended as their fluxes are, and the land tile's. Nothing in the
//!   physics reads them.
//! - **Dry land's brightness** (off by default,
//!   [`LandParams::dry_brightening`]): snow-free land is brighter the drier
//!   its year's mean wetness, an exponential running mean over one year of
//!   the planet of the wetness its evaporation uses, followed on every step
//!   once the land's water is final.
//! - **Snow**: what falls on land piles up, brightening the tile as it
//!   covers it. A skin that would rise above freezing under snow stays at
//!   freezing, and the surplus melts the snow into the bucket. Evaporation
//!   takes snow first, paying its fusion too. The pack owes the heat of
//!   fusion the air was given when it froze, so the planet's stored heat
//!   counts it as a deficit, `−L_f × snow`. Land fully covered for a whole
//!   year is an ice sheet, brighter and smoother than seasonal snow; land
//!   starting cold enough starts as one, under a thick pack.
//! - **Boundary layer**: the bottom layer is the boundary layer
//!   ([`crate::surface_layer`]): surface air has the layer's specific
//!   humidity, and the layer's mean temperature brought down to the surface
//!   along the surface layer's lapse rate
//!   ([`crate::surface_layer::surface_air`]; by default the dry adiabat, so
//!   the layer's potential temperature too, the layer well mixed). Bulk
//!   formulas with stability-dependent
//!   coefficients and an ocean roughness give the surface's sensible heat,
//!   evaporation and drag on the bottom layer's wind; the layer above is
//!   entrained at mixed-layer theory's rate, exchanging dry static energy,
//!   water and momentum, and shallow cumulus carry its water and momentum
//!   up where its air saturates below its top. The potential temperature
//!   the resolved flow carries across its top is kept within a share of the
//!   leaving layer's own where the dynamics' centred value is far from it
//!   ([`crate::surface_layer::TopCorrection`]).
//! - **Moisture**: convection, large-scale condensation, re-evaporation,
//!   rain or snow, and diagnosed clouds ([`crate::moisture`]).
//! - **Sub-grid hills**: wind blowing up the terrain's slope rains out a
//!   share of the moisture it carries (Smith 1979), rising with the spread
//!   of the cell's sub-grid terrain, so rain falls on windward slopes and not
//!   on lee ones. The spread also slows the wind by a drag whose lost kinetic
//!   energy heats the boundary layer like the rest of the drag.
//! - **Dissipation**: the kinetic energy drag and entrainment remove heats
//!   the boundary layer ([`crate::dissipation`]).
//!
//! # Time stepping
//!
//! Radiation runs every [`PhysicsParams::radiation_interval`] with sunlight
//! averaged over the coming interval and the clouds of the latest moist
//! physics. The moist physics and the surface fluxes run together every
//! [`PhysicsParams::physics_interval`], on every radiation step and the
//! steps that divide its cycle, and are held in between; the surface
//! tiles, the budgets, and the tendencies the stored radiation, fluxes and
//! moist physics imply update every step ([`Forcing::advance`]), the drag
//! acting on the current winds. The atmosphere and the tiles use the same
//! stored fluxes and the same precipitation, and the moist physics' heat
//! and water are held per unit area, so the planet's energy and water
//! budgets close exactly: what the atmosphere and surface gain is what was
//! absorbed from the Sun minus what was emitted to space (friction's lost
//! kinetic energy comes back as heat), and the atmosphere's water changes
//! by evaporation minus precipitation.
//!
//! # Restarts
//!
//! [`ColumnPhysics`] saves its state ([`Forcing::save_restart`]) under
//! `physics.`, and its ocean's under `ocean.` and `ice.`
//! ([`Ocean::save_restart`]): everything that changes as it runs, and what
//! its budget and cell fields report, never its settings or what is built
//! from them. With `n` cells and `L` layers:
//!
//! - `physics.land_fraction` (`n`): checked on loading, not loaded;
//! - `physics.intervals` (3): the radiation's, the ocean transport's and
//!   the column physics' intervals (s), compared on loading;
//! - `physics.clock` (7): model time (s), when the year ends (s), steps
//!   since radiation and since the ocean's transport, years ended, jumps
//!   done, and steps since the physics step being held;
//! - `physics.budget` (10): heat taken up by a prescribed surface, the last
//!   dissipation rate and the dissipated energy, sunlight absorbed,
//!   longwave emitted, water evaporated, precipitated, run off and
//!   exchanged with the ocean, and the heat the jumps added;
//! - `physics.{land_temperature,soil_temperature,soil_water,snow,cover_age}`
//!   (`n` each);
//! - one row per cell of the last radiation call, all-sky and clear-sky
//!   (`physics.radiation`, `physics.clear`: `7 + 2L` each), its division
//!   between the tiles (`physics.tile_radiation`: 6), the surface fluxes
//!   (`physics.surface`: 37) and the moist physics (`physics.moist`:
//!   `7 + 5L`), each record's fields in declaration order;
//! - `physics.moist_ps` (`n`): the surface pressure the moist physics ran
//!   at (Pa);
//! - `physics.runoff_cells` (`n`): the runoff from each cell's land since
//!   the run's start, per unit area of the whole cell (kg m⁻²); a file
//!   without it loads with zeros;
//! - `physics.precipitation_cells`, `physics.snowfall_cells` and
//!   `physics.evaporation_cells` (`n` each): each cell's precipitation
//!   (rain and snow), snowfall and evaporation (the mean over its tiles)
//!   since the run's start, per unit area of the whole cell (kg m⁻²), summed
//!   from the very terms of the water budget; a file without one loads it
//!   with zeros;
//! - `physics.open_water_rate` and `physics.open_water_cells` (`n` each):
//!   the evaporation of open water at each cell with land, held from the
//!   last surface fluxes (kg m⁻² s⁻¹), and since the run's start (kg m⁻²),
//!   per unit area of open water; a file without them loads with zeros;
//! - with [`ColumnPhysics::with_temperature_2m`] only,
//!   `physics.temperature_2m` and `physics.land_temperature_2m` (`n` each):
//!   the 2 m air temperatures held from the last surface fluxes, the tiles'
//!   mean and the land's (K); a file without them loads with the surface
//!   air's temperature, until the next surface-flux step;
//! - with [`LandParams::dry_brightening`] on only, `physics.wetness_year`
//!   (`n`): the land's year's mean wetness; a file without it loads it as
//!   the loaded soil's wetness, and says so;
//! - while a year is measured for an ocean jump,
//!   `physics.year_start.{mixed,deep}` (`n` each), the ocean at its start.
//!
//! Loaded into physics built with other intervals, another spin-up
//! schedule or another ocean, the state is adapted and loading says how. A
//! file from before the physics had an interval of its own (two intervals,
//! six clock values, no `physics.moist_ps`) loads with the moist physics due
//! on the next step.

use fms_grid::Operators;
use fms_grid::mesh::CellId;
use fms_grid::operators::{MIN_COLUMNS, SPLIT_CHUNK, splits};
use fms_grid::zonal::east_north;
use fms_ocean::{IceForcing, JumpLayers, Ocean, OceanParams, OceanSnapshot};
use fms_planet::{Planet, Sunlight};
use fms_restart::{Restart, RestartError, count};
use glam::DVec3;
use rayon::prelude::*;

use crate::dissipation::KineticHeating;
use crate::forcing::{CellField, Forcing, ForcingBudget};
use crate::layered::{Gas, LayeredModel, LayeredState, REFERENCE_PRESSURE, interface_mass_flux};
use crate::levels::{Levels, MAX_LAYERS};
use crate::moisture::{
    ColumnView, FUSION_HEAT, LANES, MoistTendency, MoistureParams, Setting, VAPOUR_GAS_CONSTANT,
    convective_references, lift, lift_exact, moist_physics_with,
};
use crate::prescribed_sea::PrescribedSea;
use crate::radiation::{
    Cloud, Column, Fluxes, G0, Humidity, NEAR_INFRARED, Profile, RadiationParams, RadiationScratch,
    STEFAN_BOLTZMANN, SaturationTable, ShortwaveSplit, TopInterface, VISIBLE, column_fluxes,
    open_water_direct_albedo, saturation_pressure, sky_fluxes_into, specific_humidity,
};
use crate::surface_layer::{
    Exchange, RoughnessLogs, Surface, SurfaceAir, SurfaceLayerParams, TopCorrection,
    convective_velocity, entrainment_velocity, exchange, exchange_over, screen_temperature, supply,
    surface_air, surface_air_humidity, vapour_conductance,
};
use crate::timing::{Phase, Stopwatch, Timings};

pub use crate::moisture::LATENT_HEAT;

const DAY: f64 = 86_400.0;

mod diagnostics;

/// The climate's interior layer interfaces (σ): six layers, thin at the top
/// (the four layers 0.25, 0.5, 0.85 before 2026-11-24). The bottom one
/// (~1.4 km) is the boundary layer. See `reference/earth/anchored.params` and
/// docs/climate/OBSERVATIONS.md (O-80).
pub const CLIMATE_LEVELS: [f64; 5] = [0.125, 0.25, 0.4, 0.6, 0.85];
/// Index of each cell's ocean tile.
const OCEAN: usize = 0;
/// Index of each cell's land tile.
const LAND: usize = 1;
/// Index of each cell's sea-ice tile.
const ICE: usize = 2;
/// The temperature snow melts at (K).
const MELTING_POINT: f64 = 273.15;

/// The land tile. [`Default`] is a mean Earth-like land surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LandParams {
    /// Surface albedo (0.2389 by default since 2026-11-28, the user's
    /// decision, `reference/earth/working.params`; it was 0.2395, and 0.2
    /// before 2026-11-24).
    pub albedo: f64,
    /// Momentum roughness length (m).
    pub roughness: f64,
    /// Depth of the soil heat store (m).
    pub soil_depth: f64,
    /// Volumetric heat capacity of the soil (J m⁻³ K⁻¹).
    pub soil_heat_capacity: f64,
    /// Thermal conductance between the skin and the soil store (W m⁻² K⁻¹):
    /// soil's ~1 W m⁻¹ K⁻¹ over the ~15 cm that the day's heating reaches.
    pub skin_conductance: f64,
    /// Most water the soil holds before it runs off (kg m⁻², or mm).
    pub soil_water_capacity: f64,
    /// Fraction of the capacity above which the soil evaporates freely.
    pub critical_wetness: f64,
    /// A resistance (s m⁻¹, 0 or more) in series with the air's on the water
    /// vapour leaving land, on the snow-free share alone
    /// ([`vapour_conductance`]): it acts on the land tile's evaporation and
    /// its skin's balance, and not on dew. 0, the default, is none.
    pub surface_resistance: f64,
    /// How much brighter snow-free land is at a year's mean wetness of 0
    /// than at or above [`dry_wetness`](Self::dry_wetness) (0 or more):
    /// snow-free land's albedo is
    /// `albedo + dry_brightening · max(0, 1 − w̄ / dry_wetness)`, with `w̄`
    /// the land's year's mean wetness, an exponential running mean of the
    /// wetness its evaporation uses over one year of the planet. 0, the
    /// default, is off: one albedo for all snow-free land, and no year's mean
    /// kept. The anchored value is 0.207: CERES EBAF-Surface's clear-sky
    /// surface albedo against the wetness of the model's own soil bucket run
    /// on ERA5 (`scripts/anchor_land_albedo.py`,
    /// `reference/earth/land_albedo_wetness.csv`).
    pub dry_brightening: f64,
    /// The year's mean wetness (above 0, at most 1 to matter) at and above
    /// which snow-free land has [`albedo`](Self::albedo) under
    /// [`dry_brightening`](Self::dry_brightening); 0.3 by default. The same
    /// anchor gives 0.40.
    pub dry_wetness: f64,
    /// Albedo of land fully covered by snow, a mean over fresh and old snow
    /// and what vegetation shows through.
    pub snow_albedo: f64,
    /// Snow (kg m⁻²) that covers the land fully.
    pub snow_covering: f64,
    /// Albedo of an ice sheet: old, clean snow with nothing showing through.
    pub ice_sheet_albedo: f64,
    /// Momentum roughness length of an ice sheet (m).
    pub ice_sheet_roughness: f64,
    /// Years of unbroken full snow cover that make land an ice sheet;
    /// infinite for no ice sheets.
    pub ice_sheet_years: f64,
    /// Land starting colder than this (K) starts as an ice sheet. A sheet
    /// needs its bright surface to outlast the summer, so one can't grow
    /// from bare ground under seasonal snow's albedo.
    pub ice_sheet_start_temperature: f64,
    /// Snow (kg m⁻²) on land that starts as an ice sheet.
    pub ice_sheet_start_pack: f64,
}

impl Default for LandParams {
    fn default() -> Self {
        Self {
            albedo: 0.2389,
            roughness: 0.1,
            soil_depth: 1.0,
            soil_heat_capacity: 2.5e6,
            skin_conductance: 7.0,
            soil_water_capacity: 150.0,
            critical_wetness: 0.75,
            surface_resistance: 0.0,
            dry_brightening: 0.0,
            dry_wetness: 0.3,
            snow_albedo: 0.65,
            snow_covering: 10.0,
            ice_sheet_albedo: 0.82,
            ice_sheet_roughness: 1.0e-3,
            ice_sheet_years: 1.0,
            ice_sheet_start_temperature: 267.0,
            ice_sheet_start_pack: 1000.0,
        }
    }
}

impl LandParams {
    /// Heat capacity of the soil store (J m⁻² K⁻¹).
    pub fn heat_capacity(&self) -> f64 {
        self.soil_depth * self.soil_heat_capacity
    }

    /// Soil water (kg m⁻²) at which evaporation starts to be limited.
    fn critical_water(&self) -> f64 {
        self.critical_wetness * self.soil_water_capacity
    }

    /// The share (0–1) of land that `snow` (kg m⁻²) covers.
    fn snow_cover(&self, snow: f64) -> f64 {
        (snow / self.snow_covering).min(1.0)
    }

    /// The resistance (s m⁻¹) to water vapour leaving land under `snow`
    /// (kg m⁻²): [`Self::surface_resistance`] on the snow-free share.
    fn vapour_resistance(&self, snow: f64) -> f64 {
        if self.surface_resistance == 0.0 {
            return 0.0;
        }
        self.surface_resistance * (1.0 - self.snow_cover(snow))
    }

    /// Whether snow-free land brightens as it dries
    /// ([`dry_brightening`](Self::dry_brightening) not 0), and so whether
    /// the land's year's mean wetness is kept.
    pub fn dry_brightens(&self) -> bool {
        self.dry_brightening != 0.0
    }

    /// The albedo of snow-free land whose year's mean wetness is `mean`
    /// (0–1): [`albedo`](Self::albedo), brightened by
    /// [`dry_brightening`](Self::dry_brightening) times
    /// `max(0, 1 − mean / dry_wetness)`. Exactly `albedo` when there is no
    /// brightening, whatever `mean`.
    fn bare_albedo(&self, mean: f64) -> f64 {
        if !self.dry_brightens() {
            return self.albedo;
        }
        self.albedo + self.dry_brightening * (1.0 - mean / self.dry_wetness).max(0.0)
    }

    /// The albedo of land under `snow` (kg m⁻²) whose year's mean wetness is
    /// `mean`: the snow covers the [bare albedo](Self::bare_albedo).
    fn albedo_under(&self, snow: f64, mean: f64) -> f64 {
        let cover = self.snow_cover(snow);
        let bare = self.bare_albedo(mean);
        bare + cover * (self.snow_albedo - bare)
    }

    /// The albedo of land under `snow` (kg m⁻²) whose year's mean wetness is
    /// `mean`, which an ice sheet overrides.
    fn surface_albedo(&self, snow: f64, mean: f64, ice_sheet: bool) -> f64 {
        if ice_sheet {
            self.ice_sheet_albedo
        } else {
            self.albedo_under(snow, mean)
        }
    }

    /// Whether the dry brightening's parameters are ones the land can use:
    /// [`dry_brightening`](Self::dry_brightening) finite and at least 0,
    /// [`dry_wetness`](Self::dry_wetness) finite and above 0.
    ///
    /// # Errors
    /// What is wrong, naming the parameter.
    pub fn check(&self) -> Result<(), String> {
        let brightening = self.dry_brightening;
        if !(brightening.is_finite() && brightening >= 0.0) {
            return Err(format!(
                "land.dry_brightening must be finite and at least 0: {brightening}"
            ));
        }
        let wetness = self.dry_wetness;
        if !(wetness.is_finite() && wetness > 0.0) {
            return Err(format!(
                "land.dry_wetness must be finite and greater than 0: {wetness}"
            ));
        }
        Ok(())
    }

    /// The momentum roughness length of the land (m).
    fn surface_roughness(&self, ice_sheet: bool) -> f64 {
        if ice_sheet {
            self.ice_sheet_roughness
        } else {
            self.roughness
        }
    }

    /// How long land has been fully covered (s), `age` before a step of `dt`
    /// that left `snow` (kg m⁻²) on it. Losing full cover restarts the clock.
    fn cover_age(&self, age: f64, snow: f64, dt: f64) -> f64 {
        if snow >= self.snow_covering {
            age + dt
        } else {
            0.0
        }
    }

    /// The share (0–1) of the potential evaporation that soil holding
    /// `water` (kg m⁻², with any snow) supplies.
    fn wetness(&self, water: f64) -> f64 {
        (water / self.critical_water()).min(1.0)
    }

    /// The year's mean wetness `mean` after a step that left the land's
    /// soil holding `water` (kg m⁻², with any snow), when the step closes
    /// `factor` ([`year_mean_factor`]) of the gap to the
    /// [wetness](Self::wetness) of the moment.
    fn year_mean_wetness(&self, mean: f64, water: f64, factor: f64) -> f64 {
        mean + factor * (self.wetness(water) - mean)
    }

    /// Soil `water` (kg m⁻²) after gaining `gain` (kg m⁻²; a loss if
    /// negative): the new amount and what overflowed. Water can't run out:
    /// evaporation is proportional to soil water and snow below the critical
    /// level, and a step evaporates far less than that (~2 of 112 mm at
    /// most), taking snow first.
    fn fill(&self, water: f64, gain: f64) -> (f64, f64) {
        let new = water + gain;
        let overflow = (new - self.soil_water_capacity).max(0.0);
        (new - overflow, overflow)
    }

    /// The conductance the skin feels over a step of `dt` seconds. The soil
    /// warms during the step by what it conducts, which is solved together
    /// with the skin: `Λ (T_skin − T_soil⁺)` with
    /// `T_soil⁺ = T_soil + Δt G / C` is `Λ/(1 + Λ Δt/C) (T_skin − T_soil)`.
    fn step_conductance(&self, dt: f64) -> f64 {
        self.skin_conductance / (1.0 + self.skin_conductance * dt / self.heat_capacity())
    }
}

/// The share of its gap to the value of the moment that an exponential
/// running mean with an e-folding time of `year` (s) closes over a step of
/// `dt` (s): `1 − exp(−dt / year)`, exact for a value held through the step,
/// so steps of any length agree. Taken as `−expm1(−dt / year)`, which keeps
/// its digits when the step is a small part of the year.
fn year_mean_factor(dt: f64, year: f64) -> f64 {
    -fms_math::exp_m1(-dt / year)
}

/// Sub-grid hills. [`Default`] is Earth-like.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrographyParams {
    /// Share of the moisture carried up a slope that rains out, over hills
    /// at least [`full_relief`](Self::full_relief) high (Smith 1979's `ε`).
    pub rain_efficiency: f64,
    /// Height spread (m) at which the hills lift the air fully.
    pub full_relief: f64,
    /// Horizontal spacing of the hills, for their steepness (m).
    pub hill_spacing: f64,
    /// Drag coefficient of the hills per unit of their steepness, height
    /// over spacing; a simplified Lott & Miller (1997).
    pub drag: f64,
    /// Strongest rate of the hills' drag (s⁻¹), for the explicit step.
    pub max_drag_rate: f64,
}

impl Default for OrographyParams {
    fn default() -> Self {
        Self {
            rain_efficiency: 0.5,
            full_relief: 500.0,
            hill_spacing: 100e3,
            drag: 1.0,
            max_drag_rate: 1.0 / (3.0 * 3600.0),
        }
    }
}

/// Column-physics parameters. [`Default`] is Earth-like.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PhysicsParams {
    /// Radiation.
    pub radiation: RadiationParams,
    /// Moisture (3-D only).
    pub moisture: MoistureParams,
    /// CO₂ (ppm).
    pub co2: f64,
    /// The ocean under the ocean tile.
    pub ocean: OceanParams,
    /// Shortening the ocean's spin-up.
    pub spin_up: OceanSpinUp,
    /// The land tile.
    pub land: LandParams,
    /// Sub-grid hills.
    pub orography: OrographyParams,
    /// The surface layer and boundary-layer top (3-D).
    pub surface_layer: SurfaceLayerParams,
    /// The single column's bulk transfer coefficient for heat and moisture.
    pub transfer: f64,
    /// The single column's gust speed, added in quadrature to the wind
    /// (m s⁻¹).
    pub gust: f64,
    /// The single column's lapse rate (K m⁻¹) from its lower layer's mean
    /// down to the surface air, and its critical lapse rate for convection
    /// between its two layer means. Earth's observed layer means (272 and
    /// 226 K, 10.5 km apart) sit at 4.4 K/km: less than the tropospheric
    /// 6.5 K/km because the upper layer includes the stratosphere.
    pub lapse_rate: f64,
    /// Whether the single column's lapse rate scales with gravity: on, it
    /// is `lapse_rate × g / 9.81`, so the temperature its two layers may
    /// differ by before they convect, and its surface air's offset from the
    /// lower layer, are on every planet what they are on Earth (a moist
    /// adiabat's lapse rate per metre grows with gravity, `Γ = g / c_p` for a
    /// dry one). On by default. Off (`false`), the rate is the old one:
    /// `lapse_rate` per metre whatever the gravity. At Earth's gravity the
    /// two are the same, bit for bit.
    /// Only the single column ([`SingleColumn`], the 3-D model's start,
    /// [`initial_state`]) uses it; the 3-D model's lapse rates are
    /// [`RadiationParams::lapse_rate`] and the surface layer's.
    pub lapse_rate_with_gravity: bool,
    /// The single column's convective relaxation time (s).
    pub convection_time: f64,
    /// Time between radiation calls (s), which sunlight is averaged over.
    /// Radiation runs every whole number of steps nearest to this, so it
    /// should be a multiple of the step: see
    /// [`with_step`](PhysicsParams::with_step).
    pub radiation_interval: f64,
    /// Time between the ocean's transports (s): currents, eddies, diffusion
    /// and convective adjustment, under the mean wind since the last. They
    /// run every whole number of steps nearest to this, and every step if
    /// it is shorter than one. The sea's surface heat and its ice are
    /// stepped every step whatever this is.
    pub transport_interval: f64,
    /// Time between two evaluations of the column physics (s): the moist
    /// physics and the surface fluxes, held in between. They run every whole
    /// number of steps nearest to this, and every step if it is shorter than
    /// one; a radiation step is always one of them. The tendencies they
    /// imply, the drag on the current winds, the surface's heat and the
    /// budgets are still applied every step. See
    /// [`with_step`](PhysicsParams::with_step).
    pub physics_interval: f64,
}

/// How close (s) model time must come to the end of a year for it to end:
/// time is summed step by step, so a step that should land on it may fall
/// just short.
const YEAR_TOLERANCE: f64 = 1e-6;

/// The longest time between radiation calls (s): clouds and temperatures
/// change over a few hours whatever the length of the day.
pub const MAX_RADIATION_INTERVAL: f64 = 3.0 * 3600.0;
/// The fewest radiation calls in a solar day, so a short day still has a
/// day and a night.
pub const MIN_RADIATION_CALLS_PER_DAY: f64 = 8.0;

/// The whole number of steps of `dt` seconds between radiation calls on a
/// planet whose solar day is `solar_day` seconds: the most within
/// [`MAX_RADIATION_INTERVAL`] and a
/// [`MIN_RADIATION_CALLS_PER_DAY`]th of the day, and at least one.
pub fn radiation_steps(dt: f64, solar_day: f64) -> u32 {
    let longest = MAX_RADIATION_INTERVAL.min(solar_day / MIN_RADIATION_CALLS_PER_DAY);
    // The margin keeps a step that divides the limit from rounding below it.
    ((longest / dt * (1.0 + 1e-12)).floor() as u32).max(1)
}

/// The whole number of steps of `dt` seconds nearest to `interval` seconds,
/// and at least one: how often something with that interval runs.
fn steps_in(interval: f64, dt: f64) -> u32 {
    (interval / dt).round().max(1.0) as u32
}

impl PhysicsParams {
    /// These parameters with the intervals set for steps of `dt` seconds on
    /// a planet whose solar day is `solar_day` seconds. The column physics
    /// runs every whole number of steps nearest to its interval, `m`, but no
    /// less often than radiation; radiation every whole number of steps
    /// ([`radiation_steps`]), so sunlight is averaged over exactly the time
    /// until the next call, rounded down to a multiple of `m` so that every
    /// radiation step is a physics step. The ocean's transports take the
    /// radiation's interval. The physics' interval is kept as `m` steps, or
    /// as 0 (every step) for one: the stepper's start takes its first step
    /// in substeps, each of which runs the physics as every step did before
    /// the physics had a step of its own.
    pub fn with_step(mut self, dt: f64, solar_day: f64) -> Self {
        let radiation = radiation_steps(dt, solar_day);
        let physics = steps_in(self.physics_interval, dt).min(radiation);
        self.radiation_interval = f64::from(radiation / physics * physics) * dt;
        self.transport_interval = self.radiation_interval;
        self.physics_interval = if physics > 1 {
            f64::from(physics) * dt
        } else {
            0.0
        };
        self
    }

    /// The steps of `dt` seconds from one evaluation of the column physics
    /// to the next ([`physics_interval`](Self::physics_interval)).
    pub fn physics_steps(&self, dt: f64) -> u32 {
        steps_in(self.physics_interval, dt)
    }
}

/// Asynchronous spin-up of the ocean: `jumps` years, the first ending
/// `first_year` years into the run and each next one `every` years after the
/// last, end in a jump, which repeats the change of the `layers` over that
/// whole year for `extra_years` more. The years between jumps run in true
/// time. Runs that report a climate need unaccelerated years after the last
/// jump.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OceanSpinUp {
    /// How many years end in a jump; 0 for none.
    pub jumps: u32,
    /// Years of change added by each jump.
    pub extra_years: f64,
    /// Most any layer of any cell may change in one jump (K).
    pub limit: f64,
    /// Which layers jump.
    pub layers: JumpLayers,
    /// The first year that ends in a jump, counting the run's first year
    /// as 1; at least 1.
    pub first_year: u32,
    /// Years from one jump to the next; at least 1.
    pub every: u32,
}

impl Default for OceanSpinUp {
    fn default() -> Self {
        Self {
            jumps: 0,
            extra_years: 3.0,
            limit: 3.0,
            layers: JumpLayers::Both,
            first_year: 2,
            every: 1,
        }
    }
}

impl OceanSpinUp {
    /// The spin-up for an ocean with currents: the deep layer, the slow
    /// store, jumps 20 years at the ends of years 4 and 7, and the mixed
    /// layer follows it. Year 4 is after the first years' transient and the
    /// first ice has melted; two true-time years between the jumps let the
    /// currents settle after the first, which a jump would otherwise
    /// amplify.
    pub fn with_currents() -> Self {
        Self {
            jumps: 2,
            extra_years: 20.0,
            limit: 3.0,
            layers: JumpLayers::Deep,
            first_year: 4,
            every: 3,
        }
    }

    /// The spin-up for an ocean without currents: both layers jump 3 years
    /// at the ends of years 2, 3 and 4, mostly to hurry the mixed layer and
    /// the ice.
    pub fn still() -> Self {
        Self {
            jumps: 3,
            ..Self::default()
        }
    }

    /// Whether the run's `year`th year (from 1) ends in a jump.
    pub fn ends_in_jump(&self, year: u32) -> bool {
        let Some(since) = year.checked_sub(self.first_year) else {
            return false;
        };
        self.every > 0 && since % self.every == 0 && since / self.every < self.jumps
    }

    /// The year that ends in the last jump, or `None` without jumps.
    pub fn last_jump_year(&self) -> Option<u32> {
        (self.jumps > 0).then(|| {
            (self.jumps - 1)
                .saturating_mul(self.every)
                .saturating_add(self.first_year)
        })
    }
}

impl Default for PhysicsParams {
    fn default() -> Self {
        Self {
            radiation: RadiationParams::default(),
            moisture: MoistureParams::default(),
            co2: 420.0,
            ocean: OceanParams::default(),
            spin_up: OceanSpinUp::default(),
            land: LandParams::default(),
            orography: OrographyParams::default(),
            surface_layer: SurfaceLayerParams::default(),
            transfer: 1.3e-3,
            gust: 3.0,
            lapse_rate: 4.4e-3,
            lapse_rate_with_gravity: true,
            convection_time: 2.0 * 3600.0,
            radiation_interval: 3.0 * 3600.0,
            transport_interval: 0.0,
            physics_interval: 1800.0,
        }
    }
}

impl PhysicsParams {
    /// Heat capacity of the ocean tile's mixed layer (J m⁻² K⁻¹).
    pub fn heat_capacity(&self) -> f64 {
        self.ocean.mixed_capacity()
    }

    /// Heat capacity of the land tile's soil store (J m⁻² K⁻¹).
    pub fn land_heat_capacity(&self) -> f64 {
        self.land.heat_capacity()
    }

    /// The single column's lapse rate (K m⁻¹) at `gravity` (m s⁻²):
    /// [`lapse_rate`](Self::lapse_rate), times `gravity / 9.81` when
    /// [`lapse_rate_with_gravity`](Self::lapse_rate_with_gravity) is on (the
    /// default); with it off, the old rate, `lapse_rate` per metre at every
    /// gravity.
    pub fn single_column_lapse_rate(&self, gravity: f64) -> f64 {
        if self.lapse_rate_with_gravity {
            // At Earth's gravity the factor is exactly 1.
            self.lapse_rate * (gravity / G0)
        } else {
            self.lapse_rate
        }
    }
}

/// Sea-surface temperature profiles of the Aqua-Planet Experiment (Neale &
/// Hoskins 2000; Blackburn et al. 2013), zonally and hemispherically
/// symmetric, 0 °C poleward of 60°.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ApeSst {
    /// `27 (1 − sin²(3φ/2))` °C: APE's main experiment.
    Control,
    /// The mean of CONTROL and FLAT (`27 (1 − sin⁴(3φ/2))` °C): closest to
    /// the observed Pacific profile.
    Qobs,
}

impl ApeSst {
    /// Sea-surface temperature (K) at latitude `lat` (radians).
    pub fn at(self, lat: f64) -> f64 {
        let celsius = if lat.abs() < std::f64::consts::FRAC_PI_3 {
            let s2 = fms_math::sin(1.5 * lat).powi(2);
            match self {
                Self::Control => 27.0 * (1.0 - s2),
                Self::Qobs => 27.0 * (1.0 - 0.5 * (s2 + s2 * s2)),
            }
        } else {
            0.0
        };
        273.15 + celsius
    }
}

/// Air temperature at the surface (K): the lowest layer's mean temperature
/// extrapolated down the convective lapse rate
/// ([`PhysicsParams::single_column_lapse_rate`]), given that layer's Exner
/// function `exner` and potential temperature `theta_lowest`.
pub fn surface_air_temperature(
    params: &PhysicsParams,
    gas: Gas,
    gravity: f64,
    ps: f64,
    exner: f64,
    theta_lowest: f64,
) -> f64 {
    let p_mean = REFERENCE_PRESSURE * fms_math::pow(exner, 1.0 / gas.kappa());
    let beta = gas.gas_constant * params.single_column_lapse_rate(gravity) / gravity;
    theta_lowest * exner * fms_math::pow(ps / p_mean, beta)
}

/// Sensible and latent heat flux from the surface (W m⁻², positive upward)
/// for surface air at temperature `air`.
pub fn surface_fluxes(
    params: &PhysicsParams,
    gas: Gas,
    ps: f64,
    surface_temperature: f64,
    air: f64,
    wind: f64,
) -> (f64, f64) {
    let density = ps / (gas.gas_constant * air);
    let speed = (wind * wind + params.gust * params.gust).sqrt();
    let k = density * params.transfer * speed;
    let sensible = k * gas.heat_capacity * (surface_temperature - air);
    let q_surface = specific_humidity(saturation_pressure(surface_temperature), ps);
    let q_air = specific_humidity(
        params.radiation.surface_humidity * saturation_pressure(air),
        ps,
    );
    (sensible, k * LATENT_HEAT * (q_surface - q_air))
}

/// Potential temperatures a two-layer column (interface `sigma`) relaxes to
/// if it is less stable than the critical lapse rate
/// ([`PhysicsParams::single_column_lapse_rate`]), else `None`. The adjusted
/// column keeps its enthalpy `Σ δσₖ Πₖ θₖ`.
pub fn convective_target(
    params: &PhysicsParams,
    gas: Gas,
    sigma: f64,
    gravity: f64,
    ps: f64,
    theta: [f64; 2],
) -> Option<[f64; 2]> {
    let exner = Levels::two(sigma).layer_exner(gas, ps);
    let exner = [exner[0], exner[1]];
    let t = [theta[0] * exner[0], theta[1] * exner[1]];
    // Thickness between the levels whose Exner functions are the layer means.
    let p = exner.map(|e| REFERENCE_PRESSURE * fms_math::pow(e, 1.0 / gas.kappa()));
    let dz = gas.gas_constant * 0.5 * (t[0] + t[1]) / gravity * fms_math::ln(p[1] / p[0]);
    let drop = params.single_column_lapse_rate(gravity) * dz;
    if t[1] - t[0] <= drop {
        return None;
    }
    let ds = [sigma, 1.0 - sigma];
    let enthalpy = ds[0] * t[0] + ds[1] * t[1];
    // T₀ = T₁ − drop with the same enthalpy.
    let t1 = enthalpy + ds[0] * drop;
    Some([(t1 - drop) / exner[0], t1 / exner[1]])
}

/// Heating rate of `Θₖ = p_s θₖ` (Pa K s⁻¹) from `q` W m⁻² absorbed by a
/// layer.
pub(crate) fn theta_tendency(gas: Gas, gravity: f64, dsigma: f64, exner: f64, q: f64) -> f64 {
    gravity * q / (gas.heat_capacity * dsigma * exner)
}

/// One tile's exchange with the bottom layer.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct TileFlux {
    /// Sensible heat (W m⁻², upward).
    sensible: f64,
    /// Evaporation (kg m⁻² s⁻¹).
    evaporation: f64,
    /// Drag on the bottom layer's wind (s⁻¹).
    drag: f64,
    /// 10 m wind speed (m s⁻¹) and surface stress (N m⁻²).
    wind: f64,
    stress: f64,
    /// Eastward and northward stress of the surface on the air (N m⁻²).
    stress_east: f64,
    stress_north: f64,
}

impl TileFlux {
    /// Values in a restart row.
    const RESTART_WIDTH: usize = 7;

    /// Append the flux to `row`, in declaration order.
    fn push_restart_row(&self, row: &mut Vec<f64>) {
        let Self {
            sensible,
            evaporation,
            drag,
            wind,
            stress,
            stress_east,
            stress_north,
        } = *self;
        row.extend([
            sensible,
            evaporation,
            drag,
            wind,
            stress,
            stress_east,
            stress_north,
        ]);
    }

    /// The flux of a row written by [`push_restart_row`](Self::push_restart_row).
    fn from_restart_row(row: &[f64]) -> Self {
        let &[
            sensible,
            evaporation,
            drag,
            wind,
            stress,
            stress_east,
            stress_north,
        ] = row
        else {
            panic!("a tile flux's restart row has {} values", row.len());
        };
        Self {
            sensible,
            evaporation,
            drag,
            wind,
            stress,
            stress_east,
            stress_north,
        }
    }

    /// The mean of an ocean and a land tile, weighted by land `fraction`.
    fn blend(ocean: Self, land: Self, fraction: f64) -> Self {
        if fraction == 0.0 {
            return ocean;
        }
        if fraction == 1.0 {
            return land;
        }
        let mean = |a: f64, b: f64| (1.0 - fraction) * a + fraction * b;
        Self {
            sensible: mean(ocean.sensible, land.sensible),
            evaporation: mean(ocean.evaporation, land.evaporation),
            drag: mean(ocean.drag, land.drag),
            wind: mean(ocean.wind, land.wind),
            stress: mean(ocean.stress, land.stress),
            stress_east: mean(ocean.stress_east, land.stress_east),
            stress_north: mean(ocean.stress_north, land.stress_north),
        }
    }
}

/// A cell's 2 m air temperatures (K) from its tiles' (`tiles`, by tile
/// index; read only where the tile has area), with `ice` the share of its
/// sea under ice and `fraction` its land fraction: the tiles' mean, blended
/// as their fluxes are ([`TileFlux::blend`]: the sea's open water and ice
/// by `ice`, then the sea and the land by `fraction`), and the land tile's,
/// or that mean where the cell has no land.
fn cell_screen_temperatures(tiles: [f64; 3], ice: f64, fraction: f64) -> [f64; 2] {
    let blend = |a: f64, b: f64, weight: f64| {
        if weight == 0.0 {
            a
        } else if weight == 1.0 {
            b
        } else {
            (1.0 - weight) * a + weight * b
        }
    };
    let sea = blend(tiles[OCEAN], tiles[ICE], ice);
    let cell = blend(sea, tiles[LAND], fraction);
    [cell, if fraction > 0.0 { tiles[LAND] } else { cell }]
}

/// Most Newton iterations of the skin balance, and the change (K) at which
/// it has converged.
const SKIN_ITERATIONS: usize = 8;
const SKIN_TOLERANCE: f64 = 1e-3;
/// Largest change of the skin temperature in one iteration (K): the exchange
/// coefficients jump as the surface layer changes stability.
const SKIN_MAX_CHANGE: f64 = 10.0;

/// The snow (kg m⁻², at most `snow`) that `surplus` heat (W m⁻²) melts in
/// `dt` seconds.
fn snow_melted(snow: f64, surplus: f64, dt: f64) -> f64 {
    (surplus.max(0.0) * dt / FUSION_HEAT).min(snow)
}

/// A cell's terms of the budgets [`ColumnPhysics::advance`] keeps, by index:
/// water to the ocean, runoff, absorbed and outgoing radiation, evaporation
/// and precipitation.
const BUDGET_TERMS: usize = 6;
const OCEAN_EXCHANGE: usize = 0;
const RUNOFF: usize = 1;
const ABSORBED: usize = 2;
const OUTGOING: usize = 3;
const EVAPORATED: usize = 4;
const PRECIPITATED: usize = 5;

/// One cell's totals since the run's start that
/// [`ColumnPhysics::advance`] adds each step's water to (kg m⁻²): the
/// land's runoff and open water's evaporation, and the cell's
/// precipitation, snowfall and evaporation.
struct Totals<'t> {
    runoff: &'t mut f64,
    open_water: &'t mut f64,
    precipitation: &'t mut f64,
    snowfall: &'t mut f64,
    evaporation: &'t mut f64,
}

/// Black-body emission (W m⁻²) at temperature `t`.
fn black_body(t: f64) -> f64 {
    STEFAN_BOLTZMANN * t * t * t * t
}

/// The stratosphere's temperature (K) under a column's radiation: the skin
/// temperature `(OLR/2σ)^{1/4}` of its outgoing longwave.
fn stratosphere(fluxes: &Fluxes) -> f64 {
    let olr = fluxes.outgoing.max(1.0);
    fms_math::pow(olr / (2.0 * STEFAN_BOLTZMANN), 0.25)
}

/// Smallest number of columns handed to one thread in the column physics'
/// expensive calls (moisture, surface fluxes, radiation). Measured at 2,562
/// cells and 15 threads against 16, 32, 64 and 128: 8 gave the shortest
/// surface fluxes and moisture (32 was the old [`MIN_COLUMNS`]).
const PHYSICS_COLUMNS: usize = 8;

/// Columns per task of the column tendencies, which do little per column:
/// measured, 128 to a whole grid's worth beat 32 by 10%.
const TENDENCY_COLUMNS: usize = 128;

/// [`TopInterface::heat`] at `cell` of `state`, whose layers' mean Exner
/// functions and those at their bottom interfaces are `exner` and
/// `interface_exner` (that column's, one per layer): `θₖ = Θₖ/p_s` as the
/// dynamics take it, and `W` the dynamics' mass flux across interface 0
/// ([`interface_mass_flux`]).
fn top_interface_heat(
    interface: &TopInterface,
    ops: &Operators,
    state: &LayeredState,
    (exner, interface_exner): (&[f64], &[f64]),
    cell: usize,
) -> f64 {
    let levels = interface.levels();
    let n = levels.count();
    let ps = state.ps[cell];
    let mut theta = [0.0; MAX_LAYERS];
    for (t, column) in theta.iter_mut().zip(&state.theta_ps[..n]) {
        *t = column[cell] / ps;
    }
    let w = interface_mass_flux(ops, levels.dsigma(), levels.interior()[0], state, 0, cell);
    interface.heat(ps, (&theta[..n], exner), interface_exner[0], w)
}

/// Per-layer slices of one chunk of columns.
type LayerSlices<'a> = [&'a mut [f64]; MAX_LAYERS];

/// `f(i, k, θ, q)` for every column `i` and layer `k` of the per-layer
/// fields `theta` and `q` (one value per column each), with that column's
/// values in that layer: in parallel over chunks of at most
/// [`TENDENCY_COLUMNS`] columns, each doing all its layers.
fn for_each_column<F>(theta: &mut [Vec<f64>], q: &mut [Vec<f64>], f: &F)
where
    F: Fn(usize, usize, &mut f64, &mut f64) + Sync,
{
    let n = theta.len();
    assert!(n <= MAX_LAYERS && q.len() == n);
    let columns = theta[0].len();
    let (mut t, mut w): (LayerSlices, LayerSlices) = Default::default();
    for (to, from) in t.iter_mut().zip(theta.iter_mut()) {
        assert_eq!(from.len(), columns);
        *to = from;
    }
    for (to, from) in w.iter_mut().zip(q.iter_mut()) {
        assert_eq!(from.len(), columns);
        *to = from;
    }
    split_columns(0, columns, n, t, w, f);
}

/// Each of the first `n` slices split at `mid`.
fn split_layers(
    slices: LayerSlices<'_>,
    n: usize,
    mid: usize,
) -> (LayerSlices<'_>, LayerSlices<'_>) {
    let (mut left, mut right): (LayerSlices, LayerSlices) = Default::default();
    for (k, s) in slices.into_iter().enumerate().take(n) {
        (left[k], right[k]) = s.split_at_mut(mid);
    }
    (left, right)
}

/// [`for_each_column`] over the `len` columns from `start`, whose values in
/// each of the `n` layers are `theta` and `q`.
fn split_columns<F>(start: usize, len: usize, n: usize, theta: LayerSlices, q: LayerSlices, f: &F)
where
    F: Fn(usize, usize, &mut f64, &mut f64) + Sync,
{
    if len <= TENDENCY_COLUMNS {
        for j in 0..len {
            for k in 0..n {
                f(start + j, k, &mut theta[k][j], &mut q[k][j]);
            }
        }
        return;
    }
    let mid = len / 2;
    let (theta_left, theta_right) = split_layers(theta, n, mid);
    let (q_left, q_right) = split_layers(q, n, mid);
    rayon::join(
        || split_columns(start, mid, n, theta_left, q_left, f),
        || split_columns(start + mid, len - mid, n, theta_right, q_right, f),
    );
}

/// The skin temperature (K) where `absorbed` radiation (W m⁻²) balances
/// black-body emission, conduction `conductance (T − soil)` and
/// `turbulent(T)`, which returns the upward turbulent flux (W m⁻²) and an
/// estimate of its slope (W m⁻² K⁻¹). A secant iteration from `start`, safe
/// against overshooting: the exchange coefficients change with stability, so
/// a slope that holds them fixed is out by a factor of two or more in light
/// winds and at night. Whatever imbalance is left goes to the soil. At most
/// [`SKIN_ITERATIONS`] passes ([`solve_skin_within`]).
fn solve_skin(
    start: f64,
    absorbed: f64,
    soil: f64,
    conductance: f64,
    turbulent: impl Fn(f64) -> (f64, f64),
) -> f64 {
    solve_skin_within(
        start,
        absorbed,
        soil,
        conductance,
        turbulent,
        SKIN_ITERATIONS,
    )
    .temperature
}

/// What [`solve_skin_within`] returns.
#[derive(Clone, Copy, Debug, PartialEq)]
struct SkinSolve {
    /// The skin temperature (K).
    temperature: f64,
    /// Passes made.
    iterations: usize,
    /// Whether the last pass changed the temperature by less than
    /// [`SKIN_TOLERANCE`].
    converged: bool,
}

/// [`solve_skin`] with at most `cap` passes, saying how many it made and
/// whether it converged.
fn solve_skin_within(
    start: f64,
    absorbed: f64,
    soil: f64,
    conductance: f64,
    turbulent: impl Fn(f64) -> (f64, f64),
    cap: usize,
) -> SkinSolve {
    let mut t = start;
    // The root lies above any skin that gains heat and below any that loses
    // it. A step outside those bounds bisects them instead.
    let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
    let mut previous = (f64::NAN, f64::NAN);
    let mut iterations = 0;
    let mut converged = false;
    for _ in 0..cap {
        iterations += 1;
        let (flux, slope) = turbulent(t);
        let residual = absorbed - black_body(t) - flux - conductance * (t - soil);
        if residual >= 0.0 {
            low = t;
        } else {
            high = t;
        }
        // After the first pass, the slope actually seen since the last one.
        let frozen = 4.0 * STEFAN_BOLTZMANN * t * t * t + slope + conductance;
        let secant = (previous.0 - residual) / (t - previous.1);
        let slope = if secant > 0.0 && secant.is_finite() {
            secant
        } else {
            frozen
        };
        previous = (residual, t);
        let newton = t + (residual / slope).clamp(-SKIN_MAX_CHANGE, SKIN_MAX_CHANGE);
        let next = if (low..=high).contains(&newton) {
            newton
        } else {
            0.5 * (low + high)
        };
        let change = next - t;
        t = next;
        if change.abs() < SKIN_TOLERANCE {
            converged = true;
            break;
        }
    }
    SkinSolve {
        temperature: t,
        iterations,
        converged,
    }
}

/// Most passes of [`open_water`]'s balance: no heat store takes up an
/// imbalance left over, so it runs on to [`SKIN_TOLERANCE`].
const OPEN_WATER_ITERATIONS: usize = 50;

/// The air over one cell, as its surface fluxes see it.
#[derive(Clone, Copy, Debug, PartialEq)]
struct CellAir {
    /// The surface air's temperature (K) and specific humidity (kg kg⁻¹).
    temperature: f64,
    humidity: f64,
    /// The surface air's density (kg m⁻³) and heat capacity (J kg⁻¹ K⁻¹).
    density: f64,
    heat_capacity: f64,
}

impl CellAir {
    /// A surface's turbulent heat loss (W m⁻², upward) at temperature `t`
    /// under exchange `x`, with `wetness` ([`supply`]), a `resistance`
    /// (s m⁻¹) to its vapour ([`vapour_conductance`]) and latent heat
    /// `latent` (J kg⁻¹) per kilogram evaporated, and an estimate of its
    /// slope (W m⁻² K⁻¹), the exchange coefficients and the conductance's own
    /// dependence on `t` frozen.
    fn losses(
        &self,
        x: &Exchange,
        t: f64,
        wetness: f64,
        resistance: f64,
        latent: f64,
    ) -> (f64, f64) {
        let (air, q_air, density) = (self.temperature, self.humidity, self.density);
        let heat = density * self.heat_capacity * x.heat * x.speed;
        let qs = x.surface_saturation;
        // Scaled to the flux coefficient.
        let water = vapour_conductance(
            latent * density * x.moisture * x.speed,
            resistance / (latent * density),
            qs - q_air,
        );
        let dqs = qs * LATENT_HEAT / (VAPOUR_GAS_CONSTANT * t * t);
        let water = water * supply(qs - q_air, wetness);
        (heat * (t - air) + water * (qs - q_air), heat + water * dqs)
    }

    /// Sensible heat (W m⁻², upward) from a surface at `ts` under exchange
    /// `x`.
    fn sensible(&self, x: &Exchange, ts: f64) -> f64 {
        self.density * self.heat_capacity * x.heat * x.speed * (ts - self.temperature)
    }

    /// Evaporation (kg m⁻² s⁻¹) from a surface of `wetness` under exchange
    /// `x`, at the surface temperature `x` was made for, with a `resistance`
    /// (s m⁻¹) to its vapour ([`vapour_conductance`]).
    fn evaporation(&self, x: &Exchange, wetness: f64, resistance: f64) -> f64 {
        let deficit = x.surface_saturation - self.humidity;
        // Scaled to the flux coefficient.
        let water = vapour_conductance(
            self.density * x.moisture * x.speed,
            resistance / self.density,
            deficit,
        );
        // Dew condenses whatever the soil holds.
        water * deficit * supply(deficit, wetness)
    }
}

/// Open water with no heat store under a cell's air.
#[derive(Clone, Copy, Debug, PartialEq)]
struct OpenWater {
    /// Its temperature (K).
    temperature: f64,
    /// Sensible heat (W m⁻², upward) and evaporation (kg m⁻² s⁻¹; negative
    /// where dew forms).
    sensible: f64,
    evaporation: f64,
    /// The balance's passes, and whether it converged.
    iterations: usize,
    converged: bool,
}

/// Open water with no heat store that absorbs `absorbed` (W m⁻²) under
/// `air`, `exchange(t)` its exchange at a surface temperature `t`: the
/// temperature where the absorbed radiation balances black-body emission and
/// the turbulent loss, wetness 1 and the latent heat of vaporisation
/// ([`solve_skin_within`], no conduction, from the air's temperature, at
/// most [`OPEN_WATER_ITERATIONS`] passes), and its fluxes there. Water's
/// albedo and one saturation curve hold at every temperature: it never
/// freezes.
fn open_water(absorbed: f64, air: &CellAir, exchange: impl Fn(f64) -> Exchange) -> OpenWater {
    let solve = solve_skin_within(
        air.temperature,
        absorbed,
        air.temperature,
        0.0,
        |t| air.losses(&exchange(t), t, 1.0, 0.0, LATENT_HEAT),
        OPEN_WATER_ITERATIONS,
    );
    let t = solve.temperature;
    let x = exchange(t);
    OpenWater {
        temperature: t,
        sensible: air.sensible(&x, t),
        evaporation: air.evaporation(&x, 1.0, 0.0),
        iterations: solve.iterations,
        converged: solve.converged,
    }
}

/// The surface radiation of one cell's tiles (W m⁻²): sunlight absorbed and
/// longwave emitted, per unit area of each tile.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct TileRadiation {
    shortwave: [f64; 3],
    longwave_up: [f64; 3],
}

/// What the radiation sees of a cell's tiles.
#[derive(Clone, Copy, Debug, PartialEq)]
struct TiledSurface {
    /// Land fraction.
    fraction: f64,
    /// Share of the rest under sea ice.
    ice: f64,
    /// Each tile's albedo in each band of sunlight.
    albedo: [[f64; 2]; 3],
    /// Each tile's temperature (K).
    temperature: [f64; 3],
}

impl TileRadiation {
    /// Values in a restart row.
    const RESTART_WIDTH: usize = 6;

    /// Append the radiation to `row`, in declaration order.
    fn push_restart_row(&self, row: &mut Vec<f64>) {
        let Self {
            shortwave,
            longwave_up,
        } = self;
        row.extend(shortwave);
        row.extend(longwave_up);
    }

    /// The radiation of a row written by
    /// [`push_restart_row`](Self::push_restart_row).
    fn from_restart_row(row: &[f64]) -> Self {
        let (shortwave, longwave_up) = row.split_at(3);
        Self {
            shortwave: shortwave.try_into().expect("three tiles"),
            longwave_up: longwave_up.try_into().expect("three tiles"),
        }
    }
}

impl TiledSurface {
    /// Each tile's share of the cell.
    fn weights(&self) -> [f64; 3] {
        let sea = 1.0 - self.fraction;
        let mut w = [0.0; 3];
        w[OCEAN] = sea * (1.0 - self.ice);
        w[LAND] = self.fraction;
        w[ICE] = sea * self.ice;
        w
    }

    /// Area-weighted albedo in each band.
    fn mean_albedo(&self) -> [f64; 2] {
        let w = self.weights();
        std::array::from_fn(|b| {
            w[OCEAN] * self.albedo[OCEAN][b]
                + w[LAND] * self.albedo[LAND][b]
                + w[ICE] * self.albedo[ICE][b]
        })
    }

    /// Each tile's albedo for a direct beam at cosine `mu` in each band:
    /// open water's [`open_water_direct_albedo`], the land's and the sea
    /// ice's their own.
    fn direct_albedo(&self, mu: f64) -> [[f64; 2]; 3] {
        let mut albedo = self.albedo;
        albedo[OCEAN] = albedo[OCEAN].map(|a| open_water_direct_albedo(a, mu));
        albedo
    }

    /// Area-weighted albedo for a direct beam at cosine `mu` in each band
    /// ([`direct_albedo`](Self::direct_albedo)).
    fn mean_direct_albedo(&self, mu: f64) -> [f64; 2] {
        let w = self.weights();
        let albedo = self.direct_albedo(mu);
        std::array::from_fn(|b| {
            w[OCEAN] * albedo[OCEAN][b] + w[LAND] * albedo[LAND][b] + w[ICE] * albedo[ICE][b]
        })
    }

    /// `T⁴` of each tile, and their area-weighted mean.
    fn fourth_powers(&self) -> ([f64; 3], f64) {
        let fourth = self.temperature.map(|t| t * t * t * t);
        let w = self.weights();
        (
            fourth,
            w[OCEAN] * fourth[OCEAN] + w[LAND] * fourth[LAND] + w[ICE] * fourth[ICE],
        )
    }

    /// The single temperature whose black-body emission is the tiles' mean.
    fn radiating_temperature(&self) -> f64 {
        let w = self.weights();
        if w[OCEAN] == 1.0 {
            self.temperature[OCEAN]
        } else if w[LAND] == 1.0 {
            self.temperature[LAND]
        } else {
            self.fourth_powers().1.sqrt().sqrt()
        }
    }

    /// Divide the cell's surface `shortwave`, of which `visible` is in the
    /// visible band, and `longwave_up` between the tiles, conserving both:
    /// in each band a tile absorbs in proportion to `1 − α`, and it emits in
    /// proportion to `T⁴`.
    fn split(&self, shortwave: f64, visible: f64, longwave_up: f64) -> TileRadiation {
        let mean_albedo = self.mean_albedo();
        let share = |a: &[f64; 2], b: usize| (1.0 - a[b]) / (1.0 - mean_albedo[b]);
        let (fourth, mean) = self.fourth_powers();
        TileRadiation {
            // Written as a correction so that equal bands cost no round-off.
            shortwave: self.albedo.map(|a| {
                let infrared = share(&a, NEAR_INFRARED);
                shortwave * infrared + visible * (share(&a, VISIBLE) - infrared)
            }),
            longwave_up: fourth.map(|t| longwave_up * (t / mean)),
        }
    }

    /// [`split`](Self::split) for a sun at cosine `mu`
    /// ([`RadiationParams::sun_angle`]), with `light` the light reaching the
    /// surface in each band (diffuse `D`, the beam `B` and the beam's share
    /// `f` not yet scattered; [`crate::radiation`]'s, as the radiation
    /// absorbed it): in each band a tile absorbs `(1 − α) D + (1 − α_b) B`,
    /// `α_b = f α_direct + (1 − f) α` with `α_direct` its albedo for the beam
    /// ([`direct_albedo`](Self::direct_albedo)), scaled so that the tiles
    /// together absorb the band's share of `shortwave` exactly. The
    /// longwave is split as by [`split`](Self::split).
    fn split_beam(
        &self,
        shortwave: f64,
        visible: f64,
        longwave_up: f64,
        light: [[f64; 3]; 2],
        mu: f64,
    ) -> TileRadiation {
        let w = self.weights();
        let direct = self.direct_albedo(mu);
        let bands = [visible, shortwave - visible];
        let mut absorbed = [[0.0; 2]; 3];
        for (b, &[diffuse, beam, f]) in light.iter().enumerate() {
            let mut each = [0.0; 3];
            for (tile, e) in each.iter_mut().enumerate() {
                let a = self.albedo[tile][b];
                let a_beam = f * direct[tile][b] + (1.0 - f) * a;
                *e = (1.0 - a) * diffuse + (1.0 - a_beam) * beam;
            }
            let mean = w[OCEAN] * each[OCEAN] + w[LAND] * each[LAND] + w[ICE] * each[ICE];
            if mean > 0.0 {
                for (tile, e) in each.iter().enumerate() {
                    absorbed[tile][b] = bands[b] * (e / mean);
                }
            }
        }
        TileRadiation {
            shortwave: absorbed.map(|a| a[VISIBLE] + a[NEAR_INFRARED]),
            ..self.split(shortwave, visible, longwave_up)
        }
    }
}

/// What the top of one column's boundary layer depends on.
pub(crate) struct BoundaryColumn {
    /// Gas and gravity (m s⁻²).
    pub gas: Gas,
    /// See `gas`.
    pub gravity: f64,
    /// The profile of the layer above from its mean level down to the top,
    /// as a factor on its mean temperature ([`boundary_top_factor`]).
    pub top_factor: f64,
    /// σ of the layer's top, and its depth (m).
    pub top: f64,
    /// See `top`.
    pub depth: f64,
    /// Surface pressure (Pa).
    pub ps: f64,
    /// The layer's potential temperature (K), its specific humidity floored
    /// at zero, and that humidity as the state holds it.
    pub theta: f64,
    /// See `theta`.
    pub humidity: f64,
    /// See `theta`.
    pub layer_humidity: f64,
    /// Surface air temperature (K) and density (kg m⁻³).
    pub air: f64,
    /// See `air`.
    pub density: f64,
    /// The layer above's potential temperature (K), specific humidity and
    /// layer Exner function.
    pub theta_above: f64,
    /// See `theta_above`.
    pub humidity_above: f64,
    /// See `theta_above`.
    pub exner_above: f64,
    /// The Exner function at the layer's top, `Π(σ_top p_s)`.
    pub exner_top: f64,
    /// Surface sensible heat (W m⁻²), evaporation (kg m⁻² s⁻¹), and clouds'
    /// longwave cooling of the layer (W m⁻²).
    pub sensible: f64,
    /// See `sensible`.
    pub evaporation: f64,
    /// See `sensible`.
    pub cloud_top_cooling: f64,
    /// Whether the shallow cumulus parcel's condensation level is found
    /// inside its step ([`MoistureParams::exact_condensation_level`]).
    pub exact_condensation_level: bool,
}

/// The exchange at the top of one column's boundary layer.
pub(crate) struct BoundaryTop {
    /// The convective velocity `w*` and entrainment velocity (m s⁻¹).
    pub convective_velocity: f64,
    /// See `convective_velocity`.
    pub entrainment_velocity: f64,
    /// Whether shallow cumulus rise through the top.
    pub cumulus: bool,
    /// Density of the air at the top (kg m⁻³).
    pub density: f64,
}

/// `(σ_top / σ̄)^β`, `β = R Γ f / g` with `Γ` the `lapse_rate` (K m⁻¹) and
/// `f` the surface layer's `top_lapse_factor`: the profile of the layer
/// above the boundary layer, whose mean level is `σ̄` ([`Levels::mean_sigma`]),
/// from there down to the boundary layer's top at `σ_top`, as a factor on
/// its mean temperature. The same in every column.
pub(crate) fn boundary_top_factor(
    gas: Gas,
    gravity: f64,
    lapse_rate: f64,
    sl: &SurfaceLayerParams,
    top: f64,
    mean_sigma: f64,
) -> f64 {
    let beta = gas.gas_constant * sl.top_lapse_factor * lapse_rate / gravity;
    fms_math::pow(top / mean_sigma, beta)
}

/// Entrainment and shallow cumulus at the top of the boundary layer, as a
/// function of one column.
pub(crate) fn boundary_layer_top(c: &BoundaryColumn, sl: &SurfaceLayerParams) -> BoundaryTop {
    let (gas, g) = (c.gas, c.gravity);
    let (rd, cp) = (gas.gas_constant, gas.heat_capacity);
    let (ps, top) = (c.ps, c.top);
    // Clouds' longwave cooling of the layer drives turbulence from its top.
    let w_star = convective_velocity(
        g,
        c.depth,
        c.theta,
        c.density,
        cp,
        c.sensible,
        c.evaporation,
        c.cloud_top_cooling,
    );
    // Entrainment of the layer above, by the jump in virtual θ at the
    // boundary layer's top: the layer above extrapolated down to it along
    // the profile's lapse rate.
    let t_top = c.theta_above * c.exner_above * c.top_factor;
    let virtual_factor = |q: f64| 1.0 + 0.608 * q.max(0.0);
    let (below_factor, above_factor) = (
        virtual_factor(c.layer_humidity),
        virtual_factor(c.humidity_above),
    );
    let below = c.theta * below_factor;
    let jump = t_top / c.exner_top * above_factor - below;
    let w_e = entrainment_velocity(sl, g, c.depth, w_star, below, jump);
    // Shallow cumulus: surface air saturated by the top and still buoyant
    // there.
    let p_top = top * ps;
    let (t_parcel, q_parcel) = if c.exact_condensation_level {
        lift_exact(gas, c.air, c.humidity, ps, p_top)
    } else {
        lift(gas, c.air, c.humidity, ps, p_top)
    };
    let cumulus =
        q_parcel < c.humidity && t_parcel * (1.0 + 0.608 * q_parcel) > t_top * above_factor;
    BoundaryTop {
        convective_velocity: w_star,
        entrainment_velocity: w_e,
        cumulus,
        density: p_top / (rd * t_top),
    }
}

/// Exchange between the surface, the boundary layer and the layer above in
/// one cell: the area-weighted mean of its tiles' fluxes, and each tile's.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct SurfaceFlux {
    /// Each tile's flux; unset for a tile with no area.
    tiles: [TileFlux; 3],
    /// The land tile's skin temperature these fluxes were computed at (K).
    skin: f64,
    /// The ice tile's surface temperature they were computed at (K).
    ice_skin: f64,
    /// The surface air's temperature (K), from the bottom layer
    /// ([`surface_air`]).
    air: f64,
    /// Sensible heat (W m⁻², upward).
    sensible: f64,
    /// Evaporation (kg m⁻² s⁻¹).
    evaporation: f64,
    /// Drag on the bottom layer's wind (s⁻¹).
    drag: f64,
    /// Ascent of the bottom layer's wind up the terrain's slope, in the
    /// share the sub-grid hills lift (m s⁻¹; zero on a lee slope).
    upslope: f64,
    /// Air entrained across the boundary layer's top (kg m⁻² s⁻¹).
    entrainment: f64,
    /// Shallow cumulus mass flux out of the boundary layer (kg m⁻² s⁻¹).
    cumulus: f64,
    /// Entrainment velocity (m s⁻¹).
    entrainment_velocity: f64,
    /// The boundary layer's convective velocity `w*` (m s⁻¹).
    convective_velocity: f64,
    /// 10 m wind speed (m s⁻¹) and surface stress (N m⁻²).
    wind: f64,
    stress: f64,
    /// Water carried out of the boundary layer by entrainment and shallow
    /// cumulus (kg m⁻² s⁻¹).
    export: f64,
    /// Eastward and northward stress of the surface on the air (N m⁻²).
    stress_east: f64,
    stress_north: f64,
}

impl SurfaceFlux {
    /// Values in a restart row.
    const RESTART_WIDTH: usize = 3 * TileFlux::RESTART_WIDTH + 16;

    /// Append the fluxes to `row`, in declaration order.
    fn push_restart_row(&self, row: &mut Vec<f64>) {
        let Self {
            tiles,
            skin,
            ice_skin,
            air,
            sensible,
            evaporation,
            drag,
            upslope,
            entrainment,
            cumulus,
            entrainment_velocity,
            convective_velocity,
            wind,
            stress,
            export,
            stress_east,
            stress_north,
        } = *self;
        for tile in &tiles {
            tile.push_restart_row(row);
        }
        row.extend([
            skin,
            ice_skin,
            air,
            sensible,
            evaporation,
            drag,
            upslope,
            entrainment,
            cumulus,
            entrainment_velocity,
            convective_velocity,
            wind,
            stress,
            export,
            stress_east,
            stress_north,
        ]);
    }

    /// The fluxes of a row written by [`push_restart_row`](Self::push_restart_row).
    fn from_restart_row(row: &[f64]) -> Self {
        let (tiles, rest) = row.split_at(3 * TileFlux::RESTART_WIDTH);
        let tiles = tiles.as_chunks::<{ TileFlux::RESTART_WIDTH }>().0;
        let tiles = std::array::from_fn(|t| TileFlux::from_restart_row(&tiles[t]));
        let &[
            skin,
            ice_skin,
            air,
            sensible,
            evaporation,
            drag,
            upslope,
            entrainment,
            cumulus,
            entrainment_velocity,
            convective_velocity,
            wind,
            stress,
            export,
            stress_east,
            stress_north,
        ] = rest
        else {
            panic!("a surface flux's restart row has {} values", row.len());
        };
        Self {
            tiles,
            skin,
            ice_skin,
            air,
            sensible,
            evaporation,
            drag,
            upslope,
            entrainment,
            cumulus,
            entrainment_velocity,
            convective_velocity,
            wind,
            stress,
            export,
            stress_east,
            stress_north,
        }
    }
}

/// A prescribed sea and the values it holds from one radiation step to the
/// next.
#[derive(Debug)]
struct SeaNow {
    cycle: PrescribedSea,
    /// Each cell's sea temperature (K), not below freezing.
    temperature: Vec<f64>,
    /// Each cell's ice cover (0–1 of its ocean).
    cover: Vec<f64>,
}

/// The radiative–convective forcing of the layered model: radiation, moist
/// physics, the surface tiles, surface fluxes and boundary-layer friction. Needs
/// a moist state.
pub struct ColumnPhysics<'a> {
    params: PhysicsParams,
    gas: Gas,
    levels: Levels,
    gravity: f64,
    ops: Operators<'a>,
    planet: &'a Planet,
    /// Model time (s since t = 0).
    time: f64,
    /// Steps since the last radiation call.
    since_radiation: u32,
    /// Steps since the ocean's last transport.
    since_transport: u32,
    /// Steps since the step whose physics the held moist physics and surface
    /// fluxes are: 0 on a physics step, when the next tendency evaluation
    /// runs the moist physics.
    since_physics: u32,
    /// Built and not yet stepped: the first step's surface fluxes are
    /// computed whatever the physics interval, as the builders
    /// ([`with_relief`](Self::with_relief),
    /// [`with_prescribed_surface`](Self::with_prescribed_surface)) change
    /// what they depend on after the first were.
    unstepped: bool,
    /// Land fraction of each cell.
    land_fraction: Vec<f64>,
    /// Sub-grid spread of each cell's surface height (m).
    relief: Vec<f64>,
    /// Gradient of each cell's surface height (m per m).
    relief_slope: Vec<DVec3>,
    /// The ocean under each cell's ocean tile.
    ocean: Ocean,
    /// When the current model year ends (s).
    next_year: f64,
    /// The ocean at the start of the year being measured for a jump.
    year_start: Option<OceanSnapshot>,
    /// Model years that have ended, while jumps remain.
    years_ended: u32,
    jumps_done: u32,
    /// Heat the jumps have added to the ocean (J); not part of the budget.
    jumped: f64,
    /// Skin temperature of each cell's land tile (K).
    land_temperature: Vec<f64>,
    /// Temperature of each cell's soil store (K).
    soil_temperature: Vec<f64>,
    /// Water in each cell's soil (kg per m² of land).
    soil_water: Vec<f64>,
    /// Snow on each cell's land (kg per m² of land).
    snow: Vec<f64>,
    /// How long each cell's land has been fully covered by snow (s).
    cover_age: Vec<f64>,
    /// With [`LandParams::dry_brightening`] on, each cell's land's year's
    /// mean wetness (0–1): an exponential running mean, over one year of the
    /// planet, of the wetness its evaporation uses, followed on every step
    /// after the land's water is final; it starts at the starting soil's.
    /// It sets snow-free land's albedo ([`LandParams::bare_albedo`]), and is
    /// published, saved and loaded, only with the brightening on. Where the
    /// cell has no land it keeps its start. Unused, and left at its start,
    /// while the brightening is off.
    wetness_year: Vec<f64>,
    /// The runoff from each cell's land since the run's start, per unit area
    /// of the whole cell (kg m⁻²): every step's overflow of the soil times
    /// the land fraction. Published, saved and loaded; the physics never
    /// reads it.
    runoff_cells: Vec<f64>,
    /// Each cell's water since the run's start, per unit area of the whole
    /// cell (kg m⁻²), every step's rate times the step, from the very
    /// quantities the budget's terms are made of: precipitation (rain and
    /// snow, as [`PRECIPITATED`]'s), snowfall, and evaporation (the mean
    /// over the tiles, as [`EVAPORATED`]'s). Like `runoff_cells`, published,
    /// saved and loaded, and read by nothing in the physics.
    precipitation_cells: Vec<f64>,
    snowfall_cells: Vec<f64>,
    evaporation_cells: Vec<f64>,
    /// The evaporation of open water with no heat store at each cell with
    /// land (kg m⁻² s⁻¹ per unit area of open water; 0 where the cell has
    /// none), from the last surface fluxes ([`open_water`]): held with them.
    open_water_rate: Vec<f64>,
    /// That evaporation since the run's start (kg m⁻² per unit area of open
    /// water): every step's held rate times the step. Like `runoff_cells`,
    /// published, saved and loaded, and read by nothing in the physics.
    open_water_cells: Vec<f64>,
    /// Whether the 2 m air temperatures are diagnosed
    /// ([`with_temperature_2m`](Self::with_temperature_2m)).
    screen: bool,
    /// With `screen`, each cell's 2 m air temperatures (K) from the last
    /// surface fluxes, held with them: the tiles' mean and the land's (the
    /// cell's where it has no land) ([`cell_screen_temperatures`]). Published,
    /// saved and loaded only with `screen`; read by nothing in the physics.
    temperature_2m: Vec<[f64; 2]>,
    /// The unbroken cover that makes land an ice sheet (s).
    ice_sheet_age: f64,
    /// Last radiation call, all-sky and clear-sky, and its division between
    /// the tiles.
    radiation: Vec<Fluxes>,
    clear: Vec<Fluxes>,
    tile_radiation: Vec<TileRadiation>,
    /// Surface fluxes, from the last physics step.
    surface: Vec<SurfaceFlux>,
    /// The moist physics of the last physics step.
    moist: Vec<MoistTendency>,
    /// The surface pressure each column's moist physics ran at (Pa): its
    /// tendencies of `Θ` and `Q` are held as these times its rates, the
    /// heat and water per unit area it moved, so a column whose pressure
    /// has changed since still gets exactly what the budgets count.
    moist_ps: Vec<f64>,
    /// The stratosphere's temperature under the last radiation call's
    /// outgoing longwave, per cell (K; [`stratosphere`]).
    stratosphere: Vec<f64>,
    /// Diagnostics: the last radiation call's shortwave heating of each
    /// layer and sunlight reaching the surface, per cell (zero after loading
    /// a restart file saved without them, until the next radiation call).
    shortwave: Vec<ShortwaveSplit>,
    /// Scratch: the last tendency evaluation's layer Exner functions and
    /// those at each layer's bottom interface (`N` per cell), and its wind
    /// tendencies of the two lowest layers (per edge).
    exner: Vec<f64>,
    interface_exner: Vec<f64>,
    /// The Exner functions of the last physics step, at `moist_ps`: a step
    /// that holds it scales these to its own surface pressure.
    held_exner: Vec<f64>,
    held_interface_exner: Vec<f64>,
    du_low: Vec<f64>,
    du_up: Vec<f64>,
    heating: KineticHeating,
    /// The bound on the transport across the boundary layer's top
    /// ([`SurfaceLayerParams::top_excess`]), and scratch: the heat it moves
    /// into each column's bottom layer in the last tendency evaluation
    /// (W m⁻²; untouched while the bound is infinite).
    top: TopCorrection,
    top_heat: Vec<f64>,
    /// Scratch, with [`RadiationParams::top_interface_profile`]: the heat
    /// the transport across the top layer's base moves into each column's
    /// layer 1 (out of its top layer) beyond the dynamics', in the last
    /// tendency evaluation (W m⁻²; [`TopInterface`]). Empty while off.
    top_interface_heat: Vec<f64>,
    /// Whether the sea's temperature is held or prescribed (an infinite heat
    /// reservoir) instead of evolving.
    prescribed: bool,
    /// The sea and its ice prescribed through the year
    /// ([`with_prescribed_sea`](Self::with_prescribed_sea)), with the values
    /// held now; `None` holds the sea at its start.
    sea: Option<Box<SeaNow>>,
    /// Heat the surface has taken up since the start (J).
    uptake: f64,
    /// Kinetic energy turned to heat by the last tendency evaluation (W),
    /// and since the start (J).
    dissipation: f64,
    dissipated: f64,
    absorbed: f64,
    outgoing: f64,
    evaporated: f64,
    precipitated: f64,
    runoff: f64,
    ocean_exchange: f64,
    /// Scratch: each cell's terms of the budgets in the latest
    /// [`advance`](Forcing::advance), in the order of [`BUDGET_TERMS`].
    budget_terms: Vec<[f64; BUDGET_TERMS]>,
    /// Time spent in each phase ([`Forcing::timings`]).
    timings: Timings,
}

impl<'a> ColumnPhysics<'a> {
    /// Physics for `model` on `planet` with no land, starting at time `time`
    /// (s) from `state` with surface temperatures `surface_temperature` (K).
    ///
    /// # Panics
    /// If `state` is dry, or the spin-up has jumps with a first year or a
    /// spacing of 0.
    pub fn new(
        model: &LayeredModel<'a>,
        planet: &'a Planet,
        params: PhysicsParams,
        time: f64,
        state: &LayeredState,
        surface_temperature: Vec<f64>,
    ) -> Self {
        let no_land = vec![0.0; surface_temperature.len()];
        Self::with_land(
            model,
            planet,
            params,
            time,
            state,
            surface_temperature,
            no_land,
        )
    }

    /// As [`new`](Self::new), with land covering `land_fraction` (0–1) of
    /// each cell; both tiles, and the soil, start at `surface_temperature`.
    ///
    /// # Panics
    /// If `state` is dry, a land fraction is outside 0–1, or the spin-up has
    /// jumps with a first year or a spacing of 0.
    pub fn with_land(
        model: &LayeredModel<'a>,
        planet: &'a Planet,
        params: PhysicsParams,
        time: f64,
        state: &LayeredState,
        surface_temperature: Vec<f64>,
        land_fraction: Vec<f64>,
    ) -> Self {
        Self::build(
            model,
            planet,
            params,
            time,
            state,
            surface_temperature,
            land_fraction,
            None,
        )
    }

    /// As [`with_land`](Self::with_land), with the world saying where its
    /// land ice starts: exactly the cells of `ice_start` (one per cell) that
    /// have land start as an ice sheet, with
    /// [`ice_sheet_start_pack`](LandParams::ice_sheet_start_pack) of snow on their
    /// land and the cover of a whole sheet, and no other cell does. The
    /// temperature rule of [`with_land`](Self::with_land)
    /// ([`ice_sheet_start_temperature`](LandParams::ice_sheet_start_temperature))
    /// is not consulted. With
    /// [`ice_sheet_years`](LandParams::ice_sheet_years) infinite there are no
    /// sheets, and nothing is seeded.
    ///
    /// The mask acts on the start alone, before the first radiation, so the
    /// first calls see the sheets' surface. A run continued from a restart
    /// file takes the file's snow and cover instead, so the mask has no
    /// effect there.
    ///
    /// # Panics
    /// As [`with_land`](Self::with_land), and if `ice_start` doesn't have
    /// one value per cell.
    #[allow(clippy::too_many_arguments)] // `with_land`'s, and the mask.
    pub fn with_land_and_ice(
        model: &LayeredModel<'a>,
        planet: &'a Planet,
        params: PhysicsParams,
        time: f64,
        state: &LayeredState,
        surface_temperature: Vec<f64>,
        land_fraction: Vec<f64>,
        ice_start: &[bool],
    ) -> Self {
        Self::build(
            model,
            planet,
            params,
            time,
            state,
            surface_temperature,
            land_fraction,
            Some(ice_start),
        )
    }

    /// [`with_land`](Self::with_land), with the land ice seeded by the
    /// temperature rule (`None`) or by a mask
    /// ([`with_land_and_ice`](Self::with_land_and_ice)).
    #[allow(clippy::too_many_arguments)] // `with_land`'s, and the mask.
    fn build(
        model: &LayeredModel<'a>,
        planet: &'a Planet,
        params: PhysicsParams,
        time: f64,
        state: &LayeredState,
        surface_temperature: Vec<f64>,
        land_fraction: Vec<f64>,
        ice_start: Option<&[bool]>,
    ) -> Self {
        assert!(state.is_moist(), "column physics needs a moist state");
        let n = state.ps.len();
        assert_eq!(surface_temperature.len(), n);
        assert_eq!(land_fraction.len(), n);
        if let Some(mask) = ice_start {
            assert_eq!(mask.len(), n, "one starting-ice flag per cell");
        }
        assert!(
            land_fraction.iter().all(|f| (0.0..=1.0).contains(f)),
            "land fractions must be within 0–1"
        );
        let spin_up = params.spin_up;
        assert!(
            spin_up.jumps == 0 || (spin_up.first_year >= 1 && spin_up.every >= 1),
            "ocean jumps need a first year and a spacing of at least 1"
        );
        let ocean = Ocean::new(
            params.ocean,
            model.operators(),
            &land_fraction,
            surface_temperature.clone(),
            planet.rotation_rate(),
        );
        let mut physics = Self {
            params,
            gas: model.gas(),
            levels: model.levels().clone(),
            gravity: model.gravity(),
            ops: *model.operators(),
            planet,
            time,
            since_radiation: 0,
            since_transport: 0,
            since_physics: 0,
            unstepped: true,
            land_fraction,
            relief: vec![0.0; n],
            relief_slope: vec![DVec3::ZERO; n],
            land_temperature: surface_temperature.clone(),
            soil_temperature: surface_temperature,
            soil_water: vec![params.land.critical_water(); n],
            snow: vec![0.0; n],
            cover_age: vec![0.0; n],
            // Set from the starting soil below, once the land ice is seeded.
            wetness_year: vec![1.0; n],
            runoff_cells: vec![0.0; n],
            precipitation_cells: vec![0.0; n],
            snowfall_cells: vec![0.0; n],
            evaporation_cells: vec![0.0; n],
            open_water_rate: vec![0.0; n],
            open_water_cells: vec![0.0; n],
            screen: false,
            temperature_2m: vec![[0.0; 2]; n],
            ice_sheet_age: params.land.ice_sheet_years * planet.year_seconds(),
            ocean,
            next_year: time + planet.year_seconds(),
            year_start: None,
            years_ended: 0,
            jumps_done: 0,
            jumped: 0.0,
            radiation: vec![Fluxes::default(); n],
            clear: vec![Fluxes::default(); n],
            tile_radiation: vec![TileRadiation::default(); n],
            surface: vec![SurfaceFlux::default(); n],
            moist: vec![MoistTendency::default(); n],
            moist_ps: state.ps.clone(),
            stratosphere: vec![stratosphere(&Fluxes::default()); n],
            shortwave: vec![ShortwaveSplit::default(); n],
            exner: vec![0.0; n * model.levels().count()],
            interface_exner: vec![0.0; n * model.levels().count()],
            held_exner: vec![0.0; n * model.levels().count()],
            held_interface_exner: vec![0.0; n * model.levels().count()],
            du_low: vec![0.0; model.operators().mesh().edges().len()],
            du_up: vec![0.0; model.operators().mesh().edges().len()],
            heating: model.kinetic_heating(),
            top: TopCorrection::from_params(
                &params.surface_layer,
                params.radiation.lapse_rate,
                model.levels(),
                model.gas(),
                model.gravity(),
            ),
            top_heat: vec![0.0; n],
            top_interface_heat: if params.radiation.top_interface_profile {
                vec![0.0; n]
            } else {
                Vec::new()
            },
            prescribed: false,
            sea: None,
            uptake: 0.0,
            dissipation: 0.0,
            dissipated: 0.0,
            absorbed: 0.0,
            outgoing: 0.0,
            evaporated: 0.0,
            precipitated: 0.0,
            runoff: 0.0,
            ocean_exchange: 0.0,
            budget_terms: vec![[0.0; BUDGET_TERMS]; n],
            timings: Timings::default(),
        };
        if physics.ice_sheet_age.is_finite() {
            let land = params.land;
            for i in 0..n {
                let starts_iced = match ice_start {
                    None => physics.land_temperature[i] < land.ice_sheet_start_temperature,
                    Some(mask) => mask[i],
                };
                if physics.land_fraction[i] > 0.0 && starts_iced {
                    physics.snow[i] = land.ice_sheet_start_pack;
                    physics.cover_age[i] = physics.ice_sheet_age;
                }
            }
        }
        physics.start_wetness_year();
        // Water that starts below freezing is ice from the start.
        physics.ocean.rearrange_ice();
        // The first year is measured from here when it ends in a jump.
        if params.spin_up.ends_in_jump(1) {
            physics.year_start = Some(physics.ocean.snapshot());
        }
        // Clouds for the first radiation call; radiation (clear sky) for the
        // first convection's stratosphere temperature.
        physics.radiate(state);
        physics.update_moisture(state);
        physics.radiate(state);
        physics.update_surface_fluxes(state, None);
        physics
    }

    /// The physics with each cell's mean surface `height` (m), whose slope
    /// the wind climbs, and sub-grid spread of it `relief` (m), which rains
    /// and drags on the air crossing it.
    ///
    /// # Panics
    /// If either doesn't have one value per cell.
    pub fn with_relief(mut self, relief: Vec<f64>, height: &[f64]) -> Self {
        assert_eq!(relief.len(), self.relief.len());
        assert_eq!(height.len(), self.relief.len());
        let (mesh, geometry) = (self.ops.mesh(), self.ops.geometry());
        let mut gradient = vec![0.0; mesh.edges().len()];
        self.ops.gradient(height, &mut gradient);
        self.relief_slope = geometry.reconstruct_vectors(mesh, &gradient);
        self.relief = relief;
        self
    }

    /// The physics diagnosing the 2 m air temperature (M3 step 9), for the
    /// maps alone: on every surface-flux step, each present tile's from its
    /// skin and its exchange with the surface air
    /// ([`crate::surface_layer::screen_temperature`]), and per cell the
    /// tiles' mean, blended as their fluxes are, and the land tile's (the
    /// cell's where it has no land), published
    /// as `atm.temperature_2m` and `land.temperature_2m` and carried in
    /// restart files (`physics.temperature_2m`,
    /// `physics.land_temperature_2m`). Nothing in the physics reads them: the
    /// run is bit for bit the same with them or without. Until the next
    /// surface-flux step both are the surface air's temperature.
    pub fn with_temperature_2m(mut self) -> Self {
        self.screen = true;
        for (t, s) in self.temperature_2m.iter_mut().zip(&self.surface) {
            *t = [s.air; 2];
        }
        self
    }

    /// The physics with the surface temperature held at its starting values
    /// (fixed sea-surface temperature, as models are tuned; e.g. [`ApeSst`]):
    /// the surface becomes an infinite heat reservoir whose uptake the
    /// budget counts as stored heat. The atmosphere settles in about a month
    /// instead of the surface's years.
    ///
    /// # Panics
    /// If there is land, which always evolves.
    pub fn with_prescribed_surface(mut self) -> Self {
        assert!(
            self.land_fraction.iter().all(|f| *f == 0.0),
            "only the ocean's temperature can be prescribed"
        );
        self.prescribed = true;
        self
    }

    /// The physics with the sea's temperature and ice cover following
    /// `sea` through the year (phase: model time modulo the planet's year),
    /// as atmospheres are tuned against an observed ocean. They start at the
    /// values for this time and are updated on every radiation step, the
    /// cover where the ice is rearranged today, before the fluxes. The sea's
    /// temperature, never below the ice's freezing point, is the mixed
    /// layer's whenever the fluxes read it: no surface heat is added to the
    /// ocean, and it has no transport and no spin-up jumps. The ice is
    /// [`PrescribedSea::thickness`] thick wherever it lies; its temperatures
    /// and snow evolve as in a coupled run (so its albedo follows the
    /// model's own snow), and after each rearrangement its cover and
    /// thickness are set to the prescribed ones. Land runs as in a coupled
    /// run. The sea and its ice are a reservoir: the budget counts the heat
    /// the atmosphere gives their tiles as stored, with the land's.
    ///
    /// The physics' state (clouds, radiation, fluxes) is recomputed from
    /// `state` for the new sea, as when built.
    ///
    /// # Panics
    /// If the ocean has no ice, or `sea` has another number of cells.
    pub fn with_prescribed_sea(mut self, sea: PrescribedSea, state: &LayeredState) -> Self {
        assert!(
            self.ocean.ice_params().is_some(),
            "a prescribed sea needs sea ice"
        );
        let n = self.land_fraction.len();
        assert_eq!(
            sea.cells(),
            n,
            "the prescribed sea needs one value per cell"
        );
        self.prescribed = true;
        self.sea = Some(Box::new(SeaNow {
            cycle: sea,
            temperature: vec![0.0; n],
            cover: vec![0.0; n],
        }));
        self.follow_prescribed_sea(false);
        self.radiate(state);
        self.update_moisture(state);
        self.radiate(state);
        self.update_surface_fluxes(state, None);
        self
    }

    /// The prescribed sea's values for now, then (with `rearrange`) the ice
    /// rearranged as in a coupled run, and its cover and thickness and the
    /// mixed layer's temperature set to them. Nothing without a prescribed
    /// sea.
    fn follow_prescribed_sea(&mut self, rearrange: bool) {
        let Some(sea) = &mut self.sea else {
            return;
        };
        let year = self.planet.year_seconds();
        let phase = self.time.rem_euclid(year) / year;
        let freezing = self
            .ocean
            .ice_params()
            .expect("a prescribed sea has ice")
            .freezing;
        sea.cycle.at(phase, &mut sea.temperature, &mut sea.cover);
        for t in &mut sea.temperature {
            *t = t.max(freezing);
        }
        if rearrange {
            self.ocean.rearrange_ice();
        }
        self.ocean.prescribe_ice(&sea.cover, sea.cycle.thickness());
        self.ocean.set_mixed_temperature(&sea.temperature);
    }

    /// The prescribed sea, if the run has one.
    pub fn prescribed_sea(&self) -> Option<&PrescribedSea> {
        self.sea.as_ref().map(|s| &s.cycle)
    }

    /// Heat held by the land (J): its soil, less the fusion its snow owes.
    fn land_heat(&self) -> f64 {
        let areas = &self.ops.geometry().cell_areas;
        let r2 = self.ops.radius() * self.ops.radius();
        let land = self.params.land_heat_capacity();
        (0..areas.len())
            .map(|i| {
                let (a, f) = (areas[i], self.land_fraction[i]);
                f * (a * r2 * (land * self.soil_temperature[i] - FUSION_HEAT * self.snow[i]))
            })
            .sum::<f64>()
    }

    /// Total heat of the ocean (J).
    fn ocean_heat(&self) -> f64 {
        let areas = &self.ops.geometry().cell_areas;
        let r2 = self.ops.radius() * self.ops.radius();
        (0..areas.len())
            .map(|i| (1.0 - self.land_fraction[i]) * (areas[i] * r2 * self.ocean.heat(i)))
            .sum()
    }

    /// Fit the spin-up's clock, loaded from a restart, to this run's
    /// schedule, and return a sentence for each change; with the saved run's
    /// schedule there is none. While jumps remain a year ends on the step
    /// that reaches `next_year`, and the year in progress is measured (has
    /// `year_start`) exactly when it ends in a jump; the year-end code
    /// relies on both. Over a prescribed surface years aren't counted.
    fn reconcile_spin_up(&mut self) -> Vec<String> {
        let mut notes = Vec::new();
        if self.prescribed {
            return notes;
        }
        let spin_up = self.params.spin_up;
        let year = self.planet.year_seconds();
        let counting = self.jumps_done < spin_up.jumps;
        // A saved run that had stopped counting (no jumps left, or a
        // prescribed surface) left `next_year` behind: count the years
        // since as ended, or one would end every step until it caught up.
        if counting && self.time >= self.next_year - YEAR_TOLERANCE {
            let behind = ((self.time - (self.next_year - YEAR_TOLERANCE)) / year).floor() + 1.0;
            self.years_ended = self.years_ended.saturating_add(behind as u32);
            self.next_year += behind * year;
            // A year measured then has ended.
            let dropped = if self.year_start.take().is_some() {
                ", and the ocean it measured at the start of an earlier year is dropped"
            } else {
                ""
            };
            notes.push(format!(
                "this run's ocean spin-up has jumps left and the saved run had stopped counting \
                 years: {behind} more are counted as ended, so year {} is in progress{dropped}",
                self.years_ended + 1
            ));
        }
        let wanted = counting && spin_up.ends_in_jump(self.years_ended + 1);
        let in_progress = self.years_ended + 1;
        match (self.year_start.is_some(), wanted) {
            (true, false) => {
                self.year_start = None;
                notes.push(format!(
                    "year {in_progress} was being measured for an ocean jump that this run's \
                     schedule doesn't have: the measurement is dropped"
                ));
            }
            (false, true) => {
                if (self.time - (self.next_year - year)).abs() <= YEAR_TOLERANCE {
                    self.year_start = Some(self.ocean.snapshot());
                    notes.push(format!(
                        "this run's schedule ends year {in_progress} in an ocean jump that the saved \
                         state wasn't measuring: the restart is at the year's start, so it is measured from here"
                    ));
                } else {
                    notes.push(format!(
                        "this run's schedule ends year {in_progress} in an ocean jump that the saved \
                         state wasn't measuring: the restart is part way through the year, so that jump is skipped"
                    ));
                }
            }
            _ => {}
        }
        notes
    }

    /// A model year has ended: jump if it was measured, and start measuring
    /// the next if that ends in a jump.
    fn end_spin_up_year(&mut self) {
        let spin_up = self.params.spin_up;
        self.years_ended += 1;
        if let Some(start) = self.year_start.take() {
            debug_assert!(spin_up.ends_in_jump(self.years_ended));
            let before = self.ocean_heat();
            self.ocean
                .jump(&start, spin_up.extra_years, spin_up.limit, spin_up.layers);
            self.jumped += self.ocean_heat() - before;
            self.jumps_done += 1;
        }
        if spin_up.ends_in_jump(self.years_ended + 1) {
            self.year_start = Some(self.ocean.snapshot());
        }
    }

    /// The parameters.
    pub fn params(&self) -> &PhysicsParams {
        &self.params
    }

    /// Area-weighted mean surface temperature per cell (K).
    pub fn surface_temperature(&self) -> Vec<f64> {
        (0..self.land_fraction.len())
            .map(|i| {
                let water = self.ocean.mixed_temperature()[i];
                let sea = match self.ocean.ice_fraction(i) {
                    0.0 => water,
                    ice => (1.0 - ice) * water + ice * self.ocean.ice_temperature(i),
                };
                match self.land_fraction[i] {
                    0.0 => sea,
                    1.0 => self.land_temperature[i],
                    f => (1.0 - f) * sea + f * self.land_temperature[i],
                }
            })
            .collect()
    }

    /// Skin temperature of each cell's land tile (K); meaningless where the
    /// cell has no land.
    pub fn land_temperature(&self) -> &[f64] {
        &self.land_temperature
    }

    /// Temperature of each cell's soil store (K); meaningless where the cell
    /// has no land.
    pub fn soil_temperature(&self) -> &[f64] {
        &self.soil_temperature
    }

    /// Water in each cell's soil (kg per m² of land); meaningless where the
    /// cell has no land.
    pub fn soil_water(&self) -> &[f64] {
        &self.soil_water
    }

    /// Snow on each cell's land (kg per m² of land); meaningless where the
    /// cell has no land.
    pub fn snow(&self) -> &[f64] {
        &self.snow
    }

    /// Each cell's land's year's mean wetness (0–1), the exponential running
    /// mean that sets snow-free land's albedo under
    /// [`LandParams::dry_brightening`]; `None` while the brightening is off,
    /// when none is kept. Meaningless where the cell has no land.
    pub fn wetness_year(&self) -> Option<&[f64]> {
        self.params
            .land
            .dry_brightens()
            .then_some(&self.wetness_year[..])
    }

    /// The year's mean wetness started afresh: each cell's the wetness of
    /// its soil and snow now.
    fn start_wetness_year(&mut self) {
        let land = &self.params.land;
        for (mean, (&water, &snow)) in self
            .wetness_year
            .iter_mut()
            .zip(self.soil_water.iter().zip(&self.snow))
        {
            *mean = land.wetness(water + snow);
        }
    }

    /// Whether cell `i`'s land is an ice sheet: snow has covered it through
    /// a whole year, so no seasonal snow counts.
    fn is_ice_sheet(&self, i: usize) -> bool {
        self.cover_age[i] >= self.ice_sheet_age
    }

    /// What the radiation sees of cell `i`'s tiles.
    fn tiled_surface(&self, i: usize) -> TiledSurface {
        TiledSurface {
            fraction: self.land_fraction[i],
            ice: self.ocean.ice_fraction(i),
            albedo: [
                self.params.radiation.albedo,
                [self.params.land.surface_albedo(
                    self.snow[i],
                    self.wetness_year[i],
                    self.is_ice_sheet(i),
                ); 2],
                self.ocean.ice_albedo(i, self.params.radiation.albedo),
            ],
            temperature: [
                self.ocean.mixed_temperature()[i],
                self.land_temperature[i],
                self.ocean.ice_temperature(i),
            ],
        }
    }

    /// Times the ocean has moved heat
    /// ([`PhysicsParams::transport_interval`]).
    pub fn ocean_transports(&self) -> u64 {
        self.ocean.transports()
    }

    /// The last radiation call's fluxes per cell.
    pub fn fluxes(&self) -> &[Fluxes] {
        &self.radiation
    }

    /// The last moist physics per cell.
    pub fn moisture(&self) -> &[MoistTendency] {
        &self.moist
    }

    /// Model time (s).
    pub fn time(&self) -> f64 {
        self.time
    }

    fn setting(&self) -> Setting<'_> {
        Setting {
            params: &self.params.moisture,
            radiation: &self.params.radiation,
            gas: self.gas,
            levels: &self.levels,
            gravity: self.gravity,
        }
    }

    /// The moist physics of every column, in place; on the way, each
    /// column's Exner functions (kept for the column tendencies). Columns go
    /// [`LANES`] at a time, their convective parcels lifted side by side.
    fn update_moisture(&mut self, state: &LayeredState) {
        let n = self.levels.count();
        let mut moist = std::mem::take(&mut self.moist);
        let mut exner = std::mem::take(&mut self.exner);
        let mut interface_exner = std::mem::take(&mut self.interface_exner);
        let this = &*self;
        let setting = this.setting();
        let (sl, gas, gravity) = (&this.params.surface_layer, this.gas, this.gravity);
        let mean_sigma = this.levels.mean_sigma(gas)[n - 1];
        moist
            .par_chunks_mut(LANES)
            .zip(exner.par_chunks_mut(n * LANES))
            .zip(interface_exner.par_chunks_mut(n * LANES))
            .enumerate()
            .with_min_len(PHYSICS_COLUMNS / LANES)
            .for_each(|(chunk, ((outs, exner), bottom))| {
                let lanes = outs.len();
                let mut temperature = [[0.0; MAX_LAYERS]; LANES];
                let mut humidity = [[0.0; MAX_LAYERS]; LANES];
                let mut surface = [(0.0, 0.0, 0.0); LANES];
                for (lane, (exner, bottom)) in
                    exner.chunks_mut(n).zip(bottom.chunks_mut(n)).enumerate()
                {
                    let i = chunk * LANES + lane;
                    let ps = state.ps[i];
                    this.levels.exner_into(this.gas, ps, exner, bottom);
                    for k in 0..n {
                        let theta = state.theta_ps[k][i] / ps;
                        temperature[lane][k] = theta * exner[k];
                        humidity[lane][k] = state.q_ps[k][i] / ps;
                    }
                    // The surface air, from the bottom layer.
                    let (air, _) = surface_air(
                        sl,
                        gas,
                        gravity,
                        state.theta_ps[n - 1][i] / ps,
                        exner[n - 1],
                        mean_sigma,
                        bottom[n - 1],
                    );
                    surface[lane] = (ps, air, SaturationTable::get().humidity(air, ps));
                }
                let columns: [ColumnView; LANES] = std::array::from_fn(|lane| {
                    let i = chunk * LANES + lane.min(lanes - 1);
                    let (ps, surface_air, surface_saturation) = surface[lane];
                    ColumnView {
                        ps,
                        temperature: &temperature[lane][..n],
                        humidity: &humidity[lane][..n],
                        surface_air,
                        surface_humidity: humidity[lane][n - 1].clamp(0.0, surface_saturation),
                        surface_saturation,
                        stratosphere: this.stratosphere[i],
                        orographic_ascent: this.surface[i].upslope,
                    }
                });
                let columns = &columns[..lanes];
                let surface_q: [f64; LANES] = std::array::from_fn(|lane| {
                    columns.get(lane).map_or(0.0, |c| c.parcel_humidity())
                });
                let mut reference = [[0.0; MAX_LAYERS]; LANES];
                convective_references(
                    &setting,
                    columns,
                    &surface_q[..lanes],
                    &mut reference[..lanes],
                );
                for ((out, column), reference) in outs.iter_mut().zip(columns).zip(&reference) {
                    moist_physics_with(&setting, column, reference, out);
                }
            });
        self.moist = moist;
        self.moist_ps.copy_from_slice(&state.ps);
        self.held_exner.copy_from_slice(&exner);
        self.held_interface_exner.copy_from_slice(&interface_exner);
        self.exner = exner;
        self.interface_exner = interface_exner;
    }

    /// Each column's Exner functions on a step that holds the moist
    /// physics: those of the physics step, at `moist_ps`, scaled to these
    /// surface pressures. Every one of a column's values is proportional to
    /// `p_s^κ` ([`Levels::exner_into`]), so one factor per column does, and
    /// scaling the held values afresh each step never compounds it.
    fn update_exner(&mut self, state: &LayeredState) {
        let n = self.levels.count();
        let kappa = self.gas.kappa();
        let (ps, held_ps) = (&state.ps, &self.moist_ps);
        let (held, held_bottom) = (&self.held_exner, &self.held_interface_exner);
        let column = |i: usize, (exner, bottom): (&mut [f64], &mut [f64])| {
            let factor = fms_math::pow(ps[i] / held_ps[i], kappa);
            let base = i * n;
            for k in 0..n {
                exner[k] = held[base + k] * factor;
                bottom[k] = held_bottom[base + k] * factor;
            }
        };
        let (exner, bottom) = (&mut self.exner, &mut self.interface_exner);
        if splits(ps.len()) {
            exner
                .par_chunks_mut(n)
                .zip(bottom.par_chunks_mut(n))
                .with_min_len(SPLIT_CHUNK / n)
                .enumerate()
                .for_each(|(i, pair)| column(i, pair));
        } else {
            for (i, pair) in exner.chunks_mut(n).zip(bottom.chunks_mut(n)).enumerate() {
                column(i, pair);
            }
        }
    }

    /// The held Exner functions from `moist_ps`, as the physics step left
    /// them (for a loaded restart).
    fn rebuild_held_exner(&mut self) {
        let n = self.levels.count();
        let (levels, gas) = (&self.levels, self.gas);
        for (i, (exner, bottom)) in self
            .held_exner
            .chunks_mut(n)
            .zip(self.held_interface_exner.chunks_mut(n))
            .enumerate()
        {
            levels.exner_into(gas, self.moist_ps[i], exner, bottom);
        }
    }

    /// The surface fluxes for the coming physics step of `dt` seconds, first
    /// solving the land and ice skins' balance over it; with no `dt` the skins
    /// stay where they are. With them, the evaporation of open water at each
    /// cell with land ([`open_water`]), which has no state, so is solved with
    /// or without `dt`.
    fn update_surface_fluxes(&mut self, state: &LayeredState, dt: Option<f64>) {
        let n = self.levels.count();
        let bottom = n - 1;
        let above = bottom - 1;
        let (gas, g) = (self.gas, self.gravity);
        let (rd, cp) = (gas.gas_constant, gas.heat_capacity);
        let ds = self.levels.dsigma();
        let top = self.levels.interfaces()[bottom];
        let log_top = fms_math::ln(top);
        // The bottom layer's mean level is σ̄ p_s ([`Levels::mean_sigma`]):
        // ln(p_s / p̄) the same in every column.
        let mean_sigma = self.levels.mean_sigma(gas);
        let log_mean = -fms_math::ln(mean_sigma[bottom]);
        let top_factor = boundary_top_factor(
            gas,
            g,
            self.params.radiation.lapse_rate,
            &self.params.surface_layer,
            top,
            mean_sigma[above],
        );
        let mut surface = std::mem::take(&mut self.surface);
        let mut land_temperature = std::mem::take(&mut self.land_temperature);
        let mut open_water_rates = std::mem::take(&mut self.open_water_rate);
        let mut screens = std::mem::take(&mut self.temperature_2m);
        let this = &*self;
        let (mesh, geometry) = (this.ops.mesh(), this.ops.geometry());
        let centers = mesh.cell_centers();
        let sl = &this.params.surface_layer;
        let u_bottom = &state.u[bottom];
        surface
            .par_iter_mut()
            .zip(land_temperature.par_iter_mut())
            .zip(open_water_rates.par_iter_mut())
            .zip(screens.par_iter_mut())
            .enumerate()
            .with_min_len(PHYSICS_COLUMNS)
            .for_each(|(i, (((flux, land_skin), open_water_rate), screen))| {
                let wind_vector =
                    geometry.reconstruct_vector(mesh, i as CellId, |e| u_bottom[e as usize]);
                let (e, nn) = east_north(centers[i], wind_vector);
                let ps = state.ps[i];
                let (mut exner, mut interface_exner) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
                this.levels
                    .exner_into(gas, ps, &mut exner[..n], &mut interface_exner[..n]);
                let theta = state.theta_ps[bottom][i] / ps;
                let q = (state.q_ps[bottom][i] / ps).max(0.0);
                let surface_exner = interface_exner[bottom];
                // The surface air's temperature and potential temperature.
                let (air, air_theta) = surface_air(
                    sl,
                    gas,
                    g,
                    theta,
                    exner[bottom],
                    mean_sigma[bottom],
                    surface_exner,
                );
                // Heights of the layer's mean level and top (hypsometric).
                let t = theta * exner[bottom];
                // The surface air's specific humidity: the layer's, or its
                // relative humidity at the surface air's temperature.
                let q_air = surface_air_humidity(sl, q, t, mean_sigma[bottom] * ps, air, ps);
                let scale = rd * t / g;
                let height = scale * log_mean;
                let depth = -scale * log_top;
                let density = ps / (rd * air);
                let wind = (e * e + nn * nn).sqrt();
                let old_convective_velocity = flux.convective_velocity;
                let air_over = |ts: f64, wetness: f64| SurfaceAir {
                    wind,
                    height,
                    theta: air_theta,
                    humidity: q_air,
                    surface_temperature: ts,
                    ps,
                    surface_exner,
                    convective_velocity: old_convective_velocity,
                    gravity: g,
                    wetness,
                };
                // The exchange over a surface: the ocean's, or a fixed
                // roughness's (its logarithms the same at any temperature).
                let exchange_at =
                    |ts: f64, surface: Option<&RoughnessLogs>, wetness: f64| match surface {
                        None => exchange(sl, Surface::Ocean, &air_over(ts, wetness)),
                        Some(rough) => exchange_over(sl, rough, &air_over(ts, wetness)),
                    };
                let cell_air = CellAir {
                    temperature: air,
                    humidity: q_air,
                    density,
                    heat_capacity: cp,
                };
                // A tile's fluxes at `ts`, and with `screen` its 2 m air
                // temperature from the same exchange (read by nothing in the
                // physics). `resistance` (s m⁻¹) slows the vapour leaving the
                // surface ([`vapour_conductance`]); the 2 m temperature reads
                // the exchange of heat alone.
                let tile =
                    |ts: f64, surface: Option<&RoughnessLogs>, wetness: f64, resistance: f64| {
                        let x = exchange_at(ts, surface, wetness);
                        let momentum = x.momentum(density);
                        let flux = TileFlux {
                            sensible: cell_air.sensible(&x, ts),
                            evaporation: cell_air.evaporation(&x, wetness, resistance),
                            drag: g * momentum * x.wind_ratio / (ps * ds[bottom]),
                            wind: x.wind,
                            stress: momentum * x.wind,
                            stress_east: -momentum * x.wind_ratio * e,
                            stress_north: -momentum * x.wind_ratio * nn,
                        };
                        let screen = if this.screen {
                            screen_temperature(ts, air, &x, g, cp)
                        } else {
                            0.0
                        };
                        (flux, screen)
                    };
                // A surface's turbulent heat loss at `t`, and its slope.
                // Exchange coefficients are frozen in the slope only.
                // The same `resistance` as [`tile`]'s, its conductance's own
                // dependence on `t` frozen in the slope too.
                let losses = |t: f64,
                              surface: Option<&RoughnessLogs>,
                              wetness: f64,
                              resistance: f64,
                              latent: f64| {
                    let x = exchange_at(t, surface, wetness);
                    cell_air.losses(&x, t, wetness, resistance, latent)
                };
                let fraction = this.land_fraction[i];
                let mut tiles = [TileFlux::default(); 3];
                let mut screen_tiles = [0.0; 3];
                if fraction < 1.0 {
                    (tiles[OCEAN], screen_tiles[OCEAN]) =
                        tile(this.ocean.mixed_temperature()[i], None, 1.0, 0.0);
                }
                let mut skin = *land_skin;
                if fraction > 0.0 {
                    let rough = RoughnessLogs::rough(
                        this.params.land.surface_roughness(this.is_ice_sheet(i)),
                        height,
                    );
                    let rough = Some(&rough);
                    let snow = this.snow[i];
                    let wetness = this.params.land.wetness(this.soil_water[i] + snow);
                    let resistance = this.params.land.vapour_resistance(snow);
                    if let Some(dt) = dt {
                        let absorbed =
                            this.tile_radiation[i].shortwave[LAND] + this.radiation[i].surface_down;
                        // Evaporating snow also pays for its melting.
                        let latent = LATENT_HEAT + if snow > 0.0 { FUSION_HEAT } else { 0.0 };
                        skin = solve_skin(
                            skin,
                            absorbed,
                            this.soil_temperature[i],
                            this.params.land.step_conductance(dt),
                            |t| losses(t, rough, wetness, resistance, latent),
                        );
                        if snow > 0.0 {
                            skin = skin.min(MELTING_POINT);
                        }
                    }
                    (tiles[LAND], screen_tiles[LAND]) = tile(skin, rough, wetness, resistance);
                }
                // What open water with no heat store would evaporate here,
                // with the ocean tile's albedo and exchange: read by nothing
                // in the physics.
                *open_water_rate = if fraction > 0.0 {
                    let absorbed =
                        this.tile_radiation[i].shortwave[OCEAN] + this.radiation[i].surface_down;
                    open_water(absorbed, &cell_air, |t| exchange_at(t, None, 1.0)).evaporation
                } else {
                    0.0
                };
                let ice = this.ocean.ice_fraction(i);
                let mut ice_skin = this.ocean.ice_temperature(i);
                if ice > 0.0 {
                    let p = this.ocean.ice_params().expect("ice needs parameters");
                    let rough = RoughnessLogs::rough(p.roughness, height);
                    let rough = Some(&rough);
                    if let Some(dt) = dt {
                        let (conductance, interior) = this.ocean.ice_balance(i, dt);
                        let absorbed =
                            this.tile_radiation[i].shortwave[ICE] + this.radiation[i].surface_down;
                        let latent = LATENT_HEAT + FUSION_HEAT;
                        ice_skin = solve_skin(ice_skin, absorbed, interior, conductance, |t| {
                            losses(t, rough, 1.0, 0.0, latent)
                        })
                        .min(p.melting);
                    }
                    (tiles[ICE], screen_tiles[ICE]) = tile(ice_skin, rough, 1.0, 0.0);
                }
                let sea = TileFlux::blend(tiles[OCEAN], tiles[ICE], ice);
                let mean = TileFlux::blend(sea, tiles[LAND], fraction);
                if this.screen {
                    *screen = cell_screen_temperatures(screen_tiles, ice, fraction);
                }
                let hills = &this.params.orography;
                let hill_drag = (g * density * hills.drag * this.relief[i] / hills.hill_spacing
                    * wind
                    / (ps * ds[bottom]))
                    .min(hills.max_drag_rate);
                let (sensible, evaporation) = (mean.sensible, mean.evaporation);
                // Clouds' longwave cooling of the layer drives turbulence
                // from its top.
                let cloud_top_cooling =
                    this.clear[i].layers[bottom] - this.radiation[i].layers[bottom];
                let layer_top = boundary_layer_top(
                    &BoundaryColumn {
                        gas,
                        gravity: g,
                        top_factor,
                        top,
                        depth,
                        ps,
                        theta,
                        humidity: q,
                        layer_humidity: state.q_ps[bottom][i] / ps,
                        air,
                        density,
                        theta_above: state.theta_ps[above][i] / ps,
                        humidity_above: state.q_ps[above][i] / ps,
                        exner_above: exner[above],
                        exner_top: interface_exner[above],
                        sensible,
                        evaporation,
                        cloud_top_cooling,
                        exact_condensation_level: this.params.moisture.exact_condensation_level,
                    },
                    sl,
                );
                let (w_star, w_e, cumulus, density_top) = (
                    layer_top.convective_velocity,
                    layer_top.entrainment_velocity,
                    layer_top.cumulus,
                    layer_top.density,
                );
                let exchanged = density_top * w_e
                    + if cumulus {
                        sl.cumulus * density_top * w_star
                    } else {
                        0.0
                    };
                *flux = SurfaceFlux {
                    tiles,
                    skin,
                    ice_skin,
                    air,
                    sensible,
                    evaporation,
                    drag: mean.drag + hill_drag,
                    upslope: hills.rain_efficiency
                        * (this.relief[i] / hills.full_relief).min(1.0)
                        * wind_vector.dot(this.relief_slope[i]).max(0.0),
                    entrainment: density_top * w_e,
                    cumulus: if cumulus {
                        sl.cumulus * density_top * w_star
                    } else {
                        0.0
                    },
                    entrainment_velocity: w_e,
                    convective_velocity: w_star,
                    wind: mean.wind,
                    stress: mean.stress,
                    export: if sl.top_profile {
                        // What comes down in exchange is the layer above's
                        // air at the top.
                        let entrained = this.top.entrained_humidity(
                            state.theta_ps[above][i] / ps,
                            state.q_ps[above][i] / ps,
                            this.moist[i].relative_humidity[above],
                            interface_exner[above],
                            top * ps,
                        );
                        exchanged * (state.q_ps[bottom][i] / ps - entrained)
                    } else {
                        exchanged * (state.q_ps[bottom][i] - state.q_ps[above][i]) / ps
                    },
                    stress_east: mean.stress_east,
                    stress_north: mean.stress_north,
                };
                if fraction > 0.0 {
                    *land_skin = skin;
                }
            });
        self.surface = surface;
        self.land_temperature = land_temperature;
        self.open_water_rate = open_water_rates;
        self.temperature_2m = screens;
    }

    /// Radiation for the interval starting now, with sunlight averaged over
    /// it, all-sky and clear-sky.
    fn radiate(&mut self, state: &LayeredState) {
        const SAMPLES: usize = 6;
        let h = self.params.radiation_interval / SAMPLES as f64;
        let sunlight: [Sunlight; SAMPLES] =
            std::array::from_fn(|j| self.planet.sunlight(self.time + (j as f64 + 0.5) * h));
        let mut all = std::mem::take(&mut self.radiation);
        let mut clear = std::mem::take(&mut self.clear);
        let mut tiles = std::mem::take(&mut self.tile_radiation);
        let mut strato = std::mem::take(&mut self.stratosphere);
        let mut split = std::mem::take(&mut self.shortwave);
        let this = &*self;
        let centers = this.ops.mesh().cell_centers();
        let (params, gas, gravity) = (&this.params, this.gas, this.gravity);
        let levels = &this.levels;
        let layers = levels.count();
        let clouds = &params.moisture.clouds;
        all.par_iter_mut()
            .zip(clear.par_iter_mut())
            .zip(tiles.par_iter_mut())
            .zip(strato.par_iter_mut())
            .zip(split.par_iter_mut())
            .enumerate()
            .with_min_len(PHYSICS_COLUMNS)
            .for_each_init(
                RadiationScratch::new,
                |scratch, (i, ((((all, clear), tiles), strato), split))| {
                    // Sunlight averaged over the interval, and the
                    // insolation-weighted mean cosine of the sun.
                    let mut insolation = 0.0;
                    let (mut weighted, mut total) = (0.0, 0.0);
                    for sun in &sunlight {
                        let s = sun.at(centers[i]);
                        insolation += s / SAMPLES as f64;
                        weighted += s * centers[i].dot(sun.direction).max(0.0);
                        total += s;
                    }
                    let sun_cosine = if total > 0.0 { weighted / total } else { 0.5 };
                    let ps = state.ps[i];
                    let surface = this.tiled_surface(i);
                    let radiation = RadiationParams {
                        albedo: surface.mean_albedo(),
                        ..params.radiation
                    };
                    let direct_albedo = if radiation.sun_angle {
                        surface.mean_direct_albedo(sun_cosine)
                    } else {
                        radiation.albedo
                    };
                    let cover = this.moist[i].clouds;
                    let (mut theta, mut q) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
                    for k in 0..layers {
                        theta[k] = state.theta_ps[k][i] / ps;
                        q[k] = state.q_ps[k][i] / ps;
                    }
                    let sheets: [Cloud; 2] = std::array::from_fn(|c| Cloud {
                        sigma: clouds.sigma[c],
                        reflectance: cover[c] * clouds.albedo[c],
                        emissivity: cover[c] * clouds.emissivity[c],
                        albedo: clouds.albedo[c],
                        // The high sheet only.
                        anvil_temperature: if c == 0 {
                            clouds.anvil_temperature
                        } else {
                            0.0
                        },
                    });
                    let column = Column {
                        ps,
                        surface_temperature: surface.radiating_temperature(),
                        theta: &theta[..layers],
                        levels,
                        gravity,
                        insolation,
                        co2: params.co2,
                        humidity: Humidity::Layers(&q[..layers]),
                        clouds: &sheets,
                        sun_cosine,
                        direct_albedo,
                    };
                    sky_fluxes_into(&radiation, gas, &column, scratch, all, clear);
                    *tiles = if radiation.sun_angle {
                        surface.split_beam(
                            all.surface_shortwave,
                            all.surface_visible,
                            all.surface_up,
                            scratch.surface_light(),
                            sun_cosine,
                        )
                    } else {
                        surface.split(all.surface_shortwave, all.surface_visible, all.surface_up)
                    };
                    *strato = stratosphere(all);
                    *split = scratch.shortwave_split();
                },
            );
        self.radiation = all;
        self.clear = clear;
        self.tile_radiation = tiles;
        self.stratosphere = strato;
        self.shortwave = split;
        self.since_radiation = 0;
    }
}

impl Forcing for ColumnPhysics<'_> {
    fn add_tendency(&mut self, state: &LayeredState, out: &mut LayeredState) {
        assert!(
            state.is_moist() && out.is_moist(),
            "column physics needs a moist state"
        );
        let mut clock = Stopwatch::start();
        if self.since_physics == 0 {
            self.update_moisture(state);
            self.timings.add(Phase::Moisture, clock.lap());
        } else {
            // The moist physics is held; the tendencies need these surface
            // pressures' Exner functions (timed with them).
            self.update_exner(state);
        }
        let (gas, gravity) = (self.gas, self.gravity);
        let levels = &self.levels;
        let n = levels.count();
        let lowest = n - 1;
        let above = lowest - 1;
        let ds = levels.dsigma();
        // The Exner functions of these surface pressures.
        let (exner, interface_exner) = (&self.exner, &self.interface_exner);
        let (radiation, surface, moist) = (&self.radiation, &self.surface, &self.moist);
        let moist_ps = &self.moist_ps;
        let (tiles, land, skin) = (
            &self.tile_radiation,
            &self.land_fraction,
            &self.land_temperature,
        );
        let ocean = &self.ocean;
        // The heat the transport across the boundary layer's top moves
        // beyond the dynamics', from this state.
        let correcting = self.top.is_active();
        if correcting {
            let (top, ops) = (&self.top, &self.ops);
            self.top_heat
                .par_iter_mut()
                .with_min_len(TENDENCY_COLUMNS)
                .enumerate()
                .for_each(|(i, h)| *h = top.heat(ops, state, i, exner[i * n + lowest]));
        }
        // And, with `radiation.top_interface_profile`, the heat the
        // transport across the top layer's base moves beyond the dynamics'.
        let interfacing = self.params.radiation.top_interface_profile;
        if interfacing {
            let interface = TopInterface::new(&self.params.radiation, gas, levels, gravity);
            let ops = &self.ops;
            self.top_interface_heat
                .par_iter_mut()
                .with_min_len(TENDENCY_COLUMNS)
                .enumerate()
                .for_each(|(i, h)| {
                    let column = i * n..(i + 1) * n;
                    *h = top_interface_heat(
                        &interface,
                        ops,
                        state,
                        (&exner[column.clone()], &interface_exner[column]),
                        i,
                    );
                });
        }
        let top_heat = &self.top_heat;
        let top_interface_heat = &self.top_interface_heat;
        let top = &self.top;
        let sigma_top = levels.interfaces()[lowest];
        for_each_column(&mut out.theta_ps, &mut out.q_ps, &|i, k, dt, dq| {
            let ps = state.ps[i];
            let e = exner[i * n + k];
            let m = &moist[i];
            let s = &surface[i];
            // The moist physics' heat and water per unit area, as it moved
            // them at its own surface pressure.
            let held_ps = moist_ps[i];
            let mut heating = radiation[i].layers[k];
            let mut water = held_ps * m.humidity[k];
            if k == lowest || k == above {
                // Entrainment: dry static energy `c_p Π θ + gz` and water
                // mixed across the boundary layer's top.
                let theta = |k: usize| state.theta_ps[k][i] / ps;
                let q = |k: usize| state.q_ps[k][i] / ps;
                // At the top: the bottom of the layer above (the layer's
                // mean air without `top_profile`).
                let (heat, moisture) = top.exchange(
                    (s.entrainment, s.cumulus),
                    interface_exner[i * n + above],
                    sigma_top * ps,
                    (theta(above), q(above)),
                    (theta(lowest), q(lowest)),
                    || m.relative_humidity[above],
                );
                if k == lowest {
                    heating += s.sensible + heat;
                    // What the land emits beyond what the last radiation
                    // call counted.
                    if land[i] > 0.0 {
                        heating += land[i] * (black_body(skin[i]) - tiles[i].longwave_up[LAND]);
                    }
                    let ice = (1.0 - land[i]) * ocean.ice_fraction(i);
                    if ice > 0.0 {
                        heating += ice * (black_body(s.ice_skin) - tiles[i].longwave_up[ICE]);
                    }
                    if correcting {
                        heating += top_heat[i];
                    }
                    water += gravity * s.evaporation / ds[k] + moisture / ds[k];
                } else {
                    heating -= heat;
                    if correcting {
                        heating -= top_heat[i];
                    }
                    water -= moisture / ds[k];
                }
            }
            if interfacing {
                // Into layer 1, out of the top layer. With two or three
                // layers one of them is also one the bound above heats: the
                // two heats just add.
                if k == 1 {
                    heating += top_interface_heat[i];
                } else if k == 0 {
                    heating -= top_interface_heat[i];
                }
            }
            *dt += theta_tendency(gas, gravity, ds[k], e, heating) + held_ps * m.temperature[k] / e;
            *dq += water;
        });
        // Surface drag on the boundary layer's wind and entrainment of the
        // layer above's momentum; the kinetic energy they remove heats the
        // boundary layer.
        let edges = self.ops.mesh().edges();
        let (u_low, u_up) = (&state.u[lowest], &state.u[above]);
        let mut du_low = std::mem::take(&mut self.du_low);
        let mut du_up = std::mem::take(&mut self.du_up);
        {
            // The tendencies, and the same added to the two layers' own.
            let (upper, lower) = out.u.split_at_mut(lowest);
            let (out_up, out_low) = (&mut upper[above], &mut lower[0]);
            let edge =
                |e: usize, dl: &mut f64, du: &mut f64, out_low: &mut f64, out_up: &mut f64| {
                    let [a, b] = edges[e].cells.map(|c| c as usize);
                    let drag = 0.5 * (surface[a].drag + surface[b].drag);
                    let exchange = |s: &SurfaceFlux| s.entrainment + s.cumulus;
                    let mixing = 0.5 * (exchange(&surface[a]) + exchange(&surface[b])) * gravity
                        / (0.5 * (state.ps[a] + state.ps[b]));
                    let shear = u_up[e] - u_low[e];
                    *dl = -drag * u_low[e] + mixing * shear / ds[lowest];
                    *du = -mixing * shear / ds[above];
                    *out_low += *dl;
                    *out_up += *du;
                };
            if splits(edges.len()) {
                (
                    du_low.par_iter_mut(),
                    du_up.par_iter_mut(),
                    out_low.par_iter_mut(),
                    out_up.par_iter_mut(),
                )
                    .into_par_iter()
                    .with_min_len(SPLIT_CHUNK)
                    .enumerate()
                    .for_each(|(e, (dl, du, ol, ou))| edge(e, dl, du, ol, ou));
            } else {
                for (e, (((dl, du), ol), ou)) in du_low
                    .iter_mut()
                    .zip(du_up.iter_mut())
                    .zip(out_low.iter_mut())
                    .zip(out_up.iter_mut())
                    .enumerate()
                {
                    edge(e, dl, du, ol, ou);
                }
            }
        }
        let heating = &self.heating;
        let ops = &self.ops;
        let from = [
            (lowest, &u_low[..], &du_low[..]),
            (above, &u_up[..], &du_up[..]),
        ];
        heating.add_each_with_exner(
            exner,
            ops,
            &state.ps,
            from,
            lowest,
            &mut out.theta_ps[lowest],
        );
        let [low, up] = heating.rates(ops, &state.ps, gravity, from);
        self.dissipation = -(low + up);
        self.du_low = du_low;
        self.du_up = du_up;
        self.timings.add(Phase::ColumnTendencies, clock.lap());
    }

    fn advance(&mut self, state: &LayeredState, dt: f64) {
        // Laps partition the call: a phase that doesn't run leaves its
        // moment to the next.
        let mut clock = Stopwatch::start();
        let mut surface_timed = false;
        // The surface and the budgets use the same stored fluxes and
        // precipitation the atmosphere was given.
        let areas = &self.ops.geometry().cell_areas;
        let r2 = self.ops.radius() * self.ops.radius();
        let land_capacity = self.params.land_heat_capacity();
        let (radiation, surface, moist) = (&self.radiation, &self.surface, &self.moist);
        let (tiles, land) = (&self.tile_radiation, &self.land_fraction);
        let skin = &self.land_temperature;
        let net = |i: usize, tile: usize| {
            let flux = surface[i].tiles[tile];
            let emitted = match tile {
                LAND => black_body(skin[i]),
                ICE => black_body(surface[i].ice_skin),
                _ => tiles[i].longwave_up[tile],
            };
            // Snow landing on open water melts at once; on land and ice
            // it's a pack. Ice that evaporates pays for its thawing first.
            let fusion = match tile {
                OCEAN => FUSION_HEAT * moist[i].snow,
                ICE => FUSION_HEAT * flux.evaporation.max(0.0),
                _ => 0.0,
            };
            tiles[i].shortwave[tile] + radiation[i].surface_down
                - emitted
                - flux.sensible
                - LATENT_HEAT * flux.evaporation
                - fusion
        };
        if let Some(sea) = &self.sea {
            // What the atmosphere gives the sea's open water and its ice; on
            // the ice, the fusion paid for what sublimates comes back to it
            // (as in `step_ice`), and the snow landing owes its fusion.
            let ocean = &self.ocean;
            let uptake: f64 = (0..areas.len())
                .map(|i| {
                    let f = land[i];
                    if f >= 1.0 {
                        return 0.0;
                    }
                    let c = ocean.ice_fraction(i);
                    let mut sea = (1.0 - c) * net(i, OCEAN);
                    if c > 0.0 {
                        let sublimation = FUSION_HEAT * surface[i].tiles[ICE].evaporation.max(0.0);
                        sea += c * (net(i, ICE) + sublimation - FUSION_HEAT * moist[i].snow);
                    }
                    areas[i] * (1.0 - f) * sea
                })
                .sum();
            self.uptake += dt * r2 * uptake;
            // The ice's temperatures and snow evolve; the heat it takes from
            // the water is the reservoir's.
            self.ocean.step_ice(dt, |i| IceForcing {
                net: net(i, ICE),
                skin: surface[i].ice_skin,
                stress: surface[i].tiles[OCEAN].stress,
                sublimation: FUSION_HEAT * surface[i].tiles[ICE].evaporation.max(0.0),
                snowfall: moist[i].snow,
            });
            self.ocean.set_mixed_temperature(&sea.temperature);
        } else if self.prescribed {
            let uptake: f64 = (0..areas.len()).map(|i| areas[i] * net(i, OCEAN)).sum();
            self.uptake += dt * r2 * uptake;
        } else {
            self.ocean.add_surface_heat(dt, |i| net(i, OCEAN));
            self.ocean.step_ice(dt, |i| IceForcing {
                net: net(i, ICE),
                skin: surface[i].ice_skin,
                stress: surface[i].tiles[OCEAN].stress,
                sublimation: FUSION_HEAT * surface[i].tiles[ICE].evaporation.max(0.0),
                snowfall: moist[i].snow,
            });
            // The open water's stress on the air, turned round.
            self.ocean.set_wind_stress(|i| {
                let water = &surface[i].tiles[OCEAN];
                [-water.stress_east, -water.stress_north]
            });
            self.since_transport += 1;
            let every = (self.params.transport_interval / dt).round().max(1.0) as u32;
            if self.since_transport >= every {
                self.timings.add(Phase::OceanSurface, clock.lap());
                surface_timed = true;
                self.ocean.transport(f64::from(self.since_transport) * dt);
                self.since_transport = 0;
                self.timings.add(Phase::OceanTransport, clock.lap());
            }
        }
        if !surface_timed {
            self.timings.add(Phase::OceanSurface, clock.lap());
        }
        // Per cell, side by side on a grid whose loops are split: the land's
        // snow, cover, soil, and runoff and open water's evaporation since
        // the start; the cell's precipitation, snowfall and evaporation since
        // the start; and the cell's terms of the budgets (zero where it has
        // none), which are then added up in order, as one pass over the cells
        // would.
        let (ocean, land_params) = (&self.ocean, &self.params.land);
        let open_water_rate = &self.open_water_rate;
        let cell = |i: usize,
                    snow: &mut f64,
                    cover_age: &mut f64,
                    soil_temperature: &mut f64,
                    soil_water: &mut f64,
                    totals: Totals| {
            let Totals {
                runoff: runoff_total,
                open_water: open_water_total,
                precipitation: precipitation_total,
                snowfall: snowfall_total,
                evaporation: evaporation_total,
            } = totals;
            let a = areas[i];
            let (f, falling) = (land[i], moist[i].rain + moist[i].snow);
            let mut terms = [0.0; BUDGET_TERMS];
            if f < 1.0 {
                let ice = ocean.ice_fraction(i);
                let evaporation = if ice > 0.0 {
                    (1.0 - ice) * surface[i].tiles[OCEAN].evaporation
                        + ice * surface[i].tiles[ICE].evaporation
                } else {
                    surface[i].tiles[OCEAN].evaporation
                };
                terms[OCEAN_EXCHANGE] = a * (1.0 - f) * (evaporation - falling);
            }
            if f > 0.0 {
                let evaporation = surface[i].tiles[LAND].evaporation;
                let pack = *snow + dt * moist[i].snow;
                // Evaporation takes the snow first, which costs its fusion.
                let sublimated = (dt * evaporation).clamp(0.0, pack);
                let mut heat = net(i, LAND) - FUSION_HEAT * sublimated / dt;
                // A skin held at freezing: what the balance leaves after
                // conduction into the soil melts the snow.
                let melted = if skin[i] == MELTING_POINT {
                    let conducted =
                        land_params.step_conductance(dt) * (skin[i] - *soil_temperature);
                    snow_melted(pack - sublimated, heat - conducted, dt)
                } else {
                    0.0
                };
                heat -= FUSION_HEAT * melted / dt;
                *snow = pack - sublimated - melted;
                *cover_age = land_params.cover_age(*cover_age, *snow, dt);
                *soil_temperature += dt * heat / land_capacity;
                let gain = dt * (moist[i].rain - evaporation) + sublimated + melted;
                let (water, overflow) = land_params.fill(*soil_water, gain);
                *soil_water = water;
                terms[RUNOFF] = a * f * overflow;
                *runoff_total += f * overflow;
                *open_water_total += dt * open_water_rate[i];
            }
            terms[ABSORBED] = a * radiation[i].absorbed;
            terms[OUTGOING] = a * radiation[i].outgoing;
            // The cell's totals since the start, from the very rates these
            // two terms are made of.
            let (evaporation, precipitation) =
                (surface[i].evaporation, moist[i].rain + moist[i].snow);
            terms[EVAPORATED] = a * evaporation;
            terms[PRECIPITATED] = a * precipitation;
            *precipitation_total += dt * precipitation;
            *snowfall_total += dt * moist[i].snow;
            *evaporation_total += dt * evaporation;
            terms
        };
        let terms = &mut self.budget_terms;
        let (snow, cover_age) = (&mut self.snow, &mut self.cover_age);
        let (soil_temperature, soil_water) = (&mut self.soil_temperature, &mut self.soil_water);
        let (runoff_cells, open_water_cells) = (&mut self.runoff_cells, &mut self.open_water_cells);
        let (precipitation_cells, snowfall_cells, evaporation_cells) = (
            &mut self.precipitation_cells,
            &mut self.snowfall_cells,
            &mut self.evaporation_cells,
        );
        if splits(terms.len()) {
            (
                terms.par_iter_mut(),
                snow.par_iter_mut(),
                cover_age.par_iter_mut(),
                soil_temperature.par_iter_mut(),
                soil_water.par_iter_mut(),
                runoff_cells.par_iter_mut(),
                open_water_cells.par_iter_mut(),
                precipitation_cells.par_iter_mut(),
                snowfall_cells.par_iter_mut(),
                evaporation_cells.par_iter_mut(),
            )
                .into_par_iter()
                .with_min_len(SPLIT_CHUNK)
                .enumerate()
                .for_each(|(i, (terms, snow, age, t, w, r, o, p, s, e))| {
                    let totals = Totals {
                        runoff: r,
                        open_water: o,
                        precipitation: p,
                        snowfall: s,
                        evaporation: e,
                    };
                    *terms = cell(i, snow, age, t, w, totals);
                });
        } else {
            for (i, terms) in terms.iter_mut().enumerate() {
                let totals = Totals {
                    runoff: &mut runoff_cells[i],
                    open_water: &mut open_water_cells[i],
                    precipitation: &mut precipitation_cells[i],
                    snowfall: &mut snowfall_cells[i],
                    evaporation: &mut evaporation_cells[i],
                };
                *terms = cell(
                    i,
                    &mut snow[i],
                    &mut cover_age[i],
                    &mut soil_temperature[i],
                    &mut soil_water[i],
                    totals,
                );
            }
        }
        // With the dry brightening, each cell's land's year's mean wetness
        // follows the wetness its soil and snow are left with, the factor
        // the same for every cell.
        if land_params.dry_brightens() {
            let factor = year_mean_factor(dt, self.planet.year_seconds());
            let (soil_water, snow) = (&self.soil_water, &self.snow);
            let follow = |(i, mean): (usize, &mut f64)| {
                if land[i] > 0.0 {
                    *mean = land_params.year_mean_wetness(*mean, soil_water[i] + snow[i], factor);
                }
            };
            if splits(self.wetness_year.len()) {
                self.wetness_year
                    .par_iter_mut()
                    .with_min_len(SPLIT_CHUNK)
                    .enumerate()
                    .for_each(follow);
            } else {
                self.wetness_year.iter_mut().enumerate().for_each(follow);
            }
        }
        let mut totals = [0.0; BUDGET_TERMS];
        for terms in &self.budget_terms {
            for (total, term) in totals.iter_mut().zip(terms) {
                *total += term;
            }
        }
        let [
            ocean_exchange,
            runoff,
            absorbed,
            outgoing,
            evaporated,
            precipitated,
        ] = totals;
        self.absorbed += dt * r2 * absorbed;
        self.outgoing += dt * r2 * outgoing;
        self.evaporated += dt * r2 * evaporated;
        self.precipitated += dt * r2 * precipitated;
        self.runoff += r2 * runoff;
        self.ocean_exchange += dt * r2 * ocean_exchange;
        self.dissipated += dt * self.dissipation;
        self.time += dt;
        self.timings.add(Phase::LandAndBudgets, clock.lap());
        if self.jumps_done < self.params.spin_up.jumps
            && !self.prescribed
            && self.time >= self.next_year - YEAR_TOLERANCE
        {
            self.next_year += self.planet.year_seconds();
            self.end_spin_up_year();
            self.timings.add(Phase::SpinUpJump, clock.lap());
        }
        // Counted in steps: model time summed over a long run drifts by
        // more than any fixed tolerance.
        self.since_radiation += 1;
        let every = steps_in(self.params.radiation_interval, dt);
        let radiating = self.since_radiation >= every;
        // The physics runs on the steps that divide the radiation's cycle
        // into its own: always with radiation, which rearranges the ice the
        // held fluxes were divided by and needs the latest clouds.
        let physics_steps = self.params.physics_steps(dt);
        let physics =
            radiating || self.unstepped || self.since_radiation.is_multiple_of(physics_steps);
        self.unstepped = false;
        self.since_physics = if physics {
            0
        } else {
            self.since_physics.saturating_add(1)
        };
        if radiating && self.sea.is_some() {
            // The prescribed values for now, the ice's cover with them, before
            // the fluxes as below.
            self.follow_prescribed_sea(true);
            self.timings.add(Phase::SeaIceRearrangement, clock.lap());
        } else if radiating && !self.prescribed {
            // Before the fluxes, so they and the next sunlight see the same
            // ice.
            self.ocean.rearrange_ice();
            self.timings.add(Phase::SeaIceRearrangement, clock.lap());
        }
        if physics {
            // The skins are solved for the whole physics step they hold for
            // (a sea held at its start has neither land nor ice).
            let solve = Some(f64::from(physics_steps) * dt);
            self.update_surface_fluxes(state, solve);
            self.timings.add(Phase::SurfaceFluxes, clock.lap());
        }
        if radiating {
            self.radiate(state);
            self.timings.add(Phase::Radiation, clock.lap());
        }
    }

    fn save_restart(&self, out: &mut Restart) {
        let Self {
            // Settings, and what is built from them, the mesh, the planet,
            // the land and the terrain; the intervals are saved to compare.
            params,
            gas: _,
            levels,
            gravity: _,
            ops: _,
            planet: _,
            relief: _,
            relief_slope: _,
            ice_sheet_age: _,
            prescribed: _,
            // From the prescribed sea's file and the time; the values held
            // now are the ocean's mixed layer, restored from it on loading.
            sea: _,
            top: _,
            // Scratch: its Exner functions are refilled before every use.
            heating: _,
            // Recomputed from the state in every tendency evaluation.
            top_heat: _,
            top_interface_heat: _,
            exner: _,
            interface_exner: _,
            // Rebuilt from `moist_ps` on loading.
            held_exner: _,
            held_interface_exner: _,
            du_low: _,
            du_up: _,
            budget_terms: _,
            // Made from the radiation.
            stratosphere: _,
            // This process's own timings.
            timings: _,
            // Only before the first step, which a restart comes after.
            unstepped: _,
            // A setting, saved to check: state from other land doesn't fit.
            land_fraction,
            time,
            since_radiation,
            since_transport,
            since_physics,
            ocean,
            next_year,
            year_start,
            years_ended,
            jumps_done,
            jumped,
            land_temperature,
            soil_temperature,
            soil_water,
            snow,
            cover_age,
            wetness_year,
            runoff_cells,
            precipitation_cells,
            snowfall_cells,
            evaporation_cells,
            open_water_rate,
            open_water_cells,
            screen,
            temperature_2m,
            radiation,
            clear,
            tile_radiation,
            surface,
            moist,
            moist_ps,
            shortwave,
            uptake,
            dissipation,
            dissipated,
            absorbed,
            outgoing,
            evaporated,
            precipitated,
            runoff,
            ocean_exchange,
        } = self;
        let layers = levels.count();
        out.put(LAND_FRACTION, land_fraction);
        out.put(
            INTERVALS,
            &[
                params.radiation_interval,
                params.transport_interval,
                params.physics_interval,
            ],
        );
        out.put(
            CLOCK,
            &[
                *time,
                *next_year,
                f64::from(*since_radiation),
                f64::from(*since_transport),
                f64::from(*years_ended),
                f64::from(*jumps_done),
                f64::from(*since_physics),
            ],
        );
        out.put(
            BUDGET,
            &[
                *uptake,
                *dissipation,
                *dissipated,
                *absorbed,
                *outgoing,
                *evaporated,
                *precipitated,
                *runoff,
                *ocean_exchange,
                *jumped,
            ],
        );
        for (name, values) in LAND_STATE.into_iter().zip([
            land_temperature,
            soil_temperature,
            soil_water,
            snow,
            cover_age,
        ]) {
            out.put(name, values);
        }
        let mut row = Vec::new();
        let mut rows = |name: &str, write: &dyn Fn(&mut Vec<f64>)| {
            row.clear();
            write(&mut row);
            out.put(name, &row);
        };
        for (name, fluxes) in [(RADIATION, radiation), (CLEAR, clear)] {
            rows(name, &|row| {
                fluxes.iter().for_each(|f| f.push_restart_row(layers, row));
            });
        }
        rows(TILE_RADIATION, &|row| {
            tile_radiation.iter().for_each(|t| t.push_restart_row(row));
        });
        rows(SURFACE, &|row| {
            surface.iter().for_each(|s| s.push_restart_row(row));
        });
        rows(MOIST, &|row| {
            moist.iter().for_each(|m| m.push_restart_row(layers, row));
        });
        rows(SHORTWAVE, &|row| {
            shortwave
                .iter()
                .for_each(|s| diagnostics::push_split_row(s, layers, row));
        });
        out.put(MOIST_PS, moist_ps);
        out.put(RUNOFF_CELLS, runoff_cells);
        out.put(OPEN_WATER_RATE, open_water_rate);
        out.put(OPEN_WATER_CELLS, open_water_cells);
        out.put(PRECIPITATION_CELLS, precipitation_cells);
        out.put(SNOWFALL_CELLS, snowfall_cells);
        out.put(EVAPORATION_CELLS, evaporation_cells);
        if params.land.dry_brightens() {
            out.put(WETNESS_YEAR, wetness_year);
        }
        if *screen {
            for (k, name) in SCREEN.into_iter().enumerate() {
                let values: Vec<f64> = temperature_2m.iter().map(|t| t[k]).collect();
                out.put(name, &values);
            }
        }
        if let Some(start) = year_start {
            start.save_restart(out, YEAR_START);
        }
        ocean.save_restart(out);
    }

    fn load_restart(&mut self, from: &Restart) -> Result<Vec<String>, RestartError> {
        let n = self.land_fraction.len();
        let layers = self.levels.count();
        if !from.contains(LAND_FRACTION) {
            return Err(RestartError::Mismatch(
                "it has no column physics (radiation, moisture and a surface), which this run has"
                    .into(),
            ));
        }
        let same_land = from
            .get(LAND_FRACTION, n)?
            .iter()
            .zip(&self.land_fraction)
            .all(|(a, b)| a.to_bits() == b.to_bits());
        if !same_land {
            return Err(RestartError::Mismatch(
                "its land and sea differ from this run's".into(),
            ));
        }

        // Check everything, the ocean last, before changing anything. A file
        // saved before the physics had a step of its own has no surface
        // pressures of the moist physics, two intervals and six clock
        // values: its moist physics is due on the next step.
        let held = from.contains(MOIST_PS);
        let (intervals, clock) = if held {
            (from.get(INTERVALS, 3)?, from.get(CLOCK, 7)?)
        } else {
            (from.get(INTERVALS, 2)?, from.get(CLOCK, 6)?)
        };
        let since_radiation: u32 = count(CLOCK, clock[2])?;
        let since_transport: u32 = count(CLOCK, clock[3])?;
        let years_ended: u32 = count(CLOCK, clock[4])?;
        let jumps_done: u32 = count(CLOCK, clock[5])?;
        let since_physics: u32 = match clock.get(6) {
            Some(&steps) => count(CLOCK, steps)?,
            None => 0,
        };
        let moist_ps = if held {
            Some(from.get(MOIST_PS, n)?)
        } else {
            None
        };
        let budget = from.get_array::<10>(BUDGET)?;
        let mut land = [&[][..]; 5];
        for (to, name) in land.iter_mut().zip(LAND_STATE) {
            *to = from.get(name, n)?;
        }
        let fluxes = |name| -> Result<Vec<Fluxes>, RestartError> {
            Ok(from
                .get_rows(name, n, Fluxes::restart_width(layers))?
                .map(|row| Fluxes::from_restart_row(row, layers))
                .collect())
        };
        let (radiation, clear) = (fluxes(RADIATION)?, fluxes(CLEAR)?);
        let tile_radiation = from
            .get_rows(TILE_RADIATION, n, TileRadiation::RESTART_WIDTH)?
            .map(TileRadiation::from_restart_row)
            .collect();
        let surface = from
            .get_rows(SURFACE, n, SurfaceFlux::RESTART_WIDTH)?
            .map(SurfaceFlux::from_restart_row)
            .collect();
        let moist = from
            .get_rows(MOIST, n, MoistTendency::restart_width(layers))?
            .map(|row| MoistTendency::from_restart_row(row, layers))
            .collect();
        let year_start = if from.contains(&format!("{YEAR_START}mixed")) {
            Some(OceanSnapshot::load_restart(from, YEAR_START, n)?)
        } else {
            None
        };
        // Diagnostics only: a file saved without them leaves them zero.
        let shortwave: Vec<ShortwaveSplit> = if from.contains(SHORTWAVE) {
            from.get_rows(SHORTWAVE, n, 2 * layers + 2)?
                .map(|row| diagnostics::split_from_row(row, layers))
                .collect()
        } else {
            vec![ShortwaveSplit::default(); n]
        };
        // Read by nothing in the physics: a file saved without one loads with
        // zeros, the runoff counted from there, and open water's evaporation
        // too (its held rate zero until the next physics step), and the
        // precipitation, snowfall and evaporation since the start.
        let optional = |name| -> Result<Option<&[f64]>, RestartError> {
            if from.contains(name) {
                Ok(Some(from.get(name, n)?))
            } else {
                Ok(None)
            }
        };
        let runoff_cells = optional(RUNOFF_CELLS)?;
        let open_water_rate = optional(OPEN_WATER_RATE)?;
        let open_water_cells = optional(OPEN_WATER_CELLS)?;
        let precipitation_cells = optional(PRECIPITATION_CELLS)?;
        let snowfall_cells = optional(SNOWFALL_CELLS)?;
        let evaporation_cells = optional(EVAPORATION_CELLS)?;
        // With the dry brightening, the land's year's mean wetness: a file
        // saved without it (with the brightening off, or older) starts it
        // from the loaded soil's wetness.
        let wetness_year = if self.params.land.dry_brightens() {
            Some(optional(WETNESS_YEAR)?)
        } else {
            None
        };
        // With the 2 m temperatures, theirs: a file saved without them gives
        // the surface air's temperature until the next surface-flux step.
        let screen = if self.screen {
            Some([optional(SCREEN[0])?, optional(SCREEN[1])?])
        } else {
            None
        };
        // All or nothing itself.
        let ocean_notes = self.ocean.load_restart(from)?;

        [self.time, self.next_year] = [clock[0], clock[1]];
        self.since_radiation = since_radiation;
        self.since_transport = since_transport;
        self.since_physics = since_physics;
        self.unstepped = false;
        if let Some(ps) = moist_ps {
            self.moist_ps.copy_from_slice(ps);
        }
        self.rebuild_held_exner();
        self.years_ended = years_ended;
        self.jumps_done = jumps_done;
        [
            self.uptake,
            self.dissipation,
            self.dissipated,
            self.absorbed,
            self.outgoing,
            self.evaporated,
            self.precipitated,
            self.runoff,
            self.ocean_exchange,
            self.jumped,
        ] = budget;
        for (to, from) in [
            &mut self.land_temperature,
            &mut self.soil_temperature,
            &mut self.soil_water,
            &mut self.snow,
            &mut self.cover_age,
        ]
        .into_iter()
        .zip(land)
        {
            to.copy_from_slice(from);
        }
        for (to, from) in [
            (&mut self.runoff_cells, runoff_cells),
            (&mut self.open_water_rate, open_water_rate),
            (&mut self.open_water_cells, open_water_cells),
            (&mut self.precipitation_cells, precipitation_cells),
            (&mut self.snowfall_cells, snowfall_cells),
            (&mut self.evaporation_cells, evaporation_cells),
        ] {
            match from {
                Some(values) => to.copy_from_slice(values),
                None => to.fill(0.0),
            }
        }
        self.radiation = radiation;
        for (s, f) in self.stratosphere.iter_mut().zip(&self.radiation) {
            *s = stratosphere(f);
        }
        self.clear = clear;
        self.tile_radiation = tile_radiation;
        self.surface = surface;
        if let Some(screen) = screen {
            for (i, (t, s)) in self
                .temperature_2m
                .iter_mut()
                .zip(&self.surface)
                .enumerate()
            {
                *t = screen.map(|values| values.map_or(s.air, |v| v[i]));
            }
        }
        self.moist = moist;
        self.shortwave = shortwave;
        self.year_start = year_start;

        let mut notes = Vec::new();
        match wetness_year {
            Some(Some(values)) => self.wetness_year.copy_from_slice(values),
            Some(None) => {
                self.start_wetness_year();
                notes.push(
                    "the file has no year's mean wetness of the land (it was saved without \
                     land.dry_brightening): it starts from the loaded soil's wetness"
                        .to_owned(),
                );
            }
            None => {}
        }
        let (radiation_interval, transport_interval) = (intervals[0], intervals[1]);
        let (run_radiation, run_transport) = (
            self.params.radiation_interval,
            self.params.transport_interval,
        );
        if radiation_interval.to_bits() != run_radiation.to_bits()
            || transport_interval.to_bits() != run_transport.to_bits()
        {
            notes.push(format!(
                "the radiation and ocean-transport intervals changed from {radiation_interval} s and \
                 {transport_interval} s to {run_radiation} s and {run_transport} s: the steps since \
                 the last of each are loaded as they are, and one at or past its new interval runs \
                 on the next step"
            ));
        }
        let run_physics = self.params.physics_interval;
        match intervals.get(2) {
            Some(physics) if physics.to_bits() != run_physics.to_bits() => notes.push(format!(
                "the column physics' interval changed from {physics} s to {run_physics} s: the \
                 moist physics and surface fluxes held now are kept until the next of its new steps"
            )),
            Some(_) => {}
            None => notes.push(
                "the file was saved before the column physics had an interval of its own, when it \
                 ran every step: its moist physics runs on the next step, and from there every \
                 physics step of this run"
                    .to_owned(),
            ),
        }
        notes.extend(self.reconcile_spin_up());
        notes.extend(ocean_notes);
        // The prescribed sea's temperature held since the last radiation
        // step is the mixed layer's, which every step resets to it.
        if let Some(sea) = &mut self.sea {
            sea.temperature
                .copy_from_slice(self.ocean.mixed_temperature());
        }
        Ok(notes)
    }

    fn timings(&self) -> Timings {
        self.timings
    }

    fn budget(&self) -> Option<ForcingBudget> {
        let areas = &self.ops.geometry().cell_areas;
        let r2 = self.ops.radius() * self.ops.radius();
        let stored: f64 = if self.sea.is_some() {
            self.land_heat() + self.uptake
        } else if self.prescribed {
            self.uptake
        } else {
            self.land_heat() + self.ocean_heat() - self.jumped
        };
        Some(ForcingBudget {
            absorbed: self.absorbed,
            outgoing: self.outgoing,
            stored,
            reservoir: if self.prescribed { self.uptake } else { 0.0 },
            evaporated: self.evaporated,
            precipitated: self.precipitated,
            dissipated: self.dissipated,
            soil_water: (0..areas.len())
                .map(|i| areas[i] * r2 * self.land_fraction[i] * self.soil_water[i])
                .sum(),
            snow: (0..areas.len())
                .map(|i| areas[i] * r2 * self.land_fraction[i] * self.snow[i])
                .sum(),
            runoff: self.runoff,
            ocean_exchange: self.ocean_exchange,
        })
    }

    fn layer_heating(&self, state: &LayeredState) -> Option<crate::forcing::LayerHeating> {
        Some(self.heating_by_process(state))
    }

    fn cell_fields(&self) -> Vec<CellField> {
        let rad = |f: fn(&Fluxes) -> f64| self.radiation.iter().map(f).collect();
        let lowest = self.levels.count() - 1;
        let moist = |f: fn(&MoistTendency) -> f64| self.moist.iter().map(f).collect();
        let field = |name, description, units, values| CellField {
            name,
            description,
            units,
            values,
        };
        let mut fields = vec![
            field(
                "land.soil_water",
                "Soil water, per unit area of the whole cell",
                "kg m-2",
                self.soil_water
                    .iter()
                    .zip(&self.land_fraction)
                    .map(|(w, f)| w * f)
                    .collect(),
            ),
            field(
                "land.snow",
                "Snow on land, per unit area of the whole cell",
                "kg m-2",
                self.snow
                    .iter()
                    .zip(&self.land_fraction)
                    .map(|(s, f)| s * f)
                    .collect(),
            ),
            field(
                "land.runoff_total",
                "Runoff from the land since the run's start, per unit area of the whole cell",
                "kg m-2",
                self.runoff_cells.clone(),
            ),
            field(
                "land.open_water_evaporation_total",
                "Evaporation of open water with no heat store at the cell's land since the run's \
                 start, per unit area of open water (0 where the cell has no land)",
                "kg m-2",
                self.open_water_cells.clone(),
            ),
            field(
                "atm.precipitation_total",
                "Precipitation (rain and snow) since the run's start, per unit area of the whole \
                 cell",
                "kg m-2",
                self.precipitation_cells.clone(),
            ),
            field(
                "atm.snowfall_total",
                "Snowfall (water equivalent) since the run's start, per unit area of the whole cell",
                "kg m-2",
                self.snowfall_cells.clone(),
            ),
            field(
                "atm.evaporation_total",
                "Evaporation since the run's start, per unit area of the whole cell",
                "kg m-2",
                self.evaporation_cells.clone(),
            ),
            field(
                "land.ice_sheet",
                "Share of the whole cell that is ice sheet",
                "1",
                (0..self.land_fraction.len())
                    .map(|i| {
                        if self.is_ice_sheet(i) {
                            self.land_fraction[i]
                        } else {
                            0.0
                        }
                    })
                    .collect(),
            ),
            field(
                "ocean.mixed_temperature",
                "Mixed-layer temperature (its start where a cell has no ocean)",
                "K",
                self.ocean.mixed_temperature().to_vec(),
            ),
            field(
                "ocean.ice_fraction",
                "Share of the ocean under sea ice",
                "1",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.ice_fraction(i))
                    .collect(),
            ),
            field(
                "ocean.ice_thickness",
                "Mean thickness of the sea ice where there is any",
                "m",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.ice_thickness(i))
                    .collect(),
            ),
            field(
                "ocean.snow_on_ice",
                "Snow on the sea ice, per unit area of ice",
                "kg m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.snow_on_ice(i))
                    .collect(),
            ),
            field(
                "ocean.ice_temperature",
                "Surface temperature of the sea ice or its snow (freezing where there is none)",
                "K",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.ice_temperature(i))
                    .collect(),
            ),
            field(
                "ocean.deep_temperature",
                "Deep-layer temperature (its start where a cell has no ocean)",
                "K",
                self.ocean.deep_temperature().to_vec(),
            ),
            field(
                "ocean.ekman_heating",
                "Heating of the ocean's two layers by Ekman transport, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.ekman_heating(i))
                    .collect(),
            ),
            field(
                "ocean.ekman_mixed_heating",
                "Heating of the mixed layer by Ekman transport, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.ekman_mixed_heating(i))
                    .collect(),
            ),
            field(
                "ocean.eddy_heating",
                "Heating of the ocean's two layers by eddy transport, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.eddy_heating(i))
                    .collect(),
            ),
            field(
                "ocean.eddy_mixed_heating",
                "Heating of the mixed layer by eddy transport, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.eddy_mixed_heating(i))
                    .collect(),
            ),
            field(
                "ocean.gyre_heating",
                "Heating of the ocean's two layers by the wind-driven gyres, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.gyre_heating(i))
                    .collect(),
            ),
            field(
                "ocean.gyre_mixed_heating",
                "Heating of the mixed layer by the wind-driven gyres, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.gyre_mixed_heating(i))
                    .collect(),
            ),
            field(
                "ocean.diffusion_heating",
                "Heating of the ocean's two layers by horizontal diffusion, per unit area of ocean",
                "W m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.diffusion_heating(i))
                    .collect(),
            ),
            field(
                "ocean.ekman_heat_gained",
                "Heat Ekman transport has brought into the ocean's two layers since the start, \
                 per unit area of ocean; its change over a span is the mean heating, from every step",
                "J m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.transported_heat(i)[0])
                    .collect(),
            ),
            field(
                "ocean.eddy_heat_gained",
                "Heat eddy transport has brought into the ocean's two layers since the start, \
                 per unit area of ocean",
                "J m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.transported_heat(i)[1])
                    .collect(),
            ),
            field(
                "ocean.diffusion_heat_gained",
                "Heat horizontal diffusion has brought into the ocean's two layers since the start, \
                 per unit area of ocean",
                "J m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.transported_heat(i)[2])
                    .collect(),
            ),
            field(
                "ocean.gyre_heat_gained",
                "Heat the wind-driven gyres have brought into the ocean's two layers since the start, \
                 per unit area of ocean",
                "J m-2",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.transported_heat(i)[3])
                    .collect(),
            ),
            field(
                "ocean.upwelling",
                "Deep water welling up into the mixed layer (negative where it sinks), per unit area of ocean",
                "kg m-2 s-1",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.upwelling(i))
                    .collect(),
            ),
            field(
                "ocean.basin",
                "Ocean basin of the wind-driven gyres, numbered from 1 by area (0 where the cell is \
                 not at least half ocean or has no vertex inside a basin)",
                "1",
                (0..self.land_fraction.len())
                    .map(|i| {
                        self.ocean
                            .basins()
                            .cell_basin(i as u32)
                            .map_or(0.0, |b| b as f64 + 1.0)
                    })
                    .collect(),
            ),
            field(
                "ocean.gyre_streamfunction",
                "Streamfunction of the wind-driven gyres' depth-integrated flow as last solved, the \
                 mean of the cell's vertices; water goes clockwise round a maximum (0 where the cell \
                 is not at least half ocean); 1 Sv is 10^9 kg/s",
                "Sv",
                (0..self.land_fraction.len())
                    .map(|i| self.ocean.gyre_streamfunction(i) / 1e9)
                    .collect(),
            ),
            field(
                "rad.surface_temperature",
                "Surface temperature",
                "K",
                self.surface_temperature(),
            ),
            field(
                "rad.outgoing_longwave",
                "Outgoing longwave radiation",
                "W m-2",
                rad(|f| f.outgoing),
            ),
            field(
                "rad.absorbed_shortwave",
                "Absorbed sunlight",
                "W m-2",
                rad(|f| f.absorbed),
            ),
            field(
                "rad.surface_shortwave",
                "Sunlight absorbed by the surface",
                "W m-2",
                rad(|f| f.surface_shortwave),
            ),
            field(
                "rad.surface_longwave",
                "Net longwave loss of the surface",
                "W m-2",
                rad(|f| f.surface_up - f.surface_down),
            ),
            field(
                "rad.clear_surface_longwave",
                "Net longwave loss of the surface under clear skies",
                "W m-2",
                self.clear
                    .iter()
                    .map(|f| f.surface_up - f.surface_down)
                    .collect(),
            ),
            field(
                "rad.shortwave_cloud_effect",
                "Shortwave cloud radiative effect",
                "W m-2",
                self.radiation
                    .iter()
                    .zip(&self.clear)
                    .map(|(a, c)| a.absorbed - c.absorbed)
                    .collect(),
            ),
            field(
                "rad.longwave_cloud_effect",
                "Longwave cloud radiative effect",
                "W m-2",
                self.radiation
                    .iter()
                    .zip(&self.clear)
                    .map(|(a, c)| c.outgoing - a.outgoing)
                    .collect(),
            ),
            field(
                "atm.water_vapour",
                "Water-vapour column",
                "kg m-2",
                self.radiation.iter().map(Fluxes::total_water).collect(),
            ),
            field(
                "atm.precipitation",
                "Precipitation",
                "mm day-1",
                moist(|m| (m.rain + m.snow) * DAY),
            ),
            field(
                "atm.orographic_precipitation",
                "Rain and snow from air forced over sub-grid hills",
                "mm day-1",
                moist(|m| m.orographic * DAY),
            ),
            field(
                "atm.snowfall",
                "Snowfall (water equivalent)",
                "mm day-1",
                moist(|m| m.snow * DAY),
            ),
            field(
                "atm.convective_precipitation",
                "Convective precipitation",
                "mm day-1",
                moist(|m| m.convective * DAY),
            ),
            field(
                "atm.evaporation",
                "Evaporation",
                "mm day-1",
                self.surface.iter().map(|s| s.evaporation * DAY).collect(),
            ),
            field(
                "atm.latent_heat_flux",
                "Surface latent heat flux",
                "W m-2",
                self.surface
                    .iter()
                    .map(|s| s.evaporation * LATENT_HEAT)
                    .collect(),
            ),
            field(
                "atm.sensible_heat_flux",
                "Surface sensible heat flux",
                "W m-2",
                self.surface.iter().map(|s| s.sensible).collect(),
            ),
            field(
                "atm.boundary_layer_moist_heating",
                "Moist-physics heating of the boundary layer",
                "K day-1",
                self.moist
                    .iter()
                    .map(|m| m.temperature[lowest] * DAY)
                    .collect(),
            ),
            field(
                "atm.surface_wind",
                "10 m wind speed",
                "m s-1",
                self.surface.iter().map(|s| s.wind).collect(),
            ),
            field(
                "atm.surface_stress",
                "Surface wind stress",
                "N m-2",
                self.surface.iter().map(|s| s.stress).collect(),
            ),
            field(
                "atm.shallow_cumulus",
                "Shallow cumulus mass flux out of the boundary layer",
                "g m-2 s-1",
                self.surface.iter().map(|s| 1e3 * s.cumulus).collect(),
            ),
            field(
                "moist.condensation_boundary",
                "Large-scale condensation in the boundary layer",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| m.condensed[lowest] * DAY)
                    .collect(),
            ),
            field(
                "moist.condensation_above",
                "Large-scale condensation in the layer above the boundary layer",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| m.condensed[lowest - 1] * DAY)
                    .collect(),
            ),
            field(
                "moist.condensation_upper",
                "Large-scale condensation in the higher layers",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| m.condensed[..lowest - 1].iter().sum::<f64>() * DAY)
                    .collect(),
            ),
            field(
                "moist.reevaporation_boundary",
                "Rain re-evaporated in the boundary layer",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| m.reevaporated[lowest] * DAY)
                    .collect(),
            ),
            field(
                "moist.reevaporation_above",
                "Rain re-evaporated above the boundary layer",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| m.reevaporated[..lowest].iter().sum::<f64>() * DAY)
                    .collect(),
            ),
            field(
                "moist.convective_boundary",
                "Water convection adds to the boundary layer",
                "mm day-1",
                self.moist
                    .iter()
                    .map(|m| m.convective_boundary * DAY)
                    .collect(),
            ),
            field(
                "atm.surface_air_temperature",
                "The bottom layer's air brought down to the surface",
                "K",
                self.surface.iter().map(|s| s.air).collect(),
            ),
            field(
                "atm.boundary_layer_export",
                "Water carried out of the boundary layer by entrainment and cumulus",
                "mm day-1",
                self.surface.iter().map(|s| s.export * DAY).collect(),
            ),
            field(
                "atm.surface_stress_east",
                "Eastward surface stress on the air",
                "N m-2",
                self.surface.iter().map(|s| s.stress_east).collect(),
            ),
            field(
                "atm.surface_stress_north",
                "Northward surface stress on the air",
                "N m-2",
                self.surface.iter().map(|s| s.stress_north).collect(),
            ),
            field(
                "rad.free_troposphere_heating",
                "Radiative heating of the layers above the boundary layer",
                "W m-2",
                self.radiation
                    .iter()
                    .map(|f| f.layers[..lowest].iter().sum())
                    .collect(),
            ),
            field(
                "rad.clear_free_troposphere_heating",
                "Clear-sky radiative heating of the layers above the boundary layer",
                "W m-2",
                self.clear
                    .iter()
                    .map(|f| f.layers[..lowest].iter().sum())
                    .collect(),
            ),
            field(
                "rad.boundary_layer_heating",
                "Radiative heating of the boundary layer by the last radiation call",
                "W m-2",
                self.radiation.iter().map(|f| f.layers[lowest]).collect(),
            ),
            field(
                "rad.emission_lag_heating",
                "Heating of the boundary layer by what the land and sea-ice tiles emit at their \
                 current skin temperatures beyond what the last radiation call counted",
                "W m-2",
                // As the column tendencies add it.
                (0..self.land_fraction.len())
                    .map(|i| {
                        let (land, tiles) = (self.land_fraction[i], &self.tile_radiation[i]);
                        let mut heating = 0.0;
                        if land > 0.0 {
                            heating += land
                                * (black_body(self.land_temperature[i]) - tiles.longwave_up[LAND]);
                        }
                        let ice = (1.0 - land) * self.ocean.ice_fraction(i);
                        if ice > 0.0 {
                            heating += ice
                                * (black_body(self.surface[i].ice_skin) - tiles.longwave_up[ICE]);
                        }
                        heating
                    })
                    .collect(),
            ),
            field(
                "atm.entrainment_mass_flux",
                "Mass flux of the air entrained into the boundary layer from the layer above \
                 (without shallow cumulus)",
                "kg m-2 s-1",
                self.surface.iter().map(|s| s.entrainment).collect(),
            ),
            field(
                "atm.convective_velocity",
                "Boundary-layer convective velocity w*",
                "m s-1",
                self.surface.iter().map(|s| s.convective_velocity).collect(),
            ),
            field(
                "atm.entrainment",
                "Entrainment velocity at the boundary-layer top",
                "mm s-1",
                self.surface
                    .iter()
                    .map(|s| 1e3 * s.entrainment_velocity)
                    .collect(),
            ),
            field(
                "atm.high_cloud",
                "High cloud cover",
                "1",
                moist(|m| m.clouds[0]),
            ),
            field(
                "atm.low_cloud",
                "Low cloud cover",
                "1",
                moist(|m| m.clouds[1]),
            ),
            field(
                "atm.cloud_cover",
                "Total cloud cover (random overlap)",
                "1",
                moist(|m| 1.0 - (1.0 - m.clouds[0]) * (1.0 - m.clouds[1])),
            ),
            field(
                "atm.relative_humidity_upper",
                "Top-layer relative humidity",
                "1",
                moist(|m| m.relative_humidity[0]),
            ),
            field(
                "atm.relative_humidity_lower",
                "Lowest-layer relative humidity",
                "1",
                self.moist
                    .iter()
                    .map(|m| m.relative_humidity[lowest])
                    .collect(),
            ),
        ];
        fields.extend(self.diagnostic_fields());
        if let Some(wetness_year) = self.wetness_year() {
            fields.push(field(
                "land.wetness_year",
                "Year's mean wetness of the land, the running mean over a year of the share of \
                 its potential evaporation its soil supplies, which sets its dry brightening \
                 (its start where the cell has no land)",
                "1",
                wetness_year.to_vec(),
            ));
        }
        if self.screen {
            fields.push(field(
                "atm.temperature_2m",
                "Air temperature 2 m above the surface, the tiles' mean",
                "K",
                self.temperature_2m.iter().map(|t| t[0]).collect(),
            ));
            fields.push(field(
                "land.temperature_2m",
                "Air temperature 2 m above the land; the cell's where it has no land",
                "K",
                self.temperature_2m.iter().map(|t| t[1]).collect(),
            ));
        }
        fields
    }
}

// Restart array names (see the module documentation).
const LAND_FRACTION: &str = "physics.land_fraction";
const INTERVALS: &str = "physics.intervals";
const CLOCK: &str = "physics.clock";
const BUDGET: &str = "physics.budget";
const LAND_STATE: [&str; 5] = [
    "physics.land_temperature",
    "physics.soil_temperature",
    "physics.soil_water",
    "physics.snow",
    "physics.cover_age",
];
const RADIATION: &str = "physics.radiation";
const CLEAR: &str = "physics.clear";
const TILE_RADIATION: &str = "physics.tile_radiation";
const SURFACE: &str = "physics.surface";
const MOIST: &str = "physics.moist";
const MOIST_PS: &str = "physics.moist_ps";
const RUNOFF_CELLS: &str = "physics.runoff_cells";
const OPEN_WATER_RATE: &str = "physics.open_water_rate";
const OPEN_WATER_CELLS: &str = "physics.open_water_cells";
/// Each cell's precipitation, snowfall and evaporation since the run's
/// start.
const PRECIPITATION_CELLS: &str = "physics.precipitation_cells";
const SNOWFALL_CELLS: &str = "physics.snowfall_cells";
const EVAPORATION_CELLS: &str = "physics.evaporation_cells";
/// The 2 m air temperatures, the tiles' mean and the land's
/// ([`ColumnPhysics::with_temperature_2m`]).
const SCREEN: [&str; 2] = ["physics.temperature_2m", "physics.land_temperature_2m"];
/// The land's year's mean wetness, with [`LandParams::dry_brightening`].
const WETNESS_YEAR: &str = "physics.wetness_year";
const SHORTWAVE: &str = "physics.shortwave_split";
const YEAR_START: &str = "physics.year_start.";

/// A moist start for the 3-D model on `planet`: everywhere the single
/// column's equilibrium (with `params`' CO₂) at rest, with its fixed-profile
/// humidity, plus 0.1 K of seeded noise in θ to break the symmetry. Returns
/// the state and the surface temperature (K).
///
/// The single column has two equal-mass layers; other layers take the mean
/// temperature of its profile over their range (each layer's lapse rate
/// through its mean, isothermal above the upper layer's mean level). The
/// start doesn't depend on [`RadiationParams::capped_top_profile`].
///
/// Over terrain (the model's surface geopotential) the same temperatures
/// hold on pressure surfaces, so the column is hydrostatic and at rest: the
/// planet's surface pressure is the sea-level value, and each cell's follows
/// from its height.
pub fn initial_state(
    model: &LayeredModel,
    planet: &Planet,
    params: &PhysicsParams,
) -> (LayeredState, f64) {
    // The start is the same whether or not the top layer's in-layer profile
    // is capped (`radiation.capped_top_profile`): the profile that spreads
    // the two-layer equilibrium over the layers, and the fixed humidity,
    // are both built with it off.
    let params = &PhysicsParams {
        radiation: RadiationParams {
            capped_top_profile: false,
            ..params.radiation
        },
        ..*params
    };
    // The column keeps its own calibrated constants; it takes only the
    // run's CO₂ and whether its lapse rate scales with gravity.
    let mut column = SingleColumn::earth(planet.mean_flux());
    column.params.co2 = params.co2;
    column.params.lapse_rate_with_gravity = params.lapse_rate_with_gravity;
    column.ps = planet.params().surface_pressure;
    column.gravity = model.gravity();
    let eq = column.equilibrium();
    let (gas, levels, ps) = (model.gas(), model.levels(), column.ps);
    let exner = levels.layer_exner(gas, ps);
    let two = Levels::two(column.sigma);
    let temperature: Vec<f64> = if *levels == two {
        eq.temperature.to_vec()
    } else {
        let profile = Profile::new(
            &params.radiation,
            gas,
            &two,
            ps,
            column.gravity,
            &eq.temperature,
        );
        let cap = two.mean_pressures(gas, ps)[0];
        (0..levels.count())
            .map(|k| {
                let (a, b) = levels.bounds(k);
                GAUSS
                    .iter()
                    .map(|&(x, w)| {
                        let s = 0.5 * (a + b) + 0.5 * (b - a) * x;
                        let t = if s * ps < cap {
                            eq.temperature[0]
                        } else {
                            profile.at(s)
                        };
                        0.5 * w * t
                    })
                    .sum()
            })
            .collect()
    };
    let theta0: Vec<f64> = temperature.iter().zip(&exner).map(|(t, e)| t / e).collect();
    let q = fixed_humidity(params, gas, levels, model.gravity(), ps, &theta0);
    let mesh = model.operators().mesh();
    let (nc, ne) = (mesh.n_cells(), mesh.n_edges());
    let n = levels.count();
    let reference = RestProfile::new(
        gas,
        ps,
        theta0[n - 1] * gas.exner(ps),
        &levels.mean_pressures(gas, ps),
        &temperature,
    );
    // Surface pressure, θ and humidity of each column at rest.
    let columns: Vec<(f64, Vec<f64>, Vec<f64>)> = model
        .surface_geopotential()
        .par_iter()
        .with_min_len(MIN_COLUMNS)
        .map(|&phi| {
            if phi == 0.0 {
                return (ps, theta0.clone(), q.clone());
            }
            let p = reference.pressure_at(phi);
            let theta: Vec<f64> = levels
                .mean_pressures(gas, p)
                .iter()
                .zip(levels.layer_exner(gas, p))
                .map(|(&pk, e)| reference.temperature(pk) / e)
                .collect();
            let q = fixed_humidity(params, gas, levels, model.gravity(), p, &theta);
            (p, theta, q)
        })
        .collect();
    let mut x = 0x2545_F491_4F6C_DD1Du64;
    let theta: Vec<Vec<f64>> = (0..n)
        .map(|k| {
            columns
                .iter()
                .map(|c| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    c.1[k] + 0.1 * ((x >> 11) as f64 / (1u64 << 52) as f64 - 1.0)
                })
                .collect()
        })
        .collect();
    let humidity = (0..n)
        .map(|k| columns.iter().map(|c| c.2[k]).collect())
        .collect();
    let surface_pressure = columns.iter().map(|c| c.0).collect();
    debug_assert_eq!(columns.len(), nc);
    let state =
        LayeredState::new(surface_pressure, vec![vec![0.0; ne]; n], theta).with_humidity(humidity);
    (state, eq.surface_temperature)
}

/// Warmest minus coldest starting temperature per unit of the annual-mean
/// insolation's relative contrast (K): Earth's seas, 29 K across 0.72.
const START_CONTRAST: f64 = 40.0;

/// [`initial_surface_temperature`], warmer where the year's mean sunlight is
/// above the global mean and colder where it is below, with the global mean
/// unchanged, so the ocean starts nearer its balance than from one value.
pub fn initial_surface_temperature_by_latitude(
    model: &LayeredModel,
    planet: &Planet,
    params: &PhysicsParams,
    sea_level: f64,
) -> Vec<f64> {
    const SAMPLES: usize = 48;
    let year = planet.year_seconds();
    let ops = model.operators();
    let sunlight: Vec<f64> = ops
        .mesh()
        .cell_centers()
        .iter()
        .map(|&p| {
            let lat = fms_grid::coords::to_lat_lon(p).0;
            (0..SAMPLES)
                .map(|n| planet.daily_mean_insolation(lat, year * n as f64 / SAMPLES as f64))
                .sum::<f64>()
                / SAMPLES as f64
        })
        .collect();
    let areas = &ops.geometry().cell_areas;
    let mean =
        sunlight.iter().zip(areas).map(|(s, a)| s * a).sum::<f64>() / areas.iter().sum::<f64>();
    initial_surface_temperature(model, params, sea_level)
        .into_iter()
        .zip(&sunlight)
        .map(|(t, s)| t + START_CONTRAST * (s / mean - 1.0))
        .collect()
}

/// Starting surface temperature per cell (K): `sea_level` (K) at sea level,
/// falling with height at the radiation's lapse rate.
pub fn initial_surface_temperature(
    model: &LayeredModel,
    params: &PhysicsParams,
    sea_level: f64,
) -> Vec<f64> {
    let lapse = params.radiation.lapse_rate / model.gravity();
    model
        .surface_geopotential()
        .iter()
        .map(|phi| sea_level - lapse * phi)
        .collect()
}

/// A horizontally uniform temperature profile: linear in ln p between the
/// surface at sea level and each layer's mean level, isothermal above the
/// top one, and the hydrostatic pressure at a given height in it.
struct RestProfile {
    gas_constant: f64,
    /// `(ln p, T)` from sea level upward.
    nodes: Vec<(f64, f64)>,
}

impl RestProfile {
    /// The profile with temperature `surface` (K) at sea-level pressure `ps`
    /// (Pa), and `temperature[k]` at pressures `pressure[k]`, layers ordered
    /// top down.
    fn new(gas: Gas, ps: f64, surface: f64, pressure: &[f64], temperature: &[f64]) -> Self {
        let mut nodes = vec![(fms_math::ln(ps), surface)];
        nodes.extend(
            pressure
                .iter()
                .zip(temperature)
                .rev()
                .map(|(&p, &t)| (fms_math::ln(p), t)),
        );
        Self {
            gas_constant: gas.gas_constant,
            nodes,
        }
    }

    /// Temperature (K) at pressure `p` (Pa).
    fn temperature(&self, p: f64) -> f64 {
        let x = fms_math::ln(p);
        for pair in self.nodes.windows(2) {
            let ((xa, ta), (xb, tb)) = (pair[0], pair[1]);
            if x >= xb {
                return ta + (tb - ta) * (xa - x) / (xa - xb);
            }
        }
        self.nodes[self.nodes.len() - 1].1
    }

    /// Pressure (Pa) at geopotential `phi` (m² s⁻², at or above sea level).
    ///
    /// Within a segment `T = T_a + s d` with `d = ln p_a − ln p`, so the
    /// hypsometric equation `c = (Φ − Φ_a)/R = T_a d + s d²/2` has the
    /// root `d = 2c / (T_a + √(T_a² + 2 s c))`, regular at `s = 0`.
    fn pressure_at(&self, phi: f64) -> f64 {
        let mut c = phi / self.gas_constant;
        for pair in self.nodes.windows(2) {
            let ((xa, ta), (xb, tb)) = (pair[0], pair[1]);
            let span = xa - xb;
            let thickness = 0.5 * (ta + tb) * span;
            if c <= thickness {
                let s = (tb - ta) / span;
                let d = 2.0 * c / (ta + (ta * ta + 2.0 * s * c).sqrt());
                return fms_math::exp(xa - d);
            }
            c -= thickness;
        }
        let (x, t) = self.nodes[self.nodes.len() - 1];
        fms_math::exp(x - c / t)
    }
}

/// Gauss–Legendre nodes on [−1, 1].
const GAUSS: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
];

/// Initial humidity (kg kg⁻¹, per layer) for a column at fixed relative
/// humidity: the Manabe–Wetherald profile of the single column.
pub fn fixed_humidity(
    params: &PhysicsParams,
    gas: Gas,
    levels: &Levels,
    gravity: f64,
    ps: f64,
    theta: &[f64],
) -> Vec<f64> {
    let f = column_fluxes(
        &params.radiation,
        gas,
        &Column {
            ps,
            surface_temperature: 288.0,
            theta,
            levels,
            gravity,
            insolation: 0.0,
            co2: params.co2,
            humidity: Humidity::Fixed,
            clouds: &[Cloud::NONE; 2],
            sun_cosine: params.radiation.mu,
            direct_albedo: params.radiation.albedo,
        },
    );
    let ds = levels.dsigma();
    (0..levels.count())
        .map(|k| f.water[k] * gravity / (ds[k] * ps))
        .collect()
}

/// A single-column radiative–convective model: the same physics as
/// [`ColumnPhysics`] without dynamics, under a fixed insolation. For
/// calibration and quick experiments (CO₂, pressure, gravity, sunlight).
#[derive(Clone, Copy, Debug)]
pub struct SingleColumn {
    /// Parameters (the slab depth only sets how fast it converges).
    pub params: PhysicsParams,
    /// Gas constants.
    pub gas: Gas,
    /// Interface σ.
    pub sigma: f64,
    /// Gravity (m s⁻²).
    pub gravity: f64,
    /// Surface pressure (Pa).
    pub ps: f64,
    /// Mean insolation (W m⁻²).
    pub insolation: f64,
    /// Fixed wind for the surface fluxes (m s⁻¹).
    pub wind: f64,
    /// Layer potential temperatures (K).
    pub theta: [f64; 2],
    /// Surface temperature (K).
    pub surface_temperature: f64,
}

/// Sets the constants the two-layer single column was calibrated with
/// (together with its own cloud albedo,
/// [`SingleColumn::SINGLE_COLUMN_CLOUD_ALBEDO`]): the model's defaults before
/// the switch of 2026-11-24 (M2.16.5), for every parameter that switch or a
/// later one (2026-11-28) changed. The 3-D model's defaults are tuned on six
/// layers and do not apply to it.
fn keep_single_column_constants(params: &mut PhysicsParams) {
    let r = &mut params.radiation;
    r.co2_width = 160.0;
    r.co2_wing = 30.0;
    r.water_opacity = 60.0;
    r.water_edge = 0.02;
    r.water_spread = 10.0;
    r.water_weights = [0.25; 4];
    r.continuum_opacity = 0.03;
    r.ozone_absorption = 0.046;
    r.water_absorption = 0.062;
    r.capped_top_profile = false;
    r.shortwave_pressure_path = false;
    r.rayleigh = 0.06;
    let m = &mut params.moisture;
    m.condensation_humidity = [0.45, 0.7, 0.9];
    m.clouds.albedo = [0.4, 0.5];
    m.clouds.emissivity = [0.8, 1.0];
    m.clouds.critical_humidity = [0.45, 0.5];
    m.clouds.convective = 0.15;
    m.exact_condensation_level = false;
    m.stratosphere_factor = 1.0;
    params.land.albedo = 0.2;
    let s = &mut params.surface_layer;
    s.top_profile = false;
    s.wetness_in_buoyancy = false;
    s.air_lapse_rate = 0.0;
    s.air_humidity_profile = false;
    s.calm = 1.0;
    s.calm_over_land = -1.0;
}

/// A single column's equilibrium.
#[derive(Clone, Debug, PartialEq)]
pub struct Equilibrium {
    /// Radiative fluxes.
    pub fluxes: Fluxes,
    /// Surface temperature (K).
    pub surface_temperature: f64,
    /// Layer temperatures, upper first (K).
    pub temperature: [f64; 2],
    /// Sensible and latent heat flux (W m⁻²).
    pub surface_fluxes: (f64, f64),
    /// Steps taken.
    pub steps: u64,
}

impl SingleColumn {
    /// Albedo of the single column's fixed cloud deck, calibrated so the
    /// column reaches Earth's global-mean climate (with the clear air's
    /// Rayleigh scattering, [`RadiationParams::rayleigh`], on top). One
    /// column under the planet's mean sunlight isn't the planet's mean (the
    /// physics is nonlinear in temperature), so this is not the 3-D model's
    /// cloud albedo; the 3-D model diagnoses its clouds
    /// ([`crate::moisture`]).
    pub const SINGLE_COLUMN_CLOUD_ALBEDO: f64 = 0.27;

    /// An Earth-like column under the global-mean sunlight of a planet with
    /// mean stellar flux `s0`, with [`Self::SINGLE_COLUMN_CLOUD_ALBEDO`] and
    /// the constants it was calibrated with, not the 3-D model's defaults
    pub fn earth(s0: f64) -> Self {
        let mut params = PhysicsParams {
            ocean: OceanParams::slab(1.0),
            ..PhysicsParams::default()
        };
        params.radiation.cloud_albedo = Self::SINGLE_COLUMN_CLOUD_ALBEDO;
        keep_single_column_constants(&mut params);
        Self {
            params,
            gas: Gas::EARTH_AIR,
            sigma: 0.5,
            gravity: 9.81,
            ps: 101_325.0,
            insolation: s0 / 4.0,
            wind: 5.0,
            theta: [330.0, 290.0],
            surface_temperature: 288.0,
        }
    }

    /// The column's two layers.
    pub fn levels(&self) -> Levels {
        Levels::two(self.sigma)
    }

    /// Fluxes of the current state.
    pub fn fluxes(&self) -> Fluxes {
        column_fluxes(
            &self.params.radiation,
            self.gas,
            &Column {
                ps: self.ps,
                surface_temperature: self.surface_temperature,
                theta: &self.theta,
                levels: &self.levels(),
                gravity: self.gravity,
                insolation: self.insolation,
                co2: self.params.co2,
                humidity: Humidity::Fixed,
                clouds: &[
                    Cloud::deck(self.sigma, self.params.radiation.cloud_albedo),
                    Cloud::NONE,
                ],
                sun_cosine: self.params.radiation.mu,
                direct_albedo: self.params.radiation.albedo,
            },
        )
    }

    fn layer_exner(&self) -> [f64; 2] {
        let e = self.levels().layer_exner(self.gas, self.ps);
        [e[0], e[1]]
    }

    /// Sensible and latent heat flux (W m⁻²).
    pub fn surface_fluxes(&self) -> (f64, f64) {
        let air = surface_air_temperature(
            &self.params,
            self.gas,
            self.gravity,
            self.ps,
            self.layer_exner()[1],
            self.theta[1],
        );
        surface_fluxes(
            &self.params,
            self.gas,
            self.ps,
            self.surface_temperature,
            air,
            self.wind,
        )
    }

    /// Set the layer temperatures (K, upper first).
    pub fn set_temperatures(&mut self, t: [f64; 2]) {
        let exner = self.layer_exner();
        self.theta = [t[0] / exner[0], t[1] / exner[1]];
    }

    /// One step of `dt` seconds (forward Euler, radiation every step).
    pub fn step(&mut self, dt: f64) {
        let f = self.fluxes();
        let (sensible, latent) = self.surface_fluxes();
        let exner = self.layer_exner();
        let ds = [self.sigma, 1.0 - self.sigma];
        let heating = [
            f.layers[0] + ds[0] * latent,
            f.layers[1] + sensible + ds[1] * latent,
        ];
        for k in 0..2 {
            self.theta[k] +=
                dt * theta_tendency(self.gas, self.gravity, ds[k], exner[k], heating[k]) / self.ps;
        }
        if let Some(target) = convective_target(
            &self.params,
            self.gas,
            self.sigma,
            self.gravity,
            self.ps,
            self.theta,
        ) {
            let a = (dt / self.params.convection_time).min(1.0);
            for (theta, target) in self.theta.iter_mut().zip(target) {
                *theta += a * (target - *theta);
            }
        }
        self.surface_temperature +=
            dt * (f.surface() - sensible - latent) / self.params.heat_capacity();
    }

    /// Step until the top-of-atmosphere imbalance and the surface
    /// temperature settle (or 50 model years pass).
    pub fn equilibrium(mut self) -> Equilibrium {
        let dt = 3600.0;
        let mut steps = 0;
        let mut last = f64::INFINITY;
        while steps < (50.0 * 365.0 * 24.0) as u64 {
            for _ in 0..240 {
                self.step(dt);
            }
            steps += 240;
            let f = self.fluxes();
            let change = (self.surface_temperature - last).abs();
            last = self.surface_temperature;
            if !self.surface_temperature.is_finite() {
                break;
            }
            if change < 1e-6 && (f.absorbed - f.outgoing).abs() < 1e-3 {
                break;
            }
        }
        let exner = self.layer_exner();
        Equilibrium {
            fluxes: self.fluxes(),
            surface_temperature: self.surface_temperature,
            temperature: [self.theta[0] * exner[0], self.theta[1] * exner[1]],
            surface_fluxes: self.surface_fluxes(),
            steps,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const GAS: Gas = Gas::EARTH_AIR;

    #[test]
    fn the_shallow_cumulus_parcel_follows_the_exact_condensation_level() {
        let sl = SurfaceLayerParams::default();
        let (ps, top) = (1e5, 0.85);
        let exner_top = GAS.exner(top * ps);
        // Surface air under a layer above whose temperature at the top is
        // `t_top` (dry, so its virtual temperature is its own).
        let cumulus = |air: f64, q: f64, t_top: f64, exact: bool| {
            boundary_layer_top(
                &BoundaryColumn {
                    gas: GAS,
                    gravity: 9.81,
                    top_factor: 1.0,
                    top,
                    depth: 1300.0,
                    ps,
                    theta: air,
                    humidity: q,
                    layer_humidity: q,
                    air,
                    density: ps / (GAS.gas_constant * air),
                    theta_above: t_top / exner_top,
                    humidity_above: 0.0,
                    exner_above: exner_top,
                    exner_top,
                    sensible: 20.0,
                    evaporation: 3e-5,
                    cloud_top_cooling: 0.0,
                    exact_condensation_level: exact,
                },
                &sl,
            )
            .cumulus
        };
        let virtual_temperature = |(t, q): (f64, f64)| t * (1.0 + 0.608 * q);
        // With the top's temperature between the two lifts' parcels, the
        // trigger follows the flag's lift.
        let mut flips = 0;
        for i in 0..=20 {
            let air = 285.0 + f64::from(i);
            for j in 0..=9 {
                let q = (0.8 + 0.02 * f64::from(j)) * SaturationTable::get().humidity(air, ps);
                let (before, exact) = (
                    lift(GAS, air, q, ps, top * ps),
                    lift_exact(GAS, air, q, ps, top * ps),
                );
                if before.1 >= q || exact.1 >= q {
                    continue;
                }
                let t_top = 0.5 * (virtual_temperature(before) + virtual_temperature(exact));
                assert_eq!(
                    cumulus(air, q, t_top, false),
                    virtual_temperature(before) > t_top
                );
                assert_eq!(
                    cumulus(air, q, t_top, true),
                    virtual_temperature(exact) > t_top
                );
                flips += usize::from(cumulus(air, q, t_top, false) != cumulus(air, q, t_top, true));
            }
        }
        assert!(flips > 100, "{flips}");
    }

    #[test]
    fn the_top_profiles_entrained_air_has_the_entrainments_temperature_at_the_top() {
        // θ⁺ Π_top is the layer above extrapolated down to the top as the
        // entrainment velocity's jump takes it, `t_top`, to rounding.
        let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
        let n = levels.count();
        let (bottom, above) = (n - 1, n - 2);
        let (g, lapse) = (9.81, 6.5e-3);
        let sl = SurfaceLayerParams {
            top_profile: true,
            air_lapse_rate: 0.0065,
            ..SurfaceLayerParams::default()
        };
        let correction = TopCorrection::from_params(&sl, lapse, &levels, GAS, g);
        let top = levels.interfaces()[bottom];
        let mean = levels.mean_sigma(GAS);
        let top_factor = boundary_top_factor(GAS, g, lapse, &sl, top, mean[above]);
        for (ps, theta_above, theta) in [(1e5, 290.0, 285.0), (7e4, 262.0, 268.0)] {
            let (mut exner, mut interface) = ([0.0; MAX_LAYERS], [0.0; MAX_LAYERS]);
            levels.exner_into(GAS, ps, &mut exner[..n], &mut interface[..n]);
            let t_top = theta_above * exner[above] * top_factor;
            let plus = correction.entrained_theta(theta_above) * interface[above];
            assert!((plus - t_top).abs() < 1e-13 * t_top, "{plus} {t_top}");
            // And as `boundary_layer_top` forms it (its density at the top).
            let air = theta * interface[bottom];
            let layer_top = boundary_layer_top(
                &BoundaryColumn {
                    gas: GAS,
                    gravity: g,
                    top_factor,
                    top,
                    depth: 1300.0,
                    ps,
                    theta,
                    humidity: 0.0,
                    layer_humidity: 0.0,
                    air,
                    density: ps / (GAS.gas_constant * air),
                    theta_above,
                    humidity_above: 0.0,
                    exner_above: exner[above],
                    exner_top: interface[above],
                    sensible: 20.0,
                    evaporation: 0.0,
                    cloud_top_cooling: 0.0,
                    exact_condensation_level: false,
                },
                &sl,
            );
            let density = top * ps / (GAS.gas_constant * plus);
            assert!((layer_top.density - density).abs() < 1e-13 * density);
        }
    }

    /// The years among the first 30 that end in a jump.
    fn jump_years(jumps: u32, first_year: u32, every: u32) -> Vec<u32> {
        let spin_up = OceanSpinUp {
            jumps,
            first_year,
            every,
            ..OceanSpinUp::default()
        };
        (1..=30).filter(|&y| spin_up.ends_in_jump(y)).collect()
    }

    #[test]
    fn the_spin_up_presets_jump_at_their_years() {
        let jumps = |spin_up: OceanSpinUp| -> Vec<u32> {
            (1..=30).filter(|&y| spin_up.ends_in_jump(y)).collect()
        };
        let currents = OceanSpinUp::with_currents();
        assert_eq!(jumps(currents), [4, 7]);
        assert_eq!(currents.layers, JumpLayers::Deep);
        assert_eq!((currents.extra_years, currents.limit), (20.0, 3.0));
        let still = OceanSpinUp::still();
        assert_eq!(jumps(still), [2, 3, 4]);
        assert_eq!(still.layers, JumpLayers::Both);
        assert_eq!((still.extra_years, still.limit), (3.0, 3.0));
        assert_eq!(OceanSpinUp::default().jumps, 0, "no jumps by default");
    }

    #[test]
    fn ocean_jumps_end_the_scheduled_years() {
        let default = OceanSpinUp::default();
        assert_eq!((default.first_year, default.every), (2, 1));
        assert_eq!(default.layers, JumpLayers::Both);
        assert_eq!(jump_years(3, 2, 1), [2, 3, 4], "the default schedule");
        assert_eq!(jump_years(0, 2, 1), [] as [u32; 0], "no jumps");
        assert_eq!(jump_years(3, 4, 1), [4, 5, 6]);
        assert_eq!(jump_years(3, 3, 2), [3, 5, 7]);
        assert_eq!(jump_years(2, 1, 3), [1, 4]);
        assert_eq!(jump_years(1, 5, 4), [5]);
        let last = |jumps, first_year, every| {
            OceanSpinUp {
                jumps,
                first_year,
                every,
                ..default
            }
            .last_jump_year()
        };
        assert_eq!(last(3, 2, 1), Some(4));
        assert_eq!(last(3, 3, 2), Some(7));
        assert_eq!(last(0, 2, 1), None);
    }

    fn mixed_surface() -> TiledSurface {
        TiledSurface {
            fraction: 0.3,
            ice: 0.0,
            albedo: [[0.08; 2], [0.2; 2], [0.5; 2]],
            temperature: [290.0, 305.0, 260.0],
        }
    }

    #[test]
    fn soil_supplies_evaporation_in_proportion_to_its_water_below_the_critical_level() {
        let land = LandParams::default();
        let critical = land.critical_wetness * land.soil_water_capacity;
        assert_eq!(land.wetness(0.0), 0.0);
        assert_eq!(land.wetness(0.5 * critical), 0.5);
        assert_eq!(land.wetness(critical), 1.0);
        assert_eq!(land.wetness(land.soil_water_capacity), 1.0);
    }

    #[test]
    fn the_bucket_overflows_only_what_it_cannot_hold() {
        let land = LandParams::default();
        let capacity = land.soil_water_capacity;
        assert_eq!(land.fill(50.0, 10.0), (60.0, 0.0));
        assert_eq!(land.fill(50.0, -10.0), (40.0, 0.0));
        let (water, overflow) = land.fill(capacity - 1.0, 5.0);
        assert_eq!(water, capacity);
        assert!((overflow - 4.0).abs() < 1e-12);
    }

    #[test]
    fn snow_brightens_the_land_as_it_covers_it() {
        let land = LandParams::default();
        assert_eq!(land.albedo_under(0.0, 1.0), land.albedo);
        assert_eq!(land.albedo_under(land.snow_covering, 1.0), land.snow_albedo);
        assert_eq!(
            land.albedo_under(5.0 * land.snow_covering, 1.0),
            land.snow_albedo
        );
        let half = land.albedo_under(0.5 * land.snow_covering, 1.0);
        assert!((half - 0.5 * (land.albedo + land.snow_albedo)).abs() < 1e-12);
    }

    #[test]
    fn the_vapour_resistance_acts_on_the_snow_free_share_alone() {
        // Off: none under any snow, exactly.
        let off = LandParams::default();
        assert_eq!(off.surface_resistance, 0.0);
        for snow in [0.0, 0.5 * off.snow_covering, off.snow_covering, 500.0] {
            assert_eq!(off.vapour_resistance(snow).to_bits(), 0.0f64.to_bits());
        }
        let land = LandParams {
            surface_resistance: 70.0,
            ..LandParams::default()
        };
        // Bare ground: the parameter itself.
        assert_eq!(land.vapour_resistance(0.0), 70.0);
        // Full cover, and deeper snow: none.
        assert_eq!(land.vapour_resistance(land.snow_covering), 0.0);
        assert_eq!(land.vapour_resistance(500.0), 0.0);
        // Between: linear in the snow-free share 1 − snow / snow_covering.
        for share in [0.1, 0.25, 0.5, 0.9] {
            let snow = (1.0 - share) * land.snow_covering;
            let r = land.vapour_resistance(snow);
            assert!((r - 70.0 * share).abs() < 1e-12, "{share}: {r}");
        }
    }

    /// Hand-made air and exchange for [`CellAir`]'s fluxes, with the
    /// surface's saturation humidity `qs` (kg kg⁻¹).
    fn hand_made(qs: f64) -> (CellAir, Exchange) {
        let air = CellAir {
            temperature: 288.0,
            humidity: 8.0e-3,
            density: 1.2,
            heat_capacity: 1004.0,
        };
        let x = Exchange {
            speed: 6.0,
            heat: 1.3e-3,
            moisture: 1.25e-3,
            surface_saturation: qs,
            ..Exchange::default()
        };
        (air, x)
    }

    #[test]
    fn a_resistance_slows_evaporation_in_series_with_the_air() {
        let (air, x) = hand_made(12.0e-3);
        let (wetness, r) = (0.6, 70.0);
        // The exchange's own conductance for moisture, g = C_q · V (m s⁻¹):
        // E = ρ · g / (1 + r g) · Δq · wetness.
        let g = x.moisture * x.speed;
        let deficit = x.surface_saturation - air.humidity;
        let known = air.density * g / (1.0 + r * g) * deficit * wetness;
        let e = air.evaporation(&x, wetness, r);
        assert!((e / known - 1.0).abs() < 1e-12, "{e} against {known}");
        // Slower than with none: the air's own conductance alone.
        assert!(e < air.evaporation(&x, wetness, 0.0));
    }

    #[test]
    fn no_resistance_and_dew_leave_the_surface_fluxes_bit_for_bit() {
        let t = 290.0;
        let latent = LATENT_HEAT;
        // Each flux as written before the resistance was an argument.
        let evaporation = |air: &CellAir, x: &Exchange, wetness: f64| {
            let deficit = x.surface_saturation - air.humidity;
            air.density * x.moisture * x.speed * deficit * supply(deficit, wetness)
        };
        let losses = |air: &CellAir, x: &Exchange, wetness: f64| {
            let (a, q_air, density) = (air.temperature, air.humidity, air.density);
            let heat = density * air.heat_capacity * x.heat * x.speed;
            let water = latent * density * x.moisture * x.speed;
            let qs = x.surface_saturation;
            let dqs = qs * LATENT_HEAT / (VAPOUR_GAS_CONSTANT * t * t);
            let water = water * supply(qs - q_air, wetness);
            (heat * (t - a) + water * (qs - q_air), heat + water * dqs)
        };
        let bits = |(a, b): (f64, f64)| (a.to_bits(), b.to_bits());
        // Evaporating, and dew (a negative deficit).
        for qs in [12.0e-3, 5.0e-3] {
            let (air, x) = hand_made(qs);
            for wetness in [0.0, 0.6, 1.0] {
                let e = evaporation(&air, &x, wetness).to_bits();
                let l = bits(losses(&air, &x, wetness));
                assert_eq!(air.evaporation(&x, wetness, 0.0).to_bits(), e);
                assert_eq!(bits(air.losses(&x, t, wetness, 0.0, latent)), l);
                if qs < air.humidity {
                    // Dew condenses as with no resistance.
                    assert_eq!(air.evaporation(&x, wetness, 70.0).to_bits(), e);
                    assert_eq!(bits(air.losses(&x, t, wetness, 70.0, latent)), l);
                }
            }
        }
    }

    #[test]
    fn the_latent_loss_is_the_latent_heat_of_the_resisted_evaporation() {
        let t = 290.0;
        let (air, x) = hand_made(12.0e-3);
        let (wetness, r) = (0.6, 70.0);
        for latent in [LATENT_HEAT, LATENT_HEAT + FUSION_HEAT] {
            let (loss, _) = air.losses(&x, t, wetness, r, latent);
            let latent_loss = loss - air.sensible(&x, t);
            let expected = latent * air.evaporation(&x, wetness, r);
            assert!(
                (latent_loss / expected - 1.0).abs() < 1e-12,
                "{latent_loss} against {expected}"
            );
        }
    }

    #[test]
    fn only_an_ice_sheet_takes_the_ice_sheet_surface() {
        let land = LandParams::default();
        for snow in [0.0, 5.0, land.snow_covering, 500.0] {
            assert_eq!(
                land.surface_albedo(snow, 1.0, false),
                land.albedo_under(snow, 1.0)
            );
        }
        assert_eq!(land.surface_roughness(false), land.roughness);
        assert_eq!(land.surface_albedo(500.0, 1.0, true), land.ice_sheet_albedo);
        assert_eq!(land.surface_roughness(true), land.ice_sheet_roughness);
    }

    /// The default land with the anchored dry brightening, 0.193.
    fn dry_brightened() -> LandParams {
        LandParams {
            dry_brightening: 0.193,
            ..LandParams::default()
        }
    }

    #[test]
    fn dry_land_is_brighter_by_its_years_mean_wetness() {
        let land = dry_brightened();
        let (a, b, w) = (land.albedo, land.dry_brightening, land.dry_wetness);
        assert_eq!(w, 0.3);
        // Bone dry: the whole brightening; half the wetness: half of it;
        // at the wetness and above: none.
        assert_eq!(land.albedo_under(0.0, 0.0), a + b);
        let half = land.albedo_under(0.0, 0.5 * w);
        assert!((half - (a + 0.5 * b)).abs() < 1e-15, "{half}");
        assert_eq!(land.albedo_under(0.0, w), a);
        assert_eq!(land.albedo_under(0.0, 1.0), a);
        // Linear in between.
        for share in [0.1, 0.25, 0.75, 0.9] {
            let albedo = land.albedo_under(0.0, share * w);
            let known = a + b * (1.0 - share);
            assert!((albedo - known).abs() < 1e-15, "{share}: {albedo}");
        }
        // As the surface: the same, below an ice sheet's.
        assert_eq!(land.surface_albedo(0.0, 0.0, false), a + b);
        assert_eq!(land.surface_albedo(0.0, 1.0, false), a);
    }

    #[test]
    fn snow_covers_dry_and_wet_land_alike_and_an_ice_sheet_overrides() {
        let land = dry_brightened();
        let full = land.snow_covering;
        for mean in [0.0, 0.15, 0.3, 1.0] {
            // Full cover, and deeper snow: the snow's albedo, dry or wet.
            for snow in [full, 5.0 * full] {
                assert_eq!(land.albedo_under(snow, mean), land.snow_albedo, "{mean}");
            }
            // Half cover: halfway from the bare albedo to the snow's.
            let bare = land.albedo_under(0.0, mean);
            let half = land.albedo_under(0.5 * full, mean);
            let known = 0.5 * (bare + land.snow_albedo);
            assert!((half - known).abs() < 1e-15, "{mean}: {half}");
            // An ice sheet: its own albedo, under any snow and wetness.
            for snow in [0.0, full, 500.0] {
                assert_eq!(land.surface_albedo(snow, mean, true), land.ice_sheet_albedo);
            }
        }
        // Part-covered dry land is brighter than part-covered wet land.
        assert!(land.albedo_under(0.5 * full, 0.0) > land.albedo_under(0.5 * full, 1.0));
    }

    #[test]
    fn without_dry_brightening_the_albedo_is_todays_bit_for_bit() {
        let land = LandParams::default();
        assert_eq!(land.dry_brightening, 0.0);
        assert!(!land.dry_brightens());
        for snow in [0.0, 3.0, land.snow_covering, 500.0] {
            // The expression before the year's mean wetness was an argument.
            let cover = (snow / land.snow_covering).min(1.0);
            let before = land.albedo + cover * (land.snow_albedo - land.albedo);
            for mean in [-1.0, 0.0, 0.15, 0.3, 1.0, 2.0, f64::NAN] {
                assert_eq!(land.albedo_under(snow, mean).to_bits(), before.to_bits());
                assert_eq!(
                    land.surface_albedo(snow, mean, false).to_bits(),
                    before.to_bits()
                );
                assert_eq!(
                    land.surface_albedo(snow, mean, true).to_bits(),
                    land.ice_sheet_albedo.to_bits()
                );
            }
        }
        // The wetness at which land is darkest changes nothing either.
        let other = LandParams {
            dry_wetness: 0.7,
            ..LandParams::default()
        };
        assert_eq!(
            other.albedo_under(0.0, 0.0).to_bits(),
            land.albedo.to_bits()
        );
    }

    #[test]
    fn the_land_refuses_a_dry_brightening_it_cannot_use() {
        assert_eq!(LandParams::default().check(), Ok(()));
        assert_eq!(dry_brightened().check(), Ok(()));
        for (brightening, wetness) in [
            (-0.1, 0.3),
            (f64::INFINITY, 0.3),
            (f64::NAN, 0.3),
            (0.193, 0.0),
            (0.193, -0.3),
            (0.193, f64::INFINITY),
            (0.193, f64::NAN),
            (0.0, 0.0),
        ] {
            let land = LandParams {
                dry_brightening: brightening,
                dry_wetness: wetness,
                ..LandParams::default()
            };
            assert!(land.check().is_err(), "{brightening}, {wetness}");
        }
    }

    /// The year's mean wetness after `steps` steps of `dt` (s) on a planet
    /// whose year is `year` (s), from `mean`, with the soil holding `water`
    /// (kg m⁻²) throughout.
    fn followed(land: &LandParams, mean: f64, water: f64, dt: f64, steps: u32, year: f64) -> f64 {
        let factor = year_mean_factor(dt, year);
        (0..steps).fold(mean, |m, _| land.year_mean_wetness(m, water, factor))
    }

    #[test]
    fn the_years_mean_wetness_stays_put_under_a_constant_wetness() {
        let land = dry_brightened();
        let year = Planet::earth().year_seconds();
        let critical = land.critical_water();
        for (mean, water) in [(1.0, critical), (0.0, 0.0), (0.4, 0.4 * critical)] {
            let after = followed(&land, mean, water, 1800.0, 10_000, year);
            assert!((after - mean).abs() < 1e-15, "{mean}: {after}");
        }
        // The wetness of the moment as the evaporation reads it: snow counts
        // as water, and water above the critical level as wet as it.
        let factor = year_mean_factor(1800.0, year);
        assert_eq!(land.year_mean_wetness(1.0, 2.0 * critical, factor), 1.0);
        assert_eq!(
            land.year_mean_wetness(0.5, 0.25 * critical + 0.25 * critical, factor),
            0.5
        );
    }

    #[test]
    fn the_years_mean_wetness_closes_one_less_one_over_e_of_a_gap_in_a_year() {
        let land = dry_brightened();
        let year = Planet::earth().year_seconds();
        // A step change: wet soil dried out, held dry for a year.
        let dt = year / 17_532.0;
        let after = followed(&land, 1.0, 0.0, dt, 17_532, year);
        let known = fms_math::exp(-1.0);
        assert!((after - known).abs() < 1e-11, "{after} against {known}");
        // And dry soil wetted: the same share of the gap, from below.
        let after = followed(&land, 0.0, land.critical_water(), dt, 17_532, year);
        assert!((after - (1.0 - known)).abs() < 1e-11, "{after}");
    }

    #[test]
    fn the_years_mean_wetness_is_the_same_whatever_the_step() {
        let land = dry_brightened();
        let year = Planet::earth().year_seconds();
        let water = 0.2 * land.critical_water();
        // A third of a year in steps of 20 minutes, of 30 and of a day.
        let span = year / 3.0;
        let means: Vec<f64> = [1200.0, 1800.0, 86_400.0]
            .iter()
            .map(|&dt| {
                let steps = (span / dt).round() as u32;
                followed(&land, 1.0, water, span / f64::from(steps), steps, year)
            })
            .collect();
        let known = 0.2 + 0.8 * fms_math::exp(-1.0 / 3.0);
        for m in &means {
            assert!((m - known).abs() < 1e-11, "{means:?} against {known}");
        }
    }

    #[test]
    fn the_years_mean_wetness_follows_the_planets_year() {
        let land = dry_brightened();
        let year = Planet::earth().year_seconds();
        let dt = 1800.0;
        let steps = (year / dt).round() as u32;
        // One year on Earth, and two years on a planet whose year is twice
        // as long: the same mean.
        let earth = followed(&land, 1.0, 0.0, dt, steps, year);
        let long = followed(&land, 1.0, 0.0, dt, 2 * steps, 2.0 * year);
        assert!((earth - long).abs() < 1e-11, "{earth} against {long}");
        // While one year there has closed less of the gap.
        let half = followed(&land, 1.0, 0.0, dt, steps, 2.0 * year);
        assert!(half > earth, "{half} against {earth}");
        let known = fms_math::exp(-f64::from(steps) * dt / (2.0 * year));
        assert!((half - known).abs() < 1e-11, "{half} against {known}");
    }

    #[test]
    fn the_years_mean_wetness_stays_within_0_and_1() {
        let land = dry_brightened();
        let critical = land.critical_water();
        let year = Planet::earth().year_seconds();
        // Wetness swinging between bone dry and flooded, over steps from
        // minutes to many years.
        for dt in [60.0, 1800.0, 86_400.0, year, 50.0 * year] {
            let factor = year_mean_factor(dt, year);
            assert!(factor > 0.0 && factor <= 1.0, "{dt}: {factor}");
            let mut mean: f64 = 1.0;
            for k in 0..5000 {
                let water = match k % 7 {
                    0..=2 => 0.0,
                    3 => 0.3 * critical,
                    4 => critical,
                    _ => land.soil_water_capacity + 500.0,
                };
                mean = land.year_mean_wetness(mean, water, factor);
                assert!((0.0..=1.0).contains(&mean), "{dt}, {k}: {mean}");
            }
        }
    }

    #[test]
    fn losing_full_cover_restarts_the_clock() {
        let land = LandParams::default();
        let full = land.snow_covering;
        assert_eq!(land.cover_age(100.0, full, 10.0), 110.0);
        assert_eq!(land.cover_age(0.0, 5.0 * full, 10.0), 10.0);
        assert_eq!(land.cover_age(1.0e9, 0.99 * full, 10.0), 0.0);
    }

    #[test]
    fn snow_melts_by_the_heat_available_but_no_more_than_there_is() {
        let dt = 1000.0;
        let surplus = 334.0;
        let melted = snow_melted(10.0, surplus, dt);
        assert!((melted * FUSION_HEAT - surplus * dt).abs() < 1e-9);
        assert_eq!(snow_melted(0.25, surplus, dt), 0.25);
        assert_eq!(snow_melted(10.0, -surplus, dt), 0.0);
    }

    #[test]
    fn the_skin_balance_finds_its_exact_root() {
        let (target, air, soil, drag, conductance) = (300.0, 290.0, 285.0, 40.0, 7.0);
        let absorbed = black_body(target) + drag * (target - air) + conductance * (target - soil);
        let turbulent = |t: f64| (drag * (t - air), drag);
        let t = solve_skin(280.0, absorbed, soil, conductance, turbulent);
        assert!((t - target).abs() < 1e-3, "{t}");
    }

    #[test]
    fn a_skin_with_only_radiation_sits_at_its_black_body_temperature() {
        let t = solve_skin(260.0, 400.0, 0.0, 0.0, |_| (0.0, 0.0));
        let exact = fms_math::pow(400.0 / STEFAN_BOLTZMANN, 0.25);
        assert!((t - exact).abs() < 1e-3, "{t} vs {exact}");
    }

    #[test]
    fn skin_and_soil_follow_the_analytic_solution_at_any_step() {
        // With a linear air flux in place of the emission (cancelled in the
        // closure), the soil relaxes to `T_eq` at a rate `κ/C`, with
        // `κ = Λ B/(Λ + B)`; implicit steps shrink its distance by exactly
        // `1/(1 + κ Δt/C)`, and are stable however long.
        let land = LandParams::default();
        let (lambda, capacity) = (land.skin_conductance, land.heat_capacity());
        let (b, air, absorbed, start) = (40.0, 290.0, 200.0, 280.0);
        let equilibrium = air + absorbed / b;
        let kappa = lambda * b / (lambda + b);
        let run = |dt: f64, steps: i32| {
            let turbulent = |t: f64| {
                let cubed = 4.0 * STEFAN_BOLTZMANN * t * t * t;
                (b * (t - air) - black_body(t), b - cubed)
            };
            let (mut skin, mut soil) = (start, start);
            let mut previous = (equilibrium - soil).abs();
            for _ in 0..steps {
                let g = land.step_conductance(dt);
                skin = solve_skin(skin, absorbed, soil, g, turbulent);
                soil += dt * (absorbed - b * (skin - air)) / capacity;
                let distance = (equilibrium - soil).abs();
                assert!(distance <= previous, "overshot at Δt {dt}");
                previous = distance;
            }
            soil
        };
        let distance = start - equilibrium;
        for (dt, steps) in [(900.0, 960), (86_400.0, 10), (864_000.0, 10)] {
            let exact = equilibrium + distance / (1.0 + kappa * dt / capacity).powi(steps);
            let soil = run(dt, steps);
            assert!((soil - exact).abs() < 1e-6, "Δt {dt}: {soil} vs {exact}");
        }
        // Short steps converge on the continuous solution.
        let time = 900.0 * 960.0;
        let continuous = equilibrium + distance * fms_math::exp(-kappa * time / capacity);
        assert!((run(900.0, 960) - continuous).abs() < 0.03);
    }

    /// The surface pressure of the open-water cases (Pa).
    const WATER_PS: f64 = 1e5;

    /// Open water absorbing `absorbed` (W m⁻²) under air at `air` (K) of
    /// relative humidity `rh` with a bottom-layer wind of `wind` (m s⁻¹), at
    /// [`WATER_PS`]; with the air, and the ocean's exchange as the surface
    /// fluxes make it.
    fn water(
        absorbed: f64,
        air: f64,
        rh: f64,
        wind: f64,
    ) -> (OpenWater, CellAir, impl Fn(f64) -> Exchange) {
        let sl = SurfaceLayerParams::default();
        let exner = GAS.exner(WATER_PS);
        let q = rh * SaturationTable::get().humidity(air, WATER_PS);
        let cell = CellAir {
            temperature: air,
            humidity: q,
            density: WATER_PS / (GAS.gas_constant * air),
            heat_capacity: GAS.heat_capacity,
        };
        let x_at = move |t: f64| {
            exchange(
                &sl,
                Surface::Ocean,
                &SurfaceAir {
                    wind,
                    height: 700.0,
                    theta: air / exner,
                    humidity: q,
                    surface_temperature: t,
                    ps: WATER_PS,
                    surface_exner: exner,
                    convective_velocity: 0.5,
                    gravity: 9.81,
                    wetness: 1.0,
                },
            )
        };
        (open_water(absorbed, &cell, x_at), cell, x_at)
    }

    /// What the balance of `w`, absorbing `absorbed`, leaves (W m⁻²).
    fn water_residual(absorbed: f64, w: &OpenWater) -> f64 {
        absorbed - black_body(w.temperature) - w.sensible - LATENT_HEAT * w.evaporation
    }

    #[test]
    fn open_water_balances_what_it_absorbs() {
        let (mut worst, mut most) = (0.0f64, 0);
        for air in [240.0, 260.0, 280.0, 290.0, 300.0, 310.0] {
            for rh in [0.15, 0.5, 0.8, 1.0] {
                for wind in [0.5, 3.0, 10.0, 20.0] {
                    for gain in [-150.0, -50.0, 0.0, 100.0, 300.0, 600.0] {
                        let absorbed = black_body(air) + gain;
                        let (w, _, _) = water(absorbed, air, rh, wind);
                        let residual = water_residual(absorbed, &w);
                        assert!(
                            w.converged && residual.abs() < 0.5,
                            "{air} K, {rh}, {wind} m/s, {gain:+} W/m²: {w:?}, {residual}"
                        );
                        worst = worst.max(residual.abs());
                        most = most.max(w.iterations);
                    }
                }
            }
        }
        eprintln!("open water: largest residual {worst:.2e} W/m², most passes {most}");
    }

    #[test]
    fn open_water_in_balance_with_saturated_air_stays_at_its_temperature() {
        for air in [250.0, 275.0, 300.0] {
            for wind in [0.5, 5.0, 15.0] {
                let (w, _, _) = water(black_body(air), air, 1.0, wind);
                assert!((w.temperature - air).abs() < SKIN_TOLERANCE, "{w:?}");
                assert!(w.sensible.abs() < 0.5, "{w:?}");
                assert!((LATENT_HEAT * w.evaporation).abs() < 0.5, "{w:?}");
            }
        }
    }

    #[test]
    fn open_water_evaporates_more_under_more_light_and_drier_air() {
        for (air, wind) in [(270.0, 3.0), (290.0, 6.0), (305.0, 2.0)] {
            // More absorbed: warmer, and more evaporation.
            let mut last: Option<OpenWater> = None;
            for gain in [-100.0, 0.0, 100.0, 300.0, 600.0] {
                let (w, _, _) = water(black_body(air) + gain, air, 0.7, wind);
                if let Some(l) = last {
                    assert!(w.temperature > l.temperature, "{w:?} after {l:?}");
                    assert!(w.evaporation > l.evaporation, "{w:?} after {l:?}");
                }
                last = Some(w);
            }
            // Drier air: cooler, and more evaporation.
            let mut last: Option<OpenWater> = None;
            for rh in [1.0, 0.8, 0.5, 0.2] {
                let (w, _, _) = water(black_body(air) + 150.0, air, rh, wind);
                if let Some(l) = last {
                    assert!(w.temperature < l.temperature, "{w:?} after {l:?}");
                    assert!(w.evaporation > l.evaporation, "{w:?} after {l:?}");
                }
                last = Some(w);
            }
        }
    }

    /// Penman's (1948) latent heat flux (W m⁻²) for open water absorbing
    /// `absorbed` under `cell`, its emission linearised too, with the fixed
    /// exchange `x`; with `k = ρ L C_E U` and `s = dq*/dT` at the air's
    /// temperature.
    fn penman(absorbed: f64, cell: &CellAir, x: &Exchange) -> (f64, f64, f64) {
        let t = cell.temperature;
        let h = cell.density * cell.heat_capacity * x.heat * x.speed;
        let k = cell.density * LATENT_HEAT * x.moisture * x.speed;
        let r = 4.0 * STEFAN_BOLTZMANN * t * t * t;
        let table = SaturationTable::get();
        let s = (table.humidity(t + 0.01, WATER_PS) - table.humidity(t - 0.01, WATER_PS)) / 0.02;
        let d = table.humidity(t, WATER_PS) - cell.humidity;
        let dt = (absorbed - black_body(t) - k * d) / (r + h + k * s);
        (k * (d + s * dt), k, s)
    }

    #[test]
    fn open_water_agrees_with_penman_to_its_linearisations() {
        // Penman's combination has one fixed exchange; the exact balance's
        // follows the water's temperature through the air's stability. So
        // the exchange is taken at the solved water temperature, and the two
        // then differ only by linearising emission and saturation, whose
        // leading term is ½ k s α ΔT² g/(g + k s): the bound is that with a
        // factor of two or more to spare, plus the skin tolerance's flux.
        let (mut checked, mut worst_ratio) = (0, 0.0f64);
        // Reported: the gap against Penman with the exchange at the air's
        // temperature, as a share where the flux is at least 20 W/m², and in
        // W/m² below.
        let (mut share, mut flux) = ((0.0f64, String::new()), (0.0f64, String::new()));
        for air in [260.0, 275.0, 285.0, 295.0, 305.0] {
            for rh in [0.72, 0.8, 0.9, 1.0] {
                for wind in [1.0, 3.0, 8.0, 15.0] {
                    for gain in [-60.0, -20.0, 0.0, 30.0, 80.0, 150.0] {
                        let absorbed = black_body(air) + gain;
                        let (w, cell, x_at) = water(absorbed, air, rh, wind);
                        let latent = LATENT_HEAT * w.evaporation;
                        let (expected, k, s) = penman(absorbed, &cell, &x_at(w.temperature));
                        let dt = w.temperature - air;
                        let alpha = LATENT_HEAT / (VAPOUR_GAS_CONSTANT * air * air);
                        let bound = k * s * alpha * dt * dt + 0.1;
                        let gap = (latent - expected).abs();
                        let case = format!(
                            "{air} K, {rh}, {wind} m/s, {gain:+} W/m²: {latent:.2} vs Penman's"
                        );
                        assert!(
                            gap <= bound,
                            "{case} {expected:.4} W/m² (gap {gap:.4}, bound {bound:.4}), water at {} K",
                            w.temperature
                        );
                        checked += 1;
                        worst_ratio = worst_ratio.max(gap / bound);
                        let (at_air, _, _) = penman(absorbed, &cell, &x_at(air));
                        let off = latent - at_air;
                        let case = format!("{case} {at_air:.2} at the air's exchange");
                        if latent.abs() >= 20.0 {
                            if (off / at_air).abs() > share.0.abs() {
                                share = (off / at_air, case);
                            }
                        } else if off.abs() > flux.0.abs() {
                            flux = (off, case);
                        }
                    }
                }
            }
        }
        eprintln!(
            "Penman at the water's exchange: {checked} cases, largest gap {:.3} of its bound",
            worst_ratio
        );
        eprintln!(
            "Penman at the air's exchange: largest gap {:+.1}% ({}); below 20 W/m², {:+.2} W/m² ({})",
            100.0 * share.0,
            share.1,
            flux.0,
            flux.1
        );
        // Reported only: hot dry air under strong sunlight.
        let absorbed = 900.0;
        let (w, cell, x_at) = water(absorbed, 310.0, 0.15, 5.0);
        let latent = LATENT_HEAT * w.evaporation;
        let (at_water, _, _) = penman(absorbed, &cell, &x_at(w.temperature));
        let (at_air, _, _) = penman(absorbed, &cell, &x_at(310.0));
        eprintln!(
            "Penman, 310 K at 15%, 900 W/m², 5 m/s: {latent:.1} W/m² at {:.2} K; Penman's {at_water:.1} \
             W/m² at the water's exchange, {at_air:.1} W/m² at the air's",
            w.temperature
        );
    }

    #[test]
    fn cold_open_water_evaporates_or_gathers_dew_a_little() {
        for rh in [0.3, 0.7, 1.0] {
            for gain in [-40.0, 0.0, 40.0] {
                let (w, _, _) = water(black_body(240.0) + gain, 240.0, rh, 5.0);
                let latent = LATENT_HEAT * w.evaporation;
                assert!(
                    latent.is_finite() && latent.abs() < 10.0,
                    "{rh}, {gain:+}: {w:?}"
                );
            }
        }
    }

    #[test]
    fn splitting_radiation_between_tiles_conserves_it() {
        let s = mixed_surface();
        let t = s.split(180.0, 110.0, 400.0);
        let mean = |x: [f64; 3]| (1.0 - s.fraction) * x[OCEAN] + s.fraction * x[LAND];
        assert!((mean(t.shortwave) - 180.0).abs() < 1e-10);
        assert!((mean(t.longwave_up) - 400.0).abs() < 1e-10);
        // The brighter tile absorbs less, the warmer tile emits more.
        assert!(t.shortwave[LAND] < t.shortwave[OCEAN]);
        assert!(t.longwave_up[LAND] > t.longwave_up[OCEAN]);
    }

    #[test]
    fn the_radiating_temperature_has_the_tiles_mean_emission() {
        let s = mixed_surface();
        let t = s.radiating_temperature();
        assert!((t * t * t * t / s.fourth_powers().1 - 1.0).abs() < 1e-14);
        assert!(t > 290.0 && t < 305.0);
    }

    #[test]
    fn equal_band_albedos_split_sunlight_as_one_band_does_bit_for_bit() {
        let s = mixed_surface();
        let co_albedo = 1.0 - s.mean_albedo()[VISIBLE];
        for visible in [0.0, 65.3, 180.0] {
            let t = s.split(180.0, visible, 400.0);
            for tile in [OCEAN, LAND] {
                let one_band = 180.0 * ((1.0 - s.albedo[tile][VISIBLE]) / co_albedo);
                assert_eq!(t.shortwave[tile], one_band);
            }
        }
    }

    #[test]
    fn tiles_split_sunlight_band_by_band() {
        let s = TiledSurface {
            albedo: [[0.06, 0.1], [0.5, 0.3], [0.5, 0.3]],
            ..mixed_surface()
        };
        let (visible, infrared) = (110.0, 70.0);
        let t = s.split(visible + infrared, visible, 400.0);
        let mean = s.mean_albedo();
        for tile in [OCEAN, LAND] {
            let a = s.albedo[tile];
            let expected = visible / (1.0 - mean[VISIBLE]) * (1.0 - a[VISIBLE])
                + infrared / (1.0 - mean[NEAR_INFRARED]) * (1.0 - a[NEAR_INFRARED]);
            assert!((t.shortwave[tile] - expected).abs() < 1e-12);
        }
        let total = (1.0 - s.fraction) * t.shortwave[OCEAN] + s.fraction * t.shortwave[LAND];
        assert!((total - 180.0).abs() < 1e-12, "{total}");
    }

    #[test]
    fn an_ice_tile_shares_the_cells_radiation_conservatively() {
        let s = TiledSurface {
            ice: 0.4,
            albedo: [[0.06, 0.1], [0.5, 0.3], [0.57, 0.31]],
            temperature: [272.0, 280.0, 255.0],
            ..mixed_surface()
        };
        let w = s.weights();
        assert!((w[OCEAN] + w[LAND] + w[ICE] - 1.0).abs() < 1e-15);
        let t = s.split(180.0, 110.0, 300.0);
        let mean = |x: [f64; 3]| w[OCEAN] * x[OCEAN] + w[LAND] * x[LAND] + w[ICE] * x[ICE];
        assert!((mean(t.shortwave) - 180.0).abs() < 1e-10);
        assert!((mean(t.longwave_up) - 300.0).abs() < 1e-10);
        assert!(t.shortwave[ICE] < t.shortwave[OCEAN]);
    }

    #[test]
    fn splitting_the_beam_between_tiles_conserves_it() {
        let s = TiledSurface {
            ice: 0.4,
            albedo: [[0.06, 0.1], [0.5, 0.3], [0.57, 0.31]],
            temperature: [272.0, 280.0, 255.0],
            ..mixed_surface()
        };
        let w = s.weights();
        let mean = |x: [f64; 3]| w[OCEAN] * x[OCEAN] + w[LAND] * x[LAND] + w[ICE] * x[ICE];
        let light = [[40.0, 70.0, 0.6], [20.0, 50.0, 0.8]];
        for mu in [0.1, 0.5, 1.0] {
            let t = s.split_beam(180.0, 110.0, 300.0, light, mu);
            assert!((mean(t.shortwave) - 180.0).abs() < 1e-10);
            assert_eq!(t.longwave_up, s.split(180.0, 110.0, 300.0).longwave_up);
        }
        // Only open water's albedo for the beam follows the sun.
        let (low, high) = (s.direct_albedo(0.2), s.direct_albedo(0.9));
        assert!(low[OCEAN][VISIBLE] > s.albedo[OCEAN][VISIBLE]);
        assert!(high[OCEAN][VISIBLE] < s.albedo[OCEAN][VISIBLE]);
        for tile in [LAND, ICE] {
            assert_eq!(low[tile], s.albedo[tile]);
        }
        let m = s.mean_direct_albedo(0.2);
        for b in [VISIBLE, NEAR_INFRARED] {
            let expected = w[OCEAN] * low[OCEAN][b] + w[LAND] * low[LAND][b] + w[ICE] * low[ICE][b];
            assert_eq!(m[b], expected);
        }
    }

    #[test]
    fn a_tile_covering_the_whole_cell_is_used_exactly() {
        for (fraction, tile) in [(0.0, OCEAN), (1.0, LAND)] {
            let s = TiledSurface {
                fraction,
                ..mixed_surface()
            };
            let t = s.split(180.0, 110.0, 400.0);
            assert_eq!(s.radiating_temperature(), s.temperature[tile]);
            assert_eq!(s.mean_albedo(), s.albedo[tile]);
            assert_eq!(t.shortwave[tile], 180.0);
            assert_eq!(t.longwave_up[tile], 400.0);
        }
    }

    #[test]
    fn a_cell_all_land_gives_open_water_what_its_albedo_absorbs() {
        // The ocean tile's share of the sunlight, which open water at land
        // absorbs, is made on a cell with no sea too: in each band its
        // co-albedo over the land's, of the light the land absorbs; with a
        // beam, the light reaching the surface with water's albedo for it.
        let s = TiledSurface {
            fraction: 1.0,
            albedo: [[0.06, 0.1], [0.5, 0.3], [0.57, 0.31]],
            ..mixed_surface()
        };
        let (visible, infrared) = (110.0, 70.0);
        let t = s.split(visible + infrared, visible, 400.0);
        let expected = visible * (0.94 / 0.5) + infrared * (0.9 / 0.7);
        assert!(t.shortwave[OCEAN].is_finite());
        assert!((t.shortwave[OCEAN] - expected).abs() < 1e-12, "{t:?}");
        let light = [[40.0, 70.0, 0.6], [20.0, 50.0, 0.8]];
        let mu = 0.5;
        let t = s.split_beam(visible + infrared, visible, 400.0, light, mu);
        let direct = s.direct_albedo(mu);
        let mut expected = 0.0;
        for (b, (&[diffuse, beam, f], band)) in light.iter().zip([visible, infrared]).enumerate() {
            let absorbed = |tile: usize| {
                let a = s.albedo[tile][b];
                (1.0 - a) * diffuse + (1.0 - (f * direct[tile][b] + (1.0 - f) * a)) * beam
            };
            expected += band * absorbed(OCEAN) / absorbed(LAND);
        }
        assert!(t.shortwave[OCEAN].is_finite());
        assert!((t.shortwave[OCEAN] - expected).abs() < 1e-12, "{t:?}");
        assert_eq!(t.shortwave[LAND], visible + infrared);
    }

    #[test]
    fn blending_tiles_weights_them_by_land_fraction() {
        let ocean = TileFlux {
            sensible: 10.0,
            evaporation: 1e-5,
            drag: 1e-5,
            ..TileFlux::default()
        };
        let land = TileFlux {
            sensible: 50.0,
            evaporation: 3e-5,
            drag: 5e-5,
            ..TileFlux::default()
        };
        assert_eq!(TileFlux::blend(ocean, land, 0.0), ocean);
        assert_eq!(TileFlux::blend(ocean, land, 1.0), land);
        let mean = TileFlux::blend(ocean, land, 0.25);
        assert!((mean.sensible - 20.0).abs() < 1e-12);
        assert!((mean.drag - 2e-5).abs() < 1e-17);
    }

    #[test]
    fn an_isothermal_rest_profile_has_the_barometric_pressure() {
        let t = 260.0;
        let profile = RestProfile::new(GAS, 1.0e5, t, &[3.0e4, 7.0e4, 9.0e4], &[t; 3]);
        for z in [100.0, 1500.0, 6000.0, 12_000.0] {
            let phi = 9.81 * z;
            let expected = 1.0e5 * fms_math::exp(-phi / (GAS.gas_constant * t));
            let p = profile.pressure_at(phi);
            assert!(
                (p / expected - 1.0).abs() < 1e-12,
                "z {z}: {p} vs {expected}"
            );
        }
    }

    #[test]
    fn pressure_at_inverts_the_hypsometric_integral() {
        let (p, t) = ([3.0e4, 7.0e4, 9.0e4], [225.0, 265.0, 282.0]);
        let profile = RestProfile::new(GAS, 1.0e5, 290.0, &p, &t);
        // Layer thicknesses by the trapezoid in ln p, in segments of 1 Pa.
        for phi in [500.0, 8_000.0, 30_000.0, 60_000.0] {
            let target = profile.pressure_at(phi);
            let mut integral = 0.0;
            let mut a = 1.0e5;
            while a > target {
                let b = (a - 1.0_f64).max(target);
                let mid = 0.5 * (profile.temperature(a) + profile.temperature(b));
                integral += GAS.gas_constant * mid * fms_math::ln(a / b);
                a = b;
            }
            assert!((integral / phi - 1.0).abs() < 1e-4, "{integral} vs {phi}");
        }
    }

    /// The gravities (m s⁻²) of the planets of O-103: the lightest, Mars',
    /// Earth's, a super-Earth's and the heaviest.
    const GRAVITIES: [f64; 5] = [1.0, 3.7, 9.81, 14.5, 30.0];

    /// The parameters with the single column's lapse rate scaled with
    /// gravity, or not.
    fn with_gravity(on: bool) -> PhysicsParams {
        PhysicsParams {
            lapse_rate_with_gravity: on,
            ..PhysicsParams::default()
        }
    }

    #[test]
    fn with_gravity_the_single_columns_convection_allows_earths_difference_everywhere() {
        // Synthetic: a σ = 0.5 column at 1 bar, so the target keeps the two
        // layers' mean temperature T̄ and T₁ − T₀ of the target is the drop
        // the column may hold, `Γ · R T̄ / g · ln(p₁/p₀)`.
        let (sigma, ps) = (0.5, 1e5);
        let exner = Levels::two(sigma).layer_exner(GAS, ps);
        let exner = [exner[0], exner[1]];
        let p = exner.map(|e| REFERENCE_PRESSURE * fms_math::pow(e, 1.0 / GAS.kappa()));
        let log = fms_math::ln(p[1] / p[0]);
        let (off, on) = (with_gravity(false), with_gravity(true));
        let theta = |t: [f64; 2]| [t[0] / exner[0], t[1] / exner[1]];
        let target = |params: &PhysicsParams, g: f64, t: [f64; 2]| {
            convective_target(params, GAS, sigma, g, ps, theta(t))
        };
        let drop = |params: &PhysicsParams, g: f64, t: [f64; 2]| {
            let target = target(params, g, t).expect("the pair convects");
            target[1] * exner[1] - target[0] * exner[0]
        };
        // On: Earth's drop, `Γ R T̄ ln(p₁/p₀) / 9.81`, at every gravity. The
        // factor `g / 9.81` and the thickness's `1 / g` cancel only to
        // round-off (a few ulps), hence 1e-12.
        let t = [230.0, 300.0];
        let earth = off.lapse_rate * GAS.gas_constant * 265.0 * log / 9.81;
        let at_earth = target(&on, 9.81, t).unwrap();
        for g in GRAVITIES {
            let at = target(&on, g, t).unwrap();
            for k in 0..2 {
                assert!((at[k] / at_earth[k] - 1.0).abs() < 1e-12, "{g}: {at:?}");
            }
            let d = drop(&on, g, t);
            assert!((d / earth - 1.0).abs() < 1e-12, "{g}: {d} vs {earth}");
        }
        // At Earth's gravity on is off, bit for bit.
        assert_eq!(
            target(&on, 9.81, t).map(|t| t.map(f64::to_bits)),
            target(&off, 9.81, t).map(|t| t.map(f64::to_bits)),
        );
        // Off: the drop is 9.81 / g times Earth's. A pair this far apart
        // (T̄ 300 K) convects even at gravity 1, where the drop is ≈ 540 K.
        let wide = [6.0, 594.0];
        let earth = off.lapse_rate * GAS.gas_constant * 300.0 * log / 9.81;
        for g in GRAVITIES {
            let d = drop(&off, g, wide);
            let expected = earth * 9.81 / g;
            assert!((d / expected - 1.0).abs() < 1e-12, "{g}: {d} vs {expected}");
        }
        // So the 70 K pair holds at gravity 1 off, and convects on.
        assert!(target(&off, 1.0, t).is_none());
        assert!(target(&on, 1.0, t).is_some());
    }

    #[test]
    fn with_gravity_the_single_columns_surface_air_is_earths_everywhere() {
        // Synthetic: the lower layer of a σ = 0.5 column at 1 bar, at 280 K.
        // The surface air is `T_L (p_s / p_L)^β`; `β` read back from it.
        let ps = 1e5;
        let exner = Levels::two(0.5).layer_exner(GAS, ps)[1];
        let (t_lower, theta) = (280.0, 280.0 / exner);
        let p_lower = REFERENCE_PRESSURE * fms_math::pow(exner, 1.0 / GAS.kappa());
        let log = fms_math::ln(ps / p_lower);
        let (off, on) = (with_gravity(false), with_gravity(true));
        let air = |params: &PhysicsParams, g: f64| {
            surface_air_temperature(params, GAS, g, ps, exner, theta)
        };
        let beta = |params: &PhysicsParams, g: f64| fms_math::ln(air(params, g) / t_lower) / log;
        let earth = air(&off, 9.81);
        assert_eq!(air(&on, 9.81).to_bits(), earth.to_bits());
        let rate = off.lapse_rate * GAS.gas_constant;
        for g in GRAVITIES {
            // On: the same air at every gravity, `β = R Γ / 9.81`, to
            // round-off (`g / 9.81` and `1 / g` cancel to a few ulps).
            assert!((air(&on, g) / earth - 1.0).abs() < 1e-12, "{g}");
            assert!((beta(&on, g) * 9.81 / rate - 1.0).abs() < 1e-12, "{g}");
            // Off: `β = R Γ / g`.
            assert!((beta(&off, g) * g / rate - 1.0).abs() < 1e-12, "{g}");
        }
    }

    #[test]
    fn the_single_columns_lapse_rate_is_scaled_only_when_asked() {
        let (off, on) = (with_gravity(false), with_gravity(true));
        assert!(PhysicsParams::default().lapse_rate_with_gravity);
        for g in GRAVITIES {
            assert_eq!(off.single_column_lapse_rate(g), off.lapse_rate);
        }
        assert_eq!(
            on.single_column_lapse_rate(9.81).to_bits(),
            on.lapse_rate.to_bits()
        );
        assert_eq!(
            on.single_column_lapse_rate(1.0),
            on.lapse_rate * (1.0 / 9.81)
        );
        assert_eq!(
            on.single_column_lapse_rate(30.0),
            on.lapse_rate * (30.0 / 9.81)
        );
    }

    #[test]
    fn the_profile_passes_through_its_nodes() {
        let (p, t) = ([3.0e4, 7.0e4, 9.0e4], [225.0, 265.0, 282.0]);
        let profile = RestProfile::new(GAS, 1.0e5, 290.0, &p, &t);
        for (p, t) in p.iter().zip(t) {
            assert!((profile.temperature(*p) - t).abs() < 1e-9);
        }
        assert_eq!(profile.temperature(1.0e3), 225.0);
    }
}

#[cfg(test)]
mod screen_tests {
    use fms_grid::{LloydOptions, MeshGeometry, SphereMesh};

    use super::*;
    use crate::williamson::{GRAVITY, RADIUS};

    const GAS: Gas = Gas::EARTH_AIR;

    #[test]
    fn a_cells_2m_temperature_blends_its_tiles_as_their_fluxes() {
        let tiles = [290.0, 280.0, 260.0];
        // Sea without ice, land, both: the land's is its own.
        assert_eq!(cell_screen_temperatures(tiles, 0.0, 0.0), [290.0, 290.0]);
        assert_eq!(cell_screen_temperatures(tiles, 0.0, 1.0), [280.0, 280.0]);
        let [cell, land] = cell_screen_temperatures(tiles, 0.0, 0.25);
        assert!((cell - (0.75 * 290.0 + 0.25 * 280.0)).abs() < 1e-12);
        assert_eq!(land, 280.0);
        // Sea ice: the sea is its open water and ice by the ice's share;
        // with no land the land's is the cell's.
        let [cell, land] = cell_screen_temperatures(tiles, 0.5, 0.0);
        assert!((cell - 275.0).abs() < 1e-12);
        assert_eq!(land, cell);
        assert_eq!(cell_screen_temperatures(tiles, 1.0, 0.0), [260.0, 260.0]);
        let [cell, land] = cell_screen_temperatures(tiles, 0.5, 0.4);
        assert!((cell - (0.6 * 275.0 + 0.4 * 280.0)).abs() < 1e-12);
        assert_eq!(land, 280.0);
        // An all-land cell ignores the sea's tiles, whatever they hold.
        let [cell, land] = cell_screen_temperatures([f64::NAN, 280.0, f64::NAN], 0.3, 1.0);
        assert_eq!([cell, land], [280.0, 280.0]);
    }

    /// The physics on 162 cells with a continent and cold poles (sea ice and
    /// ice sheets), from `state`, the start's surface temperatures `start`
    /// and land fractions `land`, with the 2 m temperatures.
    fn physics<'a>(
        model: &LayeredModel<'a>,
        planet: &'a Planet,
        state: &LayeredState,
        start: Vec<f64>,
        land: Vec<f64>,
    ) -> ColumnPhysics<'a> {
        let params = PhysicsParams::default().with_step(1800.0, planet.solar_day());
        ColumnPhysics::with_land(model, planet, params, 0.0, state, start, land)
            .with_temperature_2m()
    }

    #[test]
    fn the_2m_temperatures_lie_between_the_skins_and_the_air_and_swap_with_the_hemispheres() {
        let (mesh, _) = SphereMesh::centroidal(4, LloydOptions::default());
        let geometry = MeshGeometry::new(&mesh);
        let planet = Planet::earth();
        let n = mesh.n_cells();
        let model = LayeredModel::new(
            Operators::new(&mesh, &geometry, RADIUS),
            GRAVITY,
            GAS,
            Levels::new(&CLIMATE_LEVELS),
            mesh.vertices()
                .iter()
                .map(|p| 2.0 * planet.rotation_rate() * p.z)
                .collect(),
            vec![0.0; n],
        );
        let centers = mesh.cell_centers();
        let land: Vec<f64> = centers
            .iter()
            .map(|p| {
                let lon = fms_math::atan2(p.y, p.x).abs().to_degrees();
                ((45.0 - lon) / 10.0 + 0.5).clamp(0.0, 1.0)
            })
            .collect();
        let start: Vec<f64> = centers.iter().map(|p| 300.0 - 70.0 * p.z * p.z).collect();
        let (state, _) = initial_state(&model, &planet, &PhysicsParams::default());
        let mut a = physics(&model, &planet, &state, start.clone(), land.clone());
        // A physics step: the skins solved, the 2 m temperatures diagnosed.
        a.update_surface_fluxes(&state, Some(1800.0));
        let lapse = GRAVITY / GAS.heat_capacity * crate::surface_layer::SCREEN_HEIGHT;
        let (mut iced, mut coasts) = (0, 0);
        for i in 0..n {
            let s = &a.surface[i];
            let (f, ice) = (a.land_fraction[i], a.ocean.ice_fraction(i));
            let [cell, on_land] = a.temperature_2m[i];
            let mut skins = vec![s.air];
            if f < 1.0 && ice < 1.0 {
                skins.push(a.ocean.mixed_temperature()[i]);
            }
            if f < 1.0 && ice > 0.0 {
                skins.push(s.ice_skin);
                iced += 1;
            }
            if f > 0.0 {
                skins.push(s.skin);
            }
            let within = |t: f64, skins: &[f64]| {
                let lo = skins.iter().copied().fold(f64::INFINITY, f64::min);
                let hi = skins.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                t + lapse >= lo - 1e-9 && t + lapse <= hi + 1e-9
            };
            assert!(within(cell, &skins), "{i}: {cell} {skins:?}");
            if f > 0.0 {
                assert!(within(on_land, &[s.air, s.skin]), "{i}: {on_land} {s:?}");
            }
            if f == 0.0 || f == 1.0 {
                assert_eq!(cell.to_bits(), on_land.to_bits(), "{i}");
            } else if ice == 0.0 {
                // The open water's, from the tiles' mean.
                coasts += 1;
                let sea = (cell - f * on_land) / (1.0 - f);
                let sst = a.ocean.mixed_temperature()[i];
                assert!(within(sea, &[s.air, sst]), "{i}: {sea} {sst} {}", s.air);
            }
        }
        assert!(
            iced > 0 && coasts > 0,
            "{iced} cells with ice, {coasts} coasts"
        );

        // The hemispheres swapped: each cell given its mirror's inputs (the
        // state at rest, the land, the start, and the convective velocity
        // the exchange reads) gives its mirror's 2 m temperatures.
        let mirror: Vec<usize> = centers
            .iter()
            .map(|&p| {
                let q = DVec3::new(p.x, p.y, -p.z);
                (0..n)
                    .min_by(|&j, &k| {
                        centers[j]
                            .distance_squared(q)
                            .total_cmp(&centers[k].distance_squared(q))
                    })
                    .unwrap()
            })
            .collect();
        assert!((0..n).all(|c| mirror[mirror[c]] == c), "not a mirror");
        assert!(state.u.iter().flatten().all(|&u| u == 0.0), "not at rest");
        let swap = |v: &[f64]| -> Vec<f64> { mirror.iter().map(|&m| v[m]).collect() };
        let mut swapped = state.clone();
        swapped.ps = swap(&state.ps);
        for k in 0..swapped.theta_ps.len() {
            swapped.theta_ps[k] = swap(&state.theta_ps[k]);
            swapped.q_ps[k] = swap(&state.q_ps[k]);
        }
        let mut a = physics(&model, &planet, &state, start.clone(), land.clone());
        let mut b = physics(&model, &planet, &swapped, swap(&start), swap(&land));
        for (s, &m) in b.surface.iter_mut().zip(&mirror) {
            s.convective_velocity = a.surface[m].convective_velocity;
        }
        a.update_surface_fluxes(&state, None);
        b.update_surface_fluxes(&swapped, None);
        for (c, (t, &m)) in b.temperature_2m.iter().zip(&mirror).enumerate() {
            assert_eq!(
                t.map(f64::to_bits),
                a.temperature_2m[m].map(f64::to_bits),
                "{c}"
            );
        }
        // Not the surface air's: the diagnostic ran.
        assert!((0..n).any(|c| a.temperature_2m[c][0] != a.surface[c].air));
    }
}

#[cfg(test)]
mod ice_start_tests {
    //! A world saying where its land ice starts
    //! ([`ColumnPhysics::with_land_and_ice`]), against the temperature rule
    //! of [`ColumnPhysics::with_land`].

    use fms_grid::{LloydOptions, MeshGeometry, SphereMesh};

    use super::*;
    use crate::williamson::{GRAVITY, RADIUS};
    use crate::{HyperdiffusionOptions, LayeredSemiImplicit, LayeredSemiImplicitOptions};

    /// The start's surface temperature (K): 300 at the equator, 230 at the
    /// poles, so land beyond about 44° starts colder than the rule's 267.
    fn start_at(p: DVec3) -> f64 {
        300.0 - 70.0 * p.z * p.z
    }

    /// A continent within 45° of the prime meridian, with partly land cells
    /// along its coasts.
    fn land_at(p: DVec3) -> f64 {
        let lon = fms_math::atan2(p.y, p.x).abs().to_degrees();
        ((45.0 - lon) / 10.0 + 0.5).clamp(0.0, 1.0)
    }

    /// The model on `mesh` with Earth's rotation and no relief.
    fn model<'a>(mesh: &'a SphereMesh, geometry: &'a MeshGeometry) -> LayeredModel<'a> {
        let planet = Planet::earth();
        LayeredModel::new(
            Operators::new(mesh, geometry, RADIUS),
            GRAVITY,
            Gas::EARTH_AIR,
            Levels::new(&CLIMATE_LEVELS),
            mesh.vertices()
                .iter()
                .map(|p| 2.0 * planet.rotation_rate() * p.z)
                .collect(),
            vec![0.0; mesh.n_cells()],
        )
    }

    /// The mesh of 162 cells and Earth, for `test`.
    fn on_small_world(test: impl FnOnce(&SphereMesh, &MeshGeometry, &Planet)) {
        let (mesh, _) = SphereMesh::centroidal(4, LloydOptions::default());
        let geometry = MeshGeometry::new(&mesh);
        test(&mesh, &geometry, &Planet::earth());
    }

    /// The physics from `centers`' start and land, seeded by the
    /// temperature rule (`None`) or by `mask`.
    fn physics<'a>(
        model: &LayeredModel<'a>,
        planet: &'a Planet,
        params: PhysicsParams,
        centers: &[DVec3],
        mask: Option<&[bool]>,
    ) -> ColumnPhysics<'a> {
        let (state, _) = initial_state(model, planet, &params);
        let params = params.with_step(1800.0, planet.solar_day());
        let start: Vec<f64> = centers.iter().map(|&p| start_at(p)).collect();
        let land: Vec<f64> = centers.iter().map(|&p| land_at(p)).collect();
        match mask {
            None => ColumnPhysics::with_land(model, planet, params, 0.0, &state, start, land),
            Some(mask) => ColumnPhysics::with_land_and_ice(
                model, planet, params, 0.0, &state, start, land, mask,
            ),
        }
    }

    /// Every published field, the snow and the cover's age, as bits.
    fn start_bits(physics: &ColumnPhysics) -> Vec<(String, Vec<u64>)> {
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect();
        let mut all: Vec<(String, Vec<u64>)> = physics
            .cell_fields()
            .into_iter()
            .map(|f| (f.name.to_owned(), bits(&f.values)))
            .collect();
        all.push(("snow".into(), bits(&physics.snow)));
        all.push(("cover_age".into(), bits(&physics.cover_age)));
        all
    }

    /// The state's and the physics' published fields, as bits, after
    /// `steps` steps of the model on `mesh` forced by `physics`.
    fn after_steps(
        mesh: &SphereMesh,
        geometry: &MeshGeometry,
        planet: &Planet,
        physics: ColumnPhysics,
        steps: u64,
    ) -> (Vec<u64>, Vec<Vec<u64>>) {
        let model = model(mesh, geometry);
        let (state, _) = initial_state(&model, planet, &PhysicsParams::default());
        let dt = 1800.0;
        let diffusion = HyperdiffusionOptions::strongest_for_step(model.operators(), 4, dt);
        let model = model
            .with_hyperdiffusion(diffusion)
            .with_dissipative_heating()
            .with_forcing(Box::new(physics));
        let mut si =
            LayeredSemiImplicit::new(model, state, dt, LayeredSemiImplicitOptions::default(), 0.5);
        for _ in 0..steps {
            si.step();
            si.check().expect("the moist climate blew up");
        }
        let s = si.state();
        let state = std::iter::once(&s.ps)
            .chain(&s.u)
            .chain(&s.theta_ps)
            .chain(&s.q_ps)
            .flatten()
            .map(|x| x.to_bits())
            .collect();
        let fields = si
            .model()
            .forcing()
            .unwrap()
            .cell_fields()
            .into_iter()
            .map(|f| f.values.iter().map(|x| x.to_bits()).collect())
            .collect();
        (state, fields)
    }

    #[test]
    fn a_mask_of_the_rules_cells_is_the_rules_start_bit_for_bit() {
        on_small_world(|mesh, geometry, planet| {
            let model = &model(mesh, geometry);
            let centers = mesh.cell_centers();
            let params = PhysicsParams::default();
            let threshold = params.land.ice_sheet_start_temperature;
            let mask: Vec<bool> = centers
                .iter()
                .map(|&p| land_at(p) > 0.0 && start_at(p) < threshold)
                .collect();
            let seeded = mask.iter().filter(|&&m| m).count();
            assert!(seeded > 0 && seeded < centers.len(), "{seeded} seeded");
            let rule = physics(model, planet, params, centers, None);
            let masked = physics(model, planet, params, centers, Some(&mask));
            assert_eq!(
                (0..centers.len())
                    .filter(|&i| rule.snow[i] > 0.0)
                    .collect::<Vec<_>>(),
                (0..centers.len()).filter(|&i| mask[i]).collect::<Vec<_>>(),
                "the rule seeds the mask's cells"
            );
            assert_eq!(start_bits(&masked), start_bits(&rule));
            // And they run alike.
            assert_eq!(
                after_steps(mesh, geometry, planet, masked, 24),
                after_steps(mesh, geometry, planet, rule, 24)
            );
        });
    }

    #[test]
    fn the_mask_and_not_the_temperature_says_where_the_land_ice_starts() {
        on_small_world(|mesh, geometry, planet| {
            let model = &model(mesh, geometry);
            let centers = mesh.cell_centers();
            let params = PhysicsParams::default();
            let land = params.land;
            // Warm land under the mask; cold land outside it.
            let mask: Vec<bool> = centers
                .iter()
                .map(|&p| start_at(p) > 290.0 && land_at(p) > 0.0)
                .collect();
            let p = physics(model, planet, params, centers, Some(&mask));
            let fields = p.cell_fields();
            let sheet = &fields
                .iter()
                .find(|f| f.name == "land.ice_sheet")
                .unwrap()
                .values;
            let (mut warm, mut cold) = (0, 0);
            for (i, &c) in centers.iter().enumerate() {
                let all_land = land_at(c) == 1.0;
                if mask[i] {
                    assert!(start_at(c) > land.ice_sheet_start_temperature);
                    assert_eq!(p.snow[i], land.ice_sheet_start_pack, "{i}");
                    assert_eq!(p.cover_age[i], p.ice_sheet_age, "{i}");
                    assert_eq!(sheet[i], land_at(c), "{i}");
                    assert_eq!(
                        p.tiled_surface(i).albedo[1],
                        [land.ice_sheet_albedo; 2],
                        "{i}"
                    );
                    if all_land {
                        assert_eq!(sheet[i], 1.0, "{i}");
                        warm += 1;
                    }
                } else if land_at(c) > 0.0 && start_at(c) < land.ice_sheet_start_temperature {
                    assert_eq!(
                        (p.snow[i], p.cover_age[i], sheet[i]),
                        (0.0, 0.0, 0.0),
                        "{i}"
                    );
                    assert_ne!(
                        p.tiled_surface(i).albedo[1],
                        [land.ice_sheet_albedo; 2],
                        "{i}"
                    );
                    cold += 1;
                }
            }
            assert!(warm > 0 && cold > 0, "{warm} warm, {cold} cold");
        });
    }

    #[test]
    fn a_masked_cell_without_land_is_untouched() {
        on_small_world(|mesh, geometry, planet| {
            let model = &model(mesh, geometry);
            let centers = mesh.cell_centers();
            let params = PhysicsParams::default();
            let on_land: Vec<bool> = centers.iter().map(|&p| land_at(p) > 0.0).collect();
            let sea = on_land.iter().filter(|&&l| !l).count();
            assert!(sea > 0, "no sea");
            let everywhere = vec![true; centers.len()];
            let all = physics(model, planet, params, centers, Some(&everywhere));
            let land_only = physics(model, planet, params, centers, Some(&on_land));
            for i in (0..centers.len()).filter(|&i| !on_land[i]) {
                assert_eq!((all.snow[i], all.cover_age[i]), (0.0, 0.0), "{i}");
            }
            assert_eq!(start_bits(&all), start_bits(&land_only));
        });
    }

    #[test]
    fn without_ice_sheets_a_mask_seeds_nothing() {
        on_small_world(|mesh, geometry, planet| {
            let model = &model(mesh, geometry);
            let centers = mesh.cell_centers();
            let params = PhysicsParams {
                land: LandParams {
                    ice_sheet_years: f64::INFINITY,
                    ..LandParams::default()
                },
                ..PhysicsParams::default()
            };
            let everywhere = vec![true; centers.len()];
            let masked = physics(model, planet, params, centers, Some(&everywhere));
            assert!(masked.snow.iter().all(|&s| s == 0.0));
            assert!(masked.cover_age.iter().all(|&a| a == 0.0));
            let rule = physics(model, planet, params, centers, None);
            assert_eq!(start_bits(&masked), start_bits(&rule));
        });
    }
}
