//! `fms-climate run`: the layered model (six layers by default, the bottom one
//! the boundary layer) driven by radiation and moist physics over slab
//! ocean and land tiles and the world's terrain, on the world's planet
//! (orbit, CO₂, surface pressure). Spins up, then averages the final year: zonal means, a global
//! summary with the planet's energy and water budgets, and four annual-mean
//! maps ([`RUN_MAPS`]; with `--all-images`, every map, the charts and the
//! GIF), in `output/climate/`. It keeps monthly normals
//! ([`fms_sim::normals`]) and, once they hold every month, writes the climate
//! on the terrain grid from them: four maps, `koppen.csv`, `biomes.csv` and
//! `land_climate.csv` ([`crate::climate_products`]), the rivers of the
//! normals' runoff below the lakes their year keeps in the hollows
//! ([`fms_sim::lakes`], [`crate::rivers`]; with `--no-lakes` every hollow is
//! taken as full and overflowing), and the basins' map and the lakes' table
//! ([`crate::lakes`]; the table not with `--no-lakes`). The terrain-grid
//! climate reads by default the land's 2 m air temperature, which the
//! physics then diagnoses for the maps alone
//! ([`ColumnPhysics::with_temperature_2m`]), or with
//! `--climate-temperature surface-air` the normals' surface air
//! temperature. Every step it
//! watches the inversions over the bottom layer ([`crate::inversions`]). On
//! request, the sea temperatures
//! are prescribed (`--fixed-sea-temperature`), the run is checked for a
//! pattern locked to the grid (`--imprint-block`, [`crate::imprint`]) and
//! the bottom layer's heat budget is written for the cells round a point
//! (`--bottom-budget`, [`crate::bottom_budget`]).

use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::{Args, ValueEnum};
use fms_atmos::column_physics::{
    ApeSst, CLIMATE_LEVELS, LATENT_HEAT, LandParams, OceanSpinUp, initial_state,
    initial_surface_temperature_by_latitude,
};
use fms_atmos::moisture::{CloudParams, MoistureParams};
use fms_atmos::settable;
use fms_atmos::surface_layer::SurfaceLayerParams;
use fms_atmos::{
    CellField, ColumnPhysics, Forcing, GridImprint, LayeredSemiImplicit, PhysicsParams,
    ZonalClimatology,
};
use fms_fields::{ColorScale, FieldId, FieldSpec, Location};
use fms_grid::LatitudeBands;
use fms_grid::operators::{for_each_mut, for_each_mut2, splits};
use fms_ocean::{
    EddyParams, EkmanParams, GyreParams, IceParams, JumpLayers, OceanParams, WET_OCEAN_FRACTION,
};
use fms_sim::{
    LandIce, RunNormals, TerrainClimate, TerrainClimateSettings, World, WorldSettings,
    month_end_step,
};
use glam::DVec3;
use rayon::prelude::*;

use crate::basins::write_gyre_map;
use crate::bottom_budget::BottomBudget;
use crate::chart::{self, Series, TimeAxis};
use crate::drainage::RoutingHeight;
use crate::inversions::InversionWatch;
use crate::layered_run::{
    DynamicsArgs, Fields, Output, Plan, SAMPLES_PER_DAY, build_model, describe, integrate,
    sample_every, stepper, write_map,
};
use crate::ocean_transport::{edge_latitudes, northward_transport};
use crate::pool::{self, Idle};
use crate::render::write_png;
use crate::restart;
use crate::{ImageArgs, WorldArgs, build_world_with};

/// Design wind for the step: radiatively driven jets and storms reach
/// ~100 m s⁻¹ (stronger than Held–Suarez's).
const MAX_WIND: f64 = 120.0;
/// Model days between two solves of the gyres. They answer a 30-day running
/// mean of the wind: solved every five days, a run's climate differs from a
/// daily solve's by no more than two runs differ by chance (M2.15.13).
const GYRE_INTERVAL_DAYS: f64 = 5.0;

#[derive(Args)]
pub struct ClimateArgs {
    #[command(flatten)]
    world: WorldArgs,
    // The spin-up options' defaults depend on whether the ocean has
    // currents (`preset`), so clap leaves them unset.
    /// Simulated years; statistics come from the last one, and the monthly
    /// normals from the last `--normal-years` [default: 12 with currents, 9
    /// without, which is five years in true time after the last ocean jump].
    #[arg(long)]
    years: Option<f64>,
    /// Years that end with the ocean jumping forward, from
    /// `--jump-first-year` on, one every `--jump-every`; 0 for a run in true
    /// time. Needs `--years` long enough for two years in true time after
    /// the last jump [default: 2 with currents, 3 without].
    #[arg(long)]
    ocean_jumps: Option<u32>,
    /// Years of the ocean's change added by each jump [default: 20 with
    /// currents, 3 without].
    #[arg(long)]
    jump_years: Option<f64>,
    /// Most any ocean temperature may change in one jump (K) [default: 3].
    #[arg(long)]
    jump_limit: Option<f64>,
    /// Which ocean layers jump: `both`, or `deep` alone, the slow store, which
    /// the mixed layer then follows [default: deep with currents, both
    /// without].
    #[arg(long, value_enum)]
    jump_layers: Option<JumpLayersArg>,
    /// The first year that ends with an ocean jump, counting the run's first
    /// year as 1 [default: 4 with currents, 2 without].
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..))]
    jump_first_year: Option<u32>,
    /// Years from one ocean jump to the next. The years between run in true
    /// time, and each jump repeats only the change of the year it ends
    /// [default: 3 with currents, 1 without].
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..))]
    jump_every: Option<u32>,
    /// Horizontal heat diffusivity of the ocean (m²/s); 0 for none. The
    /// paper's code uses 6250 when eddy transport is off.
    #[arg(long, default_value_t = OceanParams::default().diffusivity)]
    ocean_diffusivity: f64,
    /// Let a mixed layer colder than the deep layer stay on top.
    #[arg(long)]
    no_ocean_convection: bool,
    /// Turn off Ekman transport, the wind-driven flow in the mixed layer that
    /// the deep layer returns, with upwelling and downwelling between.
    #[arg(long)]
    no_ocean_ekman: bool,
    /// Keep the paper's Eq. 4 at the equator instead of blending in the
    /// Sverdrup transport of the wind's curl; ignored with
    /// `--no-ocean-ekman`.
    #[arg(long)]
    no_ocean_sverdrup: bool,
    /// Turn off Gent–McWilliams eddy transport, the flow in the mixed layer
    /// down the slope of the isotherms that the deep layer returns.
    #[arg(long)]
    no_ocean_eddies: bool,
    /// Turn off the wind-driven gyres, Stommel's depth-integrated flow with
    /// its western boundary currents, which both layers carry their share of.
    #[arg(long)]
    no_ocean_gyres: bool,
    /// Depth the gyres' flow is spread over (m); the mixed and deep layers
    /// carry their depths' share of it, the rest flows below them. Ignored
    /// with `--no-ocean-gyres`.
    #[arg(long, default_value_t = GyreParams::default().depth)]
    ocean_gyre_depth: f64,
    /// The gyres' linear bottom friction (1/s), which sets how wide the
    /// western boundary currents are and how much flows round Antarctica.
    /// Ignored with `--no-ocean-gyres`.
    #[arg(long, default_value_t = GyreParams::default().friction)]
    ocean_gyre_friction: f64,
    /// Model days between two solves of the gyres. Ignored with
    /// `--no-ocean-gyres`.
    #[arg(long, default_value_t = GYRE_INTERVAL_DAYS)]
    ocean_gyre_interval: f64,
    /// Hours between the ocean's transports (currents, eddies, diffusion,
    /// convective adjustment), rounded to whole steps; 0 for every step.
    /// The sea's surface heat and ice are always stepped every step.
    /// Default: the radiation's interval.
    #[arg(long)]
    ocean_interval: Option<f64>,
    /// Minutes between two evaluations of the column physics (convection,
    /// condensation, clouds and the surface fluxes), rounded to whole steps
    /// and held in between; 0 for every step. Every radiation step is one,
    /// so it runs at least as often as radiation, whose steps are rounded
    /// down to a multiple of it.
    #[arg(long, value_name = "MINUTES", default_value_t = 30.0)]
    physics_interval: f64,
    /// Bound on the potential temperature the resolved flow carries across
    /// the top of the boundary layer (the bottom layer): it may differ from
    /// the mean of the layer the air leaves by at most this share of that
    /// layer's own (0 for upwind); where the dynamics' mean of the two
    /// layers is further, the difference is returned as heat between them.
    /// `inf` turns the bound off: the model as it was before it. With
    /// `surface_layer.top_profile` (on by default) the shares come from the
    /// in-layer profiles instead and this value is not used, except that
    /// `inf` still turns the bound off.
    #[arg(long, value_name = "X", default_value_t = SurfaceLayerParams::default().top_excess)]
    boundary_top_excess: f64,
    /// Without currents (`--no-ocean-ekman`, `--no-ocean-eddies` and
    /// `--no-ocean-gyres`), the deep layer starts at the mixed layer's
    /// temperature but no warmer than this (K); `inf` for no limit. Ignored
    /// with currents, where the deep layer always starts at the mixed layer's
    /// temperature.
    #[arg(long, default_value_t = OceanParams::default().deep_start_limit)]
    ocean_deep_start_limit: f64,
    /// Give sea ice and its snow the albedo of open water, which turns off
    /// the ice-albedo feedback.
    #[arg(long)]
    no_ice_albedo: bool,
    /// Keep the seasonal snow surface on land that stays snow-covered.
    #[arg(long)]
    no_ice_sheet: bool,
    /// Land starting colder than this (K) starts as an ice sheet.
    #[arg(long, default_value_t = LandParams::default().ice_sheet_start_temperature)]
    ice_sheet_start_temperature: f64,
    /// Smoothing passes over the terrain the atmosphere sees; 0 for the
    /// plain cell means.
    #[arg(long, default_value_t = fms_sim::SURFACE_SMOOTHING_PASSES)]
    terrain_smoothing: usize,
    /// Specific humidity (kg/kg) below which low cloud thins; 0 for none.
    #[arg(long, default_value_t = CloudParams::default().freeze_dry_humidity)]
    freeze_dry_humidity: f64,
    /// Latitude bands for the zonal means (default: about one per grid
    /// spacing).
    #[arg(long)]
    bands: Option<usize>,
    /// The GIF (written with `--all-images`) covers this many final days.
    #[arg(long, default_value_t = 30.0)]
    movie_days: f64,
    /// GIF frames.
    #[arg(long, default_value_t = 121)]
    frames: u32,
    /// GIF frames per second.
    #[arg(long, default_value_t = 12)]
    fps: u16,
    /// Threads [default: every core from 8,192 cells, where the grid's
    /// loops are split between threads; below, one for every 256 cells;
    /// `RAYON_NUM_THREADS` if set].
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..))]
    threads: Option<u32>,
    /// What threads without work do between a step's parallel regions:
    /// `spin` keeps all but one looking for work, which holds every thread's
    /// core busy for the whole run, and `sleep` lets them sleep [default:
    /// spin from 8,192 cells with every core in use, otherwise sleep].
    #[arg(long, value_enum)]
    idle: Option<Idle>,
    /// Stop after this many steps and write only the timing report and the
    /// inversion watch (`inversions.csv`): for timing a grid whose year is
    /// long. The other options are as for the run that is cut short.
    #[arg(long, value_parser = clap::value_parser!(u64).range(1..))]
    stop_after: Option<u64>,
    /// Write the run's final state to FILE when it has run to the end, to
    /// continue from with `--restart`. A run that saves its state may end
    /// before two years in true time follow the last ocean jump.
    #[arg(long, value_name = "FILE")]
    save_restart: Option<PathBuf>,
    /// Start from the state saved in FILE by `--save-restart`. Every setting
    /// still comes from this command line, never from the file; the run says
    /// whether it continues the saved one exactly or is a warm start, and
    /// how the state was adapted to changed settings. `--years` counts from
    /// the restart and may be 1; steps, days, years and months go on from
    /// the file's.
    #[arg(long, value_name = "FILE")]
    restart: Option<PathBuf>,
    /// Hold the sea temperatures at the Aqua-Planet Experiment's CONTROL
    /// profile, a function of latitude alone (27 °C at the equator, 0 °C
    /// poleward of 60°), instead of running the ocean: no currents, sea ice
    /// or ocean jumps (the jump options are ignored), and `--years` may be
    /// any number above 1. The world must be all ocean.
    #[arg(long, conflicts_with_all = ["restart", "save_restart", "prescribed_sea"])]
    fixed_sea_temperature: bool,
    /// Hold the sea's temperature and ice cover at the observed values in
    /// FILE through the year (see `crate::prescribed_sea` for the format)
    /// instead of running the ocean: no ocean heat, currents or jumps (the
    /// jump options are ignored), while the atmosphere and the land run as
    /// usual. `--years` may be any number from 1.
    #[arg(long, value_name = "FILE")]
    prescribed_sea: Option<PathBuf>,
    /// Thickness of the ice wherever `--prescribed-sea` puts some (m),
    /// everywhere the same.
    #[arg(long, value_name = "M", default_value_t = 1.5)]
    prescribed_ice_thickness: f64,
    /// Set a physics parameter for this run: NAME is a dotted path such as
    /// `radiation.co2_width` or `moisture.clouds.albedo`, VALUE a number,
    /// `true`/`false`, or `a,b` for a pair. Repeatable; applied after the
    /// dedicated options and `--params`, in order, the later winning.
    /// `fms-climate params` lists every name with its default.
    #[arg(long = "set", value_name = "NAME=VALUE")]
    set: Vec<String>,
    /// Read physics parameters from FILE, one `name = value` per line (`#`
    /// comments and blank lines allowed), as `--set` does; applied after the
    /// dedicated options and before any `--set`.
    #[arg(long = "params", value_name = "FILE")]
    params_file: Option<PathBuf>,
    /// Check the run for a pattern locked to the grid, in blocks of DAYS:
    /// from `--imprint-spinup` days into this run to its end, the samples
    /// go to two halves in alternating blocks, and the time mean of the
    /// dynamics' fields, precipitation, evaporation and surface temperature
    /// is split into what the halves share and what they don't. Writes
    /// `imprint.csv`, a block of the summary and, with `--all-images`, maps.
    /// The check isn't saved in restart files: after `--restart` it covers
    /// this run only.
    #[arg(long, value_name = "DAYS")]
    imprint_block: Option<f64>,
    /// Days from the start of this run before the grid-imprint check
    /// samples; ignored without `--imprint-block`.
    #[arg(long, value_name = "DAYS", default_value_t = 200.0)]
    imprint_spinup: f64,
    /// Write the bottom layer's heat budget, every step, for each cell whose
    /// centre is within RADIUS degrees (great-circle) of LAT, LON (degrees),
    /// to `bottom_budget.csv`: its centred change against its heating by
    /// the dynamics (horizontal and vertical), the hyperdiffusion and each
    /// of the physics' terms, in W/m² of the column, and what they leave.
    /// Costs a hyperdiffusion evaluation and the physics' cell fields every
    /// step.
    #[arg(
        long,
        value_name = "LAT,LON,RADIUS",
        value_delimiter = ',',
        allow_hyphen_values = true
    )]
    bottom_budget: Option<Vec<f64>>,
    /// Also write `monthly_cells.csv`: each cell's means of a set of fields
    /// over each of the final 12 months.
    #[arg(long)]
    monthly_cells: bool,
    /// The monthly normals (`monthly_normals.csv`) average each month over
    /// the run's last N years of it; restart files carry them. A run of the
    /// default length has that many years in true time after its last ocean
    /// jump.
    #[arg(long, value_name = "N", default_value_t = 5, value_parser = clap::value_parser!(u32).range(1..))]
    normal_years: u32,
    /// The height each terrain cell is routed at for the rivers made from
    /// the normals' runoff, as `drainage` takes it: its lowest point or its
    /// mean.
    #[arg(long, value_enum, value_name = "HEIGHT", default_value_t = RoutingHeight::Low)]
    routing_height: RoutingHeight,
    /// A land cell is river where its yearly mean flow is at least this
    /// (m³/s, positive): the same on every world. The rivers are drawn on
    /// `hydro.rivers.png` and listed in `rivers.csv` and `land_rivers.csv`.
    #[arg(long, value_name = "M3S", default_value_t = 100.0, value_parser = crate::rivers::parse_flow)]
    river_flow: f64,
    /// Work out no lakes: every hollow is taken as full and overflowing, as
    /// without lakes, the rivers carry all the runoff to the sea, and
    /// `hydro.basins.png` shows the basins by the terrain's mouths. Without
    /// it, the lakes the normals' year keeps in the hollows hold back what
    /// they lose; the rivers, their tables and map and `hydro.discharge`
    /// follow the flow below them; the basins are by where the water ends;
    /// the lakes are drawn on `hydro.rivers.png` and `hydro.basins.png` and
    /// listed in `lakes.csv`.
    #[arg(long)]
    no_lakes: bool,
    /// Also write the charts, the other maps and the GIF: without it `run`
    /// writes its text files, four final-year mean maps
    /// (`rad.surface_temperature`, `atm.precipitation`, `atm.evaporation`
    /// and `land.ice_sheet`), the terrain-grid climate's four maps
    /// (`climate.temperature`, `climate.precipitation`, `climate.koppen`
    /// and `climate.biome`), the rivers' map (`hydro.rivers`) and the
    /// basins' map (`hydro.basins`).
    #[arg(long)]
    all_images: bool,
    /// The temperature the climate on the terrain grid reads from the
    /// monthly normals (and with it the Köppen classes, the biomes,
    /// `climate.temperature.png` and `land_climate.csv`): `2m` (the
    /// default), the air 2 m above the land, diagnosed on every surface-flux
    /// step from each tile's skin and the surface air along the surface
    /// layer's profile (Geleyn 1988), which changes nothing in the run; or
    /// `surface-air`, the bottom layer's air brought down to the surface.
    /// With `2m` the normals keep `land.temperature_2m` too, `--all-images`
    /// draws `atm.temperature_2m.png`, and the summary gives the 2 m
    /// temperature less the skin temperature over the land, the sea and the
    /// ice sheets.
    #[arg(long, value_enum, value_name = "TEMPERATURE", default_value_t = ClimateTemperature::TwoMetres)]
    climate_temperature: ClimateTemperature,
    #[command(flatten)]
    dynamics: DynamicsArgs,
    #[command(flatten)]
    image: ImageArgs,
}

/// `--climate-temperature`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum ClimateTemperature {
    /// The surface air temperature (`atm.surface_air_temperature`).
    SurfaceAir,
    /// The 2 m air temperature over the land (`land.temperature_2m`).
    #[value(name = "2m")]
    TwoMetres,
}

/// `--jump-layers`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum JumpLayersArg {
    /// The mixed layer and the deep layer.
    Both,
    /// The deep layer alone.
    Deep,
}

impl From<JumpLayersArg> for JumpLayers {
    fn from(layers: JumpLayersArg) -> Self {
        match layers {
            JumpLayersArg::Both => JumpLayers::Both,
            JumpLayersArg::Deep => JumpLayers::Deep,
        }
    }
}

/// The bound on the transport across the boundary layer's top, for the
/// run's description.
fn describe_top_excess(excess: f64) -> String {
    if excess == f64::INFINITY {
        "; heat across the boundary layer's top at the dynamics' centred value (no bound)".into()
    } else {
        format!("; heat across the boundary layer's top within {excess} of the leaving layer's θ")
    }
}

/// The corrections to the heat the dynamics carry across interfaces, for the
/// run's description: the bound on the boundary layer's top
/// ([`describe_top_excess`], or from the in-layer profiles with
/// `surface_layer.top_profile`), and with `radiation.top_interface_profile`
/// the transport across the top layer's base at the in-layer profile's value.
fn describe_interfaces(params: &PhysicsParams) -> String {
    let excess = params.surface_layer.top_excess;
    let mut text = if params.surface_layer.top_profile && excess != f64::INFINITY {
        "; heat across the boundary layer's top bounded by the leaving layer's in-layer \
         profile at the interface"
            .into()
    } else {
        describe_top_excess(excess)
    };
    if params.radiation.top_interface_profile {
        text.push_str("; heat across the top layer's base at the in-layer profile's value");
    }
    text
}

/// The default spin-up and run length (years) for an ocean with or without
/// currents: five years in true time follow the last jump, which the default
/// window of the monthly normals (`--normal-years`) holds.
fn preset(currents: bool) -> (OceanSpinUp, f64) {
    if currents {
        (OceanSpinUp::with_currents(), 12.0)
    } else {
        (OceanSpinUp::still(), 9.0)
    }
}

impl ClimateArgs {
    /// Whether the terrain-grid climate reads the 2 m air temperature
    /// (`--climate-temperature 2m`, the default).
    pub(crate) fn reads_2m_temperature(&self) -> bool {
        self.climate_temperature == ClimateTemperature::TwoMetres
    }

    /// The routing height the rivers are made on.
    #[cfg(test)]
    pub(crate) fn routing_height(&self) -> RoutingHeight {
        self.routing_height
    }

    /// The spin-up and run length (years): the preset for an ocean with or
    /// without `currents`, with each option given replacing its value.
    fn spin_up(&self, currents: bool) -> (OceanSpinUp, f64) {
        let (preset, years) = preset(currents);
        let spin_up = OceanSpinUp {
            jumps: self.ocean_jumps.unwrap_or(preset.jumps),
            extra_years: self.jump_years.unwrap_or(preset.extra_years),
            limit: self.jump_limit.unwrap_or(preset.limit),
            layers: self.jump_layers.map_or(preset.layers, JumpLayers::from),
            first_year: self.jump_first_year.unwrap_or(preset.first_year),
            every: self.jump_every.unwrap_or(preset.every),
        };
        (spin_up, self.years.unwrap_or(years))
    }

    /// The physics the options ask for, before the time step sets the
    /// intervals and before the overrides (`--params`, `--set`), on a planet
    /// with `co2` ppm of CO₂ and with the ocean's `spin_up`.
    fn physics(&self, co2: f64, spin_up: OceanSpinUp) -> PhysicsParams {
        PhysicsParams {
            physics_interval: self.physics_interval * 60.0,
            ocean: self.ocean(),
            land: LandParams {
                ice_sheet_years: if self.no_ice_sheet {
                    f64::INFINITY
                } else {
                    LandParams::default().ice_sheet_years
                },
                ice_sheet_start_temperature: self.ice_sheet_start_temperature,
                ..LandParams::default()
            },
            moisture: MoistureParams {
                clouds: CloudParams {
                    freeze_dry_humidity: self.freeze_dry_humidity,
                    ..CloudParams::default()
                },
                ..MoistureParams::default()
            },
            co2,
            spin_up,
            surface_layer: SurfaceLayerParams {
                top_excess: self.boundary_top_excess,
                ..SurfaceLayerParams::default()
            },
            ..PhysicsParams::default()
        }
    }

    /// [`physics`](Self::physics) with the overrides of `--params` and then
    /// each `--set` applied, and one line per parameter they set.
    fn physics_with_overrides(
        &self,
        co2: f64,
        spin_up: OceanSpinUp,
    ) -> Result<(PhysicsParams, Vec<settable::Override>), String> {
        let mut params = self.physics(co2, spin_up);
        let assignments = crate::overrides::read(self.params_file.as_deref(), &self.set)?;
        let done = settable::apply(&mut params, &assignments)?;
        Ok((params, done))
    }

    /// The ocean the options ask for.
    fn ocean(&self) -> OceanParams {
        let radiation = PhysicsParams::default().radiation;
        OceanParams {
            diffusivity: self.ocean_diffusivity,
            convective_adjustment: !self.no_ocean_convection,
            ekman: (!self.no_ocean_ekman).then(|| EkmanParams {
                sverdrup: !self.no_ocean_sverdrup,
                ..EkmanParams::default()
            }),
            eddies: (!self.no_ocean_eddies).then(EddyParams::default),
            gyres: (!self.no_ocean_gyres).then(|| GyreParams {
                depth: self.ocean_gyre_depth,
                friction: self.ocean_gyre_friction,
                interval: self.ocean_gyre_interval * 86_400.0,
                ..GyreParams::default()
            }),
            deep_start_limit: self.ocean_deep_start_limit,
            ice: OceanParams::default().ice.map(|ice| {
                if self.no_ice_albedo {
                    IceParams {
                        albedo_limit: radiation.albedo,
                        snow_albedo: radiation.albedo[0],
                        ..ice
                    }
                } else {
                    ice
                }
            }),
            ..OceanParams::default()
        }
    }
}

/// The spin-up, for the run's description.
fn describe_spin_up(spin_up: &OceanSpinUp) -> String {
    let Some(last) = spin_up.last_jump_year() else {
        return "ocean spin-up: none (true time)".into();
    };
    let years: Vec<String> = (spin_up.first_year..=last)
        .filter(|&y| spin_up.ends_in_jump(y))
        .map(|y| y.to_string())
        .collect();
    let years = match years.split_last() {
        Some((last, [])) => format!("the end of year {last}"),
        Some((last, rest)) => format!("the ends of years {} and {last}", rest.join(", ")),
        None => unreachable!("a spin-up with a last jump has jumps"),
    };
    let layers = match spin_up.layers {
        JumpLayers::Both => "two-layer",
        JumpLayers::Deep => "deep-layer",
    };
    format!(
        "ocean spin-up: {} {layers} jump{} of {} years at {years}, at most {} K",
        spin_up.jumps,
        if spin_up.jumps == 1 { "" } else { "s" },
        spin_up.extra_years,
        spin_up.limit
    )
}

/// Checks that a run of `years` leaves at least two years in true time
/// after the last of the `spin_up`'s jumps.
fn check_years(years: f64, spin_up: &OceanSpinUp) -> Result<(), String> {
    let Some(last) = spin_up.last_jump_year() else {
        return Ok(());
    };
    let least = u64::from(last) + 2;
    if years < least as f64 {
        return Err(format!(
            "--years must be at least {least} with --ocean-jumps {} --jump-first-year {} --jump-every {}: \
             the last jump ends year {last}, and two years in true time must follow it",
            spin_up.jumps, spin_up.first_year, spin_up.every
        ));
    }
    Ok(())
}

/// [`check_years`] for a run whose last year is `years`, counted from the
/// spin-up's start; one that saves a restart (`saving`) may end sooner, to
/// be continued, with a warning.
fn check_end_year(years: f64, spin_up: &OceanSpinUp, saving: bool) -> Result<(), String> {
    match check_years(years, spin_up) {
        Err(e) if saving => {
            eprintln!(
                "warning: {e}; running anyway, as --save-restart saves the state to continue from"
            );
            Ok(())
        }
        checked => checked,
    }
}

/// A warning if the monthly normals of a run that ends at year `end` reach
/// back before the end of the `spin_up`'s last jump, into years of an ocean
/// the jump has since moved on. The normals hold the last `window` years,
/// and none before year `from`, where their window started empty. Years
/// count from the spin-up's start.
fn window_warning(from: f64, end: f64, window: u32, spin_up: &OceanSpinUp) -> Option<String> {
    let last = f64::from(spin_up.last_jump_year()?);
    let begins = (end - f64::from(window)).max(from);
    (end > last && begins < last).then(|| {
        format!(
            "--normal-years {window}: the monthly normals reach back before the last ocean jump, \
             which ends year {last}; {} of the run's years follow it in true time",
            end - last
        )
    })
}

/// Writes the final year's mean of each field for every cell, with the
/// height of the terrain the atmosphere sees (m), to compare runs over a part
/// of the map such as an ice sheet. Fields from `significant_from` on have 7
/// significant digits, the others 6 decimals.
fn write_annual_cells(
    path: &Path,
    centers: &[DVec3],
    land: &[f64],
    height: &[f64],
    names: &[&str],
    means: &[Vec<f64>],
    significant_from: usize,
) -> Result<(), String> {
    let mut rows = format!(
        "latitude_deg,longitude_deg,land_fraction,surface_height_m,{}\n",
        names.join(",")
    );
    for (i, p) in centers.iter().enumerate() {
        let _ = write!(
            rows,
            "{:.3},{:.3},{:.6},{:.1}",
            fms_math::asin(p.z / p.length()).to_degrees(),
            fms_math::atan2(p.y, p.x).to_degrees(),
            land[i],
            height[i],
        );
        for (j, mean) in means.iter().enumerate() {
            if j < significant_from {
                let _ = write!(rows, ",{:.6}", mean[i]);
            } else {
                let _ = write!(rows, ",{}", crate::climate_outputs::significant(mean[i]));
            }
        }
        rows.push('\n');
    }
    std::fs::write(path, rows).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// The extra fields of the grid-imprint check, as `(name, units, mirror)`:
/// the physics' cell fields of those names.
const IMPRINT_FIELDS: [(&str, &str, f64); 3] = [
    ("atm.precipitation", "mm/day", 1.0),
    ("atm.evaporation", "mm/day", 1.0),
    ("rad.surface_temperature", "K", 1.0),
];

/// The maps of the ocean's state and currents, which a prescribed sea
/// leaves at their starting values: not drawn.
const OCEAN_MAPS: [&str; 3] = [
    "ocean.deep_temperature",
    "ocean.gyre_streamfunction",
    "ocean.gyre_heating",
];

/// The physics' field of the land's year's mean wetness, published with
/// `land.dry_brightening` on: a column of `annual_cells.csv`,
/// `global_means.csv` and `monthly_cells.csv`, and a map under
/// `--all-images`.
const WETNESS_YEAR: &str = "land.wetness_year";

/// The maps `run` writes by default, without `--all-images`: these
/// final-year means, by field name. The terrain-grid climate's four maps
/// (`climate.temperature`, `climate.precipitation`, `climate.koppen`,
/// `climate.biome`), from the monthly normals, are written by default as
/// well, outside this list
/// ([`crate::climate_products::write()`]). Later steps of M3 add to it.
const RUN_MAPS: [&str; 4] = [
    "rad.surface_temperature",
    "atm.precipitation",
    "atm.evaporation",
    "land.ice_sheet",
];

/// Whether `run` draws the map `name`: every map with `--all-images`
/// (`all_images`), otherwise those of [`RUN_MAPS`].
fn draws_map(all_images: bool, name: &str) -> bool {
    all_images || RUN_MAPS.contains(&name)
}

/// `fms-climate params`: every physics parameter `--set` and `--params`
/// can change, with the value a run with these options would use, as a
/// parameter file.
pub fn print_params(args: ClimateArgs) -> Result<(), String> {
    // The world's CO₂ (a world file's, then `--co2`), validated as a run's.
    let co2 = args.world.options.settings()?.validated().0.planet.co2_ppm;
    let (spin_up, _) = args.spin_up(args.ocean().has_currents());
    let (params, _) = args.physics_with_overrides(co2, spin_up)?;
    print!(
        "# fms-climate run's physics parameters: `--params FILE` reads this format, `--set NAME=VALUE` \
         one of them.\n{}",
        settable::list_text(&params)
    );
    Ok(())
}

/// Where the land ice of `world`, built from `settings`, starts: from the
/// settings' bedrock ([`WorldSettings::land_ice`]), with a line on stderr
/// in the style of the heightmap's, or `None` without a bedrock. The mask
/// acts on a cold start's first state alone: a run continued with
/// `--restart` reads the bedrock too, but takes the saved snow and cover,
/// so the mask has no effect there; the bedrock is not part of the
/// restart's fingerprint.
fn land_ice(settings: &WorldSettings, world: &World) -> Result<Option<LandIce>, String> {
    let Some((ice, import)) = settings
        .land_ice(world)
        .map_err(|e| format!("bedrock: {e}"))?
    else {
        return Ok(None);
    };
    let land_cells = world
        .fields
        .read(world.core.terrain.land_fraction)
        .iter()
        .filter(|&&f| f > 0.0)
        .count();
    eprintln!(
        "bedrock: {} read at {}×{} in {:.1}s, resampled in {:.2}s; land ice on {} of {} land \
         cells of the climate grid",
        settings
            .bedrock
            .as_deref()
            .expect("a land ice comes from a bedrock")
            .display(),
        import.size.0,
        import.size.1,
        import.read_seconds,
        import.resample_seconds,
        ice.climate_cells(),
        land_cells,
    );
    Ok(Some(ice))
}

pub fn run(args: ClimateArgs) -> Result<(), String> {
    let run_started = Instant::now();
    let ocean = args.ocean();
    // The Aqua-Planet Experiment's sea, held at its start, or a sea
    // prescribed through the year from a file: either is a reservoir.
    let ape = args.fixed_sea_temperature;
    let prescribed_sea = args.prescribed_sea.as_deref();
    let fixed = ape || prescribed_sea.is_some();
    let (mut spin_up, years) = args.spin_up(ocean.has_currents());
    if fixed {
        // A prescribed sea doesn't jump.
        spin_up.jumps = 0;
    }
    let thickness = args.prescribed_ice_thickness;
    if !(thickness > 0.0 && thickness.is_finite()) {
        return Err("--prescribed-ice-thickness must be positive".into());
    }
    // The overrides fail before the world is built (and are applied below).
    args.physics_with_overrides(0.0, spin_up)?;
    if let Some(block) = args.imprint_block
        && (block.is_nan() || block <= 0.0)
    {
        return Err("--imprint-block must be positive".into());
    }
    if args.imprint_spinup.is_nan() || args.imprint_spinup < 0.0 {
        return Err("--imprint-spinup must be 0 or more".into());
    }
    if args.bottom_budget.as_ref().is_some_and(|p| p.len() != 3) {
        return Err("--bottom-budget takes LAT,LON,RADIUS".into());
    }
    if args.physics_interval.is_nan() || args.physics_interval < 0.0 {
        return Err("--physics-interval must be 0 or more".into());
    }
    if args.boundary_top_excess.is_nan() || args.boundary_top_excess < 0.0 {
        return Err("--boundary-top-excess must be 0 or more".into());
    }
    let saving = args.save_restart.is_some();
    if args.restart.is_some() {
        // Checked against the spin-up once the restart says where it is.
        if years.is_nan() || years < 1.0 {
            return Err(
                "--years must be at least 1 with --restart (the last year is averaged)".into(),
            );
        }
    } else if prescribed_sea.is_some() {
        if years.is_nan() || years < 1.0 {
            return Err(
                "--years must be at least 1 with --prescribed-sea (the last year is averaged)"
                    .into(),
            );
        }
    } else {
        if years <= 1.0 {
            return Err("--years must be more than 1 (the last year is averaged)".into());
        }
        check_end_year(years, &spin_up, saving)?;
        if let Some(warning) = window_warning(0.0, years, args.normal_years, &spin_up) {
            eprintln!("warning: {warning}");
        }
    }
    // Before anything uses the thread pool.
    let frequency = args.world.climate_frequency as usize;
    let pool = pool::configure(
        10 * frequency * frequency + 2,
        args.threads.map(|n| n as usize),
        args.idle,
    );
    let world_settings = args.world.options.settings()?;
    let mut world = build_world_with(&args.world, &world_settings)?;
    // Where the land ice starts, from the world's bedrock; without one the
    // physics' temperature rule seeds it. A restart's saved snow and cover
    // replace the start, so there the mask has no effect.
    let land_ice = land_ice(&world_settings, &world)?;
    if let Some(path) = prescribed_sea
        && world_settings.turn().is_some()
    {
        eprintln!(
            "warning: --prescribed-sea {} is read in the turned world's latitudes and \
             longitudes; a sea observed on the unturned terrain (Earth's) does not fit it",
            path.display()
        );
    }
    let fields = Fields::register(&mut world)?;
    let planet_params = *world.planet.params();
    // Defaults, the dedicated options, then `--params` and `--set`.
    let (params, overrides) = args.physics_with_overrides(planet_params.co2_ppm, spin_up)?;
    if let Some(ice) = params.ocean.ice
        && prescribed_sea.is_some()
        && !(ice.min_thickness..=ice.max_thickness).contains(&thickness)
    {
        return Err(format!(
            "--prescribed-ice-thickness must be within the ice's {}–{} m",
            ice.min_thickness, ice.max_thickness
        ));
    }
    if prescribed_sea.is_some() && params.ocean.ice.is_none() {
        return Err("--prescribed-sea needs sea ice (ocean.ice)".into());
    }
    // The 2 m air temperature, diagnosed for the terrain-grid climate.
    let screen = args.reads_2m_temperature();
    // Annual-mean maps of these of the physics' cell fields
    // (`ColumnPhysics::cell_fields`).
    let mut maps = vec![
        (
            "rad.surface_temperature",
            "Surface temperature",
            "K",
            ColorScale::Temperature,
        ),
        (
            "rad.outgoing_longwave",
            "Outgoing longwave radiation",
            "W m-2",
            ColorScale::Sequential,
        ),
        (
            "rad.absorbed_shortwave",
            "Absorbed sunlight",
            "W m-2",
            ColorScale::Sequential,
        ),
        (
            "atm.water_vapour",
            "Water-vapour column",
            "kg m-2",
            ColorScale::Moisture,
        ),
        (
            "atm.precipitation",
            "Precipitation",
            "mm day-1",
            ColorScale::Moisture,
        ),
        (
            "atm.orographic_precipitation",
            "Orographic precipitation",
            "mm day-1",
            ColorScale::Moisture,
        ),
        (
            "atm.evaporation",
            "Evaporation",
            "mm day-1",
            ColorScale::Moisture,
        ),
        (
            "atm.cloud_cover",
            "Total cloud cover",
            "1",
            ColorScale::Sequential,
        ),
        (
            "atm.relative_humidity_lower",
            "Lower-layer relative humidity",
            "1",
            ColorScale::Moisture,
        ),
        (
            "land.soil_water",
            "Soil water (per unit of cell area)",
            "kg m-2",
            ColorScale::Moisture,
        ),
        (
            "land.snow",
            "Snow on land (per unit of cell area)",
            "kg m-2",
            ColorScale::Moisture,
        ),
        (
            "land.ice_sheet",
            "Ice sheet (per unit of cell area)",
            "1",
            ColorScale::Sequential,
        ),
        (
            "ocean.ice_fraction",
            "Sea-ice cover of the ocean",
            "1",
            ColorScale::Sequential,
        ),
        (
            "ocean.snow_on_ice",
            "Snow on sea ice, per unit area of ice",
            "kg m-2",
            ColorScale::Sequential,
        ),
        (
            "ocean.ice_thickness",
            "Mean sea-ice thickness",
            "m",
            ColorScale::Sequential,
        ),
        (
            "ocean.deep_temperature",
            "Deep-ocean temperature",
            "K",
            ColorScale::Temperature,
        ),
        (
            "ocean.gyre_streamfunction",
            "Streamfunction of the wind-driven gyres (clockwise round a maximum)",
            "Sv",
            ColorScale::Diverging,
        ),
        (
            "ocean.gyre_heating",
            "Heating of the ocean by the wind-driven gyres, per unit area of ocean",
            "W m-2",
            ColorScale::Diverging,
        ),
        (
            "rad.shortwave_cloud_effect",
            "Shortwave cloud radiative effect",
            "W m-2",
            ColorScale::Sequential,
        ),
        (
            "rad.longwave_cloud_effect",
            "Longwave cloud radiative effect",
            "W m-2",
            ColorScale::Sequential,
        ),
    ];
    if screen {
        maps.push((
            "atm.temperature_2m",
            "Air temperature 2 m above the surface",
            "K",
            ColorScale::Temperature,
        ));
    }
    // With the land's dry brightening, the year's mean wetness that sets it
    // (`ColumnPhysics::wetness_year`).
    let dry_brightens = params.land.dry_brightens();
    if dry_brightens {
        maps.push((
            WETNESS_YEAR,
            "Year's mean wetness of the land (its start where a cell has no land)",
            "1",
            ColorScale::Moisture,
        ));
    }
    // Further global means for the summary.
    let mut extra = vec![
        "atm.convective_precipitation",
        "atm.snowfall",
        "atm.latent_heat_flux",
        "atm.sensible_heat_flux",
        "atm.high_cloud",
        "atm.low_cloud",
        "atm.relative_humidity_upper",
        "rad.surface_shortwave",
        "rad.surface_longwave",
        "rad.clear_surface_longwave",
        "atm.surface_air_temperature",
        "atm.surface_stress_east",
        "ocean.mixed_temperature",
    ];
    if screen {
        extra.push(fms_sim::TEMPERATURE_2M);
    }
    let mut names: Vec<&str> = maps.iter().map(|m| m.0).chain(extra).collect();
    // Monthly zonal means over the whole run, for the seasons and the drift.
    let monthly = [
        "rad.surface_temperature",
        "ocean.mixed_temperature",
        "ocean.deep_temperature",
        "rad.absorbed_shortwave",
        "rad.outgoing_longwave",
        "atm.precipitation",
        "atm.cloud_cover",
        "ocean.snow_on_ice",
        "atm.surface_air_temperature",
    ];
    let mut ids: Vec<FieldId<f64>> = Vec::new();
    for (name, description, units, color_scale) in maps {
        let spec = FieldSpec {
            description,
            color_scale,
            persistent: false,
            ..FieldSpec::new(name, units, Location::CLIMATE_CELLS)
        };
        ids.push(
            world
                .fields
                .register(spec, 0.0)
                .map_err(|e| e.to_string())?,
        );
    }
    // The gyres' ocean basins, which are fixed: drawn once, at the start.
    let basin_id = world
        .fields
        .register(
            FieldSpec {
                description: "Ocean basin of the wind-driven gyres, numbered from 1 by area \
                              (0 where there is none)",
                color_scale: ColorScale::Categorical,
                persistent: false,
                ..FieldSpec::new("ocean.basin", "", Location::CLIMATE_CELLS)
            },
            0.0,
        )
        .map_err(|e| e.to_string())?;
    // The final-year mean sea-level pressure's map.
    let sea_level_id = world
        .fields
        .register(
            FieldSpec {
                description: "Sea-level pressure",
                color_scale: ColorScale::Sequential,
                persistent: false,
                ..FieldSpec::new("atm.sea_level_pressure", "hPa", Location::CLIMATE_CELLS)
            },
            0.0,
        )
        .map_err(|e| e.to_string())?;
    // The map of open water's evaporation at the land, from the normals.
    let open_water_id = world
        .fields
        .register(
            FieldSpec {
                description: "Evaporation of open water with no heat store at the cell's land, \
                              per unit area of open water (0 where the cell has none)",
                color_scale: ColorScale::Moisture,
                persistent: false,
                ..FieldSpec::new(fms_sim::OPEN_WATER, "mm day-1", Location::CLIMATE_CELLS)
            },
            0.0,
        )
        .map_err(|e| e.to_string())?;
    // The terrain-grid climate's fields, written at the end from the normals.
    let climate_fields =
        fms_sim::terrain_climate::register(&mut world.fields).map_err(|e| e.to_string())?;
    // The drainage network's and the discharge's fields, written with it.
    let drainage_fields =
        fms_sim::drainage::register(&mut world.fields).map_err(|e| e.to_string())?;
    let discharge_fields =
        fms_sim::discharge::register(&mut world.fields).map_err(|e| e.to_string())?;
    let world = world;

    // Start from the single column's equilibrium, at rest, with its
    // humidity.
    let geopotential = world.surface_geopotential_smoothed(args.terrain_smoothing);
    let height: Vec<f64> = geopotential
        .iter()
        .map(|phi| phi / planet_params.gravity)
        .collect();
    let setup = build_model(
        &world,
        &args.dynamics,
        MAX_WIND,
        &CLIMATE_LEVELS,
        geopotential,
    )?;
    // Radiation every whole number of steps, within 3 h and an eighth of the
    // day, and a multiple of the physics' steps.
    let mut params = params.with_step(setup.dt, setup.day);
    if let Some(hours) = args.ocean_interval {
        if hours.is_nan() || hours < 0.0 {
            return Err("--ocean-interval must be 0 or more".into());
        }
        params.transport_interval = (hours * 3600.0 / setup.dt).round().max(1.0) * setup.dt;
    }
    let model = setup
        .model
        .with_humidity_profile(params.radiation)
        .with_dissipative_heating();
    let (mesh, geometry) = (&world.climate.mesh, &world.climate.geometry);
    let nc = mesh.n_cells();
    let land = world.fields.read(world.core.terrain.land_fraction).to_vec();
    let sea = prescribed_sea
        .map(|path| crate::prescribed_sea::load(path, mesh, thickness))
        .transpose()?;
    if ape && land.iter().any(|f| *f > 0.0) {
        return Err(
            "--fixed-sea-temperature: only the ocean's temperature can be prescribed, and this \
             world has land"
                .into(),
        );
    }
    let relief = world
        .fields
        .read(world.core.terrain.surface_height_stddev)
        .to_vec();
    let surface_height = world
        .fields
        .read(world.core.terrain.surface_height)
        .to_vec();
    let settings = restart::Settings {
        planet: &planet_params,
        physics: &params,
        sigma: model.levels().interfaces(),
        dt: setup.dt,
        diffusion: model.hyperdiffusion().map(|d| d.options()),
        terrain: [
            model.surface_geopotential(),
            &relief,
            &surface_height,
            &land,
        ],
        sea: sea.as_ref(),
    }
    .fingerprint();
    let (state, surface_temperature) = initial_state(&model, &world.planet, &params);
    eprintln!("climate: single-column start at {surface_temperature:.1} K");
    let start_surface = if ape {
        mesh.cell_centers()
            .iter()
            .map(|&p| ApeSst::Control.at(fms_grid::coords::to_lat_lon(p).0))
            .collect()
    } else {
        initial_surface_temperature_by_latitude(&model, &world.planet, &params, surface_temperature)
    };
    let physics = match &land_ice {
        None => ColumnPhysics::with_land(
            &model,
            &world.planet,
            params,
            0.0,
            &state,
            start_surface,
            land.clone(),
        ),
        Some(ice) => ColumnPhysics::with_land_and_ice(
            &model,
            &world.planet,
            params,
            0.0,
            &state,
            start_surface,
            land.clone(),
            &ice.climate,
        ),
    }
    .with_relief(relief, &surface_height);
    let physics = if screen {
        physics.with_temperature_2m()
    } else {
        physics
    };
    // Kept to check the sea the run held against the file's at its end.
    let sea_check = sea.clone();
    let physics = if ape {
        physics.with_prescribed_surface()
    } else if let Some(sea) = sea {
        physics.with_prescribed_sea(sea, &state)
    } else {
        physics
    };
    // The diagnostics' fields follow the physics' own in every final-year
    // file and the monthly zonal means.
    let added = crate::climate_outputs::new_names(model.layers());
    let added_count = added.len();
    names.extend(&added);
    // And these of the physics' own, for the seasons of the clouds' effects,
    // the surface's fluxes and the water.
    let monthly_extra = [
        "rad.shortwave_cloud_effect",
        "rad.longwave_cloud_effect",
        "atm.latent_heat_flux",
        "atm.sensible_heat_flux",
        "atm.water_vapour",
        "atm.evaporation",
        "atm.convective_precipitation",
    ];
    let monthly_added = added_count + monthly_extra.len();
    let monthly: Vec<&str> = monthly
        .into_iter()
        .chain(added)
        .chain(monthly_extra)
        .collect();
    // Where each wanted field sits in the physics' list, with the
    // dynamics' fields after it.
    let mut fields_now = physics.cell_fields();
    fields_now.extend(crate::climate_outputs::dynamics_fields(
        &model,
        &fms_atmos::eddies::LayerSample::of(&model, &state),
        &state,
        &fields_now,
    ));
    let units: Vec<&str> = names
        .iter()
        .map(|n| {
            fields_now
                .iter()
                .find(|f| f.name == *n)
                .map_or("", |f| f.units)
        })
        .collect();
    // The fields of `monthly_cells.csv`: with the dry brightening, the
    // land's year's mean wetness too.
    let cells_names: Vec<&str> = crate::climate_outputs::MONTHLY_CELLS
        .iter()
        .copied()
        .chain(dry_brightens.then_some(WETNESS_YEAR))
        .collect();
    let cells_index: Vec<usize> = cells_names
        .iter()
        .map(|n| {
            fields_now
                .iter()
                .position(|f| f.name == *n)
                .ok_or_else(|| format!("the physics has no field {n}"))
        })
        .collect::<Result<_, _>>()?;
    let imprint_index: Vec<usize> = IMPRINT_FIELDS
        .iter()
        .map(|(n, _, _)| {
            fields_now
                .iter()
                .position(|f| f.name == *n)
                .ok_or_else(|| format!("the physics has no field {n}"))
        })
        .collect::<Result<_, _>>()?;
    let index: Vec<usize> = names
        .iter()
        .map(|n| {
            fields_now
                .iter()
                .position(|f| f.name == *n)
                .ok_or_else(|| format!("the physics has no field {n}"))
        })
        .collect::<Result<_, _>>()?;
    let monthly_index: Vec<usize> = monthly
        .iter()
        .map(|n| {
            fields_now
                .iter()
                .position(|f| f.name == *n)
                .ok_or_else(|| format!("the physics has no field {n}"))
        })
        .collect::<Result<_, _>>()?;
    // With the 2 m temperature, the fields its gap from the skin is made
    // of, over the final year.
    let mut screen_gaps = if screen {
        let index = crate::climate_outputs::SCREEN_GAP_FIELDS.map(|n| {
            fields_now
                .iter()
                .position(|f| f.name == n)
                .ok_or_else(|| format!("the physics has no field {n}"))
        });
        let mut found = [0; 7];
        for (to, k) in found.iter_mut().zip(index) {
            *to = k?;
        }
        Some((crate::climate_outputs::ScreenGaps::default(), found))
    } else {
        None
    };
    let basins = fields_now
        .iter()
        .find(|f| f.name == "ocean.basin")
        .expect("the physics reports the ocean's basins")
        .values
        .clone();
    let ice_index = ["ocean.ice_fraction", "ocean.ice_thickness"].map(|n| {
        fields_now
            .iter()
            .position(|f| f.name == n)
            .expect("the physics reports its ice")
    });
    // The heat each ocean transport has brought into each column since the
    // start, whose change over the final year is its mean heating.
    let gained_index = [
        "ocean.ekman_heat_gained",
        "ocean.eddy_heat_gained",
        "ocean.gyre_heat_gained",
        "ocean.diffusion_heat_gained",
    ]
    .map(|n| {
        fields_now
            .iter()
            .position(|f| f.name == n)
            .expect("the physics reports the ocean's transport")
    });
    let model = model.with_forcing(Box::new(physics));
    let bands = args
        .bands
        .unwrap_or_else(|| 2 * ((nc as f64 / 10.0).sqrt().round() as usize).max(8));
    let mut climate = ZonalClimatology::new(&model, bands);
    let lat_bands = LatitudeBands::new(mesh, geometry, bands);
    // The grid-imprint check, in blocks of whole samples.
    let mut imprint = args.imprint_block.map(|days| {
        let samples_per_day = setup.steps_per_day as f64 / sample_every(setup.steps_per_day) as f64;
        let block = ((days * samples_per_day).round() as u64).max(1);
        let (upper, lower) = crate::layered_run::upper_lower(&model);
        GridImprint::with_fields(&model, upper, lower, block, bands, &IMPRINT_FIELDS)
    });
    let physics_steps = params.physics_steps(setup.dt);
    let surface = if let (Some(path), Some(sea)) = (prescribed_sea, &sea_check) {
        format!(
            "; {} steps to the {:.4} h solar day, radiation every {} ({:.2} h), physics every {} ({:.2} h); radiation \
             and moisture over sea temperature and ice cover prescribed from {} ({} slices a year, the ice {} m thick; \
             no ocean heat, currents or ocean spin-up), and a {} m soil store, CO₂ {} ppm{}",
            setup.steps_per_day,
            setup.day / 3600.0,
            (params.radiation_interval / setup.dt).round(),
            params.radiation_interval / 3600.0,
            physics_steps,
            f64::from(physics_steps) * setup.dt / 3600.0,
            path.display(),
            sea.slices(),
            sea.thickness(),
            params.land.soil_depth,
            params.co2,
            describe_interfaces(&params),
        )
    } else if fixed {
        format!(
            "; {} steps to the {:.4} h solar day, radiation every {} ({:.2} h), physics every {} ({:.2} h); radiation \
             and moisture over sea temperatures prescribed as the Aqua-Planet Experiment's CONTROL profile (no ocean \
             currents, sea ice or ocean spin-up), CO₂ {} ppm{}",
            setup.steps_per_day,
            setup.day / 3600.0,
            (params.radiation_interval / setup.dt).round(),
            params.radiation_interval / 3600.0,
            physics_steps,
            f64::from(physics_steps) * setup.dt / 3600.0,
            params.co2,
            describe_interfaces(&params),
        )
    } else {
        format!(
            "; {} steps to the {:.4} h solar day, radiation every {} ({:.2} h), physics every {} ({:.2} h), ocean transport every {} ({:.2} h); radiation and moisture over a {} m mixed layer on a {} m deep ocean {}, and a {} m soil store, CO₂ {} ppm{}; {}",
            setup.steps_per_day,
            setup.day / 3600.0,
            (params.radiation_interval / setup.dt).round(),
            params.radiation_interval / 3600.0,
            physics_steps,
            f64::from(physics_steps) * setup.dt / 3600.0,
            (params.transport_interval / setup.dt).round(),
            params.transport_interval / 3600.0,
            params.ocean.mixed_depth,
            params.ocean.deep_depth,
            currents(&params.ocean),
            params.land.soil_depth,
            params.co2,
            describe_interfaces(&params),
            describe_spin_up(&params.spin_up)
        )
    };
    let description = describe(
        &model,
        &state,
        setup.dt,
        (years * world.planet.year_seconds() / setup.day).round(),
        &surface,
    );
    let overrides = crate::overrides::describe(&overrides);
    eprintln!("climate: {description}{overrides}");
    // The sea's line (printed when the world was built) after the first,
    // with the overrides'.
    let description = format!("{description}\nsea: {}{overrides}", world.sea());

    let dt = setup.dt;
    let per_year = (world.planet.year_seconds() / dt).round() as u64;
    let mut si = stepper(model, state, dt, &args.dynamics);
    // Steps, days, years and months count on from a restart's.
    let mut description = description;
    let window = args.normal_years as usize;
    // With the 2 m temperature, its normal over the land too.
    let extra_normals: &[&'static str] = if screen {
        &[fms_sim::TEMPERATURE_2M]
    } else {
        &[]
    };
    let new_normals =
        |start: u64| RunNormals::with_extra(nc, window, per_year, start, dt, extra_normals);
    let (start_step, mut normals) = match &args.restart {
        Some(path) => {
            let (notes, file) = restart::load(path, &mut si, settings)?;
            // The normals cross only an exact continuation: a warm start's
            // file holds another climate's years.
            let mut normals = new_normals(si.steps());
            let loaded = notes
                .is_empty()
                .then(|| normals.load(|name| restart::array(&file, name)));
            if matches!(loaded, Some(Err(_))) {
                normals = new_normals(si.steps());
            }
            let report = format!(
                "{}\n{}",
                restart::report(path, &si, &notes, per_year, setup.day),
                restart::normals_report(loaded.as_ref(), &normals)
            );
            eprintln!("climate: {report}");
            description.push('\n');
            description.push_str(&report);
            let years_run = si.steps() as f64 / per_year as f64;
            check_end_year(years_run + years, &spin_up, saving)?;
            // The normals carried hold at most this many years before the
            // restart; a window that starts empty holds none.
            let held = (0..12).map(|m| normals.normals().years(m)).max();
            let from = (years_run - held.unwrap_or(0) as f64).max(0.0);
            if let Some(warning) =
                window_warning(from, years_run + years, args.normal_years, &spin_up)
            {
                eprintln!("warning: {warning}");
            }
            (si.steps(), normals)
        }
        None => (0, new_normals(0)),
    };
    let total = start_step + (years * per_year as f64).round() as u64;
    let stats_from = total - per_year;
    let imprint_from =
        start_step + (args.imprint_spinup * setup.steps_per_day as f64).round() as u64;
    let movie_from = total
        .saturating_sub((args.movie_days * setup.steps_per_day as f64).round() as u64)
        .max(start_step);
    let out = Output {
        command: "run",
        dir: args.image.out_dir.join("climate"),
        image: &args.image,
        fps: args.fps,
        all_images: args.all_images,
    };
    let plan = Plan {
        total,
        frames: u64::from(args.frames),
        frames_from: movie_from,
        spinners: pool.spinners,
        stop_after: args.stop_after,
    };
    let mut sums: Vec<Vec<f64>> = vec![vec![0.0; nc]; names.len()];
    let mut samples = 0.0;
    // The budgets and the ocean's transported heat at the start of the
    // statistics year.
    let snapshot = |si: &LayeredSemiImplicit| {
        let forcing = si.model().forcing().expect("climate has forcing");
        let fields = forcing.cell_fields();
        let start = (
            si.model().diagnostics(si.state()),
            si.energy_budget(),
            forcing.budget().expect("physics keeps a budget"),
            si.water(),
            si.water_budget(),
        );
        let gained: Vec<Vec<f64>> = gained_index
            .iter()
            .map(|&k| fields[k].values.clone())
            .collect();
        (start, (si.steps(), gained))
    };
    // A restart may begin the statistics year.
    let (mut start, mut gained_start) = if stats_from <= si.steps() {
        let (start, gained) = snapshot(&si);
        (Some(start), Some(gained))
    } else {
        (None, None)
    };
    let mut saved = Ok(());
    std::fs::create_dir_all(&out.dir)
        .map_err(|e| format!("cannot create {}: {e}", out.dir.display()))?;
    // The run's world, as `fms-climate world` prints it.
    let (world_text, _) = world_settings
        .resolved_text()
        .map_err(|e| format!("cannot make the heightmap's path absolute: {e}"))?;
    let path = out.dir.join("world.txt");
    std::fs::write(&path, world_text)
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    // The inversion watch, every step, and the bottom layer's budget, on
    // request.
    let mut watch = InversionWatch::new(nc);
    let mut bottom_budget = match &args.bottom_budget {
        Some(p) => Some(BottomBudget::new(
            &si,
            mesh.cell_centers(),
            (p[0], p[1], p[2]),
            &params,
            &out.dir,
        )?),
        None => None,
    };
    world.fields.write(basin_id).copy_from_slice(&basins);
    if draws_map(args.all_images, "ocean.basin") {
        write_map(&world, basin_id.key(), None, &out.dir, "FIXED", &args.image)?;
    }
    let path = out.dir.join("monthly_zonal.csv");
    let file = std::fs::File::create(&path)
        .map_err(|e| format!("cannot create {}: {e}", path.display()))?;
    let mut monthly_file = std::io::BufWriter::new(file);
    let mut monthly_result = writeln!(
        monthly_file,
        "year,month,latitude_deg,area_share,ice_cover,ice_volume_m,{}",
        monthly.join(",")
    );
    // Each month's rain belt, from the same zonal means.
    let path = out.dir.join("rain_belt.csv");
    let file = std::fs::File::create(&path)
        .map_err(|e| format!("cannot create {}: {e}", path.display()))?;
    let mut rain_file = std::io::BufWriter::new(file);
    let mut rain_result = writeln!(
        rain_file,
        "year,month,centroid_latitude_deg,tropical_rain_mm_day,subtropical_rain_mm_day"
    );
    let rain_index = 2 + monthly
        .iter()
        .position(|n| *n == "atm.precipitation")
        .expect("precipitation is a monthly field");
    let temperature_index = 2 + monthly
        .iter()
        .position(|n| *n == "rad.surface_temperature")
        .expect("surface temperature is a monthly field");
    let band_latitudes = lat_bands.latitudes();
    let band_degrees: Vec<f64> = band_latitudes.iter().map(|l| l.to_degrees()).collect();
    // The last 12 completed months' zonal-mean precipitation, by month number.
    let mut last_months: Vec<(u64, Vec<f64>)> = Vec::new();
    // And their zonal-mean surface temperature.
    let mut last_temperature: Vec<Vec<f64>> = Vec::new();
    let band_shares: Vec<f64> = {
        let total: f64 = lat_bands.areas().iter().sum();
        lat_bands.areas().iter().map(|a| a / total).collect()
    };
    let mut month_sums: Vec<Vec<f64>> = vec![vec![0.0; nc]; monthly.len() + 2];
    let mut month_samples = 0.0;
    let steps_in_month = |month: u64| month_end_step(month, per_year);
    // Months already complete when a restart begins.
    let mut month_done = 0_u64;
    while steps_in_month(month_done + 1) <= start_step {
        month_done += 1;
    }
    let first_month = month_done;
    // The final 12 months' cells (`--monthly-cells`): from the month that
    // starts 12 before the last one the run completes.
    let mut last_month = month_done;
    while steps_in_month(last_month + 1) <= total {
        last_month += 1;
    }
    let cells_from = last_month.saturating_sub(12).max(first_month);
    let mut cell_month_sums: Vec<Vec<f64>> = vec![vec![0.0; nc]; cells_index.len()];
    let mut cells_file = if args.monthly_cells {
        let path = out.dir.join("monthly_cells.csv");
        let file = std::fs::File::create(&path)
            .map_err(|e| format!("cannot create {}: {e}", path.display()))?;
        let mut file = std::io::BufWriter::new(file);
        let header = writeln!(file, "month,cell,{}", cells_names.join(","));
        Some((file, header, path))
    } else {
        None
    };
    // The final year's eddy statistics and heating by process.
    let mut eddies = fms_atmos::eddies::EddyStatistics::new();
    let mut heating = crate::climate_outputs::HeatingSums::default();
    // The monthly normals' fields, found before the loop in the physics'
    // fields at the run's start step: after any restart was loaded, as the
    // normals made from totals (the precipitation, snowfall, evaporation,
    // runoff and open water) count on from the totals since the start there
    // (`fields_now` is the physics' as built, before loading).
    normals.resolve(
        &si.model()
            .forcing()
            .expect("climate has forcing")
            .cell_fields(),
    )?;
    let mut normals_result = Ok(());
    // The steps `integrate` samples, as it reckons them: every
    // `sample_every`, and the run's last step whether or not it is one.
    let every = sample_every((world.planet.solar_day() / dt).round() as u64);
    let on_sample = |si: &LayeredSemiImplicit| {
        let forcing = si.model().forcing().expect("climate has forcing");
        // Every field this sample reads, built once: the physics', then the
        // dynamics'.
        let layers = fms_atmos::eddies::LayerSample::of(si.model(), si.state());
        let mut fields = forcing.cell_fields();
        let dynamics =
            crate::climate_outputs::dynamics_fields(si.model(), &layers, si.state(), &fields);
        fields.extend(dynamics);
        // The monthly normals, and the restart at the run's end. The normals
        // saved hold the samples a run going on past this step takes up to
        // it: this one if it is a regular sample, not the one taken only
        // because the run ends here.
        let step = si.steps();
        let save_to = args.save_restart.as_ref().filter(|_| step == total);
        let regular = step % every == 0;
        if let Some(path) = save_to
            && !regular
        {
            saved = restart::save(path, si, settings, &normals.save());
        }
        if normals_result.is_ok() {
            normals_result = normals.sample(step, &fields);
        }
        if let Some(path) = save_to
            && regular
        {
            saved = restart::save(path, si, settings, &normals.save());
        }
        if cells_file.is_some() && month_done >= cells_from {
            add_fields(&mut cell_month_sums, &fields, &cells_index);
        }
        {
            let (cover, thickness) = (&fields[ice_index[0]].values, &fields[ice_index[1]].values);
            let (ice, monthly_sums) = month_sums.split_at_mut(2);
            let (area, volume) = ice.split_at_mut(1);
            for_each_mut2(&mut area[0], &mut volume[0], |i, area, volume| {
                let c = cover[i] * (1.0 - land[i]);
                *area += c;
                *volume += c * thickness[i];
            });
            add_fields(monthly_sums, &fields, &monthly_index);
            month_samples += 1.0;
            if let Some(imprint) = &mut imprint
                && si.steps() > imprint_from
            {
                let extra: Vec<&[f64]> = imprint_index
                    .iter()
                    .map(|&f| fields[f].values.as_slice())
                    .collect();
                imprint.sample_with(si.model(), si.state(), &extra);
            }
        }
        if si.steps() >= steps_in_month(month_done + 1) {
            let zonal: Vec<Vec<f64>> = month_sums
                .iter()
                .map(|m| {
                    let mean: Vec<f64> = m.iter().map(|v| v / month_samples).collect();
                    lat_bands.mean(geometry, &mean)
                })
                .collect();
            let (year, month) = (month_done / 12 + 1, month_done % 12 + 1);
            let mut rows = String::new();
            for b in 0..band_latitudes.len() {
                let _ = write!(
                    rows,
                    "{year},{month},{:.3},{:.6}",
                    band_latitudes[b].to_degrees(),
                    band_shares[b],
                );
                // The diagnostics' fields with 7 significant digits.
                for (j, z) in zonal.iter().enumerate() {
                    if j < zonal.len() - monthly_added {
                        let _ = write!(rows, ",{:.6}", z[b]);
                    } else {
                        let _ = write!(rows, ",{}", crate::climate_outputs::significant(z[b]));
                    }
                }
                rows.push('\n');
            }
            if monthly_result.is_ok() {
                monthly_result = monthly_file
                    .write_all(rows.as_bytes())
                    .and_then(|()| monthly_file.flush());
            }
            let rain = &zonal[rain_index];
            let value = |v: Option<f64>| v.map_or(String::new(), |v| format!("{v:.6}"));
            if rain_result.is_ok() {
                rain_result = writeln!(
                    rain_file,
                    "{year},{month},{},{},{}",
                    value(fms_atmos::rain_belt(&band_degrees, rain)),
                    value(fms_atmos::belt_mean(&band_degrees, rain, 0.0, 10.0)),
                    value(fms_atmos::belt_mean(&band_degrees, rain, 20.0, 30.0)),
                )
                .and_then(|()| rain_file.flush());
            }
            if let Some((file, result, _)) = &mut cells_file
                && month_done >= cells_from
            {
                if result.is_ok() {
                    let rows = crate::climate_outputs::monthly_cell_rows(
                        month,
                        &cell_month_sums,
                        month_samples,
                    );
                    *result = file.write_all(rows.as_bytes()).and_then(|()| file.flush());
                }
                for m in &mut cell_month_sums {
                    m.fill(0.0);
                }
            }
            if last_months.len() == crate::circulation::RAIN_BELT_MONTHS {
                last_months.remove(0);
                last_temperature.remove(0);
            }
            last_months.push((month, rain.clone()));
            last_temperature.push(zonal[temperature_index].clone());
            for m in &mut month_sums {
                m.fill(0.0);
            }
            month_samples = 0.0;
            month_done += 1;
        }
        if start.is_none() && si.steps() >= stats_from {
            let (now, gained) = snapshot(si);
            start = Some(now);
            gained_start = Some(gained);
        }
        if si.steps() > stats_from {
            climate.sample(si.model(), si.state());
            add_fields(&mut sums, &fields, &index);
            samples += 1.0;
            eddies.add(&layers);
            if let Some(h) = forcing.layer_heating(si.state()) {
                heating.add(&h);
            }
            if let Some((gaps, index)) = &mut screen_gaps {
                gaps.add(
                    index.map(|k| fields[k].values.as_slice()),
                    &geometry.cell_areas,
                    &land,
                );
            }
        }
    };
    let on_step = |si: &LayeredSemiImplicit, healthy: bool| {
        if healthy {
            watch.update(si.state(), si.steps());
        }
        if let Some(budget) = &mut bottom_budget {
            budget.record(si, healthy);
        }
    };
    let result = integrate(
        &world,
        &fields,
        &mut si,
        &plan,
        &out,
        &description,
        on_sample,
        on_step,
    );
    let budget_written = bottom_budget.map(BottomBudget::finish).transpose();
    let log = match result {
        Ok(log) => log,
        Err(e) => {
            // The watch over the healthy steps, beside the blow-up's dump.
            let _ = watch.write(&out.dir, mesh.cell_centers(), dt, setup.day);
            return Err(e);
        }
    };
    budget_written?;
    if log.stopped_early {
        // The watch over the steps run, as after a blow-up.
        watch.write(&out.dir, mesh.cell_centers(), dt, setup.day)?;
        println!(
            "stopped after {} steps (--stop-after): the timing report and the inversion watch only",
            args.stop_after.unwrap_or_default()
        );
        return Ok(());
    }
    saved?;
    normals_result?;
    monthly_result.map_err(|e| format!("cannot write the monthly means: {e}"))?;
    rain_result.map_err(|e| format!("cannot write the monthly rain belt: {e}"))?;
    if let Some((_, result, path)) = cells_file {
        result.map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("monthly cell means -> {}", path.display());
    }
    let rain_belt =
        crate::circulation::RainBelt::of(&band_degrees, &last_months, month_done - first_month);
    let seasonal_range = crate::circulation::SeasonalRange::of(
        &band_degrees,
        &last_temperature,
        month_done - first_month,
    );
    let means: Vec<Vec<f64>> = sums
        .iter()
        .map(|s| s.iter().map(|v| v / samples).collect())
        .collect();
    write_annual_cells(
        &out.dir.join("annual_cells.csv"),
        mesh.cell_centers(),
        &land,
        &height,
        &names,
        &means,
        names.len() - added_count,
    )?;
    crate::climate_outputs::write_global_means(
        &out.dir.join("global_means.csv"),
        &names,
        &units,
        &means,
        geometry,
        &land,
    )?;
    let path = out.dir.join("monthly_normals.csv");
    if crate::climate_outputs::write_monthly_normals(&path, normals.normals())? {
        println!("monthly normals -> {}", path.display());
    }
    heating.write(
        &out.dir.join("heating_zonal.csv"),
        &lat_bands,
        geometry,
        si.model().levels(),
    )?;
    crate::climate_outputs::write_eddy_fluxes(
        &out.dir.join("eddy_fluxes.csv"),
        &eddies.rows(&lat_bands, geometry),
        si.model().levels(),
        true,
    )?;
    if let Some(k) = names.iter().position(|n| *n == "atm.sea_level_pressure") {
        world.fields.write(sea_level_id).copy_from_slice(&means[k]);
        if draws_map(args.all_images, "atm.sea_level_pressure") {
            write_map(
                &world,
                sea_level_id.key(),
                None,
                &out.dir,
                "FINAL-YEAR MEAN",
                &args.image,
            )?;
        }
    }
    // A prescribed sea has no transport.
    let transport = gained_start
        .filter(|_| !fixed)
        .map(|(from, gained)| {
            let fields = si.model().forcing().expect("forcing").cell_fields();
            let seconds = (si.steps() - from) as f64 * dt;
            let heating: [Vec<f64>; 4] = std::array::from_fn(|j| {
                fields[gained_index[j]]
                    .values
                    .iter()
                    .zip(&gained[j])
                    .map(|(now, then)| (now - then) / seconds)
                    .collect()
            });
            ocean_heat_transport(
                si.model(),
                &lat_bands,
                &land,
                &heating,
                &out.dir,
                args.image.width,
                args.all_images,
            )
        })
        .transpose()?;
    let overturning = climate.overturning();
    let (upper, lower) = crate::layered_run::upper_lower(si.model());
    let all_layers = climate.means();
    let circulation = fms_atmos::Circulation::of(&all_layers, &overturning, upper, lower);
    let contrast = fms_atmos::circulation::equator_pole_contrast(
        &all_layers.latitude,
        &all_layers.temperature[lower],
    );
    let zonal = crate::layered_run::upper_and_lower(si.model(), all_layers);
    let zonal_physics: Vec<Vec<f64>> = means.iter().map(|m| lat_bands.mean(geometry, m)).collect();

    // Annual-mean maps. The gyres' fields are drawn on the cells wet for the
    // gyres alone, centred on zero.
    let gyre_maps = ["ocean.gyre_streamfunction", "ocean.gyre_heating"];
    for ((id, mean), name) in ids.iter().zip(&means).zip(&names) {
        if (fixed && OCEAN_MAPS.contains(name)) || !draws_map(args.all_images, name) {
            continue;
        }
        if gyre_maps.contains(name) {
            let wet_only: Vec<f64> = mean
                .iter()
                .zip(&land)
                .map(|(&v, &f)| {
                    if 1.0 - f >= WET_OCEAN_FRACTION {
                        v
                    } else {
                        f64::NAN
                    }
                })
                .collect();
            let units = world.fields.meta(id.key()).spec.units;
            write_gyre_map(
                &world.climate,
                &wet_only,
                name,
                units,
                "FINAL-YEAR MEAN",
                &args.image,
                &out.dir,
            )?;
            continue;
        }
        world.fields.write(*id).copy_from_slice(mean);
        write_map(
            &world,
            id.key(),
            None,
            &out.dir,
            "FINAL-YEAR MEAN",
            &args.image,
        )?;
    }

    // Zonal means: CSV and chart.
    let mut csv = String::from(
        "latitude_deg,wind_upper_m_s,wind_lower_m_s,temperature_upper_k,temperature_lower_k,surface_pressure_pa",
    );
    // Physics fields by name (units: `ColumnPhysics::cell_fields`).
    for name in &names {
        let _ = write!(csv, ",{name}");
    }
    csv.push('\n');
    for (i, latitude) in zonal.latitude.iter().enumerate() {
        let _ = write!(
            csv,
            "{},{},{},{},{},{}",
            latitude,
            zonal.wind[0][i],
            zonal.wind[1][i],
            zonal.temperature[0][i],
            zonal.temperature[1][i],
            zonal.surface_pressure[i],
        );
        for z in &zonal_physics {
            let _ = write!(csv, ",{}", z[i]);
        }
        csv.push('\n');
    }
    let path = out.dir.join("zonal_mean.csv");
    std::fs::write(&path, csv).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("zonal means -> {}", path.display());
    let net: Vec<f64> = zonal_physics[2]
        .iter()
        .zip(&zonal_physics[1])
        .map(|(a, o)| a - o)
        .collect();
    let series = [
        Series {
            title: "SURFACE TEMPERATURE (K)".into(),
            values: &zonal_physics[0],
        },
        Series {
            title: "UPPER-LAYER EASTWARD WIND (M/S)".into(),
            values: &zonal.wind[0],
        },
        Series {
            title: "LOWER-LAYER EASTWARD WIND (M/S)".into(),
            values: &zonal.wind[1],
        },
        Series {
            title: "ABSORBED SUNLIGHT MINUS OUTGOING LONGWAVE (W/M2)".into(),
            values: &net,
        },
        Series {
            title: "PRECIPITATION (MM/DAY)".into(),
            values: &zonal_physics[4],
        },
        Series {
            title: "EVAPORATION (MM/DAY)".into(),
            values: &zonal_physics[5],
        },
        Series {
            title: "CLOUD COVER".into(),
            values: &zonal_physics[6],
        },
    ];
    let axis = TimeAxis {
        times: &zonal.latitude,
        caption: "LATITUDE (DEGREES)",
        hours: false,
    };
    if args.all_images {
        let header = format!("CLIMATE: FINAL-YEAR ZONAL MEANS, {nc} CELLS");
        let (pixels, height) = chart::render_chart(args.image.width, &header, &axis, &series);
        let path = out.dir.join("zonal_mean.png");
        write_png(&path, args.image.width, height, &pixels, &chart::palette())
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("zonal-mean chart -> {}", path.display());
    }
    crate::circulation::write_overturning(
        &overturning,
        &out.dir,
        args.image.width,
        &format!("CLIMATE: FINAL-YEAR OVERTURNING, {nc} CELLS"),
        args.all_images,
    )?;
    let measures: Vec<(&str, Option<f64>)> = [("equator_pole_contrast_k", Some(contrast))]
        .into_iter()
        .chain(rain_belt.measures())
        .chain(seasonal_range.measures())
        .collect();
    crate::circulation::write_measures(&circulation, &measures, &out.dir)?;
    if args.all_images {
        rain_belt.write_chart(
            &out.dir,
            args.image.width,
            &format!("CLIMATE: RAIN BELT, FINAL 12 MONTHS, {nc} CELLS"),
        )?;
    }

    // Summary.
    let area: f64 = geometry.cell_areas.iter().sum();
    let global = |v: &[f64]| -> f64 {
        v.iter()
            .zip(&geometry.cell_areas)
            .map(|(x, a)| x * a)
            .sum::<f64>()
            / area
    };
    let mut summary = format!("fms-climate run: {description}\n\n");
    let g =
        |name: &str| global(&means[names.iter().position(|n| *n == name).expect("known field")]);
    let (asr, olr) = (g("rad.absorbed_shortwave"), g("rad.outgoing_longwave"));
    let _ = writeln!(
        summary,
        "Final-year global means: surface temperature {:.2} K, absorbed sunlight {asr:.1} W/m², \
         outgoing longwave {olr:.1} W/m², planetary albedo {:.3}",
        g("rad.surface_temperature"),
        1.0 - asr / (world.planet.mean_flux() / 4.0),
    );
    let _ = writeln!(
        summary,
        "Clouds: cover {:.2} (high {:.2}, low {:.2}), radiative effect {:+.1} W/m² shortwave, {:+.1} longwave",
        g("atm.cloud_cover"),
        g("atm.high_cloud"),
        g("atm.low_cloud"),
        g("rad.shortwave_cloud_effect"),
        g("rad.longwave_cloud_effect"),
    );
    let _ = writeln!(
        summary,
        "Water: vapour {:.1} kg/m², relative humidity {:.2} upper / {:.2} lower layer; precipitation {:.2} mm/day \
         ({:.2} convective, {:.2} snow), evaporation {:.2} mm/day",
        g("atm.water_vapour"),
        g("atm.relative_humidity_upper"),
        g("atm.relative_humidity_lower"),
        g("atm.precipitation"),
        g("atm.convective_precipitation"),
        g("atm.snowfall"),
        g("atm.evaporation"),
    );
    let _ = writeln!(
        summary,
        "Surface (W/m²): sunlight absorbed {:.1}, net longwave loss {:.1} ({:.1} under clear skies), \
         latent heat {:.1}, sensible heat {:.1}",
        g("rad.surface_shortwave"),
        g("rad.surface_longwave"),
        g("rad.clear_surface_longwave"),
        g("atm.latent_heat_flux"),
        g("atm.sensible_heat_flux"),
    );
    summary.push_str(&crate::climate_outputs::summary_line(g));
    let final_year = |name: &str| {
        let k = names.iter().position(|n| *n == name).expect("known field");
        crate::climate_outputs::global_land_sea(&geometry.cell_areas, &land, &means[k])
    };
    // The normals' temperature the terrain-grid climate reads.
    let (temperature_field, temperature_name) = if screen {
        (fms_sim::TEMPERATURE_2M, "land.temperature_2m")
    } else {
        (fms_sim::terrain_climate::TEMPERATURE, "")
    };
    let [temperature, land_temperature, _] = final_year(temperature_field);
    let final_means = [
        temperature,
        land_temperature,
        final_year("atm.precipitation")[0],
    ];
    summary.push_str(&if screen {
        crate::climate_outputs::normals_summary_of(
            normals.normals(),
            &geometry.cell_areas,
            &land,
            final_means,
            (temperature_field, temperature_name),
        )
    } else {
        crate::climate_outputs::normals_summary(
            normals.normals(),
            &geometry.cell_areas,
            &land,
            final_means,
        )
    });
    if let Some((gaps, _)) = &screen_gaps {
        summary.push_str(&gaps.summary());
    }
    // The climate on the terrain grid, from the normals: the bottom layer's
    // air brought to each terrain cell's height along the lapse rate the
    // model brings it to the surface with (0 there is the dry adiabat).
    if normals.normals().is_complete() {
        let started = Instant::now();
        let rate = params.surface_layer.air_lapse_rate;
        let lapse_rate = if rate == 0.0 {
            planet_params.gravity / si.model().gas().heat_capacity
        } else {
            rate
        };
        // The biome rule reads the model's own soil and snow: where its soil
        // evaporates freely and what snow covers its land.
        let mut settings = TerrainClimateSettings::new(lapse_rate, params.land.soil_water_capacity);
        settings.biome.free_evaporation = params.land.critical_wetness;
        settings.biome.snow_cover = params.land.snow_covering;
        settings.temperature = temperature_field;
        let terrain = TerrainClimate::new(&world, normals.normals(), &height, &settings)?;
        let climate_grid = if screen {
            summary.push_str(
                "Terrain-grid climate: it reads the normals' land.temperature_2m, the air 2 m \
                 above the land (--climate-temperature 2m)\n",
            );
            crate::climate_products::ClimateGridMeans::with_temperature(
                normals.normals(),
                temperature_field,
                "Land 2 m air temperature",
            )?
        } else {
            crate::climate_products::ClimateGridMeans::new(normals.normals())?
        };
        summary.push_str(&crate::climate_products::write(
            &world,
            &climate_fields,
            &terrain,
            &climate_grid,
            &out.dir,
            &args.image,
            "ANNUAL MEAN OF THE MONTHLY NORMALS",
        )?);
        println!(
            "terrain climate: {:.1} s, its maps and tables included",
            started.elapsed().as_secs_f64()
        );
        // The rivers: the normals' runoff down the drainage network.
        let started = Instant::now();
        let routed = crate::drainage::routing_heights(&world, args.routing_height)?;
        let drainage = fms_sim::drainage::build_on(&world, &routed.heights);
        fms_sim::drainage::publish_on(&world, &drainage, &drainage_fields, &routed.heights);
        let discharge = fms_sim::discharge::build(&world, &drainage, normals.normals())?;
        fms_sim::discharge::publish(&world, &discharge, &discharge_fields);
        // The lakes the normals' year keeps in the hollows, and the flow
        // below them, unless every hollow is taken as full and overflowing.
        let lakes = if args.no_lakes {
            None
        } else {
            let lakes = fms_sim::lakes::build(
                &world,
                &drainage,
                &routed.heights,
                &discharge,
                normals.normals(),
            )?;
            fms_sim::lakes::publish(&world, &lakes, &discharge_fields);
            Some(lakes)
        };
        let rivers = crate::drainage::rivers_summary(
            &world,
            &drainage,
            &discharge,
            lakes.as_ref(),
            normals.normals(),
            args.river_flow,
            &routed.description(),
        )?;
        // Open water's evaporation at the land follows the runoff's line,
        // the rivers' first.
        let mut lines = rivers.split_inclusive('\n');
        summary.extend(lines.next());
        summary.push_str(&crate::climate_outputs::open_water_summary(
            normals.normals(),
            &geometry.cell_areas,
            &land,
        ));
        summary.extend(lines);
        if args.all_images {
            let k = normals
                .normals()
                .field(fms_sim::OPEN_WATER)
                .expect("the normals hold open water");
            world
                .fields
                .write(open_water_id)
                .copy_from_slice(&crate::climate_outputs::annual_normal(normals.normals(), k));
            // The sea, a climate cell with no land, is drawn as sea.
            let no_land: Vec<bool> = land.iter().map(|&f| f == 0.0).collect();
            crate::layered_run::write_land_map(
                &world,
                open_water_id.key(),
                &no_land,
                &out.dir,
                "ANNUAL MEAN OF THE MONTHLY NORMALS",
                &args.image,
            )?;
        }
        let runoff = world.fields.read(discharge_fields.runoff).to_vec();
        let ice: Vec<bool> = terrain
            .biome
            .iter()
            .map(|&b| b == fms_climatology::biome::Biome::Ice.index())
            .collect();
        crate::rivers::write(
            &world,
            &drainage,
            &discharge,
            lakes.as_ref(),
            &runoff,
            &ice,
            args.river_flow,
            &out.dir,
            &args.image,
        )?;
        crate::lakes::write(
            &world,
            &drainage,
            lakes.as_ref(),
            &routed.heights,
            &out.dir,
            &args.image,
        )?;
        if args.all_images {
            for key in [
                drainage_fields.area.key(),
                drainage_fields.fill_depth.key(),
                discharge_fields.runoff.key(),
                discharge_fields.discharge.key(),
            ] {
                write_map(
                    &world,
                    key,
                    None,
                    &out.dir,
                    "ANNUAL MEAN OF THE MONTHLY NORMALS",
                    &args.image,
                )?;
            }
        }
        println!(
            "rivers: {:.1} s, the lows' reading ({:.1} s) included",
            started.elapsed().as_secs_f64(),
            routed.seconds
        );
    } else {
        summary.push_str(
            "Terrain-grid climate: not written, as the monthly normals do not hold every month\n",
        );
    }
    if let Some(line) = transport {
        summary.push_str(&line);
    }
    if let Some((d0, e0, b0, w0, wb0)) = start {
        let d1 = si.model().diagnostics(si.state());
        let (e1, b1, w1, wb1) = (
            si.energy_budget(),
            si.model()
                .forcing()
                .and_then(|f| f.budget())
                .expect("budget"),
            si.water(),
            si.water_budget(),
        );
        let seconds = (si.steps() - stats_from) as f64 * dt;
        let r2 = si.model().operators().radius().powi(2);
        let wm2 = |j: f64| j / seconds / (area * r2);
        let toa = (b1.absorbed - b0.absorbed) - (b1.outgoing - b0.outgoing);
        // Latent energy of the water the budget closes on (the mean of the two
        // leapfrog levels).
        let atmosphere = (d1.energy - d0.energy) + LATENT_HEAT * (w1 - w0);
        let slab = b1.stored - b0.stored;
        let reservoir = b1.reservoir - b0.reservoir;
        // A prescribed sea is a reservoir that takes up whatever the
        // surface's fluxes bring it.
        let surface_uptake = if ape {
            format!(
                "the prescribed sea's uptake (its temperature held, so any amount) {:+.3}",
                wm2(slab)
            )
        } else if prescribed_sea.is_some() {
            format!(
                "land uptake {:+.3} + the prescribed sea's uptake (sea and ice, any amount) {:+.3}",
                wm2(slab - reservoir),
                wm2(reservoir)
            )
        } else {
            format!("surface uptake {:+.3}", wm2(slab))
        };
        // Friction's and diffusion's lost kinetic energy comes back as heat;
        // what's left of them is round-off.
        let friction = e1.forcing.kinetic - e0.forcing.kinetic;
        let returned = b1.dissipated - b0.dissipated;
        let diffusion = e1.diffusion.total() - e0.diffusion.total();
        let _ = writeln!(
            summary,
            "Final-year energy budget (W/m²): net in at the top of the atmosphere {:+.3} = atmosphere uptake {:+.3} \
             (enthalpy and latent) + {surface_uptake} + residual {:+.4}; friction dissipated {:.3} \
             (returned as heat, net {:+.1e}), diffusion's net {:+.1e}",
            wm2(toa),
            wm2(atmosphere),
            wm2(toa - atmosphere - slab + friction + returned + diffusion),
            -wm2(friction),
            wm2(friction + returned),
            wm2(diffusion),
        );
        let exchanged = (b1.evaporated - b0.evaporated) - (b1.precipitated - b0.precipitated);
        let (filter, fixer) = (wb1.filter - wb0.filter, wb1.fixer - wb0.fixer);
        let _ = writeln!(
            summary,
            "Final-year water budget (kg): change {:+.4e} = evaporation − precipitation {:+.4e} + time filter {:+.2e} \
             + fixer {:+.2e} + residual {:+.1e}",
            w1 - w0,
            exchanged,
            filter,
            fixer,
            (w1 - w0) - exchanged - filter - fixer,
        );
        let (soil, runoff) = (b1.soil_water - b0.soil_water, b1.runoff - b0.runoff);
        let snow = b1.snow - b0.snow;
        let ocean = b1.ocean_exchange - b0.ocean_exchange;
        let _ = writeln!(
            summary,
            "Final-year land water (kg): soil change {:+.4e}, snow change {:+.4e}, runoff {:.4e}; atmosphere, land and runoff \
             change {:+.4e} = ocean evaporation − precipitation {:+.4e} + filter and fixer, residual {:+.1e}",
            soil,
            snow,
            runoff,
            (w1 - w0) + soil + snow + runoff,
            ocean,
            (w1 - w0) + soil + snow + runoff - ocean - filter - fixer,
        );
    }
    if let Some(sea) = &sea_check {
        let forcing = si.model().forcing().expect("climate has forcing");
        // The last radiation step is one of the last `every`.
        let every = (params.radiation_interval / dt).round() as u64;
        let year = world.planet.year_seconds();
        let since: Vec<f64> = (0..every.min(si.steps()))
            .map(|k| (si.steps() - k) as f64 * dt / year)
            .collect();
        summary.push_str(&crate::prescribed_sea::departure(
            sea,
            &params.ocean.ice.expect("a prescribed sea has ice"),
            &forcing.cell_fields(),
            &land,
            &since,
            si.steps() as f64 * dt / year,
        ));
    }
    summary.push_str(&crate::circulation::summary(
        &circulation,
        &overturning,
        Some(contrast),
        Some((&rain_belt, &seasonal_range)),
    ));
    let _ = writeln!(
        summary,
        "Means of {samples} samples ({SAMPLES_PER_DAY} per day) over the final year."
    );
    watch.write(&out.dir, mesh.cell_centers(), dt, setup.day)?;
    summary.push_str(&watch.summary(mesh.cell_centers(), dt, setup.day));
    if let Some(imprint) = &imprint {
        let block_days = args.imprint_block.expect("an imprint check has blocks");
        let results = if imprint.complete_blocks() >= 2 {
            let days = |step: u64| step as f64 * dt / setup.day;
            let results = imprint.results();
            crate::imprint::write(
                imprint,
                &results,
                &world.climate,
                &out.dir,
                &args.image,
                &format!("DAYS {:.0} TO {:.0}", days(imprint_from), days(si.steps())),
                args.all_images,
            )?;
            results
        } else {
            Vec::new()
        };
        summary.push_str(&crate::imprint::summary(imprint, &results, block_days));
        if !results.is_empty() && land.iter().any(|f| *f > 0.0) {
            summary.push_str(
                "  With land, the time mean is not expected to be zonally symmetric: the residuals \
                 hold the land's pattern as well as any of the grid's.\n",
            );
        }
        if !results.is_empty() && args.restart.is_some() {
            summary.push_str(
                "  The check isn't saved in restart files: it covers this run only, from its \
                 spin-up on.\n",
            );
        }
    }
    let path = out.dir.join("summary.txt");
    std::fs::write(&path, &summary).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    print!("{summary}");
    // Setup runs to the loop's start; output is everything after its end,
    // the time loop's own maps and GIF included.
    let whole = run_started.elapsed();
    let setup = log
        .loop_started
        .map_or(whole, |started| started.duration_since(run_started));
    let output = whole.saturating_sub(setup + log.loop_time);
    eprintln!(
        "timing: whole run {:.1} s: setup {:.1} s, time loop {:.1} s, output {:.1} s",
        whole.as_secs_f64(),
        setup.as_secs_f64(),
        log.loop_time.as_secs_f64(),
        output.as_secs_f64()
    );
    Ok(())
}

/// Writes the final year's northward ocean heat transport by each transport
/// and their total, from each one's mean heating per unit of ocean (W m⁻²,
/// Ekman, eddies, gyres, diffusion), as `ocean_heat_transport.csv` and,
/// with `chart`, a chart, and returns the summary's line.
fn ocean_heat_transport(
    model: &fms_atmos::LayeredModel<'_>,
    bands: &LatitudeBands,
    land: &[f64],
    heating: &[Vec<f64>; 4],
    dir: &Path,
    width: usize,
    chart: bool,
) -> Result<String, String> {
    let ops = model.operators();
    let r2 = ops.radius() * ops.radius();
    let area: Vec<f64> = ops
        .geometry()
        .cell_areas
        .iter()
        .zip(land)
        .map(|(a, f)| (1.0 - f) * a * r2)
        .collect();
    let mut q: Vec<Vec<f64>> = heating
        .iter()
        .map(|h| {
            northward_transport(bands, h, &area)
                .iter()
                .map(|w| w / 1e15)
                .collect()
        })
        .collect();
    let total: Vec<f64> = (0..q[0].len())
        .map(|k| q.iter().map(|c| c[k]).sum())
        .collect();
    q.push(total);
    let latitudes = edge_latitudes(bands);
    let names = ["Ekman", "eddies", "gyres", "diffusion", "total"];
    let mut csv = String::from("latitude_deg,ekman_pw,eddies_pw,gyres_pw,diffusion_pw,total_pw\n");
    for (k, lat) in latitudes.iter().enumerate() {
        let _ = write!(csv, "{lat:.3}");
        for c in &q {
            let _ = write!(csv, ",{:.6}", c[k]);
        }
        csv.push('\n');
    }
    let path = dir.join("ocean_heat_transport.csv");
    std::fs::write(&path, csv).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("ocean heat transport -> {}", path.display());
    let series: Vec<Series> = names
        .iter()
        .zip(&q)
        .map(|(name, values)| Series {
            title: format!(
                "NORTHWARD OCEAN HEAT TRANSPORT, {} (PW)",
                name.to_uppercase()
            ),
            values,
        })
        .collect();
    let axis = TimeAxis {
        times: &latitudes,
        caption: "LATITUDE (DEGREES)",
        hours: false,
    };
    if chart {
        let (pixels, height) = chart::render_chart(
            width,
            "CLIMATE: FINAL-YEAR NORTHWARD OCEAN HEAT TRANSPORT",
            &axis,
            &series,
        );
        let path = dir.join("ocean_heat_transport.png");
        write_png(&path, width, height, &pixels, &chart::palette())
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("ocean heat transport chart -> {}", path.display());
    }
    let extreme = |values: &[f64], north: bool| {
        let pick = |a: &(usize, &f64), b: &(usize, &f64)| a.1.total_cmp(b.1);
        let (k, v) = if north {
            values.iter().enumerate().max_by(pick)
        } else {
            values.iter().enumerate().min_by(pick)
        }
        .expect("bands");
        format!("{v:+.3} at {:.0}°", latitudes[k])
    };
    let mut line = String::from(
        "Ocean heat transport (PW, final-year mean of every step; most northward / most southward):",
    );
    for (name, values) in names.iter().zip(&q) {
        let _ = write!(
            line,
            " {name} {} / {};",
            extreme(values, true),
            extreme(values, false)
        );
    }
    let equator = latitudes.iter().position(|l| l.abs() < 1e-9);
    if let Some(k) = equator {
        let _ = write!(line, " total at the equator {:+.3};", q[4][k]);
    }
    let _ = writeln!(
        line,
        " at the north pole (closure) {:+.1e}",
        q[4].last().expect("bands")
    );
    Ok(line)
}

/// How the ocean's currents read in the run's description.
fn currents(ocean: &OceanParams) -> String {
    let mut parts = Vec::new();
    match ocean.ekman {
        Some(EkmanParams { sverdrup: true, .. }) => {
            parts.push("Ekman transport (Sverdrup at the equator)".to_string());
        }
        Some(_) => parts.push("Ekman transport".into()),
        None => {}
    }
    if ocean.eddies.is_some() {
        parts.push("eddy transport".into());
    }
    if let Some(gyres) = ocean.gyres {
        parts.push(format!("wind-driven gyres over {} m", gyres.depth));
    }
    match parts.split_last() {
        None => "without currents".into(),
        Some((last, [])) => format!("with {last}"),
        Some((last, rest)) => format!("with {} and {last}", rest.join(", ")),
    }
}

/// `sums[j][i] += fields[index[j]].values[i]` for every cell `i`: on a grid
/// whose loops are split, the sums side by side in one region (on the main
/// thread every region is a hand-off to the pool), otherwise in order on
/// this thread.
fn add_fields(sums: &mut [Vec<f64>], fields: &[CellField], index: &[usize]) {
    let add = |(sum, &f): (&mut Vec<f64>, &usize)| {
        let values = &fields[f].values;
        for_each_mut(sum, |i, s| *s += values[i]);
    };
    if sums.first().is_some_and(|sum| splits(sum.len())) {
        sums.par_iter_mut().zip(index).for_each(add);
    } else {
        sums.iter_mut().zip(index).for_each(add);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_description_names_the_currents() {
        let default = OceanParams::default();
        assert_eq!(
            currents(&default),
            "with Ekman transport (Sverdrup at the equator), eddy transport and wind-driven gyres over 700 m"
        );
        assert_eq!(currents(&OceanParams::still()), "without currents");
        let plain = OceanParams {
            ekman: Some(EkmanParams {
                sverdrup: false,
                ..EkmanParams::default()
            }),
            gyres: None,
            ..default
        };
        assert_eq!(currents(&plain), "with Ekman transport and eddy transport");
        assert_eq!(
            currents(&OceanParams {
                ekman: None,
                gyres: None,
                ..default
            }),
            "with eddy transport"
        );
        assert_eq!(
            currents(&OceanParams {
                gyres: Some(GyreParams::default()),
                ..OceanParams::still()
            }),
            "with wind-driven gyres over 700 m"
        );
    }

    #[test]
    fn the_gyre_options_set_the_gyres() {
        let ocean = |options: &[&str]| parse(options).ocean().gyres;
        let every_five_days = GyreParams {
            interval: GYRE_INTERVAL_DAYS * 86_400.0,
            ..GyreParams::default()
        };
        assert_eq!(ocean(&[]), Some(every_five_days));
        assert_eq!(ocean(&["--no-ocean-gyres"]), None);
        assert_eq!(
            ocean(&["--ocean-gyre-depth", "500", "--ocean-gyre-friction", "1e-6"]),
            Some(GyreParams {
                depth: 500.0,
                friction: 1e-6,
                ..every_five_days
            })
        );
        assert_eq!(
            ocean(&["--ocean-gyre-interval", "1"]),
            Some(GyreParams::default())
        );
    }

    #[test]
    fn two_years_in_true_time_follow_the_last_jump() {
        let spin_up = |jumps, first_year, every| OceanSpinUp {
            jumps,
            first_year,
            every,
            ..OceanSpinUp::default()
        };
        // The default schedule: jumps end years 2–4, so 6 years.
        assert!(check_years(6.0, &spin_up(3, 2, 1)).is_ok());
        let short = check_years(5.0, &spin_up(3, 2, 1)).unwrap_err();
        assert!(short.contains("at least 6"), "{short}");
        assert!(short.contains("ends year 4"), "{short}");
        // As before: N + 3 years for N jumps from the second year on.
        for n in 1..6 {
            let years = f64::from(n + 3);
            assert!(check_years(years, &spin_up(n, 2, 1)).is_ok());
            assert!(check_years(years - 0.5, &spin_up(n, 2, 1)).is_err());
        }
        // Jumps ending years 3, 5 and 7 need 9 years; 4, 5 and 6 need 8.
        assert!(check_years(9.0, &spin_up(3, 3, 2)).is_ok());
        assert!(check_years(8.0, &spin_up(3, 3, 2)).is_err());
        assert!(check_years(8.0, &spin_up(3, 4, 1)).is_ok());
        assert!(check_years(7.0, &spin_up(3, 4, 1)).is_err());
        // No jumps, no limit.
        assert!(check_years(2.0, &spin_up(0, 2, 1)).is_ok());
    }

    #[test]
    fn a_window_that_reaches_back_before_the_last_jump_is_warned_of() {
        let currents = OceanSpinUp::with_currents();
        let still = OceanSpinUp::still();
        // The default runs hold their default window in true time.
        for (spin_up, currents) in [(&currents, true), (&still, false)] {
            let (preset, years) = preset(currents);
            assert_eq!(&preset, spin_up);
            assert_eq!(years, f64::from(spin_up.last_jump_year().unwrap()) + 5.0);
            assert_eq!(window_warning(0.0, years, 5, spin_up), None);
            // A year less, or a window a year longer, does not.
            assert!(window_warning(0.0, years - 1.0, 5, spin_up).is_some());
            assert!(window_warning(0.0, years, 6, spin_up).is_some());
        }
        // Nine years with currents: the last jump ends year 7, two follow.
        let warning = window_warning(0.0, 9.0, 5, &currents).unwrap();
        assert!(warning.contains("--normal-years 5"), "{warning}");
        assert!(warning.contains("ends year 7"), "{warning}");
        assert!(warning.contains("; 2 of the run's years"), "{warning}");
        assert_eq!(window_warning(0.0, 9.0, 2, &currents), None);
        // A window that started empty after the last jump cannot reach back;
        // one carried from before it can.
        assert_eq!(window_warning(9.0, 10.0, 5, &currents), None);
        assert_eq!(window_warning(7.0, 10.0, 5, &currents), None);
        assert!(window_warning(6.0, 10.0, 5, &currents).is_some());
        // A run that stops at or before the last jump is to be continued.
        assert_eq!(window_warning(0.0, 7.0, 5, &currents), None);
        assert_eq!(window_warning(0.0, 5.0, 5, &currents), None);
        // No jumps, nothing to reach back to.
        let none = OceanSpinUp {
            jumps: 0,
            ..OceanSpinUp::with_currents()
        };
        assert_eq!(window_warning(0.0, 3.0, 5, &none), None);
    }

    /// The climate options parsed from `options`.
    fn try_parse(options: &[&str]) -> Result<ClimateArgs, clap::Error> {
        use clap::Parser;
        #[derive(Parser)]
        struct Cli {
            #[command(flatten)]
            climate: ClimateArgs,
        }
        let argv = std::iter::once("run").chain(options.iter().copied());
        Cli::try_parse_from(argv).map(|cli| cli.climate)
    }

    fn parse(options: &[&str]) -> ClimateArgs {
        try_parse(options).unwrap()
    }

    #[test]
    fn a_prescribed_sea_runs_without_restarts() {
        assert!(parse(&["--fixed-sea-temperature"]).fixed_sea_temperature);
        assert!(!parse(&[]).fixed_sea_temperature);
        for other in ["--restart", "--save-restart"] {
            let error = try_parse(&["--fixed-sea-temperature", other, "x.fmsrst"])
                .err()
                .expect("conflicts");
            assert_eq!(error.kind(), clap::error::ErrorKind::ArgumentConflict);
        }
        let check = parse(&["--imprint-block", "50"]);
        assert_eq!(
            (check.imprint_block, check.imprint_spinup),
            (Some(50.0), 200.0)
        );
        assert_eq!(parse(&[]).imprint_block, None);
    }

    #[test]
    fn a_sea_prescribed_from_a_file_restarts_but_not_with_the_aquaplanets() {
        let args = parse(&["--prescribed-sea", "sea.bin", "--restart", "x.fmsrst"]);
        assert_eq!(args.prescribed_sea, Some(PathBuf::from("sea.bin")));
        assert_eq!(args.prescribed_ice_thickness, 1.5);
        let error = try_parse(&["--fixed-sea-temperature", "--prescribed-sea", "sea.bin"])
            .err()
            .expect("conflicts");
        assert_eq!(error.kind(), clap::error::ErrorKind::ArgumentConflict);
    }

    #[test]
    fn the_overrides_apply_after_the_dedicated_options_and_are_described() {
        let args = parse(&[
            "--freeze-dry-humidity",
            "0.002",
            "--set",
            "moisture.clouds.freeze_dry_humidity=0.001",
            "--set",
            "land.albedo = 0.25",
        ]);
        let (params, done) = args
            .physics_with_overrides(420.0, OceanSpinUp::default())
            .unwrap();
        assert_eq!(params.moisture.clouds.freeze_dry_humidity, 0.001);
        assert_eq!(params.land.albedo, 0.25);
        assert_eq!(
            crate::overrides::describe(&done),
            "\nparameter override: moisture.clouds.freeze_dry_humidity = 0.001 (default 0.002)\
             \nparameter override: land.albedo = 0.25 (default 0.2389)"
        );
        // None is the run as before, and a run's fingerprint follows them.
        let plain = parse(&[]);
        let (none, done) = plain
            .physics_with_overrides(420.0, OceanSpinUp::default())
            .unwrap();
        assert!(done.is_empty());
        assert_eq!(none, plain.physics(420.0, OceanSpinUp::default()));
        let fingerprint = |physics: &PhysicsParams| {
            crate::restart::Settings {
                planet: &fms_planet::PlanetParams::earth(),
                physics,
                sigma: &CLIMATE_LEVELS,
                dt: 600.0,
                diffusion: None,
                terrain: [&[], &[], &[], &[]],
                sea: None,
            }
            .fingerprint()
        };
        assert_ne!(fingerprint(&none), fingerprint(&params));
        let mut same = none;
        settable::set(&mut same, "land.albedo", "0.2389").unwrap();
        assert_eq!(fingerprint(&none), fingerprint(&same));
        let error = parse(&["--set", "land.albedoo=1"])
            .physics_with_overrides(420.0, OceanSpinUp::default())
            .unwrap_err();
        assert!(error.contains("land.albedo"), "{error}");
    }

    #[test]
    fn the_bottom_budget_takes_a_point_and_a_radius() {
        assert_eq!(
            parse(&["--bottom-budget", "-58.8,-86.7,6"]).bottom_budget,
            Some(vec![-58.8, -86.7, 6.0])
        );
        assert_eq!(parse(&[]).bottom_budget, None);
    }

    #[test]
    fn the_boundary_top_is_bounded_by_default_and_inf_turns_it_off() {
        assert_eq!(parse(&[]).boundary_top_excess, 0.04);
        assert_eq!(
            parse(&["--boundary-top-excess", "0.06"]).boundary_top_excess,
            0.06
        );
        assert_eq!(
            parse(&["--boundary-top-excess", "inf"]).boundary_top_excess,
            f64::INFINITY
        );
        assert!(describe_top_excess(0.04).contains("within 0.04"));
        assert!(describe_top_excess(f64::INFINITY).contains("no bound"));
        // `radiation.top_interface_profile` adds its clause, and only it.
        let mut params = PhysicsParams::default();
        assert!(describe_interfaces(&params).contains("in-layer profile at the interface"));
        params.surface_layer.top_profile = false;
        assert_eq!(
            describe_interfaces(&params),
            describe_top_excess(params.surface_layer.top_excess)
        );
        params.radiation.top_interface_profile = true;
        assert_eq!(
            describe_interfaces(&params),
            describe_top_excess(params.surface_layer.top_excess)
                + "; heat across the top layer's base at the in-layer profile's value"
        );
    }

    #[test]
    fn the_spin_up_defaults_to_the_preset_for_the_ocean() {
        let none = parse(&[]);
        assert_eq!(none.spin_up(true), (OceanSpinUp::with_currents(), 12.0));
        assert_eq!(none.spin_up(false), (OceanSpinUp::still(), 9.0));
        // The presets themselves.
        let currents = OceanSpinUp::with_currents();
        assert_eq!(
            (currents.jumps, currents.first_year, currents.every),
            (2, 4, 3)
        );
        let still = OceanSpinUp::still();
        assert_eq!((still.jumps, still.first_year, still.every), (3, 2, 1));
    }

    #[test]
    fn a_spin_up_option_replaces_only_its_own_value() {
        let every = parse(&["--jump-every", "2"]);
        let (spin_up, years) = every.spin_up(true);
        assert_eq!(
            spin_up,
            OceanSpinUp {
                every: 2,
                ..OceanSpinUp::with_currents()
            }
        );
        assert_eq!(years, 12.0);
        let (spin_up, years) = every.spin_up(false);
        assert_eq!(
            spin_up,
            OceanSpinUp {
                every: 2,
                ..OceanSpinUp::still()
            }
        );
        assert_eq!(years, 9.0);
        let both = parse(&["--jump-layers", "both", "--years", "15"]);
        assert_eq!(
            both.spin_up(true),
            (
                OceanSpinUp {
                    layers: JumpLayers::Both,
                    ..OceanSpinUp::with_currents()
                },
                15.0
            )
        );
        let rest = parse(&[
            "--jump-years",
            "5",
            "--jump-limit",
            "1",
            "--jump-first-year",
            "3",
        ]);
        let (spin_up, _) = rest.spin_up(false);
        assert_eq!(
            (spin_up.extra_years, spin_up.limit, spin_up.first_year),
            (5.0, 1.0, 3)
        );
        assert_eq!((spin_up.jumps, spin_up.every), (3, 1));
        assert!(try_parse(&["--jump-every", "0"]).is_err());
        assert!(try_parse(&["--jump-first-year", "0"]).is_err());
    }

    #[test]
    fn no_ocean_jumps_is_true_time_for_the_years_given() {
        let true_time = parse(&["--ocean-jumps", "0"]);
        for currents in [true, false] {
            let (spin_up, years) = true_time.spin_up(currents);
            assert_eq!(spin_up.jumps, 0);
            assert_eq!(spin_up.last_jump_year(), None);
            assert_eq!(years, preset(currents).1);
            assert!(check_years(2.0, &spin_up).is_ok());
            assert_eq!(
                describe_spin_up(&spin_up),
                "ocean spin-up: none (true time)"
            );
        }
        let (_, years) = parse(&["--ocean-jumps", "0", "--years", "20"]).spin_up(true);
        assert_eq!(years, 20.0);
    }

    #[test]
    fn both_presets_leave_five_true_time_years() {
        for currents in [true, false] {
            let (spin_up, years) = preset(currents);
            assert!(check_years(years, &spin_up).is_ok());
            // Two are the least a run may have; the presets have five.
            assert!(check_years(years - 3.0, &spin_up).is_ok());
            assert!(check_years(years - 4.0, &spin_up).is_err());
        }
        // The currents' preset with a third jump, at year 10, needs 12: the
        // default length, which then leaves the default window reaching back.
        let args = parse(&["--ocean-jumps", "3"]);
        let (spin_up, years) = args.spin_up(true);
        assert!(check_years(years, &spin_up).is_ok());
        let error = check_years(years - 1.0, &spin_up).unwrap_err();
        assert!(error.contains("at least 12"), "{error}");
        let warning = window_warning(0.0, years, args.normal_years, &spin_up).unwrap();
        assert!(warning.contains("ends year 10"), "{warning}");
    }

    #[test]
    fn the_description_names_the_spin_up() {
        assert_eq!(
            describe_spin_up(&OceanSpinUp::with_currents()),
            "ocean spin-up: 2 deep-layer jumps of 20 years at the ends of years 4 and 7, at most 3 K"
        );
        assert_eq!(
            describe_spin_up(&OceanSpinUp::still()),
            "ocean spin-up: 3 two-layer jumps of 3 years at the ends of years 2, 3 and 4, at most 3 K"
        );
        let one = OceanSpinUp {
            jumps: 1,
            extra_years: 2.5,
            ..OceanSpinUp::with_currents()
        };
        assert_eq!(
            describe_spin_up(&one),
            "ocean spin-up: 1 deep-layer jump of 2.5 years at the end of year 4, at most 3 K"
        );
    }
}
