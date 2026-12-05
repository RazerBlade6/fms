//! `fms-climate`: headless runner for the climate simulator.
//!
//! Builds a world, runs it, and renders fields to equirectangular PNGs and GIFs
//! (default output directory: `output/`).
//!
//! ```sh
//! fms-climate fields                                   # list fields
//! fms-climate dump --all                               # PNG of every cell field at t = 0
//! fms-climate dump -f planet.toa_insolation --hours 12 # one field after half a day
//! fms-climate animate                                  # a year of daily-mean insolation
//! fms-climate animate -f planet.toa_insolation --days 1 --frames 48
//! fms-climate patterns                                 # analytic test fields (edges, vertices, vectors)
//! fms-climate probe --lat 0 --lon 0 -f planet.toa_insolation --days 2  # time series at a point
//! fms-climate williamson --case 5                     # shallow-water flow over a mountain
//! fms-climate baroclinic                              # two-layer core: storms on a sheared jet
//! fms-climate held-suarez --climate-frequency 32      # dynamical-core benchmark, 1200 days
//! fms-climate run --climate-frequency 16 --co2 840      # radiative climate, final-year means
//! fms-climate params > tuned.txt                       # every physics parameter, for --params
//! fms-climate world --radius 3390 > small.world        # a world's settings, for --world
//! fms-climate basins --heightmap earth.tif             # sea mask and ocean basins
//! fms-climate drainage --world worlds/earth.world      # drainage network and basins
//! fms-climate radiation-check --columns data/reference/columns.csv  # radiation on observed columns
//! fms-climate observed --climate-frequency 16          # the downscaling operator on ERA5's Earth
//! ```

mod arrows;
mod baroclinic;
mod basins;
mod bottom_budget;
mod chart;
mod circulation;
mod climate;
mod climate_outputs;
// Called by the run's end once it holds its normals (M3 steps 1.3 and 3.2).
mod climate_products;
mod colormap;
mod drainage;
mod font;
mod held_suarez;
mod imprint;
mod inversions;
mod lakes;
mod layered_run;
mod observed;
mod ocean_transport;
mod overrides;
mod patterns;
mod pool;
mod prescribed_sea;
mod radiation_check;
mod render;
mod restart;
mod rivers;
mod run_log;
mod timing;
mod view;
mod williamson;

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use clap::{Args, Parser, Subcommand};
use fms_fields::{ColorScale, FieldKey};
use fms_planet::Hemisphere;
use fms_sim::world_file;
use fms_sim::{GridOptions, NorthPole, Probe, World, WorldSettings};
use glam::DVec3;

use crate::arrows::ArrowLayout;
use crate::colormap::Colormap;
use crate::render::{
    CellRaster, Legend, Overlay, format_value, image_height, render, write_gif, write_png,
};
use crate::view::{View, is_vector, title, view};

#[derive(Parser)]
#[command(
    name = "fms-climate",
    version,
    about = "fms-climate: headless climate simulator"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// List every field with its location, units and description.
    Fields(WorldArgs),
    /// Run the world for a while, then write a PNG of each requested field.
    Dump(DumpArgs),
    /// Run the world and write a GIF of one field over time.
    Animate(AnimateArgs),
    /// Write analytic test fields (edge, vertex and vector fields) to
    /// `output/patterns/`, to check rendering before real dynamics exist.
    Patterns(PatternArgs),
    /// Record fields at one location over time: a CSV plus a line chart.
    Probe(ProbeArgs),
    /// Run a Williamson shallow-water test case (2, 5 or 6) on the climate
    /// grid; write a GIF and final-state PNGs to `output/williamsonN/`.
    Williamson(williamson::WilliamsonArgs),
    /// Run the two-layer dry core on a sheared jet seeded with small waves
    /// and render the growing baroclinic storms to `output/baroclinic/`.
    Baroclinic(baroclinic::BaroclinicArgs),
    /// Run the Held–Suarez dynamical-core benchmark: spin up from rest under
    /// idealized heating and friction, then average the zonal-mean climate;
    /// write profiles, a summary, maps and a GIF to `output/held_suarez/`.
    HeldSuarez(held_suarez::HeldSuarezArgs),
    /// Run the climate model on the world's planet: the layered atmosphere
    /// driven by radiation and moisture over ocean, sea ice and land; average
    /// the final year and write zonal means, a summary with the energy and
    /// water budgets, four annual-mean maps and, from the monthly normals,
    /// the climate on the terrain grid (four maps and tables of its
    /// Köppen–Geiger classes and biomes) and its rivers, lakes and basins
    /// (two maps and their tables) to `output/climate/` (with
    /// `--all-images`, every map, the charts and a GIF).
    Run(Box<climate::ClimateArgs>),
    /// Print every physics parameter that `run --set NAME=VALUE` and
    /// `--params FILE` can change, one `name = value` per line, with the value
    /// a run with these options would use (the defaults without any): the
    /// output is itself a valid `--params` file.
    Params(Box<climate::ClimateArgs>),
    /// Write the world's sea mask, land fraction and ocean basins (the
    /// gyres' domains) as maps, with tables of the bodies below sea level
    /// and of the basins, without running anything.
    Basins(basins::BasinsArgs),
    /// Route the world's terrain to its sea and write the drainage network
    /// without running anything: each land cell's next cell, the land area
    /// draining through it and its mouth, the basins and the hollows (every
    /// hollow taken as full and overflowing), as a summary, tables and two
    /// maps, to `<out-dir>/drainage/`.
    Drainage(drainage::DrainageArgs),
    /// Print the world that a command with these options would use, as a
    /// world file (`--world FILE` reads it): the terrain and its north pole,
    /// its sea level or ocean fraction, and every planet setting, validated,
    /// with units and ranges. Builds no grid and reads no heightmap; a
    /// heightmap's path is printed absolute.
    World(WorldOptions),
    /// Feed the model's clear-sky radiation observed columns
    /// (`scripts/build_columns.py`) and compare its outgoing longwave with
    /// CERES's and its downward longwave at the surface with NCEP's: global,
    /// by 10° band, by spectral interval and source, and the changes for
    /// doubled CO₂ and 1 K of warming. Takes `--set` and `--params` as `run`.
    RadiationCheck(radiation_check::RadiationCheckArgs),
    /// Judge the downscaling operator on observed Earth: ERA5's climate on
    /// the terrain grid (`scripts/build_observed_climate.py`) is averaged
    /// onto the climate grid and brought back, temperature with a
    /// lapse-rate correction and precipitation by each spread; write the
    /// errors as a summary, CSV files and maps to `<out-dir>/observed/`.
    Observed(observed::ObservedArgs),
}

#[derive(Args, Clone)]
struct WorldArgs {
    /// Terrain grid frequency (10·f² + 2 cells; 160 ≈ 256k cells, 400 ≈ 1.6M).
    #[arg(long, default_value_t = 160)]
    terrain_frequency: u32,
    /// Climate grid frequency (32 ≈ 10k cells, the grid the defaults were
    /// tuned and judged on; 16 ≈ 2.5k, 45 ≈ 20k).
    #[arg(long, default_value_t = 32)]
    climate_frequency: u32,
    /// Base steps per solar day.
    #[arg(long, default_value_t = 48)]
    steps_per_day: u32,
    #[command(flatten)]
    options: WorldOptions,
}

impl WorldArgs {
    fn grid(&self) -> GridOptions {
        GridOptions {
            terrain_frequency: self.terrain_frequency,
            climate_frequency: self.climate_frequency,
            steps_per_day: self.steps_per_day,
        }
    }
}

/// The world: a world file, then options that replace its settings. Each
/// option but `--world` is a key of the world file (`fms_sim::world_file`).
#[derive(Args, Clone)]
struct WorldOptions {
    /// World file: the terrain and the planet, one `name = value` per line
    /// with the names and units of the options below (`fms-climate world`
    /// prints one). A key left out keeps Earth's value; an option given with
    /// --world replaces its key.
    #[arg(long, value_name = "FILE")]
    world: Option<PathBuf>,
    /// Global heightmap to use as the terrain: a GeoTIFF such as ETOPO 2022
    /// (`scripts/fetch-etopo.sh`), or a greyscale PNG with --heightmap-range.
    /// Without one the world is a blank ocean. Replaces a world file's
    /// terrain.
    #[arg(long)]
    heightmap: Option<PathBuf>,
    /// Elevations (m) of black and white in a PNG heightmap, `MIN,MAX`.
    #[arg(long, value_parser = parse_range, allow_hyphen_values = true)]
    heightmap_range: Option<(f64, f64)>,
    /// The relief under the land ice: a raster of the heightmap's kind (a
    /// GeoTIFF, or a greyscale PNG read with --heightmap-range), in its
    /// units and frame. Land whose surface stands more than 1 m above it is
    /// ice, and a climate cell whose land is at least half ice starts as an
    /// ice sheet, in place of the start's temperature rule; the surface
    /// stays the heightmap's. Needs a heightmap terrain; only `run` reads
    /// it, and only on a cold start. Replaces a world file's bedrock; a
    /// --heightmap or --continent drops the file's.
    #[arg(long, value_name = "FILE")]
    bedrock: Option<PathBuf>,
    /// Use an idealized continent with a mountain ridge as the terrain.
    /// Replaces a world file's terrain.
    #[arg(long, conflicts_with = "heightmap")]
    continent: bool,
    /// Turn the terrain (a heightmap or the continent) so that its point at
    /// LAT north, LON east (degrees, in its own coordinates; LAT within
    /// -90..90) is the world's north pole, rotating it along that point's
    /// meridian; its own north pole goes to LAT, LON + 180. Default 90,0: no
    /// turn. Unused on a blank ocean. Replaces a world file's north pole.
    #[arg(long, value_name = "LAT,LON", value_parser = parse_north_pole, allow_hyphen_values = true)]
    north_pole: Option<NorthPole>,
    /// Sea level (m, in the terrain's heights, any finite number), subtracted
    /// from them: 100 floods the land up to 100 m, -100 drains the sea's top
    /// 100 m. Default 0. Replaces a world file's sea level or ocean fraction.
    #[arg(long, value_name = "M", allow_hyphen_values = true)]
    sea_level: Option<f64>,
    /// Place the sea level so that the sea covers this share of the sphere
    /// (0–1), as near as the terrain grid allows; land below the level away
    /// from the sea stays land. Replaces a world file's sea level or ocean
    /// fraction.
    #[arg(long, value_name = "F", conflicts_with = "sea_level")]
    ocean_fraction: Option<f64>,
    /// Planet radius (km, 1,000–20,000). Default: Earth's 6,371.
    #[arg(long, value_name = "KM")]
    radius: Option<f64>,
    /// Surface gravity (m/s², 1–30). Default: Earth's 9.81.
    #[arg(long)]
    gravity: Option<f64>,
    /// Solar day: noon to noon (hours, 4–240). Default: Earth's 24.
    #[arg(long)]
    solar_day: Option<f64>,
    /// Year (solar days, 20–5,000). Default: Earth's 365.2422.
    #[arg(long)]
    year_days: Option<f64>,
    /// Axial tilt (degrees, 0–60). Default: Earth's 23.44.
    #[arg(long)]
    obliquity: Option<f64>,
    /// Orbital eccentricity (0–0.3). Default: Earth's 0.0167.
    #[arg(long)]
    eccentricity: Option<f64>,
    /// Solar longitude of perihelion (degrees from the northern vernal
    /// equinox, wrapped into 0–360; 90 is the northern summer solstice).
    /// Default: Earth's 282.9.
    #[arg(long, value_name = "DEG", allow_hyphen_values = true)]
    perihelion: Option<f64>,
    /// Stellar luminosity (L☉, 0.05–20). Default: the Sun's 1.
    #[arg(long)]
    luminosity: Option<f64>,
    /// Orbital semi-major axis (AU, 0.05–50). Default: Earth's 1.
    #[arg(long, value_name = "AU")]
    semi_major_axis: Option<f64>,
    /// Surface pressure (bar, 0.1–10). Default: Earth's 1.01325.
    #[arg(long)]
    surface_pressure: Option<f64>,
    /// Atmospheric CO₂ (ppm, 0–100,000). Default: Earth's 420.
    #[arg(long)]
    co2: Option<f64>,
}

impl WorldOptions {
    /// The planet options, by world-file key, in the order of
    /// `world_file::PLANET_KEYS`.
    fn planet_options(&self) -> [(&'static str, Option<f64>); world_file::PLANET_KEYS.len()] {
        [
            ("radius", self.radius),
            ("gravity", self.gravity),
            ("solar-day", self.solar_day),
            ("year-days", self.year_days),
            ("obliquity", self.obliquity),
            ("eccentricity", self.eccentricity),
            ("perihelion", self.perihelion),
            ("luminosity", self.luminosity),
            ("semi-major-axis", self.semi_major_axis),
            ("surface-pressure", self.surface_pressure),
            ("co2", self.co2),
        ]
    }

    /// The world these options give: Earth's defaults, then the world
    /// file, then each option given. A sea level that is not a finite
    /// number is an error, and so is a bedrock without a heightmap terrain.
    fn settings(&self) -> Result<WorldSettings, String> {
        let mut settings = match &self.world {
            Some(path) => world_file::read(path).map_err(|e| format!("--world: {e}"))?,
            None => WorldSettings::default(),
        };
        for (name, value) in self.planet_options() {
            if let Some(value) = value {
                world_file::planet_key(name)
                    .expect("every planet option is a key")
                    .set(&mut settings.planet, value);
            }
        }
        settings.override_terrain(self.heightmap.clone(), self.heightmap_range, self.continent);
        settings
            .override_bedrock(self.bedrock.clone())
            .map_err(|e| format!("--{e}"))?;
        if let Some(pole) = self.north_pole {
            settings.north_pole = pole;
        }
        settings
            .override_sea(self.sea_level, self.ocean_fraction)
            .map_err(|e| format!("--{e}"))?;
        Ok(settings)
    }
}

#[derive(Args)]
struct DumpArgs {
    #[command(flatten)]
    world: WorldArgs,
    /// Field to render (repeatable).
    #[arg(short, long = "field")]
    fields: Vec<String>,
    /// Render every field.
    #[arg(long)]
    all: bool,
    /// Simulated days to run before rendering.
    #[arg(long, default_value_t = 0.0)]
    days: f64,
    /// Extra simulated hours to run before rendering.
    #[arg(long, default_value_t = 0.0)]
    hours: f64,
    #[command(flatten)]
    image: ImageArgs,
}

#[derive(Args)]
struct AnimateArgs {
    #[command(flatten)]
    world: WorldArgs,
    /// Field to animate.
    #[arg(short, long, default_value = "planet.daily_insolation")]
    field: String,
    /// Simulated days the animation spans (default: one planet year).
    #[arg(long)]
    days: Option<f64>,
    /// Number of frames.
    #[arg(long, default_value_t = 73)]
    frames: u32,
    /// Frames per second.
    #[arg(long, default_value_t = 12)]
    fps: u16,
    #[command(flatten)]
    image: ImageArgs,
}

#[derive(Args)]
struct ProbeArgs {
    #[command(flatten)]
    world: WorldArgs,
    /// Latitude in degrees (-90 to 90; south is negative).
    #[arg(long, allow_hyphen_values = true)]
    lat: f64,
    /// Longitude in degrees (west is negative).
    #[arg(long, allow_hyphen_values = true)]
    lon: f64,
    /// Field to record (repeatable). Vector fields give east and north columns.
    #[arg(short, long = "field", required = true)]
    fields: Vec<String>,
    /// Simulated days to record.
    #[arg(long, default_value_t = 1.0)]
    days: f64,
    /// Extra simulated hours to record.
    #[arg(long, default_value_t = 0.0)]
    hours: f64,
    /// Record every N base steps, starting with the first.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u64).range(1..))]
    every: u64,
    /// Chart width in pixels.
    #[arg(long, default_value_t = 1024)]
    width: usize,
    /// Output directory.
    #[arg(long, default_value = "output")]
    out_dir: PathBuf,
}

#[derive(Args)]
struct PatternArgs {
    #[command(flatten)]
    world: WorldArgs,
    #[command(flatten)]
    image: ImageArgs,
}

#[derive(Args)]
struct ImageArgs {
    /// Image width in pixels (height is half).
    #[arg(long, default_value_t = 1024)]
    width: usize,
    /// Fixed colour range `MIN,MAX` (default: the data range).
    #[arg(long, value_parser = parse_range, allow_hyphen_values = true)]
    range: Option<(f64, f64)>,
    /// Output directory.
    #[arg(long, default_value = "output")]
    out_dir: PathBuf,
    /// Blend between cell centres instead of drawing each cell flat. Prettier,
    /// but hides the true resolution. Ignored for categorical fields.
    #[arg(long)]
    smooth: bool,
    /// Overlay arrows from this vector field (an edge normal-component field,
    /// e.g. a wind). Vector fields show their own arrows by default.
    #[arg(long)]
    vectors: Option<String>,
    /// Draw no arrows, even for vector fields.
    #[arg(long, conflicts_with = "vectors")]
    no_arrows: bool,
    /// Approximate spacing between arrows (pixels).
    #[arg(long, default_value_t = 28)]
    arrow_spacing: usize,
}

fn parse_range(s: &str) -> Result<(f64, f64), String> {
    world_file::parse_range(s)
}

fn parse_north_pole(s: &str) -> Result<NorthPole, String> {
    s.parse()
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let result = match cli.command {
        Command::Fields(args) => build_world(&args).and_then(|w| list_fields(&w)),
        Command::Dump(args) => dump(args),
        Command::Animate(args) => animate(args),
        Command::Patterns(args) => render_patterns(args),
        Command::Probe(args) => probe(args),
        Command::Williamson(args) => williamson::run(args),
        Command::Baroclinic(args) => baroclinic::run(args),
        Command::HeldSuarez(args) => held_suarez::run(args),
        Command::Run(args) => climate::run(*args),
        Command::Params(args) => climate::print_params(*args),
        Command::Basins(args) => basins::run(args),
        Command::Drainage(args) => drainage::run(args),
        Command::RadiationCheck(args) => radiation_check::run(args),
        Command::Observed(args) => observed::run(args),
        Command::World(options) => print_world(&options),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}

fn build_world(args: &WorldArgs) -> Result<World, String> {
    build_world_with(args, &args.options.settings()?)
}

/// The world of `settings` on the grids of `args`, with what building it
/// did on stderr.
fn build_world_with(args: &WorldArgs, settings: &WorldSettings) -> Result<World, String> {
    let t = Instant::now();
    let mut world = settings.new_world(args.grid());
    eprintln!(
        "world: {} terrain cells, {} climate cells, dt = {} s (built in {:.1?}: terrain grid {:.1}s, \
         climate grid {:.1}s, mapping {:.2}s)",
        world.terrain.mesh.n_cells(),
        world.climate.mesh.n_cells(),
        world.scheduler.calendar().dt(),
        t.elapsed(),
        world.timings.terrain_grid,
        world.timings.climate_grid,
        world.timings.two_level,
    );
    for a in &world.adjustments {
        eprintln!("planet: {}", world_file::describe_adjustment(a));
    }
    let import = settings
        .apply_terrain(&mut world)
        .map_err(|e| e.to_string())?;
    if let (Some(import), fms_sim::Terrain::Heightmap { path, .. }) = (import, &settings.terrain) {
        eprintln!(
            "heightmap: {} read at {}×{} in {:.1}s, resampled in {:.2}s",
            path.display(),
            import.size.0,
            import.size.1,
            import.read_seconds,
            import.resample_seconds,
        );
    }
    if let Some(line) = turn_line(settings) {
        eprintln!("{line}");
    }
    eprintln!("sea: {}", world.sea());
    Ok(world)
}

/// What a turned world reports, or `None` when its terrain is not turned:
/// `terrain: turned, its 0N 0E at the north pole and its north pole at
/// 0N 180E`.
fn turn_line(settings: &WorldSettings) -> Option<String> {
    settings.turn()?;
    let pole = settings.north_pole;
    Some(format!(
        "terrain: turned, its {} at the north pole and its north pole at {}",
        coord_label(pole.lat(), pole.lon(), " "),
        coord_label(pole.lat(), pole.lon() + 180.0, " ")
    ))
}

/// `fms-climate world`: the world these options give, as a world file on
/// stdout, with the planet's adjustments on stderr.
fn print_world(options: &WorldOptions) -> Result<(), String> {
    let (text, adjustments) = options
        .settings()?
        .resolved_text()
        .map_err(|e| format!("cannot make the heightmap's path absolute: {e}"))?;
    for a in &adjustments {
        eprintln!("planet: {}", world_file::describe_adjustment(a));
    }
    print!("{text}");
    Ok(())
}

fn list_fields(world: &World) -> Result<(), String> {
    for key in world.fields.keys() {
        let meta = world.fields.meta(key);
        let s = &meta.spec;
        println!(
            "{:<30} {:?} {:<6} {:<8} {:>9} values  {}",
            s.name,
            s.location.grid,
            format!("{:?}", s.location.element),
            format!("[{}]", s.units),
            meta.len,
            s.description
        );
    }
    Ok(())
}

fn ensure_dir(dir: &Path) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))
}

fn steps_for(world: &World, days: f64) -> u64 {
    (days * f64::from(world.scheduler.calendar().steps_per_day()))
        .round()
        .max(0.0) as u64
}

/// A human-readable date stamp for legends: the time of the last completed
/// step, which is when the fields were last computed.
fn date_label(world: &World) -> String {
    date_at(world, world.scheduler.current_step().saturating_sub(1))
}

/// Date stamp of the start of `step`.
fn date_at(world: &World, step: u64) -> String {
    let calendar = *world.scheduler.calendar();
    let date = calendar.date(step);
    let hour = date.day_fraction(&calendar) * 24.0;
    let season = world
        .planet
        .season(step as f64 * calendar.dt(), Hemisphere::North);
    format!(
        "YEAR {} DAY {} {:02}:{:02} N {:?}",
        date.year,
        date.day_of_year + 1,
        hour.floor() as u32,
        ((hour.fract()) * 60.0).round() as u32 % 60,
        season,
    )
}

/// Print where simulation time went: throughput and a per-system breakdown.
fn print_profile(world: &World, wall: std::time::Duration) {
    let steps = world.scheduler.current_step();
    let calendar = world.scheduler.calendar();
    let days = steps as f64 / f64::from(calendar.steps_per_day());
    let secs = wall.as_secs_f64().max(1e-9);
    eprintln!(
        "simulated {days:.2} days ({steps} steps) in {wall:.2?}: {:.0} steps/s, {:.2} days/s",
        steps as f64 / secs,
        days / secs
    );
    let profile = world.scheduler.profile();
    let busy: f64 = profile.iter().map(|p| p.total.as_secs_f64()).sum();
    eprintln!(
        "  {:<28} {:>8} {:>11} {:>11} {:>6}",
        "system", "runs", "total", "mean", "share"
    );
    for p in profile {
        let total = p.total.as_secs_f64();
        let mean = if p.runs > 0 {
            total / p.runs as f64
        } else {
            0.0
        };
        eprintln!(
            "  {:<28} {:>8} {:>9.2}ms {:>9.1}µs {:>5.1}%",
            p.name,
            p.runs,
            total * 1e3,
            mean * 1e6,
            if busy > 0.0 {
                100.0 * total / busy
            } else {
                0.0
            }
        );
    }
    eprintln!(
        "  {:<28} {:>8} {:>9.2}ms  (systems in one stage run in parallel, so this can exceed wall time)",
        "all systems",
        "",
        busy * 1e3
    );
}

fn resolve(world: &World, name: &str) -> Result<FieldKey, String> {
    world.fields.key(name).map_err(|e| e.to_string())
}

/// The field whose arrows to overlay on `key`, if any.
fn overlay_for(
    world: &World,
    key: FieldKey,
    image: &ImageArgs,
) -> Result<Option<FieldKey>, String> {
    if image.no_arrows {
        return Ok(None);
    }
    match &image.vectors {
        Some(name) => {
            let k = resolve(world, name)?;
            if is_vector(world, k) {
                Ok(Some(k))
            } else {
                Err(format!(
                    "`{name}` is not a vector (edge normal-component) field"
                ))
            }
        }
        None => Ok(is_vector(world, key).then_some(key)),
    }
}

fn data_range(values: &[f64]) -> (f64, f64) {
    let (min, max) = values
        .iter()
        .filter(|v| v.is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
            (lo.min(v), hi.max(v))
        });
    if !min.is_finite() {
        (0.0, 1.0)
    } else if max > min {
        (min, max)
    } else {
        (min - 0.5, max + 0.5)
    }
}

/// One moment of a field, resampled for drawing.
struct Frame {
    view: View,
    arrows: Option<Vec<DVec3>>,
    stamp: String,
}

fn capture(world: &World, key: FieldKey, overlay: Option<FieldKey>) -> Frame {
    let arrows = overlay.map(|k| view(world, k).vectors.expect("overlay is a vector field"));
    Frame {
        view: view(world, key),
        arrows,
        stamp: date_label(world),
    }
}

/// Render frames of one field with a shared colour range and arrow scale.
/// Returns the images, the colour map and the image size.
fn paint(
    world: &World,
    key: FieldKey,
    overlay: Option<FieldKey>,
    frames: &[Frame],
    image: &ImageArgs,
) -> (Vec<Vec<u8>>, Colormap, (usize, usize)) {
    let spec = &world.fields.meta(key).spec;
    let (min, max) = image.range.unwrap_or_else(|| {
        let all: Vec<f64> = frames
            .iter()
            .flat_map(|f| f.view.values.iter().copied())
            .collect();
        data_range(&all)
    });
    let colormap = Colormap::new(spec.color_scale, min, max);
    let smooth = image.smooth && spec.color_scale != ColorScale::Categorical;
    let raster = CellRaster::new(world.grid(spec.location.grid), image.width, smooth);
    let layout = overlay.map(|k| {
        let grid = world.grid(world.fields.meta(k).spec.location.grid);
        ArrowLayout::new(grid, image.width, image.arrow_spacing)
    });
    let max_speed = frames
        .iter()
        .flat_map(|f| f.arrows.iter().flatten())
        .map(|v| v.length())
        .fold(0.0, f64::max);
    let mut heading = title(world, key);
    if let Some(k) = overlay.filter(|&k| k != key) {
        heading.push_str(&format!(" + {}", world.fields.meta(k).spec.name));
    }
    if max_speed > 0.0 {
        heading.push_str(&format!(" ARROW MAX {}", format_value(max_speed)));
    }
    let images = frames
        .iter()
        .map(|f| {
            let overlay = match (&layout, &f.arrows) {
                (Some(layout), Some(vectors)) => Some(Overlay {
                    layout,
                    vectors,
                    max_speed,
                }),
                _ => None,
            };
            let legend = Legend {
                title: &heading,
                subtitle: &f.stamp,
            };
            render(
                &raster,
                &f.view.values,
                &colormap,
                &legend,
                overlay.as_ref(),
            )
        })
        .collect();
    (images, colormap, (raster.width, image_height(&raster)))
}

fn write_one(
    world: &World,
    key: FieldKey,
    overlay: Option<FieldKey>,
    image: &ImageArgs,
) -> Result<(), String> {
    let frame = capture(world, key, overlay);
    let (images, colormap, (w, h)) =
        paint(world, key, overlay, std::slice::from_ref(&frame), image);
    let name = world.fields.meta(key).spec.name;
    let path = image.out_dir.join(format!("{name}.png"));
    write_png(&path, w, h, &images[0], colormap.palette())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let (min, max) = colormap.range();
    println!(
        "{name} [{} .. {}] -> {}",
        format_value(min),
        format_value(max),
        path.display()
    );
    Ok(())
}

fn dump(args: DumpArgs) -> Result<(), String> {
    let mut world = build_world(&args.world)?;
    let keys: Vec<FieldKey> = if args.all {
        world.fields.keys().collect()
    } else if args.fields.is_empty() {
        return Err("give at least one --field NAME, or --all (see `fms-climate fields`)".into());
    } else {
        args.fields
            .iter()
            .map(|n| resolve(&world, n))
            .collect::<Result<_, _>>()?
    };
    let overlays = keys
        .iter()
        .map(|&k| overlay_for(&world, k, &args.image))
        .collect::<Result<Vec<_>, _>>()?;

    // Always run at least one step so every system has produced its output.
    let steps = steps_for(&world, args.days + args.hours / 24.0);
    let t = Instant::now();
    world.run_steps(steps.max(1));
    print_profile(&world, t.elapsed());
    ensure_dir(&args.image.out_dir)?;
    for (key, overlay) in keys.into_iter().zip(overlays) {
        write_one(&world, key, overlay, &args.image)?;
    }
    Ok(())
}

fn animate(args: AnimateArgs) -> Result<(), String> {
    let mut world = build_world(&args.world)?;
    let key = resolve(&world, &args.field)?;
    let overlay = overlay_for(&world, key, &args.image)?;
    let days = args.days.unwrap_or(world.planet.params().year_days);
    let frame_count = args.frames.max(1);
    let total_steps = steps_for(&world, days);
    let frame_step = |k: u32| total_steps * u64::from(k) / u64::from(frame_count);

    // Simulate first, then pick one colour range and arrow scale for all frames.
    let t = Instant::now();
    let mut frames = Vec::with_capacity(frame_count as usize);
    world.run_steps(1);
    for k in 0..frame_count {
        let target = frame_step(k).max(1);
        let now = world.scheduler.current_step();
        world.run_steps(target.saturating_sub(now));
        frames.push(capture(&world, key, overlay));
    }
    print_profile(&world, t.elapsed());

    let (images, colormap, (w, h)) = paint(&world, key, overlay, &frames, &args.image);
    ensure_dir(&args.image.out_dir)?;
    let name = world.fields.meta(key).spec.name;
    let path = args.image.out_dir.join(format!("{name}.gif"));
    write_gif(&path, w, h, &images, colormap.palette(), args.fps)
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let (min, max) = colormap.range();
    println!(
        "{name} [{} .. {}], {frame_count} frames -> {}",
        format_value(min),
        format_value(max),
        path.display()
    );
    Ok(())
}

fn render_patterns(mut args: PatternArgs) -> Result<(), String> {
    let mut world = build_world(&args.world)?;
    let fields = patterns::register(&mut world)?;
    world.run_steps(1);
    args.image.out_dir = args.image.out_dir.join("patterns");
    ensure_dir(&args.image.out_dir)?;
    for (key, default_overlay) in fields {
        let overlay = if args.image.no_arrows {
            None
        } else if args.image.vectors.is_some() {
            overlay_for(&world, key, &args.image)?
        } else {
            default_overlay
        };
        write_one(&world, key, overlay, &args.image)?;
    }
    Ok(())
}

/// Longitude wrapped to (-180, 180].
fn wrap_lon(lon: f64) -> f64 {
    let l = (lon + 180.0).rem_euclid(360.0) - 180.0;
    if l == -180.0 { 180.0 } else { l }
}

/// `33.9S 18.4E`-style label, joined with `sep`.
fn coord_label(lat: f64, lon: f64, sep: &str) -> String {
    let part = |v: f64, pos: char, neg: char| {
        let s = format!("{:.2}", v.abs());
        let s = s.trim_end_matches('0').trim_end_matches('.');
        let hemisphere = if v < 0.0 && s != "0" { neg } else { pos };
        format!("{s}{hemisphere}")
    };
    format!(
        "{}{sep}{}",
        part(lat, 'N', 'S'),
        part(wrap_lon(lon), 'E', 'W')
    )
}

/// Run the world, recording the probe's columns at the steps given by
/// `--every`, then write `probe_<location>.csv` and `.png`.
fn probe(args: ProbeArgs) -> Result<(), String> {
    let mut world = build_world(&args.world)?;
    let keys = args
        .fields
        .iter()
        .map(|n| resolve(&world, n))
        .collect::<Result<Vec<_>, _>>()?;
    let probe = Probe::new(&world, args.lat, args.lon, &keys).map_err(|e| e.to_string())?;
    let n_cols = probe.columns().len();

    // A sample after step `s` holds the fields computed for time `s·dt`.
    let total = steps_for(&world, args.days + args.hours / 24.0).max(1);
    let mut steps = Vec::new();
    let mut values = Vec::new(); // row-major: one row of `n_cols` per sample
    let t = Instant::now();
    for step in 0..total {
        world.step();
        if step % args.every == 0 {
            steps.push(step);
            probe.sample_into(&world, &mut values);
        }
    }
    print_profile(&world, t.elapsed());

    ensure_dir(&args.out_dir)?;
    let tag = coord_label(args.lat, args.lon, "_");
    let csv_path = args.out_dir.join(format!("probe_{tag}.csv"));
    write_probe_csv(&csv_path, &world, &probe, &steps, &values)
        .map_err(|e| format!("cannot write {}: {e}", csv_path.display()))?;

    let calendar = *world.scheduler.calendar();
    let hours = (total as f64) / f64::from(calendar.steps_per_day()) <= 3.0;
    let per_day = if hours { 24.0 } else { 1.0 };
    let times: Vec<f64> = steps
        .iter()
        .map(|&s| s as f64 * calendar.dt() / calendar.day_seconds() * per_day)
        .collect();
    let columns: Vec<Vec<f64>> = (0..n_cols)
        .map(|j| values.iter().skip(j).step_by(n_cols).copied().collect())
        .collect();
    let series: Vec<chart::Series<'_>> = probe
        .columns()
        .iter()
        .zip(&columns)
        .map(|(c, v)| chart::Series {
            title: format!(
                "{}{}  {:?} CELL {} AT {}",
                c.label,
                units_suffix(c.units),
                c.site.grid,
                c.site.cell,
                coord_label(c.site.lat_deg, c.site.lon_deg, " ")
            ),
            values: v,
        })
        .collect();
    let header = format!(
        "PROBE {}   {} TO {}",
        coord_label(args.lat, args.lon, " "),
        date_at(&world, steps[0]),
        date_at(&world, *steps.last().expect("at least one sample")),
    );
    let axis = chart::TimeAxis {
        times: &times,
        caption: if hours { "HOURS" } else { "DAYS" },
        hours,
    };
    let (pixels, height) = chart::render_chart(args.width, &header, &axis, &series);
    let png_path = args.out_dir.join(format!("probe_{tag}.png"));
    write_png(&png_path, args.width, height, &pixels, &chart::palette())
        .map_err(|e| format!("cannot write {}: {e}", png_path.display()))?;

    for (c, v) in probe.columns().iter().zip(&columns) {
        let finite: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
        let (min, max) = finite
            .iter()
            .fold((f64::NAN, f64::NAN), |(lo, hi), &x| (x.min(lo), x.max(hi)));
        let mean = finite.iter().sum::<f64>() / finite.len().max(1) as f64;
        println!(
            "{}{}: min {}, max {}, mean {}{}",
            c.label,
            units_suffix(c.units),
            format_value(min),
            format_value(max),
            format_value(mean),
            if finite.len() < v.len() {
                format!(" ({} non-finite)", v.len() - finite.len())
            } else {
                String::new()
            }
        );
    }
    println!(
        "{} samples -> {}, {}",
        steps.len(),
        csv_path.display(),
        png_path.display()
    );
    Ok(())
}

fn units_suffix(units: &str) -> String {
    if units.is_empty() {
        String::new()
    } else {
        format!(" ({units})")
    }
}

/// One row per sample: step, time, date, then one column per probe column.
/// Floats are written in Rust's shortest round-trip form, so values are exact.
fn write_probe_csv(
    path: &Path,
    world: &World,
    probe: &Probe,
    steps: &[u64],
    values: &[f64],
) -> std::io::Result<()> {
    use std::io::Write;
    let calendar = *world.scheduler.calendar();
    let mut out = std::io::BufWriter::new(std::fs::File::create(path)?);
    write!(out, "step,time_s,day,year,day_of_year,hour")?;
    for c in probe.columns() {
        if c.units.is_empty() {
            write!(out, ",{}", c.label)?;
        } else {
            write!(out, ",{} [{}]", c.label, c.units)?;
        }
    }
    writeln!(out)?;
    let n = probe.columns().len();
    for (&step, row) in steps.iter().zip(values.chunks(n)) {
        let time = step as f64 * calendar.dt();
        let date = calendar.date(step);
        write!(
            out,
            "{step},{time},{},{},{},{}",
            time / calendar.day_seconds(),
            date.year,
            date.day_of_year + 1,
            date.day_fraction(&calendar) * 24.0
        )?;
        for v in row {
            write!(out, ",{v}")?;
        }
        writeln!(out)?;
    }
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coordinate_labels() {
        assert_eq!(coord_label(33.9, 18.4, " "), "33.9N 18.4E");
        assert_eq!(coord_label(-33.925, -70.0, "_"), "33.92S_70W");
        assert_eq!(coord_label(0.0, 180.0, " "), "0N 180E");
        assert_eq!(coord_label(-0.001, 190.0, " "), "0N 170W");
        assert_eq!(coord_label(90.0, -180.0, " "), "90N 180E");
        assert_eq!(wrap_lon(540.0), 180.0);
        assert_eq!(wrap_lon(-190.0), 170.0);
    }

    #[test]
    fn ranges_parse() {
        assert_eq!(parse_range("-10,25.5"), Ok((-10.0, 25.5)));
        assert_eq!(parse_range(" 0 , 1 "), Ok((0.0, 1.0)));
        assert!(parse_range("5,5").is_err());
        assert!(parse_range("1").is_err());
        assert!(parse_range("a,b").is_err());
    }

    #[test]
    fn data_range_handles_edge_cases() {
        assert_eq!(data_range(&[1.0, f64::NAN, 3.0]), (1.0, 3.0));
        assert_eq!(data_range(&[2.0, 2.0]), (1.5, 2.5));
        assert_eq!(data_range(&[f64::NAN]), (0.0, 1.0));
    }

    #[test]
    fn the_routing_height_parses_on_run_and_drainage() {
        for command in ["run", "drainage"] {
            for height in ["low", "mean"] {
                assert!(
                    Cli::try_parse_from(["fms-climate", command, "--routing-height", height])
                        .is_ok(),
                    "{command} {height}"
                );
            }
            assert!(
                Cli::try_parse_from(["fms-climate", command, "--routing-height", "median"])
                    .is_err()
            );
        }
        for flow in ["0", "-1", "inf", "NaN", "many"] {
            assert!(
                Cli::try_parse_from(["fms-climate", "run", "--river-flow", flow]).is_err(),
                "{flow}"
            );
        }
        assert!(Cli::try_parse_from(["fms-climate", "run", "--river-flow", "2.5"]).is_ok());
        let Command::Run(args) = Cli::try_parse_from(["fms-climate", "run"]).unwrap().command
        else {
            panic!("not run");
        };
        assert_eq!(args.routing_height(), drainage::RoutingHeight::Low);
    }

    #[test]
    fn the_climate_temperature_parses_on_run_and_defaults_to_the_2m_air() {
        let parsed = |value: Option<&str>| {
            let mut argv = vec!["fms-climate", "run"];
            argv.extend(
                value
                    .map(|v| ["--climate-temperature", v])
                    .into_iter()
                    .flatten(),
            );
            Cli::try_parse_from(argv).map(|cli| match cli.command {
                Command::Run(args) => args.reads_2m_temperature(),
                _ => panic!("not run"),
            })
        };
        assert!(parsed(None).unwrap());
        assert!(!parsed(Some("surface-air")).unwrap());
        assert!(parsed(Some("2m")).unwrap());
        for other in ["2", "skin", "2M", ""] {
            assert!(parsed(Some(other)).is_err(), "{other}");
        }
    }

    #[test]
    fn cli_definition_is_valid() {
        use clap::CommandFactory;
        Cli::command().debug_assert();
    }

    #[test]
    fn the_world_options_are_the_world_files_keys() {
        use clap::CommandFactory;
        use std::collections::BTreeSet;
        let keys: BTreeSet<&str> = world_file::keys().collect();
        let cli = Cli::command();
        let longs = |name: &str| -> BTreeSet<String> {
            cli.find_subcommand(name)
                .unwrap()
                .get_arguments()
                .filter_map(|a| a.get_long().map(String::from))
                .collect()
        };
        let mut expected: BTreeSet<String> = keys.iter().map(|k| k.to_string()).collect();
        expected.insert("world".into());
        assert_eq!(longs("world"), expected);
        // Every command that builds a world takes them too.
        for command in [
            "fields",
            "dump",
            "run",
            "params",
            "basins",
            "drainage",
            "held-suarez",
        ] {
            assert!(longs(command).is_superset(&expected), "{command}");
        }
        let planet: Vec<&str> = WorldOptions::parse_from(["world"])
            .planet_options()
            .iter()
            .map(|(name, _)| *name)
            .collect();
        let table: Vec<&str> = world_file::PLANET_KEYS.iter().map(|k| k.name).collect();
        assert_eq!(planet, table);
    }

    /// Parses `args` as the world options of `fms-climate world`.
    #[derive(Parser)]
    struct WorldOnly {
        #[command(flatten)]
        options: WorldOptions,
    }

    impl WorldOptions {
        fn parse_from<'a>(args: impl IntoIterator<Item = &'a str>) -> Self {
            WorldOnly::try_parse_from(args).unwrap().options
        }
    }

    #[test]
    fn options_replace_the_world_files_settings() {
        let dir = std::env::temp_dir().join(format!("fms-cli-world-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let heightmap = dir.join("h.world");
        std::fs::write(
            &heightmap,
            "heightmap = maps/h.png\nheightmap-range = 0,1000\nradius = 3390\nco2 = 280\n",
        )
        .unwrap();
        let continent = dir.join("c.world");
        std::fs::write(&continent, "continent = true\nsolar-day = 30\n").unwrap();
        let settings = |args: &[&str]| {
            WorldOptions::parse_from(["world"].iter().copied().chain(args.iter().copied()))
                .settings()
                .unwrap()
        };
        let h = heightmap.to_str().unwrap();
        let c = continent.to_str().unwrap();

        let s = settings(&["--world", h]);
        assert_eq!(s.planet.radius, 3.39e6);
        assert_eq!(s.planet.co2_ppm, 280.0);
        assert_eq!(
            s.terrain,
            fms_sim::Terrain::Heightmap {
                path: dir.join("maps/h.png"),
                png_range: Some((0.0, 1000.0))
            }
        );
        // An option replaces its key and leaves the others.
        let s = settings(&["--world", h, "--co2", "560", "--solar-day", "12"]);
        assert_eq!(s.planet.co2_ppm, 560.0);
        assert_eq!(s.planet.radius, 3.39e6);
        assert_eq!(s.planet.solar_day, 12.0 * 3600.0);
        // A range alone applies to the file's heightmap.
        let s = settings(&["--world", h, "--heightmap-range", "-5,5"]);
        assert_eq!(
            s.terrain,
            fms_sim::Terrain::Heightmap {
                path: dir.join("maps/h.png"),
                png_range: Some((-5.0, 5.0))
            }
        );
        // --continent replaces the file's heightmap, --heightmap its
        // continent; a heightmap on the command line is relative to the
        // working directory.
        let s = settings(&["--world", h, "--continent"]);
        assert_eq!(s.terrain, fms_sim::Terrain::Continent);
        assert_eq!(s.planet.radius, 3.39e6);
        let s = settings(&["--world", c, "--heightmap", "rel/e.tif"]);
        assert_eq!(
            s.terrain,
            fms_sim::Terrain::Heightmap {
                path: PathBuf::from("rel/e.tif"),
                png_range: None
            }
        );
        assert_eq!(s.planet.solar_day, 30.0 * 3600.0);
        // Without a file, the options on Earth.
        let s = settings(&[
            "--radius",
            "3390",
            "--surface-pressure",
            "0.7",
            "--perihelion",
            "-30",
        ]);
        let mut expected = fms_planet::PlanetParams::earth();
        expected.radius = 3390.0 * 1.0e3;
        expected.surface_pressure = 0.7 * 1.0e5;
        expected.perihelion_longitude_deg = -30.0;
        assert_eq!(s.planet, expected);
        assert_eq!(s.terrain, fms_sim::Terrain::BlankOcean);
        // A bad file is an error that names it.
        let bad = dir.join("bad.world");
        std::fs::write(&bad, "radius = 3390\nsea = 1\n").unwrap();
        let e = WorldOptions::parse_from(["world", "--world", bad.to_str().unwrap()])
            .settings()
            .unwrap_err();
        assert!(
            e.starts_with("--world: ") && e.contains("bad.world:2: "),
            "{e}"
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_sea_options_replace_either_of_the_files_sea_keys() {
        use fms_sim::SeaLevel;
        let dir = std::env::temp_dir().join(format!("fms-cli-sea-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let placed = dir.join("placed.world");
        std::fs::write(
            &placed,
            "continent = true
ocean-fraction = 0.4
co2 = 280
",
        )
        .unwrap();
        let given = dir.join("given.world");
        std::fs::write(
            &given,
            "sea-level = 25
radius = 3390
",
        )
        .unwrap();
        let settings = |args: &[&str]| {
            WorldOptions::parse_from(["world"].iter().copied().chain(args.iter().copied()))
                .settings()
        };
        let (p, g) = (placed.to_str().unwrap(), given.to_str().unwrap());

        let s = settings(&["--world", p]).unwrap();
        assert_eq!(
            (s.sea_level, s.planet.ocean_fraction),
            (SeaLevel::Placed, 0.4)
        );
        let s = settings(&["--world", g]).unwrap();
        assert_eq!(s.sea_level, SeaLevel::Given(25.0));
        for file in [p, g] {
            let s = settings(&["--world", file, "--sea-level", "-120.5"]).unwrap();
            assert_eq!(s.sea_level, SeaLevel::Given(-120.5));
            assert_eq!(s.planet.ocean_fraction, 0.71);
            let s = settings(&["--world", file, "--ocean-fraction", "0.65"]).unwrap();
            assert_eq!(
                (s.sea_level, s.planet.ocean_fraction),
                (SeaLevel::Placed, 0.65)
            );
        }
        // The rest of the file stays.
        let s = settings(&["--world", p, "--sea-level", "0"]).unwrap();
        assert_eq!(s.terrain, fms_sim::Terrain::Continent);
        assert_eq!(s.planet.co2_ppm, 280.0);
        assert_eq!(
            s.planet,
            fms_planet::PlanetParams {
                co2_ppm: 280.0,
                ..fms_planet::PlanetParams::earth()
            }
        );
        // Without either, the default: a given level of 0.
        assert_eq!(settings(&[]).unwrap().sea_level, SeaLevel::Given(0.0));
        // A level that is not finite is an error; the two options conflict.
        for value in ["inf", "NaN", "-inf"] {
            let e = settings(&["--sea-level", value]).unwrap_err();
            assert!(e.starts_with("--sea-level ") && e.contains("finite"), "{e}");
        }
        assert!(
            WorldOnly::try_parse_from(["world", "--sea-level", "1", "--ocean-fraction", "0.5"])
                .is_err()
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_north_pole_option_replaces_the_files_and_a_replaced_terrain_keeps_it() {
        let dir = std::env::temp_dir().join(format!("fms-cli-pole-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("turned.world");
        std::fs::write(&file, "heightmap = h.png\nnorth-pole = 0,0\nco2 = 280\n").unwrap();
        let f = file.to_str().unwrap();
        let settings = |args: &[&str]| {
            WorldOptions::parse_from(["world"].iter().copied().chain(args.iter().copied()))
                .settings()
                .unwrap()
        };
        let pole = |lat, lon| NorthPole::new(lat, lon).unwrap();
        assert_eq!(settings(&["--world", f]).north_pole, pole(0.0, 0.0));
        // --north-pole replaces the file's, and leaves the rest.
        let s = settings(&["--world", f, "--north-pole", "-37.5,122"]);
        assert_eq!(s.north_pole, pole(-37.5, 122.0));
        assert_eq!(s.planet.co2_ppm, 280.0);
        assert!(matches!(s.terrain, fms_sim::Terrain::Heightmap { .. }));
        assert_eq!(
            settings(&["--world", f, "--north-pole", "90,0"]).north_pole,
            NorthPole::default()
        );
        // A terrain replaced on the command line keeps the file's turn.
        let s = settings(&["--world", f, "--continent"]);
        assert_eq!(s.terrain, fms_sim::Terrain::Continent);
        assert_eq!(s.north_pole, pole(0.0, 0.0));
        let s = settings(&["--world", f, "--heightmap", "other.tif"]);
        assert_eq!(s.north_pole, pole(0.0, 0.0));
        // Without either, no turn.
        assert_eq!(settings(&["--continent"]).north_pole, NorthPole::default());
        // Bad values are refused when the options are parsed.
        for bad in ["91,0", "nan,0", "10", "a,b", "0,inf"] {
            assert!(
                WorldOnly::try_parse_from(["world", "--north-pole", bad]).is_err(),
                "{bad}"
            );
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_bedrock_option_replaces_the_files_and_needs_a_heightmap() {
        let dir = std::env::temp_dir().join(format!("fms-cli-bedrock-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("ice.world");
        std::fs::write(
            &file,
            "heightmap = h.png\nheightmap-range = 0,1000\nbedrock = b.png\n",
        )
        .unwrap();
        let continent = dir.join("c.world");
        std::fs::write(&continent, "continent = true\n").unwrap();
        let settings = |args: &[&str]| {
            WorldOptions::parse_from(["world"].iter().copied().chain(args.iter().copied()))
                .settings()
        };
        let (f, c) = (file.to_str().unwrap(), continent.to_str().unwrap());
        let bedrock = |args: &[&str]| settings(args).unwrap().bedrock;

        // The file's, relative to its directory.
        assert_eq!(bedrock(&["--world", f]), Some(dir.join("b.png")));
        // --bedrock replaces it, relative to the working directory.
        assert_eq!(
            bedrock(&["--world", f, "--bedrock", "rel/u.tif"]),
            Some(PathBuf::from("rel/u.tif"))
        );
        // A range alone keeps it; --heightmap drops it, unless --bedrock is
        // given too.
        assert_eq!(
            bedrock(&["--world", f, "--heightmap-range", "-5,5"]),
            Some(dir.join("b.png"))
        );
        assert_eq!(bedrock(&["--world", f, "--heightmap", "e.tif"]), None);
        assert_eq!(
            bedrock(&["--world", f, "--heightmap", "e.tif", "--bedrock", "u.tif"]),
            Some(PathBuf::from("u.tif"))
        );
        assert_eq!(
            bedrock(&["--heightmap", "e.tif", "--bedrock", "u.tif"]),
            Some(PathBuf::from("u.tif"))
        );
        // --continent drops it.
        let s = settings(&["--world", f, "--continent"]).unwrap();
        assert_eq!((s.terrain, s.bedrock), (fms_sim::Terrain::Continent, None));
        // Without a heightmap, an error that names the option.
        for (args, terrain) in [
            (
                vec!["--world", f, "--continent", "--bedrock", "u.tif"],
                "continent",
            ),
            (vec!["--continent", "--bedrock", "u.tif"], "continent"),
            (vec!["--world", c, "--bedrock", "u.tif"], "continent"),
            (vec!["--bedrock", "u.tif"], "blank ocean"),
        ] {
            let e = settings(&args).unwrap_err();
            assert!(
                e.starts_with("--bedrock needs a heightmap terrain") && e.contains(terrain),
                "{args:?}: {e}"
            );
        }
        // A file's bedrock without a heightmap names the file and the key.
        let bad = dir.join("bad.world");
        std::fs::write(&bad, "continent = true\nbedrock = b.png\n").unwrap();
        let e = settings(&["--world", bad.to_str().unwrap()]).unwrap_err();
        assert!(
            e.starts_with("--world: ") && e.contains("bad.world:2: `bedrock`"),
            "{e}"
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_turned_world_says_where_its_pole_and_the_terrains_went() {
        let settings = |args: &[&str]| {
            WorldOptions::parse_from(["world"].iter().copied().chain(args.iter().copied()))
                .settings()
                .unwrap()
        };
        assert_eq!(
            turn_line(&settings(&["--continent", "--north-pole", "0,0"])).as_deref(),
            Some("terrain: turned, its 0N 0E at the north pole and its north pole at 0N 180E")
        );
        assert_eq!(
            turn_line(&settings(&[
                "--heightmap",
                "h.tif",
                "--north-pole",
                "37,-122"
            ]))
            .as_deref(),
            Some("terrain: turned, its 37N 122W at the north pole and its north pole at 37N 58E")
        );
        // No turn, and a blank ocean (which a turn does not change), say
        // nothing.
        assert_eq!(turn_line(&settings(&["--continent"])), None);
        assert_eq!(
            turn_line(&settings(&["--continent", "--north-pole", "90,45"])),
            None
        );
        assert_eq!(turn_line(&settings(&["--north-pole", "0,0"])), None);
    }
}
