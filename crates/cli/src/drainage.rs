//! `fms-climate drainage`: a world's drainage network from its terrain and
//! sea mask alone ([`fms_sim::drainage`]), as a summary, tables and maps,
//! without running anything. Every hollow is taken as full and overflowing.
//!
//! Written to `<out-dir>/drainage/`:
//!
//! The routing height is each terrain cell's lowest point (`--routing-height
//! low`, the default, [`World::terrain_lows`]) or its mean height (`mean`);
//! the sea mask and the areas are the same with either.
//!
//! - `summary.txt` (also printed): the terrain grid's cells, its land cells,
//!   area and share; the routing height (with `low`: the land cells whose
//!   low lies more than 1 m below their mean, the largest difference, and
//!   the land cells whose low is below sea level); the pits; the share of the land's area below its filled
//!   level; the basins, and the largest of them by area; the largest hollows
//!   by the area they flood when full to their spill height
//!   ([`fms_hydro::Routing::flooded`], one per pit: a pit nested in another's
//!   hollow is listed on its own); the seconds the network took to build.
//! - `drainage.csv`: one row per land cell ([`DRAINAGE_HEADER`]): its height
//!   and filled level (`height_m` and `level_m`: the routing height's, the
//!   low's with `low`), the next cell its water goes to (a pit's target), the
//!   land area draining through it, its basin's mouth and whether it is a
//!   pit. The lone outlet of a world with no sea is no land cell here.
//! - `basins.csv`: every basin, largest first ([`BASINS_HEADER`]), numbered
//!   from 1, at its mouth's centre.
//! - `pits.csv`: every pit ([`PITS_HEADER`]), numbered from 1 in the
//!   routing's order, with its sill, target and the lake it holds when full,
//!   on the routing height.
//! - `drainage.area.png`: the drainage area of each land cell on a
//!   logarithmic scale, the sea pale blue; over it the rivers, from each land
//!   cell draining at least `--river-area` to its next cell's centre, wider
//!   for larger areas (1 to 4 pixels by the logarithm), and in red a pit's
//!   overflow along its path to its target.
//! - `hydro.drainage_area.png` is not written; `hydro.fill_depth.png` is the
//!   published field's ordinary map.
//!
//! Numbers in the tables have seven significant digits ([`significant`]).

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use clap::{Args, ValueEnum};
use fms_grid::coords::to_lat_lon;
use fms_hydro::{Drainage, End, Lakes, NONE};
use fms_sim::World;
use rayon::prelude::*;

use crate::climate_outputs::significant;
use crate::climate_products::SEA_COLOR;
use crate::colormap::{BLACK, MISSING, WHITE};
use crate::font::{draw_text, text_width};
use crate::layered_run::write_map;
use crate::render::{CellRaster, format_value, write_png};
use crate::{ImageArgs, WorldArgs, build_world, ensure_dir};

/// The header of `drainage.csv`.
pub const DRAINAGE_HEADER: &str = "cell,latitude_deg,longitude_deg,area_km2,height_m,level_m,\
     downstream,drainage_area_km2,mouth,pit";
/// The header of `basins.csv`.
pub const BASINS_HEADER: &str = "basin,mouth,latitude_deg,longitude_deg,area_km2,cells";
/// The header of `pits.csv`.
pub const PITS_HEADER: &str = "pit,cell,latitude_deg,longitude_deg,height_m,sill,\
     sill_latitude_deg,sill_longitude_deg,spill_height_m,target,flooded_cells,\
     flooded_area_km2,flooded_volume_km3";

/// The height each terrain cell is routed at.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum RoutingHeight {
    /// The cell's mean height: its elevation.
    Mean,
    /// The cell's lowest point: the lowest heightmap pixel inside it; the
    /// elevation where the terrain has nothing finer than its cells.
    Low,
}

/// The options of `fms-climate drainage`.
#[derive(Args)]
pub struct DrainageArgs {
    #[command(flatten)]
    world: WorldArgs,
    /// The height each terrain cell is routed at: its lowest point (the
    /// lowest pixel of the heightmap inside it, read again; the elevation
    /// where the terrain is no heightmap) or its mean (the elevation). The
    /// sea mask and every output's name are the same with either.
    #[arg(long, value_enum, value_name = "HEIGHT", default_value_t = RoutingHeight::Low)]
    routing_height: RoutingHeight,
    /// Land cells draining at least this area are drawn as rivers on
    /// `drainage.area.png` (km²). For the map only.
    #[arg(long, value_name = "KM2", default_value_t = 25_000.0)]
    river_area: f64,
    /// Rows in the summary's lists of the largest basins and hollows (the
    /// tables hold them all).
    #[arg(long, value_name = "N", default_value_t = 20)]
    largest: usize,
    /// Files go to `<out-dir>/drainage/`; the maps take `--width`, and the
    /// fill depth's map `--range` and `--smooth` too. The arrow options are
    /// not used.
    #[command(flatten)]
    image: ImageArgs,
}

/// Latitude and longitude of a cell's centre, in degrees.
fn lat_lon(world: &World, cell: u32) -> (f64, f64) {
    let (lat, lon) = to_lat_lon(world.terrain.mesh.cell_centers()[cell as usize]);
    (lat.to_degrees(), lon.to_degrees())
}

pub fn run(args: DrainageArgs) -> Result<(), String> {
    if !(args.river_area.is_finite() && args.river_area > 0.0) {
        return Err(format!(
            "--river-area {} is not a positive area",
            args.river_area
        ));
    }
    let mut world = build_world(&args.world)?;
    let dir = args.image.out_dir.join("drainage");
    ensure_dir(&dir)?;

    let routed = routing_heights(&world, args.routing_height)?;
    let routing_line = match args.routing_height {
        RoutingHeight::Mean => format!("  routing height: {}", routed.name),
        RoutingHeight::Low => format!(
            "  routing height: {} (read in {:.1} s); {}",
            routed.name, routed.seconds, routed.details
        ),
    };
    let heights = routed.heights;

    let t = Instant::now();
    let drainage = fms_sim::drainage::build_on(&world, &heights);
    let seconds = t.elapsed().as_secs_f64();
    let fields = fms_sim::drainage::register(&mut world.fields).map_err(|e| e.to_string())?;
    fms_sim::drainage::publish_on(&world, &drainage, &fields, &heights);

    let r2 = world.planet.params().radius.powi(2);
    let areas: Vec<f64> = world
        .terrain
        .geometry
        .cell_areas
        .iter()
        .map(|a| a * r2)
        .collect();
    let elevation = heights;
    let t = Instant::now();
    let lakes: Vec<_> = (0..drainage.routing.pits.len())
        .into_par_iter()
        .map(|p| {
            drainage
                .routing
                .flooded(p, &world.terrain.mesh, &elevation, &areas)
        })
        .collect();
    let lake_seconds = t.elapsed().as_secs_f64();

    let text = summary(
        &world,
        &drainage,
        &areas,
        &elevation,
        &lakes,
        args.largest,
        (&routing_line, seconds, lake_seconds),
    );
    print!("{text}");
    write_file(&dir.join("summary.txt"), text.as_bytes())?;

    let path = dir.join("drainage.csv");
    let file = File::create(&path).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let mut out = BufWriter::new(file);
    write_cells(&world, &drainage, &areas, &elevation, &mut out)
        .and_then(|()| out.flush())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;

    let mut csv = format!("{BASINS_HEADER}\n");
    for (k, b) in drainage.basins.iter().enumerate() {
        let (lat, lon) = lat_lon(&world, b.mouth);
        let _ = writeln!(
            csv,
            "{},{},{},{},{},{}",
            k + 1,
            b.mouth,
            significant(lat),
            significant(lon),
            significant(b.area / 1e6),
            b.cells
        );
    }
    write_file(&dir.join("basins.csv"), csv.as_bytes())?;

    let mut csv = format!("{PITS_HEADER}\n");
    for (k, (p, lake)) in drainage.routing.pits.iter().zip(&lakes).enumerate() {
        let (lat, lon) = lat_lon(&world, p.cell);
        let (sill_lat, sill_lon) = lat_lon(&world, p.sill);
        let _ = writeln!(
            csv,
            "{},{},{},{},{},{},{},{},{},{},{},{},{}",
            k + 1,
            p.cell,
            significant(lat),
            significant(lon),
            significant(elevation[p.cell as usize]),
            p.sill,
            significant(sill_lat),
            significant(sill_lon),
            significant(p.spill_height),
            p.target,
            lake.cells.len(),
            significant(lake.area / 1e6),
            significant(lake.volume / 1e9)
        );
    }
    write_file(&dir.join("pits.csv"), csv.as_bytes())?;
    println!(
        "tables -> {}, basins.csv, pits.csv, summary.txt",
        path.display()
    );

    let (pixels, height) = area_image(
        &world,
        &drainage,
        &areas,
        args.river_area * 1e6,
        &args.image,
    );
    let path = dir.join("drainage.area.png");
    write_png(&path, args.image.width, height, &pixels, &area_palette())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("drainage area and rivers -> {}", path.display());
    write_map(&world, fields.fill_depth.key(), None, &dir, "", &args.image)
}

/// The summary's line for `--routing-height low`: the land cells (by the
/// world's sea mask) whose low lies more than 1 m below their mean, the
/// largest difference, and those whose low is below sea level.
fn lows_line(world: &World, mean: &[f64], lows: &[f64]) -> String {
    let sea = world.fields.read(world.core.terrain.sea);
    let (mut deeper, mut largest, mut below_sea) = (0, 0.0f64, 0);
    for c in (0..mean.len()).filter(|&c| sea[c] == 0.0) {
        let d = mean[c] - lows[c];
        deeper += usize::from(d > 1.0);
        largest = largest.max(d);
        below_sea += usize::from(lows[c] < 0.0);
    }
    format!(
        "{deeper} land cells lie more than 1 m below their mean, by up to {largest:.0} m; \
         {below_sea} land cells have a low below sea level"
    )
}

/// The heights a world is routed at, what they are, and how long the lows
/// took to read.
pub struct RoutedHeights {
    /// One height per terrain cell (m).
    pub heights: Vec<f64>,
    /// `each cell's mean` or `each cell's lowest point`.
    pub name: &'static str,
    /// For the lows, the land cells whose low lies more than 1 m below their
    /// mean, the largest difference and the land cells whose low is below
    /// sea level; empty for the mean.
    pub details: String,
    /// Seconds spent reading the lows (0 for the mean).
    pub seconds: f64,
}

impl RoutedHeights {
    /// The name, then the details if there are any.
    pub fn description(&self) -> String {
        if self.details.is_empty() {
            self.name.to_string()
        } else {
            format!("{}; {}", self.name, self.details)
        }
    }
}

/// The heights `world` is routed at for `height`: its elevation, or its
/// lows ([`World::terrain_lows`]).
pub fn routing_heights(world: &World, height: RoutingHeight) -> Result<RoutedHeights, String> {
    let elevation = world.fields.read(world.core.terrain.elevation).to_vec();
    Ok(match height {
        RoutingHeight::Mean => RoutedHeights {
            heights: elevation,
            name: "each cell's mean",
            details: String::new(),
            seconds: 0.0,
        },
        RoutingHeight::Low => {
            let t = Instant::now();
            let lows = world
                .terrain_lows()
                .map_err(|e| format!("cannot read the heightmap's lows: {e}"))?;
            let seconds = t.elapsed().as_secs_f64();
            RoutedHeights {
                name: "each cell's lowest point",
                details: lows_line(world, &elevation, &lows),
                heights: lows,
                seconds,
            }
        }
    })
}

/// The run summary's lines on its rivers: the land's runoff, annual mean of
/// the monthly normals, on the climate grid (m³/s, and mm/day over the
/// model's land area: each climate cell's land fraction of its area) and on
/// the terrain grid (m³/s), their ratio, the stranded runoff and what reaches
/// the sea; the lakes ([`lakes_summary`]); the rivers at `threshold` (m³/s):
/// the river cells and their share of the land's area, the river mouths and
/// the five largest of them; the routing height (`routing`, a
/// [`RoutedHeights::description`]). What reaches the sea, the rivers and the
/// mouths follow the flow below `lakes`, or with none `discharge`'s.
pub fn rivers_summary(
    world: &World,
    drainage: &Drainage,
    discharge: &fms_hydro::Discharge,
    lakes: Option<&Lakes>,
    normals: &fms_climatology::monthly::MonthlyNormals,
    threshold: f64,
    routing: &str,
) -> Result<String, String> {
    let field = normals
        .field(fms_sim::RUNOFF)
        .and_then(|f| normals.normals(f))
        .ok_or_else(|| format!("the monthly normals lack a year of {}", fms_sim::RUNOFF))?;
    let r2 = world.planet.params().radius.powi(2);
    let areas = &world.climate.geometry.cell_areas;
    let months = field.len() as f64;
    let climate: f64 = field
        .iter()
        .map(|month| {
            month
                .iter()
                .zip(areas)
                .map(|(&v, &a)| v * 1e-3 * (a * r2) / 86_400.0)
                .sum::<f64>()
        })
        .sum::<f64>()
        / months;
    let land_fraction = world.fields.read(world.core.terrain.land_fraction);
    let land_area: f64 = land_fraction
        .iter()
        .zip(areas)
        .map(|(&f, &a)| f * a * r2)
        .sum();
    let per_land = if land_area > 0.0 {
        format!(
            "{} mm/day",
            significant(climate / land_area * 86_400.0 * 1e3)
        )
    } else {
        "no land".to_string()
    };
    let terrain: f64 = discharge.annual_runoff.iter().sum();
    let ratio = if climate > 0.0 {
        significant(terrain / climate)
    } else {
        "none".to_string()
    };
    let stranded = discharge.stranded.iter().sum::<f64>() / discharge.stranded.len() as f64;
    let outlet = &drainage.routing.outlet;
    let flow = lakes.map_or(&discharge.annual_flow, |l| &l.annual_flow);
    let to_sea: f64 = (0..outlet.len())
        .filter(|&c| outlet[c])
        .map(|c| flow[c])
        .sum();
    let mut s = String::new();
    let _ = writeln!(
        s,
        "Land runoff, annual mean of the monthly normals: climate grid {} m³/s ({per_land} over \
         the model's land), terrain grid {} m³/s (ratio {ratio}), stranded {} m³/s; reaching the \
         sea {} m³/s",
        significant(climate),
        significant(terrain),
        significant(stranded),
        significant(to_sea)
    );
    s.push_str(&lakes_summary(world, drainage, lakes));
    let cell_areas = &world.terrain.geometry.cell_areas;
    let (mut river_cells, mut river_area, mut land_cells_area) = (0, 0.0, 0.0);
    for c in (0..outlet.len()).filter(|&c| !outlet[c]) {
        land_cells_area += cell_areas[c];
        if flow[c] >= threshold {
            river_cells += 1;
            river_area += cell_areas[c];
        }
    }
    let mouths = crate::rivers::river_mouths(drainage, discharge, lakes, threshold);
    let _ = writeln!(
        s,
        "Rivers, a yearly mean flow of at least {} m³/s: {river_cells} land cells, {:.2}% of the \
         land's area; {} river mouths",
        significant(threshold),
        if land_cells_area > 0.0 {
            100.0 * river_area / land_cells_area
        } else {
            0.0
        },
        mouths.len()
    );
    let _ = writeln!(
        s,
        "Largest river mouths by annual discharge (latitude, longitude: m³/s, basin km²):"
    );
    for r in mouths.iter().take(5) {
        let (lat, lon) = lat_lon(world, r.mouth);
        let _ = writeln!(
            s,
            "  {lat:.2}, {lon:.2}: {} m³/s, {} km²",
            significant(r.flow),
            significant(r.basin_area / 1e6)
        );
    }
    let _ = writeln!(s, "River routing height: {routing}");
    Ok(s)
}

/// The run summary's lines on its lakes ([`fms_hydro::Lakes`]): the open
/// and the closed lakes, each with their number, area (km²) and loss
/// (m³/s), the dry pans, and the closed basins' area (km²) and share of the
/// land's area; then, if there are lakes, the five largest by area (equal
/// areas by the lower index) at their lowest cells, each with its area,
/// whether it is open, and its yearly inflow and outflow (m³/s). With no
/// `lakes`, one line saying so.
pub fn lakes_summary(world: &World, drainage: &Drainage, lakes: Option<&Lakes>) -> String {
    let Some(l) = lakes else {
        return "Lakes: not worked out (--no-lakes); every hollow is full and overflowing\n"
            .to_string();
    };
    let pools = &l.fill.pools;
    let (mut open, mut closed) = ((0, 0.0, 0.0), (0, 0.0, 0.0));
    for p in pools {
        let kind = if p.full { &mut open } else { &mut closed };
        kind.0 += 1;
        kind.1 += p.area;
        kind.2 += p.loss;
    }
    let closed_basins: f64 = l
        .basins
        .iter()
        .filter(|b| !matches!(b.end, End::Sea(_)))
        .map(|b| b.area)
        .sum::<f64>()
        + 0.0;
    let r2 = world.planet.params().radius.powi(2);
    let outlet = &drainage.routing.outlet;
    let land_area: f64 = (0..outlet.len())
        .filter(|&c| !outlet[c])
        .map(|c| world.terrain.geometry.cell_areas[c] * r2)
        .sum();
    let mut s = String::new();
    let _ = writeln!(
        s,
        "Lakes, from the year's balance of the monthly normals: {} open, {} km² losing {} m³/s; \
         {} closed, {} km² losing {} m³/s; {} dry pans; closed basins {} km², {:.2}% of the \
         land's area",
        open.0,
        significant(open.1 / 1e6),
        significant(open.2),
        closed.0,
        significant(closed.1 / 1e6),
        significant(closed.2),
        l.dry.len(),
        significant(closed_basins / 1e6),
        if land_area > 0.0 {
            100.0 * closed_basins / land_area
        } else {
            0.0
        }
    );
    if pools.is_empty() {
        return s;
    }
    let _ = writeln!(
        s,
        "Largest lakes by area (latitude, longitude: km², open or closed, inflow m³/s, outflow \
         m³/s):"
    );
    let mut by_area: Vec<usize> = (0..pools.len()).collect();
    by_area.sort_by(|&a, &b| pools[b].area.total_cmp(&pools[a].area).then(a.cmp(&b)));
    for &p in by_area.iter().take(5) {
        let (lat, lon) = lat_lon(world, l.lowest[p]);
        let pool = &pools[p];
        let _ = writeln!(
            s,
            "  {lat:.2}, {lon:.2}: {} km², {}, {} m³/s, {} m³/s",
            significant(pool.area / 1e6),
            if pool.full { "open" } else { "closed" },
            significant(pool.inflow),
            significant(pool.outflow)
        );
    }
    s
}

fn write_file(path: &Path, bytes: &[u8]) -> Result<(), String> {
    std::fs::write(path, bytes).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// The summary's text.
fn summary(
    world: &World,
    drainage: &Drainage,
    areas: &[f64],
    elevation: &[f64],
    lakes: &[fms_hydro::Lake],
    largest: usize,
    (routing_line, seconds, lake_seconds): (&str, f64, f64),
) -> String {
    let r = &drainage.routing;
    let n = areas.len();
    let land: Vec<usize> = (0..n).filter(|&c| !r.outlet[c]).collect();
    let land_area: f64 = land.iter().map(|&c| areas[c]).sum();
    let total: f64 = areas.iter().sum();
    let below: f64 = land
        .iter()
        .filter(|&&c| r.level[c] > elevation[c])
        .map(|&c| areas[c])
        .sum::<f64>()
        + 0.0;
    let share = |a: f64| if land_area > 0.0 { a / land_area } else { 0.0 };

    let mut s = String::new();
    let _ = writeln!(
        s,
        "drainage: {n} terrain cells, {} land cells; land {} km2, {:.2}% of the sphere",
        land.len(),
        significant(land_area / 1e6),
        100.0 * land_area / total
    );
    let _ = writeln!(s, "{routing_line}");
    if let Some(c) = r.lone_outlet {
        let (lat, lon) = lat_lon(world, c);
        let _ = writeln!(
            s,
            "  no sea: the lowest cell, {c} at {lat:.2}, {lon:.2}, is the one outlet and no land cell"
        );
    }
    let _ = writeln!(
        s,
        "  {} pits; {:.2}% of the land's area lies below its filled level",
        r.pits.len(),
        100.0 * share(below)
    );
    let _ = writeln!(
        s,
        "  {} basins; built in {seconds:.3} s (routing, areas, mouths, basins), \
         hollows flooded in {lake_seconds:.3} s",
        drainage.basins.len()
    );

    let _ = writeln!(s, "\nlargest basins, by area:");
    let _ = writeln!(
        s,
        "  {:>5} {:>9} {:>8} {:>9} {:>12} {:>7} {:>8}",
        "basin", "mouth", "lat", "lon", "km2", "land%", "cells"
    );
    for (k, b) in drainage.basins.iter().take(largest).enumerate() {
        let (lat, lon) = lat_lon(world, b.mouth);
        let _ = writeln!(
            s,
            "  {:>5} {:>9} {lat:>8.2} {lon:>9.2} {:>12.0} {:>7.2} {:>8}",
            k + 1,
            b.mouth,
            b.area / 1e6,
            100.0 * share(b.area),
            b.cells
        );
    }

    let mut by_area: Vec<usize> = (0..lakes.len()).collect();
    by_area.sort_by(|&a, &b| lakes[b].area.total_cmp(&lakes[a].area).then(a.cmp(&b)));
    let _ = writeln!(
        s,
        "\nlargest hollows, by the area flooded to the spill height:"
    );
    let _ = writeln!(
        s,
        "  {:>6} {:>8} {:>9} {:>7} {:>8} {:>9} {:>7} {:>11} {:>10} {:>7}",
        "pit", "lat", "lon", "pit m", "sill lat", "sill lon", "spill m", "km2", "km3", "cells"
    );
    for &k in by_area.iter().take(largest) {
        let (p, lake) = (&r.pits[k], &lakes[k]);
        let (lat, lon) = lat_lon(world, p.cell);
        let (sill_lat, sill_lon) = lat_lon(world, p.sill);
        let _ = writeln!(
            s,
            "  {:>6} {lat:>8.2} {lon:>9.2} {:>7.0} {sill_lat:>8.2} {sill_lon:>9.2} {:>7.0} \
             {:>11.0} {:>10.1} {:>7}",
            k + 1,
            elevation[p.cell as usize],
            p.spill_height,
            lake.area / 1e6,
            lake.volume / 1e9,
            lake.cells.len()
        );
    }
    s
}

/// `drainage.csv`: one row per land cell.
fn write_cells(
    world: &World,
    drainage: &Drainage,
    areas: &[f64],
    elevation: &[f64],
    out: &mut impl Write,
) -> std::io::Result<()> {
    let r = &drainage.routing;
    writeln!(out, "{DRAINAGE_HEADER}")?;
    for c in 0..areas.len() {
        if r.outlet[c] {
            continue;
        }
        let cell = c as u32;
        let (lat, lon) = lat_lon(world, cell);
        let next = r.downstream(cell).expect("a land cell has a next cell");
        writeln!(
            out,
            "{c},{},{},{},{},{},{next},{},{},{}",
            significant(lat),
            significant(lon),
            significant(areas[c] / 1e6),
            significant(elevation[c]),
            significant(r.level[c]),
            significant(drainage.area[c] / 1e6),
            drainage.mouth[c],
            u8::from(r.pit_at[c] != NONE)
        )?;
    }
    Ok(())
}

/// Palette entries of the drainage area's ramp: `0..AREA_LEVELS`.
const AREA_LEVELS: usize = 250;
/// Palette index of the rivers.
const RIVER: u8 = 250;
/// Palette index of a pit's overflow.
const OVERFLOW: u8 = 251;
/// Height of the legend below the map, as on the other maps (pixels).
const FOOTER: usize = 44;
const TEXT_SCALE: usize = 2;

/// The drainage area map's palette: a pale-to-brown ramp, the rivers blue,
/// the overflow red, the sea ([`MISSING`]) as on the class maps.
fn area_palette() -> [[u8; 3]; 256] {
    const RAMP: [(f64, [u8; 3]); 3] = [
        (0.0, [250, 247, 236]),
        (0.5, [222, 200, 150]),
        (1.0, [140, 95, 45]),
    ];
    let mut palette = [[0u8; 3]; 256];
    for (i, entry) in palette.iter_mut().take(AREA_LEVELS).enumerate() {
        let t = i as f64 / (AREA_LEVELS - 1) as f64;
        let k = if t <= RAMP[1].0 { 0 } else { 1 };
        let ((t0, c0), (t1, c1)) = (RAMP[k], RAMP[k + 1]);
        let f = (t - t0) / (t1 - t0);
        *entry = [0, 1, 2]
            .map(|j| (f64::from(c0[j]) + f * (f64::from(c1[j]) - f64::from(c0[j]))).round() as u8);
    }
    palette[RIVER as usize] = [25, 85, 200];
    palette[OVERFLOW as usize] = [215, 35, 35];
    palette[MISSING as usize] = SEA_COLOR;
    palette[WHITE as usize] = [255, 255, 255];
    palette[BLACK as usize] = [0, 0, 0];
    palette
}

/// The drainage area map with its rivers and legend, `image.width` wide, and
/// its height.
fn area_image(
    world: &World,
    drainage: &Drainage,
    areas: &[f64],
    river: f64,
    image: &ImageArgs,
) -> (Vec<u8>, usize) {
    let r = &drainage.routing;
    let raster = CellRaster::new(&world.terrain, image.width, false);
    let (w, h) = (raster.width, raster.height);
    let land_areas = || {
        (0..areas.len())
            .filter(|&c| !r.outlet[c])
            .map(|c| drainage.area[c])
    };
    let lo = land_areas().fold(f64::INFINITY, f64::min);
    let hi = land_areas().fold(0.0, f64::max);
    let (lo_log, hi_log) = (fms_math::log10(lo.max(1.0)), fms_math::log10(hi.max(1.0)));
    let span = hi_log - lo_log;
    let index = |a: f64| -> u8 {
        let t = if span > 0.0 {
            (fms_math::log10(a.max(1.0)) - lo_log) / span
        } else {
            0.5
        };
        (t.clamp(0.0, 1.0) * (AREA_LEVELS - 1) as f64).round() as u8
    };

    let mut pixels = vec![WHITE; w * (h + FOOTER)];
    pixels[..w * h]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| {
            let c = raster.main_cell(i) as usize;
            *p = if r.outlet[c] {
                MISSING
            } else {
                index(drainage.area[c])
            };
        });

    // Rivers, the smallest first so the largest lie on top.
    let mut rivers: Vec<u32> = (0..areas.len() as u32)
        .filter(|&c| !r.outlet[c as usize] && drainage.area[c as usize] >= river)
        .collect();
    rivers.sort_by(|&a, &b| {
        drainage.area[a as usize]
            .total_cmp(&drainage.area[b as usize])
            .then(a.cmp(&b))
    });
    let reach = if hi > river {
        fms_math::ln(hi / river)
    } else {
        0.0
    };
    let reaches: Vec<(u32, i64)> = rivers
        .iter()
        .map(|&c| {
            let t = if reach > 0.0 {
                fms_math::ln(drainage.area[c as usize] / river) / reach
            } else {
                0.0
            };
            (c, 1 + (3.0 * t.clamp(0.0, 1.0)).round() as i64)
        })
        .collect();
    draw_reaches(
        &mut pixels[..w * h],
        (w, h),
        world,
        r,
        &reaches,
        (RIVER, OVERFLOW),
    );

    // The legend: the title, then the ramp between the smallest and largest
    // land cell's drainage area.
    let margin = 8;
    let title = format!(
        "DRAINAGE AREA (KM2, LOG). BLUE: RIVERS FROM {} KM2. RED: OVERFLOW",
        format_value(river / 1e6)
    );
    draw_text(&mut pixels, w, margin, h + 4, &title, TEXT_SCALE, BLACK);
    let bar_top = h + 4 + 5 * TEXT_SCALE + 4;
    let bar_h = 8;
    let (min_s, max_s) = (format_value(lo / 1e6), format_value(hi / 1e6));
    let label_w = text_width(&min_s, TEXT_SCALE).max(text_width(&max_s, TEXT_SCALE));
    let bar_x0 = margin + label_w + 6;
    let bar_x1 = w
        .saturating_sub(margin + label_w + 6)
        .max(bar_x0 + 1)
        .min(w);
    let bar_x0 = bar_x0.min(bar_x1);
    for x in bar_x0..bar_x1 {
        let t = (x - bar_x0) as f64 / (bar_x1 - bar_x0 - 1).max(1) as f64;
        let i = (t * (AREA_LEVELS - 1) as f64).round() as u8;
        for y in bar_top..bar_top + bar_h {
            pixels[y * w + x] = i;
        }
    }
    let label_y = bar_top + bar_h / 2 - 5 * TEXT_SCALE / 2;
    draw_text(&mut pixels, w, margin, label_y, &min_s, TEXT_SCALE, BLACK);
    draw_text(
        &mut pixels,
        w,
        bar_x1 + 6,
        label_y,
        &max_s,
        TEXT_SCALE,
        BLACK,
    );
    (pixels, h + FOOTER)
}

/// Draw river reaches over a `w × h` equirectangular map of `world`'s
/// terrain grid, in the order given, each `(cell, width)` with a square brush
/// `width` pixels wide: a land cell's segment from its centre to its
/// downstream cell's centre in `colors.0`; a pit's overflow along its path
/// (the pit, up the flood's parents to the sill, then its target) in
/// `colors.1`.
pub fn draw_reaches(
    pixels: &mut [u8],
    (w, h): (usize, usize),
    world: &World,
    routing: &fms_hydro::Routing,
    reaches: &[(u32, i64)],
    (river, overflow): (u8, u8),
) {
    let at = |c: u32| map_point(world, c, (w, h));
    for &(c, width) in reaches {
        let pit = routing.pit_at[c as usize];
        if pit == NONE {
            let next = routing.downstream(c).expect("a land cell has a next cell");
            segment(pixels, w, h, at(c), at(next), width, river);
        } else {
            for pair in routing.pits[pit as usize].path.windows(2) {
                segment(pixels, w, h, at(pair[0]), at(pair[1]), width, overflow);
            }
        }
    }
}

/// Draw a segment from terrain cell `from`'s centre to cell `to`'s over a
/// `w × h` equirectangular map of `world`'s terrain grid, with a square brush
/// `width` pixels wide in `color`: as [`draw_reaches`] draws a river cell's
/// segment to its downstream cell.
pub fn draw_segment(
    pixels: &mut [u8],
    (w, h): (usize, usize),
    world: &World,
    (from, to): (u32, u32),
    width: i64,
    color: u8,
) {
    let (a, b) = (map_point(world, from, (w, h)), map_point(world, to, (w, h)));
    segment(pixels, w, h, a, b, width, color);
}

/// A terrain cell's centre on a `w × h` equirectangular map (pixels, x east
/// from 180° W, y south from the north pole).
pub fn map_point(world: &World, cell: u32, (w, h): (usize, usize)) -> (f64, f64) {
    let (lat, lon) = to_lat_lon(world.terrain.mesh.cell_centers()[cell as usize]);
    (
        (lon + PI) / TAU * w as f64,
        (FRAC_PI_2 - lat) / PI * h as f64,
    )
}

/// A segment between two map points (pixels, x east from 180° W, y south
/// from the north pole) with a square brush `width` pixels wide. A segment
/// longer than half the map in x crosses its edge in longitude: it is drawn
/// twice, once from each side, each clipped to the map.
fn segment(
    pixels: &mut [u8],
    w: usize,
    h: usize,
    (x0, y0): (f64, f64),
    (x1, y1): (f64, f64),
    width: i64,
    color: u8,
) {
    let wf = w as f64;
    let dx = x1 - x0;
    if dx.abs() <= wf / 2.0 {
        line(pixels, w, h, (x0, y0), (x1, y1), width, color);
    } else {
        let shift = if dx > 0.0 { -wf } else { wf };
        line(pixels, w, h, (x0, y0), (x1 + shift, y1), width, color);
        line(pixels, w, h, (x0 - shift, y0), (x1, y1), width, color);
    }
}

/// A straight line in pixel space, clipped to the `w × h` map.
fn line(
    pixels: &mut [u8],
    w: usize,
    h: usize,
    (x0, y0): (f64, f64),
    (x1, y1): (f64, f64),
    width: i64,
    color: u8,
) {
    let steps = (x1 - x0).abs().max((y1 - y0).abs()).ceil().max(1.0) as usize;
    let (low, high) = (-(width - 1) / 2, width / 2);
    for i in 0..=steps {
        let t = i as f64 / steps as f64;
        let x = (x0 + t * (x1 - x0)).floor() as i64;
        let y = (y0 + t * (y1 - y0)).floor() as i64;
        for oy in low..=high {
            for ox in low..=high {
                let (px, py) = (x + ox, y + oy);
                if px >= 0 && py >= 0 && (px as usize) < w && (py as usize) < h {
                    pixels[py as usize * w + px as usize] = color;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_segment_across_the_maps_edge_is_split() {
        let (w, h) = (100, 50);
        let mut pixels = vec![0u8; w * h];
        // From 2 px east of 180° W to 2 px west of 180° E, on one row.
        segment(&mut pixels, w, h, (2.5, 10.5), (97.5, 10.5), 1, 9);
        let row: Vec<usize> = (0..w).filter(|&x| pixels[10 * w + x] == 9).collect();
        assert_eq!(row, [0, 1, 2, 97, 98, 99]);
        assert_eq!(pixels.iter().filter(|&&p| p == 9).count(), 6);
        // A short one is drawn as it is, with the brush's width: columns
        // 10 to 14 and one more, rows 20 and 21.
        let mut pixels = vec![0u8; w * h];
        segment(&mut pixels, w, h, (10.5, 20.5), (14.5, 20.5), 2, 9);
        assert_eq!(pixels.iter().filter(|&&p| p == 9).count(), 12);
        assert!((10..16).all(|x| pixels[20 * w + x] == 9 && pixels[21 * w + x] == 9));
    }

    #[test]
    fn the_palette_keeps_the_ramp_rivers_and_sea_apart() {
        let p = area_palette();
        assert_eq!(p[MISSING as usize], SEA_COLOR);
        let special = [p[RIVER as usize], p[OVERFLOW as usize], SEA_COLOR];
        assert!(p[..AREA_LEVELS].iter().all(|c| !special.contains(c)));
    }
}
