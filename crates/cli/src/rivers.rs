//! A run's rivers, extracted from its flow: by default the flow below the
//! lakes ([`fms_hydro::Lakes`]), with `--no-lakes` the discharge with every
//! hollow full and overflowing ([`fms_hydro::Discharge`]). A land cell is
//! river where its yearly mean flow is at least `--river-flow` (m³/s, 100 by
//! default), the same threshold on every world.
//!
//! Written with the run's other terrain-grid products:
//!
//! - `hydro.rivers.png`: the land a pale cream, land whose biome is ice
//!   white, the sea in the class maps' pale blue, and over it the rivers.
//!   Rivers come in four classes of yearly flow ([`river_width`]): from the
//!   threshold 1 pixel wide and light blue, from ten times it 2 pixels and
//!   mid blue, from a hundred times 3 pixels and dark blue, from a thousand
//!   times 4 pixels and the darkest blue. They are drawn class by class from
//!   the smallest, so the larger lie on top.
//!   - With the lakes ([`lake_rivers_image`]): every lake
//!     ([`fms_hydro::Lakes::drawn`]), open and closed in two colours
//!     ([`crate::lakes`]); for every river cell that is no drawn lake cell
//!     and no pit a segment from its centre to its downstream cell's centre;
//!     and an open lake's outflow, when it is a river, from its exit cell to
//!     the cell it enters ([`lake_reaches`]). The lakes are painted last, so
//!     a river stops at a lake's edge. No red is drawn.
//!   - With `--no-lakes` ([`rivers_image`]): the river cells' segments, and
//!     for a pit whose flow is a river its overflow along its path in red
//!     ([`reaches_with`]), each class's overflow reaches after its rivers.
//!
//!   The legend gives the threshold, says the red means an overflow only if
//!   the map draws one, and keys the four classes in m³/s, then an open and
//!   a closed lake only if the map holds one.
//! - `rivers.csv`: one row per river mouth, the largest first
//!   ([`RIVERS_HEADER`]): with the lakes [`fms_hydro::lake_river_mouths`],
//!   `basin_area_km2` the basin by where the climate's water ends; with
//!   `--no-lakes` [`fms_hydro::river_mouths`]. `m01` to `m12` are the mouth's
//!   flow each month, `m01` the month that begins at the March equinox.
//! - `land_rivers.csv`: one row per land cell ([`LAND_RIVERS_HEADER`]):
//!   `downstream` the next cell (a pit's target), `runoff_mm_day` the
//!   published `hydro.runoff`, `discharge_m3s` the year's flow out of the
//!   cell and `river` 1 or 0, both of the flow the rivers are drawn from.
//!   `mouth` and `drainage_area_km2` are the terrain's, with every hollow
//!   full and overflowing ([`fms_hydro::Drainage`]), with or without lakes.
//!
//! Numbers in the tables have seven significant digits ([`significant`]).

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use fms_grid::coords::to_lat_lon;
use fms_hydro::{Discharge, Drainage, Lakes, NONE, RiverMouth};
use fms_sim::World;
use rayon::prelude::*;

use crate::ImageArgs;
use crate::climate_outputs::significant;
use crate::climate_products::SEA_COLOR;
use crate::colormap::{BLACK, MISSING, WHITE};
use crate::drainage::{draw_reaches, draw_segment};
use crate::font::{draw_text, text_width};
use crate::lakes::{CLOSED_LAKE_COLOR, OPEN_LAKE_COLOR, draw_lake_keys, drawn_kinds, paint_lakes};
use crate::render::{CellRaster, format_value, write_png};

/// The header of `rivers.csv`.
pub const RIVERS_HEADER: &str = "river,mouth,latitude_deg,longitude_deg,basin_area_km2,\
     discharge_m3s,months_flowing,m01,m02,m03,m04,m05,m06,m07,m08,m09,m10,m11,m12";
/// The header of `land_rivers.csv`.
pub const LAND_RIVERS_HEADER: &str = "cell,latitude_deg,longitude_deg,area_km2,downstream,\
     mouth,drainage_area_km2,runoff_mm_day,discharge_m3s,river";

/// Palette index of the land.
const LAND: u8 = 0;
/// Palette index of land whose biome is ice.
const ICE: u8 = 1;
/// Palette indices of the four classes of river, the smallest first.
const CLASSES: [u8; 4] = [2, 3, 4, 5];
/// Palette index of a pit's overflow.
const OVERFLOW: u8 = 6;
/// Palette index of an open lake.
const OPEN_LAKE: u8 = 7;
/// Palette index of a closed lake.
const CLOSED_LAKE: u8 = 8;
/// The four classes' blues, light to darkest.
const BLUES: [[u8; 3]; 4] = [[120, 180, 240], [40, 120, 220], [20, 60, 170], [5, 20, 90]];
/// The land's pale cream: the low end of the drainage-area map's ramp.
const CREAM: [u8; 3] = [250, 247, 236];
/// Height of the legend below the map: the title, then the key to the
/// classes (pixels), as the other maps' legends.
pub const FOOTER: usize = 44;
const TEXT_SCALE: usize = 2;
/// The widest line, at a thousand times the threshold and more (pixels).
const WIDEST: i64 = 4;

/// The width of a river's line (pixels) for its yearly flow, its class: 1
/// from the threshold, 2 from ten times it, 3 from a hundred times, 4 from a
/// thousand times; 0 below the threshold (no river).
pub fn river_width(flow: f64, threshold: f64) -> i64 {
    if flow >= 1000.0 * threshold {
        4
    } else if flow >= 100.0 * threshold {
        3
    } else if flow >= 10.0 * threshold {
        2
    } else if flow >= threshold {
        1
    } else {
        0
    }
}

/// The palette index a river of `width` (its class, 1 to 4) is drawn in.
fn class_color(width: i64) -> u8 {
    CLASSES[(width.clamp(1, WIDEST) - 1) as usize]
}

/// [`reaches_with`], every pit's cell kept.
#[cfg(test)]
pub fn reaches(drainage: &Drainage, flow: &[f64], threshold: f64) -> Vec<(u32, i64)> {
    reaches_with(drainage, flow, threshold, &|_| true)
}

/// The reaches to draw, in the order they are drawn: every land cell whose
/// year's flow (`flow`, per terrain cell) is at least `threshold`, with its
/// width ([`river_width`]), a pit's cell only where `pit_drawn` of it is
/// true. Class by class from the smallest; within a class the rivers first
/// and then the pits' overflow reaches, each the smallest flow first (equal
/// flows by the lower cell), so the larger lie on top.
pub fn reaches_with(
    drainage: &Drainage,
    flow: &[f64],
    threshold: f64,
    pit_drawn: &dyn Fn(u32) -> bool,
) -> Vec<(u32, i64)> {
    let routing = &drainage.routing;
    let pit = |c: u32| routing.pit_at[c as usize] != NONE;
    let mut cells: Vec<(u32, i64)> = (0..flow.len() as u32)
        .filter(|&c| !routing.outlet[c as usize] && flow[c as usize] >= threshold)
        .filter(|&c| !pit(c) || pit_drawn(c))
        .map(|c| (c, river_width(flow[c as usize], threshold)))
        .collect();
    cells.sort_by(|&(a, wa), &(b, wb)| {
        wa.cmp(&wb)
            .then(pit(a).cmp(&pit(b)))
            .then(flow[a as usize].total_cmp(&flow[b as usize]))
            .then(a.cmp(&b))
    });
    cells
}

/// One reach of the river map with lakes: a segment from cell `from`'s
/// centre to cell `to`'s, `width` pixels wide, its class ([`river_width`]) by
/// the yearly `flow` (m³/s) it carries; `outflow` for an open lake's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reach {
    /// The cell it starts at.
    pub from: u32,
    /// The cell it ends at.
    pub to: u32,
    /// Its width (pixels), its class.
    pub width: i64,
    /// The year's flow it carries (m³/s).
    pub flow: f64,
    /// Whether it is an open lake's outflow.
    pub outflow: bool,
}

/// The reaches of the river map with `lakes`, in the order they are drawn:
///
/// - every land cell whose year's flow ([`Lakes::annual_flow`]) is at least
///   `threshold` and that is neither drawn as lake ([`Lakes::drawn`]) nor a
///   pit, to its downstream cell;
/// - every open lake whose yearly outflow is at least `threshold`, from its
///   exit cell ([`Lakes::exit`]) to the cell its outflow enters;
///
/// class by class from the smallest, within a class the smallest flow first
/// (equal flows: a river cell before an outflow, then by the lower cell), so
/// the larger lie on top.
pub fn lake_reaches(drainage: &Drainage, lakes: &Lakes, threshold: f64) -> Vec<Reach> {
    let routing = &drainage.routing;
    let flow = &lakes.annual_flow;
    let mut reaches: Vec<Reach> = (0..flow.len() as u32)
        .filter(|&c| {
            let i = c as usize;
            !routing.outlet[i]
                && flow[i] >= threshold
                && routing.pit_at[i] == NONE
                && lakes.drawn(c).is_none()
        })
        .map(|c| Reach {
            from: c,
            to: routing.downstream(c).expect("a land cell has a next cell"),
            width: river_width(flow[c as usize], threshold),
            flow: flow[c as usize],
            outflow: false,
        })
        .collect();
    for (p, pool) in lakes.fill.pools.iter().enumerate() {
        if !(pool.full && pool.outflow >= threshold) {
            continue;
        }
        if let Some(exit) = lakes.exit(routing, p) {
            reaches.push(Reach {
                from: exit,
                to: pool.into,
                width: river_width(pool.outflow, threshold),
                flow: pool.outflow,
                outflow: true,
            });
        }
    }
    reaches.sort_by(|a, b| {
        a.width
            .cmp(&b.width)
            .then(a.flow.total_cmp(&b.flow))
            .then(a.outflow.cmp(&b.outflow))
            .then(a.from.cmp(&b.from))
            .then(a.to.cmp(&b.to))
    });
    reaches
}

/// The river map's palette.
fn palette() -> [[u8; 3]; 256] {
    let mut p = [[0u8; 3]; 256];
    p[LAND as usize] = CREAM;
    p[ICE as usize] = [255, 255, 255];
    for (&k, &blue) in CLASSES.iter().zip(&BLUES) {
        p[k as usize] = blue;
    }
    p[OVERFLOW as usize] = [215, 35, 35];
    p[MISSING as usize] = SEA_COLOR;
    p[WHITE as usize] = [255, 255, 255];
    p[BLACK as usize] = [0, 0, 0];
    p
}

/// The river map, `image.width` wide, and its height and palette: the land
/// cream, land whose biome is ice (`ice`, per terrain cell) white, the sea
/// pale blue, and the rivers of `flow` (the year's flow per terrain cell)
/// drawn over it by class ([`reaches_with`], every pit kept).
pub fn rivers_image(
    world: &World,
    drainage: &Drainage,
    flow: &[f64],
    ice: &[bool],
    threshold: f64,
    image: &ImageArgs,
) -> (Vec<u8>, usize, [[u8; 3]; 256]) {
    rivers_image_with(world, drainage, flow, ice, threshold, image, &|_| true)
}

/// [`rivers_image`], a pit's overflow drawn only where `pit_drawn` of its
/// cell is true ([`reaches_with`]).
pub fn rivers_image_with(
    world: &World,
    drainage: &Drainage,
    flow: &[f64],
    ice: &[bool],
    threshold: f64,
    image: &ImageArgs,
    pit_drawn: &dyn Fn(u32) -> bool,
) -> (Vec<u8>, usize, [[u8; 3]; 256]) {
    let outlet = &drainage.routing.outlet;
    let raster = CellRaster::new(&world.terrain, image.width, false);
    let (w, h) = (raster.width, raster.height);
    let mut pixels = vec![WHITE; w * (h + FOOTER)];
    pixels[..w * h]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| {
            let c = raster.main_cell(i) as usize;
            *p = if outlet[c] {
                MISSING
            } else if ice[c] {
                ICE
            } else {
                LAND
            };
        });
    let reaches = reaches_with(drainage, flow, threshold, pit_drawn);
    for &reach in &reaches {
        draw_reaches(
            &mut pixels[..w * h],
            (w, h),
            world,
            &drainage.routing,
            &[reach],
            (class_color(reach.1), OVERFLOW),
        );
    }
    let red = reaches
        .iter()
        .any(|&(c, _)| drainage.routing.pit_at[c as usize] != NONE);
    legend(&mut pixels, (w, h), threshold, red, (false, false));
    (pixels, h + FOOTER, palette())
}

/// The river map with `lakes`, `image.width` wide, and its height and
/// palette: the land cream, land whose biome is ice (`ice`, per terrain
/// cell) white, the sea pale blue; over it the reaches ([`lake_reaches`]) by
/// class, then the lakes ([`Lakes::drawn`]), open and closed in their
/// colours. The palette holds a lake's colour only if the map does.
pub fn lake_rivers_image(
    world: &World,
    drainage: &Drainage,
    lakes: &Lakes,
    ice: &[bool],
    threshold: f64,
    image: &ImageArgs,
) -> (Vec<u8>, usize, [[u8; 3]; 256]) {
    let outlet = &drainage.routing.outlet;
    let raster = CellRaster::new(&world.terrain, image.width, false);
    let (w, h) = (raster.width, raster.height);
    let mut pixels = vec![WHITE; w * (h + FOOTER)];
    pixels[..w * h]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| {
            let c = raster.main_cell(i) as usize;
            *p = if outlet[c] {
                MISSING
            } else if ice[c] {
                ICE
            } else {
                LAND
            };
        });
    for r in lake_reaches(drainage, lakes, threshold) {
        draw_segment(
            &mut pixels[..w * h],
            (w, h),
            world,
            (r.from, r.to),
            r.width,
            class_color(r.width),
        );
    }
    let shown = paint_lakes(
        &mut pixels,
        &raster,
        &drawn_kinds(lakes),
        (OPEN_LAKE, CLOSED_LAKE),
    );
    legend(&mut pixels, (w, h), threshold, false, shown);
    let mut palette = palette();
    if shown.0 {
        palette[OPEN_LAKE as usize] = OPEN_LAKE_COLOR;
    }
    if shown.1 {
        palette[CLOSED_LAKE as usize] = CLOSED_LAKE_COLOR;
    }
    (pixels, h + FOOTER, palette)
}

/// The river map's legend under its `w × h` map: the title (the threshold,
/// the red only if `red`, the ice), then the key to the classes and to the
/// open and closed lakes the map holds (`lakes`).
fn legend(
    pixels: &mut [u8],
    (w, h): (usize, usize),
    threshold: f64,
    red: bool,
    lakes: (bool, bool),
) {
    let margin = 8;
    let line = 5 * TEXT_SCALE;
    let title = format!(
        "RIVERS FROM {} M3/S{}, ICE WHITE",
        format_value(threshold),
        if red {
            ", RED WHERE THEY OVERFLOW A HOLLOW"
        } else {
            ""
        }
    );
    draw_text(pixels, w, margin, h + 4, &title, TEXT_SCALE, BLACK);
    let key_y = h + 4 + line + 8;
    let mut x = margin;
    for width in 1..=WIDEST {
        let flow = threshold * 10f64.powi(width as i32 - 1);
        let sample_y = key_y + line / 2 - (width as usize - 1) / 2;
        for dx in 0..24 {
            for dy in 0..width as usize {
                let (px, py) = (x + dx, sample_y + dy);
                if px < w && py < h + FOOTER {
                    pixels[py * w + px] = class_color(width);
                }
            }
        }
        x += 28;
        let label = format!("{} M3/S", format_value(flow));
        draw_text(pixels, w, x, key_y, &label, TEXT_SCALE, BLACK);
        x += text_width(&label, TEXT_SCALE) + 16;
    }
    draw_lake_keys(pixels, w, (x, key_y), lakes, (OPEN_LAKE, CLOSED_LAKE));
}

/// Latitude and longitude of a terrain cell's centre, in degrees.
fn lat_lon(world: &World, cell: u32) -> (f64, f64) {
    let (lat, lon) = to_lat_lon(world.terrain.mesh.cell_centers()[cell as usize]);
    (lat.to_degrees(), lon.to_degrees())
}

/// `rivers.csv` of `mouths`.
pub fn rivers_csv(world: &World, mouths: &[RiverMouth]) -> String {
    let mut csv = format!("{RIVERS_HEADER}\n");
    for (k, r) in mouths.iter().enumerate() {
        let (lat, lon) = lat_lon(world, r.mouth);
        let _ = write!(
            csv,
            "{},{},{},{},{},{},{}",
            k + 1,
            r.mouth,
            significant(lat),
            significant(lon),
            significant(r.basin_area / 1e6),
            significant(r.flow),
            r.months_flowing
        );
        for q in r.monthly {
            let _ = write!(csv, ",{}", significant(q));
        }
        csv.push('\n');
    }
    csv
}

/// Whether a pit's cell lies in an open lake: with `lakes`, a pit's overflow
/// was drawn only then (before the lakes were drawn, M3 step 6.3); without,
/// always.
#[cfg(test)]
pub fn pit_drawn(lakes: Option<&Lakes>, cell: u32) -> bool {
    lakes.is_none_or(|l| {
        let p = l.fill.pool_at[cell as usize];
        p != NONE && l.fill.pools[p as usize].full
    })
}

/// `land_rivers.csv`: one row per land cell, `flow` the year's flow out of
/// each cell.
fn write_land_rivers(
    world: &World,
    drainage: &Drainage,
    flow: &[f64],
    runoff: &[f64],
    threshold: f64,
    out: &mut impl Write,
) -> std::io::Result<()> {
    let r2 = world.planet.params().radius.powi(2);
    let areas = &world.terrain.geometry.cell_areas;
    let routing = &drainage.routing;
    writeln!(out, "{LAND_RIVERS_HEADER}")?;
    for c in 0..areas.len() {
        if routing.outlet[c] {
            continue;
        }
        let cell = c as u32;
        let (lat, lon) = lat_lon(world, cell);
        let next = routing
            .downstream(cell)
            .expect("a land cell has a next cell");
        let flow = flow[c];
        writeln!(
            out,
            "{c},{},{},{},{next},{},{},{},{},{}",
            significant(lat),
            significant(lon),
            significant(areas[c] * r2 / 1e6),
            drainage.mouth[c],
            significant(drainage.area[c] / 1e6),
            significant(runoff[c]),
            significant(flow),
            u8::from(flow >= threshold)
        )?;
    }
    Ok(())
}

/// Write `hydro.rivers.png`, `rivers.csv` and `land_rivers.csv` into `dir`,
/// from the flow below `lakes`, or with none `discharge`'s. `runoff` is the
/// published `hydro.runoff` (mm/day per terrain cell); `ice`, per terrain
/// cell, whether its biome is ice.
#[allow(clippy::too_many_arguments)]
pub fn write(
    world: &World,
    drainage: &Drainage,
    discharge: &Discharge,
    lakes: Option<&Lakes>,
    runoff: &[f64],
    ice: &[bool],
    threshold: f64,
    dir: &Path,
    image: &ImageArgs,
) -> Result<(), String> {
    let flow = lakes.map_or(&discharge.annual_flow, |l| &l.annual_flow);
    let (pixels, height, palette) = match lakes {
        None => rivers_image(world, drainage, flow, ice, threshold, image),
        Some(l) => lake_rivers_image(world, drainage, l, ice, threshold, image),
    };
    let path = dir.join("hydro.rivers.png");
    write_png(&path, image.width, height, &pixels, &palette)
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("rivers -> {}", path.display());

    let mouths = river_mouths(drainage, discharge, lakes, threshold);
    let path = dir.join("rivers.csv");
    std::fs::write(&path, rivers_csv(world, &mouths))
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let path = dir.join("land_rivers.csv");
    let file = File::create(&path).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let mut out = BufWriter::new(file);
    write_land_rivers(world, drainage, flow, runoff, threshold, &mut out)
        .and_then(|()| out.flush())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("rivers' tables -> {}, rivers.csv", path.display());
    Ok(())
}

/// The river mouths at `threshold`: [`fms_hydro::lake_river_mouths`] of
/// `lakes`, or with none [`fms_hydro::river_mouths`].
pub fn river_mouths(
    drainage: &Drainage,
    discharge: &Discharge,
    lakes: Option<&Lakes>,
    threshold: f64,
) -> Vec<RiverMouth> {
    match lakes {
        Some(l) => fms_hydro::lake_river_mouths(l, threshold),
        None => fms_hydro::river_mouths(drainage, discharge, threshold),
    }
}

/// `--river-flow`: a positive, finite flow (m³/s).
pub fn parse_flow(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .trim()
        .parse()
        .map_err(|_| format!("`{s}` is not a number"))?;
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err(format!("{v} m3/s is not a positive, finite flow"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_climatology::monthly::MonthlyNormals;
    use fms_hydro::LakeKind;
    use fms_sim::WorldConfig;

    #[test]
    fn the_width_grows_by_one_pixel_each_tenfold() {
        let t = 100.0;
        for (flow, width) in [
            (99.999, 0),
            (100.0, 1),
            (999.0, 1),
            (1000.0, 2),
            (9999.0, 2),
            (1e4, 3),
            (99_999.0, 3),
            (1e5, 4),
            (1e7, 4),
        ] {
            assert_eq!(river_width(flow, t), width, "{flow}");
        }
        assert_eq!(river_width(2.5, 2.5), 1);
        assert_eq!(river_width(25.0, 2.5), 2);
    }

    #[test]
    fn the_flow_option_takes_positive_finite_numbers() {
        assert_eq!(parse_flow("100"), Ok(100.0));
        assert_eq!(parse_flow(" 0.5 "), Ok(0.5));
        for bad in ["0", "-3", "inf", "NaN", "a"] {
            assert!(parse_flow(bad).is_err(), "{bad}");
        }
    }

    /// The continent at small grids with a hollow (its highest cell and that
    /// cell's neighbours sunk to 100 m), routed, and a known runoff.
    fn world_and_rivers() -> (World, Drainage, Discharge) {
        let mut w = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        w.set_idealized_continent();
        let mut elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let top = (0..elevation.len())
            .max_by(|&a, &b| elevation[a].total_cmp(&elevation[b]))
            .unwrap();
        for &c in w.terrain.mesh.cell_neighbors(top as u32) {
            elevation[c as usize] = 100.0;
        }
        elevation[top] = 100.0;
        w.set_elevation(elevation);
        let d = fms_sim::drainage::build(&w);
        let n = w.climate.mesh.n_cells();
        let land = w.fields.read(w.core.terrain.land_fraction).to_vec();
        let mut normals = MonthlyNormals::new(&[fms_sim::RUNOFF], n, 1);
        for m in 0..12 {
            let v: Vec<f64> = (0..n)
                .map(|c| land[c] * (1.0 + 0.1 * (m % 4) as f64))
                .collect();
            normals.add(&[&v]);
            normals.close_month(m);
        }
        let q = fms_sim::discharge::build(&w, &d, &normals).unwrap();
        (w, d, q)
    }

    #[test]
    fn the_river_cells_are_drawn_by_class_and_a_pits_overflow_in_red() {
        let (w, d, q) = world_and_rivers();
        let r = &d.routing;
        let flow = &q.annual_flow;
        assert!(!r.pits.is_empty());
        let pit = r.pits[0].cell as usize;
        // A threshold the pit's flow reaches, and low enough that the
        // largest flow is in the fourth class.
        let largest = flow.iter().copied().fold(0.0, f64::max);
        let threshold = flow[pit].min(largest / 2000.0);
        let drawn = reaches(&d, flow, threshold);
        let expected: Vec<u32> = (0..flow.len() as u32)
            .filter(|&c| !r.outlet[c as usize] && flow[c as usize] >= threshold)
            .collect();
        let mut cells: Vec<u32> = drawn.iter().map(|&(c, _)| c).collect();
        cells.sort_unstable();
        assert_eq!(cells, expected);
        for &(c, width) in &drawn {
            assert_eq!(width, river_width(flow[c as usize], threshold));
        }
        // The order: class by class from the smallest; within a class the
        // rivers, then the overflow reaches; each by increasing flow.
        let is_pit = |c: u32| r.pit_at[c as usize] != fms_hydro::NONE;
        for p in drawn.windows(2) {
            let ((a, wa), (b, wb)) = (p[0], p[1]);
            let key = |c: u32, wd: i64| (wd, is_pit(c));
            assert!(key(a, wa) <= key(b, wb), "{p:?}");
            if key(a, wa) == key(b, wb) {
                let (fa, fb) = (flow[a as usize], flow[b as usize]);
                assert!(fa < fb || (fa == fb && a < b), "{p:?}");
            }
        }
        let classes: std::collections::BTreeSet<i64> = drawn.iter().map(|&(_, wd)| wd).collect();
        assert!(classes.len() >= 3, "{classes:?}");

        // Each class has its own blue, the four apart from one another, the
        // land, the ice and the overflow.
        let p = palette();
        let colors: Vec<[u8; 3]> = (1..=4).map(|wd| p[class_color(wd) as usize]).collect();
        assert_eq!(colors, BLUES);
        let mut all = colors.clone();
        all.extend([p[LAND as usize], p[ICE as usize], p[OVERFLOW as usize]]);
        all.sort_unstable();
        all.dedup();
        assert_eq!(all.len(), 7);
        assert_eq!(p[LAND as usize], CREAM);
        assert_eq!(p[ICE as usize], [255, 255, 255]);

        // Drawn alone, the pit is in red only, a river in its class's blue
        // only; a wider class covers more.
        let (wd, ht) = (512, 256);
        let draw = |reach: (u32, i64)| {
            let mut pixels = vec![255u8; wd * ht];
            draw_reaches(
                &mut pixels,
                (wd, ht),
                &w,
                r,
                &[reach],
                (class_color(reach.1), OVERFLOW),
            );
            pixels
        };
        let pixels = draw((pit as u32, 1));
        assert!(pixels.contains(&OVERFLOW) && !CLASSES.iter().any(|k| pixels.contains(k)));
        let river = drawn.iter().find(|&&(c, _)| !is_pit(c)).unwrap().0;
        for width in 1..=4 {
            let pixels = draw((river, width));
            assert!(pixels.contains(&class_color(width)) && !pixels.contains(&OVERFLOW));
            assert!(
                CLASSES
                    .iter()
                    .filter(|&&k| k != class_color(width))
                    .all(|k| !pixels.contains(k))
            );
        }
        let count = |p: &[u8]| p.iter().filter(|&&v| v != 255).count();
        assert!(count(&draw((river, 3))) > count(&draw((river, 1))));

        // The whole map: the land cream or white, the sea pale blue, and the
        // classes drawn.
        let ice: Vec<bool> = (0..flow.len()).map(|c| c % 2 == 0).collect();
        let image = crate::ImageArgs {
            width: 256,
            range: None,
            out_dir: std::path::PathBuf::new(),
            smooth: false,
            vectors: None,
            no_arrows: false,
            arrow_spacing: 28,
        };
        let (pixels, height, _) = rivers_image(&w, &d, flow, &ice, threshold, &image);
        assert_eq!(height, 128 + FOOTER);
        assert_eq!(pixels.len(), 256 * height);
        let map = &pixels[..256 * 128];
        for k in [LAND, ICE, MISSING, OVERFLOW] {
            assert!(map.contains(&k), "{k}");
        }
        for wd in &classes {
            assert!(map.contains(&class_color(*wd)), "class {wd}");
        }
    }

    /// The continent at small grids with its hollow (as in
    /// `world_and_rivers`), routed, and normals of the runoff, of
    /// precipitation (1 mm/day) and of open water's evaporation
    /// (`evaporation` mm/day): the discharge, the lakes and the normals.
    fn world_and_lakes(evaporation: f64) -> (World, Drainage, Discharge, Lakes, MonthlyNormals) {
        let mut w = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        w.set_idealized_continent();
        let mut elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let top = (0..elevation.len())
            .max_by(|&a, &b| elevation[a].total_cmp(&elevation[b]))
            .unwrap();
        for &c in w.terrain.mesh.cell_neighbors(top as u32) {
            elevation[c as usize] = 100.0;
        }
        elevation[top] = 100.0;
        w.set_elevation(elevation.clone());
        let d = fms_sim::drainage::build(&w);
        let n = w.climate.mesh.n_cells();
        let land = w.fields.read(w.core.terrain.land_fraction).to_vec();
        let names = [
            fms_sim::RUNOFF,
            fms_sim::terrain_climate::PRECIPITATION,
            fms_sim::OPEN_WATER,
        ];
        let mut normals = MonthlyNormals::new(&names, n, 1);
        for m in 0..12 {
            let runoff: Vec<f64> = (0..n)
                .map(|c| land[c] * (1.0 + 0.1 * (m % 4) as f64))
                .collect();
            let rain = vec![1.0; n];
            let open = vec![evaporation; n];
            normals.add(&[&runoff, &rain, &open]);
            normals.close_month(m);
        }
        let q = fms_sim::discharge::build(&w, &d, &normals).unwrap();
        let l = fms_sim::lakes::build(&w, &d, &elevation, &q, &normals).unwrap();
        (w, d, q, l, normals)
    }

    /// The number printed after `after` in `line`, up to the next space.
    fn number_after(line: &str, after: &str) -> f64 {
        line.split(after)
            .nth(1)
            .and_then(|r| r.split([' ', ',', '%']).next())
            .unwrap_or_else(|| panic!("no `{after}` in {line}"))
            .parse()
            .unwrap()
    }

    /// Two numbers agree to the seven significant digits printed.
    fn agrees(printed: f64, value: f64) -> bool {
        (printed - value).abs() <= 1e-6 * value.abs().max(1e-300)
    }

    #[test]
    fn the_summary_reads_the_lakes() {
        for evaporation in [20.0, 1.0] {
            let (w, d, q, l, normals) = world_and_lakes(evaporation);
            let pools = &l.fill.pools;
            assert!(!pools.is_empty());
            let summary =
                crate::drainage::rivers_summary(&w, &d, &q, Some(&l), &normals, 1.0, "the mean")
                    .unwrap();
            let lines: Vec<&str> = summary.lines().collect();
            assert!(lines[0].starts_with("Land runoff, annual mean of the monthly normals: "));
            let line = lines[1];
            assert!(
                line.starts_with("Lakes, from the year's balance of the monthly normals: "),
                "{summary}"
            );
            assert!(!line.contains("-0"), "{line}");
            let (mut open, mut closed) = ((0, 0.0, 0.0), (0, 0.0, 0.0));
            for p in pools {
                let k = if p.full { &mut open } else { &mut closed };
                k.0 += 1;
                k.1 += p.area / 1e6;
                k.2 += p.loss;
            }
            assert_eq!(number_after(line, "normals: ") as usize, open.0);
            assert!(agrees(number_after(line, "open, "), open.1), "{line}");
            let closed_part = line.split("m³/s; ").nth(1).unwrap();
            assert_eq!(
                number_after(&format!(" {closed_part}"), " ") as usize,
                closed.0
            );
            assert!(
                agrees(number_after(closed_part, "closed, "), closed.1),
                "{line}"
            );
            let losses: Vec<f64> = line
                .split(" losing ")
                .skip(1)
                .map(|r| r.split(' ').next().unwrap().parse().unwrap())
                .collect();
            assert!(
                agrees(losses[0], open.2) && agrees(losses[1], closed.2),
                "{line}"
            );
            let dry_part = line.split("m³/s; ").nth(2).unwrap();
            assert_eq!(
                number_after(&format!(" {dry_part}"), " ") as usize,
                l.dry.len()
            );
            let closed_basins: f64 = l
                .basins
                .iter()
                .filter(|b| !matches!(b.end, fms_hydro::End::Sea(_)))
                .map(|b| b.area)
                .sum();
            assert!(
                agrees(number_after(line, "closed basins "), closed_basins / 1e6),
                "{line}"
            );
            let r2 = w.planet.params().radius.powi(2);
            let land: f64 = (0..d.routing.outlet.len())
                .filter(|&c| !d.routing.outlet[c])
                .map(|c| w.terrain.geometry.cell_areas[c] * r2)
                .sum();
            let percent = number_after(line, "km², ");
            assert!(
                (percent - 100.0 * closed_basins / land).abs() <= 0.005,
                "{line}"
            );
            assert_eq!(closed.0 > 0, closed_basins > 0.0);

            // The largest lakes, at their lowest cells.
            assert_eq!(
                lines[2],
                "Largest lakes by area (latitude, longitude: km², open or closed, inflow m³/s, \
                 outflow m³/s):"
            );
            let mut by_area: Vec<usize> = (0..pools.len()).collect();
            by_area.sort_by(|&a, &b| pools[b].area.total_cmp(&pools[a].area).then(a.cmp(&b)));
            let rows: Vec<&str> = lines[3..]
                .iter()
                .copied()
                .take_while(|r| r.starts_with("  "))
                .collect();
            assert_eq!(rows.len(), pools.len().min(5));
            for (row, &p) in rows.iter().zip(&by_area) {
                let pool = &pools[p];
                let (lat, lon) = lat_lon(&w, l.lowest[p]);
                assert!(row.starts_with(&format!("  {lat:.2}, {lon:.2}: ")), "{row}");
                let fields: Vec<&str> = row.split(": ").nth(1).unwrap().split(", ").collect();
                let first = |f: &str| f.split(' ').next().unwrap().parse::<f64>().unwrap();
                assert!(agrees(first(fields[0]), pool.area / 1e6), "{row}");
                assert_eq!(fields[1], if pool.full { "open" } else { "closed" });
                assert!(agrees(first(fields[2]), pool.inflow), "{row}");
                assert_eq!(first(fields[3]) == 0.0, pool.outflow == 0.0, "{row}");
                if pool.outflow > 0.0 {
                    assert!(agrees(first(fields[3]), pool.outflow), "{row}");
                }
            }
            assert!(lines[3 + rows.len()].starts_with("Rivers, a yearly mean flow"));
            let kinds: Vec<LakeKind> = (0..pools.len()).map(|p| l.kind(p)).collect();
            eprintln!("evaporation {evaporation} mm/day: {kinds:?}\n{summary}");
        }

        // Without lakes, one line says so.
        let (w, d, q, _, normals) = world_and_lakes(1.0);
        let summary =
            crate::drainage::rivers_summary(&w, &d, &q, None, &normals, 1.0, "the mean").unwrap();
        assert_eq!(
            summary.lines().nth(1).unwrap(),
            "Lakes: not worked out (--no-lakes); every hollow is full and overflowing"
        );
    }

    #[test]
    fn a_closed_lake_takes_its_basin_out_of_the_mouths_flows() {
        let (_, d, q, l, _) = world_and_lakes(20.0);
        let closed: Vec<usize> = (0..l.fill.pools.len())
            .filter(|&p| l.kind(p) == LakeKind::Closed)
            .collect();
        assert!(!closed.is_empty() && closed.len() == l.fill.pools.len());
        let tiny = f64::MIN_POSITIVE;
        let ours = fms_hydro::lake_river_mouths(&l, tiny);
        let theirs = fms_hydro::river_mouths(&d, &q, tiny);
        // What each closed basin holds back, from the mouth step 5 sends it
        // to.
        let n = d.routing.outlet.len();
        let mut held = vec![(0.0, 0.0); n];
        for c in 0..n {
            if let Some(fms_hydro::End::Lake(_)) = l.end[c] {
                let m = d.mouth[c] as usize;
                held[m].0 += q.annual_runoff[c];
                held[m].1 += w_area(&d, c);
            }
        }
        assert!(held.iter().any(|h| h.0 > 0.0));
        let total: f64 = q.annual_runoff.iter().sum();
        for t in &theirs {
            let (flow, area) = held[t.mouth as usize];
            let want_flow = t.flow - flow;
            match ours.iter().find(|o| o.mouth == t.mouth) {
                Some(o) => {
                    assert!((o.flow - want_flow).abs() <= 1e-9 * total, "{}", t.mouth);
                    assert!((o.basin_area - (t.basin_area - area)).abs() <= 1e-9 * t.basin_area);
                }
                None => assert!(want_flow.abs() <= 1e-9 * total, "{}", t.mouth),
            }
        }
        let carried: f64 = ours.iter().map(|o| o.flow).sum();
        let lost: f64 = l.fill.pools.iter().map(|p| p.loss).sum();
        assert!((carried + lost - total).abs() <= 1e-9 * total);
    }

    /// A terrain cell's area as the network's areas give it.
    fn w_area(d: &Drainage, c: usize) -> f64 {
        // A land cell's drainage area less its upstream cells' is its own.
        let r = &d.routing;
        let upstream: f64 = (0..r.outlet.len())
            .filter(|&k| !r.outlet[k] && r.downstream(k as u32) == Some(c as u32))
            .map(|k| d.area[k])
            .sum();
        d.area[c] - upstream
    }

    #[test]
    fn a_pits_overflow_is_drawn_only_out_of_an_open_lake() {
        let image = crate::ImageArgs {
            width: 256,
            range: None,
            out_dir: std::path::PathBuf::new(),
            smooth: false,
            vectors: None,
            no_arrows: false,
            arrow_spacing: 28,
        };
        for (evaporation, open) in [(20.0, false), (1.0, true)] {
            let (w, d, _, l, _) = world_and_lakes(evaporation);
            let r = &d.routing;
            let flow = &l.annual_flow;
            let pits: Vec<u32> = r.pits.iter().map(|p| p.cell).collect();
            let threshold = pits
                .iter()
                .map(|&c| flow[c as usize])
                .fold(f64::INFINITY, f64::min);
            assert!(threshold > 0.0);
            for &c in &pits {
                assert_eq!(pit_drawn(Some(&l), c), open, "pit {c}");
                assert!(pit_drawn(None, c));
            }
            let drawn = reaches_with(&d, flow, threshold, &|c| pit_drawn(Some(&l), c));
            let all = reaches(&d, flow, threshold);
            for &c in &pits {
                assert_eq!(drawn.iter().any(|&(k, _)| k == c), open, "pit {c}");
                assert!(all.iter().any(|&(k, _)| k == c), "pit {c}");
            }
            let rivers: Vec<_> = all
                .iter()
                .filter(|&&(k, _)| r.pit_at[k as usize] == NONE)
                .copied()
                .collect();
            let kept: Vec<_> = drawn
                .iter()
                .filter(|&&(k, _)| r.pit_at[k as usize] == NONE)
                .copied()
                .collect();
            assert_eq!(rivers, kept);
            let ice = vec![false; flow.len()];
            let (pixels, _, _) = rivers_image_with(&w, &d, flow, &ice, threshold, &image, &|c| {
                pit_drawn(Some(&l), c)
            });
            assert_eq!(pixels[..256 * 128].contains(&OVERFLOW), open);
        }
    }

    /// The FNV-1a hash of an image's height, pixels and palette.
    fn image_hash((pixels, height, palette): &(Vec<u8>, usize, [[u8; 3]; 256])) -> u64 {
        let bytes = (*height as u64)
            .to_le_bytes()
            .into_iter()
            .chain(pixels.iter().copied())
            .chain(palette.iter().flatten().copied());
        bytes.fold(0xcbf2_9ce4_8422_2325, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
        })
    }

    #[test]
    fn with_a_pits_overflow_drawn_the_map_without_lakes_is_as_before() {
        // The map of `world_and_rivers` without lakes, every pit's overflow
        // drawn, hashed as `rivers_image` drew it before the lakes were drawn
        // (M3 step 6.4): its legend keys the red it holds.
        let (w, d, q) = world_and_rivers();
        let flow = &q.annual_flow;
        let pit = d.routing.pits[0].cell as usize;
        let largest = flow.iter().copied().fold(0.0, f64::max);
        let threshold = flow[pit].min(largest / 2000.0);
        let ice: Vec<bool> = (0..flow.len()).map(|c| c % 3 == 0).collect();
        let image = crate::ImageArgs {
            width: 256,
            range: None,
            out_dir: std::path::PathBuf::new(),
            smooth: false,
            vectors: None,
            no_arrows: false,
            arrow_spacing: 28,
        };
        let drawn = rivers_image(&w, &d, flow, &ice, threshold, &image);
        assert!(drawn.0[..256 * 128].contains(&OVERFLOW));
        const PINNED: u64 = 0xd779_8aeb_1727_98ba;
        let hash = image_hash(&drawn);
        assert_eq!(hash, PINNED, "the map hashes to {hash:#018x}");
    }

    fn image_args(width: usize) -> crate::ImageArgs {
        crate::ImageArgs {
            width,
            range: None,
            out_dir: std::path::PathBuf::new(),
            smooth: false,
            vectors: None,
            no_arrows: false,
            arrow_spacing: 28,
        }
    }

    #[test]
    fn the_river_maps_palette_keeps_the_lakes_apart() {
        let mut p = palette();
        assert_eq!(p[OPEN_LAKE as usize], [0, 0, 0]);
        assert_eq!(p[CLOSED_LAKE as usize], [0, 0, 0]);
        p[OPEN_LAKE as usize] = OPEN_LAKE_COLOR;
        p[CLOSED_LAKE as usize] = CLOSED_LAKE_COLOR;
        let all: Vec<[u8; 3]> = [LAND, ICE, OVERFLOW, OPEN_LAKE, CLOSED_LAKE, MISSING]
            .iter()
            .chain(&CLASSES)
            .map(|&k| p[k as usize])
            .collect();
        let mut distinct = all.clone();
        distinct.sort_unstable();
        distinct.dedup();
        assert_eq!(distinct.len(), all.len());
        // The lakes' colours lie well apart from every other.
        for lake in [OPEN_LAKE_COLOR, CLOSED_LAKE_COLOR] {
            for &b in all.iter().filter(|&&b| b != lake) {
                let d: i32 = (0..3)
                    .map(|k| (i32::from(lake[k]) - i32::from(b[k])).pow(2))
                    .sum();
                assert!(d >= 60 * 60, "{lake:?} and {b:?}");
            }
        }
    }

    #[test]
    fn the_lakes_lie_over_the_rivers_and_an_open_lake_spills_from_its_exit() {
        use crate::lakes::test_worlds::{RUNOFF, Spot, lake_world};
        let lw = lake_world(&[Spot::Open, Spot::Closed, Spot::Tiny, Spot::Pan], true);
        let (w, d, l) = (&lw.world, &lw.drainage, &lw.lakes);
        let r = &d.routing;
        let flow = &l.annual_flow;
        let n = flow.len();
        let ice: Vec<bool> = (0..n).map(|c| c % 5 == 0).collect();
        let image = image_args(1024);
        let raster = CellRaster::new(&w.terrain, 1024, false);
        let (wd, ht) = (raster.width, raster.height);
        let kinds = crate::lakes::drawn_kinds(l);
        let mut outflows: Vec<f64> = l
            .fill
            .pools
            .iter()
            .filter(|p| p.full)
            .map(|p| p.outflow)
            .collect();
        outflows.sort_by(f64::total_cmp);
        assert_eq!(outflows, [60.0, 120.0]);
        // Under every open lake's outflow, between them, above both.
        for threshold in [3.0 * RUNOFF, 90.0, 1000.0] {
            let reaches = lake_reaches(d, l, threshold);
            // The rivers: every land cell of that flow that is no drawn lake
            // cell and no pit, once, to its downstream cell.
            let mut from: Vec<u32> = reaches
                .iter()
                .filter(|x| !x.outflow)
                .map(|x| x.from)
                .collect();
            from.sort_unstable();
            let want: Vec<u32> = (0..n as u32)
                .filter(|&c| {
                    let i = c as usize;
                    !r.outlet[i]
                        && flow[i] >= threshold
                        && r.pit_at[i] == NONE
                        && kinds[i].is_none()
                })
                .collect();
            assert_eq!(from, want);
            for x in reaches.iter().filter(|x| !x.outflow) {
                assert!(l.drawn(x.from).is_none() && r.pit_at[x.from as usize] == NONE);
                assert_eq!(Some(x.to), r.downstream(x.from));
                assert_eq!(
                    (x.flow, x.width),
                    (flow[x.from as usize], river_width(x.flow, threshold))
                );
            }
            // An open lake's outflow, from its exit to its into, exactly
            // when it is a river.
            for (p, pool) in l.fill.pools.iter().enumerate() {
                let theirs: Vec<&Reach> = reaches
                    .iter()
                    .filter(|x| x.outflow && x.to == pool.into)
                    .collect();
                if pool.full && pool.outflow >= threshold {
                    assert_eq!(theirs.len(), 1, "lake {p}");
                    let exit = l.exit(r, p).unwrap();
                    assert_eq!((theirs[0].from, theirs[0].flow), (exit, pool.outflow));
                    assert_eq!(theirs[0].width, river_width(pool.outflow, threshold));
                    // Here the exits are sills, above the water.
                    assert_eq!(l.drawn(exit), None);
                } else {
                    assert!(theirs.is_empty(), "lake {p}");
                }
            }
            // The order: class by class, the smallest flow first.
            for pair in reaches.windows(2) {
                let (a, b) = (&pair[0], &pair[1]);
                assert!((a.width, a.flow) <= (b.width, b.flow), "{pair:?}");
            }

            // The map: no red; every lake on top, in its kind's colour, at
            // its cells' centres too; the legend keys both kinds.
            let (pixels, height, p) = lake_rivers_image(w, d, l, &ice, threshold, &image);
            assert_eq!(height, ht + FOOTER);
            let map = &pixels[..wd * ht];
            assert!(!pixels.contains(&OVERFLOW));
            let color = |k: LakeKind| {
                if k == LakeKind::Open {
                    OPEN_LAKE
                } else {
                    CLOSED_LAKE
                }
            };
            for (i, &px) in map.iter().enumerate() {
                if let Some(k) = kinds[raster.main_cell(i) as usize] {
                    assert_eq!(px, color(k), "pixel {i}");
                }
            }
            let mut centres = 0;
            for c in (0..n as u32).filter(|&c| kinds[c as usize].is_some()) {
                let (x, y) = crate::drainage::map_point(w, c, (wd, ht));
                let i = y.floor() as usize * wd + x.floor() as usize;
                assert_eq!(raster.main_cell(i), c);
                assert_eq!(map[i], color(kinds[c as usize].unwrap()), "cell {c}");
                centres += 1;
            }
            assert_eq!(centres, 7 + 3 + 1 + 1);
            let legend = &pixels[wd * ht..];
            assert!(legend.contains(&OPEN_LAKE) && legend.contains(&CLOSED_LAKE));
            assert_eq!(
                (p[OPEN_LAKE as usize], p[CLOSED_LAKE as usize]),
                (OPEN_LAKE_COLOR, CLOSED_LAKE_COLOR)
            );
            // The rivers are drawn: the classes of the reaches are there.
            for x in &reaches {
                assert!(map.contains(&class_color(x.width)), "{x:?}");
            }
        }

        // A world of closed lakes alone keys and colours no open one, and
        // the reverse.
        for (spot, holds, lacks) in [
            (Spot::Closed, CLOSED_LAKE, OPEN_LAKE),
            (Spot::Open, OPEN_LAKE, CLOSED_LAKE),
        ] {
            let lw = lake_world(&[spot], false);
            let ice = vec![false; lw.lakes.annual_flow.len()];
            let (pixels, _, p) =
                lake_rivers_image(&lw.world, &lw.drainage, &lw.lakes, &ice, RUNOFF, &image);
            assert!(pixels[wd * ht..].contains(&holds) && !pixels.contains(&lacks));
            assert_eq!(p[lacks as usize], [0, 0, 0]);
        }
    }

    #[test]
    fn with_no_pit_the_map_with_lakes_is_the_map_without() {
        use crate::lakes::test_worlds::{RUNOFF, lake_world};
        // The continent as it is has no pit: no lake, and the same map, byte
        // for byte, palette included.
        let lw = lake_world(&[], false);
        assert!(lw.drainage.routing.pits.is_empty());
        let (w, d, l) = (&lw.world, &lw.drainage, &lw.lakes);
        let flow = &lw.discharge.annual_flow;
        let largest = flow.iter().copied().fold(0.0, f64::max);
        let ice: Vec<bool> = (0..flow.len()).map(|c| c % 3 == 0).collect();
        let image = image_args(512);
        for threshold in [RUNOFF, largest / 2000.0, largest / 2.0] {
            let with = lake_rivers_image(w, d, l, &ice, threshold, &image);
            let without = rivers_image(w, d, flow, &ice, threshold, &image);
            assert!(with == without, "threshold {threshold}");
            assert!(with.0[..512 * 256].iter().any(|k| CLASSES.contains(k)));
        }
    }
}
