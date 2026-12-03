//! A run's rivers, extracted from its discharge ([`fms_hydro::Discharge`]):
//! a land cell is river where its yearly mean flow is at least
//! `--river-flow` (m³/s, 100 by default), the same threshold on every world.
//!
//! Written with the run's other terrain-grid products:
//!
//! - `hydro.rivers.png`: the land a pale cream, land whose biome is ice
//!   white, the sea in the class maps' pale blue, and over it the rivers
//!   ([`reaches`]): for every river cell a segment from its centre to its
//!   downstream cell's centre, and for a pit whose flow is a river its
//!   overflow along its path in red. Rivers come in four classes of yearly
//!   flow ([`river_width`]): from the threshold 1 pixel wide and light blue,
//!   from ten times it 2 pixels and mid blue, from a hundred times 3 pixels
//!   and dark blue, from a thousand times 4 pixels and the darkest blue. They
//!   are drawn class by class from the smallest, each class's overflow
//!   reaches after its rivers, so the larger lie on top. The legend gives the
//!   threshold and a key to the four classes in m³/s.
//! - `rivers.csv`: one row per river mouth ([`fms_hydro::river_mouths`]), the
//!   largest first ([`RIVERS_HEADER`]): `m01` to `m12` are the mouth's flow
//!   each month, `m01` the month that begins at the March equinox.
//! - `land_rivers.csv`: one row per land cell ([`LAND_RIVERS_HEADER`]):
//!   `downstream` the next cell (a pit's target), `runoff_mm_day` the
//!   published `hydro.runoff`, `discharge_m3s` the year's flow out of the
//!   cell, `river` 1 or 0.
//!
//! Numbers in the tables have seven significant digits ([`significant`]).

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use fms_grid::coords::to_lat_lon;
use fms_hydro::{Discharge, Drainage, RiverMouth};
use fms_sim::World;
use rayon::prelude::*;

use crate::ImageArgs;
use crate::climate_outputs::significant;
use crate::climate_products::SEA_COLOR;
use crate::colormap::{BLACK, MISSING, WHITE};
use crate::drainage::draw_reaches;
use crate::font::{draw_text, text_width};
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

/// The reaches to draw, in the order they are drawn: every land cell whose
/// year's flow (`flow`, per terrain cell) is at least `threshold`, with its
/// width ([`river_width`]). Class by class from the smallest; within a class
/// the rivers first and then the pits' overflow reaches, each the smallest
/// flow first (equal flows by the lower cell), so the larger lie on top.
pub fn reaches(drainage: &Drainage, flow: &[f64], threshold: f64) -> Vec<(u32, i64)> {
    let routing = &drainage.routing;
    let mut cells: Vec<(u32, i64)> = (0..flow.len() as u32)
        .filter(|&c| !routing.outlet[c as usize] && flow[c as usize] >= threshold)
        .map(|c| (c, river_width(flow[c as usize], threshold)))
        .collect();
    let pit = |c: u32| routing.pit_at[c as usize] != fms_hydro::NONE;
    cells.sort_by(|&(a, wa), &(b, wb)| {
        wa.cmp(&wb)
            .then(pit(a).cmp(&pit(b)))
            .then(flow[a as usize].total_cmp(&flow[b as usize]))
            .then(a.cmp(&b))
    });
    cells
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
/// drawn over it by class ([`reaches`]).
pub fn rivers_image(
    world: &World,
    drainage: &Drainage,
    flow: &[f64],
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
    for reach in reaches(drainage, flow, threshold) {
        draw_reaches(
            &mut pixels[..w * h],
            (w, h),
            world,
            &drainage.routing,
            &[reach],
            (class_color(reach.1), OVERFLOW),
        );
    }

    // The legend: the title, then the key to the classes.
    let margin = 8;
    let line = 5 * TEXT_SCALE;
    let title = format!(
        "RIVERS FROM {} M3/S, RED WHERE THEY OVERFLOW A HOLLOW, ICE WHITE",
        format_value(threshold)
    );
    draw_text(&mut pixels, w, margin, h + 4, &title, TEXT_SCALE, BLACK);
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
        draw_text(&mut pixels, w, x, key_y, &label, TEXT_SCALE, BLACK);
        x += text_width(&label, TEXT_SCALE) + 16;
    }
    (pixels, h + FOOTER, palette())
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

/// `land_rivers.csv`: one row per land cell.
fn write_land_rivers(
    world: &World,
    drainage: &Drainage,
    discharge: &Discharge,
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
        let flow = discharge.annual_flow[c];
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

/// Write `hydro.rivers.png`, `rivers.csv` and `land_rivers.csv` into `dir`.
/// `runoff` is the published `hydro.runoff` (mm/day per terrain cell);
/// `ice`, per terrain cell, whether its biome is ice.
#[allow(clippy::too_many_arguments)]
pub fn write(
    world: &World,
    drainage: &Drainage,
    discharge: &Discharge,
    runoff: &[f64],
    ice: &[bool],
    threshold: f64,
    dir: &Path,
    image: &ImageArgs,
) -> Result<(), String> {
    let (pixels, height, palette) = rivers_image(
        world,
        drainage,
        &discharge.annual_flow,
        ice,
        threshold,
        image,
    );
    let path = dir.join("hydro.rivers.png");
    write_png(&path, image.width, height, &pixels, &palette)
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("rivers -> {}", path.display());

    let mouths = fms_hydro::river_mouths(drainage, discharge, threshold);
    let path = dir.join("rivers.csv");
    std::fs::write(&path, rivers_csv(world, &mouths))
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let path = dir.join("land_rivers.csv");
    let file = File::create(&path).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let mut out = BufWriter::new(file);
    write_land_rivers(world, drainage, discharge, runoff, threshold, &mut out)
        .and_then(|()| out.flush())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("rivers' tables -> {}, rivers.csv", path.display());
    Ok(())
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
}
