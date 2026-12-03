//! A run's rivers, extracted from its discharge ([`fms_hydro::Discharge`]):
//! a land cell is river where its yearly mean flow is at least
//! `--river-flow` (m³/s, 100 by default), the same threshold on every world.
//!
//! Written with the run's other terrain-grid products:
//!
//! - `hydro.rivers.png`: the land coloured by `hydro.runoff` (mm/day, from 0
//!   to the land's largest, or `--range`), the sea in the class maps' pale
//!   blue, and over it the rivers ([`reaches`]): for every river cell a
//!   segment from its centre to its downstream cell's centre, and for a pit
//!   whose flow is a river its overflow along its path in red. A line is 1
//!   pixel wide from the threshold, 2 from ten times it, 3 from a hundred
//!   times and 4 from a thousand times ([`river_width`]). The legend gives
//!   the runoff's scale and a key to the widths in m³/s.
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

use fms_fields::ColorScale;
use fms_grid::coords::to_lat_lon;
use fms_hydro::{Discharge, Drainage, RiverMouth};
use fms_sim::World;
use rayon::prelude::*;

use crate::ImageArgs;
use crate::climate_outputs::significant;
use crate::climate_products::SEA_COLOR;
use crate::colormap::{BLACK, Colormap, LEVELS, MISSING, WHITE};
use crate::drainage::draw_reaches;
use crate::font::{draw_text, text_width};
use crate::render::{CellRaster, format_value, write_png};

/// The header of `rivers.csv`.
pub const RIVERS_HEADER: &str = "river,mouth,latitude_deg,longitude_deg,basin_area_km2,\
     discharge_m3s,months_flowing,m01,m02,m03,m04,m05,m06,m07,m08,m09,m10,m11,m12";
/// The header of `land_rivers.csv`.
pub const LAND_RIVERS_HEADER: &str = "cell,latitude_deg,longitude_deg,area_km2,downstream,\
     mouth,drainage_area_km2,runoff_mm_day,discharge_m3s,river";

/// Palette entries of the runoff's ramp: `0..RAMP_LEVELS`.
const RAMP_LEVELS: usize = 250;
/// Palette index of the rivers.
const RIVER: u8 = 250;
/// Palette index of a pit's overflow.
const OVERFLOW: u8 = 251;
/// Height of the legend below the map: the title, the runoff's bar and the
/// key to the widths (pixels).
pub const FOOTER: usize = 64;
const TEXT_SCALE: usize = 2;
/// The widest line, at a thousand times the threshold and more (pixels).
const WIDEST: i64 = 4;

/// The width of a river's line (pixels) for its yearly flow: 1 from the
/// threshold, 2 from ten times it, 3 from a hundred times, 4 from a thousand
/// times; 0 below the threshold (no river).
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

/// The reaches to draw: every land cell whose year's flow is at least
/// `threshold`, with its width ([`river_width`]), the smallest flow first
/// (equal flows by the lower cell) so the largest lie on top. A pit among
/// them is drawn as its overflow ([`draw_reaches`]).
pub fn reaches(drainage: &Drainage, discharge: &Discharge, threshold: f64) -> Vec<(u32, i64)> {
    let outlet = &drainage.routing.outlet;
    let flow = &discharge.annual_flow;
    let mut cells: Vec<u32> = (0..flow.len() as u32)
        .filter(|&c| !outlet[c as usize] && flow[c as usize] >= threshold)
        .collect();
    cells.sort_by(|&a, &b| {
        flow[a as usize]
            .total_cmp(&flow[b as usize])
            .then(a.cmp(&b))
    });
    cells
        .into_iter()
        .map(|c| (c, river_width(flow[c as usize], threshold)))
        .collect()
}

/// The river map's palette: the runoff's ramp (the scale's colours), the
/// rivers blue, the overflow red, the sea ([`MISSING`]) as on the class maps.
fn palette(colormap: &Colormap) -> [[u8; 3]; 256] {
    let mut p = [[0u8; 3]; 256];
    let source = colormap.palette();
    for (i, entry) in p.iter_mut().take(RAMP_LEVELS).enumerate() {
        let j = (i as f64 * (LEVELS - 1) as f64 / (RAMP_LEVELS - 1) as f64).round() as usize;
        *entry = source[j];
    }
    p[RIVER as usize] = [20, 60, 210];
    p[OVERFLOW as usize] = [215, 35, 35];
    p[MISSING as usize] = SEA_COLOR;
    p[WHITE as usize] = [255, 255, 255];
    p[BLACK as usize] = [0, 0, 0];
    p
}

/// The river map, `image.width` wide, and its height: `runoff` (mm/day per
/// terrain cell) on land, the rivers over it.
pub fn rivers_image(
    world: &World,
    drainage: &Drainage,
    discharge: &Discharge,
    runoff: &[f64],
    threshold: f64,
    image: &ImageArgs,
) -> (Vec<u8>, usize, [[u8; 3]; 256]) {
    let outlet = &drainage.routing.outlet;
    let raster = CellRaster::new(&world.terrain, image.width, false);
    let (w, h) = (raster.width, raster.height);
    let largest = (0..runoff.len())
        .filter(|&c| !outlet[c])
        .map(|c| runoff[c])
        .fold(0.0, f64::max);
    let (min, max) = image
        .range
        .unwrap_or((0.0, if largest > 0.0 { largest } else { 1.0 }));
    let colormap = Colormap::new(ColorScale::Moisture, min, max);
    let index = |v: f64| -> u8 {
        let t = if max > min {
            (v - min) / (max - min)
        } else {
            0.5
        };
        (t.clamp(0.0, 1.0) * (RAMP_LEVELS - 1) as f64).round() as u8
    };
    let mut pixels = vec![WHITE; w * (h + FOOTER)];
    pixels[..w * h]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| {
            let c = raster.main_cell(i) as usize;
            *p = if outlet[c] { MISSING } else { index(runoff[c]) };
        });
    draw_reaches(
        &mut pixels[..w * h],
        (w, h),
        world,
        &drainage.routing,
        &reaches(drainage, discharge, threshold),
        (RIVER, OVERFLOW),
    );

    // The legend: the title, the runoff's bar, the key to the widths.
    let margin = 8;
    let line = 5 * TEXT_SCALE;
    let title = format!(
        "HYDRO.RUNOFF (MM/DAY). RIVERS FROM {} M3/S, RED WHERE THEY OVERFLOW A HOLLOW",
        format_value(threshold)
    );
    draw_text(&mut pixels, w, margin, h + 4, &title, TEXT_SCALE, BLACK);
    let bar_top = h + 4 + line + 4;
    let bar_h = 8;
    let (min_s, max_s) = (format_value(min), format_value(max));
    let label_w = text_width(&min_s, TEXT_SCALE).max(text_width(&max_s, TEXT_SCALE));
    let bar_x0 = margin + label_w + 6;
    let bar_x1 = w
        .saturating_sub(margin + label_w + 6)
        .max(bar_x0 + 1)
        .min(w);
    let bar_x0 = bar_x0.min(bar_x1);
    for x in bar_x0..bar_x1 {
        let t = (x - bar_x0) as f64 / (bar_x1 - bar_x0 - 1).max(1) as f64;
        let i = (t * (RAMP_LEVELS - 1) as f64).round() as u8;
        for y in bar_top..bar_top + bar_h {
            pixels[y * w + x] = i;
        }
    }
    let label_y = bar_top + bar_h / 2 - line / 2;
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
    // The key: a short line of each width, labelled with the flow it starts at.
    let key_y = bar_top + bar_h + 6;
    let mut x = margin;
    draw_text(&mut pixels, w, x, key_y, "WIDTH:", TEXT_SCALE, BLACK);
    x += text_width("WIDTH: ", TEXT_SCALE);
    for k in 0..WIDEST {
        let flow = threshold * 10f64.powi(k as i32);
        let sample_y = key_y + line / 2;
        for dx in 0..24 {
            for dy in 0..=k {
                let (px, py) = (x + dx, sample_y + dy as usize);
                if px < w && py < h + FOOTER {
                    pixels[py * w + px] = RIVER;
                }
            }
        }
        x += 28;
        let label = format!("{} M3/S", format_value(flow));
        draw_text(&mut pixels, w, x, key_y, &label, TEXT_SCALE, BLACK);
        x += text_width(&label, TEXT_SCALE) + 16;
    }
    (pixels, h + FOOTER, palette(&colormap))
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
/// `runoff` is the published `hydro.runoff` (mm/day per terrain cell).
pub fn write(
    world: &World,
    drainage: &Drainage,
    discharge: &Discharge,
    runoff: &[f64],
    threshold: f64,
    dir: &Path,
    image: &ImageArgs,
) -> Result<(), String> {
    let (pixels, height, palette) =
        rivers_image(world, drainage, discharge, runoff, threshold, image);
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
    fn the_river_cells_are_drawn_and_a_pits_overflow_in_its_own_colour() {
        let (w, d, q) = world_and_rivers();
        let r = &d.routing;
        assert!(!r.pits.is_empty());
        let pit = r.pits[0].cell as usize;
        // A threshold the pit's flow reaches.
        let threshold = q.annual_flow[pit] / 3.0;
        let drawn = reaches(&d, &q, threshold);
        let expected: Vec<u32> = (0..q.annual_flow.len() as u32)
            .filter(|&c| !r.outlet[c as usize] && q.annual_flow[c as usize] >= threshold)
            .collect();
        let mut cells: Vec<u32> = drawn.iter().map(|&(c, _)| c).collect();
        assert!(cells.windows(2).all(|p| {
            let (a, b) = (q.annual_flow[p[0] as usize], q.annual_flow[p[1] as usize]);
            a < b || (a == b && p[0] < p[1])
        }));
        cells.sort_unstable();
        assert_eq!(cells, expected);
        assert!(drawn.contains(&(pit as u32, 1)));
        for &(c, width) in &drawn {
            assert_eq!(width, river_width(q.annual_flow[c as usize], threshold));
        }
        // Drawn alone, the pit is its overflow's colour only, the others the
        // rivers' only.
        let (wd, ht) = (512, 256);
        let draw = |reach: (u32, i64)| {
            let mut pixels = vec![0u8; wd * ht];
            draw_reaches(&mut pixels, (wd, ht), &w, r, &[reach], (RIVER, OVERFLOW));
            pixels
        };
        let pixels = draw((pit as u32, 1));
        assert!(pixels.contains(&OVERFLOW) && !pixels.contains(&RIVER));
        let other = drawn.iter().find(|&&(c, _)| c as usize != pit).unwrap();
        let pixels = draw(*other);
        assert!(pixels.contains(&RIVER) && !pixels.contains(&OVERFLOW));
        // A wider line covers more.
        let count = |p: &[u8]| p.iter().filter(|&&v| v != 0).count();
        assert!(count(&draw((other.0, 3))) > count(&draw((other.0, 1))));
    }
}
