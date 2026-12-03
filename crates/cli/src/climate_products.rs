//! The terrain-grid climate's products, written once at the end of a climate
//! run ([`write()`]): maps of the annual mean temperature and precipitation and
//! of the Köppen–Geiger classes and the biomes, `koppen.csv`, `biomes.csv`,
//! `land_climate.csv` and the summary's lines comparing the two grids.
//!
//! - `climate.temperature.png`, `climate.precipitation.png`: the published
//!   fields through the run's own map code.
//! - `climate.koppen.png`: each land cell in its class's colour
//!   ([`Koppen::color`]), the sea in [`SEA_COLOR`]. The legend has one row per
//!   group (A to E, a row wrapping where the image is narrow), each class a
//!   swatch beside its code; the sea's swatch ends the last row. The bitmap
//!   font has no lower case, so the codes are printed in capitals ("BWH" is
//!   BWh).
//! - `climate.biome.png`: each land cell in its biome's colour
//!   ([`Biome::color`]), the sea in [`SEA_COLOR`]. The legend has each
//!   biome's swatch beside its name in capitals, in [`Biome::ALL`]'s order,
//!   then the sea's, in columns as wide as the longest name, wrapping as the
//!   width needs.
//! - `koppen.csv`: `class,code,name,group,land_share,area_km2`, the thirty
//!   classes in [`Koppen::ALL`]'s order.
//! - `biomes.csv`: `biome,key,name,land_share,area_km2`, the twelve biomes in
//!   [`Biome::ALL`]'s order.
//! - `land_climate.csv`: one row per land terrain cell ([`LAND_CLIMATE_HEADER`],
//!   [`write_land_climate`]), annual means and the warmest and coldest month,
//!   then the moisture index and the biome ([`LAND_CLIMATE_BIOME_COLUMNS`]).
//!
//! Numbers in the files have seven significant digits
//! ([`significant`]).

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use fms_climatology::biome::Biome;
use fms_climatology::koppen::{Group, Koppen};
use fms_climatology::monthly::MonthlyNormals;
use fms_grid::coords::to_lat_lon;
use fms_sim::terrain_climate::{ClimateFields, PRECIPITATION, TEMPERATURE, TerrainClimate};
use fms_sim::{Grid, World};
use rayon::prelude::*;

use crate::ImageArgs;
use crate::climate_outputs::significant;
use crate::colormap::{BLACK, WHITE};
use crate::font::{draw_text, text_width};
use crate::layered_run::write_map;
use crate::render::{CellRaster, write_png};

/// The sea's colour on the Köppen and biome maps.
pub const SEA_COLOR: [u8; 3] = [205, 220, 235];

/// The header of `land_climate.csv`.
pub const LAND_CLIMATE_HEADER: &str = "cell,latitude_deg,longitude_deg,area_km2,height_m,\
     temperature_k,precipitation_mm_day,warmest_month_k,coldest_month_k,koppen";

/// The columns `land_climate.csv` adds after [`LAND_CLIMATE_HEADER`]'s when
/// it has the biomes ([`BiomeColumns`]).
pub const LAND_CLIMATE_BIOME_COLUMNS: &str = "moisture,biome";

/// What the summary compares the terrain grid's climate against: annual
/// means per climate cell, from the same normals.
#[derive(Clone, Debug, PartialEq)]
pub struct ClimateGridMeans {
    /// Annual mean surface air temperature (K), or the normals' other
    /// temperature the terrain-grid climate reads
    /// ([`ClimateGridMeans::with_temperature`]).
    pub temperature: Vec<f64>,
    /// Annual mean precipitation (mm day⁻¹).
    pub precipitation: Vec<f64>,
    /// What the summary calls the temperature over the land: "Land surface
    /// air temperature", or the other temperature's name.
    pub temperature_label: &'static str,
}

impl ClimateGridMeans {
    /// The annual means of the normals' surface air temperature and
    /// precipitation; an error (a sentence) if they lack either or are not
    /// complete.
    pub fn new(normals: &MonthlyNormals) -> Result<Self, String> {
        Self::with_temperature(normals, TEMPERATURE, "Land surface air temperature")
    }

    /// As [`ClimateGridMeans::new`] with the normals' temperature `field`
    /// (the one the terrain-grid climate reads), which the summary calls
    /// `label` over the land.
    pub fn with_temperature(
        normals: &MonthlyNormals,
        field: &str,
        label: &'static str,
    ) -> Result<Self, String> {
        let annual = |name: &str| {
            let field = normals
                .field(name)
                .ok_or_else(|| format!("the monthly normals lack the field {name}"))?;
            normals
                .normals(field)
                .map(|months| TerrainClimate::annual(&months))
                .ok_or_else(|| format!("the monthly normals of {name} are not complete"))
        };
        Ok(Self {
            temperature: annual(field)?,
            precipitation: annual(PRECIPITATION)?,
            temperature_label: label,
        })
    }
}

/// A land climate as plain columns, one entry per row of
/// `land_climate.csv`; nothing here needs a [`World`].
pub struct LandClimateColumns<'a> {
    /// The cell's index in its grid.
    pub cell: &'a [usize],
    /// Latitude of the cell centre (degrees north).
    pub latitude_deg: &'a [f64],
    /// Longitude of the cell centre (degrees east).
    pub longitude_deg: &'a [f64],
    /// The cell's area (km²).
    pub area_km2: &'a [f64],
    /// The height the temperature is at (m).
    pub height_m: &'a [f64],
    /// Annual mean surface air temperature (K).
    pub temperature_k: &'a [f64],
    /// Annual mean precipitation (mm day⁻¹).
    pub precipitation_mm_day: &'a [f64],
    /// The warmest month's mean temperature (K).
    pub warmest_month_k: &'a [f64],
    /// The coldest month's mean temperature (K).
    pub coldest_month_k: &'a [f64],
    /// The class.
    pub koppen: &'a [Koppen],
    /// The moisture index and the biome, for a climate that has soil water
    /// and snow; `None` leaves their two columns out.
    pub biome: Option<BiomeColumns<'a>>,
}

/// The biome columns of `land_climate.csv`.
#[derive(Clone, Copy)]
pub struct BiomeColumns<'a> {
    /// The moisture index; NaN where the cell has no growing month, written
    /// as an empty field.
    pub moisture: &'a [f64],
    /// The biome, written by its key.
    pub biome: &'a [Biome],
}

/// Write `columns` as `land_climate.csv`: [`LAND_CLIMATE_HEADER`] (and
/// [`LAND_CLIMATE_BIOME_COLUMNS`] when `columns.biome` is given), then one
/// row per entry, numbers with seven significant digits, the class by its
/// code and the biome by its key.
///
/// # Panics
/// If the columns differ in length.
pub fn write_land_climate(
    out: &mut impl Write,
    columns: &LandClimateColumns,
) -> std::io::Result<()> {
    let n = columns.cell.len();
    let numbers = [
        columns.latitude_deg,
        columns.longitude_deg,
        columns.area_km2,
        columns.height_m,
        columns.temperature_k,
        columns.precipitation_mm_day,
        columns.warmest_month_k,
        columns.coldest_month_k,
    ];
    assert!(
        numbers.iter().all(|c| c.len() == n)
            && columns.koppen.len() == n
            && columns
                .biome
                .is_none_or(|b| b.moisture.len() == n && b.biome.len() == n),
        "every column of a land climate holds one value per row"
    );
    match columns.biome {
        Some(_) => writeln!(out, "{LAND_CLIMATE_HEADER},{LAND_CLIMATE_BIOME_COLUMNS}")?,
        None => writeln!(out, "{LAND_CLIMATE_HEADER}")?,
    }
    for i in 0..n {
        write!(out, "{}", columns.cell[i])?;
        for column in numbers {
            write!(out, ",{}", significant(column[i]))?;
        }
        write!(out, ",{}", columns.koppen[i].code())?;
        if let Some(b) = columns.biome {
            let m = b.moisture[i];
            let m = if m.is_nan() {
                String::new()
            } else {
                significant(m)
            };
            write!(out, ",{m},{}", b.biome[i].key())?;
        }
        writeln!(out)?;
    }
    Ok(())
}

/// Writes the terrain-grid climate's maps and tables into `dir` and returns
/// the lines to add to the run's summary.
///
/// `fields` must be registered in `world`'s registry; `climate` is published
/// into them first ([`TerrainClimate::publish`]).
pub fn write(
    world: &World,
    fields: &ClimateFields,
    climate: &TerrainClimate,
    climate_grid: &ClimateGridMeans,
    dir: &Path,
    image: &ImageArgs,
    stamp: &str,
) -> Result<String, String> {
    crate::ensure_dir(dir)?;
    climate.publish(world, fields);
    write_map(world, fields.temperature.key(), None, dir, stamp, image)?;
    write_map(world, fields.precipitation.key(), None, dir, stamp, image)?;
    write_class_map(
        &world.terrain,
        &climate.koppen,
        &ClassMap::Koppen,
        image.width,
        stamp,
        dir,
    )?;
    write_class_map(
        &world.terrain,
        &climate.biome,
        &ClassMap::Biome,
        image.width,
        stamp,
        dir,
    )?;

    let shares = climate.koppen_shares(world);
    let class_area = class_areas::<30>(world, climate, &climate.koppen);
    let mut csv = String::from("class,code,name,group,land_share,area_km2\n");
    for (&(k, share), &area) in shares.iter().zip(&class_area) {
        let _ = writeln!(
            csv,
            "{},{},{},{},{},{}",
            k.index(),
            k.code(),
            k.name(),
            k.group().code(),
            significant(share),
            significant(area)
        );
    }
    write_file(&dir.join("koppen.csv"), csv.as_bytes())?;

    let biome_shares = climate.biome_shares(world);
    let biome_area = class_areas::<12>(world, climate, &climate.biome);
    let mut csv = String::from("biome,key,name,land_share,area_km2\n");
    for (&(b, share), &area) in biome_shares.iter().zip(&biome_area) {
        let _ = writeln!(
            csv,
            "{},{},{},{},{}",
            b.index(),
            b.key(),
            b.name(),
            significant(share),
            significant(area)
        );
    }
    write_file(&dir.join("biomes.csv"), csv.as_bytes())?;

    let path = dir.join("land_climate.csv");
    let file = File::create(&path).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    let mut out = BufWriter::new(file);
    write_land_rows(world, climate, &mut out)
        .and_then(|()| out.flush())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("land climate -> {}", path.display());

    Ok(summary(
        world,
        climate,
        climate_grid,
        &shares,
        &biome_shares,
    ))
}

/// The land's area (km²) in each class `1..=N` of `classes`.
fn class_areas<const N: usize>(
    world: &World,
    climate: &TerrainClimate,
    classes: &[u8],
) -> [f64; N] {
    let r2 = world.planet.params().radius.powi(2);
    let areas = &world.terrain.geometry.cell_areas;
    let mut out = [0.0; N];
    for ((&k, &land), &a) in classes.iter().zip(&climate.land).zip(areas) {
        if land && (1..=N).contains(&usize::from(k)) {
            out[usize::from(k) - 1] += a * r2 / 1e6;
        }
    }
    out
}

fn write_file(path: &Path, bytes: &[u8]) -> Result<(), String> {
    std::fs::write(path, bytes).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// `land_climate.csv` of a terrain-grid climate.
fn write_land_rows(
    world: &World,
    climate: &TerrainClimate,
    out: &mut impl Write,
) -> std::io::Result<()> {
    let cells: Vec<usize> = (0..climate.land.len())
        .filter(|&c| climate.land[c])
        .collect();
    let r2 = world.planet.params().radius.powi(2);
    let centres = world.terrain.mesh.cell_centers();
    let areas = &world.terrain.geometry.cell_areas;
    let annual_t = TerrainClimate::annual(&climate.temperature);
    let annual_p = TerrainClimate::annual(&climate.precipitation);
    let of = |f: &dyn Fn(usize) -> f64| cells.iter().map(|&c| f(c)).collect::<Vec<f64>>();
    let lat_lon: Vec<(f64, f64)> = cells.iter().map(|&c| to_lat_lon(centres[c])).collect();
    let months = |c: usize| climate.temperature.iter().map(move |m| m[c]);
    let koppen: Vec<Koppen> = cells
        .iter()
        .map(|&c| Koppen::from_index(climate.koppen[c]).expect("a land cell has a class"))
        .collect();
    let moisture = of(&|c| climate.moisture[c]);
    let biome: Vec<Biome> = cells
        .iter()
        .map(|&c| Biome::from_index(climate.biome[c]).expect("a land cell has a biome"))
        .collect();
    let latitude: Vec<f64> = lat_lon.iter().map(|p| p.0.to_degrees()).collect();
    let longitude: Vec<f64> = lat_lon.iter().map(|p| p.1.to_degrees()).collect();
    write_land_climate(
        out,
        &LandClimateColumns {
            cell: &cells,
            latitude_deg: &latitude,
            longitude_deg: &longitude,
            area_km2: &of(&|c| areas[c] * r2 / 1e6),
            height_m: &of(&|c| climate.height[c]),
            temperature_k: &of(&|c| annual_t[c]),
            precipitation_mm_day: &of(&|c| annual_p[c]),
            warmest_month_k: &of(&|c| months(c).fold(f64::NEG_INFINITY, f64::max)),
            coldest_month_k: &of(&|c| months(c).fold(f64::INFINITY, f64::min)),
            koppen: &koppen,
            biome: Some(BiomeColumns {
                moisture: &moisture,
                biome: &biome,
            }),
        },
    )
}

/// The area-weighted mean of `values` with weights `weights`, or `None`
/// where the weights sum to 0.
fn weighted_mean(values: &[f64], weights: impl Iterator<Item = f64>) -> Option<f64> {
    let (mut sum, mut total) = (0.0, 0.0);
    for (&v, w) in values.iter().zip(weights) {
        sum += w * v;
        total += w;
    }
    (total > 0.0).then(|| sum / total)
}

/// The summary's lines.
fn summary(
    world: &World,
    climate: &TerrainClimate,
    climate_grid: &ClimateGridMeans,
    shares: &[(Koppen, f64)],
    biome_shares: &[(Biome, f64)],
) -> String {
    let fine_areas = &world.terrain.geometry.cell_areas;
    let coarse_areas = &world.climate.geometry.cell_areas;
    let land_fraction = world.fields.read(world.core.terrain.land_fraction);
    let annual_t = TerrainClimate::annual(&climate.temperature);
    let annual_p = TerrainClimate::annual(&climate.precipitation);
    let mut out = String::new();

    let land_area: f64 = fine_areas
        .iter()
        .zip(&climate.land)
        .filter(|(_, l)| **l)
        .map(|(a, _)| a)
        .sum();
    let _ = writeln!(
        out,
        "Terrain grid: {} cells, land {:.2}% of the area",
        fine_areas.len(),
        100.0 * land_area / fine_areas.iter().sum::<f64>()
    );

    let coarse_land = weighted_mean(
        &climate_grid.temperature,
        coarse_areas
            .iter()
            .zip(land_fraction.iter())
            .map(|(a, f)| a * f),
    );
    let fine_land = weighted_mean(
        &annual_t,
        fine_areas
            .iter()
            .zip(&climate.land)
            .map(|(&a, &l)| if l { a } else { 0.0 }),
    );
    let _ = match (coarse_land, fine_land) {
        (Some(c), Some(f)) => writeln!(
            out,
            "{}, annual mean: {c:.2} K on the climate grid (weighted by \
             land fraction), {f:.2} K on the terrain grid's land cells at their own height, \
             difference (terrain minus climate) {:+.2} K",
            climate_grid.temperature_label,
            f - c
        ),
        _ => writeln!(out, "{}: no land", climate_grid.temperature_label),
    };

    let coarse_p =
        weighted_mean(&climate_grid.precipitation, coarse_areas.iter().copied()).unwrap_or(0.0);
    let fine_p = weighted_mean(&annual_p, fine_areas.iter().copied()).unwrap_or(0.0);
    let ratio = if coarse_p > 0.0 {
        format!("{:.6}", fine_p / coarse_p)
    } else {
        "undefined".into()
    };
    let _ = writeln!(
        out,
        "Precipitation, global annual mean with each grid's own cell areas: {coarse_p:.4} mm/day \
         on the climate grid, {fine_p:.4} mm/day on the terrain grid, ratio (terrain over \
         climate) {ratio}"
    );

    if land_area > 0.0 {
        let groups: Vec<String> = Group::ALL
            .iter()
            .map(|&g| {
                let s: f64 = shares
                    .iter()
                    .filter(|(k, _)| k.group() == g)
                    .map(|s| s.1)
                    .sum();
                format!("{} {:.1}%", g.code(), 100.0 * s)
            })
            .collect();
        let _ = writeln!(
            out,
            "Köppen groups, share of the land: {}",
            groups.join(", ")
        );
        let mut largest = shares.to_vec();
        largest.sort_by(|a, b| b.1.total_cmp(&a.1));
        let top: Vec<String> = largest
            .iter()
            .take(5)
            .filter(|s| s.1 > 0.0)
            .map(|(k, s)| format!("{} {:.1}%", k.code(), 100.0 * s))
            .collect();
        let _ = writeln!(out, "Largest Köppen classes: {}", top.join(", "));
        let mut largest = biome_shares.to_vec();
        largest.sort_by(|a, b| b.1.total_cmp(&a.1));
        let biomes: Vec<String> = largest
            .iter()
            .filter(|s| s.1 > 0.0)
            .map(|(b, s)| format!("{} {:.1}%", b.name(), 100.0 * s))
            .collect();
        let _ = writeln!(out, "Biomes, share of the land: {}", biomes.join(", "));
        let (mut sum, mut with, mut all) = (0.0, 0.0, 0.0);
        for ((&m, &l), &a) in climate.moisture.iter().zip(&climate.land).zip(fine_areas) {
            if l {
                all += a;
                if !m.is_nan() {
                    sum += a * m;
                    with += a;
                }
            }
        }
        let _ = if with > 0.0 {
            writeln!(
                out,
                "Moisture index, area-weighted mean over the land cells with a growing month: \
                 {:.3} ({:.1}% of the land's area has a growing month)",
                sum / with,
                100.0 * with / all
            )
        } else {
            writeln!(out, "Moisture index: no land cell has a growing month")
        };
    } else {
        let _ = writeln!(out, "Köppen classes and biomes: no land");
    }
    out
}

/// Pixel sizes of the class maps' legends.
const MARGIN: usize = 8;
const TEXT_SCALE: usize = 2;
const LINE: usize = 5 * TEXT_SCALE;
const SWATCH: usize = 12;
const ROW: usize = SWATCH + 4;
/// The first row's top below the map, under the title.
const ROWS_TOP: usize = 4 + LINE + 6;

/// A map of classes on the terrain grid, each class in its own colour.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClassMap {
    /// The Köppen–Geiger classes, 1 to 30.
    Koppen,
    /// The biomes, 1 to 12.
    Biome,
}

impl ClassMap {
    /// The map's name, and its file's without `.png`.
    pub fn name(self) -> &'static str {
        match self {
            ClassMap::Koppen => "climate.koppen",
            ClassMap::Biome => "climate.biome",
        }
    }

    fn title(self) -> &'static str {
        match self {
            ClassMap::Koppen => "CLIMATE.KOPPEN, KOPPEN-GEIGER CLASS (PEEL ET AL. 2007)",
            ClassMap::Biome => "CLIMATE.BIOME, BIOME OF THE MONTHLY CLIMATE",
        }
    }

    /// The largest class.
    fn last(self) -> u8 {
        match self {
            ClassMap::Koppen => 30,
            ClassMap::Biome => 12,
        }
    }

    /// The legend's rows before wrapping: each a list of (palette index,
    /// label). The Köppen classes take a row per group, the biomes one; the
    /// sea (index 0) ends the last.
    fn legend(self) -> Vec<Vec<(u8, String)>> {
        let mut rows: Vec<Vec<(u8, String)>> = match self {
            ClassMap::Koppen => Group::ALL
                .iter()
                .map(|&g| {
                    Koppen::ALL
                        .iter()
                        .filter(|k| k.group() == g)
                        .map(|k| (k.index(), k.code().to_ascii_uppercase()))
                        .collect()
                })
                .collect(),
            ClassMap::Biome => vec![
                Biome::ALL
                    .iter()
                    .map(|b| (b.index(), b.name().to_ascii_uppercase()))
                    .collect(),
            ],
        };
        if let Some(last) = rows.last_mut() {
            last.push((0, "SEA".to_string()));
        }
        rows
    }

    /// The palette: 0 the sea, then the classes from 1.
    pub fn palette(self) -> [[u8; 3]; 256] {
        let mut palette = [[0u8; 3]; 256];
        palette[0] = SEA_COLOR;
        match self {
            ClassMap::Koppen => {
                for k in Koppen::ALL {
                    palette[usize::from(k.index())] = k.color();
                }
            }
            ClassMap::Biome => {
                for b in Biome::ALL {
                    palette[usize::from(b.index())] = b.color();
                }
            }
        }
        palette[WHITE as usize] = [255, 255, 255];
        palette[BLACK as usize] = [0, 0, 0];
        palette
    }
}

/// The legend's entries, each (palette index, label, top-left corner below
/// the map), and the legend's height, for an image `width` wide. Entries are
/// in columns as wide as the longest label; each of `rows` starts a new line
/// and wraps where the width runs out.
fn legend_layout(
    rows: &[Vec<(u8, String)>],
    width: usize,
) -> (Vec<(u8, String, usize, usize)>, usize) {
    let longest = rows
        .iter()
        .flatten()
        .map(|(_, label)| text_width(label, TEXT_SCALE))
        .max()
        .unwrap_or(0);
    let entry = SWATCH + 4 + longest + 10;
    let columns = (width.saturating_sub(2 * MARGIN) / entry).max(1);
    let mut entries = Vec::new();
    let mut line = 0;
    for items in rows {
        for chunk in items.chunks(columns) {
            for (i, (index, label)) in chunk.iter().enumerate() {
                entries.push((
                    *index,
                    label.clone(),
                    MARGIN + i * entry,
                    ROWS_TOP + line * ROW,
                ));
            }
            line += 1;
        }
    }
    (entries, ROWS_TOP + line * ROW + 4)
}

/// The class map of `classes` (one per cell of `grid`, 0 for sea) as an
/// indexed image `width` wide with its legend, and the image's height.
pub fn class_image(
    grid: &Grid,
    classes: &[u8],
    map: ClassMap,
    width: usize,
    stamp: &str,
) -> (Vec<u8>, usize) {
    let raster = CellRaster::new(grid, width, false);
    let (w, h) = (raster.width, raster.height);
    let (entries, footer) = legend_layout(&map.legend(), w);
    let mut pixels = vec![WHITE; w * (h + footer)];
    let last = map.last();
    pixels[..w * h]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| *p = classes[raster.main_cell(i) as usize].min(last));
    let title = map.title();
    draw_text(&mut pixels, w, MARGIN, h + 4, title, TEXT_SCALE, BLACK);
    let stamp_w = text_width(stamp, TEXT_SCALE);
    if text_width(title, TEXT_SCALE) + 2 * MARGIN + 16 + stamp_w < w {
        draw_text(
            &mut pixels,
            w,
            w - MARGIN - stamp_w,
            h + 4,
            stamp,
            TEXT_SCALE,
            BLACK,
        );
    }
    for (index, label, x, y) in entries {
        let top = h + y;
        for dy in 0..SWATCH {
            for dx in 0..SWATCH {
                let (px, py) = (x + dx, top + dy);
                if px < w && py < h + footer {
                    let edge = dx == 0 || dy == 0 || dx == SWATCH - 1 || dy == SWATCH - 1;
                    pixels[py * w + px] = if edge { BLACK } else { index };
                }
            }
        }
        let text_top = top + (SWATCH - LINE) / 2;
        draw_text(
            &mut pixels,
            w,
            x + SWATCH + 4,
            text_top,
            &label,
            TEXT_SCALE,
            BLACK,
        );
    }
    (pixels, h + footer)
}

/// Write `<map.name()>.png` into `dir`.
fn write_class_map(
    grid: &Grid,
    classes: &[u8],
    map: &ClassMap,
    width: usize,
    stamp: &str,
    dir: &Path,
) -> Result<(), String> {
    let (pixels, height) = class_image(grid, classes, *map, width, stamp);
    let path = dir.join(format!("{}.png", map.name()));
    write_png(&path, width, height, &pixels, &map.palette())
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("{} -> {}", map.name(), path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fms_sim::WorldConfig;
    use fms_sim::terrain_climate::{self, SNOW, SOIL_WATER, TerrainClimateSettings};

    const LAPSE: f64 = 6.5e-3;

    /// The season: positive in months 0–5.
    fn season(m: usize) -> f64 {
        fms_math::sin(std::f64::consts::TAU * (m as f64 + 0.5) / 12.0)
    }

    /// The synthetic climate of `fms_sim::terrain_climate`'s pinned test.
    fn synthetic(world: &World) -> MonthlyNormals {
        let n = world.climate.mesh.n_cells();
        let seen = world
            .fields
            .read(world.core.terrain.surface_height)
            .to_vec();
        let land = world.fields.read(world.core.terrain.land_fraction).to_vec();
        let lat: Vec<f64> = world
            .climate
            .mesh
            .cell_centers()
            .iter()
            .map(|&p| to_lat_lon(p).0)
            .collect();
        let mut normals =
            MonthlyNormals::new(&[TEMPERATURE, PRECIPITATION, SOIL_WATER, SNOW], n, 1);
        for m in 0..12 {
            let mut columns = vec![vec![0.0; n]; 4];
            for c in 0..n {
                let (lat, s) = (lat[c], fms_math::sin(lat[c]));
                let wet = 0.5
                    + 6.0 * fms_math::exp(-(lat / 0.25) * (lat / 0.25))
                    + 2.5 * fms_math::exp(-((lat.abs() - 0.85) / 0.2) * ((lat.abs() - 0.85) / 0.2));
                columns[0][c] = 300.0 - 45.0 * s * s + 12.0 * s * season(m) - LAPSE * seen[c];
                columns[1][c] = wet * (1.0 + 0.6 * s * season(m));
                columns[2][c] = land[c] * (40.0 + 30.0 * wet);
                columns[3][c] =
                    land[c] * (20.0 * (s * s - 0.3) * (1.0 - season(m) * s.signum())).max(0.0);
            }
            let sample: Vec<&[f64]> = columns.iter().map(Vec::as_slice).collect();
            normals.add(&sample);
            normals.close_month(m);
        }
        normals
    }

    fn image_args(width: usize, dir: &Path) -> ImageArgs {
        ImageArgs {
            width,
            range: None,
            out_dir: dir.to_path_buf(),
            smooth: false,
            vectors: None,
            no_arrows: false,
            arrow_spacing: 28,
        }
    }

    fn png_size(path: &Path) -> (u32, u32) {
        let decoder = png::Decoder::new(std::io::BufReader::new(File::open(path).unwrap()));
        let reader = decoder.read_info().unwrap();
        let info = reader.info();
        (info.width, info.height)
    }

    /// The small world with the idealized continent, its fields registered,
    /// and its climate.
    fn small() -> (World, ClimateFields, TerrainClimate, ClimateGridMeans) {
        let mut world = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        world.set_idealized_continent();
        let fields = terrain_climate::register(&mut world.fields).unwrap();
        let normals = synthetic(&world);
        let seen = world
            .fields
            .read(world.core.terrain.surface_height)
            .to_vec();
        let settings = TerrainClimateSettings::new(LAPSE, 150.0);
        let climate = TerrainClimate::new(&world, &normals, &seen, &settings).unwrap();
        let means = ClimateGridMeans::new(&normals).unwrap();
        (world, fields, climate, means)
    }

    #[test]
    fn write_gives_the_maps_the_tables_and_the_summary() {
        let (world, fields, climate, means) = small();
        let dir = std::env::temp_dir().join(format!("fms-climate-products-{}", std::process::id()));
        let width = 256;
        let summary = write(
            &world,
            &fields,
            &climate,
            &means,
            &dir,
            &image_args(width, &dir),
            "TEST",
        )
        .unwrap();
        eprintln!("{summary}");

        // The maps.
        let map_h =
            crate::render::image_height(&CellRaster::new(&world.terrain, width, false)) as u32;
        for name in ["climate.temperature", "climate.precipitation"] {
            assert_eq!(
                png_size(&dir.join(format!("{name}.png"))),
                (width as u32, map_h)
            );
        }
        for map in [ClassMap::Koppen, ClassMap::Biome] {
            let h = width / 2 + legend_layout(&map.legend(), width).1;
            assert_eq!(
                png_size(&dir.join(format!("{}.png", map.name()))),
                (width as u32, h as u32)
            );
        }

        // koppen.csv.
        let csv = std::fs::read_to_string(dir.join("koppen.csv")).unwrap();
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(lines[0], "class,code,name,group,land_share,area_km2");
        assert_eq!(lines.len(), 31);
        let mut total = 0.0;
        for (line, k) in lines[1..].iter().zip(Koppen::ALL) {
            let cols: Vec<&str> = line.split(',').collect();
            assert_eq!(cols.len(), 6, "{line}");
            assert_eq!(cols[0], k.index().to_string());
            assert_eq!(cols[1], k.code());
            total += cols[4].parse::<f64>().unwrap();
        }
        assert!((total - 1.0).abs() < 1e-6, "{total}");

        // biomes.csv.
        let csv = std::fs::read_to_string(dir.join("biomes.csv")).unwrap();
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(lines[0], "biome,key,name,land_share,area_km2");
        assert_eq!(lines.len(), 13);
        let (mut total, mut area) = (0.0, 0.0);
        for (line, b) in lines[1..].iter().zip(Biome::ALL) {
            let cols: Vec<&str> = line.split(',').collect();
            assert_eq!(cols.len(), 5, "{line}");
            assert_eq!(cols[0], b.index().to_string());
            assert_eq!(cols[1], b.key());
            assert_eq!(cols[2], b.name());
            total += cols[3].parse::<f64>().unwrap();
            area += cols[4].parse::<f64>().unwrap();
        }
        assert!((total - 1.0).abs() < 1e-6, "{total}");
        let r2 = world.planet.params().radius.powi(2);
        let land_km2: f64 = (0..climate.land.len())
            .filter(|&c| climate.land[c])
            .map(|c| world.terrain.geometry.cell_areas[c] * r2 / 1e6)
            .sum();
        assert!((area / land_km2 - 1.0).abs() < 1e-5, "{area} {land_km2}");

        // land_climate.csv.
        let csv = std::fs::read_to_string(dir.join("land_climate.csv")).unwrap();
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(
            lines[0],
            format!("{LAND_CLIMATE_HEADER},{LAND_CLIMATE_BIOME_COLUMNS}")
        );
        let land = climate.land.iter().filter(|&&l| l).count();
        assert!(land > 0);
        assert_eq!(lines.len(), land + 1);
        let codes: Vec<&str> = Koppen::ALL.iter().map(|k| k.code()).collect();
        let keys: Vec<&str> = Biome::ALL.iter().map(|b| b.key()).collect();
        for line in &lines[1..] {
            let cols: Vec<&str> = line.split(',').collect();
            assert_eq!(cols.len(), 12, "{line}");
            let c = cols[0].parse::<usize>().unwrap();
            assert!(climate.land[c]);
            assert!(codes.contains(&cols[9]), "{line}");
            match cols[10] {
                "" => assert!(climate.moisture[c].is_nan()),
                m => assert!((m.parse::<f64>().unwrap() / climate.moisture[c] - 1.0).abs() < 1e-6),
            }
            assert_eq!(
                cols[11],
                Biome::from_index(climate.biome[c]).unwrap().key(),
                "{line}"
            );
            assert!(keys.contains(&cols[11]));
        }

        // The summary, two numbers recomputed here.
        assert!(summary.contains(&format!(
            "Terrain grid: {} cells",
            world.terrain.mesh.n_cells()
        )));
        let areas = &world.terrain.geometry.cell_areas;
        let (mut t, mut a) = (0.0, 0.0);
        for (c, &area) in areas.iter().enumerate() {
            if climate.land[c] {
                let year: f64 = (0..12).map(|m| climate.temperature[m][c]).sum::<f64>() / 12.0;
                t += area * year;
                a += area;
            }
        }
        assert!(
            summary.contains(&format!("{:.2} K on the terrain grid", t / a)),
            "{summary}"
        );
        let global = |areas: &[f64], values: &dyn Fn(usize) -> f64| {
            let total: f64 = areas.iter().sum();
            (0..areas.len()).map(|c| areas[c] * values(c)).sum::<f64>() / total
        };
        let fine = global(areas, &|c| {
            (0..12).map(|m| climate.precipitation[m][c]).sum::<f64>() / 12.0
        });
        let coarse = global(&world.climate.geometry.cell_areas, &|c| {
            means.precipitation[c]
        });
        let ratio = format!("ratio (terrain over climate) {:.6}", fine / coarse);
        assert!(summary.contains(&ratio), "{summary}\n{ratio}");
        assert!(summary.contains("Köppen groups, share of the land: A "));
        let mut biomes = climate.biome_shares(&world);
        biomes.sort_by(|a, b| b.1.total_cmp(&a.1));
        let (first, share) = biomes[0];
        assert!(
            summary.contains(&format!(
                "Biomes, share of the land: {} {:.1}%",
                first.name(),
                100.0 * share
            )),
            "{summary}"
        );
        let (mut m, mut a) = (0.0, 0.0);
        for (c, &area) in areas.iter().enumerate() {
            if climate.land[c] && !climate.moisture[c].is_nan() {
                m += area * climate.moisture[c];
                a += area;
            }
        }
        assert!(
            summary.contains(&format!(
                "over the land cells with a growing month: {:.3}",
                m / a
            )),
            "{summary}"
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_class_legends_do_not_panic_at_narrow_widths() {
        let grid = Grid::new(4);
        let classes: Vec<u8> = (0..grid.mesh.n_cells()).map(|i| (i % 31) as u8).collect();
        for map in [ClassMap::Koppen, ClassMap::Biome] {
            for width in [2, 16, 40, 64, 200, 1024] {
                let (pixels, height) = class_image(&grid, &classes, map, width, "YEAR 0 DAY 1");
                assert_eq!(height, width / 2 + legend_layout(&map.legend(), width).1);
                assert_eq!(pixels.len(), width * height);
                assert!(pixels.iter().all(|&p| p <= map.last() || p >= WHITE));
            }
        }
        // At the default width every Köppen group fits on one row, and the
        // twelve biomes and the sea on four rows of four.
        let rows = |map: ClassMap| legend_layout(&map.legend(), 1024).1;
        assert_eq!(rows(ClassMap::Koppen), ROWS_TOP + 5 * ROW + 4);
        assert_eq!(rows(ClassMap::Biome), ROWS_TOP + 4 * ROW + 4);
    }

    #[test]
    fn land_climate_rows_come_from_plain_columns() {
        let mut out = Vec::new();
        write_land_climate(
            &mut out,
            &LandClimateColumns {
                cell: &[3, 17],
                latitude_deg: &[12.5, -40.0],
                longitude_deg: &[100.0, -3.25],
                area_km2: &[1234.5678, 2.0],
                height_m: &[0.0, 1500.0],
                temperature_k: &[299.123456789, 280.0],
                precipitation_mm_day: &[5.5, 0.25],
                warmest_month_k: &[301.0, 290.0],
                coldest_month_k: &[297.0, 270.5],
                koppen: &[Koppen::Af, Koppen::Cfb],
                biome: None,
            },
        )
        .unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(
            text,
            format!(
                "{LAND_CLIMATE_HEADER}\n\
                 3,12.5,100,1234.568,0,299.1235,5.5,301,297,Af\n\
                 17,-40,-3.25,2,1500,280,0.25,290,270.5,Cfb\n"
            )
        );
    }

    #[test]
    fn land_climate_rows_take_the_biome_columns_when_given() {
        let mut out = Vec::new();
        write_land_climate(
            &mut out,
            &LandClimateColumns {
                cell: &[3, 17],
                latitude_deg: &[12.5, -40.0],
                longitude_deg: &[100.0, -3.25],
                area_km2: &[1234.5678, 2.0],
                height_m: &[0.0, 1500.0],
                temperature_k: &[299.123456789, 250.0],
                precipitation_mm_day: &[5.5, 0.25],
                warmest_month_k: &[301.0, 260.0],
                coldest_month_k: &[297.0, 240.5],
                koppen: &[Koppen::Af, Koppen::EF],
                biome: Some(BiomeColumns {
                    moisture: &[0.987654321, f64::NAN],
                    biome: &[Biome::TropicalRainforest, Biome::Tundra],
                }),
            },
        )
        .unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(
            text,
            format!(
                "{LAND_CLIMATE_HEADER},moisture,biome\n\
                 3,12.5,100,1234.568,0,299.1235,5.5,301,297,Af,0.9876543,tropical_rainforest\n\
                 17,-40,-3.25,2,1500,250,0.25,260,240.5,EF,,tundra\n"
            )
        );
    }
}
