//! A run's lakes ([`fms_hydro::Lakes`]) on its maps and in a table, written
//! beside the river map ([`crate::rivers`]):
//!
//! - `hydro.basins.png` ([`basins_image`], written by default): every land
//!   cell in its basin's colour, the basins by where their water ends
//!   ([`Lakes::end`]); with `--no-lakes`, by the terrain's mouths
//!   ([`fms_hydro::Drainage::mouth`]). Basins that end in the sea take one
//!   of eight cool or neutral pastels ([`SEA_BASIN_COLORS`]), closed basins
//!   (ending in a lake or a dry pan) one of four warm ones
//!   ([`CLOSED_BASIN_COLORS`]), each as [`basin_colors`] chooses so that
//!   neighbouring basins of a family differ. The drawn lakes lie on top
//!   ([`paint_lakes`]); no rivers and no pans are drawn. The legend: what the
//!   colours mean, then the number of basins, of closed ones and the closed
//!   basins' share of the land, and a key to the lakes the map holds.
//! - `lakes.csv` ([`lakes_csv`], with the lakes only): one row per lake, the
//!   largest by area first, then one per dry pan, by its basin's area
//!   ([`LAKES_HEADER`]).
//!
//! The river map shares the lakes' drawing: the cells drawn as lake
//! ([`Lakes::drawn`], [`drawn_kinds`]), open in [`OPEN_LAKE_COLOR`] and closed
//! in [`CLOSED_LAKE_COLOR`], painted over everything else ([`paint_lakes`]),
//! and keyed only when the map holds them ([`draw_lake_keys`]).
//!
//! Numbers in the table have seven significant digits ([`significant`]).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use fms_grid::coords::to_lat_lon;
use fms_hydro::{Drainage, End, LakeKind, Lakes, NONE};
use fms_sim::World;
use rayon::prelude::*;

use crate::ImageArgs;
use crate::climate_outputs::significant;
use crate::climate_products::SEA_COLOR;
use crate::colormap::{BLACK, MISSING, WHITE};
use crate::font::{draw_text, text_width};
use crate::render::{CellRaster, write_png};

/// The colour of an open lake, on the river and basins maps.
pub const OPEN_LAKE_COLOR: [u8; 3] = [0, 190, 210];
/// The colour of a closed lake, on the river and basins maps.
pub const CLOSED_LAKE_COLOR: [u8; 3] = [40, 140, 120];
/// The colours of basins that end in the sea: cool or neutral pastels.
pub const SEA_BASIN_COLORS: [[u8; 3]; 8] = [
    [141, 211, 199],
    [172, 160, 214],
    [179, 222, 105],
    [190, 225, 160],
    [160, 170, 160],
    [196, 120, 170],
    [255, 255, 179],
    [102, 194, 165],
];
/// The colours of closed basins, ending in a lake or a dry pan: warm ones.
pub const CLOSED_BASIN_COLORS: [[u8; 3]; 4] = [
    [253, 180, 98],
    [251, 128, 114],
    [245, 170, 200],
    [229, 196, 148],
];

/// The header of `lakes.csv`.
pub const LAKES_HEADER: &str = "lake,kind,cell,latitude_deg,longitude_deg,cells,area_km2,\
     level_m,depth_m,volume_km3,inflow_m3s,loss_m3s,outflow_m3s,months_spilling,exit,into,end,\
     end_cell,basin_area_km2,in01,in02,in03,in04,in05,in06,in07,in08,in09,in10,in11,in12,out01,\
     out02,out03,out04,out05,out06,out07,out08,out09,out10,out11,out12";

/// The basins map's palette index of the first basin ending in the sea.
const SEA_BASINS: u8 = 0;
/// The basins map's palette index of the first closed basin.
const CLOSED_BASINS: u8 = SEA_BASINS + SEA_BASIN_COLORS.len() as u8;
/// The basins map's palette index of an open lake.
const OPEN_LAKE: u8 = CLOSED_BASINS + CLOSED_BASIN_COLORS.len() as u8;
/// The basins map's palette index of a closed lake.
const CLOSED_LAKE: u8 = OPEN_LAKE + 1;
/// Height of the legend below the map (pixels), as the other maps'.
pub const FOOTER: usize = 44;
const TEXT_SCALE: usize = 2;
/// The basins map's first line of legend.
const BASINS_TITLE: &str =
    "BASINS BY WHERE THEIR WATER ENDS: THE SEA IN COOL COLOURS, A LAKE OR A DRY PAN IN WARM";

/// The kind of lake each terrain cell is drawn as ([`Lakes::drawn`]);
/// `None` where no lake is drawn.
pub fn drawn_kinds(lakes: &Lakes) -> Vec<Option<LakeKind>> {
    (0..lakes.fill.pool_at.len() as u32)
        .map(|c| lakes.drawn(c).map(|p| lakes.kind(p as usize)))
        .collect()
}

/// Paint the drawn lakes over the map part of `pixels` (`raster`'s, as the
/// map was drawn from): every pixel whose cell is drawn as an open lake
/// (`kinds`, per terrain cell) in palette index `open`, as a closed one in
/// `closed`. Whether the map then holds an open lake's pixel, and a closed
/// one's.
pub fn paint_lakes(
    pixels: &mut [u8],
    raster: &CellRaster,
    kinds: &[Option<LakeKind>],
    (open, closed): (u8, u8),
) -> (bool, bool) {
    let map = &mut pixels[..raster.width * raster.height];
    map.par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| match kinds[raster.main_cell(i) as usize] {
            Some(LakeKind::Open) => *p = open,
            Some(LakeKind::Closed) => *p = closed,
            None => {}
        });
    (map.contains(&open), map.contains(&closed))
}

/// Draw the lakes' key in a legend at `(x, y)` (its top left): a swatch in
/// `indices.0` and `OPEN LAKE` if `shown.0`, then a swatch in `indices.1`
/// and `CLOSED LAKE` if `shown.1`. Pixels beyond the image are clipped. The
/// x after the key.
pub fn draw_lake_keys(
    pixels: &mut [u8],
    w: usize,
    (mut x, y): (usize, usize),
    shown: (bool, bool),
    indices: (u8, u8),
) -> usize {
    let height = pixels.len() / w;
    for (show, index, label) in [
        (shown.0, indices.0, "OPEN LAKE"),
        (shown.1, indices.1, "CLOSED LAKE"),
    ] {
        if !show {
            continue;
        }
        for dy in 0..5 * TEXT_SCALE {
            for dx in 0..24 {
                let (px, py) = (x + dx, y + dy);
                if px < w && py < height {
                    pixels[py * w + px] = index;
                }
            }
        }
        x += 28;
        draw_text(pixels, w, x, y, label, TEXT_SCALE, BLACK);
        x += text_width(label, TEXT_SCALE) + 16;
    }
    x
}

/// Whether a basin ending at `end` is closed: it ends in a lake or a dry
/// pan, not the sea.
pub fn is_closed(end: End) -> bool {
    !matches!(end, End::Sea(_))
}

/// The basins of a map and their colours.
#[derive(Clone, Debug, PartialEq)]
pub struct BasinColors {
    /// Each basin's end and area (m²), the largest first (equal areas by
    /// [`End`]'s order).
    pub basins: Vec<(End, f64)>,
    /// Each terrain cell's basin, an index into `basins`; [`NONE`] at
    /// outlets.
    pub basin_of: Vec<u32>,
    /// Each basin's palette index on the basins map: its family's first
    /// index plus its colour's place in the family.
    pub index: Vec<u8>,
    /// The basins that took a colour an already coloured neighbour of their
    /// family holds, as every colour of the family was held.
    pub fallbacks: usize,
}

/// The basins by where their water ends, with `lakes` ([`Lakes::basins`],
/// [`Lakes::end`]), else by the terrain's mouths ([`Drainage::basins`],
/// [`Drainage::mouth`]), and a colour for each, greedily:
///
/// - basins in decreasing area, equal areas by their [`End`]'s order;
/// - two basins are neighbours when a land cell of one touches a land cell
///   of the other on the terrain mesh;
/// - a basin takes the first colour of its family ([`SEA_BASIN_COLORS`] or
///   [`CLOSED_BASIN_COLORS`]) that no already coloured neighbour of its
///   family holds; if all are held, the first held by the fewest of them.
///
/// # Panics
/// If `drainage` or `lakes` are not on `world`'s terrain grid.
pub fn basin_colors(world: &World, drainage: &Drainage, lakes: Option<&Lakes>) -> BasinColors {
    let outlet = &drainage.routing.outlet;
    let n = outlet.len();
    let basins: Vec<(End, f64)> = match lakes {
        Some(l) => l.basins.iter().map(|b| (b.end, b.area)).collect(),
        None => drainage
            .basins
            .iter()
            .map(|b| (End::Sea(b.mouth), b.area))
            .collect(),
    };
    let by_end: BTreeMap<End, u32> = basins
        .iter()
        .enumerate()
        .map(|(k, &(e, _))| (e, k as u32))
        .collect();
    let basin_of: Vec<u32> = (0..n)
        .map(|c| {
            if outlet[c] {
                return NONE;
            }
            let end = match lakes {
                Some(l) => l.end[c].expect("a land cell has an end"),
                None => End::Sea(drainage.mouth[c]),
            };
            by_end[&end]
        })
        .collect();

    let mesh = &world.terrain.mesh;
    let mut neighbours: Vec<Vec<u32>> = vec![Vec::new(); basins.len()];
    for a in 0..n as u32 {
        let ba = basin_of[a as usize];
        if ba == NONE {
            continue;
        }
        for &b in mesh.cell_neighbors(a) {
            let bb = basin_of[b as usize];
            if bb != NONE && bb != ba {
                neighbours[ba as usize].push(bb);
            }
        }
    }
    for v in &mut neighbours {
        v.sort_unstable();
        v.dedup();
    }

    let mut index = vec![u8::MAX; basins.len()];
    let mut fallbacks = 0;
    for k in 0..basins.len() {
        let closed = is_closed(basins[k].0);
        let (first, size) = if closed {
            (CLOSED_BASINS, CLOSED_BASIN_COLORS.len())
        } else {
            (SEA_BASINS, SEA_BASIN_COLORS.len())
        };
        let mut held = vec![0usize; size];
        for &j in &neighbours[k] {
            let j = j as usize;
            if index[j] != u8::MAX && is_closed(basins[j].0) == closed {
                held[(index[j] - first) as usize] += 1;
            }
        }
        let pick = match held.iter().position(|&h| h == 0) {
            Some(i) => i,
            None => {
                fallbacks += 1;
                (0..size)
                    .min_by_key(|&i| (held[i], i))
                    .expect("a family has a colour")
            }
        };
        index[k] = first + pick as u8;
    }
    BasinColors {
        basins,
        basin_of,
        index,
        fallbacks,
    }
}

/// The basins map's palette.
fn basins_palette() -> [[u8; 3]; 256] {
    let mut p = [[0u8; 3]; 256];
    for (k, &c) in SEA_BASIN_COLORS.iter().enumerate() {
        p[SEA_BASINS as usize + k] = c;
    }
    for (k, &c) in CLOSED_BASIN_COLORS.iter().enumerate() {
        p[CLOSED_BASINS as usize + k] = c;
    }
    p[OPEN_LAKE as usize] = OPEN_LAKE_COLOR;
    p[CLOSED_LAKE as usize] = CLOSED_LAKE_COLOR;
    p[MISSING as usize] = SEA_COLOR;
    p[WHITE as usize] = [255, 255, 255];
    p[BLACK as usize] = [0, 0, 0];
    p
}

/// The basins map, `image.width` wide, and its height and palette: every
/// land cell in its basin's colour ([`basin_colors`]), the sea in
/// [`SEA_COLOR`], the drawn lakes of `lakes` on top; with no `lakes`, the
/// basins by the terrain's mouths. Under it the legend: the colours'
/// meaning; the number of basins and of closed ones, and the closed basins'
/// share of the land's area (as the summary's lakes line gives it); and a
/// key to the lakes the map holds ([`draw_lake_keys`]).
pub fn basins_image(
    world: &World,
    drainage: &Drainage,
    lakes: Option<&Lakes>,
    image: &ImageArgs,
) -> (Vec<u8>, usize, [[u8; 3]; 256]) {
    let colors = basin_colors(world, drainage, lakes);
    let raster = CellRaster::new(&world.terrain, image.width, false);
    let (w, h) = (raster.width, raster.height);
    let mut pixels = vec![WHITE; w * (h + FOOTER)];
    pixels[..w * h]
        .par_iter_mut()
        .enumerate()
        .for_each(|(i, p)| {
            let b = colors.basin_of[raster.main_cell(i) as usize];
            *p = if b == NONE {
                MISSING
            } else {
                colors.index[b as usize]
            };
        });
    let shown = match lakes {
        Some(l) => paint_lakes(
            &mut pixels,
            &raster,
            &drawn_kinds(l),
            (OPEN_LAKE, CLOSED_LAKE),
        ),
        None => (false, false),
    };

    // The legend.
    let closed: Vec<f64> = colors
        .basins
        .iter()
        .filter(|b| is_closed(b.0))
        .map(|b| b.1)
        .collect();
    let closed_area = closed.iter().sum::<f64>() + 0.0;
    let r2 = world.planet.params().radius.powi(2);
    let outlet = &drainage.routing.outlet;
    let land_area: f64 = (0..outlet.len())
        .filter(|&c| !outlet[c])
        .map(|c| world.terrain.geometry.cell_areas[c] * r2)
        .sum();
    let percent = if land_area > 0.0 {
        100.0 * closed_area / land_area
    } else {
        0.0
    };
    let margin = 8;
    let line = 5 * TEXT_SCALE;
    draw_text(
        &mut pixels,
        w,
        margin,
        h + 4,
        BASINS_TITLE,
        TEXT_SCALE,
        BLACK,
    );
    let counts = format!(
        "{} BASINS, {} CLOSED ON {percent:.2} PERCENT OF THE LAND",
        colors.basins.len(),
        closed.len()
    );
    let key_y = h + 4 + line + 8;
    draw_text(&mut pixels, w, margin, key_y, &counts, TEXT_SCALE, BLACK);
    let x = margin + text_width(&counts, TEXT_SCALE) + 16;
    draw_lake_keys(&mut pixels, w, (x, key_y), shown, (OPEN_LAKE, CLOSED_LAKE));
    (pixels, h + FOOTER, basins_palette())
}

/// Latitude and longitude of a terrain cell's centre, in degrees.
fn lat_lon(world: &World, cell: u32) -> (f64, f64) {
    let (lat, lon) = to_lat_lon(world.terrain.mesh.cell_centers()[cell as usize]);
    (lat.to_degrees(), lon.to_degrees())
}

/// A number to seven significant digits, `-0` printed as `0`.
fn num(v: f64) -> String {
    significant(v + 0.0)
}

/// `lakes.csv` of `lakes` on `drainage` (`world`'s network, routed on
/// `heights`, m), [`LAKES_HEADER`]:
///
/// - the lakes by flooded area, the largest first (equal areas by the lower
///   pool index, as the summary lists them), then the dry pans by their
///   basin's area, the largest first (equal areas by the lower pit index);
///   `lake` numbers the rows from 1;
/// - `kind`: `open`, `closed` or `pan`; `cell` and its latitude and
///   longitude: a lake's lowest cell ([`Lakes::lowest`]), a pan's pit;
/// - `cells` the lake's wet cells, `area_km2` and `volume_km3` its wet area
///   and water, `level_m` its level, `depth_m` the level less its lowest
///   cell's height; `inflow_m3s`, `loss_m3s` and `outflow_m3s` the year's;
///   `months_spilling` the months whose outflow is above 0; `in01` to `in12`
///   and `out01` to `out12` each month's inflow and outflow, `01` the month
///   that begins at the March equinox. A pan: all 0 but `level_m`, its pit's
///   height;
/// - `exit` and `into`: an open lake's exit cell ([`Lakes::exit`]) and the
///   cell its outflow enters; empty otherwise;
/// - `end` and `end_cell`: where the lake's water ends ([`Lakes::lake_end`]):
///   `sea` and the mouth, `lake` and that closed lake's lowest cell, or
///   `pan` and its pit; a closed lake's is `lake` and its own lowest cell, a
///   pan's `pan` and its own pit;
/// - `basin_area_km2`: the area of the basin ending in a closed lake or a
///   pan ([`Lakes::basins`]); empty for an open lake.
///
/// # Panics
/// If `heights` does not have one value per terrain cell, or `drainage` is
/// not the network `lakes` were made on.
pub fn lakes_csv(world: &World, drainage: &Drainage, lakes: &Lakes, heights: &[f64]) -> String {
    let routing = &drainage.routing;
    assert_eq!(heights.len(), routing.outlet.len(), "one height per cell");
    let pools = &lakes.fill.pools;
    let basin_area: BTreeMap<End, f64> = lakes.basins.iter().map(|b| (b.end, b.area)).collect();
    let end_of = |e: End| -> (&'static str, u32) {
        match e {
            End::Sea(m) => ("sea", m),
            End::Lake(q) => ("lake", lakes.lowest[q as usize]),
            End::Pan(i) => ("pan", routing.pits[i as usize].cell),
        }
    };
    let mut by_area: Vec<usize> = (0..pools.len()).collect();
    by_area.sort_by(|&a, &b| pools[b].area.total_cmp(&pools[a].area).then(a.cmp(&b)));
    let pan_area = |i: u32| basin_area.get(&End::Pan(i)).copied().unwrap_or(0.0);
    let mut pans = lakes.dry.clone();
    pans.sort_by(|&a, &b| pan_area(b).total_cmp(&pan_area(a)).then(a.cmp(&b)));

    let mut csv = format!("{LAKES_HEADER}\n");
    let mut row = 0;
    for &p in &by_area {
        row += 1;
        let pool = &pools[p];
        let cell = lakes.lowest[p];
        let (lat, lon) = lat_lon(world, cell);
        let months = &lakes.months[p];
        let spilling = months.outflow.iter().filter(|&&q| q > 0.0).count();
        let (kind, exit, into, basin) = if pool.full {
            (
                "open",
                lakes
                    .exit(routing, p)
                    .map_or_else(String::new, |e| e.to_string()),
                pool.into.to_string(),
                String::new(),
            )
        } else {
            (
                "closed",
                String::new(),
                String::new(),
                basin_area
                    .get(&End::Lake(p as u32))
                    .map_or_else(String::new, |a| num(a / 1e6)),
            )
        };
        let (end, end_cell) = end_of(lakes.lake_end(routing, p));
        let _ = write!(
            csv,
            "{row},{kind},{cell},{},{},{},{},{},{},{},{},{},{},{spilling},{exit},{into},{end},\
             {end_cell},{basin}",
            num(lat),
            num(lon),
            pool.cells.len(),
            num(pool.area / 1e6),
            num(pool.level),
            num(pool.level - (heights[cell as usize] + 0.0)),
            num(pool.volume / 1e9),
            num(pool.inflow),
            num(pool.loss),
            num(pool.outflow),
        );
        for q in months.inflow.iter().chain(&months.outflow) {
            let _ = write!(csv, ",{}", num(*q));
        }
        csv.push('\n');
    }
    for &i in &pans {
        row += 1;
        let cell = routing.pits[i as usize].cell;
        let (lat, lon) = lat_lon(world, cell);
        let (end, end_cell) = end_of(End::Pan(i));
        let basin = basin_area
            .get(&End::Pan(i))
            .map_or_else(String::new, |a| num(a / 1e6));
        let _ = write!(
            csv,
            "{row},pan,{cell},{},{},0,0,{},0,0,0,0,0,0,,,{end},{end_cell},{basin}",
            num(lat),
            num(lon),
            num(heights[cell as usize]),
        );
        for _ in 0..24 {
            csv.push_str(",0");
        }
        csv.push('\n');
    }
    csv
}

/// Write `hydro.basins.png` into `dir` ([`basins_image`]), and with `lakes`
/// `lakes.csv` ([`lakes_csv`]); `heights` are those `drainage` was routed on.
pub fn write(
    world: &World,
    drainage: &Drainage,
    lakes: Option<&Lakes>,
    heights: &[f64],
    dir: &Path,
    image: &ImageArgs,
) -> Result<(), String> {
    let (pixels, height, palette) = basins_image(world, drainage, lakes, image);
    let path = dir.join("hydro.basins.png");
    write_png(&path, image.width, height, &pixels, &palette)
        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("basins -> {}", path.display());
    if let Some(l) = lakes {
        let path = dir.join("lakes.csv");
        std::fs::write(&path, lakes_csv(world, drainage, l, heights))
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("lakes' table -> {}", path.display());
    }
    Ok(())
}

/// Synthetic worlds with lakes of known kinds, shared by the river map's
/// tests.
#[cfg(test)]
pub mod test_worlds {
    use std::collections::VecDeque;

    use fms_hydro::{Discharge, Drainage, Lakes, NONE};
    use fms_sim::{World, WorldConfig};

    /// A hollow made on the continent, and what its catchment gets.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum Spot {
        /// Lossless: an open lake whose outflow is its catchment's runoff.
        Open,
        /// A loss of the catchment's runoff over 3.4 per wet cell: a closed
        /// lake of three whole cells and a marginal one 0.4 wet.
        Closed,
        /// A loss ten times the catchment's runoff per wet cell: a closed
        /// lake of one cell under a tenth wet.
        Tiny,
        /// No runoff in the catchment: a dry pan.
        Pan,
    }

    /// A world, its network on its elevation, the discharge and the lakes.
    pub struct LakeWorld {
        pub world: World,
        pub drainage: Drainage,
        pub heights: Vec<f64>,
        pub discharge: Discharge,
        pub lakes: Lakes,
        /// Each spot and its pit's cell.
        pub spots: Vec<(Spot, u32)>,
        /// The coastal hollow's pit and the coastal cell that is its sill.
        pub coast: Option<(u32, u32)>,
    }

    /// Each land cell's runoff (m³/s): its months' factors over a mean of 1.
    pub const RUNOFF: f64 = 10.0;
    const FACTORS: [f64; 12] = [1.6, 1.4, 1.2, 1.0, 0.8, 0.6, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4];

    /// Graph distance on `world`'s terrain mesh from the cells of `from`.
    fn distance(world: &World, from: &[bool]) -> Vec<u32> {
        let mesh = &world.terrain.mesh;
        let mut d = vec![u32::MAX; from.len()];
        let mut queue = VecDeque::new();
        for (c, &f) in from.iter().enumerate() {
            if f {
                d[c] = 0;
                queue.push_back(c as u32);
            }
        }
        while let Some(c) = queue.pop_front() {
            for &m in mesh.cell_neighbors(c) {
                if d[m as usize] == u32::MAX {
                    d[m as usize] = d[c as usize] + 1;
                    queue.push_back(m);
                }
            }
        }
        d
    }

    /// The continent at small grids (4,002 terrain cells) with a bowl per
    /// spot (a cell 60 m and its neighbours 30 m below the lowest of the
    /// next ring), high inland and far apart; with `coast`, a hollow two
    /// cells from the sea (its cell at 5 m, its other neighbours at least
    /// 50 m) whose only low neighbour is a coastal cell at 20 m, so its lake
    /// spills by that sill straight into the sea, losslessly. Every land
    /// cell yields [`RUNOFF`] by the months' factors but a pan's catchment,
    /// which yields nothing; the open-water balance is 0 but in the spots'
    /// and the coastal hollow's catchments.
    pub fn lake_world(spots: &[Spot], coast: bool) -> LakeWorld {
        let mut world = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        world.set_idealized_continent();
        let mut h = world.fields.read(world.core.terrain.elevation).to_vec();
        let sea: Vec<bool> = world
            .fields
            .read(world.core.terrain.sea)
            .iter()
            .map(|&s| s != 0.0)
            .collect();
        let n = h.len();
        let to_sea = distance(&world, &sea);
        let mesh = &world.terrain.mesh;
        let mut chosen = vec![false; n];
        let mut far = vec![u32::MAX; n];
        let mut order: Vec<u32> = (0..n as u32).filter(|&c| to_sea[c as usize] >= 4).collect();
        order.sort_by(|&a, &b| h[b as usize].total_cmp(&h[a as usize]).then(a.cmp(&b)));
        let mut centres = Vec::new();
        for &c in &order {
            if centres.len() == spots.len() {
                break;
            }
            if far[c as usize] < 8 {
                continue;
            }
            let ring1: Vec<u32> = mesh.cell_neighbors(c).to_vec();
            let mut ring2: Vec<u32> = ring1
                .iter()
                .flat_map(|&r| mesh.cell_neighbors(r).iter().copied())
                .filter(|&x| x != c && !ring1.contains(&x))
                .collect();
            ring2.sort_unstable();
            ring2.dedup();
            let rim = ring2
                .iter()
                .map(|&x| h[x as usize])
                .fold(f64::INFINITY, f64::min);
            if rim <= 200.0 {
                continue;
            }
            h[c as usize] = rim - 60.0;
            for &r in &ring1 {
                h[r as usize] = rim - 30.0;
            }
            centres.push(c);
            chosen[c as usize] = true;
            far = distance(&world, &chosen);
        }
        assert_eq!(centres.len(), spots.len(), "room for every spot");
        let coast = coast.then(|| {
            let p = (0..n as u32)
                .find(|&p| to_sea[p as usize] == 2 && far[p as usize] >= 8)
                .expect("a cell two from the sea");
            let s = mesh
                .cell_neighbors(p)
                .iter()
                .copied()
                .filter(|&s| to_sea[s as usize] == 1)
                .min()
                .expect("a coastal neighbour");
            for &m in mesh.cell_neighbors(p) {
                h[m as usize] = if m == s {
                    20.0
                } else {
                    h[m as usize].max(50.0)
                };
            }
            h[p as usize] = 5.0;
            (p, s)
        });
        world.set_elevation(h);
        let heights = world.fields.read(world.core.terrain.elevation).to_vec();
        let drainage = fms_sim::drainage::build(&world);
        let routing = &drainage.routing;
        let roots = routing.roots();
        for &c in centres.iter().chain(coast.iter().map(|(p, _)| p)) {
            assert_ne!(routing.pit_at[c as usize], NONE, "cell {c} is a pit");
        }
        let catchment = |pit: u32| -> Vec<usize> { (0..n).filter(|&x| roots[x] == pit).collect() };

        let outlet = &routing.outlet;
        let land = |c: usize| if outlet[c] { 0.0 } else { 1.0 };
        let mut runoff: Vec<Vec<f64>> = FACTORS
            .iter()
            .map(|f| (0..n).map(|c| land(c) * RUNOFF * f).collect())
            .collect();
        let mut open = vec![0.0; n];
        let lossless = -4.0 * RUNOFF;
        for (&spot, &c) in spots.iter().zip(&centres) {
            let cells = catchment(c);
            let each = RUNOFF * cells.len() as f64;
            for &x in &cells {
                match spot {
                    Spot::Open => open[x] = lossless,
                    Spot::Closed => open[x] = (each / 3.4 - RUNOFF).max(0.0),
                    Spot::Tiny => open[x] = 10.0 * each,
                    Spot::Pan => {
                        for month in &mut runoff {
                            month[x] = 0.0;
                        }
                    }
                }
            }
        }
        if let Some((p, _)) = coast {
            for x in catchment(p) {
                open[x] = lossless;
            }
        }
        let open = vec![open; 12];
        let annual_runoff: Vec<f64> = (0..n)
            .map(|c| runoff.iter().map(|m| m[c]).sum::<f64>() / 12.0)
            .collect();
        let discharge = Discharge {
            flow: runoff.iter().map(|r| drainage.accumulate(r)).collect(),
            annual_flow: drainage.accumulate(&annual_runoff),
            runoff,
            annual_runoff,
            stranded: [0.0; 12],
        };
        let r2 = world.planet.params().radius.powi(2);
        let areas: Vec<f64> = world
            .terrain
            .geometry
            .cell_areas
            .iter()
            .map(|a| a * r2)
            .collect();
        let lakes = Lakes::new(
            &world.terrain.mesh,
            &drainage,
            &heights,
            &areas,
            &discharge,
            &open,
        );
        LakeWorld {
            spots: spots.iter().copied().zip(centres).collect(),
            world,
            drainage,
            heights,
            discharge,
            lakes,
            coast,
        }
    }

    /// SplitMix64: a small seeded generator, the same on every platform.
    pub struct SplitMix(pub u64);

    impl SplitMix {
        pub fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        /// Uniform on [0, 1).
        pub fn unit(&mut self) -> f64 {
            (self.next() >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// A pseudo-random world on `world`'s grids: smooth heights of a few
    /// thousand metres with noise (`noise` m), the sea below 0; each land
    /// cell's runoff pseudo-random (a share dry all year, a fifth of the
    /// rest dry each month) and its open-water balance of both signs, scaled
    /// by `open_scale`.
    pub fn random_world(
        mut world: World,
        seed: u64,
        noise: f64,
        open_scale: f64,
    ) -> (World, Drainage, Vec<f64>, Discharge, Lakes) {
        let mut rng = SplitMix(seed);
        let h: Vec<f64> = world
            .terrain
            .mesh
            .cell_centers()
            .iter()
            .map(|p| {
                1500.0 * fms_math::sin(2.0 * p.x + 1.0 - p.y) * fms_math::cos(3.0 * p.z)
                    + 700.0 * fms_math::sin(5.0 * p.y + 2.0 * p.z)
                    + 300.0
                    + noise * rng.unit()
            })
            .collect();
        world.set_elevation(h);
        let heights = world.fields.read(world.core.terrain.elevation).to_vec();
        let drainage = fms_sim::drainage::build(&world);
        let outlet = &drainage.routing.outlet;
        let n = outlet.len();
        let desert: Vec<bool> = (0..n).map(|_| rng.unit() < 0.15).collect();
        let mut runoff = vec![vec![0.0; n]; 12];
        let mut open = vec![vec![0.0; n]; 12];
        for m in 0..12 {
            for c in 0..n {
                let (r, o, s) = (rng.unit(), rng.unit(), rng.unit());
                if outlet[c] {
                    continue;
                }
                runoff[m][c] = if r < 0.2 || desert[c] { 0.0 } else { 20.0 * s };
                open[m][c] = open_scale * 20.0 * (o - 0.3);
            }
        }
        let annual_runoff: Vec<f64> = (0..n)
            .map(|c| runoff.iter().map(|m| m[c]).sum::<f64>() / 12.0)
            .collect();
        let discharge = Discharge {
            flow: runoff.iter().map(|r| drainage.accumulate(r)).collect(),
            annual_flow: drainage.accumulate(&annual_runoff),
            runoff,
            annual_runoff,
            stranded: [0.0; 12],
        };
        let r2 = world.planet.params().radius.powi(2);
        let areas: Vec<f64> = world
            .terrain
            .geometry
            .cell_areas
            .iter()
            .map(|a| a * r2)
            .collect();
        let lakes = Lakes::new(
            &world.terrain.mesh,
            &drainage,
            &heights,
            &areas,
            &discharge,
            &open,
        );
        (world, drainage, heights, discharge, lakes)
    }
}

#[cfg(test)]
mod tests {
    use super::test_worlds::{LakeWorld, RUNOFF, Spot, lake_world, random_world};
    use super::*;
    use fms_hydro::LakeKind;
    use fms_sim::WorldConfig;

    fn image_args(width: usize) -> ImageArgs {
        ImageArgs {
            width,
            range: None,
            out_dir: std::path::PathBuf::new(),
            smooth: false,
            vectors: None,
            no_arrows: false,
            arrow_spacing: 28,
        }
    }

    /// Two numbers agree to the seven significant digits printed.
    fn agrees(printed: &str, value: f64) -> bool {
        let printed: f64 = printed.parse().unwrap();
        (printed - value).abs() <= 1e-6 * value.abs()
    }

    /// The FNV-1a hash of `bytes`.
    fn fnv1a(bytes: &[u8]) -> u64 {
        bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
            (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
        })
    }

    /// The world with an open lake spilling into land, a closed lake, a
    /// one-cell closed lake, a dry pan and an open lake spilling into the
    /// sea.
    fn every_kind() -> LakeWorld {
        lake_world(&[Spot::Open, Spot::Closed, Spot::Tiny, Spot::Pan], true)
    }

    #[test]
    fn the_test_world_holds_each_kind_of_lake() {
        let lw = every_kind();
        let (l, r) = (&lw.lakes, &lw.drainage.routing);
        let pool_of = |pit: u32| l.pit_pool[r.pit_at[pit as usize] as usize];
        for &(spot, pit) in &lw.spots {
            let p = pool_of(pit);
            match spot {
                Spot::Pan => {
                    assert_eq!(p, NONE);
                    assert_eq!(l.dry, vec![r.pit_at[pit as usize]]);
                }
                Spot::Open => {
                    let pool = &l.fill.pools[p as usize];
                    assert!(pool.full && !r.outlet[pool.into as usize]);
                }
                Spot::Closed => {
                    let pool = &l.fill.pools[p as usize];
                    assert!(!pool.full && pool.cells.len() == 4);
                    let marginal = *pool.cells.last().unwrap();
                    assert!((l.fill.wet[marginal as usize] - 0.4).abs() < 1e-9);
                    assert_eq!(l.drawn(marginal), None);
                }
                Spot::Tiny => {
                    let pool = &l.fill.pools[p as usize];
                    assert!(!pool.full && pool.cells == [pit]);
                    assert!(l.fill.wet[pit as usize] < 0.5);
                    assert_eq!(l.drawn(pit), Some(p));
                }
            }
        }
        let (pit, sill) = lw.coast.unwrap();
        assert_eq!(
            (lw.heights[pit as usize], lw.heights[sill as usize]),
            (5.0, 20.0)
        );
        let p = pool_of(pit) as usize;
        let pool = &l.fill.pools[p];
        assert!(pool.full && r.outlet[pool.into as usize]);
        assert_eq!(l.exit(r, p), Some(sill));
    }

    #[test]
    fn the_lakes_table_reads_the_lakes() {
        let lw = every_kind();
        let (w, d, l) = (&lw.world, &lw.drainage, &lw.lakes);
        let r = &d.routing;
        let pools = &l.fill.pools;
        let csv = lakes_csv(w, d, l, &lw.heights);
        let mut lines = csv.lines();
        assert_eq!(lines.next().unwrap(), LAKES_HEADER);
        assert_eq!(
            LAKES_HEADER,
            "lake,kind,cell,latitude_deg,longitude_deg,cells,area_km2,level_m,depth_m,\
             volume_km3,inflow_m3s,loss_m3s,outflow_m3s,months_spilling,exit,into,end,end_cell,\
             basin_area_km2,in01,in02,in03,in04,in05,in06,in07,in08,in09,in10,in11,in12,out01,\
             out02,out03,out04,out05,out06,out07,out08,out09,out10,out11,out12"
        );
        let rows: Vec<Vec<&str>> = lines.map(|line| line.split(',').collect()).collect();
        assert_eq!(rows.len(), pools.len() + l.dry.len());
        assert_eq!((pools.len(), l.dry.len()), (4, 1));
        let mut by_area: Vec<usize> = (0..pools.len()).collect();
        by_area.sort_by(|&a, &b| pools[b].area.total_cmp(&pools[a].area).then(a.cmp(&b)));
        let basin = |e: End| l.basins.iter().find(|b| b.end == e).unwrap().area / 1e6;
        for (k, row) in rows.iter().enumerate() {
            assert_eq!(row.len(), 43, "{row:?}");
            assert_eq!(row[0], (k + 1).to_string());
            let cell: u32 = row[2].parse().unwrap();
            let (lat, lon) = lat_lon(w, cell);
            assert!(agrees(row[3], lat) && agrees(row[4], lon), "{row:?}");
            let months: Vec<f64> = row[19..].iter().map(|v| v.parse().unwrap()).collect();
            if k >= pools.len() {
                // The pan.
                let i = l.dry[0];
                assert_eq!(row[1], "pan");
                assert_eq!(cell, r.pits[i as usize].cell);
                assert!(agrees(row[7], lw.heights[cell as usize]), "{row:?}");
                for f in [5, 6, 8, 9, 10, 11, 12, 13] {
                    assert_eq!(row[f], "0", "{row:?}");
                }
                assert_eq!((row[14], row[15]), ("", ""));
                assert_eq!((row[16], row[17]), ("pan", row[2]));
                assert!(agrees(row[18], basin(End::Pan(i))), "{row:?}");
                assert!(months.iter().all(|&v| v == 0.0));
                continue;
            }
            let p = by_area[k];
            let pool = &pools[p];
            let m = &l.months[p];
            assert_eq!(row[1], if pool.full { "open" } else { "closed" });
            assert_eq!(cell, l.lowest[p]);
            assert_eq!(row[5], pool.cells.len().to_string());
            let depth = pool.level - lw.heights[cell as usize];
            for (f, v) in [
                (6, pool.area / 1e6),
                (7, pool.level),
                (8, depth),
                (9, pool.volume / 1e9),
                (10, pool.inflow),
                (11, pool.loss),
                (12, pool.outflow),
            ] {
                assert!(agrees(row[f], v), "column {f}: {row:?}");
            }
            // A closed lake's level is its marginal cell's height: a lake of
            // one cell in part wet has no depth.
            assert!(depth >= 0.0);
            assert_eq!(depth == 0.0, pool.cells.len() == 1 && !pool.full);
            let spilling = m.outflow.iter().filter(|&&q| q > 0.0).count();
            assert_eq!(row[13], spilling.to_string());
            for k in 0..12 {
                assert!(agrees(row[19 + k], m.inflow[k]), "{row:?}");
                assert!(agrees(row[31 + k], m.outflow[k]), "{row:?}");
            }
            let out: f64 = months[12..].iter().sum();
            let outflow: f64 = row[12].parse().unwrap();
            assert!((out - 12.0 * outflow).abs() <= 1e-5 * outflow, "{row:?}");
            if pool.full {
                let exit = l.exit(r, p).unwrap();
                assert_eq!(
                    (row[14], row[15]),
                    (&*exit.to_string(), &*pool.into.to_string())
                );
                assert_eq!(row[18], "");
                assert_eq!(spilling, 12);
                if r.outlet[pool.into as usize] {
                    // The coastal hollow: by its sill into the sea.
                    assert_eq!(Some((pool.cells[0], exit)), lw.coast);
                    assert_eq!((row[16], row[17]), ("sea", &*exit.to_string()));
                } else {
                    let mouth = d.mouth[pool.into as usize];
                    assert_eq!((row[16], row[17]), ("sea", &*mouth.to_string()));
                }
                // Lossless: it passes on its catchment's runoff.
                let roots = r.roots();
                let catchment = (0..roots.len())
                    .filter(|&c| roots[c] == l.lowest[p])
                    .count();
                assert!(agrees(row[12], RUNOFF * catchment as f64), "{row:?}");
            } else {
                assert_eq!((row[14], row[15]), ("", ""));
                assert_eq!((row[16], row[17]), ("lake", row[2]));
                assert!(agrees(row[18], basin(End::Lake(p as u32))), "{row:?}");
                assert_eq!(spilling, 0);
                assert!(months[12..].iter().all(|&v| v == 0.0));
            }
        }
        // The lakes by area, the largest first.
        let areas: Vec<f64> = rows[..pools.len()]
            .iter()
            .map(|r| r[6].parse().unwrap())
            .collect();
        assert!(areas.windows(2).all(|a| a[0] >= a[1]));

        // Every lake and pan has one row.
        let mut listed: Vec<(&str, u32)> =
            rows.iter().map(|r| (r[1], r[2].parse().unwrap())).collect();
        listed.sort_unstable();
        let mut expected: Vec<(&str, u32)> = (0..pools.len())
            .map(|p| (if pools[p].full { "open" } else { "closed" }, l.lowest[p]))
            .chain(l.dry.iter().map(|&i| ("pan", r.pits[i as usize].cell)))
            .collect();
        expected.sort_unstable();
        assert_eq!(listed, expected);

        // The rows' areas and losses sum to the summary's.
        let summary = crate::drainage::lakes_summary(w, d, Some(l));
        let line = summary.lines().next().unwrap();
        let numbers: Vec<f64> = line
            .split([' ', ','])
            .filter_map(|t| t.parse().ok())
            .collect();
        // open, km², m³/s; closed, km², m³/s; pans; km²; percent.
        let sum = |kind: &str, f: usize| -> f64 {
            rows.iter()
                .filter(|r| r[1] == kind)
                .map(|r| r[f].parse::<f64>().unwrap())
                .sum()
        };
        let near = |a: f64, b: f64| (a - b).abs() <= 2e-6 * b.abs();
        assert_eq!(numbers[0] as usize, 2, "{line}");
        assert!(near(sum("open", 6), numbers[1]), "{line}");
        assert!(near(sum("open", 11), numbers[2]), "{line}");
        assert_eq!(numbers[3] as usize, 2, "{line}");
        assert!(near(sum("closed", 6), numbers[4]), "{line}");
        assert!(near(sum("closed", 11), numbers[5]), "{line}");
        assert_eq!(numbers[6] as usize, 1, "{line}");
    }

    #[test]
    fn the_lakes_table_of_the_test_world_is_pinned() {
        // The pinned table of `every_kind`, taken when the table was first
        // written (M3 step 6.4). Re-pinned only when the routing, the lakes
        // or the table's rules change.
        const PINNED: u64 = 0x9b1d_ef79_ddec_6fde;
        let lw = every_kind();
        let csv = lakes_csv(&lw.world, &lw.drainage, &lw.lakes, &lw.heights);
        let hash = fnv1a(csv.as_bytes());
        assert_eq!(hash, PINNED, "lakes.csv hashes to {hash:#018x}\n{csv}");
    }

    #[test]
    fn the_palettes_keep_the_lakes_basins_and_sea_apart() {
        let p = basins_palette();
        let mut all: Vec<[u8; 3]> = SEA_BASIN_COLORS
            .iter()
            .chain(&CLOSED_BASIN_COLORS)
            .copied()
            .collect();
        all.extend([OPEN_LAKE_COLOR, CLOSED_LAKE_COLOR, SEA_COLOR]);
        let mut distinct = all.clone();
        distinct.sort_unstable();
        distinct.dedup();
        assert_eq!(distinct.len(), all.len());
        let far = |a: [u8; 3], b: [u8; 3]| {
            let d: i32 = (0..3)
                .map(|k| (i32::from(a[k]) - i32::from(b[k])).pow(2))
                .sum();
            d >= 60 * 60
        };
        for lake in [OPEN_LAKE_COLOR, CLOSED_LAKE_COLOR] {
            for &c in all.iter().filter(|&&c| c != lake) {
                assert!(far(lake, c), "{lake:?} and {c:?}");
            }
        }
        // Every basin's colour stands clear of the sea's, which every coast
        // meets, and of each other.
        let apart = |a: [u8; 3], b: [u8; 3]| {
            let d: i32 = (0..3)
                .map(|k| (i32::from(a[k]) - i32::from(b[k])).pow(2))
                .sum();
            d >= 40 * 40
        };
        let basins: Vec<[u8; 3]> = SEA_BASIN_COLORS
            .iter()
            .chain(&CLOSED_BASIN_COLORS)
            .copied()
            .collect();
        for (i, &a) in basins.iter().enumerate() {
            assert!(far(a, SEA_COLOR), "{a:?} and the sea");
            for &b in &basins[i + 1..] {
                assert!(apart(a, b), "{a:?} and {b:?}");
            }
        }
        for (k, &c) in SEA_BASIN_COLORS.iter().enumerate() {
            assert_eq!(p[SEA_BASINS as usize + k], c);
        }
        for (k, &c) in CLOSED_BASIN_COLORS.iter().enumerate() {
            assert_eq!(p[CLOSED_BASINS as usize + k], c);
        }
        assert_eq!(p[OPEN_LAKE as usize], OPEN_LAKE_COLOR);
        assert_eq!(p[CLOSED_LAKE as usize], CLOSED_LAKE_COLOR);
        assert_eq!(p[MISSING as usize], SEA_COLOR);
    }

    /// Every pixel of a basins map against its rule: the sea's, a drawn
    /// lake's, else its cell's basin's colour.
    fn check_basins_map(
        w: &World,
        lakes: Option<&Lakes>,
        colors: &BasinColors,
        pixels: &[u8],
        width: usize,
    ) {
        let raster = CellRaster::new(&w.terrain, width, false);
        let kinds = lakes.map(drawn_kinds);
        for (i, &px) in pixels[..raster.width * raster.height].iter().enumerate() {
            let c = raster.main_cell(i) as usize;
            let b = colors.basin_of[c];
            let want = match kinds.as_ref().and_then(|k| k[c]) {
                _ if b == NONE => MISSING,
                Some(LakeKind::Open) => OPEN_LAKE,
                Some(LakeKind::Closed) => CLOSED_LAKE,
                None => colors.index[b as usize],
            };
            assert_eq!(px, want, "pixel {i}, cell {c}");
        }
    }

    #[test]
    fn the_basins_map_colours_each_basin_by_where_its_water_ends() {
        let lw = every_kind();
        let (w, d, l) = (&lw.world, &lw.drainage, &lw.lakes);
        let outlet = &d.routing.outlet;
        let colors = basin_colors(w, d, Some(l));
        let ends: Vec<(End, f64)> = l.basins.iter().map(|b| (b.end, b.area)).collect();
        assert_eq!(colors.basins, ends);
        assert_eq!(colors.fallbacks, 0);
        let closed: usize = ends.iter().filter(|e| is_closed(e.0)).count();
        assert_eq!(closed, 3);
        let mesh = &w.terrain.mesh;
        let mut pairs = 0;
        for (a, &sea) in outlet.iter().enumerate() {
            if sea {
                assert_eq!(colors.basin_of[a], NONE);
                continue;
            }
            let ba = colors.basin_of[a] as usize;
            assert_eq!(colors.basins[ba].0, l.end[a].unwrap());
            let index = colors.index[ba];
            if is_closed(colors.basins[ba].0) {
                assert!((CLOSED_BASINS..OPEN_LAKE).contains(&index));
            } else {
                assert!(index < CLOSED_BASINS);
            }
            for &b in mesh.cell_neighbors(a as u32) {
                let bb = colors.basin_of[b as usize];
                if bb == NONE || bb as usize == ba {
                    continue;
                }
                if is_closed(colors.basins[bb as usize].0) == is_closed(colors.basins[ba].0) {
                    pairs += 1;
                    assert_ne!(colors.index[bb as usize], index, "cells {a} and {b}");
                }
            }
        }
        assert!(pairs > 0);

        // The map, the same on one thread and on four (the world made in
        // each pool, as it is not shared between threads); its legend keys
        // both lakes.
        let image = image_args(1024);
        let on = |threads: usize, with_lakes: bool| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let lw = every_kind();
                    let lakes = with_lakes.then_some(&lw.lakes);
                    basins_image(&lw.world, &lw.drainage, lakes, &image)
                })
        };
        let (pixels, height, palette) = on(1, true);
        assert_eq!(
            (pixels.len(), height),
            (1024 * (512 + FOOTER), 512 + FOOTER)
        );
        assert_eq!(palette, basins_palette());
        assert!(on(4, true) == (pixels.clone(), height, palette));
        assert!(basins_image(w, d, Some(l), &image).0 == pixels);
        check_basins_map(w, Some(l), &colors, &pixels, 1024);
        let legend = &pixels[1024 * 512..];
        assert!(legend.contains(&OPEN_LAKE) && legend.contains(&CLOSED_LAKE));

        // With no lakes: the terrain's mouths, every basin the sea's, and no
        // lake drawn or keyed.
        let none = basin_colors(w, d, None);
        for c in (0..outlet.len()).filter(|&c| !outlet[c]) {
            let b = none.basin_of[c] as usize;
            assert_eq!(none.basins[b].0, End::Sea(d.mouth[c]));
        }
        assert_eq!(none.basins.len(), d.basins.len());
        assert!(none.index.iter().all(|&k| k < CLOSED_BASINS));
        let (pixels, _, _) = on(1, false);
        assert!(on(4, false).0 == pixels);
        check_basins_map(w, None, &none, &pixels, 1024);
        assert!(!pixels.contains(&OPEN_LAKE) && !pixels.contains(&CLOSED_LAKE));

        // A world of open lakes alone keys no closed one.
        let open = lake_world(&[Spot::Open], true);
        let (pixels, _, _) = basins_image(&open.world, &open.drainage, Some(&open.lakes), &image);
        let legend = &pixels[1024 * 512..];
        assert!(legend.contains(&OPEN_LAKE) && !pixels.contains(&CLOSED_LAKE));
    }

    /// The pseudo-random worlds: seed, noise (m), open water's scale.
    const RANDOM: [(u64, f64, f64); 5] = [
        (11, 300.0, 1.0),
        (12, 3000.0, 0.3),
        (13, 300.0, 4.0),
        (14, 1000.0, 0.0),
        (15, 3000.0, 2.0),
    ];

    /// `make` of one pseudo-random world, run in a pool of `threads`
    /// threads, the world made there too (it is not shared between threads).
    fn in_pool<R: Send>(
        threads: usize,
        (seed, noise, scale): (u64, f64, f64),
        make: impl Fn(&World, &Drainage, &[f64], &fms_hydro::Discharge, &Lakes) -> R + Sync,
    ) -> R {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| {
                let world = World::new(WorldConfig {
                    terrain_frequency: 20,
                    climate_frequency: 8,
                    ..WorldConfig::default()
                });
                let (w, d, heights, q, l) = random_world(world, seed, noise, scale);
                make(&w, &d, &heights, &q, &l)
            })
    }

    type Map = (Vec<u8>, usize, [[u8; 3]; 256]);

    #[test]
    fn every_pseudo_random_world_gives_its_river_maps_and_table_the_same_on_any_thread_count() {
        let image = image_args(256);
        // The river maps with and without lakes and the table, at two
        // thresholds; and the lakes' kinds.
        let outputs =
            |w: &World, d: &Drainage, heights: &[f64], q: &fms_hydro::Discharge, l: &Lakes| {
                let ice: Vec<bool> = (0..q.annual_flow.len()).map(|c| c % 7 == 0).collect();
                let csv = lakes_csv(w, d, l, heights);
                assert_eq!(csv.lines().count(), 1 + l.fill.pools.len() + l.dry.len());
                let maps: Vec<(Map, Map, String)> = [20.0, 500.0]
                    .iter()
                    .map(|&t| {
                        (
                            crate::rivers::lake_rivers_image(w, d, l, &ice, t, &image),
                            crate::rivers::rivers_image(w, d, &q.annual_flow, &ice, t, &image),
                            lakes_csv(w, d, l, heights),
                        )
                    })
                    .collect();
                let full = l.fill.pools.iter().filter(|p| p.full).count();
                (maps, [full, l.fill.pools.len() - full, l.dry.len()])
            };
        let mut total = [0; 3];
        for world in RANDOM {
            let one = in_pool(1, world, outputs);
            assert!(one == in_pool(4, world, outputs), "{world:?}");
            for (t, c) in total.iter_mut().zip(one.1) {
                *t += c;
            }
        }
        let [open, closed, pans] = total;
        eprintln!("open {open}, closed {closed}, pans {pans}");
        assert!(open > 0 && closed > 0 && pans > 0);
    }

    #[test]
    fn every_pseudo_random_world_gives_its_basins_maps_the_same_on_any_thread_count() {
        let image = image_args(256);
        // The basins maps with and without lakes, each checked pixel by
        // pixel; and the colouring's fallbacks.
        let outputs = |w: &World, d: &Drainage, _: &[f64], _: &fms_hydro::Discharge, l: &Lakes| {
            let with = basins_image(w, d, Some(l), &image);
            let without = basins_image(w, d, None, &image);
            let (a, b) = (basin_colors(w, d, Some(l)), basin_colors(w, d, None));
            check_basins_map(w, Some(l), &a, &with.0, 256);
            check_basins_map(w, None, &b, &without.0, 256);
            (with, without, a.fallbacks + b.fallbacks)
        };
        let mut fallbacks = 0;
        for world in RANDOM {
            let one = in_pool(1, world, outputs);
            assert!(one == in_pool(4, world, outputs), "{world:?}");
            fallbacks += one.2;
        }
        eprintln!("fallbacks {fallbacks}");
    }
}
