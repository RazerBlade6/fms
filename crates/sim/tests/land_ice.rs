//! A world's land ice from its bedrock (`bedrock = PATH`): on synthetic PNG
//! rasters with known answers, a terrain cell is ice where it is land and
//! its surface stands more than 1 m above its bedrock, wherever the world's
//! sea level is; the ice follows the terrain's turn; and a bedrock of
//! another size than the heightmap gives the ice of one of the same size,
//! away from the edges the resampling blurs.

use std::io::BufWriter;
use std::path::{Path, PathBuf};

use fms_grid::coords::to_lat_lon;
use fms_grid::spherical::arc_length;
use fms_sim::world_file::parse;
use fms_sim::{GridOptions, LandIce, World, WorldSettings};
use fms_worldgen::Turn;
use glam::DVec3;

const GRID: GridOptions = GridOptions {
    terrain_frequency: 32,
    climate_frequency: 8,
    steps_per_day: 48,
};

/// The rasters' shape is drawn on this grid of pixels (columns, rows):
/// each pixel 2.8125° square, every raster a multiple of it.
const COARSE: (usize, usize) = (128, 64);

/// The PNGs' range: grey `g` is `g / 2 − 50` m, exactly.
const RANGE: &str = "-50,77.5";

/// Greys: land at 50 m, sea at −30 m; under the thick ice 0 m (50 m of
/// ice), under the thin 49.5 m (0.5 m), the raised bedrock 60 m (above
/// the surface), and under the sea −50 m.
const LAND: u8 = 200;
const SEA: u8 = 40;
const UNDER_THICK: u8 = 100;
const UNDER_THIN: u8 = 199;
const RAISED: u8 = 220;
const UNDER_SEA: u8 = 0;

/// A box of the coarse grid's pixels: rows `rows.0..rows.1` from the north,
/// columns `cols.0..cols.1` from 180° W.
#[derive(Clone, Copy)]
struct Patch {
    rows: (usize, usize),
    cols: (usize, usize),
}

/// The land: everything north of 22.5° S.
const LAND_ROWS: usize = 40;
/// The thick ice: 22.5–67.5° N, 157.5–67.5° W.
const THICK: Patch = Patch {
    rows: (8, 24),
    cols: (8, 40),
};
/// The thin ice: 22.5–67.5° N, 45° W–22.5° E.
const THIN: Patch = Patch {
    rows: (8, 24),
    cols: (48, 72),
};
/// The raised bedrock: 22.5–67.5° N, 45–112.5° E.
const ABOVE: Patch = Patch {
    rows: (8, 24),
    cols: (80, 104),
};
/// A bedrock below the sea floor: 39.4–67.5° S, 157.5–112.5° W.
const UNDER_THE_SEA: Patch = Patch {
    rows: (46, 56),
    cols: (8, 24),
};

impl Patch {
    fn holds(&self, col: usize, row: usize) -> bool {
        (self.rows.0..self.rows.1).contains(&row) && (self.cols.0..self.cols.1).contains(&col)
    }

    /// Its bounds in degrees: south, north, west, east.
    fn degrees(&self) -> [f64; 4] {
        let step = 180.0 / COARSE.1 as f64;
        [
            90.0 - step * self.rows.1 as f64,
            90.0 - step * self.rows.0 as f64,
            -180.0 + step * self.cols.0 as f64,
            -180.0 + step * self.cols.1 as f64,
        ]
    }
}

/// The heightmap's grey at a coarse pixel.
fn surface(_col: usize, row: usize) -> u8 {
    if row < LAND_ROWS { LAND } else { SEA }
}

/// The bedrock's grey at a coarse pixel: the surface, but under the
/// patches.
fn bedrock(col: usize, row: usize) -> u8 {
    if THICK.holds(col, row) {
        UNDER_THICK
    } else if THIN.holds(col, row) {
        UNDER_THIN
    } else if ABOVE.holds(col, row) {
        RAISED
    } else if UNDER_THE_SEA.holds(col, row) {
        UNDER_SEA
    } else {
        surface(col, row)
    }
}

/// A greyscale PNG of `scale` times the coarse grid's size (½ for half),
/// each pixel `grey` at the coarse pixel it lies in.
fn write_png(path: &Path, scale: f64, grey: fn(usize, usize) -> u8) {
    let (w, h) = (
        (COARSE.0 as f64 * scale) as usize,
        (COARSE.1 as f64 * scale) as usize,
    );
    let bytes: Vec<u8> = (0..h)
        .flat_map(|row| (0..w).map(move |col| (col, row)))
        .map(|(col, row)| grey(col * COARSE.0 / w, row * COARSE.1 / h))
        .collect();
    let file = std::fs::File::create(path).unwrap();
    let mut enc = png::Encoder::new(BufWriter::new(file), w as u32, h as u32);
    enc.set_color(png::ColorType::Grayscale);
    enc.set_depth(png::BitDepth::Eight);
    enc.write_header()
        .unwrap()
        .write_image_data(&bytes)
        .unwrap();
}

/// A fresh directory under the system's temporary one, removed when
/// dropped, holding the heightmap (`surface.png`, twice the coarse size)
/// and bedrocks of half, one, two and four times its size (`bedrock-S.png`).
struct Rasters(PathBuf);

impl Rasters {
    fn new(name: &str) -> Self {
        let dir =
            std::env::temp_dir().join(format!("fms-sim-land-ice-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        write_png(&dir.join("surface.png"), 2.0, surface);
        for (scale, label) in [(1.0, "half"), (2.0, "same"), (4.0, "double")] {
            write_png(&dir.join(format!("bedrock-{label}.png")), scale, bedrock);
        }
        Self(dir)
    }

    /// The world with `bedrock-LABEL.png` and the further keys `extra`.
    fn settings(&self, label: &str, extra: &str) -> WorldSettings {
        let text = format!(
            "heightmap = surface.png\nheightmap-range = {RANGE}\nbedrock = bedrock-{label}.png\n\
             {extra}"
        );
        parse(&text, "test.world", &self.0).unwrap()
    }
}

impl Drop for Rasters {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The world and its land ice.
fn build(settings: &WorldSettings) -> (World, LandIce) {
    let (world, _) = settings.build(GRID).unwrap();
    let (ice, import) = settings.land_ice(&world).unwrap().expect("a bedrock");
    assert!(import.size.0 > 0 && import.size.1 > 0);
    (world, ice)
}

/// How a cell's cap lies against a region.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Lies {
    Inside,
    Outside,
    /// Across its edge: the resampling may blend the two sides.
    Across,
}

/// Each terrain cell's reach: the largest arc (rad) from its centre to its
/// vertices, so the whole cell lies within it of the centre.
fn reach(w: &World) -> Vec<f64> {
    let mesh = &w.terrain.mesh;
    let (centers, vertices) = (mesh.cell_centers(), mesh.vertices());
    (0..mesh.n_cells())
        .map(|c| {
            mesh.cell_vertices(c as u32)
                .iter()
                .map(|&v| arc_length(centers[c], vertices[v as usize]))
                .fold(0.0, f64::max)
        })
        .collect()
}

/// How the cap of `radius` (rad) about `p` (in the terrain's frame) lies
/// against the box `[south, north, west, east]` (degrees; a west of −180
/// and an east of 180 span every longitude).
fn lies(p: DVec3, radius: f64, [south, north, west, east]: [f64; 4]) -> Lies {
    let (lat, lon) = to_lat_lon(p);
    let (lat, lon, r) = (lat.to_degrees(), lon.to_degrees(), radius.to_degrees());
    let every_lon = west <= -180.0 && east >= 180.0;
    let half_width = if lat.abs() + r >= 90.0 {
        180.0
    } else {
        let ratio = fms_math::sin(radius) / fms_math::cos(lat.to_radians());
        if ratio >= 1.0 {
            180.0
        } else {
            fms_math::asin(ratio).to_degrees()
        }
    };
    let inside_lon = every_lon || (lon - half_width >= west && lon + half_width <= east);
    let outside_lon = !every_lon && (lon + half_width < west || lon - half_width > east);
    if lat - r >= south && lat + r <= north && inside_lon {
        Lies::Inside
    } else if lat + r < south || lat - r > north || outside_lon {
        Lies::Outside
    } else {
        Lies::Across
    }
}

/// The land's box: north of 22.5° S.
fn land_box() -> [f64; 4] {
    [
        90.0 - 180.0 / COARSE.1 as f64 * LAND_ROWS as f64,
        90.0,
        -180.0,
        180.0,
    ]
}

/// How far (rad) beyond a cell's reach the resampling may reach: a cell
/// with no pixel centre inside it takes a bilinear sample between the
/// pixels about its centre, so two of the coarsest pixels.
const MARGIN: f64 = 2.0 * std::f64::consts::PI / COARSE.0 as f64 * 2.0;

/// Each terrain cell's centre in the terrain's frame and its cap's radius.
fn caps(w: &World, turn: Option<&Turn>) -> Vec<(DVec3, f64)> {
    w.terrain
        .mesh
        .cell_centers()
        .iter()
        .zip(reach(w))
        .map(|(&p, r)| (turn.map_or(p, |t| t.terrain_from_world(p)), r + MARGIN))
        .collect()
}

/// The ice is where the thick patch's land is: every cell wholly inside it
/// on land is ice, every cell wholly outside it is not, and ice is land.
/// Returns the count of cells inside.
fn check_ice_on_the_thick_patch(w: &World, ice: &LandIce, turn: Option<&Turn>) -> usize {
    let sea = w.fields.read(w.core.terrain.sea);
    let mut inside = 0;
    for (c, &(p, r)) in caps(w, turn).iter().enumerate() {
        if ice.terrain[c] {
            assert_eq!(sea[c], 0.0, "{c}: ice on the sea");
        }
        match lies(p, r, THICK.degrees()) {
            Lies::Inside => {
                assert_eq!(lies(p, r, land_box()), Lies::Inside);
                assert!(ice.terrain[c], "{c}: no ice inside the thick patch");
                inside += 1;
            }
            Lies::Outside => assert!(!ice.terrain[c], "{c}: ice outside the thick patch"),
            Lies::Across => {}
        }
    }
    assert!(inside >= 20, "{inside} cells inside the thick patch");
    inside
}

/// The climate cells start as ice sheets only where their land is ice:
/// none without land, none whose children all lie outside the thick
/// patch, and some.
fn check_climate_cells(w: &World, ice: &LandIce, turn: Option<&Turn>) {
    let land = w.fields.read(w.core.terrain.land_fraction);
    let caps = caps(w, turn);
    let parents = w.two_level.parents();
    let mut outside = vec![true; ice.climate.len()];
    for (c, &(p, r)) in caps.iter().enumerate() {
        if lies(p, r, THICK.degrees()) != Lies::Outside {
            outside[parents[c] as usize] = false;
        }
    }
    for (k, &iced) in ice.climate.iter().enumerate() {
        if land[k] == 0.0 || outside[k] {
            assert!(!iced, "climate cell {k}");
        }
    }
    assert!(ice.climate_cells() > 0, "no climate cell starts iced");
}

#[test]
fn the_ice_is_the_land_where_the_surface_stands_above_its_bedrock() {
    let rasters = Rasters::new("patch");
    let (world, ice) = build(&rasters.settings("same", ""));
    check_ice_on_the_thick_patch(&world, &ice, None);
    check_climate_cells(&world, &ice, None);
    // The thin patch (0.5 m), the raised bedrock and the sea bear no ice:
    // the thick patch's is all there is.
    let caps = caps(&world, None);
    for (c, &(p, r)) in caps.iter().enumerate() {
        for patch in [THIN, ABOVE, UNDER_THE_SEA] {
            if lies(p, r, patch.degrees()) != Lies::Outside {
                assert!(!ice.terrain[c], "{c}");
            }
        }
    }
    // Each of those patches lies over cells of its own.
    for patch in [THIN, ABOVE, UNDER_THE_SEA] {
        assert!(
            caps.iter()
                .any(|&(p, r)| lies(p, r, patch.degrees()) == Lies::Inside)
        );
    }
    // The sea level shifts the surface and the bedrock alike: the same ice
    // with the land drowned to 30 m or raised to 70 m.
    for level in ["sea-level = 20\n", "sea-level = -20\n"] {
        let (shifted, shifted_ice) = build(&rasters.settings("same", level));
        assert_ne!(shifted.sea().level, 0.0);
        assert_eq!(shifted_ice, ice, "{level}");
    }
    // A bedrock that is the heightmap is no ice.
    let (_, none) = build(
        &parse(
            &format!("heightmap = surface.png\nheightmap-range = {RANGE}\nbedrock = surface.png\n"),
            "test.world",
            &rasters.0,
        )
        .unwrap(),
    );
    assert!(none.terrain.iter().all(|&i| !i));
    assert_eq!(none.climate_cells(), 0);
}

#[test]
fn a_turned_worlds_ice_lands_where_its_turned_patch_does() {
    let rasters = Rasters::new("turned");
    let (_, unturned) = build(&rasters.settings("same", ""));
    for pole in ["0,0", "37,-122"] {
        let settings = rasters.settings("same", &format!("north-pole = {pole}\n"));
        let turn = settings.turn().expect("a turn");
        let (world, ice) = build(&settings);
        check_ice_on_the_thick_patch(&world, &ice, Some(&turn));
        check_climate_cells(&world, &ice, Some(&turn));
        assert_ne!(ice.terrain, unturned.terrain, "{pole}");
    }
}

#[test]
fn a_bedrock_of_another_size_gives_the_same_ice_away_from_the_edges() {
    let rasters = Rasters::new("sizes");
    let (world, same) = build(&rasters.settings("same", ""));
    let regions = [
        THICK.degrees(),
        THIN.degrees(),
        ABOVE.degrees(),
        UNDER_THE_SEA.degrees(),
        land_box(),
    ];
    // The terrain cells clear of every edge, and the climate cells whose
    // children all are.
    let caps = caps(&world, None);
    let clear: Vec<bool> = caps
        .iter()
        .map(|&(p, r)| regions.iter().all(|&b| lies(p, r, b) != Lies::Across))
        .collect();
    let mut clear_climate = vec![true; same.climate.len()];
    for (c, &parent) in world.two_level.parents().iter().enumerate() {
        if !clear[c] {
            clear_climate[parent as usize] = false;
        }
    }
    let clear_count = clear.iter().filter(|&&c| c).count();
    assert!(clear_count > clear.len() / 2, "{clear_count} clear");
    assert!((0..same.climate.len()).any(|k| clear_climate[k] && same.climate[k]));
    for label in ["half", "double"] {
        let (_, other) = build(&rasters.settings(label, ""));
        for c in (0..clear.len()).filter(|&c| clear[c]) {
            assert_eq!(
                other.terrain[c], same.terrain[c],
                "{label}: terrain cell {c}"
            );
        }
        for k in (0..same.climate.len()).filter(|&k| clear_climate[k]) {
            assert_eq!(
                other.climate[k], same.climate[k],
                "{label}: climate cell {k}"
            );
        }
    }
}
