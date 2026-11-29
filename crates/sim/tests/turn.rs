//! Turning the terrain (`north-pole = LAT,LON`): a latitude of 90 is the
//! world as before, bit for bit; the turned continent is the continent read
//! at the turned cell centres, with the unturned sea's share to within the
//! resolution; and a sea level placed on it is the unturned one's.

use std::io::BufWriter;
use std::path::{Path, PathBuf};

use fms_grid::coords::to_lat_lon;
use fms_grid::spherical::arc_length;
use fms_sim::world_file::{self, parse};
use fms_sim::{GridOptions, World, WorldSettings};
use fms_worldgen::{Continent, Turn};

const GRID: GridOptions = GridOptions {
    terrain_frequency: 20,
    climate_frequency: 8,
    steps_per_day: 48,
};

fn settings(text: &str) -> WorldSettings {
    parse(text, "test.world", Path::new("")).unwrap()
}

/// Every terrain field, as bits.
fn terrain_bits(w: &World) -> Vec<Vec<u64>> {
    let t = w.core.terrain;
    [
        t.elevation,
        t.slope,
        t.sea,
        t.land_fraction,
        t.surface_height,
        t.surface_height_stddev,
        t.mean_slope,
    ]
    .into_iter()
    .map(|id| w.fields.read(id).iter().map(|v| v.to_bits()).collect())
    .collect()
}

/// A fresh directory under the system's temporary one, removed when
/// dropped.
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("fms-sim-turn-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A 64×32 greyscale PNG: bands of sea with a ramp of land between them.
fn write_ramp_png(path: &Path) {
    let (w, h) = (64u32, 32u32);
    let bytes: Vec<u8> = (0..w * h)
        .map(|i| {
            if (i / w) % 8 < 3 {
                0
            } else {
                (i % w * 4) as u8
            }
        })
        .collect();
    let mut enc = png::Encoder::new(BufWriter::new(std::fs::File::create(path).unwrap()), w, h);
    enc.set_color(png::ColorType::Grayscale);
    enc.set_depth(png::BitDepth::Eight);
    enc.write_header()
        .unwrap()
        .write_image_data(&bytes)
        .unwrap();
}

#[test]
fn a_north_pole_at_latitude_90_is_the_default_world_bit_for_bit() {
    let dir = TempDir::new("ninety");
    write_ramp_png(&dir.0.join("ramp.png"));
    let terrains = [
        "continent = true\n",
        "heightmap = ramp.png\nheightmap-range = -2000,3000\n",
    ];
    for terrain in terrains {
        let file = dir.0.join("default.world");
        std::fs::write(&file, terrain).unwrap();
        let default = world_file::read(&file).unwrap();
        let (b, _) = default.build(GRID).unwrap();
        for pole in ["90,0", "90,123", "90,-400"] {
            std::fs::write(&file, format!("{terrain}north-pole = {pole}\n")).unwrap();
            let explicit = world_file::read(&file).unwrap();
            assert!(explicit.turn().is_none(), "{pole}");
            let (a, _) = explicit.build(GRID).unwrap();
            assert_eq!(terrain_bits(&a), terrain_bits(&b), "{terrain:?} {pole}");
            assert_eq!(a.sea(), b.sea());
        }
    }
}

/// Each cell's reach: the largest arc from its centre to its vertices,
/// so the whole cell lies within it of the centre.
fn reach(w: &World) -> Vec<f64> {
    let mesh = &w.terrain.mesh;
    let (centers, vertices) = (mesh.cell_centers(), mesh.vertices());
    (0..mesh.n_cells())
        .map(|c| {
            mesh.cell_vertices(c as u32)
                .iter()
                .map(|&v| arc_length(centers[c], vertices[v as usize]))
                .fold(0.0, f64::max)
                * (1.0 + 1e-9)
        })
        .collect()
}

/// The area (unit sphere) of the cells the continent's coast may cross,
/// in the continent's frame: those whose cap of their reach, in its
/// latitude–longitude bounding box, is neither wholly inside the
/// continent's box nor wholly outside it. Every other cell is all land or
/// all sea, so the land's share counted by cell centres differs from the
/// continent's true share of the sphere by at most this over 4π.
fn coastal_area(w: &World, turn: Option<&Turn>) -> f64 {
    let c = Continent::default();
    let reach = reach(w);
    let areas = &w.terrain.geometry.cell_areas;
    w.terrain
        .mesh
        .cell_centers()
        .iter()
        .enumerate()
        .filter(|&(cell, &p)| {
            let p = turn.map_or(p, |t| t.terrain_from_world(p));
            let (lat, lon) = to_lat_lon(p);
            let rho = reach[cell];
            let (lat, lon, rho_deg) = (lat.to_degrees(), lon.to_degrees(), rho.to_degrees());
            let half_width = if lat.abs() + rho_deg >= 90.0 {
                180.0
            } else {
                let ratio = fms_math::sin(rho) / fms_math::cos(lat.to_radians());
                if ratio >= 1.0 {
                    180.0
                } else {
                    fms_math::asin(ratio).to_degrees()
                }
            };
            // The continent's longitudes are centred on 0.
            let centre_lon = 0.5 * (c.west_deg + c.east_deg);
            let half_lon = 0.5 * (c.east_deg - c.west_deg);
            let off = (lon - centre_lon + 180.0).rem_euclid(360.0) - 180.0;
            let inside = lat - rho_deg >= c.south_deg
                && lat + rho_deg <= c.north_deg
                && off.abs() + half_width <= half_lon;
            let outside = lat + rho_deg < c.south_deg
                || lat - rho_deg > c.north_deg
                || off.abs() - half_width > half_lon;
            !inside && !outside
        })
        .map(|(cell, _)| areas[cell])
        .sum()
}

#[test]
fn the_turned_continent_is_the_continent_read_at_the_turned_centres() {
    let (unturned, _) = settings("continent = true\n").build(GRID).unwrap();
    let total: f64 = unturned.terrain.geometry.cell_areas.iter().sum();
    let unturned_coast = coastal_area(&unturned, None);
    for pole in [(0.0, 0.0), (37.0, -122.0), (-90.0, 0.0), (-12.5, 200.0)] {
        let s = settings(&format!(
            "continent = true\nnorth-pole = {},{}\n",
            pole.0, pole.1
        ));
        let turn = Turn::new(pole.0, pole.1).unwrap().unwrap();
        assert_eq!(s.turn(), Some(turn));
        let (w, _) = s.build(GRID).unwrap();
        let elevation = w.fields.read(w.core.terrain.elevation);
        for (cell, &p) in w.terrain.mesh.cell_centers().iter().enumerate() {
            let expected = Continent::default().elevation_at(turn.terrain_from_world(p));
            assert_eq!(
                elevation[cell].to_bits(),
                expected.to_bits(),
                "{pole:?} {cell}"
            );
        }
        // Both shares are within their coastal cells' area of the
        // continent's own: within the sum of the two of each other.
        let bound = (unturned_coast + coastal_area(&w, Some(&turn))) / total;
        let difference = (w.sea().share - unturned.sea().share).abs();
        assert!(
            difference <= bound,
            "{pole:?}: shares {} and {}, bound {bound}",
            w.sea().share,
            unturned.sea().share
        );
        assert!(w.sea().share < 1.0 && w.sea().share > 0.8);
    }
}

/// The distinct heights of a world's terrain (elevation plus sea level),
/// and the gap between two of them that holds the sea level.
fn gap_of_level(w: &World) -> (f64, f64) {
    let level = w.sea().level;
    let mut z: Vec<f64> = w
        .fields
        .read(w.core.terrain.elevation)
        .iter()
        .map(|e| e + level)
        .collect();
    z.sort_by(f64::total_cmp);
    z.dedup();
    let k = z.partition_point(|&h| h <= level);
    assert!(
        k > 0 && k < z.len(),
        "the level {level} is between two heights"
    );
    (z[k - 1], z[k])
}

#[test]
fn a_level_placed_on_the_turned_continent_is_the_unturned_ones() {
    // Targets whose level falls in a wide gap of the heights: between the
    // ocean floor and the plain (-1900 m), and just over the plain's
    // heights of exactly 200 m (0.9: the plain under water, 90.5% sea,
    // in every turn). Above that, in the ridge's tails and on the ridge,
    // the heights are closer together than the share's resolution (at 0.95
    // the unturned level is 207.57 m in a gap of 0.19 m, the 0,0 turn's
    // 210.39 m), and the two levels may lie several gaps apart.
    for target in [0.5, 0.9] {
        let (unturned, _) = settings(&format!("continent = true\nocean-fraction = {target}\n"))
            .build(GRID)
            .unwrap();
        for pole in ["0,0", "37,-122", "-90,0"] {
            let (turned, _) = settings(&format!(
                "continent = true\nnorth-pole = {pole}\nocean-fraction = {target}\n"
            ))
            .build(GRID)
            .unwrap();
            let (lo, hi) = gap_of_level(&unturned);
            let (turned_lo, turned_hi) = gap_of_level(&turned);
            let gap = (hi - lo).max(turned_hi - turned_lo);
            let (a, b) = (unturned.sea().level, turned.sea().level);
            assert!(
                (a - b).abs() <= gap,
                "{target} {pole}: levels {a} and {b}, gap {gap}"
            );
            assert_eq!(turned.sea().placed_for, Some(target));
        }
    }
}
