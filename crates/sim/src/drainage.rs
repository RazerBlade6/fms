//! A world's drainage network on the terrain grid, from its terrain and sea
//! mask alone ([`fms_hydro::Drainage`]); no water yet.
//!
//! - [`build`] routes the terrain cells' elevations (`terrain.elevation`, m
//!   above sea level), with the sea (`terrain.sea` is 1) as the outlets and
//!   the cells' areas in m² (unit-sphere areas times the radius squared).
//!   Land below sea level away from the ocean is land.
//! - [`register`] adds two terrain-cell fields, not saved, and [`publish`]
//!   writes them:
//!   - `hydro.drainage_area` (m²): the land area draining through each cell,
//!     itself included; 0 at sea.
//!   - `hydro.fill_depth` (m): how far a land cell lies below its filled
//!     level (`level − elevation`); 0 at sea and where the cell is not below
//!     it.
//!
//! They are registered by whoever routes a world, not by [`World::new`].
//!
//! [`build_on`] and [`publish_on`] route other heights with the same sea
//! mask and areas, such as each cell's lowest point
//! ([`World::terrain_lows`]); `hydro.fill_depth` is then `level` less those
//! heights.

use fms_fields::{FieldError, FieldId, FieldRegistry, FieldSpec, Location};
use fms_hydro::Drainage;

use crate::World;

/// The drainage network of `world`'s terrain.
pub fn build(world: &World) -> Drainage {
    let elevation = world.fields.read(world.core.terrain.elevation).to_vec();
    build_on(world, &elevation)
}

/// The drainage network of `heights` (m, one per terrain cell, in the
/// elevation's datum) with `world`'s sea mask and cell areas.
///
/// # Panics
/// If `heights` does not have one value per terrain cell, or a land height
/// is not finite.
pub fn build_on(world: &World, heights: &[f64]) -> Drainage {
    let terrain = world.core.terrain;
    let sea: Vec<bool> = world
        .fields
        .read(terrain.sea)
        .iter()
        .map(|&s| s != 0.0)
        .collect();
    let r2 = world.planet.params().radius.powi(2);
    let areas: Vec<f64> = world
        .terrain
        .geometry
        .cell_areas
        .iter()
        .map(|a| a * r2)
        .collect();
    Drainage::new(&world.terrain.mesh, heights, &sea, &areas)
}

/// Handles to the drainage network's fields.
#[derive(Clone, Copy, Debug)]
pub struct DrainageFields {
    /// Land area draining through each terrain cell, itself included (m²);
    /// 0 at sea.
    pub area: FieldId<f64>,
    /// Depth of each land cell below its filled level (m); 0 at sea and
    /// where the cell is not below it.
    pub fill_depth: FieldId<f64>,
}

/// Register the drainage network's fields: `hydro.drainage_area` and
/// `hydro.fill_depth`, on terrain cells, not persistent.
pub fn register(fields: &mut FieldRegistry) -> Result<DrainageFields, FieldError> {
    let derived = |name, description, units| FieldSpec {
        description,
        persistent: false,
        ..FieldSpec::new(name, units, Location::TERRAIN_CELLS)
    };
    Ok(DrainageFields {
        area: fields.register(
            FieldSpec {
                // At most the largest planet's surface (radius 20,000 km).
                valid_range: Some((0.0, 5.1e15)),
                ..derived(
                    "hydro.drainage_area",
                    "Land area draining through the cell, itself included; 0 at sea",
                    "m2",
                )
            },
            0.0,
        )?,
        fill_depth: fields.register(
            FieldSpec {
                // At most the span of `terrain.elevation`'s range.
                valid_range: Some((0.0, 22_000.0)),
                ..derived(
                    "hydro.fill_depth",
                    "Depth of a land cell below its filled level; 0 at sea",
                    "m",
                )
            },
            0.0,
        )?,
    })
}

/// Write `drainage` (of `world`, from [`build`]) into the fields [`register`]
/// added to `world`'s registry.
pub fn publish(world: &World, drainage: &Drainage, fields: &DrainageFields) {
    let elevation = world.fields.read(world.core.terrain.elevation).to_vec();
    publish_on(world, drainage, fields, &elevation);
}

/// [`publish`] for a network [`build_on`] routed on `heights`: the fill
/// depth is `level − heights` on land.
pub fn publish_on(world: &World, drainage: &Drainage, fields: &DrainageFields, heights: &[f64]) {
    let terrain = world.core.terrain;
    let sea = world.fields.read(terrain.sea);
    let elevation = heights;
    for ((out, &a), &s) in world
        .fields
        .write(fields.area)
        .iter_mut()
        .zip(&drainage.area)
        .zip(sea.iter())
    {
        *out = if s != 0.0 { 0.0 } else { a };
    }
    for (((out, &level), &z), &s) in world
        .fields
        .write(fields.fill_depth)
        .iter_mut()
        .zip(&drainage.routing.level)
        .zip(elevation.iter())
        .zip(sea.iter())
    {
        *out = if s == 0.0 && level > z {
            level - z
        } else {
            0.0
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::WorldConfig;

    fn small_world() -> World {
        let mut w = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        w.set_idealized_continent();
        w
    }

    /// FNV-1a over 64-bit words.
    fn hash(words: impl IntoIterator<Item = u64>) -> u64 {
        words.into_iter().fold(0xcbf2_9ce4_8422_2325u64, |h, v| {
            (h ^ v).wrapping_mul(0x0100_0000_01b3)
        })
    }

    #[test]
    fn the_builder_routes_the_worlds_terrain_and_sea() {
        let w = small_world();
        let elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let sea: Vec<bool> = w
            .fields
            .read(w.core.terrain.sea)
            .iter()
            .map(|&s| s == 1.0)
            .collect();
        let areas = w.fields.read(w.core.terrain_cell_area).to_vec();
        assert!(sea.iter().any(|&s| s) && sea.iter().any(|&s| !s));
        let by_hand = Drainage::new(&w.terrain.mesh, &elevation, &sea, &areas);
        assert_eq!(build(&w), by_hand);
    }

    #[test]
    fn the_fields_are_published_and_zero_at_sea() {
        // The continent with a hollow: its highest cell and that cell's
        // neighbours sunk to 100 m.
        let mut w = small_world();
        let mut elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let top = (0..elevation.len())
            .max_by(|&a, &b| elevation[a].total_cmp(&elevation[b]))
            .unwrap();
        for &c in w.terrain.mesh.cell_neighbors(top as u32) {
            elevation[c as usize] = 100.0;
        }
        elevation[top] = 100.0;
        w.set_elevation(elevation);
        assert_eq!(w.fields.read(w.core.terrain.sea)[top], 0.0);
        let fields = register(&mut w.fields).unwrap();
        let d = build(&w);
        publish(&w, &d, &fields);
        let sea = w.fields.read(w.core.terrain.sea);
        let elevation = w.fields.read(w.core.terrain.elevation);
        let area = w.fields.read(fields.area);
        let depth = w.fields.read(fields.fill_depth);
        let mut below = 0;
        for c in 0..sea.len() {
            if sea[c] == 1.0 {
                assert_eq!((area[c], depth[c]), (0.0, 0.0), "sea cell {c}");
                continue;
            }
            assert_eq!(area[c], d.area[c]);
            assert!(area[c] > 0.0);
            let level = d.routing.level[c];
            if level > elevation[c] {
                below += 1;
                assert_eq!(depth[c], level - elevation[c]);
            } else {
                assert_eq!(depth[c], 0.0);
            }
        }
        eprintln!(
            "{below} land cells below their filled level, {} pits",
            d.routing.pits.len()
        );
        assert!(below >= 7 && depth[top] > 0.0, "{below}");
        for key in [fields.area.key(), fields.fill_depth.key()] {
            assert_eq!(w.fields.first_invalid(key), None);
            assert!(!w.fields.meta(key).spec.persistent);
        }
    }

    #[test]
    fn the_pinned_result_is_unchanged() {
        // The idealized continent on the small world: each basin's mouth,
        // area bits and cell count, then every cell's drainage area bits,
        // taken when the network was built (M3 step 5.2).
        const PINNED: u64 = 0xdab9_bf7e_b9cc_21a7;
        let w = small_world();
        let d = build(&w);
        let basins = d
            .basins
            .iter()
            .flat_map(|b| [u64::from(b.mouth), b.area.to_bits(), u64::from(b.cells)]);
        let now = hash(basins.chain(d.area.iter().map(|a| a.to_bits())));
        eprintln!(
            "pinned: {now:#018x}; {} basins, {} pits, the largest {:.0} km2",
            d.basins.len(),
            d.routing.pits.len(),
            d.basins[0].area / 1e6
        );
        assert_eq!(now, PINNED, "{now:#018x}");
    }

    /// A fresh directory under the system's temporary one, removed when
    /// dropped.
    struct TempDir(std::path::PathBuf);

    impl TempDir {
        fn new(name: &str) -> Self {
            let dir = std::env::temp_dir()
                .join(format!("fms-sim-drainage-{name}-{}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            Self(dir)
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// The elevations of black and white in the gorge world's PNG (m).
    const RANGE: (f64, f64) = (-2000.0, 4000.0);

    /// A basin closed by a broad ridge, on a disc of land in the sea (lat,
    /// lon in degrees; m). Around (20° N, 0°) at angular distance r: the
    /// basin's floor rises from 500 m at its centre to 700 m at r = 10°; the
    /// ridge from r = 10° to 24° is 3000 m, but 1500 m in a broad saddle to
    /// the west (lon < 0, within 12° of 20° N); a plain falls from 1000 m at
    /// r = 24° to 100 m at r = 40°; beyond is sea at −2000 m. A gorge half a
    /// degree wide (within 0.25° of 20° N, east of 0°) runs from r = 9° to
    /// the coast, its floor falling from 480 m by 10 m a degree, wherever
    /// that is below the ground.
    fn gorge_world_height(lat: f64, lon: f64) -> f64 {
        let (p, c) = (
            fms_grid::coords::from_lat_lon(lat.to_radians(), lon.to_radians()),
            fms_grid::coords::from_lat_lon(20f64.to_radians(), 0.0),
        );
        let r = fms_math::acos(p.dot(c).clamp(-1.0, 1.0)).to_degrees();
        let ground = if r > 40.0 {
            -2000.0
        } else if r >= 24.0 {
            1000.0 - 900.0 * (r - 24.0) / 16.0
        } else if r >= 10.0 {
            if lon < 0.0 && (lat - 20.0).abs() < 12.0 {
                1500.0
            } else {
                3000.0
            }
        } else {
            500.0 + 20.0 * r
        };
        let in_gorge = (9.0..=40.0).contains(&r) && lon > 0.0 && (lat - 20.0).abs() < 0.25;
        if in_gorge {
            ground.min(480.0 - 10.0 * (r - 9.0))
        } else {
            ground
        }
    }

    /// The gorge world as a 16-bit greyscale PNG, `width × width/2`.
    fn write_gorge_world(path: &std::path::Path, width: usize) {
        let height = width / 2;
        let mut bytes = Vec::with_capacity(2 * width * height);
        for row in 0..height {
            let lat = 90.0 - 180.0 * (row as f64 + 0.5) / height as f64;
            for col in 0..width {
                let lon = -180.0 + 360.0 * (col as f64 + 0.5) / width as f64;
                let z = gorge_world_height(lat, lon);
                let v = ((z - RANGE.0) / (RANGE.1 - RANGE.0) * 65535.0).round() as u16;
                bytes.extend_from_slice(&v.to_be_bytes());
            }
        }
        let file = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
        let mut encoder = png::Encoder::new(file, width as u32, height as u32);
        encoder.set_color(png::ColorType::Grayscale);
        encoder.set_depth(png::BitDepth::Sixteen);
        let mut writer = encoder.write_header().unwrap();
        writer.write_image_data(&bytes).unwrap();
        writer.finish().unwrap();
    }

    #[test]
    fn on_the_lows_a_basin_leaves_by_its_gorge_and_on_the_mean_by_its_saddle() {
        // Cells about 3.6° apart; the heightmap 0.18° a pixel, read in
        // blocks of 5. The gorge is narrower than a cell, the saddle broad.
        let tmp = TempDir::new("gorge");
        let path = tmp.0.join("gorge.png");
        write_gorge_world(&path, 2048);
        let mut w = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        w.load_heightmap(&path, Some(RANGE)).unwrap();
        let mean = w.fields.read(w.core.terrain.elevation).to_vec();
        let lows = w.terrain_lows().unwrap();
        // No low above its mean but by the mean's round-off: the weighted
        // mean of a cell of equal pixels (the sea's −2000 m) can come out
        // a few units in the last place below them.
        for (c, (&l, &m)) in lows.iter().zip(&mean).enumerate() {
            assert!(l <= m + 1e-12 * m.abs(), "cell {c}: low {l}, mean {m}");
        }
        // Reading the lows changed nothing.
        assert_eq!(*w.fields.read(w.core.terrain.elevation), mean[..]);

        let centre = w.terrain.locator.locate(
            &w.terrain.mesh,
            fms_grid::coords::from_lat_lon(20f64.to_radians(), 0.0),
        ) as usize;
        let lon = |c: u32| {
            fms_grid::coords::to_lat_lon(w.terrain.mesh.cell_centers()[c as usize])
                .1
                .to_degrees()
        };
        let on_mean = build(&w);
        let on_lows = build_on(&w, &lows);
        let (m_mean, m_lows) = (on_mean.mouth[centre], on_lows.mouth[centre]);
        eprintln!(
            "the basin's mouth: on the mean at {:.1}° E, on the lows at {:.1}° E; \
             the centre's mean {:.0} m, low {:.0} m",
            lon(m_mean),
            lon(m_lows),
            mean[centre],
            lows[centre]
        );
        // On the mean the basin overflows west over the saddle, to the
        // western coast; on the lows east through the gorge.
        assert!(lon(m_mean) < -20.0, "{}", lon(m_mean));
        assert!(lon(m_lows) > 20.0, "{}", lon(m_lows));
        // Each mouth is on the coast of the disc.
        for (d, m) in [(&on_mean, m_mean), (&on_lows, m_lows)] {
            assert!(
                w.terrain
                    .mesh
                    .cell_neighbors(m)
                    .iter()
                    .any(|&n| d.routing.outlet[n as usize])
            );
        }

        // The fill depth on the lows is the level less the lows.
        let fields = register(&mut w.fields).unwrap();
        publish_on(&w, &on_lows, &fields, &lows);
        let sea = w.fields.read(w.core.terrain.sea);
        for (c, &depth) in w.fields.read(fields.fill_depth).iter().enumerate() {
            let level = on_lows.routing.level[c];
            let want = if sea[c] == 0.0 && level > lows[c] {
                level - lows[c]
            } else {
                0.0
            };
            assert_eq!(depth, want, "cell {c}");
        }
    }

    #[test]
    fn a_terrain_with_nothing_finer_has_its_elevation_as_its_lows() {
        let mut w = small_world();
        assert_eq!(
            w.terrain_lows().unwrap(),
            w.fields.read(w.core.terrain.elevation).to_vec()
        );
        assert_eq!(build_on(&w, &w.terrain_lows().unwrap()), build(&w));
        // A heightmap read, then replaced by heights set directly.
        let tmp = TempDir::new("replaced");
        let path = tmp.0.join("gorge.png");
        write_gorge_world(&path, 512);
        w.load_heightmap(&path, Some(RANGE)).unwrap();
        assert_ne!(
            w.terrain_lows().unwrap(),
            w.fields.read(w.core.terrain.elevation).to_vec()
        );
        w.set_idealized_continent();
        assert_eq!(
            w.terrain_lows().unwrap(),
            w.fields.read(w.core.terrain.elevation).to_vec()
        );
    }
}
