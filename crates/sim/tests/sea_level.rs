//! The sea level: given, it shifts the terrain's heights and nothing else;
//! placed, it is the one `fms_worldgen::place_sea_level` finds; either way
//! the world reports it with the sea's share; and a world with no sea or no
//! land builds.

use fms_planet::PlanetParams;
use fms_sim::world_file::parse;
use fms_sim::{GridOptions, Sea, SeaLevel, World, WorldConfig, WorldSettings};
use std::path::Path;

const GRID: GridOptions = GridOptions {
    terrain_frequency: 20,
    climate_frequency: 8,
    steps_per_day: 48,
};

fn world(planet: PlanetParams) -> World {
    World::new(WorldConfig {
        terrain_frequency: GRID.terrain_frequency,
        climate_frequency: GRID.climate_frequency,
        steps_per_day: GRID.steps_per_day,
        planet,
    })
}

/// 1000·sin(latitude) at each terrain cell.
fn sine_heights(w: &World) -> Vec<f64> {
    w.terrain
        .mesh
        .cell_centers()
        .iter()
        .map(|p| 1000.0 * p.z)
        .collect()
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

fn settings(text: &str) -> WorldSettings {
    parse(text, "test.world", Path::new("")).unwrap()
}

#[test]
fn a_sea_level_of_zero_given_is_the_default_world_field_for_field() {
    for (explicit, default) in [
        ("sea-level = 0\n", ""),
        ("continent = true\nsea-level = 0\n", "continent = true\n"),
        ("sea-level = -0\ncontinent = true\n", "continent = true\n"),
    ] {
        let (explicit, default) = (settings(explicit), settings(default));
        assert_eq!(explicit.planet, default.planet);
        let (a, _) = explicit.build(GRID).unwrap();
        let (b, _) = default.build(GRID).unwrap();
        assert_eq!(terrain_bits(&a), terrain_bits(&b));
        assert_eq!(a.planet.params(), b.planet.params());
        assert_eq!(a.sea(), b.sea());
        assert_eq!(a.sea().placed_for, None);
    }
    // `set_elevation` is `set_heights` at a given level of 0.
    let mut a = world(PlanetParams::earth());
    let mut b = world(PlanetParams::earth());
    a.set_elevation(sine_heights(&a));
    b.set_heights(sine_heights(&b), SeaLevel::Given(0.0));
    assert_eq!(terrain_bits(&a), terrain_bits(&b));
    assert_eq!(a.sea(), b.sea());
}

#[test]
fn a_given_level_is_the_terrain_less_the_level_set_directly() {
    let t = world(PlanetParams::earth()).core.terrain;
    for level in [300.0, -250.5, 999.0, 0.1] {
        let mut given = world(PlanetParams::earth());
        given.set_heights(sine_heights(&given), SeaLevel::Given(level));
        let mut direct = world(PlanetParams::earth());
        let shifted = sine_heights(&direct).iter().map(|h| h - level).collect();
        direct.set_elevation(shifted);
        for id in [t.land_fraction, t.surface_height, t.sea] {
            let bits =
                |w: &World| -> Vec<u64> { w.fields.read(id).iter().map(|v| v.to_bits()).collect() };
            assert_eq!(bits(&given), bits(&direct), "{level}");
        }
        assert_eq!(terrain_bits(&given), terrain_bits(&direct), "{level}");
        assert_eq!(given.sea().level, level);
        assert_eq!(given.sea().share, direct.sea().share);
        assert_eq!(direct.sea().level, 0.0);
    }
}

/// The area-weighted mean of `terrain.sea` over the terrain grid, with the
/// grid's unit-sphere areas.
fn mean_sea(w: &World) -> f64 {
    let areas = &w.terrain.geometry.cell_areas;
    let sea = w.fields.read(w.core.terrain.sea);
    let weighted: f64 = areas.iter().zip(sea.iter()).map(|(a, s)| a * s).sum();
    weighted / areas.iter().sum::<f64>()
}

#[test]
fn the_world_reports_its_level_share_and_how_the_level_was_set() {
    for target in [0.0, 0.3, 0.71, 1.0] {
        let mut planet = PlanetParams::earth();
        planet.ocean_fraction = target;
        let mut w = world(planet);
        let heights = sine_heights(&w);
        let placed = fms_worldgen::place_sea_level(
            &heights,
            &w.terrain.mesh,
            &w.terrain.geometry.cell_areas,
            target,
        );
        w.set_heights(heights, SeaLevel::Placed);
        assert_eq!(
            w.sea(),
            Sea {
                level: placed.level,
                share: placed.share,
                placed_for: Some(target)
            }
        );
        assert_eq!(w.sea().share, mean_sea(&w), "{target}");
        // In m², as the world's own area field holds them, to round-off.
        let areas = w.fields.read(w.core.terrain_cell_area);
        let sea = w.fields.read(w.core.terrain.sea);
        let weighted: f64 = areas.iter().zip(sea.iter()).map(|(a, s)| a * s).sum();
        let total: f64 = areas.iter().sum();
        assert!((weighted / total - w.sea().share).abs() < 1e-12);
    }
    // A given level reports itself, and so does a new world.
    let mut w = world(PlanetParams::earth());
    assert_eq!(
        w.sea(),
        Sea {
            level: 0.0,
            share: 1.0,
            placed_for: None
        }
    );
    w.set_heights(sine_heights(&w), SeaLevel::Given(-200.0));
    assert_eq!((w.sea().level, w.sea().placed_for), (-200.0, None));
    assert_eq!(w.sea().share, mean_sea(&w));
    assert!(w.sea().share > 0.3 && w.sea().share < 0.5);
    // Setting the elevation directly makes the level 0, given.
    w.set_elevation(sine_heights(&w));
    assert_eq!((w.sea().level, w.sea().placed_for), (0.0, None));
    assert_eq!(w.sea().share, mean_sea(&w));
}

#[test]
fn the_report_reads_in_metres_and_percent() {
    let given = Sea {
        level: 0.0,
        share: 0.709_24,
        placed_for: None,
    };
    assert_eq!(
        given.to_string(),
        "level 0 m (given), 70.92% of the sphere is sea"
    );
    let placed = Sea {
        level: -134.214,
        share: 0.6,
        placed_for: Some(0.6),
    };
    assert_eq!(
        placed.to_string(),
        "level -134.21 m (placed for an ocean fraction of 0.6), 60.00% of the sphere is sea"
    );
    let near_zero = Sea {
        level: -0.001,
        share: 0.0,
        placed_for: None,
    };
    assert_eq!(
        near_zero.to_string(),
        "level 0 m (given), 0.00% of the sphere is sea"
    );
    let round = Sea {
        level: 2514.6,
        share: 1.0,
        placed_for: Some(1.0),
    };
    assert_eq!(
        round.to_string(),
        "level 2514.6 m (placed for an ocean fraction of 1), 100.00% of the sphere is sea"
    );
}

#[test]
fn a_world_with_no_sea_and_one_with_no_land_build() {
    for terrain in ["", "continent = true\n"] {
        for (fraction, land) in [(0.0, 1.0), (1.0, 0.0)] {
            let s = settings(&format!("{terrain}ocean-fraction = {fraction}\n"));
            let (w, _) = s.build(GRID).unwrap();
            assert_eq!(w.sea().share, 1.0 - land, "{terrain:?} {fraction}");
            assert_eq!(w.sea().placed_for, Some(fraction));
            let t = w.core.terrain;
            // The land fraction is a ratio of sums of areas: to round-off.
            assert!(
                w.fields
                    .read(t.land_fraction)
                    .iter()
                    .all(|&f| (f - land).abs() < 1e-12)
            );
            assert!(w.fields.read(t.sea).iter().all(|&s| s == 1.0 - land));
            for id in [
                t.elevation,
                t.slope,
                t.surface_height,
                t.surface_height_stddev,
                t.mean_slope,
            ] {
                assert!(w.fields.read(id).iter().all(|v| v.is_finite()));
            }
            // No cell is at exactly sea level.
            assert!(w.fields.read(t.elevation).iter().all(|&z| z != 0.0));
        }
    }
    // A blank ocean with the sea 5000 m lower is a flat dry planet 1000 m up.
    let (w, _) = settings("sea-level = -5000\n").build(GRID).unwrap();
    assert_eq!(w.sea().share, 0.0);
    let t = w.core.terrain;
    assert!(w.fields.read(t.elevation).iter().all(|&z| z == 1000.0));
    assert!(
        w.fields
            .read(t.surface_height)
            .iter()
            .all(|&z| (z - 1000.0).abs() < 1e-9)
    );
}
