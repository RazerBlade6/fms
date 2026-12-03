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

use fms_fields::{FieldError, FieldId, FieldRegistry, FieldSpec, Location};
use fms_hydro::Drainage;

use crate::World;

/// The drainage network of `world`'s terrain.
pub fn build(world: &World) -> Drainage {
    let terrain = world.core.terrain;
    let elevation = world.fields.read(terrain.elevation).to_vec();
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
    Drainage::new(&world.terrain.mesh, &elevation, &sea, &areas)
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
    let terrain = world.core.terrain;
    let sea = world.fields.read(terrain.sea);
    let elevation = world.fields.read(terrain.elevation);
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
}
