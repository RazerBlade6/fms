//! The lakes ([`fms_hydro::Lakes`]) as the run's maps draw them: the cells
//! drawn as lake ([`Lakes::drawn`], [`drawn_kinds`]), open in
//! [`OPEN_LAKE_COLOR`] and closed in [`CLOSED_LAKE_COLOR`], painted over
//! everything else ([`paint_lakes`]) and keyed only when the map holds them
//! ([`draw_lake_keys`]). The river map ([`crate::rivers`]) draws them.

use fms_hydro::{LakeKind, Lakes};
use rayon::prelude::*;

use crate::colormap::BLACK;
use crate::font::{draw_text, text_width};
use crate::render::CellRaster;

/// The colour of an open lake, on the river and basins maps.
pub const OPEN_LAKE_COLOR: [u8; 3] = [0, 190, 210];
/// The colour of a closed lake, on the river and basins maps.
pub const CLOSED_LAKE_COLOR: [u8; 3] = [40, 140, 120];
const TEXT_SCALE: usize = 2;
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
}

#[cfg(test)]
mod tests {
    use super::test_worlds::{LakeWorld, Spot, lake_world};
    use fms_hydro::NONE;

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
}
