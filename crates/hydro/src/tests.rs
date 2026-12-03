use fms_grid::{CellId, MeshGeometry, SphereMesh};

use super::{Drainage, NONE};

/// SplitMix64: a small seeded generator, the same on every platform.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform on [0, 1).
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Earth's radius (m): the areas are in m², as the world gives them.
const RADIUS: f64 = 6.371e6;

fn areas(mesh: &SphereMesh) -> Vec<f64> {
    MeshGeometry::new(mesh)
        .cell_areas
        .iter()
        .map(|a| a * RADIUS * RADIUS)
        .collect()
}

fn of_centres(mesh: &SphereMesh, g: impl Fn(f64, f64, f64) -> f64) -> Vec<f64> {
    mesh.cell_centers()
        .iter()
        .map(|p| g(p.x, p.y, p.z))
        .collect()
}

/// A smooth field of a few thousand metres, with noise of `noise` metres.
fn rough(mesh: &SphereMesh, noise: f64, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix(seed);
    of_centres(mesh, |x, y, z| {
        1500.0 * fms_math::sin(2.0 * x + 1.0 - y) * fms_math::cos(3.0 * z)
            + 700.0 * fms_math::sin(5.0 * y + 2.0 * z)
    })
    .into_iter()
    .map(|b| b + noise * rng.unit())
    .collect()
}

/// A field rounded down to steps of 100 m: wide flats and terraces.
fn terraced(field: &[f64]) -> Vec<f64> {
    field.iter().map(|v| 100.0 * (v / 100.0).floor()).collect()
}

/// Sea where a smooth pattern is low: a few seas and several landmasses.
fn patches(mesh: &SphereMesh) -> Vec<bool> {
    of_centres(mesh, |x, y, z| {
        fms_math::sin(2.0 * x + 1.3) * fms_math::cos(3.0 * y) + 0.5 * fms_math::sin(5.0 * z)
    })
    .iter()
    .map(|&v| v < -0.4)
    .collect()
}

/// The checks every network must pass, and what it found.
fn check(mesh: &SphereMesh, elevation: &[f64], sea: &[bool]) -> Drainage {
    let a = areas(mesh);
    let d = Drainage::new(mesh, elevation, sea, &a);
    let r = &d.routing;
    let n = mesh.n_cells();
    let land: Vec<usize> = (0..n).filter(|&c| !r.outlet[c]).collect();
    let land_area: f64 = land.iter().map(|&c| a[c]).sum();

    // The basins partition the land.
    let total: f64 = d.basins.iter().map(|b| b.area).sum();
    assert!(
        (total - land_area).abs() <= 1e-12 * land_area,
        "basins {total} against land {land_area}"
    );
    let cells: u64 = d.basins.iter().map(|b| u64::from(b.cells)).sum();
    assert_eq!(cells, land.len() as u64);

    // Every land cell's mouth is a land cell next to an outlet, its own
    // mouth; outlets have none.
    for c in 0..n {
        let m = d.mouth[c];
        if r.outlet[c] {
            assert_eq!(m, NONE, "outlet {c}");
            continue;
        }
        let mi = m as usize;
        assert!(!r.outlet[mi], "cell {c}: mouth {m} is an outlet");
        assert!(
            mesh.cell_neighbors(m).iter().any(|&k| r.outlet[k as usize]),
            "cell {c}: mouth {m} has no outlet neighbour"
        );
        assert_eq!(d.mouth[mi], m, "mouth {m} is not its own");
    }

    // One basin per mouth, sorted; a mouth's area is its basin's.
    let mut mouths: Vec<CellId> = d.basins.iter().map(|b| b.mouth).collect();
    mouths.sort_unstable();
    mouths.dedup();
    assert_eq!(mouths.len(), d.basins.len(), "a mouth names two basins");
    for w in d.basins.windows(2) {
        assert!(
            w[0].area > w[1].area || (w[0].area == w[1].area && w[0].mouth < w[1].mouth),
            "{:?} before {:?}",
            w[0],
            w[1]
        );
    }
    for b in &d.basins {
        let at = d.area[b.mouth as usize];
        assert!(
            (at - b.area).abs() <= 1e-12 * b.area,
            "mouth {}: area {at} against its basin's {}",
            b.mouth,
            b.area
        );
        let count = (0..n).filter(|&c| d.mouth[c] == b.mouth).count();
        assert_eq!(count, b.cells as usize);
    }

    // The mouths and areas against a walk down from every cell: each land
    // cell's area reaches every land cell its water crosses before the sea,
    // a pit's water going on to its target (or across its sill when the
    // target is an outlet); each outlet gets what arrives there.
    let mut walked = vec![0.0; n];
    for &c in &land {
        let mut at = c;
        loop {
            walked[at] += a[c];
            let next = r.downstream(at as CellId).unwrap() as usize;
            if !r.outlet[next] {
                at = next;
                continue;
            }
            let pit = r.pit_at[at];
            if pit != NONE {
                let sill = r.pits[pit as usize].sill as usize;
                walked[sill] += a[c];
                at = sill;
            }
            assert_eq!(d.mouth[c] as usize, at, "cell {c}");
            walked[next] += a[c];
            break;
        }
    }
    for c in 0..n {
        assert!(
            (walked[c] - d.area[c]).abs() <= 1e-12 * walked[c].max(a[c]),
            "cell {c}: area {} against {} walked",
            d.area[c],
            walked[c]
        );
    }
    d
}

#[test]
fn basins_partition_the_land_and_mouths_are_coastal() {
    let mesh = SphereMesh::geodesic(16);
    let sea = patches(&mesh);
    let mut outlet_targets = 0;
    let mut pits = 0;
    for (k, elevation) in [
        rough(&mesh, 300.0, 1),
        rough(&mesh, 3000.0, 2),
        terraced(&rough(&mesh, 300.0, 3)),
    ]
    .iter()
    .enumerate()
    {
        let d = check(&mesh, elevation, &sea);
        let r = &d.routing;
        pits += r.pits.len();
        outlet_targets += r
            .pits
            .iter()
            .filter(|p| r.outlet[p.target as usize])
            .count();
        eprintln!(
            "heights {k}: {} basins, {} pits",
            d.basins.len(),
            r.pits.len()
        );
    }
    // The pits that overflow straight into the sea are exercised.
    assert!(
        pits > 0 && outlet_targets > 0,
        "{pits} pits, {outlet_targets} into the sea"
    );
}

#[test]
fn a_hollow_behind_the_coast_overflows_across_its_sill() {
    // Sea south of z = -0.5; land rising northward at 2 km per unit of z,
    // with a bowl 600 m deep a little north of the coast.
    let mesh = SphereMesh::geodesic(24);
    let sea: Vec<bool> = mesh.cell_centers().iter().map(|p| p.z < -0.5).collect();
    let centre = fms_grid::coords::from_lat_lon(fms_math::asin(-0.42), 0.0);
    let elevation = of_centres(&mesh, |x, y, z| {
        let d2 = (x - centre.x).powi(2) + (y - centre.y).powi(2) + (z - centre.z).powi(2);
        2000.0 * (z + 0.5) - 600.0 * fms_math::exp(-d2 / (0.06 * 0.06))
    });
    let d = check(&mesh, &elevation, &sea);
    let r = &d.routing;
    assert!(!r.pits.is_empty(), "no hollow");
    // Every land cell has a mouth, the hollow's included.
    let pit = r
        .pits
        .iter()
        .min_by(|a, b| elevation[a.cell as usize].total_cmp(&elevation[b.cell as usize]))
        .unwrap();
    assert!(elevation[pit.cell as usize] < 0.0);
    // Its rim on the coast is its sill, the sea its target: it overflows
    // across the sill, its mouth, which holds the bowl's area too.
    assert!(r.outlet[pit.target as usize], "the bowl's target is land");
    assert_eq!(d.mouth[pit.cell as usize], pit.sill);
    assert!(d.area[pit.sill as usize] > d.area[pit.cell as usize]);
    eprintln!(
        "{} pits; the deepest at {:.0} m, sill {} at {:.0} m, target {} ({})",
        r.pits.len(),
        elevation[pit.cell as usize],
        pit.sill,
        pit.spill_height,
        pit.target,
        if r.outlet[pit.target as usize] {
            "sea"
        } else {
            "land"
        }
    );
}

#[test]
fn a_world_with_no_sea_drains_to_its_lowest_cell() {
    let mesh = SphereMesh::geodesic(12);
    let elevation = rough(&mesh, 300.0, 4);
    let sea = vec![false; mesh.n_cells()];
    let d = check(&mesh, &elevation, &sea);
    let lone = d.routing.lone_outlet.expect("a lone outlet") as usize;
    let lowest = (0..elevation.len())
        .min_by(|&a, &b| elevation[a].total_cmp(&elevation[b]))
        .unwrap();
    assert_eq!(lone, lowest);
    assert_eq!(d.mouth[lone], NONE);
    // The mouths are its neighbours, and all the rest arrives there.
    for b in &d.basins {
        assert!(mesh.cell_neighbors(lone as CellId).contains(&b.mouth));
    }
    let a = areas(&mesh);
    let rest: f64 = a.iter().sum::<f64>() - a[lone];
    assert!((d.area[lone] - rest).abs() <= 1e-12 * rest);
}

#[test]
fn the_result_is_the_same_for_the_same_input() {
    let mesh = SphereMesh::geodesic(10);
    let sea = patches(&mesh);
    let elevation = terraced(&rough(&mesh, 500.0, 5));
    let a = areas(&mesh);
    assert_eq!(
        Drainage::new(&mesh, &elevation, &sea, &a),
        Drainage::new(&mesh, &elevation, &sea, &a)
    );
}
