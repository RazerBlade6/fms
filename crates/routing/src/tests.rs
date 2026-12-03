use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};
use std::f64::consts::PI;

use fms_grid::spherical::arc_length;
use fms_grid::{CellId, SphereMesh};

use super::{NONE, Routing};

// ---------------------------------------------------------------------------
// Helpers.

/// SplitMix64: a small seeded generator, the same on every platform.
pub(crate) struct SplitMix(pub(crate) u64);

impl SplitMix {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform on [0, 1).
    pub(crate) fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

pub(crate) fn of_centres(mesh: &SphereMesh, g: impl Fn(f64, f64, f64) -> f64) -> Vec<f64> {
    mesh.cell_centers()
        .iter()
        .map(|p| g(p.x, p.y, p.z))
        .collect()
}

/// A smooth field of a few thousand metres.
pub(crate) fn smooth(x: f64, y: f64, z: f64) -> f64 {
    1500.0 * fms_math::sin(2.0 * x + 1.0 - y) * fms_math::cos(3.0 * z)
        + 700.0 * fms_math::sin(5.0 * y + 2.0 * z)
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Heights {
    SmoothAndNoise,
    Noise,
    Quantised,
}

pub(crate) fn heights(mesh: &SphereMesh, kind: Heights, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix(seed);
    let base = of_centres(mesh, smooth);
    match kind {
        Heights::SmoothAndNoise => base.iter().map(|b| b + 300.0 * rng.unit()).collect(),
        Heights::Noise => base.iter().map(|_| 3000.0 * rng.unit()).collect(),
        Heights::Quantised => quantise(
            &base
                .iter()
                .map(|b| b + 300.0 * rng.unit())
                .collect::<Vec<_>>(),
        ),
    }
}

/// A field quantised to 256 levels over its range, 10 m apart.
pub(crate) fn quantise(field: &[f64]) -> Vec<f64> {
    let lo = field.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = field.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    field
        .iter()
        .map(|&v| {
            let k = ((v - lo) / (hi - lo) * 256.0).floor().min(255.0);
            10.0 * k
        })
        .collect()
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Outlets {
    Patches,
    OneCell,
    None,
}

pub(crate) fn outlets(mesh: &SphereMesh, kind: Outlets) -> Vec<bool> {
    let n = mesh.n_cells();
    match kind {
        Outlets::Patches => {
            let g = of_centres(mesh, |x, y, z| {
                fms_math::sin(2.0 * x + 1.3) * fms_math::cos(3.0 * y) + 0.5 * fms_math::sin(5.0 * z)
            });
            let mask: Vec<bool> = g.iter().map(|&v| v < -0.4).collect();
            let count = mask.iter().filter(|&&o| o).count();
            assert!(count > 0 && count < n, "{count} outlets of {n}");
            mask
        }
        Outlets::OneCell => (0..n).map(|c| c == 7).collect(),
        Outlets::None => vec![false; n],
    }
}

/// Graph distance from a set of cells, by breadth-first search.
pub(crate) fn graph_distance(mesh: &SphereMesh, from: &[bool]) -> Vec<u32> {
    let n = mesh.n_cells();
    let mut d = vec![u32::MAX; n];
    let mut queue = VecDeque::new();
    for c in 0..n {
        if from[c] {
            d[c] = 0;
            queue.push_back(c as CellId);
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

/// The slope from `c` down to `m`, computed as the routing computes it.
pub(crate) fn slope(mesh: &SphereMesh, h: &[f64], c: CellId, m: CellId) -> f64 {
    let p = mesh.cell_centers();
    (h[c as usize] - h[m as usize]) / arc_length(p[c as usize], p[m as usize])
}

pub(crate) fn relative_gap(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(f64::MIN_POSITIVE)
}

/// The oracle: a plain Priority-Flood fill (Barnes et al. 2014, Algorithm 1),
/// with the land cells next to an outlet seeded at their own heights.
fn plain_fill(mesh: &SphereMesh, h: &[f64], outlet: &[bool]) -> Vec<f64> {
    struct Key(f64, CellId);
    impl Ord for Key {
        fn cmp(&self, other: &Self) -> Ordering {
            other.0.total_cmp(&self.0).then(other.1.cmp(&self.1))
        }
    }
    impl PartialOrd for Key {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl PartialEq for Key {
        fn eq(&self, other: &Self) -> bool {
            self.cmp(other) == Ordering::Equal
        }
    }
    impl Eq for Key {}

    let n = h.len();
    let mut fill = vec![f64::NEG_INFINITY; n];
    let mut closed = outlet.to_vec();
    let mut open = BinaryHeap::new();
    for c in 0..n {
        if !outlet[c]
            && mesh
                .cell_neighbors(c as CellId)
                .iter()
                .any(|&m| outlet[m as usize])
        {
            fill[c] = h[c];
            closed[c] = true;
            open.push(Key(fill[c], c as CellId));
        }
    }
    while let Some(Key(f, c)) = open.pop() {
        for &m in mesh.cell_neighbors(c) {
            let mi = m as usize;
            if closed[mi] {
                continue;
            }
            fill[mi] = h[mi].max(f);
            closed[mi] = true;
            open.push(Key(fill[mi], m));
        }
    }
    fill
}

/// Every property of the design, checked on one routed world.
pub(crate) fn check(mesh: &SphereMesh, heights: &[f64], given: &[bool], r: &Routing) {
    let n = mesh.n_cells();
    let h: Vec<f64> = heights.iter().map(|x| x + 0.0).collect();

    // The outlet mask as used.
    match r.lone_outlet {
        None => assert_eq!(r.outlet, given),
        Some(lone) => {
            assert!(!given.iter().any(|&o| o));
            let l = lone as usize;
            for c in 0..n {
                assert_eq!(r.outlet[c], c == l);
                assert!(
                    h[c] > h[l] || (h[c] == h[l] && c >= l),
                    "{c} is lower than {l}"
                );
            }
        }
    }
    let out = &r.outlet;
    let land: Vec<CellId> = (0..n as CellId).filter(|&c| !out[c as usize]).collect();
    let coastal = |c: CellId| mesh.cell_neighbors(c).iter().any(|&m| out[m as usize]);
    let is_neighbor = |a: CellId, b: CellId| mesh.cell_neighbors(a).contains(&b);

    // Ranks: the seeds first in increasing index, then every land cell once.
    let seeds: Vec<CellId> = (0..n as CellId)
        .filter(|&c| out[c as usize] && mesh.cell_neighbors(c).iter().any(|&m| !out[m as usize]))
        .collect();
    for (i, &s) in seeds.iter().enumerate() {
        assert_eq!(r.rank[s as usize], i as u32);
    }
    let mut taken = vec![false; seeds.len() + land.len()];
    for (c, &k) in r.rank.iter().enumerate() {
        if out[c] && !seeds.contains(&(c as CellId)) {
            assert_eq!(k, NONE);
            continue;
        }
        assert!(!taken[k as usize], "rank {k} twice");
        taken[k as usize] = true;
        if !out[c] {
            assert!(k as usize >= seeds.len());
        }
    }

    // Parents and levels.
    let fill = plain_fill(mesh, &h, out);
    for c in 0..n {
        if out[c] {
            assert_eq!(r.parent[c], NONE);
            assert_eq!(r.level[c], f64::NEG_INFINITY);
            continue;
        }
        let p = r.parent[c];
        assert!(is_neighbor(c as CellId, p), "{c}: parent {p}");
        assert!(r.rank[p as usize] < r.rank[c]);
        if coastal(c as CellId) {
            let lowest = *mesh
                .cell_neighbors(c as CellId)
                .iter()
                .filter(|&&m| out[m as usize])
                .min()
                .unwrap();
            assert_eq!(p, lowest, "{c}: a coastal parent");
        } else {
            assert!(!out[p as usize]);
        }
        let parent_level = if out[p as usize] {
            f64::NEG_INFINITY
        } else {
            r.level[p as usize]
        };
        assert_eq!(r.level[c].to_bits(), h[c].max(parent_level).to_bits());
        assert_eq!(
            r.level[c].to_bits(),
            fill[c].to_bits(),
            "{c}: the oracle's fill"
        );
    }

    // Receivers.
    for &c in &land {
        let ci = c as usize;
        let rec = r.receiver[ci];
        let lower: Vec<CellId> = mesh
            .cell_neighbors(c)
            .iter()
            .copied()
            .filter(|&m| h[m as usize] < h[ci])
            .collect();
        if coastal(c) {
            assert_eq!(rec, r.parent[ci]);
            assert!(out[rec as usize]);
            assert_eq!(r.pit_at[ci], NONE);
        } else if !lower.is_empty() {
            assert!(lower.contains(&rec), "{c}: receiver {rec}");
            let s = slope(mesh, &h, c, rec);
            for &m in &lower {
                let t = slope(mesh, &h, c, m);
                assert!(
                    t < s || (t == s && r.rank[m as usize] >= r.rank[rec as usize]),
                    "{c}: {m} is steeper than {rec}"
                );
            }
            assert_eq!(r.pit_at[ci], NONE);
        } else if rec == NONE {
            assert!(h[r.parent[ci] as usize] > h[ci], "{c}: a pit's parent");
            assert_ne!(r.pit_at[ci], NONE);
        } else {
            // A flat: the receiver is checked on its plateau below.
            assert_eq!(h[rec as usize], h[ci], "{c}: a flat");
            assert_eq!(r.pit_at[ci], NONE);
        }
        if rec != NONE {
            assert!(is_neighbor(c, rec));
            let ri = rec as usize;
            assert!(
                out[ri] || h[ri] < h[ci] || (h[ri] == h[ci] && lower.is_empty() && !coastal(c))
            );
        }
    }
    for (c, _) in out.iter().enumerate().filter(|(_, o)| **o) {
        assert_eq!(r.receiver[c], NONE);
        assert_eq!(r.pit_at[c], NONE);
    }

    // Plateaus, each searched on its own: the connected land cells of exactly
    // one height around each cell with no lower neighbour. Its exits are its
    // coastal cells and its cells with a lower neighbour.
    let exit = |c: CellId| {
        coastal(c)
            || mesh
                .cell_neighbors(c)
                .iter()
                .any(|&m| h[m as usize] < h[c as usize])
    };
    let mut plateau = vec![NONE; n];
    let mut distance = vec![u32::MAX; n];
    for &c in &land {
        if exit(c) || plateau[c as usize] != NONE {
            continue;
        }
        let mut cells = vec![c];
        plateau[c as usize] = c;
        let mut next = 0;
        while next < cells.len() {
            let x = cells[next];
            next += 1;
            for &m in mesh.cell_neighbors(x) {
                let mi = m as usize;
                if !out[mi] && h[mi] == h[c as usize] && plateau[mi] == NONE {
                    plateau[mi] = c;
                    cells.push(m);
                }
            }
        }
        let mut exits: Vec<CellId> = cells.iter().copied().filter(|&x| exit(x)).collect();
        exits.sort_unstable_by_key(|&x| r.rank[x as usize]);
        let pits: Vec<CellId> = cells
            .iter()
            .copied()
            .filter(|&x| r.pit_at[x as usize] != NONE)
            .collect();
        let sources = if exits.is_empty() {
            // A floor: exactly one pit, its cell of lowest rank.
            let first = *cells.iter().min_by_key(|&&x| r.rank[x as usize]).unwrap();
            assert_eq!(pits, vec![first], "the floor of {c}");
            vec![first]
        } else {
            assert!(
                pits.is_empty(),
                "a pit on the plateau of {c}, which has exits"
            );
            exits
        };
        let mut queue: VecDeque<CellId> = sources.iter().copied().collect();
        for &s in &sources {
            distance[s as usize] = 0;
        }
        let mut reached_by: Vec<(CellId, CellId)> = Vec::new();
        while let Some(x) = queue.pop_front() {
            for &m in mesh.cell_neighbors(x) {
                let mi = m as usize;
                if plateau[mi] == c && distance[mi] == u32::MAX {
                    distance[mi] = distance[x as usize] + 1;
                    reached_by.push((m, x));
                    queue.push_back(m);
                }
            }
        }
        assert_eq!(reached_by.len() + sources.len(), cells.len());
        for (m, x) in reached_by {
            let rec = r.receiver[m as usize];
            assert_eq!(rec, x, "{m}: the cell that first reached it");
            assert_eq!(distance[rec as usize] + 1, distance[m as usize]);
        }
    }
    for pit in &r.pits {
        assert_ne!(
            plateau[pit.cell as usize], NONE,
            "{}: a pit off a floor",
            pit.cell
        );
    }
    // Pits.
    assert_eq!(
        r.pit_at.iter().filter(|&&i| i != NONE).count(),
        r.pits.len()
    );
    for (i, pit) in r.pits.iter().enumerate() {
        let p = pit.cell as usize;
        assert_eq!(r.pit_at[p], i as u32);
        if i > 0 {
            assert!(r.rank[r.pits[i - 1].cell as usize] < r.rank[p]);
        }
        let path = &pit.path;
        assert!(path.len() >= 3);
        assert_eq!(path[0], pit.cell);
        assert_eq!(path[path.len() - 1], pit.target);
        assert_eq!(path[path.len() - 2], pit.sill);
        for k in 0..path.len() - 1 {
            assert_eq!(path[k + 1], r.parent[path[k] as usize]);
        }
        let s = path.len() - 2;
        // Heights never fall from the pit to the sill; the first rises.
        assert!(h[path[1] as usize] > h[p]);
        for k in 0..s {
            assert!(h[path[k + 1] as usize] >= h[path[k] as usize]);
        }
        // The sill is the first cell whose parent is an outlet or lower.
        for &c in &path[1..s] {
            let up = r.parent[c as usize] as usize;
            assert!(!out[up] && h[up] >= h[c as usize]);
        }
        let t = pit.target as usize;
        assert!(out[t] || h[t] < h[pit.sill as usize]);
        assert_eq!(pit.spill_height.to_bits(), h[pit.sill as usize].to_bits());
        assert!(pit.spill_height <= r.level[p]);
    }

    // Downstream: acyclic, every land cell reaches an outlet; mouths and roots.
    let mouths = r.mouths();
    let roots = r.roots();
    for c in 0..n as CellId {
        if out[c as usize] {
            assert_eq!(r.downstream(c), None);
            assert_eq!(mouths[c as usize], c);
            assert_eq!(roots[c as usize], c);
            continue;
        }
        let mut at = c;
        let mut steps = 0;
        while let Some(d) = r.downstream(at) {
            at = d;
            steps += 1;
            assert!(steps <= land.len(), "{c}: a cycle");
        }
        assert!(out[at as usize]);
        assert_eq!(mouths[c as usize], at);
        let mut at = c;
        let mut steps = 0;
        loop {
            let rec = r.receiver[at as usize];
            if rec == NONE {
                break;
            }
            at = rec;
            steps += 1;
            assert!(steps <= land.len(), "{c}: a cycle of receivers");
            if out[at as usize] {
                break;
            }
        }
        assert!(out[at as usize] || r.pit_at[at as usize] != NONE);
        assert_eq!(roots[c as usize], at);
    }

    // The order.
    assert_eq!(r.order.len(), land.len());
    let mut position = vec![usize::MAX; n];
    for (i, &c) in r.order.iter().enumerate() {
        assert!(!out[c as usize]);
        assert_eq!(position[c as usize], usize::MAX, "{c} twice in the order");
        position[c as usize] = i;
    }
    for &c in &land {
        let d = r.downstream(c).unwrap() as usize;
        if !out[d] {
            assert!(position[c as usize] < position[d]);
        }
    }

    // Accumulation: conserved, and each outlet gets what its land sends.
    let mut rng = SplitMix(n as u64);
    let source: Vec<f64> = (0..n).map(|_| 0.5 + rng.unit()).collect();
    let acc = r.accumulate(&source);
    let from_land: f64 = land.iter().map(|&c| source[c as usize]).sum();
    let at_outlets: f64 = (0..n).filter(|&c| out[c]).map(|c| acc[c]).sum();
    assert!(
        relative_gap(from_land, at_outlets) <= 1e-12,
        "{from_land} {at_outlets}"
    );
    let mut by_mouth = vec![0.0; n];
    for &c in &land {
        by_mouth[mouths[c as usize] as usize] += source[c as usize];
    }
    let mut inflow = vec![0.0; n];
    for &c in &land {
        inflow[r.downstream(c).unwrap() as usize] += acc[c as usize];
    }
    for c in 0..n {
        if out[c] {
            assert!(relative_gap(acc[c], by_mouth[c]) <= 1e-12, "{c}");
            assert!(relative_gap(acc[c], inflow[c]) <= 1e-12, "{c}");
        } else {
            assert!(relative_gap(acc[c], source[c] + inflow[c]) <= 1e-12, "{c}");
        }
    }

    // The same result from a second call.
    let again = Routing::new(mesh, heights, given);
    assert_eq!(&again, r);
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&again.level), bits(&r.level));
}

pub(crate) fn route(mesh: &SphereMesh, h: &[f64], outlet: &[bool]) -> Routing {
    let r = Routing::new(mesh, h, outlet);
    check(mesh, h, outlet, &r);
    r
}

pub(crate) fn cell_nearest(mesh: &SphereMesh, x: f64, y: f64, z: f64) -> CellId {
    let p = mesh.cell_centers();
    let mut best = 0;
    for c in 1..p.len() {
        let d = |i: usize| (p[i].x - x).powi(2) + (p[i].y - y).powi(2) + (p[i].z - z).powi(2);
        if d(c) < d(best) {
            best = c;
        }
    }
    best as CellId
}

/// Graph distance from one cell.
pub(crate) fn rings(mesh: &SphereMesh, from: CellId) -> Vec<u32> {
    let mut mask = vec![false; mesh.n_cells()];
    mask[from as usize] = true;
    graph_distance(mesh, &mask)
}

// ---------------------------------------------------------------------------
// Known answers.

// 1.
#[test]
fn one_slope_to_a_point_drains_straight_down_it() {
    let mesh = SphereMesh::geodesic(12);
    let p = mesh.cell_centers();
    let a = (p[0] + p[5] * 0.3).normalize();
    let h: Vec<f64> = p.iter().map(|&c| 1000.0 * arc_length(c, a)).collect();
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, a) < 0.4).collect();
    let r = route(&mesh, &h, &outlet);
    assert!(r.pits.is_empty());
    assert_eq!(r.lone_outlet, None);
    for c in 0..mesh.n_cells() {
        if outlet[c] {
            continue;
        }
        let rec = r.receiver[c] as usize;
        assert!(arc_length(p[rec], a) < arc_length(p[c], a), "{c}");
        assert_eq!(r.level[c].to_bits(), h[c].to_bits());
    }
    let areas = mesh.cell_areas();
    let acc = r.accumulate(&areas);
    let land: f64 = (0..mesh.n_cells())
        .filter(|&c| !outlet[c])
        .map(|c| areas[c])
        .sum();
    let sea: f64 = (0..mesh.n_cells())
        .filter(|&c| outlet[c])
        .map(|c| acc[c])
        .sum();
    assert!(relative_gap(land, sea) <= 1e-12, "{land} {sea}");
}

// 2.
#[test]
fn a_crater_holds_a_lake_to_its_notch() {
    let mesh = SphereMesh::geodesic(12);
    let p = mesh.cell_centers();
    let pit = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let q = -p[pit as usize];
    let ring = rings(&mesh, pit);
    let notch = (0..mesh.n_cells()).find(|&c| ring[c] == 2).unwrap() as CellId;
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, q) < 0.5).collect();
    let h: Vec<f64> = (0..mesh.n_cells())
        .map(|c| match ring[c] {
            0 => 4000.0,
            1 => 4100.0,
            2 if c as CellId == notch => 4500.0,
            2 => 5000.0,
            _ => 3000.0 * arc_length(p[c], q) / PI,
        })
        .collect();
    assert!(!outlet[..].iter().zip(&ring).any(|(&o, &k)| o && k <= 3));
    let r = route(&mesh, &h, &outlet);

    assert_eq!(r.pits.len(), 1);
    let found = &r.pits[0];
    assert_eq!(found.cell, pit);
    assert_eq!(found.sill, notch);
    assert_eq!(found.spill_height, 4500.0);
    // The target: the notch's lowest neighbour outside the crater.
    let outside: Vec<CellId> = mesh
        .cell_neighbors(notch)
        .iter()
        .copied()
        .filter(|&m| ring[m as usize] >= 3)
        .collect();
    let lowest = outside
        .iter()
        .map(|&m| h[m as usize])
        .fold(f64::INFINITY, f64::min);
    assert!(outside.contains(&found.target));
    assert_eq!(h[found.target as usize], lowest);
    assert_eq!(ring[found.target as usize], 3);

    // The lake: the pit and its first ring.
    let areas = mesh.cell_areas();
    let lake = r.flooded(0, &mesh, &h, &areas);
    let mut expected = vec![pit];
    expected.extend_from_slice(mesh.cell_neighbors(pit));
    assert_eq!(lake.cells, expected);
    let (mut area, mut volume) = (0.0, 0.0);
    for &c in &expected {
        area += areas[c as usize];
        volume += areas[c as usize] * (4500.0 - h[c as usize]);
    }
    assert_eq!(lake.area, area);
    assert_eq!(lake.volume, volume);
    for c in 0..mesh.n_cells() {
        if ring[c] <= 1 {
            assert_eq!(r.level[c], 4500.0, "{c}");
        } else if !outlet[c] {
            assert_eq!(r.level[c], h[c], "{c}");
        }
    }
}

// 3.
#[test]
fn a_flat_world_drains_one_step_nearer_the_outlets_at_a_time() {
    let mesh = SphereMesh::geodesic(8);
    let n = mesh.n_cells();
    let outlet: Vec<bool> = (0..n).map(|c| [0, 300, 500].contains(&c)).collect();
    let h = vec![100.0; n];
    let r = route(&mesh, &h, &outlet);
    assert!(r.pits.is_empty());
    let d = graph_distance(&mesh, &outlet);
    for c in 0..n {
        if !outlet[c] {
            assert_eq!(d[r.receiver[c] as usize] + 1, d[c], "{c}");
        }
    }
}

#[test]
fn negative_zero_is_zero() {
    let mesh = SphereMesh::geodesic(8);
    let n = mesh.n_cells();
    let outlet: Vec<bool> = (0..n).map(|c| [0, 300, 500].contains(&c)).collect();
    let zero = vec![0.0; n];
    let mixed: Vec<f64> = (0..n)
        .map(|c| if c % 3 == 0 { -0.0 } else { 0.0 })
        .collect();
    let a = route(&mesh, &zero, &outlet);
    let b = route(&mesh, &mixed, &outlet);
    assert_eq!(a, b);
}

// 4.
#[test]
fn nested_depressions_spill_from_the_inner_into_the_outer_and_out() {
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let p = mesh.cell_centers();
    let inner = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let q = -p[inner as usize];
    let ring = rings(&mesh, inner);
    let inner_notch = mesh.cell_neighbors(inner)[0];
    let outer = (0..n).find(|&c| ring[c] == 3).unwrap() as CellId;
    let outer_notch = (0..n).find(|&c| ring[c] == 5).unwrap() as CellId;
    // The outer bowl's floor slopes to the outer pit: 10 m a step.
    let floor: Vec<bool> = ring.iter().map(|&k| (2..=4).contains(&k)).collect();
    let mut step = vec![u32::MAX; n];
    step[outer as usize] = 0;
    let mut queue = VecDeque::from([outer]);
    while let Some(c) = queue.pop_front() {
        for &m in mesh.cell_neighbors(c) {
            if floor[m as usize] && step[m as usize] == u32::MAX {
                step[m as usize] = step[c as usize] + 1;
                queue.push_back(m);
            }
        }
    }
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, q) < 0.5).collect();
    let h: Vec<f64> = (0..n)
        .map(|c| match ring[c] {
            0 => 100.0,
            1 if c as CellId == inner_notch => 350.0,
            1 => 400.0,
            2..=4 => 150.0 + 10.0 * step[c] as f64,
            5 if c as CellId == outer_notch => 500.0,
            5 => 600.0,
            _ => 400.0 * arc_length(p[c], q) / PI,
        })
        .collect();
    assert!((0..n).filter(|&c| floor[c]).all(|c| h[c] < 350.0));
    assert!(!(0..n).any(|c| outlet[c] && ring[c] <= 6));
    let r = route(&mesh, &h, &outlet);

    // The outer pit is reached first.
    assert_eq!(r.pits.len(), 2);
    let (o, i) = (&r.pits[0], &r.pits[1]);
    assert_eq!(o.cell, outer);
    assert_eq!(i.cell, inner);
    assert_eq!(i.sill, inner_notch);
    assert_eq!(i.spill_height, 350.0);
    assert!(floor[i.target as usize]);
    assert!(mesh.cell_neighbors(inner_notch).contains(&i.target));
    assert_eq!(o.sill, outer_notch);
    assert_eq!(o.spill_height, 500.0);
    assert!(ring[o.target as usize] >= 6);
    assert!(i.spill_height < o.spill_height);
    let roots = r.roots();
    assert_eq!(roots[i.target as usize], outer);
    for (c, _) in ring.iter().enumerate().filter(|(_, k)| **k <= 4) {
        assert_eq!(r.level[c], 500.0, "{c}");
    }

    // The inner pit's water passes through both and reaches the sea.
    let mut source = vec![0.0; n];
    source[inner as usize] = 1.0;
    let acc = r.accumulate(&source);
    let mouth = r.mouths()[inner as usize];
    for c in [inner, i.target, outer, o.target, mouth] {
        assert_eq!(acc[c as usize], 1.0, "{c}");
    }
    let sea: f64 = (0..n).filter(|&c| outlet[c]).map(|c| acc[c]).sum();
    assert_eq!(sea, 1.0);

    // The lakes: the inner pit alone; the whole outer bowl.
    let areas = mesh.cell_areas();
    assert_eq!(r.flooded(1, &mesh, &h, &areas).cells, vec![inner]);
    let mut outer_lake = r.flooded(0, &mesh, &h, &areas).cells;
    outer_lake.sort_unstable();
    let bowl: Vec<CellId> = (0..n as CellId)
        .filter(|&c| ring[c as usize] <= 4)
        .collect();
    assert_eq!(outer_lake, bowl);
}

#[test]
fn a_terraced_bowl_has_one_pit_on_its_floor() {
    // Rings around a centre: a floor of two rings at 100 m, two terraces two
    // rings wide at 200 and 300 m, a rim at 1000 m with a notch at 500 m.
    // The flood enters over the notch and comes down onto each terrace from
    // above, so no terrace may hold a pit.
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let p = mesh.cell_centers();
    let centre = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let q = -p[centre as usize];
    let ring = rings(&mesh, centre);
    let notch = (0..n).find(|&c| ring[c] == 6).unwrap() as CellId;
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, q) < 0.5).collect();
    let h: Vec<f64> = (0..n)
        .map(|c| match ring[c] {
            0..=1 => 100.0,
            2..=3 => 200.0,
            4..=5 => 300.0,
            6 if c as CellId == notch => 500.0,
            6 => 1000.0,
            _ => 400.0 * arc_length(p[c], q) / PI,
        })
        .collect();
    assert!(!(0..n).any(|c| outlet[c] && ring[c] <= 7));
    let r = route(&mesh, &h, &outlet);

    assert_eq!(r.pits.len(), 1);
    let pit = &r.pits[0];
    assert!(ring[pit.cell as usize] <= 1);
    assert_eq!(pit.sill, notch);
    assert_eq!(pit.spill_height, 500.0);
    // Each terrace's outer ring drains across it to its inner ring, and the
    // inner ring down to the next.
    for c in 0..n {
        let rec = r.receiver[c];
        match ring[c] {
            3 | 5 => assert_eq!(ring[rec as usize] + 1, ring[c], "{c}"),
            2 | 4 => {
                assert_eq!(ring[rec as usize] + 1, ring[c], "{c}");
                assert!(h[rec as usize] < h[c]);
            }
            _ => {}
        }
    }
    // Everything in the bowl reaches the pit.
    let source: Vec<f64> = ring
        .iter()
        .map(|&k| if k <= 5 { 1.0 } else { 0.0 })
        .collect();
    let acc = r.accumulate(&source);
    let bowl = ring.iter().filter(|&&k| k <= 5).count();
    assert_eq!(acc[pit.cell as usize], bowl as f64);
    let roots = r.roots();
    assert!(
        (0..n)
            .filter(|&c| ring[c] <= 5)
            .all(|c| roots[c] == pit.cell)
    );
}

// 5.
#[test]
fn with_no_outlet_the_lowest_cell_is_the_one() {
    let mesh = SphereMesh::geodesic(8);
    let n = mesh.n_cells();
    let h = heights(&mesh, Heights::SmoothAndNoise, 5);
    let outlet = vec![false; n];
    let r = route(&mesh, &h, &outlet);
    let lowest = (0..n).fold(0, |b, c| if h[c] < h[b] { c } else { b }) as CellId;
    assert_eq!(r.lone_outlet, Some(lowest));
    assert!(r.outlet[lowest as usize]);
    assert_eq!(r.outlet.iter().filter(|&&o| o).count(), 1);
    assert!(r.mouths().iter().all(|&m| m == lowest));
}

#[test]
fn with_no_outlet_ties_go_to_the_lowest_index() {
    let mesh = SphereMesh::geodesic(4);
    let n = mesh.n_cells();
    let mut h = vec![50.0; n];
    h[40] = -0.0;
    h[90] = 0.0;
    h[20] = 0.0;
    let r = route(&mesh, &h, &vec![false; n]);
    assert_eq!(r.lone_outlet, Some(20));
}

// 6.
#[test]
fn terraces_drain_everywhere() {
    // A gentle field, so that the terraces are a few cells wide.
    let mesh = SphereMesh::geodesic(32);
    let base = of_centres(&mesh, |x, y, z| {
        fms_math::sin(x + 0.3) * fms_math::cos(0.7 * y) + 0.3 * fms_math::sin(z)
    });
    let h = quantise(&base);
    let outlet: Vec<bool> = h.iter().map(|&v| v < 400.0).collect();
    let r = route(&mesh, &h, &outlet);
    let flats = (0..mesh.n_cells())
        .filter(|&c| {
            let rec = r.receiver[c];
            !outlet[c] && rec != NONE && !outlet[rec as usize] && h[rec as usize] == h[c]
        })
        .count();
    eprintln!("terraces: {flats} flat cells, {} pits", r.pits.len());
    assert!(flats >= 50);
}

// ---------------------------------------------------------------------------
// Invariants.

#[test]
fn every_property_holds_on_pseudo_random_worlds() {
    let mut seed = 1;
    for f in [4, 8, 12] {
        let mesh = SphereMesh::geodesic(f);
        for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                seed += 1;
                let outlet = outlets(&mesh, o);
                let r = route(&mesh, &h, &outlet);
                eprintln!("f {f}, {o:?}, {k:?}: {} pits", r.pits.len());
            }
        }
    }
}

#[test]
fn an_all_outlet_world_has_no_land() {
    let mesh = SphereMesh::geodesic(4);
    let n = mesh.n_cells();
    let h = vec![f64::NAN; n];
    let r = route(&mesh, &h, &vec![true; n]);
    assert!(r.order.is_empty() && r.pits.is_empty());
    assert!(r.rank.iter().all(|&k| k == NONE));
}

#[test]
fn heights_at_outlets_are_never_read() {
    let mesh = SphereMesh::geodesic(8);
    let h = heights(&mesh, Heights::SmoothAndNoise, 11);
    let outlet = outlets(&mesh, Outlets::Patches);
    let mut poisoned = h.clone();
    for c in 0..mesh.n_cells() {
        if outlet[c] {
            poisoned[c] = if c % 2 == 0 { f64::NAN } else { 1e9 };
        }
    }
    assert_eq!(
        Routing::new(&mesh, &h, &outlet),
        Routing::new(&mesh, &poisoned, &outlet)
    );
}

#[test]
#[should_panic(expected = "not finite")]
fn a_land_height_that_is_not_finite_panics() {
    let mesh = SphereMesh::geodesic(4);
    let n = mesh.n_cells();
    let mut h = vec![1.0; n];
    h[3] = f64::INFINITY;
    let outlet: Vec<bool> = (0..n).map(|c| c == 0).collect();
    Routing::new(&mesh, &h, &outlet);
}

#[test]
#[should_panic(expected = "one height per cell")]
fn too_few_heights_panic() {
    let mesh = SphereMesh::geodesic(4);
    let n = mesh.n_cells();
    Routing::new(&mesh, &vec![1.0; n - 1], &vec![false; n]);
}

#[test]
#[should_panic(expected = "one outlet flag per cell")]
fn too_few_outlet_flags_panic() {
    let mesh = SphereMesh::geodesic(4);
    let n = mesh.n_cells();
    Routing::new(&mesh, &vec![1.0; n], &vec![false; n + 1]);
}

// ---------------------------------------------------------------------------
// Swapped hemispheres.

/// The antipodal map p → −p as a permutation of the cells, to 1e-9.
pub(crate) fn antipodes(mesh: &SphereMesh) -> Vec<CellId> {
    let p = mesh.cell_centers();
    let n = p.len();
    let mut image = vec![NONE; n];
    for i in 0..n {
        let found: Vec<usize> = (0..n).filter(|&j| (p[j] + p[i]).length() < 1e-9).collect();
        assert_eq!(found.len(), 1, "cell {i} has no single antipode");
        image[i] = found[0] as CellId;
    }
    for i in 0..n {
        assert_eq!(image[image[i] as usize] as usize, i);
    }
    image
}

/// A coastal cell with two or more outlet neighbours: its parent is its
/// lowest-index outlet neighbour, a rule of indices that no symmetry keeps.
fn many_outlet_neighbours(mesh: &SphereMesh, outlet: &[bool], c: CellId) -> bool {
    !outlet[c as usize]
        && mesh
            .cell_neighbors(c)
            .iter()
            .filter(|&&m| outlet[m as usize])
            .count()
            > 1
}

#[test]
fn swapped_hemispheres_give_the_swapped_routing() {
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let sigma = antipodes(&mesh);
    let s = |c: CellId| if c == NONE { NONE } else { sigma[c as usize] };

    let mut rng = SplitMix(2026);
    let h: Vec<f64> = (0..n).map(|_| 3000.0 * rng.unit()).collect();
    let patches: Vec<bool> = h.iter().map(|&v| v < 600.0).collect();
    let one: Vec<bool> = (0..n).map(|c| c == 7).collect();

    for (name, outlet) in [("one cell", one), ("patches", patches)] {
        let mut h2 = vec![0.0; n];
        let mut o2 = vec![false; n];
        for i in 0..n {
            h2[sigma[i] as usize] = h[i];
            o2[sigma[i] as usize] = outlet[i];
        }
        let a = route(&mesh, &h, &outlet);
        let b = route(&mesh, &h2, &o2);

        let mut index_ties = 0;
        let mut slope_ties = 0;
        for i in 0..n {
            let j = sigma[i] as usize;
            assert_eq!(b.level[j].to_bits(), a.level[i].to_bits(), "{name}: {i}");
            if outlet[i] {
                continue;
            }
            assert_eq!(b.rank[j], a.rank[i], "{name}: {i}");
            assert_eq!(b.pit_at[j], a.pit_at[i], "{name}: {i}");
            if many_outlet_neighbours(&mesh, &outlet, i as CellId) {
                // Each routing takes its own lowest-index outlet neighbour
                // (`check` asserts it); the two need not be images.
                index_ties += 1;
                continue;
            }
            assert_eq!(b.parent[j], s(a.parent[i]), "{name}: {i}");
            if b.receiver[j] != s(a.receiver[i]) {
                // Allowed only where the two steepest slopes agree to 1e-9.
                let mut slopes: Vec<f64> = mesh
                    .cell_neighbors(i as CellId)
                    .iter()
                    .filter(|&&m| h[m as usize] < h[i])
                    .map(|&m| slope(&mesh, &h, i as CellId, m))
                    .collect();
                slopes.sort_unstable_by(|x, y| y.total_cmp(x));
                assert!(slopes.len() >= 2, "{name}: {i}");
                assert!(relative_gap(slopes[0], slopes[1]) <= 1e-9, "{name}: {i}");
                slope_ties += 1;
            }
        }
        assert_eq!(a.pits.len(), b.pits.len());
        let mut target_ties = 0;
        for (x, y) in a.pits.iter().zip(&b.pits) {
            assert_eq!(y.cell, s(x.cell), "{name}");
            assert_eq!(y.sill, s(x.sill), "{name}");
            assert_eq!(y.spill_height.to_bits(), x.spill_height.to_bits(), "{name}");
            if many_outlet_neighbours(&mesh, &outlet, x.sill) {
                target_ties += 1;
            } else {
                assert_eq!(y.target, s(x.target), "{name}");
                let path: Vec<CellId> = x.path.iter().map(|&c| s(c)).collect();
                assert_eq!(y.path, path, "{name}");
            }
        }
        eprintln!(
            "{name}: {} pits; {index_ties} coastal cells with several outlet neighbours, \
             {target_ties} pit targets among them; {slope_ties} receivers on slopes tied to 1e-9",
            a.pits.len()
        );
        assert!(!a.pits.is_empty());
        assert!(slope_ties <= n / 100, "{name}: {slope_ties} slope ties");
        if name == "one cell" {
            assert_eq!(index_ties, 0);
            assert_eq!(target_ties, 0);
        }
    }
}

// ---------------------------------------------------------------------------
// The pinned result.

pub(crate) fn hash(words: impl IntoIterator<Item = u64>) -> u64 {
    words.into_iter().fold(0xcbf2_9ce4_8422_2325u64, |h, w| {
        (h ^ w).wrapping_mul(0x0100_0000_01b3)
    })
}

#[test]
fn the_pinned_result_is_unchanged() {
    // Taken when the crate was built (M3 step 5.1). The world is made from
    // integer arithmetic and `fms-math` alone, so the pin holds everywhere.
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let mut rng = SplitMix(0x5eed);
    let base = of_centres(&mesh, smooth);
    let h: Vec<f64> = base.iter().map(|b| b + (rng.next() % 400) as f64).collect();
    let outlet: Vec<bool> = base.iter().map(|&b| b < -500.0).collect();
    let r = route(&mesh, &h, &outlet);

    let receivers = hash(r.receiver.iter().map(|&c| c as u64));
    let pits = hash(r.pits.iter().flat_map(|p| {
        [
            p.cell as u64,
            p.sill as u64,
            p.target as u64,
            p.spill_height.to_bits(),
        ]
    }));
    let levels = hash(r.level.iter().map(|x| x.to_bits()));
    let found = (
        n,
        r.outlet.iter().filter(|&&o| o).count(),
        r.pits.len(),
        receivers,
        pits,
        levels,
    );
    eprintln!("{found:x?}");
    assert_eq!(
        found,
        (
            2562,
            1065,
            38,
            0xa807_a442_5e34_5621,
            0xbf43_6910_f2ed_f5db,
            0xc375_bfac_8f94_d7b3
        )
    );
}
