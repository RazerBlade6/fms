// Cell loops index several per-cell arrays at once.
#![allow(clippy::needless_range_loop)]

use std::collections::VecDeque;
use std::f64::consts::PI;
use std::time::Instant;

use fms_grid::spherical::arc_length;
use fms_grid::{CellId, SphereMesh};

use super::{Fill, Hollows, Way};
use crate::tests::{
    Heights, Outlets, SplitMix, antipodes, cell_nearest, hash, heights, of_centres, outlets,
    relative_gap, rings, route, smooth,
};
use crate::{NONE, Routing};

// ---------------------------------------------------------------------------
// Helpers.

/// The leaf a cell drains to down the receivers; [`NONE`] for the sea.
fn label(r: &Routing, roots: &[CellId], c: CellId) -> u32 {
    let rt = roots[c as usize] as usize;
    if r.outlet[rt] { NONE } else { r.pit_at[rt] }
}

/// The leaves of a subtree.
fn leaves(hol: &Hollows, x: u32) -> Vec<u32> {
    hol.post_order(x)
        .into_iter()
        .filter(|&k| hol.hollows[k as usize].children.is_none())
        .collect()
}

/// The cells of a subtree, in the pools' order.
fn subtree_cells(hol: &Hollows, x: u32) -> Vec<CellId> {
    hol.post_order(x)
        .into_iter()
        .flat_map(|k| hol.hollows[k as usize].cells.clone())
        .collect()
}

fn mask(n: usize, cells: &[CellId]) -> Vec<bool> {
    let mut m = vec![false; n];
    for &c in cells {
        m[c as usize] = true;
    }
    m
}

/// The land cells reached from `from` through land cells below `level`
/// (strictly, or at or below with `or_at`), as a mask.
fn reached(
    mesh: &SphereMesh,
    r: &Routing,
    h: &[f64],
    from: CellId,
    level: f64,
    or_at: bool,
) -> Vec<bool> {
    let n = mesh.n_cells();
    let under = |c: usize| !r.outlet[c] && (h[c] + 0.0 < level || (or_at && h[c] + 0.0 == level));
    let mut seen = vec![false; n];
    seen[from as usize] = true;
    let mut queue = VecDeque::from([from]);
    while let Some(c) = queue.pop_front() {
        for &m in mesh.cell_neighbors(c) {
            if !seen[m as usize] && under(m as usize) {
                seen[m as usize] = true;
                queue.push_back(m);
            }
        }
    }
    seen
}

/// The root of a hollow's tree.
fn tree_root(hol: &Hollows, mut x: u32) -> u32 {
    while hol.hollows[x as usize].parent != NONE {
        x = hol.hollows[x as usize].parent;
    }
    x
}

/// Every property of the hierarchy, the brute-force check among them.
/// Returns how many roots overflow by the saddle rather than a pit's sill.
fn check_hollows(mesh: &SphereMesh, h: &[f64], r: &Routing, hol: &Hollows) -> usize {
    let n = mesh.n_cells();
    let hs = &hol.hollows;
    let np = r.pits.len();
    let roots = r.roots();
    let lab = |c: CellId| label(r, &roots, c);
    let hh = |c: CellId| h[c as usize] + 0.0;
    assert_eq!(hs.len() - np, np - hol.roots.len(), "one join per saddle");

    let mut link = vec![usize::MAX; hs.len()];
    for (i, &x) in hol.roots.iter().enumerate() {
        assert_eq!(hs[x as usize].parent, NONE);
        link[x as usize] = i;
    }
    assert_eq!(
        hs.iter().filter(|x| x.parent == NONE).count(),
        hol.roots.len()
    );
    // Whether a cell's ground was linked to the sea before root `x`.
    let earlier = |c: CellId, x: usize| {
        let l = lab(c);
        l == NONE || link[tree_root(hol, l) as usize] < link[x]
    };

    // Structure, saddles and entries.
    let mut fallback = 0;
    for (x, hx) in hs.iter().enumerate() {
        assert!(hx.top >= hx.floor, "{x}");
        let [own, other] = hx.saddle;
        assert!(mesh.cell_neighbors(own).contains(&other), "{x}");
        assert_eq!(hx.top.to_bits(), hh(own).max(hh(other)).to_bits(), "{x}");
        assert!(leaves(hol, x as u32).contains(&lab(own)), "{x}");
        match hx.children {
            None => {
                assert!(x < np);
                assert_eq!(hx.pit as usize, x);
                assert_eq!(hx.floor.to_bits(), hh(r.pits[x].cell).to_bits());
                assert!(hx.floor < hx.top, "{x}: a leaf with no range");
                assert!(!hx.is_degenerate());
            }
            Some([a, b]) => {
                assert!(x >= np);
                assert_eq!(hx.pit, NONE);
                assert_eq!(hx.is_degenerate(), hx.floor == hx.top);
                for (k, sibling) in [(a, b), (b, a)] {
                    let hk = &hs[k as usize];
                    assert!((k as usize) < x);
                    assert_eq!(hk.parent as usize, x);
                    assert_eq!(hk.way, Way::Join);
                    assert_eq!(hk.top.to_bits(), hx.floor.to_bits());
                    assert_eq!(hk.entry, hk.saddle[1]);
                    assert!(
                        leaves(hol, sibling).contains(&lab(hk.entry)),
                        "{x}: the entry of {k} drains outside {sibling}"
                    );
                }
                assert_eq!(
                    hs[a as usize].saddle,
                    [hs[b as usize].saddle[1], hs[b as usize].saddle[0]]
                );
                let [c0, c1] = hs[a as usize].saddle;
                assert!(
                    r.rank[c0 as usize] < r.rank[c1 as usize],
                    "{x}: the first child"
                );
            }
        }
        if hx.parent == NONE {
            assert!(earlier(other, x), "{x}: its saddle's far side");
            match hx.way {
                Way::Join => panic!("{x}: a root that joins"),
                Way::Saddle => {
                    fallback += 1;
                    assert_eq!(hx.entry, other);
                }
                Way::Sill => {
                    let lv = leaves(hol, x as u32);
                    let by: Vec<usize> = (0..np)
                        .filter(|&i| {
                            let p = &r.pits[i];
                            lv.contains(&(i as u32)) && hh(p.sill) == hx.top && earlier(p.target, x)
                        })
                        .collect();
                    assert!(!by.is_empty(), "{x}");
                    assert_eq!(hx.entry, r.pits[by[0]].target, "{x}");
                    // The saddle: the first pair of that pit's path that
                    // leaves the root's ground.
                    let inside = |c: CellId| lv.contains(&lab(c));
                    let crossing = r.pits[by[0]]
                        .path
                        .windows(2)
                        .find(|w| inside(w[0]) && !inside(w[1]))
                        .unwrap();
                    assert_eq!([own, other], [crossing[0], crossing[1]], "{x}");
                }
            }
            assert!(earlier(hx.entry, x), "{x}: its exit");
        }
    }

    // Own cells: the first hollow up from the cell's leaf whose top is above
    // it, in increasing (height, rank).
    for c in 0..n as CellId {
        let mut expected = NONE;
        if !r.outlet[c as usize] {
            let mut k = lab(c);
            while k != NONE && hh(c) >= hs[k as usize].top {
                k = hs[k as usize].parent;
            }
            expected = k;
        }
        assert_eq!(hol.cell_hollow[c as usize], expected, "cell {c}");
    }
    for (x, hx) in hs.iter().enumerate() {
        for w in hx.cells.windows(2) {
            let (a, b) = (w[0] as usize, w[1] as usize);
            assert!(
                h[a] < h[b] || (h[a] == h[b] && r.rank[a] < r.rank[b]),
                "{x}"
            );
        }
        for &c in &hx.cells {
            assert_eq!(hol.cell_hollow[c as usize] as usize, x);
            assert!(hh(c) >= hx.floor && hh(c) < hx.top);
        }
        if hx.is_degenerate() {
            assert!(hx.cells.is_empty());
        }
    }

    // The brute-force check.
    for x in 0..hs.len() as u32 {
        let hx = &hs[x as usize];
        let mine = mask(n, &subtree_cells(hol, x));
        let first = r.pits[leaves(hol, x)[0] as usize].cell;
        if hx.is_degenerate() {
            let at_or_below = reached(mesh, r, h, first, hx.top, true);
            assert!(
                (0..n).all(|c| !mine[c] || at_or_below[c]),
                "degenerate hollow {x}: a cell beyond its top"
            );
        } else {
            let below = reached(mesh, r, h, first, hx.top, false);
            assert!(
                mine == below,
                "hollow {x} (top {}): its cells are not those below its top; \
                 in the subtree only: {:?}; reached only: {:?}",
                hx.top,
                (0..n).filter(|&c| mine[c] && !below[c]).collect::<Vec<_>>(),
                (0..n).filter(|&c| below[c] && !mine[c]).collect::<Vec<_>>()
            );
        }
    }
    // Roots against the filled surface.
    for &x in &hol.roots {
        let top = hs[x as usize].top;
        for c in subtree_cells(hol, x) {
            assert_eq!(
                r.level[c as usize].to_bits(),
                top.to_bits(),
                "root {x}: {c}"
            );
        }
    }
    for c in 0..n {
        if !r.outlet[c] {
            assert_eq!(
                hol.cell_hollow[c] != NONE,
                r.level[c] > h[c] + 0.0,
                "cell {c}"
            );
        }
    }
    fallback
}

fn hollows_of(mesh: &SphereMesh, h: &[f64], outlet: &[bool]) -> (Routing, Hollows, usize) {
    let r = route(mesh, h, outlet);
    let hol = Hollows::new(mesh, &r, h);
    let fallback = check_hollows(mesh, h, &r, &hol);
    (r, hol, fallback)
}

/// Kinds of result a checked fill showed.
#[derive(Default, Debug)]
struct Seen {
    dry_pit: usize,
    marginal_only: usize,
    partly_full_leaf: usize,
    full_into_sibling: usize,
    joined_below_top: usize,
    root_overflowing: usize,
    degenerate_split: usize,
}

/// Every property of a steady state, recounted independently of the
/// solver's bookkeeping.
#[allow(clippy::too_many_arguments)]
fn check_fill(
    mesh: &SphereMesh,
    h: &[f64],
    r: &Routing,
    hol: &Hollows,
    areas: &[f64],
    supply: &[f64],
    loss: &[f64],
    f: &Fill,
    seen: &mut Seen,
) {
    let n = mesh.n_cells();
    let hs = &hol.hollows;
    let roots = r.roots();
    let lab = |c: CellId| label(r, &roots, c);
    let hh = |c: CellId| h[c as usize] + 0.0;
    let total: f64 = (0..n).filter(|&c| !r.outlet[c]).map(|c| supply[c]).sum();
    let tol = 1e-12 * total.max(f64::MIN_POSITIVE);

    // Cells, wet fractions and pools.
    let mut owner = vec![NONE; n];
    for (i, p) in f.pools.iter().enumerate() {
        if i > 0 {
            assert!(f.pools[i - 1].hollow < p.hollow);
        }
        for &c in &p.cells {
            assert_eq!(owner[c as usize], NONE, "{c} in two pools");
            owner[c as usize] = i as u32;
        }
    }
    for c in 0..n {
        assert!((0.0..=1.0).contains(&f.wet[c]), "{c}");
        assert_eq!(f.pool_at[c], owner[c], "{c}");
        assert_eq!(f.wet[c] > 0.0, owner[c] != NONE, "{c}");
        if r.outlet[c] {
            assert_eq!(f.wet[c], 0.0);
        }
    }

    // Each pool.
    let mut outflow_into = vec![0.0; hs.len()];
    for p in &f.pools {
        if p.full {
            let l = lab(p.into);
            if l != NONE {
                outflow_into[l as usize] += p.outflow;
            }
        }
    }
    for (i, p) in f.pools.iter().enumerate() {
        let x = p.hollow;
        let hx = &hs[x as usize];
        assert!(!hx.is_degenerate(), "a degenerate pool");
        // Connected through land cells at or below its level.
        let near = reached(mesh, r, h, p.cells[0], p.level, true);
        assert!(
            p.cells.iter().all(|&c| near[c as usize]),
            "pool {i}: not connected"
        );
        // The cells: the subtree's when full; else the descendants', then a
        // prefix of the own cells.
        let below: Vec<CellId> = hol
            .post_order(x)
            .into_iter()
            .filter(|&k| k != x)
            .flat_map(|k| hs[k as usize].cells.clone())
            .collect();
        assert_eq!(&p.cells[..below.len()], &below[..], "pool {i}");
        let own = &p.cells[below.len()..];
        assert_eq!(own, &hx.cells[..own.len()], "pool {i}");
        for &c in &p.cells[..p.cells.len() - 1] {
            assert_eq!(f.wet[c as usize], 1.0, "pool {i}: {c}");
        }
        // Inflow recounted: the supply of its leaves' ground and the other
        // pools' outflows into it.
        let lv = leaves(hol, x);
        let mut inflow = 0.0;
        let mut at_pits = 0.0;
        for c in 0..n as CellId {
            let l = lab(c);
            if !r.outlet[c as usize] && l != NONE && lv.contains(&l) {
                inflow += supply[c as usize];
            }
        }
        for &l in &lv {
            inflow += outflow_into[l as usize];
            at_pits += f.flow[r.pits[l as usize].cell as usize];
        }
        if p.full {
            inflow -= if lv.contains(&lab(p.into)) {
                p.outflow
            } else {
                0.0
            };
        }
        assert!(
            (inflow - p.inflow).abs() <= tol,
            "pool {i}: {inflow} {}",
            p.inflow
        );
        assert!(
            (at_pits - p.inflow).abs() <= tol,
            "pool {i}: {at_pits} {}",
            p.inflow
        );
        let recount: f64 = p
            .cells
            .iter()
            .map(|&c| f.wet[c as usize] * loss[c as usize])
            .sum();
        let area: f64 = p
            .cells
            .iter()
            .map(|&c| f.wet[c as usize] * areas[c as usize])
            .sum();
        assert!(relative_gap(area, p.area) <= 1e-12, "pool {i}");
        assert!(p.volume >= 0.0);
        if p.full {
            assert_eq!(p.level.to_bits(), hx.top.to_bits(), "pool {i}");
            assert_eq!(p.cells, subtree_cells(hol, x), "pool {i}");
            assert!(p.outflow >= 0.0, "pool {i}");
            assert!((p.outflow - (p.inflow - recount)).abs() <= tol, "pool {i}");
            assert!((p.loss - recount).abs() <= tol, "pool {i}");
            assert_ne!(p.into, NONE);
            if hx.parent == NONE {
                assert_eq!(p.into, hx.entry);
            }
        } else {
            assert!(
                (recount - p.inflow).abs() <= tol,
                "pool {i}: {recount} {}",
                p.inflow
            );
            assert_eq!(p.loss, p.inflow);
            assert_eq!(p.outflow, 0.0);
            assert_eq!(p.into, NONE);
            let last = *p.cells.last().unwrap();
            if own.len() < hx.cells.len() || f.wet[last as usize] < 1.0 {
                assert_eq!(p.level.to_bits(), hh(last).to_bits(), "pool {i}");
            }
            assert!(p.level >= hx.floor && p.level <= hx.top);
        }
        assert_eq!(p.inflow - p.loss, p.outflow);

        // What occurred.
        if !p.full && p.cells.len() == 1 {
            seen.marginal_only += 1;
        }
        if !p.full && hx.children.is_none() && p.cells.len() >= 2 {
            seen.partly_full_leaf += 1;
        }
        if p.full && hx.parent != NONE && p.outflow > 0.0 && lab(p.into) != NONE {
            let sibling = hs[hx.parent as usize]
                .children
                .unwrap()
                .into_iter()
                .find(|&k| k != x)
                .unwrap();
            if leaves(hol, sibling).contains(&lab(p.into)) {
                seen.full_into_sibling += 1;
            }
        }
        if !p.full && hx.children.is_some() {
            seen.joined_below_top += 1;
        }
        if p.full && hx.parent == NONE && p.outflow > 0.0 {
            seen.root_overflowing += 1;
        }
    }
    let full_pool_at = |k: u32| f.pools.iter().any(|p| p.hollow == k && p.full);
    for hx in hs {
        if hx.is_degenerate() {
            let [a, b] = hx.children.unwrap();
            if full_pool_at(a) && full_pool_at(b) {
                seen.degenerate_split += 1;
            }
        }
    }

    // No edge between wholly wet cells of two pools.
    for c in 0..n as CellId {
        if f.wet[c as usize] < 1.0 {
            continue;
        }
        for &m in mesh.cell_neighbors(c) {
            if f.wet[m as usize] == 1.0 {
                assert_eq!(f.pool_at[c as usize], f.pool_at[m as usize], "{c} {m}");
            }
        }
    }

    // Pits that receive water are wet.
    for p in &r.pits {
        let c = p.cell as usize;
        if f.flow[c] > 0.0 {
            assert!(f.wet[c] > 0.0, "pit {c}");
        } else {
            seen.dry_pit += 1;
        }
    }

    // The flow: supply and outflows down the receivers alone.
    let mut flow: Vec<f64> = (0..n)
        .map(|c| if r.outlet[c] { 0.0 } else { supply[c] })
        .collect();
    for p in f.pools.iter().filter(|p| p.full) {
        flow[p.into as usize] += p.outflow;
    }
    for &c in &r.order {
        let rec = r.receiver[c as usize];
        if rec != NONE {
            flow[rec as usize] += flow[c as usize];
        }
    }
    for c in 0..n {
        assert_eq!(flow[c].to_bits(), f.flow[c].to_bits(), "{c}");
    }

    // Conservation.
    let lost: f64 = f.pools.iter().map(|p| p.loss).sum();
    let out: f64 = (0..n).filter(|&c| r.outlet[c]).map(|c| f.flow[c]).sum();
    assert!((total - lost - out).abs() <= tol, "{total} {lost} {out}");

    // The same result from a second call.
    assert_eq!(&hol.fill(r, h, areas, supply, loss), f);
}

fn fill_checked(
    mesh: &SphereMesh,
    h: &[f64],
    r: &Routing,
    hol: &Hollows,
    areas: &[f64],
    supply: &[f64],
    loss: &[f64],
) -> Fill {
    let f = hol.fill(r, h, areas, supply, loss);
    check_fill(
        mesh,
        h,
        r,
        hol,
        areas,
        supply,
        loss,
        &f,
        &mut Seen::default(),
    );
    f
}

/// What reaches each cell down the receivers alone.
fn down_receivers(r: &Routing, source: &[f64]) -> Vec<f64> {
    let n = r.outlet.len();
    let mut acc: Vec<f64> = (0..n)
        .map(|c| if r.outlet[c] { 0.0 } else { source[c] })
        .collect();
    for &c in &r.order {
        let rec = r.receiver[c as usize];
        if rec != NONE {
            acc[rec as usize] += acc[c as usize];
        }
    }
    acc
}

/// Pseudo-random supply and loss: some cells of each zero, the loss scaled.
fn supply_and_loss(n: usize, seed: u64, loss_scale: f64) -> (Vec<f64>, Vec<f64>) {
    let mut rng = SplitMix(seed);
    let supply = (0..n)
        .map(|_| if rng.unit() < 0.2 { 0.0 } else { rng.unit() })
        .collect();
    let loss = (0..n)
        .map(|_| {
            if rng.unit() < 0.2 {
                0.0
            } else {
                loss_scale * rng.unit()
            }
        })
        .collect();
    (supply, loss)
}

// ---------------------------------------------------------------------------
// Known answers.

#[test]
fn one_bowl_fills_and_spills() {
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let p = mesh.cell_centers();
    let pit = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let q = -p[pit as usize];
    let ring = rings(&mesh, pit);
    let notch = (0..n).find(|&c| ring[c] == 2).unwrap() as CellId;
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, q) < 0.5).collect();
    let h: Vec<f64> = (0..n)
        .map(|c| match ring[c] {
            0 => 4000.0,
            1 => 4100.0,
            2 if c as CellId == notch => 4500.0,
            2 => 5000.0,
            _ => 3000.0 * arc_length(p[c], q) / PI,
        })
        .collect();
    let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
    assert_eq!(r.pits.len(), 1);
    assert_eq!(hol.hollows.len(), 1);
    let bowl = &hol.hollows[0];
    assert_eq!(bowl.top, 4500.0);
    assert_eq!(bowl.way, Way::Sill);
    assert_eq!(bowl.entry, r.pits[0].target);
    let mut ring1: Vec<CellId> = mesh.cell_neighbors(pit).to_vec();
    ring1.sort_unstable_by_key(|&c| r.rank[c as usize]);
    let k = ring1.len();
    let mut own = vec![pit];
    own.extend(&ring1);
    assert_eq!(bowl.cells, own);

    let areas = vec![1.0; n];
    let loss: Vec<f64> = (0..n)
        .map(|c| match ring[c] {
            0 => 4.0,
            1 => 2.0,
            _ => 1.0,
        })
        .collect();
    let cap = 4.0 + 2.0 * k as f64;
    let at_pit = |s: f64| {
        let mut supply = vec![0.0; n];
        supply[pit as usize] = s;
        fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &loss)
    };

    // Dry.
    let f = at_pit(0.0);
    assert!(f.pools.is_empty());
    assert!(f.flow.iter().all(|&x| x == 0.0));
    assert!(f.wet.iter().all(|&x| x == 0.0));

    // A marginal lake on the pit alone.
    let f = at_pit(1.0);
    assert_eq!(f.pools.len(), 1);
    let lake = &f.pools[0];
    assert_eq!(lake.cells, vec![pit]);
    assert!(!lake.full);
    assert_eq!(f.wet[pit as usize], 0.25);
    assert_eq!((lake.level, lake.area, lake.volume), (4000.0, 0.25, 0.0));
    assert_eq!(
        (lake.inflow, lake.loss, lake.outflow, lake.into),
        (1.0, 1.0, 0.0, NONE)
    );

    // Partly full: the pit, two ring cells and half of a third.
    let f = at_pit(4.0 + 2.0 * 2.5);
    let lake = &f.pools[0];
    assert_eq!(lake.cells, own[..4].to_vec());
    let wet: Vec<f64> = own.iter().map(|&c| f.wet[c as usize]).collect();
    assert_eq!(&wet[..4], &[1.0, 1.0, 1.0, 0.5]);
    assert!(wet[4..].iter().all(|&w| w == 0.0));
    assert_eq!((lake.level, lake.area, lake.volume), (4100.0, 3.5, 100.0));

    // Exactly full: no outflow.
    let f = at_pit(cap);
    let lake = &f.pools[0];
    assert!(lake.full);
    assert_eq!(lake.cells, own);
    assert_eq!(lake.level, 4500.0);
    assert_eq!(lake.area, (1 + k) as f64);
    assert_eq!(lake.volume, 500.0 + 400.0 * k as f64);
    assert_eq!(
        (lake.loss, lake.outflow, lake.into),
        (cap, 0.0, r.pits[0].target)
    );

    // Full and spilling into the target.
    let f = at_pit(cap + 3.0);
    let lake = &f.pools[0];
    assert_eq!(
        (lake.inflow, lake.loss, lake.outflow),
        (cap + 3.0, cap, 3.0)
    );
    assert_eq!(f.flow[r.pits[0].target as usize], 3.0);
    let sea: f64 = (0..n).filter(|&c| outlet[c]).map(|c| f.flow[c]).sum();
    assert_eq!(sea, 3.0);
}

/// Two bowls A and B four rings apart inside one rim: a saddle cell at 500
/// m between them, B's second ring a shelf at 600 m, the rim at 1000 m with
/// a notch at 800 m beside A.
struct TwoBowls {
    mesh: SphereMesh,
    h: Vec<f64>,
    outlet: Vec<bool>,
    a: CellId,
    b: CellId,
    saddle: CellId,
    ring_a: Vec<CellId>,
    ring_b: Vec<CellId>,
    shelf: Vec<CellId>,
}

fn two_bowls() -> TwoBowls {
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let p = mesh.cell_centers().to_vec();
    let a = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let da = rings(&mesh, a);
    let b = (0..n).find(|&c| da[c] == 4).unwrap() as CellId;
    let db = rings(&mesh, b);
    let saddle = (0..n).find(|&c| da[c] == 2 && db[c] == 2).unwrap() as CellId;
    let notch = (0..n)
        .filter(|&c| da[c] == 2)
        .max_by_key(|&c| (db[c], std::cmp::Reverse(c)))
        .unwrap() as CellId;
    assert!(db[notch as usize] >= 5);
    let q = -p[saddle as usize];
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, q) < 0.5).collect();
    let h: Vec<f64> = (0..n)
        .map(|c| {
            let ci = c as CellId;
            if ci == a {
                100.0
            } else if ci == b {
                200.0
            } else if da[c] == 1 || db[c] == 1 {
                300.0
            } else if ci == saddle {
                500.0
            } else if ci == notch {
                800.0
            } else if da[c] == 2 {
                1000.0
            } else if db[c] == 2 {
                600.0
            } else if db[c] == 3 {
                1000.0
            } else {
                400.0 * arc_length(p[c], q) / PI
            }
        })
        .collect();
    assert!(!(0..n).any(|c| outlet[c] && (da[c] <= 3 || db[c] <= 4)));
    let cells = |f: &dyn Fn(usize) -> bool| -> Vec<CellId> {
        (0..n).filter(|&c| f(c)).map(|c| c as CellId).collect()
    };
    TwoBowls {
        ring_a: cells(&|c| da[c] == 1),
        ring_b: cells(&|c| db[c] == 1),
        shelf: cells(&|c| db[c] == 2 && h[c] == 600.0),
        mesh,
        h,
        outlet,
        a,
        b,
        saddle,
    }
}

#[test]
fn two_bowls_fill_apart_spill_both_ways_and_join() {
    let w = two_bowls();
    let n = w.mesh.n_cells();
    let (r, hol, _) = hollows_of(&w.mesh, &w.h, &w.outlet);
    assert_eq!(r.pits.len(), 2);
    let roots = r.roots();
    let (la, lb) = (r.pit_at[w.a as usize], r.pit_at[w.b as usize]);
    assert!(la != NONE && lb != NONE);
    let hs = &hol.hollows;
    assert_eq!(hs.len(), 3);
    assert_eq!(hol.roots, vec![2]);
    let join = &hs[2];
    assert_eq!((join.floor, join.top), (500.0, 800.0));
    assert_eq!(join.way, Way::Sill);
    assert_eq!(join.entry, r.pits[la as usize].target);
    for leaf in [la, lb] {
        assert_eq!(hs[leaf as usize].top, 500.0);
    }
    let by_rank = |mut v: Vec<CellId>| {
        v.sort_unstable_by_key(|&c| r.rank[c as usize]);
        v
    };
    let mut own_a = vec![w.a];
    own_a.extend(by_rank(w.ring_a.clone()));
    let mut own_b = vec![w.b];
    own_b.extend(by_rank(w.ring_b.clone()));
    let mut own_join = vec![w.saddle];
    own_join.extend(by_rank(w.shelf.clone()));
    assert_eq!(hs[la as usize].cells, own_a);
    assert_eq!(hs[lb as usize].cells, own_b);
    assert_eq!(join.cells, own_join);
    // Each bowl overflows across the saddle into the other.
    for (from, to) in [(la, lb), (lb, la)] {
        let e = hs[from as usize].entry;
        assert_eq!(label(&r, &roots, e), to);
        assert!(e == w.saddle || w.mesh.cell_neighbors(w.saddle).contains(&e));
    }

    let areas = vec![1.0; n];
    let loss = vec![1.0; n];
    let cap_a = own_a.len() as f64;
    let cap_b = own_b.len() as f64;
    let cap_own = own_join.len() as f64;
    assert!(w.shelf.len() >= 3);
    let fill = |sa: f64, sb: f64| {
        let mut supply = vec![0.0; n];
        supply[w.a as usize] = sa;
        supply[w.b as usize] = sb;
        fill_checked(&w.mesh, &w.h, &r, &hol, &areas, &supply, &loss)
    };
    let wets = |f: &Fill, cells: &[CellId]| -> Vec<f64> {
        cells.iter().map(|&c| f.wet[c as usize]).collect()
    };
    let pool_of = |f: &Fill, x: u32| f.pools.iter().find(|p| p.hollow == x).unwrap().clone();

    // Both partly full, apart.
    let f = fill(2.5, 1.5);
    assert_eq!(f.pools.len(), 2);
    let (pa, pb) = (pool_of(&f, la), pool_of(&f, lb));
    assert!(!pa.full && !pb.full);
    assert_eq!(pa.cells, own_a[..3].to_vec());
    assert_eq!(&wets(&f, &own_a)[..4], &[1.0, 1.0, 0.5, 0.0]);
    assert_eq!(pb.cells, own_b[..2].to_vec());
    assert_eq!(&wets(&f, &own_b)[..3], &[1.0, 0.5, 0.0]);
    assert_eq!((pa.level, pb.level), (300.0, 300.0));
    assert_eq!((pa.volume, pb.volume), (200.0, 100.0));

    // One full and spilling into the other, each way in turn.
    for (from, to, own_to, s_from, s_to) in [(la, lb, &own_b, w.a, w.b), (lb, la, &own_a, w.b, w.a)]
    {
        let cap_from = if from == la { cap_a } else { cap_b };
        let mut supply = vec![0.0; n];
        supply[s_from as usize] = cap_from + 2.0;
        supply[s_to as usize] = 0.5;
        let f = fill_checked(&w.mesh, &w.h, &r, &hol, &areas, &supply, &loss);
        assert_eq!(f.pools.len(), 2);
        let (pf, pt) = (pool_of(&f, from), pool_of(&f, to));
        assert!(pf.full && !pt.full, "{from} into {to}");
        assert_eq!(
            (pf.level, pf.outflow, pf.into),
            (500.0, 2.0, hs[from as usize].entry)
        );
        assert_eq!(pt.inflow, 2.5);
        assert_eq!(pt.cells, own_to[..3].to_vec());
        assert_eq!(&wets(&f, own_to)[..4], &[1.0, 1.0, 0.5, 0.0]);
        assert_eq!(f.flow[s_to as usize], 2.5);
        assert!(
            f.flow
                .iter()
                .enumerate()
                .all(|(c, &x)| !w.outlet[c] || x == 0.0)
        );
    }

    // Both full and joined, the level on the shelf below the rim.
    let f = fill(cap_a + 1.0, cap_b + 2.5);
    assert_eq!(f.pools.len(), 1);
    let pool = &f.pools[0];
    assert_eq!(pool.hollow, 2);
    assert!(!pool.full);
    let mut cells = subtree_cells(&hol, 0);
    cells.extend(subtree_cells(&hol, 1));
    if join.children.unwrap()[0] != 0 {
        cells = subtree_cells(&hol, 1);
        cells.extend(subtree_cells(&hol, 0));
    }
    cells.extend(&own_join[..4]);
    assert_eq!(pool.cells, cells);
    assert_eq!(&wets(&f, &own_join)[..5], &[1.0, 1.0, 1.0, 0.5, 0.0]);
    assert_eq!(pool.level, 600.0);
    let below_a = 500.0 + 300.0 * w.ring_a.len() as f64;
    let below_b = 400.0 + 300.0 * w.ring_b.len() as f64;
    assert_eq!(pool.volume, below_a + below_b + 100.0);
    assert_eq!(
        (pool.inflow, pool.loss),
        (cap_a + cap_b + 3.5, cap_a + cap_b + 3.5)
    );

    // Joined, full and over the rim.
    let f = fill(cap_a + 5.0, cap_b + cap_own + 3.0);
    assert_eq!(f.pools.len(), 1);
    let pool = &f.pools[0];
    assert!(pool.full);
    assert_eq!(
        (pool.level, pool.outflow, pool.into),
        (800.0, 8.0, join.entry)
    );
    assert_eq!(pool.cells, subtree_cells(&hol, 2));
    assert_eq!(f.flow[join.entry as usize], 8.0);
    let sea: f64 = (0..n).filter(|&c| w.outlet[c]).map(|c| f.flow[c]).sum();
    assert_eq!(sea, 8.0);
}

#[test]
fn a_perched_hollow_overflows_into_another_tree() {
    // A crater at 700 m with a rim at 900 m and a notch at 800 m, standing in
    // a bowl whose floor is below 350 m and whose rim has a notch at 500 m.
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let p = mesh.cell_centers();
    let inner = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let q = -p[inner as usize];
    let ring = rings(&mesh, inner);
    let inner_notch = mesh.cell_neighbors(inner)[0];
    let outer = (0..n).find(|&c| ring[c] == 3).unwrap() as CellId;
    let outer_notch = (0..n).find(|&c| ring[c] == 5).unwrap() as CellId;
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
            0 => 700.0,
            1 if c as CellId == inner_notch => 800.0,
            1 => 900.0,
            2..=4 => 150.0 + 10.0 * step[c] as f64,
            5 if c as CellId == outer_notch => 500.0,
            5 => 600.0,
            _ => 400.0 * arc_length(p[c], q) / PI,
        })
        .collect();
    assert!((0..n).filter(|&c| floor[c]).all(|c| h[c] < 350.0));
    let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
    assert_eq!(r.pits.len(), 2);
    let (li, lo) = (r.pit_at[inner as usize], r.pit_at[outer as usize]);
    let hs = &hol.hollows;
    assert_eq!(hs.len(), 2);
    assert_eq!(hol.roots, vec![lo, li]);
    assert_eq!((hs[lo as usize].top, hs[li as usize].top), (500.0, 800.0));
    assert_eq!(hs[li as usize].way, Way::Sill);
    let target = r.pits[li as usize].target;
    assert_eq!(r.pits[li as usize].sill, inner_notch);
    assert_eq!(hs[li as usize].entry, target);
    assert!(floor[target as usize]);
    assert_eq!(hs[li as usize].cells, vec![inner]);

    let areas = vec![1.0; n];
    let loss: Vec<f64> = (0..n).map(|c| if floor[c] { 2.0 } else { 1.0 }).collect();
    let mut supply = vec![0.0; n];
    supply[inner as usize] = 4.0;
    let f = fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &loss);
    assert_eq!(f.pools.len(), 2);
    let pi = f.pools.iter().find(|x| x.hollow == li).unwrap();
    let po = f.pools.iter().find(|x| x.hollow == lo).unwrap();
    assert!(pi.full);
    assert_eq!((pi.level, pi.outflow, pi.into), (800.0, 3.0, target));
    assert!(!po.full);
    assert_eq!(po.inflow, 3.0);
    let own = &hs[lo as usize].cells;
    assert_eq!(own[0], outer);
    assert_eq!(po.cells, own[..2].to_vec());
    assert_eq!((f.wet[own[0] as usize], f.wet[own[1] as usize]), (1.0, 0.5));
    assert_eq!(po.level, h[own[1] as usize]);
    assert_eq!(po.level, 160.0);
}

#[test]
fn three_hollows_meeting_at_one_cell_fill_in_turn() {
    // A hub cell at 500 m; three of its neighbours are pits (100, 110 and
    // 120 m), the other three and the next ring a rim at 1000 m, with a
    // notch at 800 m beside the first pit.
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let p = mesh.cell_centers();
    let hub = cell_nearest(&mesh, 0.3, 0.4, 0.866);
    let ring1 = mesh.cell_neighbors(hub).to_vec();
    assert_eq!(ring1.len(), 6);
    let ring = rings(&mesh, hub);
    let notch = (0..n)
        .find(|&c| ring[c] == 2 && mesh.cell_neighbors(c as CellId).contains(&ring1[0]))
        .unwrap() as CellId;
    let q = -p[hub as usize];
    let outlet: Vec<bool> = p.iter().map(|&c| arc_length(c, q) < 0.5).collect();
    let h: Vec<f64> = (0..n)
        .map(|c| {
            let ci = c as CellId;
            if ci == hub {
                500.0
            } else if ci == ring1[0] {
                100.0
            } else if ci == ring1[2] {
                110.0
            } else if ci == ring1[4] {
                120.0
            } else if ci == notch {
                800.0
            } else if ring[c] <= 2 {
                1000.0
            } else {
                400.0 * arc_length(p[c], q) / PI
            }
        })
        .collect();
    let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
    assert_eq!(r.pits.len(), 3);
    let roots = r.roots();
    let hs = &hol.hollows;
    assert_eq!(hs.len(), 5);
    // u holds the hub's ground; v is joined to it first, then w.
    let u = label(&r, &roots, hub);
    let others: Vec<u32> = [ring1[0], ring1[2], ring1[4]]
        .iter()
        .map(|&c| r.pit_at[c as usize])
        .filter(|&l| l != u)
        .collect();
    let key = |l: u32| {
        let (a, b) = (
            r.rank[hub as usize],
            r.rank[r.pits[l as usize].cell as usize],
        );
        (a.min(b), a.max(b))
    };
    let (v, w) = if key(others[0]) < key(others[1]) {
        (others[0], others[1])
    } else {
        (others[1], others[0])
    };
    let cell = |l: u32| r.pits[l as usize].cell;
    let (j1, j2) = (3u32, 4u32);
    let (d1, d2) = (&hs[3], &hs[4]);
    assert!(d1.is_degenerate() && !d2.is_degenerate());
    assert_eq!((d1.floor, d2.floor, d2.top), (500.0, 500.0, 800.0));
    let mut kids = d1.children.unwrap();
    kids.sort_unstable();
    let mut uv = [u, v];
    uv.sort_unstable();
    assert_eq!(kids, uv);
    assert!(d2.children.unwrap().contains(&j1) && d2.children.unwrap().contains(&w));
    assert_eq!(d2.cells, vec![hub]);
    assert_eq!(hol.roots, vec![j2]);
    assert_eq!(hs[u as usize].entry, cell(v));
    assert_eq!(hs[v as usize].entry, hub);
    assert_eq!(d1.entry, cell(w));
    assert_eq!(hs[w as usize].entry, hub);
    let exit = d2.entry;
    assert_eq!(d2.way, Way::Sill);

    let areas = vec![1.0; n];
    let loss = vec![1.0; n];
    let fill = |su: f64, sv: f64, sw: f64| {
        let mut supply = vec![0.0; n];
        supply[cell(u) as usize] = su;
        supply[cell(v) as usize] = sv;
        supply[cell(w) as usize] = sw;
        fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &loss)
    };
    // (hollow, full, level, wet of the last cell, inflow, outflow, into).
    type Expected = (u32, bool, f64, f64, f64, f64, CellId);
    let pools = |f: &Fill| -> Vec<Expected> {
        f.pools
            .iter()
            .map(|p| {
                let last = *p.cells.last().unwrap();
                (
                    p.hollow,
                    p.full,
                    p.level,
                    f.wet[last as usize],
                    p.inflow,
                    p.outflow,
                    p.into,
                )
            })
            .collect()
    };
    let sorted = |mut v: Vec<Expected>| {
        v.sort_by_key(|e| e.0);
        v
    };
    let hw = h[cell(w) as usize];
    let hv = h[cell(v) as usize];

    // w alone, partly.
    let f = fill(0.0, 0.0, 0.5);
    assert_eq!(pools(&f), vec![(w, false, hw, 0.5, 0.5, 0.0, NONE)]);
    // w full; its overflow fills u, whose overflow half fills v.
    let f = fill(0.0, 0.0, 2.5);
    assert_eq!(
        pools(&f),
        sorted(vec![
            (u, true, 500.0, 1.0, 1.5, 0.5, cell(v)),
            (v, false, hv, 0.5, 0.5, 0.0, NONE),
            (w, true, 500.0, 1.0, 2.5, 1.5, hub),
        ])
    );
    assert_eq!(f.flow[cell(u) as usize], 1.5);
    // All three full: one pool over the hub, half of it wet.
    let f = fill(0.0, 0.0, 3.5);
    assert_eq!(pools(&f), vec![(j2, false, 500.0, 0.5, 3.5, 0.0, NONE)]);
    let mut cells = subtree_cells(&hol, d2.children.unwrap()[0]);
    cells.extend(subtree_cells(&hol, d2.children.unwrap()[1]));
    cells.push(hub);
    assert_eq!(f.pools[0].cells, cells);
    // Over the notch.
    let f = fill(0.0, 0.0, 6.0);
    assert_eq!(pools(&f), vec![(j2, true, 800.0, 1.0, 6.0, 2.0, exit)]);
    // The degenerate join full, its two hollows separate pools overflowing
    // into w: both full on their own,
    let f = fill(1.5, 1.0, 0.0);
    assert_eq!(
        pools(&f),
        sorted(vec![
            (u, true, 500.0, 1.0, 1.5, 0.5, cell(w)),
            (v, true, 500.0, 1.0, 1.0, 0.0, cell(w)),
            (w, false, hw, 0.5, 0.5, 0.0, NONE),
        ])
    );
    // or v full by u's overflow.
    let f = fill(2.0, 0.5, 0.0);
    assert_eq!(
        pools(&f),
        sorted(vec![
            (u, true, 500.0, 1.0, 2.0, 1.0, cell(v)),
            (v, true, 500.0, 1.0, 1.5, 0.5, cell(w)),
            (w, false, hw, 0.5, 0.5, 0.0, NONE),
        ])
    );
}

// ---------------------------------------------------------------------------
// The hierarchy against brute force.

#[test]
fn the_hierarchy_holds_by_brute_force_on_pseudo_random_worlds() {
    let mut seed = 101;
    for f in [4, 8, 12, 24] {
        let mesh = SphereMesh::geodesic(f);
        for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                seed += 1;
                let outlet = outlets(&mesh, o);
                let (r, hol, fallback) = hollows_of(&mesh, &h, &outlet);
                let degenerate = hol.hollows.iter().filter(|x| x.is_degenerate()).count();
                eprintln!(
                    "f {f}, {o:?}, {k:?}: {} pits, {} hollows, {} roots, {degenerate} degenerate, \
                     {fallback} roots by the saddle",
                    r.pits.len(),
                    hol.hollows.len(),
                    hol.roots.len()
                );
                assert_eq!(fallback, 0, "f {f}, {o:?}, {k:?}");
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Invariants of the steady state.

#[test]
fn with_no_loss_every_hollow_is_full_to_the_filled_surface() {
    let mut seed = 201;
    for f in [8, 12, 24] {
        let mesh = SphereMesh::geodesic(f);
        let n = mesh.n_cells();
        let areas = mesh.cell_areas();
        for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                let outlet = outlets(&mesh, o);
                let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
                let mut rng = SplitMix(seed);
                seed += 1;
                let supply: Vec<f64> = (0..n).map(|_| 0.5 + rng.unit()).collect();
                let loss = vec![0.0; n];
                let fl = fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &loss);
                assert!(fl.pools.iter().all(|p| p.full));
                for c in 0..n {
                    if r.outlet[c] {
                        continue;
                    }
                    let wet = r.level[c] > h[c] + 0.0;
                    assert_eq!(fl.wet[c], if wet { 1.0 } else { 0.0 }, "{c}");
                    if wet {
                        let pool = &fl.pools[fl.pool_at[c] as usize];
                        assert_eq!(pool.level.to_bits(), r.level[c].to_bits(), "{c}");
                    }
                }
                if matches!(k, Heights::Quantised) {
                    continue;
                }
                let acc = r.accumulate(&supply);
                for c in 0..n {
                    if r.outlet[c] || fl.wet[c] == 0.0 {
                        assert!(
                            relative_gap(fl.flow[c], acc[c]) <= 1e-12,
                            "f {f}, {o:?}, {k:?}: cell {c}: {} {}",
                            fl.flow[c],
                            acc[c]
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn the_steady_state_holds_on_pseudo_random_worlds() {
    let mut seen = Seen::default();
    let mut seed = 301;
    for f in [4, 8, 12, 24] {
        let mesh = SphereMesh::geodesic(f);
        let n = mesh.n_cells();
        let areas = mesh.cell_areas();
        for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                let outlet = outlets(&mesh, o);
                let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
                for scale in [0.0, 0.05, 0.5, 3.0, 50.0] {
                    seed += 1;
                    let (supply, loss) = supply_and_loss(n, seed, scale);
                    let fl = hol.fill(&r, &h, &areas, &supply, &loss);
                    check_fill(&mesh, &h, &r, &hol, &areas, &supply, &loss, &fl, &mut seen);
                }
            }
        }
    }
    eprintln!("{seen:?}");
    assert!(seen.dry_pit > 0);
    assert!(seen.marginal_only > 0);
    assert!(seen.partly_full_leaf > 0);
    assert!(seen.full_into_sibling > 0);
    assert!(seen.joined_below_top > 0);
    assert!(seen.root_overflowing > 0);
    assert!(seen.degenerate_split > 0);
}

#[test]
fn more_supply_never_lowers_and_more_loss_never_raises() {
    let mut seed = 401;
    for f in [8, 12] {
        let mesh = SphereMesh::geodesic(f);
        let n = mesh.n_cells();
        let areas = mesh.cell_areas();
        for o in [Outlets::Patches, Outlets::OneCell] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                let outlet = outlets(&mesh, o);
                let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
                seed += 1;
                let (supply, loss) = supply_and_loss(n, seed, 0.5);
                let total: f64 = supply.iter().sum();
                let base = fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &loss);
                for factor in [1.5, 2.0, 8.0] {
                    let more: Vec<f64> = supply.iter().map(|s| s * factor).collect();
                    let up = fill_checked(&mesh, &h, &r, &hol, &areas, &more, &loss);
                    let lossier: Vec<f64> = loss.iter().map(|l| l * factor).collect();
                    let down = fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &lossier);
                    for c in 0..n {
                        if r.outlet[c] {
                            assert!(up.flow[c] >= base.flow[c] - 1e-12 * total, "{c}");
                            assert!(down.flow[c] <= base.flow[c] + 1e-12 * total, "{c}");
                        } else {
                            assert!(
                                up.wet[c] >= base.wet[c],
                                "{c}: {} {}",
                                up.wet[c],
                                base.wet[c]
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn no_supply_gives_no_water_and_a_huge_loss_keeps_each_pool_on_its_pit() {
    let mut seed = 501;
    for f in [8, 12] {
        let mesh = SphereMesh::geodesic(f);
        let n = mesh.n_cells();
        let areas = mesh.cell_areas();
        for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
            let h = heights(&mesh, k, seed);
            seed += 1;
            let outlet = outlets(&mesh, Outlets::Patches);
            let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
            let (supply, loss) = supply_and_loss(n, seed, 1.0);
            let dry = fill_checked(&mesh, &h, &r, &hol, &areas, &vec![0.0; n], &loss);
            assert!(dry.pools.is_empty());
            assert!(dry.flow.iter().all(|&x| x == 0.0));

            let supply: Vec<f64> = supply.iter().map(|s| 0.5 + s).collect();
            let huge = vec![1e30; n];
            let fl = fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &huge);
            let alone = down_receivers(&r, &supply);
            assert_eq!(fl.pools.len(), r.pits.len());
            for (p, pit) in fl.pools.iter().zip(&r.pits) {
                assert!(!p.full);
                assert_eq!(p.cells, vec![pit.cell]);
                assert_eq!(p.level, h[pit.cell as usize]);
                assert_eq!(fl.wet[pit.cell as usize], alone[pit.cell as usize] / 1e30);
            }
            for c in 0..n {
                if r.outlet[c] {
                    assert_eq!(fl.flow[c], alone[c], "{c}");
                }
            }
        }
    }
}

#[test]
fn swapped_hemispheres_give_the_swapped_hollows() {
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let sigma = antipodes(&mesh);
    let s = |c: CellId| if c == NONE { NONE } else { sigma[c as usize] };
    let mut rng = SplitMix(2026);
    let h: Vec<f64> = (0..n).map(|_| 3000.0 * rng.unit()).collect();
    let outlet: Vec<bool> = (0..n).map(|c| c == 7).collect();
    let (supply, loss) = supply_and_loss(n, 2027, 0.5);
    let areas = mesh.cell_areas();
    let swap = |v: &[f64]| {
        let mut out = vec![0.0; n];
        for i in 0..n {
            out[sigma[i] as usize] = v[i];
        }
        out
    };
    let o2: Vec<bool> = (0..n).map(|c| outlet[sigma[c] as usize]).collect();
    let (h2, supply2, loss2, areas2) = (swap(&h), swap(&supply), swap(&loss), swap(&areas));

    let (ra, a, _) = hollows_of(&mesh, &h, &outlet);
    let (rb, b, _) = hollows_of(&mesh, &h2, &o2);
    assert_eq!(a.hollows.len(), b.hollows.len());
    assert_eq!(a.roots, b.roots);
    let mut degenerate = 0;
    for (x, y) in a.hollows.iter().zip(&b.hollows) {
        assert_eq!(y.parent, x.parent);
        assert_eq!(y.children, x.children);
        assert_eq!(y.pit, x.pit);
        assert_eq!(y.floor.to_bits(), x.floor.to_bits());
        assert_eq!(y.top.to_bits(), x.top.to_bits());
        assert_eq!(y.saddle, x.saddle.map(s));
        assert_eq!(y.way, x.way);
        assert_eq!(y.entry, s(x.entry));
        assert_eq!(y.cells, x.cells.iter().map(|&c| s(c)).collect::<Vec<_>>());
        degenerate += usize::from(x.is_degenerate());
    }
    for i in 0..n {
        assert_eq!(b.cell_hollow[sigma[i] as usize], a.cell_hollow[i]);
    }

    let fa = fill_checked(&mesh, &h, &ra, &a, &areas, &supply, &loss);
    let fb = fill_checked(&mesh, &h2, &rb, &b, &areas2, &supply2, &loss2);
    assert_eq!(fa.pools.len(), fb.pools.len());
    let total: f64 = supply.iter().sum();
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * total;
    for (x, y) in fa.pools.iter().zip(&fb.pools) {
        assert_eq!(y.hollow, x.hollow);
        assert_eq!(y.full, x.full);
        assert_eq!(y.level.to_bits(), x.level.to_bits());
        assert_eq!(y.cells, x.cells.iter().map(|&c| s(c)).collect::<Vec<_>>());
        assert_eq!(y.into, s(x.into));
        assert!(close(y.inflow, x.inflow) && close(y.loss, x.loss) && close(y.outflow, x.outflow));
        assert!(relative_gap(y.area, x.area) <= 1e-12);
        assert!(relative_gap(y.volume, x.volume) <= 1e-12);
    }
    for i in 0..n {
        let j = sigma[i] as usize;
        assert_eq!(fb.pool_at[j], fa.pool_at[i]);
        assert!((fb.wet[j] - fa.wet[i]).abs() <= 1e-12, "{i}");
        assert!(close(fb.flow[j], fa.flow[i]), "{i}");
    }
    eprintln!(
        "{} pits, {} hollows, {degenerate} degenerate, {} pools",
        ra.pits.len(),
        a.hollows.len(),
        fa.pools.len()
    );
}

#[test]
fn a_deep_world_needs_no_recursion() {
    let mesh = SphereMesh::geodesic(64);
    let n = mesh.n_cells();
    let h = heights(&mesh, Heights::Noise, 64);
    let outlet = outlets(&mesh, Outlets::OneCell);
    let r = Routing::new(&mesh, &h, &outlet);
    let started = Instant::now();
    let hol = Hollows::new(&mesh, &r, &h);
    let built = started.elapsed();
    let areas = mesh.cell_areas();
    let (supply, loss) = supply_and_loss(n, 64, 0.5);
    let started = Instant::now();
    let fl = hol.fill(&r, &h, &areas, &supply, &loss);
    let filled = started.elapsed();
    let mut depth = vec![0u32; hol.hollows.len()];
    for x in (0..hol.hollows.len()).rev() {
        let p = hol.hollows[x].parent;
        if p != NONE {
            depth[x] = depth[p as usize] + 1;
        }
    }
    let deepest = depth.iter().max().unwrap();
    let degenerate = hol.hollows.iter().filter(|x| x.is_degenerate()).count();
    eprintln!(
        "{n} cells, {} pits, {} hollows ({degenerate} degenerate), {} roots, deepest {deepest}; \
         new {built:?}, fill {filled:?}, {} pools",
        r.pits.len(),
        hol.hollows.len(),
        hol.roots.len(),
        fl.pools.len()
    );
    let total: f64 = (0..n).filter(|&c| !r.outlet[c]).map(|c| supply[c]).sum();
    let lost: f64 = fl.pools.iter().map(|p| p.loss).sum();
    let out: f64 = (0..n).filter(|&c| r.outlet[c]).map(|c| fl.flow[c]).sum();
    assert!(
        (total - lost - out).abs() <= 1e-12 * total,
        "{total} {lost} {out}"
    );
    assert!(*deepest > 10);
}

// ---------------------------------------------------------------------------
// The pinned result.

#[test]
fn the_pinned_fill_is_unchanged() {
    // Taken when the hollows were built (M3 step 6.2), on the routing's
    // pinned world. Supply and loss are dyadic fractions from integers.
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let mut rng = SplitMix(0x5eed);
    let base = of_centres(&mesh, smooth);
    let h: Vec<f64> = base.iter().map(|b| b + (rng.next() % 400) as f64).collect();
    let outlet: Vec<bool> = base.iter().map(|&b| b < -500.0).collect();
    let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
    let mut rng = SplitMix(0x62);
    let supply: Vec<f64> = (0..n).map(|_| (rng.next() % 8) as f64 / 4.0).collect();
    let loss: Vec<f64> = (0..n).map(|_| (rng.next() % 16) as f64 / 8.0).collect();
    let areas = vec![1.0; n];
    let fl = fill_checked(&mesh, &h, &r, &hol, &areas, &supply, &loss);

    let nodes = hash(
        hol.hollows
            .iter()
            .flat_map(|x| [x.parent as u64, x.top.to_bits()]),
    );
    let cells = hash(hol.cell_hollow.iter().map(|&x| x as u64));
    let pools = hash(fl.pools.iter().flat_map(|p| {
        let marginal = if p.full {
            NONE
        } else {
            *p.cells.last().unwrap()
        };
        [
            p.hollow as u64,
            p.full as u64,
            p.level.to_bits(),
            marginal as u64,
        ]
    }));
    let wet = hash(fl.wet.iter().map(|x| x.to_bits()));
    let found = (hol.hollows.len(), fl.pools.len(), nodes, cells, pools, wet);
    eprintln!("{found:x?}");
    assert_eq!(
        found,
        (
            38,
            38,
            0x78e6_b188_d241_fe15,
            0x6817_c30f_d150_8c11,
            0xcfa3_9964_031e_8d2e,
            0x1f43_b630_08aa_1553
        )
    );
}

#[test]
fn the_pinned_fill_with_joins_is_unchanged() {
    // Taken at M3 step 6.2, on the unswapped world of
    // `swapped_hemispheres_give_the_swapped_hollows`, with a supply and loss
    // under which pools sit on joins, spill into siblings, overflow roots
    // and split a full degenerate join.
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let mut rng = SplitMix(2026);
    let h: Vec<f64> = (0..n).map(|_| 3000.0 * rng.unit()).collect();
    let outlet: Vec<bool> = (0..n).map(|c| c == 7).collect();
    let (r, hol, _) = hollows_of(&mesh, &h, &outlet);
    let areas = mesh.cell_areas();
    let (supply, loss) = supply_and_loss(n, 2, 5.0);
    let fl = hol.fill(&r, &h, &areas, &supply, &loss);
    let mut seen = Seen::default();
    check_fill(&mesh, &h, &r, &hol, &areas, &supply, &loss, &fl, &mut seen);
    eprintln!("{seen:?}");
    assert!(seen.joined_below_top > 0);
    assert!(seen.full_into_sibling > 0);
    assert!(seen.root_overflowing > 0);
    assert!(seen.degenerate_split > 0);

    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let nodes = hash(hol.hollows.iter().flat_map(|x| {
        let [c0, c1] = x.children.unwrap_or([NONE, NONE]);
        let way = match x.way {
            Way::Join => 0,
            Way::Sill => 1,
            Way::Saddle => 2,
        };
        [
            x.parent as u64,
            c0 as u64,
            c1 as u64,
            x.top.to_bits(),
            x.floor.to_bits(),
            way,
            x.entry as u64,
            x.saddle[0] as u64,
            x.saddle[1] as u64,
        ]
    }));
    let cells = hash(hol.cell_hollow.iter().chain(&hol.roots).map(|&x| x as u64));
    let pools = hash(fl.pools.iter().flat_map(|p| {
        let mut words = vec![
            p.hollow as u64,
            p.full as u64,
            p.level.to_bits(),
            p.into as u64,
        ];
        words.extend(p.cells.iter().map(|&c| c as u64));
        words.extend(bits(&[p.area, p.volume, p.inflow, p.loss, p.outflow]));
        words
    }));
    let state = hash(
        bits(&fl.wet)
            .into_iter()
            .chain(fl.pool_at.iter().map(|&x| x as u64))
            .chain(bits(&fl.flow)),
    );
    let found = (
        hol.hollows.len(),
        fl.pools.len(),
        nodes,
        cells,
        pools,
        state,
    );
    eprintln!("{found:x?}");
    assert_eq!(
        found,
        (
            356,
            165,
            0xec1a_a821_62a9_cd1d,
            0x8c7f_f282_7087_4f61,
            0xd251_0300_d983_b991,
            0xd68c_952f_ab2a_5217
        )
    );
}

// ---------------------------------------------------------------------------
// Panics.

fn small() -> (SphereMesh, Vec<f64>, Routing, Hollows) {
    let mesh = SphereMesh::geodesic(4);
    let h = heights(&mesh, Heights::Noise, 9);
    let outlet = outlets(&mesh, Outlets::Patches);
    let r = Routing::new(&mesh, &h, &outlet);
    let hol = Hollows::new(&mesh, &r, &h);
    (mesh, h, r, hol)
}

/// A land cell of the small world.
fn land_cell(r: &Routing) -> usize {
    (0..r.outlet.len()).find(|&c| !r.outlet[c]).unwrap()
}

#[test]
#[should_panic(expected = "one height per cell")]
fn too_few_heights_for_the_hollows_panic() {
    let (mesh, h, r, _) = small();
    Hollows::new(&mesh, &r, &h[1..]);
}

#[test]
#[should_panic(expected = "not the ones routed")]
fn other_heights_for_the_hollows_panic() {
    let (mesh, h, r, _) = small();
    let raised: Vec<f64> = h.iter().map(|x| x + 1.0).collect();
    Hollows::new(&mesh, &r, &raised);
}

#[test]
#[should_panic(expected = "one supply per cell")]
fn too_few_supplies_panic() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    hol.fill(&r, &h, &vec![1.0; n], &vec![1.0; n - 1], &vec![1.0; n]);
}

#[test]
#[should_panic(expected = "one loss per cell")]
fn too_many_losses_panic() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    hol.fill(&r, &h, &vec![1.0; n], &vec![1.0; n], &vec![1.0; n + 1]);
}

#[test]
#[should_panic(expected = "one area per cell")]
fn too_few_areas_panic() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    hol.fill(&r, &h, &vec![1.0; n - 1], &vec![1.0; n], &vec![1.0; n]);
}

#[test]
#[should_panic(expected = "a supply that is negative")]
fn a_negative_supply_panics() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    let mut supply = vec![1.0; n];
    supply[land_cell(&r)] = -1.0;
    hol.fill(&r, &h, &vec![1.0; n], &supply, &vec![1.0; n]);
}

#[test]
#[should_panic(expected = "a loss that is negative or not finite")]
fn a_loss_that_is_not_finite_panics() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    let mut loss = vec![1.0; n];
    loss[land_cell(&r)] = f64::NAN;
    hol.fill(&r, &h, &vec![1.0; n], &vec![1.0; n], &loss);
}

#[test]
#[should_panic(expected = "an area that is not positive")]
fn a_zero_area_panics() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    let mut areas = vec![1.0; n];
    areas[land_cell(&r)] = 0.0;
    hol.fill(&r, &h, &areas, &vec![1.0; n], &vec![1.0; n]);
}

#[test]
fn values_at_outlets_are_never_read() {
    let (mesh, h, r, hol) = small();
    let n = mesh.n_cells();
    let (supply, loss) = supply_and_loss(n, 77, 0.5);
    let areas = mesh.cell_areas();
    let poison = |v: &[f64]| -> Vec<f64> {
        (0..n)
            .map(|c| if r.outlet[c] { f64::NAN } else { v[c] })
            .collect()
    };
    let a = hol.fill(&r, &h, &areas, &supply, &loss);
    let b = hol.fill(
        &r,
        &poison(&h),
        &poison(&areas),
        &poison(&supply),
        &poison(&loss),
    );
    assert_eq!(a, b);
}

#[test]
fn every_root_is_made_by_its_pits_exit_never_by_a_saddle() {
    let (mut worlds, mut roots, mut degenerate, mut waited) = (0, 0, 0, 0);
    for seed in [11u64, 12, 13] {
        for f in [4, 8, 12, 16, 24, 32] {
            let mesh = SphereMesh::geodesic(f);
            for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
                for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                    let h = heights(&mesh, k, 1000 * seed + u64::from(f));
                    let r = Routing::new(&mesh, &h, &outlets(&mesh, o));
                    let (hol, counts) = Hollows::build(&mesh, &r, &h);
                    let what = format!("seed {seed}, f {f}, {o:?}, {k:?}");
                    assert_eq!(counts.by_saddle, 0, "{what}");
                    assert_eq!(counts.forced, 0, "{what}");
                    waited += counts.waited;
                    for &x in &hol.roots {
                        let hx = &hol.hollows[x as usize];
                        assert_eq!(hx.way, Way::Sill, "{what}: root {x}");
                        assert!(!hx.is_degenerate(), "{what}: root {x}");
                    }
                    worlds += 1;
                    roots += hol.roots.len();
                    degenerate += hol.hollows.iter().filter(|x| x.is_degenerate()).count();
                }
            }
        }
    }
    eprintln!(
        "{worlds} worlds, {roots} roots ({waited} made after waiting for another), \
         {degenerate} degenerate joins below roots"
    );
    assert!(degenerate > 0);
}
