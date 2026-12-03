// Cell loops index several per-cell arrays at once.
#![allow(clippy::needless_range_loop)]

use std::collections::VecDeque;
use std::f64::consts::PI;
use std::time::Instant;

use fms_grid::spherical::arc_length;
use fms_grid::{CellId, SphereMesh};

use super::{End, LakeKind, Lakes, bucket, lake_river_mouths};
use crate::{Discharge, Drainage, MONTHS, NONE, river_mouths};

// ---------------------------------------------------------------------------
// Helpers.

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

/// FNV-1a over 64-bit words.
fn hash(words: impl IntoIterator<Item = u64>) -> u64 {
    words.into_iter().fold(0xcbf2_9ce4_8422_2325u64, |h, w| {
        (h ^ w).wrapping_mul(0x0100_0000_01b3)
    })
}

fn of_centres(mesh: &SphereMesh, g: impl Fn(f64, f64, f64) -> f64) -> Vec<f64> {
    mesh.cell_centers()
        .iter()
        .map(|p| g(p.x, p.y, p.z))
        .collect()
}

/// A smooth field of a few thousand metres.
fn smooth(x: f64, y: f64, z: f64) -> f64 {
    1500.0 * fms_math::sin(2.0 * x + 1.0 - y) * fms_math::cos(3.0 * z)
        + 700.0 * fms_math::sin(5.0 * y + 2.0 * z)
}

#[derive(Clone, Copy, Debug)]
enum Heights {
    SmoothAndNoise,
    Noise,
    /// Smooth and noise on 256 levels 10 m apart: plateaus and ties.
    Quantised,
}

fn heights(mesh: &SphereMesh, kind: Heights, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix(seed);
    let base = of_centres(mesh, smooth);
    let noisy: Vec<f64> = base.iter().map(|b| b + 300.0 * rng.unit()).collect();
    match kind {
        Heights::SmoothAndNoise => noisy,
        Heights::Noise => base.iter().map(|_| 3000.0 * rng.unit()).collect(),
        Heights::Quantised => {
            let lo = noisy.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = noisy.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            noisy
                .iter()
                .map(|&v| 10.0 * ((v - lo) / (hi - lo) * 256.0).floor().min(255.0))
                .collect()
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum Outlets {
    Patches,
    OneCell,
    None,
}

fn outlets(mesh: &SphereMesh, kind: Outlets) -> Vec<bool> {
    let n = mesh.n_cells();
    match kind {
        Outlets::Patches => of_centres(mesh, |x, y, z| {
            fms_math::sin(2.0 * x + 1.3) * fms_math::cos(3.0 * y) + 0.5 * fms_math::sin(5.0 * z)
        })
        .iter()
        .map(|&v| v < -0.4)
        .collect(),
        Outlets::OneCell => (0..n).map(|c| c == 7).collect(),
        Outlets::None => vec![false; n],
    }
}

fn cell_nearest(mesh: &SphereMesh, x: f64, y: f64, z: f64) -> CellId {
    let p = mesh.cell_centers();
    let d = |i: usize| (p[i].x - x).powi(2) + (p[i].y - y).powi(2) + (p[i].z - z).powi(2);
    (0..p.len()).min_by(|&a, &b| d(a).total_cmp(&d(b))).unwrap() as CellId
}

/// Graph distance from one cell.
fn rings(mesh: &SphereMesh, from: CellId) -> Vec<u32> {
    let mut d = vec![u32::MAX; mesh.n_cells()];
    d[from as usize] = 0;
    let mut queue = VecDeque::from([from]);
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

/// The antipodal map p → −p as a permutation of the cells.
fn antipodes(mesh: &SphereMesh) -> Vec<CellId> {
    let p = mesh.cell_centers();
    let n = p.len();
    let mut image = vec![NONE; n];
    for i in 0..n {
        let found: Vec<usize> = (0..n).filter(|&j| (p[j] + p[i]).length() < 1e-9).collect();
        assert_eq!(found.len(), 1, "cell {i} has no single antipode");
        image[i] = found[0] as CellId;
    }
    image
}

/// A [`Discharge`] of a runoff per terrain cell, built as
/// [`Discharge::new`] builds one from its spread runoff.
fn discharge_of(d: &Drainage, runoff: Vec<Vec<f64>>) -> Discharge {
    let n = d.routing.outlet.len();
    let flow = runoff.iter().map(|r| d.accumulate(r)).collect();
    let annual_runoff: Vec<f64> = (0..n)
        .map(|c| runoff.iter().map(|month| month[c]).sum::<f64>() / MONTHS as f64)
        .collect();
    let annual_flow = d.accumulate(&annual_runoff);
    Discharge {
        runoff,
        flow,
        annual_runoff,
        annual_flow,
        stranded: [0.0; MONTHS],
    }
}

/// Pseudo-random months of runoff (some land cells dry all year, a fifth
/// of the rest dry each month) and of open water's balance, of both signs, scaled.
fn climate(outlet: &[bool], seed: u64, open_scale: f64) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    climate_with(outlet, seed, open_scale, 0.15)
}

/// [`climate`] with a share `desert` of the land dry all year.
fn climate_with(
    outlet: &[bool],
    seed: u64,
    open_scale: f64,
    desert: f64,
) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n = outlet.len();
    let mut rng = SplitMix(seed);
    let mut runoff = vec![vec![0.0; n]; MONTHS];
    let mut open = vec![vec![0.0; n]; MONTHS];
    let desert: Vec<bool> = (0..n).map(|_| rng.unit() < desert).collect();
    for m in 0..MONTHS {
        for c in 0..n {
            let (r, o) = (rng.unit(), rng.unit());
            let s = rng.unit();
            if outlet[c] {
                continue;
            }
            runoff[m][c] = if r < 0.2 || desert[c] { 0.0 } else { s };
            open[m][c] = open_scale * (o - 0.3);
        }
    }
    (runoff, open)
}

/// A routed world and its lakes.
struct World {
    mesh: SphereMesh,
    h: Vec<f64>,
    areas: Vec<f64>,
    d: Drainage,
}

impl World {
    fn new(mesh: SphereMesh, h: Vec<f64>, outlet: &[bool], areas: Vec<f64>) -> Self {
        let d = Drainage::new(&mesh, &h, outlet, &areas);
        World { mesh, h, areas, d }
    }

    fn outlet(&self) -> &[bool] {
        &self.d.routing.outlet
    }

    fn lakes(&self, q: &Discharge, open: &[Vec<f64>]) -> Lakes {
        Lakes::new(&self.mesh, &self.d, &self.h, &self.areas, q, open)
    }

    /// The lakes, checked.
    fn checked(&self, runoff: Vec<Vec<f64>>, open: &[Vec<f64>]) -> (Discharge, Lakes, Seen) {
        let q = discharge_of(&self.d, runoff);
        let l = self.lakes(&q, open);
        let seen = check_lakes(self, &q, open, &l);
        (q, l, seen)
    }
}

/// The cases a check met.
#[derive(Debug, Default)]
struct Seen {
    open: usize,
    closed: usize,
    dry: usize,
    joins: usize,
    into_sea: usize,
    into_lake: usize,
    lossless_wet: usize,
    negative_monthly_loss: usize,
    in_deficit: usize,
}

impl Seen {
    fn add(&mut self, o: &Seen) {
        self.open += o.open;
        self.closed += o.closed;
        self.dry += o.dry;
        self.joins += o.joins;
        self.into_sea += o.into_sea;
        self.into_lake += o.into_lake;
        self.lossless_wet += o.lossless_wet;
        self.negative_monthly_loss += o.negative_monthly_loss;
        self.in_deficit += o.in_deficit;
    }
}

/// Every invariant of a result: conservation for the year, the months and
/// each basin; the ends; the basins; the river mouths.
fn check_lakes(w: &World, q: &Discharge, open: &[Vec<f64>], l: &Lakes) -> Seen {
    let r = &w.d.routing;
    let outlet = &r.outlet;
    let n = outlet.len();
    let pools = &l.fill.pools;
    let supply = &q.annual_runoff;
    let total: f64 = (0..n).filter(|&c| !outlet[c]).map(|c| supply[c]).sum();
    let floor = 1e-9 * total;
    let close = |a: f64, b: f64| (a - b).abs() <= (1e-9 * a.abs().max(b.abs())).max(floor);
    let mut seen = Seen::default();

    // The year: the land's supply is the lakes' losses and what reaches the
    // sea.
    let lost: f64 = pools.iter().map(|p| p.loss).sum();
    let at_sea: f64 = (0..n)
        .filter(|&c| outlet[c])
        .map(|c| l.annual_flow[c])
        .sum();
    assert!(
        close(total, lost + at_sea),
        "supply {total}, lost {lost}, at sea {at_sea}"
    );

    // The months: their mean flow is the year's at every cell.
    for c in 0..n {
        let mean = (0..MONTHS).map(|m| l.flow[m][c]).sum::<f64>() / MONTHS as f64;
        assert!(
            close(mean, l.annual_flow[c]),
            "cell {c}: the months' mean {mean}, the year {}",
            l.annual_flow[c]
        );
    }

    // The loss per cell.
    for c in 0..n {
        if outlet[c] {
            assert_eq!(l.loss[c], 0.0);
            continue;
        }
        let year: f64 = open.iter().map(|m| m[c]).sum::<f64>() / MONTHS as f64;
        let raw = supply[c] + year;
        assert_eq!(l.loss[c], if raw > 0.0 { raw } else { 0.0 }, "{c}");
        if raw < 0.0 && l.fill.wet[c] > 0.0 {
            seen.lossless_wet += 1;
        }
    }

    // Each lake's months.
    let roots = r.roots();
    assert_eq!(l.months.len(), pools.len());
    assert_eq!(l.lowest.len(), pools.len());
    for (p, (pool, mo)) in pools.iter().zip(&l.months).enumerate() {
        let mean = |v: &[f64; MONTHS]| v.iter().sum::<f64>() / MONTHS as f64;
        assert!(close(mean(&mo.inflow), pool.inflow), "lake {p}: inflow");
        assert!(close(mean(&mo.loss), pool.loss), "lake {p}: loss");
        assert!(pool.cells.contains(&l.lowest[p]));
        seen.negative_monthly_loss += mo.loss.iter().filter(|&&x| x < 0.0).count();
        if r.pits.len() <= pool.hollow as usize {
            seen.joins += 1;
        }
        match l.kind(p) {
            LakeKind::Closed => {
                seen.closed += 1;
                assert_eq!(mo.outflow, [0.0; MONTHS]);
                assert_eq!(mo.deficit, [0.0; MONTHS]);
            }
            LakeKind::Open => {
                seen.open += 1;
                let sum: f64 = mo.outflow.iter().sum();
                assert!(
                    close(sum, MONTHS as f64 * pool.outflow),
                    "lake {p}: twelve outflows {sum}, the year's {}",
                    pool.outflow
                );
                assert!(mo.outflow.iter().all(|&x| x >= 0.0));
                assert!(mo.deficit.iter().all(|&x| x >= 0.0));
                seen.in_deficit += usize::from(mo.deficit.iter().any(|&x| x > 0.0));
                if outlet[pool.into as usize] {
                    seen.into_sea += 1;
                } else {
                    let root = roots[pool.into as usize] as usize;
                    if !outlet[root] && l.pit_pool[r.pit_at[root] as usize] != NONE {
                        seen.into_lake += 1;
                    }
                }
            }
        }
    }

    // The pits: each covered pit's cell is wet in its lake; the dry pans are
    // the rest.
    let mut dry = Vec::new();
    for (i, pit) in r.pits.iter().enumerate() {
        let p = l.pit_pool[i];
        if p == NONE {
            dry.push(i as u32);
            assert_eq!(l.fill.wet[pit.cell as usize], 0.0);
        } else {
            assert_eq!(l.fill.pool_at[pit.cell as usize], p, "pit {i}");
        }
    }
    assert_eq!(l.dry, dry);
    seen.dry += dry.len();

    // The ends, and each basin's balance: its cells' supply less what the
    // open lakes in it lose is its closed lake's loss, 0 at a pan, and its
    // mouth's flow at the sea.
    let mut by_end: Vec<(End, usize)> = Vec::new();
    for c in 0..n {
        assert_eq!(l.end[c].is_none(), outlet[c], "cell {c}");
        if let Some(e) = l.end[c] {
            by_end.push((e, c));
            if let End::Sea(m) = e {
                assert!(!outlet[m as usize]);
                assert!(w.mesh.cell_neighbors(m).iter().any(|&k| outlet[k as usize]));
                if outlet[roots[c] as usize] {
                    assert_eq!(m, w.d.mouth[c], "cell {c}: down the receivers");
                }
            }
        }
    }
    by_end.sort();
    let open_losses: Vec<(End, f64)> = pools
        .iter()
        .filter(|p| p.full)
        .map(|p| (l.end[p.cells[0] as usize].unwrap(), p.loss))
        .collect();
    let mut k = 0;
    let mut sorted = l.basins.clone();
    sorted.sort_by_key(|b| b.end);
    for b in &sorted {
        let mut area = 0.0;
        let mut balance = 0.0;
        let mut cells = 0;
        while k < by_end.len() && by_end[k].0 == b.end {
            let c = by_end[k].1;
            area += w.areas[c];
            balance += supply[c];
            cells += 1;
            k += 1;
        }
        assert_eq!(cells, b.cells, "{:?}", b.end);
        assert_eq!(area, b.area, "{:?}", b.end);
        for &(e, loss) in &open_losses {
            if e == b.end {
                balance -= loss;
            }
        }
        let want = match b.end {
            End::Lake(p) => {
                assert!(!pools[p as usize].full);
                pools[p as usize].loss
            }
            End::Pan(i) => {
                assert!(l.dry.contains(&i));
                0.0
            }
            End::Sea(m) => l.annual_flow[m as usize],
        };
        assert!(
            close(balance, want),
            "{:?}: {balance} against {want}",
            b.end
        );
    }
    assert_eq!(k, by_end.len(), "a land cell's end has no basin");
    for w2 in l.basins.windows(2) {
        assert!(
            w2[0].area > w2[1].area || (w2[0].area == w2[1].area && w2[0].end < w2[1].end),
            "{:?} before {:?}",
            w2[0],
            w2[1]
        );
    }

    // The river mouths at the least positive flow carry all that reaches the
    // sea.
    let mouths = lake_river_mouths(l, f64::MIN_POSITIVE);
    let carried: f64 = mouths.iter().map(|m| m.flow).sum();
    assert!(close(carried, at_sea), "{carried} against {at_sea}");
    for m in &mouths {
        let b = l
            .basins
            .iter()
            .find(|b| b.end == End::Sea(m.mouth))
            .unwrap();
        assert_eq!(m.basin_area, b.area);
        assert_eq!(m.flow, l.annual_flow[m.mouth as usize]);
        for k in 0..MONTHS {
            assert_eq!(m.monthly[k], l.flow[k][m.mouth as usize]);
        }
    }
    seen
}

/// One bowl: a pit, its ring at 4100 m, a rim at 5000 m with a notch at
/// 4500 m, and the land falling beyond to a sea round the antipode. Unit
/// areas. The pit and its ring, by rank.
fn one_bowl() -> (World, CellId, Vec<CellId>) {
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let p = mesh.cell_centers().to_vec();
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
    let w = World::new(mesh, h, &outlet, vec![1.0; n]);
    let r = &w.d.routing;
    assert_eq!(r.pits.len(), 1);
    let mut ring1: Vec<CellId> = w.mesh.cell_neighbors(pit).to_vec();
    ring1.sort_unstable_by_key(|&c| r.rank[c as usize]);
    (w, pit, ring1)
}

/// Twelve equal months.
fn year_of(v: Vec<f64>) -> Vec<Vec<f64>> {
    vec![v; MONTHS]
}

// ---------------------------------------------------------------------------
// 1. One bowl, by hand.

#[test]
fn one_bowl_holds_a_closed_lake_of_its_inflow_over_its_loss_rate_or_spills() {
    let (w, pit, ring1) = one_bowl();
    let n = w.mesh.n_cells();
    let r = &w.d.routing;
    let k = ring1.len();
    // Runoff `s` at the pit alone; every land cell loses 2 under water
    // (its open-water balance is 2 less its runoff).
    let at_pit = |s: f64| {
        let mut runoff = vec![0.0; n];
        runoff[pit as usize] = s;
        let open: Vec<f64> = (0..n)
            .map(|c| if r.outlet[c] { 0.0 } else { 2.0 - runoff[c] })
            .collect();
        w.checked(year_of(runoff), &year_of(open))
    };

    // A closed lake of 7 / 2 cells: the pit and two of its ring whole, half
    // of a third.
    let (_, l, _) = at_pit(7.0);
    assert_eq!(l.fill.pools.len(), 1);
    assert_eq!(l.kind(0), LakeKind::Closed);
    let lake = &l.fill.pools[0];
    assert_eq!(lake.cells, [pit, ring1[0], ring1[1], ring1[2]]);
    let wet: Vec<f64> = lake.cells.iter().map(|&c| l.fill.wet[c as usize]).collect();
    assert_eq!(wet, [1.0, 1.0, 1.0, 0.5]);
    assert_eq!(lake.area, 7.0 / 2.0);
    assert_eq!((lake.inflow, lake.loss, lake.outflow), (7.0, 7.0, 0.0));
    assert_eq!(l.lowest[0], pit);
    assert_eq!(l.months[0].inflow, [7.0; MONTHS]);
    assert_eq!(l.months[0].loss, [7.0; MONTHS]);
    // Its basin, closed: every cell draining to the pit.
    let roots = r.roots();
    let draining: Vec<usize> = (0..n).filter(|&c| roots[c] == pit).collect();
    for &c in &draining {
        assert_eq!(l.end[c], Some(End::Lake(0)), "{c}");
    }
    let basin = l.basins.iter().find(|b| b.end == End::Lake(0)).unwrap();
    assert_eq!(basin.area, draining.len() as f64);
    assert_eq!(basin.cells as usize, draining.len());
    // Nothing reaches the sea.
    for m in 0..MONTHS {
        assert!((0..n).filter(|&c| r.outlet[c]).all(|c| l.flow[m][c] == 0.0));
    }
    assert!(lake_river_mouths(&l, f64::MIN_POSITIVE).is_empty());

    // Three times the runoff: open, losing its capacity and passing on the
    // rest, all the way to its mouth.
    let cap = 2.0 * (1 + k) as f64;
    let (_, l, _) = at_pit(21.0);
    assert_eq!(l.kind(0), LakeKind::Open);
    let lake = &l.fill.pools[0];
    assert_eq!(lake.cells.len(), 1 + k);
    assert_eq!(lake.area, (1 + k) as f64);
    assert_eq!((lake.inflow, lake.loss), (21.0, cap));
    assert_eq!(lake.outflow, 21.0 - cap);
    assert_eq!(lake.into, r.pits[0].target);
    assert_eq!(l.months[0].outflow, [21.0 - cap; MONTHS]);
    assert_eq!(l.months[0].deficit, [0.0; MONTHS]);
    let mouths = lake_river_mouths(&l, f64::MIN_POSITIVE);
    assert_eq!(mouths.len(), 1);
    let mouth = mouths[0].mouth;
    assert_eq!(mouths[0].flow, 21.0 - cap);
    assert_eq!(mouths[0].monthly, [21.0 - cap; MONTHS]);
    assert_eq!(mouth, w.d.mouth[r.pits[0].target as usize]);
    assert_eq!(l.end[pit as usize], Some(End::Sea(mouth)));
    assert!(l.basins.iter().all(|b| matches!(b.end, End::Sea(_))));
}

// ---------------------------------------------------------------------------
// 2. The bucket, by hand.

/// The bowl's lake with runoff `inflow` at the pit each month and a loss
/// `loss` there: the lake's months.
fn bowl_months(inflow: [f64; MONTHS], loss: [f64; MONTHS]) -> (Lakes, Vec<f64>) {
    let (w, pit, _) = one_bowl();
    let n = w.mesh.n_cells();
    let mut runoff = vec![vec![0.0; n]; MONTHS];
    let mut open = vec![vec![0.0; n]; MONTHS];
    for m in 0..MONTHS {
        runoff[m][pit as usize] = inflow[m];
        open[m][pit as usize] = loss[m] - inflow[m];
    }
    let (_, l, _) = w.checked(runoff, &open);
    assert_eq!(l.fill.pools.len(), 1);
    assert_eq!(l.kind(0), LakeKind::Open);
    assert_eq!(l.months[0].inflow, inflow);
    assert_eq!(l.months[0].loss, loss);
    let pit = w.d.routing.pits[0].cell as usize;
    let Some(End::Sea(mouth)) = l.end[pit] else {
        panic!("{:?}", l.end[pit])
    };
    let at_mouth: Vec<f64> = (0..MONTHS).map(|m| l.flow[m][mouth as usize]).collect();
    (l, at_mouth)
}

#[test]
fn an_open_lake_spills_what_it_need_not_refill_month_by_month() {
    // Net inflows −4, −4, 0, 7, 10, 11, 6, 2, 6, 6, 2, −4: a dry season
    // across the year's turn, and a month whose loss is negative.
    let inflow = [0.0, 0.0, 2.0, 6.0, 10.0, 12.0, 8.0, 4.0, 8.0, 8.0, 4.0, 0.0];
    let loss = [4.0, 4.0, 2.0, -1.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0, 4.0];
    let (l, at_mouth) = bowl_months(inflow, loss);
    // The first year from no deficit ends 4 below the sill; the second
    // refills 4 + 4 + 4 + 0 and 7 of the 10 before it spills again.
    let outflow = [0.0, 0.0, 0.0, 0.0, 5.0, 11.0, 6.0, 2.0, 6.0, 6.0, 2.0, 0.0];
    let deficit = [4.0, 8.0, 12.0, 12.0, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    assert_eq!(l.months[0].outflow, outflow);
    assert_eq!(l.months[0].deficit, deficit);
    assert_eq!(at_mouth, outflow);
    assert_eq!(outflow.iter().sum::<f64>(), 38.0);

    // A year whose net is exactly 0: full on the year, it never spills.
    let inflow = [8.0, 8.0, 0.0, 0.0, 2.0, 2.0, 2.0, 0.0, 0.0, 0.0, 2.0, 0.0];
    let loss = [4.0, 4.0, 4.0, 4.0, 2.0, 2.0, 2.0, 0.0, 0.0, 0.0, 2.0, 0.0];
    let (l, at_mouth) = bowl_months(inflow, loss);
    let lake = &l.fill.pools[0];
    assert!(lake.full);
    assert_eq!((lake.inflow, lake.loss, lake.outflow), (2.0, 2.0, 0.0));
    assert_eq!(l.months[0].outflow, [0.0; MONTHS]);
    assert_eq!(
        l.months[0].deficit,
        [8.0, 4.0, 0.0, 4.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0]
    );
    assert_eq!(at_mouth, [0.0; MONTHS]);
}

// ---------------------------------------------------------------------------
// 3. A chain.

/// A crater at 700 m with a rim at 900 m and a notch at 800 m, standing in
/// a bowl whose floor is below 350 m and whose rim has a notch at 500 m.
/// Unit areas. The crater's cell and the bowl's pit.
fn perched() -> (World, CellId, CellId) {
    let mesh = SphereMesh::geodesic(16);
    let n = mesh.n_cells();
    let p = mesh.cell_centers().to_vec();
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
    let w = World::new(mesh, h, &outlet, vec![1.0; n]);
    assert_eq!(w.d.routing.pits.len(), 2);
    (w, inner, outer)
}

/// The bucket, written out again.
fn lindley(net: &[f64; MONTHS]) -> [f64; MONTHS] {
    let mut d = 0.0f64;
    let mut out = [0.0; MONTHS];
    for _ in 0..2 {
        for m in 0..MONTHS {
            out[m] = (net[m] - d).max(0.0);
            d = (d - net[m]).max(0.0);
        }
    }
    out
}

#[test]
fn a_perched_lake_feeds_another_trees_lake_month_by_month() {
    let (w, inner, outer) = perched();
    let n = w.mesh.n_cells();
    let r = &w.d.routing;
    let (li, lo) = (r.pit_at[inner as usize], r.pit_at[outer as usize]);
    // The crater's months as the bucket's of the bowl; every other land cell
    // loses `rate` under water and yields nothing.
    let inflow = [0.0, 0.0, 2.0, 6.0, 10.0, 12.0, 8.0, 4.0, 8.0, 8.0, 4.0, 0.0];
    let loss = [4.0, 4.0, 2.0, -1.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0, 4.0];
    let inner_out = [0.0, 0.0, 0.0, 0.0, 5.0, 11.0, 6.0, 2.0, 6.0, 6.0, 2.0, 0.0];
    let run = |rate: f64| {
        let mut runoff = vec![vec![0.0; n]; MONTHS];
        let mut open = vec![vec![0.0; n]; MONTHS];
        for m in 0..MONTHS {
            runoff[m][inner as usize] = inflow[m];
            for c in 0..n {
                open[m][c] = if r.outlet[c] {
                    0.0
                } else if c as CellId == inner {
                    loss[m] - inflow[m]
                } else {
                    rate
                };
            }
        }
        w.checked(runoff, &open).1
    };
    let pool_of =
        |l: &Lakes, leaf: u32| l.fill.pools.iter().position(|p| p.hollow == leaf).unwrap();
    let own = w_cells(&w, lo);

    // The bowl closed: it takes the crater's months as they come and loses
    // the year's.
    let l = run(1.0);
    let (pi, po) = (pool_of(&l, li), pool_of(&l, lo));
    assert_eq!(l.kind(pi), LakeKind::Open);
    assert_eq!(l.kind(po), LakeKind::Closed);
    assert_eq!(l.months[pi].outflow, inner_out);
    assert_eq!(l.months[po].inflow, inner_out);
    assert_eq!(l.fill.pools[pi].into, r.pits[li as usize].target);
    let year = l.fill.pools[pi].outflow;
    let lake = &l.fill.pools[po];
    assert!((lake.area - year).abs() <= 1e-12, "{} {year}", lake.area);
    for m in 0..MONTHS {
        assert_eq!(l.months[po].loss[m], lake.loss);
    }
    assert_eq!(l.end[inner as usize], Some(End::Lake(po as u32)));
    assert_eq!(l.end[outer as usize], Some(End::Lake(po as u32)));
    let basin = l
        .basins
        .iter()
        .find(|b| b.end == End::Lake(po as u32))
        .unwrap();
    let ending = (0..n)
        .filter(|&c| l.end[c] == Some(End::Lake(po as u32)))
        .count();
    assert_eq!(basin.area, ending as f64);
    assert!(ending > own.len());
    assert!(lake_river_mouths(&l, f64::MIN_POSITIVE).is_empty());

    // The bowl open: it spills the crater's months less its own loss, as a
    // bucket of its own, all the way to its mouth.
    let rate = 1.0 / 64.0;
    let l = run(rate);
    let (pi, po) = (pool_of(&l, li), pool_of(&l, lo));
    assert_eq!(l.kind(po), LakeKind::Open);
    assert_eq!(l.months[po].inflow, inner_out);
    let cap = own.len() as f64 * rate;
    assert_eq!(l.months[po].loss, [cap; MONTHS]);
    let net: [f64; MONTHS] = std::array::from_fn(|m| inner_out[m] - cap);
    let want = lindley(&net);
    assert_eq!(l.months[po].outflow, want);
    assert!(want.iter().any(|&x| x > 0.0) && want.contains(&0.0));
    let mouths = lake_river_mouths(&l, f64::MIN_POSITIVE);
    assert_eq!(mouths.len(), 1);
    assert_eq!(mouths[0].monthly, want);
    let mouth = End::Sea(mouths[0].mouth);
    assert_eq!(l.end[inner as usize], Some(mouth));
    assert_eq!(l.end[outer as usize], Some(mouth));
    assert_eq!(l.months[pi].outflow, inner_out);
}

/// Every cell of a hollow's subtree.
fn w_cells(w: &World, hollow: u32) -> Vec<CellId> {
    let hol = fms_routing::Hollows::new(&w.mesh, &w.d.routing, &w.h);
    hol.post_order(hollow)
        .into_iter()
        .flat_map(|k| hol.hollows[k as usize].cells.clone())
        .collect()
}

// ---------------------------------------------------------------------------
// 4. Conservation on pseudo-random worlds.

#[test]
fn water_is_conserved_on_pseudo_random_worlds() {
    let mut all = Seen::default();
    let mut seed = 1001;
    for f in [6, 10, 16] {
        let mesh = SphereMesh::geodesic(f);
        let areas = mesh.cell_areas();
        for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                let w = World::new(mesh.clone(), h, &outlets(&mesh, o), areas.clone());
                for scale in [0.0, 0.3, 1.0, 4.0] {
                    seed += 1;
                    let (runoff, open) = climate(w.outlet(), seed, scale);
                    let (_, _, seen) = w.checked(runoff, &open);
                    all.add(&seen);
                }
            }
        }
    }
    eprintln!("{all:?}");
    assert!(all.open > 0 && all.closed > 0 && all.dry > 0 && all.joins > 0);
    assert!(all.into_sea > 0 && all.into_lake > 0);
    assert!(all.lossless_wet > 0 && all.negative_monthly_loss > 0 && all.in_deficit > 0);
}

// ---------------------------------------------------------------------------
// 6. With no pits.

#[test]
fn with_no_pits_the_flows_mouths_and_basins_are_step_fives_bit_for_bit() {
    let mesh = SphereMesh::geodesic(16);
    let areas = mesh.cell_areas();
    // A tilted plane on the sphere: its only local minimum is its global
    // one, at sea (or the lone outlet), so no land cell is a pit.
    let h = of_centres(&mesh, |x, y, z| 2000.0 * z + 10.0 * x + 3.0 * y);
    let below: Vec<bool> = mesh.cell_centers().iter().map(|p| p.z < -0.3).collect();
    let mut seed = 3001;
    for outlet in [below, vec![false; mesh.n_cells()]] {
        let w = World::new(mesh.clone(), h.clone(), &outlet, areas.clone());
        assert!(w.d.routing.pits.is_empty());
        for scale in [0.0, 1.0, 4.0] {
            seed += 1;
            let (runoff, open) = climate(w.outlet(), seed, scale);
            let (q, l, _) = w.checked(runoff, &open);
            let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&l.annual_flow), bits(&q.annual_flow));
            for m in 0..MONTHS {
                assert_eq!(bits(&l.flow[m]), bits(&q.flow[m]), "month {m}");
            }
            for c in 0..w.outlet().len() {
                let want = (!w.outlet()[c]).then_some(End::Sea(w.d.mouth[c]));
                assert_eq!(l.end[c], want, "{c}");
            }
            assert_eq!(l.basins.len(), w.d.basins.len());
            for (a, b) in l.basins.iter().zip(&w.d.basins) {
                assert_eq!(
                    (a.end, a.area.to_bits(), a.cells),
                    (End::Sea(b.mouth), b.area.to_bits(), b.cells)
                );
            }
            for threshold in [f64::MIN_POSITIVE, 0.5, 5.0] {
                assert_eq!(
                    lake_river_mouths(&l, threshold),
                    river_mouths(&w.d, &q, threshold)
                );
            }
        }
    }
}

// ---------------------------------------------------------------------------
// 7. A result for every input.

#[test]
fn with_no_runoff_every_pit_is_a_dry_pan_and_nothing_flows() {
    let mesh = SphereMesh::geodesic(10);
    let w = World::new(
        mesh.clone(),
        heights(&mesh, Heights::Noise, 4001),
        &outlets(&mesh, Outlets::Patches),
        mesh.cell_areas(),
    );
    let n = mesh.n_cells();
    let r = &w.d.routing;
    let (_, open) = climate(w.outlet(), 4002, 1.0);
    let (_, l, _) = w.checked(vec![vec![0.0; n]; MONTHS], &open);
    assert!(!r.pits.is_empty());
    assert!(l.fill.pools.is_empty());
    assert_eq!(l.dry, (0..r.pits.len() as u32).collect::<Vec<_>>());
    assert!(l.annual_flow.iter().all(|&x| x == 0.0));
    assert!(l.flow.iter().all(|f| f.iter().all(|&x| x == 0.0)));
    let roots = r.roots();
    for c in (0..n).filter(|&c| !r.outlet[c]) {
        let root = roots[c] as usize;
        let want = if r.outlet[root] {
            End::Sea(w.d.mouth[c])
        } else {
            End::Pan(r.pit_at[root])
        };
        assert_eq!(l.end[c], Some(want), "{c}");
    }
    let pans = l
        .basins
        .iter()
        .filter(|b| matches!(b.end, End::Pan(_)))
        .count();
    assert_eq!(pans, r.pits.len());
    assert!(lake_river_mouths(&l, f64::MIN_POSITIVE).is_empty());
}

#[test]
fn a_huge_loss_keeps_each_lake_closed_on_its_pit() {
    let mesh = SphereMesh::geodesic(10);
    let w = World::new(
        mesh.clone(),
        heights(&mesh, Heights::SmoothAndNoise, 4101),
        &outlets(&mesh, Outlets::Patches),
        mesh.cell_areas(),
    );
    let n = mesh.n_cells();
    let r = &w.d.routing;
    let (runoff, _) = climate(w.outlet(), 4102, 1.0);
    let open: Vec<Vec<f64>> = (0..MONTHS)
        .map(|_| {
            (0..n)
                .map(|c| if r.outlet[c] { 0.0 } else { 1e30 })
                .collect()
        })
        .collect();
    let (q, l, _) = w.checked(runoff, &open);
    let alone = r.accumulate_receivers(&q.annual_runoff, &[]);
    assert!(!l.fill.pools.is_empty());
    for (p, pool) in l.fill.pools.iter().enumerate() {
        assert_eq!(l.kind(p), LakeKind::Closed);
        let pit = &r.pits[r.pit_at[pool.cells[0] as usize] as usize];
        assert_eq!(pool.cells, [pit.cell]);
        assert_eq!(l.lowest[p], pit.cell);
        assert_eq!(pool.inflow, alone[pit.cell as usize]);
    }
    for c in (0..n).filter(|&c| r.outlet[c]) {
        assert_eq!(l.annual_flow[c], alone[c], "{c}");
    }
    // A pit with no water is a dry pan.
    let wet_pits = r
        .pits
        .iter()
        .filter(|p| alone[p.cell as usize] > 0.0)
        .count();
    assert_eq!(l.fill.pools.len(), wet_pits);
    assert_eq!(l.dry.len(), r.pits.len() - wet_pits);
}

#[test]
fn a_lossless_cell_in_a_lake_loses_nothing_in_any_month() {
    // The bowl with runoff 1 on its pit and ring and a loss of 2 a cell, but
    // for the ring's second cell, which rains more on its water than it runs
    // off: it loses nothing.
    let (w, pit, ring1) = one_bowl();
    let n = w.mesh.n_cells();
    let r = &w.d.routing;
    let mut runoff = vec![0.0; n];
    let mut open = vec![0.0; n];
    for c in 0..n {
        if r.outlet[c] {
            continue;
        }
        let bowl = c as CellId == pit || ring1.contains(&(c as CellId));
        runoff[c] = if bowl { 1.0 } else { 0.0 };
        open[c] = 2.0 - runoff[c];
    }
    let lossless = ring1[1] as usize;
    open[lossless] = -3.0;
    let k = ring1.len() as f64;
    let (_, l, _) = w.checked(year_of(runoff), &year_of(open));
    assert_eq!(l.loss[lossless], 0.0);
    let lake = &l.fill.pools[0];
    assert!(!lake.full);
    // 1 + k flows in: the pit, the first ring cell and the lossless one
    // whole, then 2 a cell until it is spent.
    assert_eq!(lake.inflow, 1.0 + k);
    let wet: Vec<f64> = lake.cells.iter().map(|&c| l.fill.wet[c as usize]).collect();
    let mut want = vec![1.0, 1.0, 1.0];
    let mut left = 1.0 + k - 4.0;
    while left > 0.0 {
        want.push((left / 2.0).min(1.0));
        left -= 2.0;
    }
    assert_eq!(wet, want);
    assert_eq!(l.fill.wet[lossless], 1.0);
    for m in 0..MONTHS {
        assert_eq!(l.months[0].loss[m], 1.0 + k);
    }
}

#[test]
fn a_world_with_no_sea_drains_to_its_lone_outlet() {
    let mesh = SphereMesh::geodesic(10);
    for (k, seed) in [(Heights::Noise, 4201), (Heights::Quantised, 4202)] {
        let w = World::new(
            mesh.clone(),
            heights(&mesh, k, seed),
            &outlets(&mesh, Outlets::None),
            mesh.cell_areas(),
        );
        let lone = w.d.routing.lone_outlet.expect("a lone outlet");
        let (runoff, open) = climate(w.outlet(), seed, 1.0);
        let (_, l, _) = w.checked(runoff, &open);
        assert_eq!(l.end[lone as usize], None);
        for b in &l.basins {
            if let End::Sea(m) = b.end {
                assert!(w.mesh.cell_neighbors(lone).contains(&m));
            }
        }
    }
}

#[test]
fn a_world_of_one_land_cell_sends_its_runoff_to_the_sea() {
    let mesh = SphereMesh::geodesic(1);
    let n = mesh.n_cells();
    let outlet: Vec<bool> = (0..n).map(|c| c != 0).collect();
    let w = World::new(mesh, vec![100.0; n], &outlet, vec![1.0; n]);
    let mut runoff = vec![vec![0.0; n]; MONTHS];
    let mut open = vec![vec![0.0; n]; MONTHS];
    for m in 0..MONTHS {
        runoff[m][0] = m as f64;
        open[m][0] = -1.0;
    }
    let (q, l, _) = w.checked(runoff, &open);
    assert!(l.fill.pools.is_empty() && l.dry.is_empty());
    assert_eq!(l.end[0], Some(End::Sea(0)));
    assert_eq!(l.basins.len(), 1);
    assert_eq!((l.basins[0].area, l.basins[0].cells), (1.0, 1));
    assert_eq!(l.annual_flow[0], q.annual_runoff[0]);
    for m in 0..MONTHS {
        assert_eq!(l.flow[m][0], m as f64);
    }
}

// ---------------------------------------------------------------------------
// 8. Monotone.

#[test]
fn more_runoff_never_shrinks_a_lake_or_a_mouth_and_more_open_never_grows_them() {
    let mut seed = 5001;
    for f in [8, 12] {
        let mesh = SphereMesh::geodesic(f);
        let areas = mesh.cell_areas();
        for o in [Outlets::Patches, Outlets::OneCell] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                seed += 1;
                let w = World::new(
                    mesh.clone(),
                    heights(&mesh, k, seed),
                    &outlets(&mesh, o),
                    areas.clone(),
                );
                let n = mesh.n_cells();
                let (runoff, open) = climate(w.outlet(), seed, 1.0);
                let (_, base, _) = w.checked(runoff.clone(), &open);
                let total: f64 = base
                    .annual_flow
                    .iter()
                    .enumerate()
                    .fold(0.0, |s, (c, &x)| if w.outlet()[c] { s + x } else { s })
                    + base.fill.pools.iter().map(|p| p.loss).sum::<f64>();
                let tol = 1e-9 * total;
                let mouths: Vec<CellId> = base
                    .basins
                    .iter()
                    .filter_map(|b| match b.end {
                        End::Sea(m) => Some(m),
                        _ => None,
                    })
                    .collect();
                let mut rng = SplitMix(seed);
                for factor in [1.5, 4.0] {
                    let more: Vec<Vec<f64>> = runoff
                        .iter()
                        .map(|m| m.iter().map(|&x| x * factor + 0.1 * rng.unit()).collect())
                        .collect();
                    let more: Vec<Vec<f64>> = more
                        .into_iter()
                        .map(|m| {
                            m.into_iter()
                                .enumerate()
                                .map(|(c, x)| if w.outlet()[c] { 0.0 } else { x })
                                .collect()
                        })
                        .collect();
                    let (_, up, _) = w.checked(more, &open);
                    let wetter: Vec<Vec<f64>> = open
                        .iter()
                        .map(|m| m.iter().map(|&x| x + factor * rng.unit()).collect())
                        .collect();
                    let (_, down, _) = w.checked(runoff.clone(), &wetter);
                    for c in 0..n {
                        if w.outlet()[c] {
                            continue;
                        }
                        assert!(
                            up.fill.wet[c] >= base.fill.wet[c] - 1e-12,
                            "{c}: {} {}",
                            up.fill.wet[c],
                            base.fill.wet[c]
                        );
                        assert!(
                            down.fill.wet[c] <= base.fill.wet[c] + 1e-12,
                            "{c}: {} {}",
                            down.fill.wet[c],
                            base.fill.wet[c]
                        );
                    }
                    for &m in &mouths {
                        let m = m as usize;
                        assert!(up.annual_flow[m] >= base.annual_flow[m] - tol, "mouth {m}");
                        assert!(
                            down.annual_flow[m] <= base.annual_flow[m] + tol,
                            "mouth {m}"
                        );
                    }
                    for (p, pool) in base.fill.pools.iter().enumerate() {
                        let grown: f64 = pool
                            .cells
                            .iter()
                            .map(|&c| up.fill.wet[c as usize] * w.areas[c as usize])
                            .sum();
                        assert!(grown >= pool.area * (1.0 - 1e-12), "lake {p}");
                    }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// 9. Swapped hemispheres, and threads.

#[test]
fn swapped_hemispheres_give_the_swapped_lakes() {
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let sigma = antipodes(&mesh);
    let s = |c: CellId| if c == NONE { NONE } else { sigma[c as usize] };
    let mut rng = SplitMix(2026);
    let h: Vec<f64> = (0..n).map(|_| 3000.0 * rng.unit()).collect();
    let outlet: Vec<bool> = (0..n).map(|c| c == 7).collect();
    let areas = mesh.cell_areas();
    let swap = |v: &[f64]| {
        let mut out = vec![0.0; n];
        for i in 0..n {
            out[sigma[i] as usize] = v[i];
        }
        out
    };
    let o2: Vec<bool> = (0..n).map(|c| outlet[sigma[c] as usize]).collect();
    let a = World::new(mesh.clone(), h.clone(), &outlet, areas.clone());
    let b = World::new(mesh.clone(), swap(&h), &o2, swap(&areas));
    let (runoff, open) = climate_with(&outlet, 2027, 1.0, 0.4);
    let runoff2: Vec<Vec<f64>> = runoff.iter().map(|m| swap(m)).collect();
    let open2: Vec<Vec<f64>> = open.iter().map(|m| swap(m)).collect();
    let (_, la, seen) = a.checked(runoff, &open);
    let (_, lb, _) = b.checked(runoff2, &open2);
    eprintln!("{seen:?}");
    assert!(seen.open > 0 && seen.closed > 0 && seen.dry > 0 && seen.joins > 0);

    let total: f64 = la.fill.pools.iter().map(|p| p.inflow).sum();
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-12 * total;
    assert_eq!(la.fill.pools.len(), lb.fill.pools.len());
    for (p, (x, y)) in la.fill.pools.iter().zip(&lb.fill.pools).enumerate() {
        assert_eq!(y.hollow, x.hollow);
        assert_eq!(y.full, x.full);
        assert_eq!(y.level.to_bits(), x.level.to_bits());
        assert_eq!(y.cells, x.cells.iter().map(|&c| s(c)).collect::<Vec<_>>());
        assert_eq!(y.into, s(x.into));
        assert_eq!(lb.lowest[p], s(la.lowest[p]));
        let (mx, my) = (&la.months[p], &lb.months[p]);
        for m in 0..MONTHS {
            assert!(close(my.inflow[m], mx.inflow[m]), "lake {p}");
            assert!(close(my.loss[m], mx.loss[m]), "lake {p}");
            assert!(close(my.outflow[m], mx.outflow[m]), "lake {p}");
            assert!(close(my.deficit[m], mx.deficit[m]), "lake {p}");
        }
    }
    assert_eq!(la.dry, lb.dry);
    assert_eq!(la.pit_pool, lb.pit_pool);
    let mapped = |e: End| match e {
        End::Sea(m) => End::Sea(s(m)),
        e => e,
    };
    for i in 0..n {
        let j = sigma[i] as usize;
        assert_eq!(lb.end[j], la.end[i].map(mapped), "{i}");
        assert!(close(lb.annual_flow[j], la.annual_flow[i]), "{i}");
        for m in 0..MONTHS {
            assert!(close(lb.flow[m][j], la.flow[m][i]), "{i}");
        }
    }
    assert_eq!(la.basins.len(), lb.basins.len());
    for x in &la.basins {
        let y = lb.basins.iter().find(|y| y.end == mapped(x.end)).unwrap();
        assert_eq!(y.cells, x.cells);
        assert!((y.area - x.area).abs() <= 1e-12 * x.area);
    }
}

#[test]
fn the_lakes_are_the_same_on_one_thread_and_on_four() {
    let mesh = SphereMesh::geodesic(16);
    let w = World::new(
        mesh.clone(),
        heights(&mesh, Heights::SmoothAndNoise, 6001),
        &outlets(&mesh, Outlets::Patches),
        mesh.cell_areas(),
    );
    let (runoff, open) = climate(w.outlet(), 6002, 1.0);
    let q = discharge_of(&w.d, runoff);
    let on = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| w.lakes(&q, &open))
    };
    let one = on(1);
    assert!(!one.fill.pools.is_empty());
    assert_eq!(one, on(4));
    assert_eq!(one, w.lakes(&q, &open));
}

// ---------------------------------------------------------------------------
// 10. The periodic year.

#[test]
fn a_third_year_of_the_bucket_repeats_the_second() {
    let mut seed = 7001;
    let mut lakes = 0;
    for f in [8, 16] {
        let mesh = SphereMesh::geodesic(f);
        for o in [Outlets::Patches, Outlets::OneCell] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                seed += 1;
                let w = World::new(
                    mesh.clone(),
                    heights(&mesh, k, seed),
                    &outlets(&mesh, o),
                    mesh.cell_areas(),
                );
                let (runoff, open) = climate(w.outlet(), seed, 1.0);
                let (_, l, _) = w.checked(runoff, &open);
                for (p, mo) in l.months.iter().enumerate() {
                    if l.kind(p) == LakeKind::Closed {
                        continue;
                    }
                    let net: [f64; MONTHS] = std::array::from_fn(|m| mo.inflow[m] - mo.loss[m]);
                    let (two, d2) = bucket(&net, 2);
                    let (three, d3) = bucket(&net, 3);
                    assert_eq!(two, mo.outflow);
                    assert_eq!(d2, mo.deficit);
                    assert_eq!(three, two, "lake {p}");
                    assert_eq!(d3, d2, "lake {p}");
                    lakes += 1;
                }
            }
        }
    }
    assert!(lakes > 100, "{lakes}");
}

// ---------------------------------------------------------------------------
// 11. The pinned result.

#[test]
fn the_pinned_lakes_are_unchanged() {
    // Taken when the lakes were built (M3 step 6.3). Integer heights, unit
    // areas, and runoff and open water's balance in eighths, so the pin holds
    // everywhere.
    let mesh = SphereMesh::geodesic(12);
    let n = mesh.n_cells();
    let mut rng = SplitMix(0x1a4e);
    let h: Vec<f64> = (0..n).map(|_| (rng.next() % 3000) as f64).collect();
    let outlet: Vec<bool> = h.iter().map(|&x| x < 300.0).collect();
    let w = World::new(mesh, h, &outlet, vec![1.0; n]);
    let desert: Vec<bool> = (0..n).map(|_| rng.next().is_multiple_of(3)).collect();
    let mut runoff = vec![vec![0.0; n]; MONTHS];
    let mut open = vec![vec![0.0; n]; MONTHS];
    for m in 0..MONTHS {
        for c in 0..n {
            let (r, o) = (rng.next() % 8, rng.next() % 24);
            if outlet[c] {
                continue;
            }
            runoff[m][c] = if desert[c] { 0.0 } else { r as f64 / 4.0 };
            open[m][c] = (o as f64 - 6.0) / 8.0;
        }
    }
    let (_, l, seen) = w.checked(runoff, &open);
    eprintln!("{seen:?}");
    assert!(seen.open > 0 && seen.closed > 0 && seen.dry > 0 && seen.joins > 0);
    assert!(seen.into_sea > 0 && seen.into_lake > 0);

    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let end_words = |e: Option<End>| match e {
        None => [0, 0],
        Some(End::Sea(m)) => [1, u64::from(m)],
        Some(End::Lake(p)) => [2, u64::from(p)],
        Some(End::Pan(i)) => [3, u64::from(i)],
    };
    let pools = hash(l.fill.pools.iter().enumerate().flat_map(|(p, x)| {
        let mut words = vec![
            u64::from(x.hollow),
            u64::from(x.full),
            x.level.to_bits(),
            u64::from(x.into),
            u64::from(l.lowest[p]),
            x.cells.len() as u64,
        ];
        words.extend(bits(&[x.area, x.inflow, x.loss, x.outflow]));
        let mo = &l.months[p];
        for v in [&mo.inflow, &mo.loss, &mo.outflow, &mo.deficit] {
            words.extend(bits(v));
        }
        words
    }));
    let ends = hash(
        l.end
            .iter()
            .flat_map(|&e| end_words(e))
            .chain(l.dry.iter().map(|&i| u64::from(i)))
            .chain(l.basins.iter().flat_map(|b| {
                let [t, i] = end_words(Some(b.end));
                [t, i, b.area.to_bits(), u64::from(b.cells)]
            })),
    );
    let flows = hash(
        bits(&l.annual_flow)
            .into_iter()
            .chain(l.flow.iter().flat_map(|f| bits(f))),
    );
    let open_count = (0..l.fill.pools.len())
        .filter(|&p| l.kind(p) == LakeKind::Open)
        .count();
    let found = (
        l.fill.pools.len(),
        open_count,
        l.dry.len(),
        l.basins.len(),
        pools,
        ends,
        flows,
    );
    eprintln!("{found:?}");
    assert_eq!(
        found,
        (
            80,
            64,
            4,
            667,
            0x1911_d65c_227b_6ac7,
            0x950a_d0a5_a5d2_10bb,
            0xb284_cf37_60ef_7d83
        )
    );
}

// ---------------------------------------------------------------------------
// 12. A deep world.

#[test]
fn a_deep_world_needs_no_recursion() {
    let mesh = SphereMesh::geodesic(64);
    let w = World::new(
        mesh.clone(),
        heights(&mesh, Heights::Noise, 64),
        &outlets(&mesh, Outlets::OneCell),
        mesh.cell_areas(),
    );
    let (runoff, open) = climate(w.outlet(), 65, 1.0);
    let q = discharge_of(&w.d, runoff);
    let started = Instant::now();
    let l = w.lakes(&q, &open);
    let took = started.elapsed();
    let seen = check_lakes(&w, &q, &open, &l);
    let hs = &l.hollows.hollows;
    let mut depth = vec![0u32; hs.len()];
    for x in (0..hs.len()).rev() {
        if hs[x].parent != NONE {
            depth[x] = depth[hs[x].parent as usize] + 1;
        }
    }
    eprintln!(
        "{} cells, {} pits, {} hollows (deepest {}), {} lakes ({} open), {} dry pans, {} basins; \
         Lakes::new {took:?}",
        mesh.n_cells(),
        w.d.routing.pits.len(),
        hs.len(),
        depth.iter().max().unwrap(),
        l.fill.pools.len(),
        seen.open,
        seen.dry,
        l.basins.len()
    );
    assert!(*depth.iter().max().unwrap() > 10);
}

// ---------------------------------------------------------------------------
// Panics.

fn small() -> (World, Discharge, Vec<Vec<f64>>) {
    let mesh = SphereMesh::geodesic(4);
    let w = World::new(
        mesh.clone(),
        heights(&mesh, Heights::Noise, 9),
        &outlets(&mesh, Outlets::Patches),
        mesh.cell_areas(),
    );
    let (runoff, open) = climate(w.outlet(), 10, 1.0);
    let q = discharge_of(&w.d, runoff);
    (w, q, open)
}

#[test]
#[should_panic(expected = "one height per cell")]
fn too_few_heights_panic() {
    let (w, q, open) = small();
    let h = &w.h[1..];
    Lakes::new(&w.mesh, &w.d, h, &w.areas, &q, &open);
}

#[test]
#[should_panic(expected = "one area per cell")]
fn too_few_areas_panic() {
    let (w, q, open) = small();
    Lakes::new(&w.mesh, &w.d, &w.h, &w.areas[1..], &q, &open);
}

#[test]
#[should_panic(expected = "twelve months of open water's balance")]
fn eleven_months_of_open_water_panic() {
    let (w, q, open) = small();
    w.lakes(&q, &open[..11]);
}

#[test]
#[should_panic(expected = "one open water's balance per cell")]
fn a_short_month_of_open_water_panics() {
    let (w, q, mut open) = small();
    open[3].pop();
    w.lakes(&q, &open);
}

#[test]
#[should_panic(expected = "twelve months of runoff")]
fn eleven_months_of_runoff_panic() {
    let (w, mut q, open) = small();
    q.runoff.pop();
    w.lakes(&q, &open);
}

#[test]
#[should_panic(expected = "not finite")]
fn an_open_water_balance_on_land_that_is_not_finite_panics() {
    let (w, q, mut open) = small();
    let c = (0..w.h.len()).find(|&c| !w.outlet()[c]).unwrap();
    open[5][c] = f64::NAN;
    w.lakes(&q, &open);
}

#[test]
fn values_at_outlets_are_never_read() {
    let (w, q, mut open) = small();
    let base = w.lakes(&q, &open);
    for c in (0..w.h.len()).filter(|&c| w.outlet()[c]) {
        for month in &mut open {
            month[c] = f64::NAN;
        }
    }
    assert_eq!(w.lakes(&q, &open), base);
}

// ---------------------------------------------------------------------------
// 5. With no loss anywhere.

#[test]
fn with_no_loss_the_lakes_pass_everything_on_as_step_five_does() {
    let mut cases = 0;
    let mut wet_cells = 0;
    for round in 0..3u64 {
        let mut seed = 2001 + 1000 * round;
        for f in [6, 10, 16, 24] {
            let mesh = SphereMesh::geodesic(f);
            let areas = mesh.cell_areas();
            for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
                for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                    seed += 1;
                    let h = heights(&mesh, k, seed);
                    let w = World::new(mesh.clone(), h, &outlets(&mesh, o), areas.clone());
                    let outlet = w.outlet().to_vec();
                    let n = outlet.len();
                    // Runoff on every land cell every month; the open
                    // water's balance its negative, so no cell loses
                    // anything.
                    let mut rng = SplitMix(seed);
                    let runoff: Vec<Vec<f64>> = (0..MONTHS)
                        .map(|_| {
                            (0..n)
                                .map(|c| if outlet[c] { 0.0 } else { 0.1 + rng.unit() })
                                .collect()
                        })
                        .collect();
                    let open: Vec<Vec<f64>> = runoff
                        .iter()
                        .map(|m| m.iter().map(|&x| -x).collect())
                        .collect();
                    let (q, l, _) = w.checked(runoff, &open);
                    assert!(l.loss.iter().all(|&x| x == 0.0));
                    assert!(l.fill.pools.iter().all(|p| p.full && p.loss == 0.0));
                    assert!(l.dry.is_empty());
                    wet_cells += l.fill.wet.iter().filter(|&&x| x > 0.0).count();
                    no_loss_is_step_five(&w, &q, &l, &format!("seed {seed}: f {f}, {o:?}, {k:?}"));
                    cases += 1;
                }
            }
        }
    }
    assert_eq!(cases, 108);
    assert!(wet_cells > 0);
}

/// The lakes' flows at outlets and at the cells no lake covers, their ends,
/// basins and river mouths are the drainage's. Flows under a lake differ by
/// design: step 5 passes a pit's water along its own overflow path.
fn no_loss_is_step_five(w: &World, q: &Discharge, l: &Lakes, what: &str) {
    let d = &w.d;
    let n = d.routing.outlet.len();
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
    for c in (0..n).filter(|&c| d.routing.outlet[c] || l.fill.wet[c] == 0.0) {
        assert!(
            close(l.annual_flow[c], q.annual_flow[c]),
            "{what}: cell {c}: the year's flow {} against step 5's {}",
            l.annual_flow[c],
            q.annual_flow[c]
        );
        for m in 0..MONTHS {
            assert!(
                close(l.flow[m][c], q.flow[m][c]),
                "{what}: cell {c}, month {m}: {} against {}",
                l.flow[m][c],
                q.flow[m][c]
            );
        }
    }
    for c in (0..n).filter(|&c| !d.routing.outlet[c]) {
        assert_eq!(l.end[c], Some(End::Sea(d.mouth[c])), "{what}: cell {c}");
    }
    assert_eq!(l.basins.len(), d.basins.len(), "{what}");
    for b in &d.basins {
        let a = l
            .basins
            .iter()
            .find(|a| a.end == End::Sea(b.mouth))
            .unwrap();
        assert_eq!(a.cells, b.cells, "{what}");
        assert!(close(a.area, b.area), "{what}");
    }
    let mouths = |v: Vec<crate::RiverMouth>| {
        let mut m: Vec<CellId> = v.iter().map(|r| r.mouth).collect();
        m.sort_unstable();
        m
    };
    assert_eq!(
        mouths(lake_river_mouths(l, f64::MIN_POSITIVE)),
        mouths(river_mouths(d, q, f64::MIN_POSITIVE)),
        "{what}"
    );
}

// ---------------------------------------------------------------------------
// 12. What a map draws of the lakes: the drawn cells, the exits, the ends.

/// The drawn cells, exits and ends of `l` against their rules; the cases
/// met: (one-cell drawn lakes under half wet, exits into the sea, exits into
/// land, exits over a join's saddle).
fn check_drawn_exits_and_ends(w: &World, l: &Lakes) -> (usize, usize, usize, usize) {
    let r = &w.d.routing;
    let n = r.outlet.len();
    let (mut tiny, mut sea, mut land, mut join) = (0, 0, 0, 0);
    let mut drawn = vec![0usize; l.fill.pools.len()];
    for c in 0..n as CellId {
        let p = l.fill.pool_at[c as usize];
        match l.drawn(c) {
            Some(q) => {
                assert_eq!(q, p, "cell {c}");
                drawn[q as usize] += 1;
            }
            None => assert!(p == NONE || l.fill.wet[c as usize] < 0.5, "cell {c}"),
        }
    }
    for (p, pool) in l.fill.pools.iter().enumerate() {
        // Every lake shows at least one cell.
        assert!(drawn[p] >= 1, "lake {p}");
        if pool.cells.len() == 1 && l.fill.wet[pool.cells[0] as usize] < 0.5 {
            tiny += 1;
        }
        let end = l.lake_end(r, p);
        if !pool.full {
            assert_eq!(l.exit(r, p), None, "lake {p}");
            assert_eq!(end, End::Lake(p as u32), "lake {p}");
        } else {
            let e = l
                .exit(r, p)
                .unwrap_or_else(|| panic!("open lake {p} has no exit"));
            assert!(!r.outlet[e as usize], "lake {p}: exit {e} is an outlet");
            assert!(
                w.mesh.cell_neighbors(e).contains(&pool.into),
                "lake {p}: exit {e} is no neighbour of {}",
                pool.into
            );
            if r.outlet[pool.into as usize] {
                sea += 1;
                assert_eq!(end, End::Sea(e), "lake {p}");
                assert_eq!(
                    l.hollows.exit_sill(r, pool.hollow, pool.into),
                    Some(e),
                    "lake {p}"
                );
            } else {
                land += 1;
                assert_eq!(Some(end), l.end[pool.into as usize], "lake {p}");
            }
            let own = &l.hollows.hollows[pool.hollow as usize];
            if own.entry == pool.into && own.way == fms_routing::Way::Join {
                join += 1;
                assert_eq!(e, own.saddle[0], "lake {p}");
            }
        }
        // The cells draining into a lake end where its water ends.
        for (i, pit) in r.pits.iter().enumerate() {
            if l.pit_pool[i] == p as u32 {
                assert_eq!(l.end[pit.cell as usize], Some(end), "lake {p}, pit {i}");
            }
        }
    }
    (tiny, sea, land, join)
}

#[test]
fn every_lake_is_drawn_and_an_open_one_leaves_by_its_exit_on_pseudo_random_worlds() {
    let (mut tiny, mut sea, mut land, mut join) = (0, 0, 0, 0);
    let mut seed = 9001;
    for f in [6, 10, 16] {
        let mesh = SphereMesh::geodesic(f);
        let areas = mesh.cell_areas();
        for o in [Outlets::Patches, Outlets::OneCell, Outlets::None] {
            for k in [Heights::SmoothAndNoise, Heights::Noise, Heights::Quantised] {
                let h = heights(&mesh, k, seed);
                let w = World::new(mesh.clone(), h, &outlets(&mesh, o), areas.clone());
                for scale in [0.0, 0.3, 1.0, 4.0, 40.0] {
                    seed += 1;
                    let (runoff, open) = climate(w.outlet(), seed, scale);
                    let q = discharge_of(&w.d, runoff);
                    let l = w.lakes(&q, &open);
                    let seen = check_drawn_exits_and_ends(&w, &l);
                    tiny += seen.0;
                    sea += seen.1;
                    land += seen.2;
                    join += seen.3;
                }
            }
        }
    }
    eprintln!(
        "one-cell lakes under half wet {tiny}, exits into the sea {sea}, into land {land}, \
         over a join's saddle {join}"
    );
    assert!(tiny > 0 && sea > 0 && land > 0 && join > 0);
}

#[test]
fn a_bowls_lake_is_drawn_from_its_pit_and_spills_by_its_sill() {
    // One bowl: a closed lake whose only wet cell is a sliver is drawn at
    // its pit; an open one spills by the pit's sill into the sea.
    let (w, pit, _) = one_bowl();
    let r = &w.d.routing;
    let n = r.outlet.len();
    let i = r.pit_at[pit as usize] as usize;
    let inflow = |scale: f64| {
        let v: Vec<f64> = (0..n)
            .map(|c| if r.outlet[c] { 0.0 } else { scale })
            .collect();
        discharge_of(&w.d, year_of(v))
    };
    // Little inflow against a huge loss: under a tenth of the pit wet.
    let q = inflow(1e-6);
    let open = year_of(
        (0..n)
            .map(|c| if r.outlet[c] { 0.0 } else { 1.0 })
            .collect(),
    );
    let l = w.lakes(&q, &open);
    assert_eq!(l.fill.pools.len(), 1);
    assert_eq!(l.fill.pools[0].cells, vec![pit]);
    assert!(l.fill.wet[pit as usize] < 0.1);
    assert_eq!(l.drawn(pit), Some(0));
    assert_eq!(l.exit(r, 0), None);
    assert_eq!(l.lake_end(r, 0), End::Lake(0));
    // No loss: the bowl is full and spills by its pit's sill.
    let q = inflow(1.0);
    let l = w.lakes(&q, &vec![vec![-1.0; n]; MONTHS]);
    assert_eq!(l.fill.pools.len(), 1);
    assert!(l.fill.pools[0].full);
    let sill = r.pits[i].sill;
    assert_eq!(l.exit(r, 0), Some(sill));
    let into = l.fill.pools[0].into;
    assert_eq!(into, r.pits[i].target);
    assert!(!r.outlet[into as usize]);
    assert_eq!(Some(l.lake_end(r, 0)), l.end[into as usize]);
    assert_eq!(l.lake_end(r, 0), End::Sea(w.d.mouth[into as usize]));
    for &c in &l.fill.pools[0].cells {
        assert_eq!(l.drawn(c), Some(0));
    }
}
