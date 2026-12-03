//! Lakes from the climate: the standing water a climate's year keeps in the
//! hollows ([`Hollows::fill`]), each month's flow out of them and down to the
//! sea, and where each land cell's water ends. The rules are in the crate's
//! docs (# Lakes).

use std::collections::VecDeque;

use fms_grid::{CellId, SphereMesh};
use fms_routing::{Fill, Hollows, NONE, Routing, Way};

use crate::{Discharge, Drainage, MONTHS, RiverMouth};

/// Whether a lake overflows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LakeKind {
    /// Full to its hollow's top, and passing on what it does not lose.
    Open,
    /// Below its top: it loses all that reaches it and passes nothing on.
    Closed,
}

/// Where a land cell's water ends. Ordered as the basins' ties are broken:
/// the sea before a lake before a pan, then by the index inside.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum End {
    /// The sea, by this mouth: the last land cell the water crosses.
    Sea(CellId),
    /// A closed lake: an index into [`Lakes::fill`]'s pools.
    Lake(u32),
    /// A dry pan: a pit no water reaches in the year, an index into
    /// [`fms_routing::Routing::pits`].
    Pan(u32),
}

/// One lake's months (month 0 beginning at the March equinox).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LakeMonths {
    /// What reaches the lake each month (m³/s): down the receivers to the
    /// pits under it, and the months' outflows of the open lakes upstream.
    pub inflow: [f64; MONTHS],
    /// What its wet cells lose each month (m³/s); it may be negative.
    pub loss: [f64; MONTHS],
    /// What it passes on each month (m³/s); all 0 for a closed lake.
    pub outflow: [f64; MONTHS],
    /// Its deficit below the sill at each month's start (m³/s × months); all
    /// 0 for a closed lake.
    pub deficit: [f64; MONTHS],
}

/// The land cells whose water ends in one place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClimateBasin {
    /// Where their water ends.
    pub end: End,
    /// The basin's area, in the units of the areas given (m²): its cells'
    /// areas summed in increasing cell index.
    pub area: f64,
    /// Its number of cells.
    pub cells: u32,
}

/// The lakes a climate makes on a drainage network, the flow below them and
/// the basins by where the water ends.
#[derive(Clone, Debug, PartialEq)]
pub struct Lakes {
    /// The network's hollows.
    pub hollows: Hollows,
    /// The year's steady state: its pools are the lakes, full ones open.
    pub fill: Fill,
    /// Each land cell's loss under water in the year (m³/s): the year's
    /// runoff and open-water balance summed where that is above 0, else 0
    /// (a lossless cell); 0 at outlets.
    pub loss: Vec<f64>,
    /// Each lake's months, in the pools' order.
    pub months: Vec<LakeMonths>,
    /// Each lake's lowest cell: the lowest height, then the lowest rank.
    pub lowest: Vec<CellId>,
    /// Each pit's lake: the pool whose hollow is its leaf or an ancestor of
    /// it; [`NONE`] for a dry pan.
    pub pit_pool: Vec<u32>,
    /// The dry pans: pit indices, increasing.
    pub dry: Vec<u32>,
    /// What flows out of each land cell each month (m³/s), `[month][cell]`,
    /// everything upstream included; at a sea cell, what arrives there.
    pub flow: Vec<Vec<f64>>,
    /// The year's flow, as `flow`.
    pub annual_flow: Vec<f64>,
    /// Where each land cell's water ends; `None` at outlets.
    pub end: Vec<Option<End>>,
    /// One basin per end, the largest first (equal areas by [`End`]'s
    /// order).
    pub basins: Vec<ClimateBasin>,
}

impl Lakes {
    /// The lakes on `drainage` (routed on `mesh` and `heights`, m) of the
    /// climate whose runoff is `discharge`'s, with cell `areas` (m²) and
    /// `open`, each land cell's open-water balance (m³/s), `[month][cell]`:
    /// the open water's evaporation less the precipitation over the cell's
    /// area, of any sign.
    ///
    /// # Panics
    /// If a slice does not have one value per cell, if `discharge` or `open`
    /// do not hold twelve months, if a value of `open` on land is not finite,
    /// as [`Hollows::new`] and [`Hollows::fill`] do, if the lakes' overflows
    /// form a cycle, or if an open lake overflowing into the sea has no exit
    /// sill.
    pub fn new(
        mesh: &SphereMesh,
        drainage: &Drainage,
        heights: &[f64],
        areas: &[f64],
        discharge: &Discharge,
        open: &[Vec<f64>],
    ) -> Self {
        let routing = &drainage.routing;
        let outlet = &routing.outlet;
        let n = outlet.len();
        assert_eq!(heights.len(), n, "one height per cell");
        assert_eq!(areas.len(), n, "one area per cell");
        assert_eq!(discharge.runoff.len(), MONTHS, "twelve months of runoff");
        for month in &discharge.runoff {
            assert_eq!(month.len(), n, "one runoff per cell");
        }
        assert_eq!(discharge.annual_runoff.len(), n, "one runoff per cell");
        assert_eq!(open.len(), MONTHS, "twelve months of open water's balance");
        for (m, month) in open.iter().enumerate() {
            assert_eq!(month.len(), n, "one open water's balance per cell");
            for c in (0..n).filter(|&c| !outlet[c]) {
                assert!(
                    month[c].is_finite(),
                    "month {m}: land cell {c} has an open water's balance that is not finite: {}",
                    month[c]
                );
            }
        }
        let runoff = &discharge.runoff;

        // The year: the supply is the runoff; under water a cell loses its
        // runoff and its open-water balance, unless that sum is below 0.
        let supply = &discharge.annual_runoff;
        let mut raw = vec![0.0; n];
        let mut loss = vec![0.0; n];
        for c in (0..n).filter(|&c| !outlet[c]) {
            let mut year = 0.0;
            for month in open {
                year += month[c];
            }
            let r = supply[c] + year / MONTHS as f64;
            raw[c] = r;
            loss[c] = if r > 0.0 { r } else { 0.0 };
        }
        let hollows = Hollows::new(mesh, routing, heights);
        let fill = hollows.fill(routing, heights, areas, supply, &loss);
        let pools = &fill.pools;
        let np = pools.len();
        let pits = &routing.pits;

        // Each hollow's pool, from the pool on it or on an ancestor.
        let mut cover = vec![NONE; hollows.hollows.len()];
        for (p, pool) in pools.iter().enumerate() {
            for x in hollows.post_order(pool.hollow) {
                assert_eq!(cover[x as usize], NONE, "pool {p} lies in another");
                cover[x as usize] = p as u32;
            }
        }
        // Leaves come first, in the pits' order.
        let pit_pool: Vec<u32> = cover[..pits.len()].to_vec();
        let dry: Vec<u32> = (0..pits.len() as u32)
            .filter(|&i| pit_pool[i as usize] == NONE)
            .collect();
        let rank = &routing.rank;
        let lowest: Vec<CellId> = pools
            .iter()
            .map(|pool| {
                let h = |c: CellId| heights[c as usize] + 0.0;
                pool.cells
                    .iter()
                    .copied()
                    .min_by(|&a, &b| {
                        h(a).total_cmp(&h(b))
                            .then(rank[a as usize].cmp(&rank[b as usize]))
                    })
                    .expect("a pool has a cell")
            })
            .collect();

        // Where each open lake's water enters another lake: the pool covering
        // the pit its entry drains to.
        let roots = routing.roots();
        let mut down = vec![NONE; np];
        for (q, pool) in pools.iter().enumerate() {
            let into = pool.into as usize;
            if !pool.full || outlet[into] {
                continue;
            }
            let r = roots[into] as usize;
            if !outlet[r] {
                down[q] = pit_pool[routing.pit_at[r] as usize];
            }
        }
        let mut incoming: Vec<Vec<u32>> = vec![Vec::new(); np];
        let mut indegree = vec![0u32; np];
        for q in 0..np {
            if down[q] != NONE {
                incoming[down[q] as usize].push(q as u32);
                indegree[down[q] as usize] += 1;
            }
        }
        // Upstream first (Kahn's algorithm, a FIFO queue seeded in increasing
        // index).
        let mut queue: VecDeque<u32> = (0..np as u32)
            .filter(|&p| indegree[p as usize] == 0)
            .collect();
        let mut order = Vec::with_capacity(np);
        while let Some(q) = queue.pop_front() {
            order.push(q);
            let p = down[q as usize];
            if p != NONE {
                indegree[p as usize] -= 1;
                if indegree[p as usize] == 0 {
                    queue.push_back(p);
                }
            }
        }
        assert_eq!(order.len(), np, "the lakes' overflows form a cycle");

        // What reaches each lake's pits down the receivers each month, summed
        // in increasing pit index.
        let mut arrive = vec![[0.0; MONTHS]; np];
        for (m, month) in runoff.iter().enumerate() {
            let base = routing.accumulate_receivers(month, &[]);
            for (i, pit) in pits.iter().enumerate() {
                let p = pit_pool[i];
                if p != NONE {
                    arrive[p as usize][m] += base[pit.cell as usize];
                }
            }
        }

        // Each month passes on: a closed lake keeps it all, an open one spills
        // what it need not refill.
        let loss_in = |m: usize, c: CellId| -> f64 {
            let c = c as usize;
            if raw[c] >= 0.0 {
                runoff[m][c] + open[m][c]
            } else {
                0.0
            }
        };
        let none = [0.0; MONTHS];
        let mut months = vec![
            LakeMonths {
                inflow: none,
                loss: none,
                outflow: none,
                deficit: none,
            };
            np
        ];
        for &p in &order {
            let pool = &pools[p as usize];
            let mut inflow = arrive[p as usize];
            for &q in &incoming[p as usize] {
                for (k, v) in inflow.iter_mut().enumerate() {
                    *v += months[q as usize].outflow[k];
                }
            }
            let mut lost = [0.0; MONTHS];
            for (m, l) in lost.iter_mut().enumerate() {
                for &c in &pool.cells {
                    *l += fill.wet[c as usize] * loss_in(m, c);
                }
            }
            let (outflow, deficit) = if pool.full {
                let net: [f64; MONTHS] = std::array::from_fn(|m| inflow[m] - lost[m]);
                bucket(&net, 2)
            } else {
                (none, none)
            };
            months[p as usize] = LakeMonths {
                inflow,
                loss: lost,
                outflow,
                deficit,
            };
        }

        // The exit sills of the open lakes that overflow into the sea.
        let mut exit = vec![NONE; np];
        for (q, pool) in pools.iter().enumerate() {
            if pool.full && outlet[pool.into as usize] {
                exit[q] = hollows
                    .exit_sill(routing, pool.hollow, pool.into)
                    .unwrap_or_else(|| {
                        panic!(
                            "lake {q} on hollow {} overflows into the sea at {} by no pit's sill",
                            pool.hollow, pool.into
                        )
                    });
            }
        }

        // The flows: the runoff and the open lakes' outflows down the
        // receivers, and an outflow into the sea across its exit sill too.
        let flow: Vec<Vec<f64>> = (0..MONTHS)
            .map(|m| {
                let added: Vec<(CellId, f64)> = pools
                    .iter()
                    .enumerate()
                    .filter(|(_, pool)| pool.full)
                    .map(|(q, pool)| (pool.into, months[q].outflow[m]))
                    .collect();
                let mut f = routing.accumulate_receivers(&runoff[m], &added);
                for q in (0..np).filter(|&q| exit[q] != NONE) {
                    f[exit[q] as usize] += months[q].outflow[m];
                }
                f
            })
            .collect();
        let mut annual_flow = fill.flow.clone();
        for q in (0..np).filter(|&q| exit[q] != NONE) {
            annual_flow[exit[q] as usize] += pools[q].outflow;
        }

        // Where the water ends. Down the receivers to the sea, the mouth is
        // the land cell whose receiver is an outlet.
        let mut sea_mouth = vec![NONE; n];
        for &c in routing.order.iter().rev() {
            let r = routing.receiver[c as usize];
            sea_mouth[c as usize] = if r == NONE {
                NONE
            } else if outlet[r as usize] {
                c
            } else {
                sea_mouth[r as usize]
            };
        }
        let cell_end = |c: CellId, pool_end: &[Option<End>]| -> End {
            let r = roots[c as usize] as usize;
            if outlet[r] {
                return End::Sea(sea_mouth[c as usize]);
            }
            let i = routing.pit_at[r];
            match pit_pool[i as usize] {
                NONE => End::Pan(i),
                p => pool_end[p as usize].expect("the lakes downstream are resolved first"),
            }
        };
        let mut pool_end: Vec<Option<End>> = vec![None; np];
        for &q in order.iter().rev() {
            let pool = &pools[q as usize];
            pool_end[q as usize] = Some(if !pool.full {
                End::Lake(q)
            } else if outlet[pool.into as usize] {
                End::Sea(exit[q as usize])
            } else {
                cell_end(pool.into, &pool_end)
            });
        }
        let end: Vec<Option<End>> = (0..n as CellId)
            .map(|c| (!outlet[c as usize]).then(|| cell_end(c, &pool_end)))
            .collect();

        // The basins, by end.
        let mut sea_index = vec![NONE; n];
        let mut lake_index = vec![NONE; np];
        let mut pan_index = vec![NONE; pits.len()];
        let mut basins: Vec<ClimateBasin> = Vec::new();
        for (c, e) in end.iter().enumerate() {
            let Some(e) = *e else { continue };
            let k = match e {
                End::Sea(m) => &mut sea_index[m as usize],
                End::Lake(p) => &mut lake_index[p as usize],
                End::Pan(i) => &mut pan_index[i as usize],
            };
            if *k == NONE {
                *k = basins.len() as u32;
                basins.push(ClimateBasin {
                    end: e,
                    area: 0.0,
                    cells: 0,
                });
            }
            let b = &mut basins[*k as usize];
            b.area += areas[c];
            b.cells += 1;
        }
        basins.sort_by(|a, b| b.area.total_cmp(&a.area).then(a.end.cmp(&b.end)));

        Lakes {
            hollows,
            fill,
            loss,
            months,
            lowest,
            pit_pool,
            dry,
            flow,
            annual_flow,
            end,
            basins,
        }
    }

    /// Whether pool number `pool` is open or closed.
    ///
    /// # Panics
    /// If `pool` is out of range.
    pub fn kind(&self, pool: usize) -> LakeKind {
        if self.fill.pools[pool].full {
            LakeKind::Open
        } else {
            LakeKind::Closed
        }
    }

    /// The lake a map draws at `cell`, if any: the pool the cell lies in
    /// ([`Fill::pool_at`]) when the cell is at least half wet or is its
    /// pool's only wet cell. So every lake shows at least one whole cell,
    /// and a closed lake's marginal cell is rounded to the nearest cell.
    ///
    /// # Panics
    /// If `cell` is out of range.
    pub fn drawn(&self, cell: CellId) -> Option<u32> {
        let p = self.fill.pool_at[cell as usize];
        if p == NONE {
            return None;
        }
        let only = self.fill.pools[p as usize].cells.len() == 1;
        (self.fill.wet[cell as usize] >= 0.5 || only).then_some(p)
    }

    /// Where open lake number `pool` passes its outflow on: its exit cell,
    /// the last cell its water crosses before [`Pool::into`]
    /// (fms_routing's), a neighbour of it. `None` for a closed lake.
    ///
    /// - The hollow the outflow leaves by is the first one up from the
    ///   pool's (itself included) whose entry is the pool's `into`: the
    ///   pool's own, or a degenerate join's above it.
    /// - When that hollow overflows by a pit's sill ([`Way::Sill`], a root),
    ///   the exit is the sill [`Hollows::exit_sill`] gives, the cell
    ///   [`Lakes::new`] adds an outflow into the sea to.
    /// - When it overflows across a saddle ([`Way::Join`] into a sibling's
    ///   ground, or a root's [`Way::Saddle`]), the exit is the saddle's cell
    ///   on its own side.
    ///
    /// Also `None` if no hollow up from the pool enters its `into`, which a
    /// pool of [`Hollows::fill`] never does.
    ///
    /// # Panics
    /// If `pool` is out of range, or `routing` is not the one the lakes were
    /// made on.
    ///
    /// [`Pool::into`]: fms_routing::Pool::into
    pub fn exit(&self, routing: &Routing, pool: usize) -> Option<CellId> {
        let p = &self.fill.pools[pool];
        if !p.full {
            return None;
        }
        let hs = &self.hollows.hollows;
        let mut x = p.hollow;
        while hs[x as usize].entry != p.into {
            x = hs[x as usize].parent;
            if x == NONE {
                return None;
            }
        }
        let hx = &hs[x as usize];
        Some(match hx.way {
            Way::Sill => self
                .hollows
                .exit_sill(routing, p.hollow, p.into)
                .unwrap_or(hx.saddle[0]),
            Way::Join | Way::Saddle => hx.saddle[0],
        })
    }

    /// Where the water of lake number `pool` ends: a closed lake's in
    /// itself ([`End::Lake`] of `pool`); an open lake's where its outflow
    /// ends, as [`Lakes::end`] gives for the cells draining into it: into
    /// the sea, [`End::Sea`] of its exit sill ([`Lakes::exit`]); into land,
    /// that cell's end.
    ///
    /// # Panics
    /// If `pool` is out of range, or `routing` is not the one the lakes were
    /// made on.
    pub fn lake_end(&self, routing: &Routing, pool: usize) -> End {
        let p = &self.fill.pools[pool];
        if !p.full {
            return End::Lake(pool as u32);
        }
        if routing.outlet[p.into as usize] {
            let exit = self
                .exit(routing, pool)
                .expect("an open lake has an exit cell");
            End::Sea(exit)
        } else {
            self.end[p.into as usize].expect("a land cell has an end")
        }
    }
}

/// An open lake as a bucket that spills when full, for a periodic year of
/// monthly net inflows (m³/s): from no deficit at month 0, `years` years of
/// `outflow = max(0, net − D)`, then `D ← max(0, D − net)`. The last year's
/// outflows and start-of-month deficits.
fn bucket(net: &[f64; MONTHS], years: usize) -> ([f64; MONTHS], [f64; MONTHS]) {
    let mut d = 0.0;
    let (mut outflow, mut deficit) = ([0.0; MONTHS], [0.0; MONTHS]);
    for _ in 0..years {
        for m in 0..MONTHS {
            deficit[m] = d;
            let spill = net[m] - d;
            outflow[m] = if spill > 0.0 { spill } else { 0.0 };
            let left = d - net[m];
            d = if left > 0.0 { left } else { 0.0 };
        }
    }
    (outflow, deficit)
}

/// As [`crate::river_mouths`], on the lakes' flows and the basins by where
/// the water ends: every basin ending in the sea whose mouth's yearly flow
/// ([`Lakes::annual_flow`]) is at least `threshold` (m³/s), the largest flow
/// first (equal flows by the lower mouth cell).
pub fn lake_river_mouths(lakes: &Lakes, threshold: f64) -> Vec<RiverMouth> {
    let mut mouths: Vec<RiverMouth> = lakes
        .basins
        .iter()
        .filter_map(|b| match b.end {
            End::Sea(m) if lakes.annual_flow[m as usize] >= threshold => Some((m, b.area)),
            _ => None,
        })
        .map(|(mouth, basin_area)| {
            let m = mouth as usize;
            let monthly: [f64; MONTHS] = std::array::from_fn(|k| lakes.flow[k][m]);
            RiverMouth {
                mouth,
                basin_area,
                flow: lakes.annual_flow[m],
                monthly,
                months_flowing: monthly.iter().filter(|&&q| q >= threshold).count() as u8,
            }
        })
        .collect();
    mouths.sort_by(|a, b| b.flow.total_cmp(&a.flow).then(a.mouth.cmp(&b.mouth)));
    mouths
}

#[cfg(test)]
mod tests;
