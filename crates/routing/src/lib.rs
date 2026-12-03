//! Flow routing on the icosahedral grid: where each cell's water goes, the
//! depressions it meets on the way and what flows through every cell.
//!
//! Shared by `fms-climate`'s hydrology (`fms-hydro`) and `fms-geo`'s erosion
//! (`docs/geo/PLAN.md` §4.3). It knows a mesh, a height per cell and which
//! cells are outlets, and nothing of climate.
//!
//! See `docs/climate/PLAN.md` §4.4 for the design.
//!
//! # Inputs
//!
//! - A mesh, a height per cell (m) and an outlet mask (the sea). Land is every
//!   cell that is not an outlet.
//! - An outlet is lower than every land cell by definition: heights at outlets
//!   are never read. Land heights must be finite.
//! - `-0.0` is read as `0.0`, so comparisons and the queue's order agree.
//! - With no outlet at all, the lowest cell (the lowest index among equals)
//!   becomes the one outlet ([`Routing::lone_outlet`]).
//!
//! # The flood
//!
//! Priority-Flood with flow directions (Barnes, Lehman & Mulla 2014,
//! Algorithm 4), with the total order of their §4:
//!
//! - The queue is ordered by (height, sequence number); the sequence number
//!   rises by one at every push, so equal heights leave in the order they
//!   entered.
//! - The seeds are the outlets with a land neighbour, in increasing index; all
//!   leave before any land cell. Other outlets are never visited.
//! - A popped cell closes each open land neighbour, in the mesh's neighbour
//!   order, becomes its `parent`, and pushes it at its own height.
//! - A cell's `rank` is its place in the pop order.
//! - `level[n] = max(height[n], level[parent[n]])`, an outlet's level being
//!   `−∞`: the filled surface, the lowest level a cell must be raised to for
//!   its water to reach an outlet.
//!
//! # Descent, on the real heights
//!
//! Each land cell gets one `receiver`:
//!
//! 1. A coastal cell (one with an outlet neighbour) drains to its parent: its
//!    lowest-index outlet neighbour.
//! 2. Else, a cell with a strictly lower neighbour drains to its steepest one
//!    (height drop over arc length); among exactly equal slopes, the one of
//!    lowest rank.
//!
//! The cells left have no lower neighbour. A cell's plateau is the connected
//! set of land cells of exactly its height; its exits are its cells that rules
//! 1 and 2 gave a receiver.
//!
//! 3. A plateau with an exit drains across itself to its exits: a
//!    breadth-first search inside the plateau from the exits in increasing
//!    rank, neighbours in the mesh's order; a cell's receiver is the cell that
//!    first reached it.
//! 4. A plateau with no exit is a floor and holds one pit, with no receiver:
//!    its cell of lowest rank. The rest of the floor drains to it by the same
//!    search from that cell. A cell with no lower and no equal neighbour is a
//!    floor of one.
//!
//! Receivers alone form a forest whose roots are outlets and pits.
//!
//! # Pits
//!
//! - A pit's parent is strictly higher. From a pit, the walk up the flood's
//!   parents stops at the sill: the first cell after the pit whose parent is
//!   an outlet or strictly lower.
//! - The sill's parent is the pit's target, and the sill's height its spill
//!   height. Water leaving a pit goes to its target.
//! - [`Routing::downstream`] is the receiver, or a pit's target. It is acyclic
//!   and leads every land cell to an outlet.
//!
//! # Derived quantities
//!
//! - [`Routing::order`]: every land cell, each before its downstream cell.
//! - [`Routing::accumulate`]: what flows through each cell.
//! - [`Routing::mouths`] and [`Routing::roots`]: where water ends, by the
//!   downstream links and by the receivers alone.
//! - [`Routing::flooded`]: the lake a pit holds when full to its spill height.
//!
//! # Hollows
//!
//! [`Hollows`] holds the pits' depressions as a forest: which hollows become
//! one body of water when the level rises over the saddle between them.
//!
//! - Leaves are the pits. Saddles join the grounds draining to different pits
//!   in increasing height. At each height, before its saddles, a hollow
//!   whose pit overflows there into ground linked to the sea becomes a root,
//!   by that pit's sill: a lake overflows where its pit's water goes.
//! - A join of hollows meeting through cells at exactly one height is
//!   degenerate: its floor is its top.
//! - [`Hollows::fill`] gives the steady state of standing water for a supply
//!   and a loss per cell: which hollows hold water, to what level, what each
//!   loses and where each overflows ([`Fill`], [`Pool`]).
//! - [`Hollows::exit_sill`] gives the last land cell crossed by a pool's
//!   overflow into the sea, and [`Routing::accumulate_receivers`] passes a
//!   source down the receivers alone, as [`Hollows::fill`] does.
//!
//! The routing is serial and deterministic: no recursion, no unordered maps.
//!
//! Barnes, R., Lehman, C., Mulla, D. (2014). Priority-flood: An optimal
//! depression-filling and watershed-labeling algorithm for digital elevation
//! models. Computers & Geosciences 62, 117–127.

use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

use fms_grid::spherical::arc_length;
use fms_grid::{CellId, SphereMesh};

mod hollows;
pub use hollows::{Fill, Hollow, Hollows, Pool, Way};

/// No cell: the parent of an outlet, the receiver of an outlet or a pit, the
/// rank of an outlet never visited, the pit index of a cell that is no pit.
pub const NONE: CellId = CellId::MAX;

/// The flow routing of one world: the flood, the descent, the pits and the
/// order in which water is passed downstream.
#[derive(Clone, Debug, PartialEq)]
pub struct Routing {
    /// The outlet mask as used, the lone outlet included.
    pub outlet: Vec<bool>,
    /// The cell made the one outlet when the mask held none.
    pub lone_outlet: Option<CellId>,
    /// The flood's parent of each land cell; [`NONE`] for outlets.
    pub parent: Vec<CellId>,
    /// Each cell's place in the flood's pop order, the seeds first; [`NONE`]
    /// for outlets never visited.
    pub rank: Vec<u32>,
    /// The filled surface (m): the lowest level a cell must be raised to for
    /// its water to reach an outlet; `−∞` at outlets.
    pub level: Vec<f64>,
    /// Each land cell's receiver on the real heights; [`NONE`] for outlets and
    /// pits.
    pub receiver: Vec<CellId>,
    /// The pits, in rank order of their cells.
    pub pits: Vec<Pit>,
    /// Each cell's index into [`Routing::pits`]; [`NONE`] where the cell is no
    /// pit.
    pub pit_at: Vec<u32>,
    /// Every land cell once, each before its downstream cell.
    pub order: Vec<CellId>,
}

/// A land cell with no receiver, and where its water overflows.
#[derive(Clone, Debug, PartialEq)]
pub struct Pit {
    /// The pit's cell.
    pub cell: CellId,
    /// The first cell up the flood's parents from the pit whose parent is an
    /// outlet or strictly lower.
    pub sill: CellId,
    /// The sill's height (m).
    pub spill_height: f64,
    /// The sill's parent: where the pit's water goes.
    pub target: CellId,
    /// The cells from the pit up the parents to the sill, then the target.
    pub path: Vec<CellId>,
}

/// The cells a pit floods when full to its spill height.
#[derive(Clone, Debug, PartialEq)]
pub struct Lake {
    /// The flooded cells, in breadth-first order from the pit.
    pub cells: Vec<CellId>,
    /// Their summed area, in the units of the areas given.
    pub area: f64,
    /// The water they hold up to the spill height: area times metres.
    pub volume: f64,
}

/// An entry of the flood's queue: a min-queue on (height, sequence number).
struct Entry {
    height: f64,
    seq: u64,
    cell: CellId,
}

impl Ord for Entry {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reversed, so that `BinaryHeap` (a max-heap) pops the least.
        other
            .height
            .total_cmp(&self.height)
            .then(other.seq.cmp(&self.seq))
    }
}

impl PartialOrd for Entry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Entry {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Entry {}

impl Routing {
    /// Route a world: `heights` (m) and `outlet` hold one value per cell of
    /// `mesh`.
    ///
    /// # Panics
    /// If `heights` or `outlet` do not have one value per cell, if a land
    /// height is not finite, or if some land cell cannot reach an outlet
    /// through the mesh.
    pub fn new(mesh: &SphereMesh, heights: &[f64], outlet: &[bool]) -> Self {
        let n = mesh.n_cells();
        assert_eq!(heights.len(), n, "one height per cell");
        assert_eq!(outlet.len(), n, "one outlet flag per cell");
        assert!(
            u32::try_from(n).is_ok_and(|n| n < NONE),
            "too many cells for u32 indices"
        );

        let mut outlet = outlet.to_vec();
        // A private copy: `-0.0` becomes `0.0`; outlets are never read.
        let mut h = vec![f64::NEG_INFINITY; n];
        for c in 0..n {
            if !outlet[c] {
                assert!(
                    heights[c].is_finite(),
                    "land cell {c} has a height that is not finite: {}",
                    heights[c]
                );
                h[c] = heights[c] + 0.0;
            }
        }

        let mut lone_outlet = None;
        if n > 0 && !outlet.iter().any(|&o| o) {
            let mut lowest = 0;
            for c in 1..n {
                if h[c] < h[lowest] {
                    lowest = c;
                }
            }
            outlet[lowest] = true;
            h[lowest] = f64::NEG_INFINITY;
            lone_outlet = Some(lowest as CellId);
        }

        let (parent, rank, level) = flood(mesh, &h, &outlet);
        let (receiver, pit_cells) = descend(mesh, &h, &outlet, &parent, &rank);

        let mut pit_at = vec![NONE; n];
        let mut pits = Vec::with_capacity(pit_cells.len());
        for (i, &p) in pit_cells.iter().enumerate() {
            pit_at[p as usize] = i as u32;
            pits.push(overflow(&h, &outlet, &parent, p));
        }

        let mut routing = Routing {
            outlet,
            lone_outlet,
            parent,
            rank,
            level,
            receiver,
            pits,
            pit_at,
            order: Vec::new(),
        };
        routing.order = routing.topological_order();
        routing
    }

    /// Where a cell's water goes next: its receiver, or for a pit its target;
    /// `None` for outlets.
    pub fn downstream(&self, cell: CellId) -> Option<CellId> {
        let c = cell as usize;
        if self.outlet[c] {
            None
        } else if self.pit_at[c] != NONE {
            Some(self.pits[self.pit_at[c] as usize].target)
        } else {
            Some(self.receiver[c])
        }
    }

    /// What flows through each cell, for a source per cell.
    ///
    /// A land cell holds its source plus everything that drains into it,
    /// through receivers and pit targets, summed in [`Routing::order`]. An
    /// outlet holds what arrives from land, its own source ignored. So the sum
    /// of the land's sources equals the sum over outlets.
    ///
    /// # Panics
    /// If `source` does not have one value per cell.
    pub fn accumulate(&self, source: &[f64]) -> Vec<f64> {
        let n = self.outlet.len();
        assert_eq!(source.len(), n, "one source per cell");
        let mut acc: Vec<f64> = (0..n)
            .map(|c| if self.outlet[c] { 0.0 } else { source[c] })
            .collect();
        for &c in &self.order {
            let d = self.downstream_land(c) as usize;
            acc[d] += acc[c as usize];
        }
        acc
    }

    /// For each land cell, the outlet its water finally reaches by
    /// [`Routing::downstream`]; an outlet maps to itself.
    pub fn mouths(&self) -> Vec<CellId> {
        let mut mouth: Vec<CellId> = (0..self.outlet.len() as CellId).collect();
        for &c in self.order.iter().rev() {
            let d = self.downstream_land(c);
            mouth[c as usize] = if self.outlet[d as usize] {
                d
            } else {
                mouth[d as usize]
            };
        }
        mouth
    }

    /// For each land cell, the root of its receiver tree: a pit's cell or an
    /// outlet; an outlet maps to itself.
    pub fn roots(&self) -> Vec<CellId> {
        let mut root: Vec<CellId> = (0..self.outlet.len() as CellId).collect();
        for &c in self.order.iter().rev() {
            let r = self.receiver[c as usize];
            root[c as usize] = if r == NONE {
                c
            } else if self.outlet[r as usize] {
                r
            } else {
                root[r as usize]
            };
        }
        root
    }

    /// The lake pit number `pit` holds when full to its spill height.
    ///
    /// Its cells are the land cells reached from the pit's cell through land
    /// cells strictly below the spill height, breadth-first with neighbours in
    /// the mesh's order. `area = Σ areas` and
    /// `volume = Σ areas × (spill height − height)`, summed in that order.
    ///
    /// # Panics
    /// If `pit` is out of range, or `heights` or `areas` do not have one value
    /// per cell.
    pub fn flooded(&self, pit: usize, mesh: &SphereMesh, heights: &[f64], areas: &[f64]) -> Lake {
        let n = self.outlet.len();
        assert_eq!(mesh.n_cells(), n, "the mesh routed");
        assert_eq!(heights.len(), n, "one height per cell");
        assert_eq!(areas.len(), n, "one area per cell");
        let p = &self.pits[pit];
        let spill = p.spill_height;
        let wet = |c: CellId| !self.outlet[c as usize] && heights[c as usize] + 0.0 < spill;

        let mut seen = vec![false; n];
        let mut cells = vec![p.cell];
        seen[p.cell as usize] = true;
        let mut next = 0;
        while next < cells.len() {
            let c = cells[next];
            next += 1;
            for &m in mesh.cell_neighbors(c) {
                if !seen[m as usize] && wet(m) {
                    seen[m as usize] = true;
                    cells.push(m);
                }
            }
        }

        let mut area = 0.0;
        let mut volume = 0.0;
        for &c in &cells {
            let a = areas[c as usize];
            area += a;
            volume += a * (spill - (heights[c as usize] + 0.0));
        }
        Lake {
            cells,
            area,
            volume,
        }
    }

    /// [`Routing::downstream`] of a land cell.
    fn downstream_land(&self, cell: CellId) -> CellId {
        let c = cell as usize;
        if self.pit_at[c] != NONE {
            self.pits[self.pit_at[c] as usize].target
        } else {
            self.receiver[c]
        }
    }

    /// Kahn's algorithm on the downstream links, with a FIFO queue seeded
    /// with the land cells nothing drains into, in increasing index.
    fn topological_order(&self) -> Vec<CellId> {
        let n = self.outlet.len();
        let mut indegree = vec![0u32; n];
        let mut n_land = 0;
        for c in 0..n {
            if !self.outlet[c] {
                n_land += 1;
                let d = self.downstream_land(c as CellId) as usize;
                if !self.outlet[d] {
                    indegree[d] += 1;
                }
            }
        }
        let mut queue: VecDeque<CellId> = (0..n as CellId)
            .filter(|&c| !self.outlet[c as usize] && indegree[c as usize] == 0)
            .collect();
        let mut order = Vec::with_capacity(n_land);
        while let Some(c) = queue.pop_front() {
            order.push(c);
            let d = self.downstream_land(c) as usize;
            if !self.outlet[d] {
                indegree[d] -= 1;
                if indegree[d] == 0 {
                    queue.push_back(d as CellId);
                }
            }
        }
        assert_eq!(order.len(), n_land, "the downstream links hold a cycle");
        order
    }
}

/// The flood: parents, ranks and the filled surface.
fn flood(mesh: &SphereMesh, h: &[f64], outlet: &[bool]) -> (Vec<CellId>, Vec<u32>, Vec<f64>) {
    let n = h.len();
    let mut parent = vec![NONE; n];
    let mut rank = vec![NONE; n];
    let mut level = vec![f64::NEG_INFINITY; n];
    // Outlets are closed from the start: they are never pushed.
    let mut closed = outlet.to_vec();
    let mut open = BinaryHeap::new();
    let mut seq: u64 = 0;
    let mut next_rank: u32 = 0;

    let mut visit = |c: CellId,
                     closed: &mut Vec<bool>,
                     open: &mut BinaryHeap<Entry>,
                     parent: &mut Vec<CellId>,
                     rank: &mut Vec<u32>,
                     level: &mut Vec<f64>| {
        rank[c as usize] = next_rank;
        next_rank += 1;
        let base = level[c as usize];
        for &m in mesh.cell_neighbors(c) {
            let mi = m as usize;
            if closed[mi] {
                continue;
            }
            parent[mi] = c;
            closed[mi] = true;
            level[mi] = h[mi].max(base);
            open.push(Entry {
                height: h[mi],
                seq,
                cell: m,
            });
            seq += 1;
        }
    };

    // The seeds: outlets with a land neighbour, in increasing index, all
    // before any land cell.
    for c in 0..n {
        if outlet[c]
            && mesh
                .cell_neighbors(c as CellId)
                .iter()
                .any(|&m| !outlet[m as usize])
        {
            visit(
                c as CellId,
                &mut closed,
                &mut open,
                &mut parent,
                &mut rank,
                &mut level,
            );
        }
    }
    while let Some(e) = open.pop() {
        visit(
            e.cell,
            &mut closed,
            &mut open,
            &mut parent,
            &mut rank,
            &mut level,
        );
    }
    if let Some(c) = (0..n).find(|&c| !closed[c]) {
        panic!("land cell {c} cannot reach an outlet through the mesh");
    }
    (parent, rank, level)
}

/// One receiver per land cell, on the real heights, and the pits in rank
/// order of their cells.
fn descend(
    mesh: &SphereMesh,
    h: &[f64],
    outlet: &[bool],
    parent: &[CellId],
    rank: &[u32],
) -> (Vec<CellId>, Vec<CellId>) {
    let n = h.len();
    let centers = mesh.cell_centers();
    let mut receiver = vec![NONE; n];
    for c in 0..n {
        if outlet[c] {
            continue;
        }
        let neighbors = mesh.cell_neighbors(c as CellId);
        // 1. The coast wins: the parent is the lowest-index outlet neighbour.
        if neighbors.iter().any(|&m| outlet[m as usize]) {
            receiver[c] = parent[c];
            continue;
        }
        // 2. The steepest lower neighbour; exactly equal slopes by rank.
        let mut best = NONE;
        let mut best_slope = 0.0;
        for &m in neighbors {
            let mi = m as usize;
            if h[mi] < h[c] {
                let slope = (h[c] - h[mi]) / arc_length(centers[c], centers[mi]);
                if best == NONE
                    || slope > best_slope
                    || (slope == best_slope && rank[mi] < rank[best as usize])
                {
                    best = m;
                    best_slope = slope;
                }
            }
        }
        receiver[c] = best;
    }

    // The land cells in rank order.
    let mut by_rank = vec![NONE; n];
    for c in 0..n {
        if !outlet[c] {
            by_rank[rank[c] as usize] = c as CellId;
        }
    }
    by_rank.retain(|&c| c != NONE);

    // 3. Plateaus with exits: a breadth-first search inside each plateau from
    // its exits in increasing rank. Plateaus are disjoint, so one FIFO queue
    // seeded with every exit in rank order keeps each plateau's own order.
    let mut reached: Vec<bool> = (0..n).map(|c| outlet[c] || receiver[c] != NONE).collect();
    let mut queue = VecDeque::new();
    for &c in &by_rank {
        if receiver[c as usize] != NONE {
            queue.push_back(c);
        }
    }
    spread(mesh, h, &mut queue, &mut reached, &mut receiver);

    // 4. Floors, plateaus with no exit: one pit each, the floor's cell of
    // lowest rank, which the rest of the floor drains to.
    let mut pits = Vec::new();
    for &c in &by_rank {
        if !reached[c as usize] {
            reached[c as usize] = true;
            pits.push(c);
            queue.push_back(c);
            spread(mesh, h, &mut queue, &mut reached, &mut receiver);
        }
    }
    (receiver, pits)
}

/// Breadth-first search across plateaus: each cell not yet reached, of
/// exactly the height of the cell that first reaches it, drains to that cell.
fn spread(
    mesh: &SphereMesh,
    h: &[f64],
    queue: &mut VecDeque<CellId>,
    reached: &mut [bool],
    receiver: &mut [CellId],
) {
    while let Some(c) = queue.pop_front() {
        for &m in mesh.cell_neighbors(c) {
            let mi = m as usize;
            if !reached[mi] && h[mi] == h[c as usize] {
                reached[mi] = true;
                receiver[mi] = c;
                queue.push_back(m);
            }
        }
    }
}

/// Where a pit overflows: up the flood's parents to the sill.
fn overflow(h: &[f64], outlet: &[bool], parent: &[CellId], pit: CellId) -> Pit {
    let mut path = vec![pit];
    let mut cell = parent[pit as usize];
    loop {
        path.push(cell);
        let up = parent[cell as usize];
        if outlet[up as usize] || h[up as usize] < h[cell as usize] {
            path.push(up);
            return Pit {
                cell: pit,
                sill: cell,
                spill_height: h[cell as usize],
                target: up,
                path,
            };
        }
        cell = up;
    }
}

#[cfg(test)]
pub(crate) mod tests;
