//! Hollows that join: the depressions of a [`Routing`] as a hierarchy, and the
//! standing water they hold in a steady state.

use fms_grid::{CellId, SphereMesh};

use crate::{NONE, Routing};

/// How a hollow's overflow leaves it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Way {
    /// Into its sibling, across the saddle that joins them: the entry is the
    /// saddle's cell on the sibling's side.
    Join,
    /// A root's, by its pit's sill: the entry is the target of the
    /// lowest-index pit of the root whose spill height is the root's top and
    /// whose target lies in ground already linked to the sea.
    Sill,
    /// A root's, across the saddle: the entry is the saddle's cell on the
    /// side already linked to the sea. The fallback of the saddles' loop,
    /// which no world has been found to reach.
    Saddle,
}

/// One node of the hierarchy: a pit's hollow (a leaf), or two hollows that
/// become one body of water above the saddle between them (a join).
#[derive(Clone, Debug, PartialEq)]
pub struct Hollow {
    /// The join this hollow is part of; [`NONE`] for a root.
    pub parent: u32,
    /// A join's two hollows: first the one on the side of the joining
    /// saddle's cell of lower rank. `None` for a leaf.
    pub children: Option<[u32; 2]>,
    /// A leaf's pit, an index into [`Routing::pits`]; [`NONE`] for a join.
    pub pit: u32,
    /// The lowest level of the hollow's own range (m): a leaf's pit height, a
    /// join's children's top.
    pub floor: f64,
    /// The level at which the hollow is full and overflows (m).
    pub top: f64,
    /// The saddle that set the top: two neighbouring land cells. For a join's
    /// child, the one on this hollow's side first. For a root, on its pit's
    /// exit path, the last cell in its own ground and the next cell, which
    /// lies in ground linked to the sea before it.
    pub saddle: [CellId; 2],
    /// How the overflow leaves.
    pub way: Way,
    /// The cell the overflow enters. It may be an outlet.
    pub entry: CellId,
    /// The hollow's own cells, in increasing (height, rank).
    pub cells: Vec<CellId>,
}

impl Hollow {
    /// A join whose floor is its top: several hollows that meet through
    /// cells at exactly one height. It has no own cells.
    pub fn is_degenerate(&self) -> bool {
        self.children.is_some() && self.floor == self.top
    }
}

/// The hollows of one world, as a forest.
#[derive(Clone, Debug, PartialEq)]
pub struct Hollows {
    /// Leaves first, in the pits' order, then joins in the order made. A
    /// child's index is lower than its parent's.
    pub hollows: Vec<Hollow>,
    /// The roots of the forest, in the order they were linked to the sea.
    pub roots: Vec<u32>,
    /// Each cell's hollow, the one it is an own cell of; [`NONE`] for a cell
    /// in no hollow.
    pub cell_hollow: Vec<u32>,
}

/// A body of standing water in the steady state.
#[derive(Clone, Debug, PartialEq)]
pub struct Pool {
    /// The hollow it fills: an index into [`Hollows::hollows`].
    pub hollow: u32,
    /// The water level (m).
    pub level: f64,
    /// Whether the hollow is full to its top.
    pub full: bool,
    /// Its wet cells: each descendant hollow's own cells, children before
    /// parents and the first child before the second, then the hollow's own
    /// wet cells in their order. When not full, the last is the marginal
    /// cell.
    pub cells: Vec<CellId>,
    /// `Σ wet × area`, in the units of the areas given.
    pub area: f64,
    /// `Σ wet × area × (level − height)`: area times metres.
    pub volume: f64,
    /// Everything that reaches its pits.
    pub inflow: f64,
    /// What its wet cells lose: the capacity when full, else the inflow.
    pub loss: f64,
    /// `inflow − loss` when full, else 0.
    pub outflow: f64,
    /// The cell its outflow enters (it may be an outlet); [`NONE`] when not
    /// full.
    pub into: CellId,
}

/// The steady state of standing water for a supply and a loss per cell.
#[derive(Clone, Debug, PartialEq)]
pub struct Fill {
    /// The pools, in increasing hollow index.
    pub pools: Vec<Pool>,
    /// Each cell's pool, an index into [`Fill::pools`], where its wet
    /// fraction is above 0; [`NONE`] elsewhere.
    pub pool_at: Vec<u32>,
    /// Each cell's wet fraction, 0 to 1.
    pub wet: Vec<f64>,
    /// What flows through each cell: the supply and the full pools' outflows
    /// passed down the receivers alone. An outlet holds what arrives.
    pub flow: Vec<f64>,
}

/// How [`Hollows::build`] made its roots.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RootCounts {
    /// Roots made by a pit's exit after waiting for another hollow.
    pub(crate) waited: usize,
    /// Roots made by a pit's exit among hollows each waiting for another.
    pub(crate) forced: usize,
    /// Roots made in the saddles' loop.
    pub(crate) by_saddle: usize,
}

/// A disjoint-set forest, with path halving and union by size.
struct Sets {
    up: Vec<u32>,
    size: Vec<u32>,
}

impl Sets {
    fn new(n: usize) -> Self {
        Sets {
            up: (0..n as u32).collect(),
            size: vec![1; n],
        }
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.up[x as usize] != x {
            let g = self.up[self.up[x as usize] as usize];
            self.up[x as usize] = g;
            x = g;
        }
        x
    }

    /// Unite two sets by their representatives; returns the new
    /// representative.
    fn unite(&mut self, a: u32, b: u32) -> u32 {
        let (big, small) = if self.size[a as usize] >= self.size[b as usize] {
            (a, b)
        } else {
            (b, a)
        };
        self.up[small as usize] = big;
        self.size[big as usize] += self.size[small as usize];
        big
    }
}

/// A saddle between two neighbouring land cells of different labels.
struct Edge {
    weight: f64,
    low_rank: u32,
    high_rank: u32,
    a: CellId,
    b: CellId,
}

/// A step of the settling, on an explicit stack.
enum Task {
    /// A hollow whose water is known and whose parent holds nothing in its
    /// own range.
    Settle(u32),
    /// A full hollow whose overflow enters the given cell.
    Full(u32, CellId),
}

impl Hollows {
    /// The hollows of a routed world: `mesh` and `heights` (m) are those it
    /// was routed on.
    ///
    /// - A land cell's label is the pit at the root of its receiver tree, or
    ///   the sea when that root is an outlet.
    /// - Every two neighbouring land cells of different labels form a saddle
    ///   whose weight is the higher of their heights. The heights are walked
    ///   in increasing order; at each, first the pits' exits whose spill
    ///   height it is, in increasing pit index, then the saddles of that
    ///   weight in increasing (lower rank, higher rank), each joining two
    ///   sets of labels (Kruskal's algorithm).
    /// - A pit's exit: if the pit's set is not yet linked to the sea and its
    ///   target lies in linked ground, take the first pair of the pit's path
    ///   (pit to sill, then target) that leaves the set's ground. If its
    ///   second cell lies in linked ground, the set becomes a root by the
    ///   pit's sill ([`Way::Sill`]): its top the spill height, its entry the
    ///   target, its saddle that pair. If not, the path first crosses another
    ///   hollow of that height, which shares the sill: the pit waits for it.
    ///   The waiting pits are taken again, in pit index, while a pass links
    ///   one. (Hollows each waiting for another, which no world has been
    ///   found to give, become roots by the first pair whose second cell lies
    ///   in linked ground.)
    /// - A set is linked by its pit's exit before any saddle of that height,
    ///   so a lake overflows where its pit's water goes: the flood reaches a
    ///   pit's whole hollow below its spill height before its sill, and its
    ///   target before both, so the target's ground is linked first.
    /// - Two sets not yet linked to the sea become a join; both their nodes
    ///   take the weight as their top, and each overflows into the saddle's
    ///   cell on the other's side.
    /// - A set meeting the sea's set across a saddle becomes a root, its top
    ///   the weight. Its overflow enters the target of a pit whose sill is
    ///   the saddle's higher cell, when that target lies in ground already
    ///   linked; otherwise the saddle's cell on the linked side. No world has
    ///   been found to reach this fallback.
    /// - A land cell draining to a pit is an own cell of the first hollow up
    ///   from that pit's leaf whose top is above it; else of none.
    ///
    /// Barnes, R., Callaghan, K. L., Wickert, A. D. (2020). Computing water
    /// flow through complex landscapes, part 2: finding hierarchies in
    /// depressions and morphological segmentations. Earth Surface Dynamics
    /// 8, 431–445.
    ///
    /// # Panics
    /// If `mesh` or `heights` do not have one cell or value per routed cell,
    /// if a land height is not finite, if a pit's spill height is not its
    /// sill's height, or if a pit's path leaves its hollow's ground into an
    /// outlet.
    pub fn new(mesh: &SphereMesh, routing: &Routing, heights: &[f64]) -> Self {
        Self::build(mesh, routing, heights).0
    }

    /// [`Hollows::new`], and how its roots were made.
    pub(crate) fn build(
        mesh: &SphereMesh,
        routing: &Routing,
        heights: &[f64],
    ) -> (Self, RootCounts) {
        let n = routing.outlet.len();
        assert_eq!(mesh.n_cells(), n, "the mesh routed");
        assert_eq!(heights.len(), n, "one height per cell");
        let h = land_heights(routing, heights);
        let pits = &routing.pits;
        let np = pits.len();
        for (i, p) in pits.iter().enumerate() {
            assert_eq!(
                p.spill_height.to_bits(),
                h[p.sill as usize].to_bits(),
                "pit {i}: the spill height is not the sill's height, so the heights are not the ones routed"
            );
        }
        let roots = routing.roots();
        let sea = np as u32;
        let label = |c: CellId| -> u32 {
            let r = roots[c as usize] as usize;
            if routing.outlet[r] {
                sea
            } else {
                routing.pit_at[r]
            }
        };

        // The saddles, in increasing (weight, lower rank, higher rank).
        let mut edges = Vec::new();
        for a in 0..n as CellId {
            if routing.outlet[a as usize] {
                continue;
            }
            let la = label(a);
            for &b in mesh.cell_neighbors(a) {
                if b < a || routing.outlet[b as usize] || label(b) == la {
                    continue;
                }
                let (ra, rb) = (routing.rank[a as usize], routing.rank[b as usize]);
                edges.push(Edge {
                    weight: h[a as usize].max(h[b as usize]),
                    low_rank: ra.min(rb),
                    high_rank: ra.max(rb),
                    a,
                    b,
                });
            }
        }
        edges.sort_unstable_by(|x, y| {
            x.weight
                .total_cmp(&y.weight)
                .then(x.low_rank.cmp(&y.low_rank))
                .then(x.high_rank.cmp(&y.high_rank))
        });

        // The pits by sill cell.
        let mut by_sill: Vec<(CellId, u32)> = pits
            .iter()
            .enumerate()
            .map(|(i, p)| (p.sill, i as u32))
            .collect();
        by_sill.sort_unstable();

        let mut hollows: Vec<Hollow> = pits
            .iter()
            .enumerate()
            .map(|(i, p)| Hollow {
                parent: NONE,
                children: None,
                pit: i as u32,
                floor: h[p.cell as usize],
                top: f64::NAN,
                saddle: [NONE, NONE],
                way: Way::Join,
                entry: NONE,
                cells: Vec::new(),
            })
            .collect();

        // The pits' exits, in increasing (spill height, pit index).
        let mut exits: Vec<u32> = (0..np as u32).collect();
        exits.sort_by(|&a, &b| {
            pits[a as usize]
                .spill_height
                .total_cmp(&pits[b as usize].spill_height)
                .then(a.cmp(&b))
        });

        let mut sets = Sets::new(np + 1);
        // Per set representative: its current node, and whether it is linked
        // to the sea.
        let mut node: Vec<u32> = (0..=np as u32).collect();
        let mut linked = vec![false; np + 1];
        linked[sea as usize] = true;
        let mut linked_roots = Vec::new();
        let mut by_saddle = 0;
        let mut waited = 0;
        let mut forced = 0;
        // The pits' exits at one height: a set not yet linked whose pit
        // overflows into linked ground becomes a root by that pit's sill,
        // its saddle the first pair of the pit's path that leaves its ground.
        // Where that pair crosses into ground of another hollow not yet
        // linked, the pit waits for it, and the waiting pits are taken again
        // while a pass links one.
        let mut next_exit = 0;
        let mut take_exits = |below: Option<f64>,
                              sets: &mut Sets,
                              linked: &mut Vec<bool>,
                              linked_roots: &mut Vec<u32>,
                              hollows: &mut Vec<Hollow>,
                              node: &Vec<u32>| {
            while next_exit < exits.len() {
                let w = pits[exits[next_exit] as usize].spill_height;
                if below.is_some_and(|b| w > b) {
                    break;
                }
                let mut pending = Vec::new();
                while next_exit < exits.len() && pits[exits[next_exit] as usize].spill_height == w {
                    pending.push(exits[next_exit]);
                    next_exit += 1;
                }
                let mut first_pass = true;
                loop {
                    let mut deferred = Vec::new();
                    let mut made = 0;
                    for &i in &pending {
                        let p = &pits[i as usize];
                        let set = sets.find(i);
                        let t = sets.find(label(p.target));
                        if linked[set as usize] || !linked[t as usize] {
                            continue;
                        }
                        let crossing = p
                            .path
                            .windows(2)
                            .find(|c| {
                                sets.find(label(c[0])) == set && sets.find(label(c[1])) != set
                            })
                            .unwrap_or_else(|| {
                                panic!("pit {i}: its path never leaves its hollow's ground")
                            });
                        let (x, y) = (crossing[0], crossing[1]);
                        if !linked[sets.find(label(y)) as usize] {
                            deferred.push(i);
                            continue;
                        }
                        assert!(
                            !routing.outlet[y as usize],
                            "pit {i}: its path leaves its hollow's ground into an outlet, {y}"
                        );
                        let root = node[set as usize];
                        let hx = &mut hollows[root as usize];
                        hx.top = w;
                        hx.saddle = [x, y];
                        hx.way = Way::Sill;
                        hx.entry = p.target;
                        let s = sets.unite(set, t);
                        linked[s as usize] = true;
                        linked_roots.push(root);
                        made += 1;
                        if !first_pass {
                            waited += 1;
                        }
                    }
                    if deferred.is_empty() {
                        break;
                    }
                    if made == 0 {
                        // Hollows each waiting for another: each becomes a
                        // root by the first pair of its path whose far cell
                        // lies in linked ground.
                        for &i in &deferred {
                            let p = &pits[i as usize];
                            let set = sets.find(i);
                            let t = sets.find(label(p.target));
                            if linked[set as usize] || !linked[t as usize] {
                                continue;
                            }
                            let crossing = p
                                .path
                                .windows(2)
                                .find(|c| linked[sets.find(label(c[1])) as usize])
                                .expect("the target lies in linked ground");
                            let root = node[set as usize];
                            let hx = &mut hollows[root as usize];
                            hx.top = w;
                            hx.saddle = [crossing[0], crossing[1]];
                            hx.way = Way::Sill;
                            hx.entry = p.target;
                            let s = sets.unite(set, t);
                            linked[s as usize] = true;
                            linked_roots.push(root);
                            forced += 1;
                        }
                        break;
                    }
                    pending = deferred;
                    first_pass = false;
                }
            }
        };
        for e in &edges {
            take_exits(
                Some(e.weight),
                &mut sets,
                &mut linked,
                &mut linked_roots,
                &mut hollows,
                &node,
            );
            let (sa, sb) = (sets.find(label(e.a)), sets.find(label(e.b)));
            if sa == sb || (linked[sa as usize] && linked[sb as usize]) {
                continue;
            }
            let w = e.weight;
            if linked[sa as usize] || linked[sb as usize] {
                // A root.
                let (free, set, other) = if linked[sb as usize] {
                    (e.a, sa, e.b)
                } else {
                    (e.b, sb, e.a)
                };
                let x = node[set as usize];
                let mut by_pit = None;
                for s in [e.a, e.b] {
                    if h[s as usize] != w {
                        continue;
                    }
                    let from = by_sill.partition_point(|&(c, _)| c < s);
                    for &(c, i) in &by_sill[from..] {
                        if c != s {
                            break;
                        }
                        if sets.find(i) != set {
                            continue;
                        }
                        let t = sets.find(label(pits[i as usize].target));
                        if linked[t as usize] && by_pit.is_none_or(|j| i < j) {
                            by_pit = Some(i);
                        }
                    }
                }
                let hx = &mut hollows[x as usize];
                hx.top = w;
                hx.saddle = [free, other];
                (hx.way, hx.entry) = match by_pit {
                    Some(i) => (Way::Sill, pits[i as usize].target),
                    None => (Way::Saddle, other),
                };
                let s = sets.unite(sa, sb);
                linked[s as usize] = true;
                linked_roots.push(x);
                by_saddle += 1;
            } else {
                // A join; the first child on the side of the lower rank.
                let a_first = routing.rank[e.a as usize] < routing.rank[e.b as usize];
                let (c0, c1) = if a_first { (e.a, e.b) } else { (e.b, e.a) };
                let (s0, s1) = if a_first { (sa, sb) } else { (sb, sa) };
                let (x0, x1) = (node[s0 as usize], node[s1 as usize]);
                let joined = hollows.len() as u32;
                for (x, own, other) in [(x0, c0, c1), (x1, c1, c0)] {
                    let hx = &mut hollows[x as usize];
                    hx.parent = joined;
                    hx.top = w;
                    hx.saddle = [own, other];
                    hx.way = Way::Join;
                    hx.entry = other;
                }
                hollows.push(Hollow {
                    parent: NONE,
                    children: Some([x0, x1]),
                    pit: NONE,
                    floor: w,
                    top: f64::NAN,
                    saddle: [NONE, NONE],
                    way: Way::Join,
                    entry: NONE,
                    cells: Vec::new(),
                });
                let s = sets.unite(sa, sb);
                node[s as usize] = joined;
            }
        }
        take_exits(
            None,
            &mut sets,
            &mut linked,
            &mut linked_roots,
            &mut hollows,
            &node,
        );
        assert!(
            hollows.iter().all(|x| !x.top.is_nan()),
            "a hollow was never linked to the sea"
        );

        // Own cells. Taken in increasing (height, rank), each leaf's walk up
        // only climbs.
        let mut land: Vec<CellId> = (0..n as CellId)
            .filter(|&c| !routing.outlet[c as usize] && label(c) != sea)
            .collect();
        land.sort_unstable_by(|&a, &b| {
            h[a as usize]
                .total_cmp(&h[b as usize])
                .then(routing.rank[a as usize].cmp(&routing.rank[b as usize]))
        });
        let mut at: Vec<u32> = (0..np as u32).collect();
        let mut cell_hollow = vec![NONE; n];
        for &c in &land {
            let leaf = label(c) as usize;
            let mut k = at[leaf];
            while k != NONE && h[c as usize] >= hollows[k as usize].top {
                k = hollows[k as usize].parent;
            }
            at[leaf] = k;
            if k != NONE {
                cell_hollow[c as usize] = k;
                hollows[k as usize].cells.push(c);
            }
        }

        (
            Hollows {
                hollows,
                roots: linked_roots,
                cell_hollow,
            },
            RootCounts {
                by_saddle,
                waited,
                forced,
            },
        )
    }

    /// The hollows of a subtree, each after its children: the first child's
    /// subtree, then the second's, then the hollow.
    pub fn post_order(&self, hollow: u32) -> Vec<u32> {
        let mut out = Vec::new();
        let mut stack = vec![(hollow, false)];
        while let Some((x, expanded)) = stack.pop() {
            match self.hollows[x as usize].children {
                Some([a, b]) if !expanded => {
                    stack.push((x, true));
                    stack.push((b, false));
                    stack.push((a, false));
                }
                _ => out.push(x),
            }
        }
        out
    }

    /// The steady state of standing water.
    ///
    /// `supply` is what a land cell yields while dry and `loss` what is lost
    /// of the supply while it is under water, in one unit (m³/s, say); both
    /// are ignored at outlets. `areas` are the cells' areas. `routing` and
    /// `heights` are those this forest was built from.
    ///
    /// - A level covers the cells strictly below it. A hollow's capacity is
    ///   its loss when full: its own cells' losses, then its children's
    ///   capacities.
    /// - A hollow's water is what reaches its pits down the receivers alone,
    ///   plus the overflows that enter its ground. It is full when its water
    ///   is above 0 and at least its capacity, and then overflows the rest.
    /// - At a join that is not full, a full child overflows into the other;
    ///   two full children fill the join's own range.
    /// - A full hollow is one pool at its top, unless it is a degenerate
    ///   join. Then a child full on its own while the other is not overflows
    ///   into the other, and the children full at the end overflow where the
    ///   join would.
    /// - A pool that is not full spends its water on its own cells in their
    ///   order. The cell that spends the last of it is wet in part, and its
    ///   height is the level.
    /// - Trees are settled in the reverse of the order they were linked to
    ///   the sea, so a tree's overflow reaches the tree it enters first.
    ///
    /// The land's supply equals the pools' losses plus what reaches the
    /// outlets.
    ///
    /// # Panics
    /// If a slice does not have one value per cell, or on a land cell a supply
    /// or loss is negative or not finite, or an area is not above 0 and
    /// finite.
    pub fn fill(
        &self,
        routing: &Routing,
        heights: &[f64],
        areas: &[f64],
        supply: &[f64],
        loss: &[f64],
    ) -> Fill {
        let n = routing.outlet.len();
        assert_eq!(heights.len(), n, "one height per cell");
        assert_eq!(areas.len(), n, "one area per cell");
        assert_eq!(supply.len(), n, "one supply per cell");
        assert_eq!(loss.len(), n, "one loss per cell");
        assert_eq!(
            self.cell_hollow.len(),
            n,
            "the routing the hollows came from"
        );
        for c in 0..n {
            if routing.outlet[c] {
                continue;
            }
            assert!(
                supply[c].is_finite() && supply[c] >= 0.0,
                "land cell {c} has a supply that is negative or not finite: {}",
                supply[c]
            );
            assert!(
                loss[c].is_finite() && loss[c] >= 0.0,
                "land cell {c} has a loss that is negative or not finite: {}",
                loss[c]
            );
            assert!(
                areas[c].is_finite() && areas[c] > 0.0,
                "land cell {c} has an area that is not positive and finite: {}",
                areas[c]
            );
        }
        let h = land_heights(routing, heights);
        let roots = routing.roots();
        let hs = &self.hollows;
        let nh = hs.len();
        // The leaf a cell drains to down the receivers; NONE for the sea.
        let leaf_of = |c: CellId| -> u32 {
            let r = roots[c as usize] as usize;
            if routing.outlet[r] {
                NONE
            } else {
                routing.pit_at[r]
            }
        };

        // Capacities: children before parents by index.
        let mut cap = vec![0.0; nh];
        for x in 0..nh {
            let mut own = 0.0;
            for &c in &hs[x].cells {
                own += loss[c as usize];
            }
            cap[x] = match hs[x].children {
                Some([a, b]) => own + cap[a as usize] + cap[b as usize],
                None => own,
            };
        }
        // Each hollow's tree, by its root.
        let mut tree = vec![NONE; nh];
        for x in (0..nh).rev() {
            let p = hs[x].parent;
            tree[x] = if p == NONE {
                x as u32
            } else {
                tree[p as usize]
            };
        }

        // What reaches each pit down the receivers alone.
        let base = down_receivers(routing, supply, &[]);
        let mut water = vec![0.0; nh];
        for (i, p) in routing.pits.iter().enumerate() {
            water[i] = base[p.cell as usize];
        }

        let mut settled = vec![false; nh];
        let mut into = vec![NONE; nh];
        let mut share = vec![0.0; nh];
        let mut partial = vec![false; nh];
        let mut stack = Vec::new();
        let is_full = |x: u32, water: &[f64]| {
            let w = water[x as usize];
            w > 0.0 && w >= cap[x as usize]
        };
        // A full hollow's overflow `e` enters `entry`, inside hollow `to`:
        // it is added to the water of the leaf it drains to and of every
        // hollow up to `to`.
        let overflow = |water: &mut [f64], entry: CellId, to: u32, e: f64| {
            let mut k = leaf_of(entry);
            loop {
                assert!(k != NONE, "cell {entry} does not drain into hollow {to}");
                water[k as usize] += e;
                if k == to {
                    break;
                }
                k = hs[k as usize].parent;
            }
        };
        for &root in self.roots.iter().rev() {
            // The tree's water, bottom-up.
            for x in self.post_order(root) {
                if let Some([a, b]) = hs[x as usize].children {
                    water[x as usize] = water[a as usize] + water[b as usize];
                }
            }
            stack.push(Task::Settle(root));
            while let Some(task) = stack.pop() {
                match task {
                    Task::Settle(x) => {
                        let xi = x as usize;
                        let t = water[xi];
                        if t == 0.0 {
                            continue;
                        }
                        if t >= cap[xi] {
                            stack.push(Task::Full(x, hs[xi].entry));
                            continue;
                        }
                        let Some([a, b]) = hs[xi].children else {
                            partial[xi] = true;
                            share[xi] = t;
                            continue;
                        };
                        let (fa, fb) = (is_full(a, &water), is_full(b, &water));
                        if fa && fb {
                            let own = (water[a as usize] - cap[a as usize])
                                + (water[b as usize] - cap[b as usize]);
                            if own > 0.0 && !hs[xi].is_degenerate() {
                                partial[xi] = true;
                                share[xi] = own;
                            } else {
                                stack.push(Task::Full(b, hs[b as usize].entry));
                                stack.push(Task::Full(a, hs[a as usize].entry));
                            }
                        } else if fa || fb {
                            let (from, to) = if fa { (a, b) } else { (b, a) };
                            let e = water[from as usize] - cap[from as usize];
                            overflow(&mut water, hs[from as usize].entry, to, e);
                            if is_full(to, &water) {
                                let own = water[to as usize] - cap[to as usize];
                                if own > 0.0 && !hs[xi].is_degenerate() {
                                    partial[xi] = true;
                                    share[xi] = own;
                                } else {
                                    stack.push(Task::Full(to, hs[to as usize].entry));
                                    stack.push(Task::Full(from, hs[from as usize].entry));
                                }
                            } else {
                                stack.push(Task::Settle(to));
                                stack.push(Task::Full(from, hs[from as usize].entry));
                            }
                        } else {
                            stack.push(Task::Settle(b));
                            stack.push(Task::Settle(a));
                        }
                    }
                    Task::Full(x, d) => {
                        let xi = x as usize;
                        if !hs[xi].is_degenerate() {
                            into[xi] = d;
                            // An overflow into another tree reaches it before
                            // that tree is settled.
                            let leaf = leaf_of(d);
                            if leaf != NONE && tree[leaf as usize] != root {
                                let other = tree[leaf as usize] as usize;
                                assert!(
                                    !settled[other],
                                    "hollow {x} overflows into tree {other}, already settled"
                                );
                                water[leaf as usize] += water[xi] - cap[xi];
                            }
                            continue;
                        }
                        let [a, b] = hs[xi].children.expect("a degenerate hollow is a join");
                        let (fa, fb) = (is_full(a, &water), is_full(b, &water));
                        if fa && fb {
                            stack.push(Task::Full(b, d));
                            stack.push(Task::Full(a, d));
                        } else if fa || fb {
                            let (from, to) = if fa { (a, b) } else { (b, a) };
                            let e = water[from as usize] - cap[from as usize];
                            overflow(&mut water, hs[from as usize].entry, to, e);
                            if is_full(to, &water) {
                                stack.push(Task::Full(to, d));
                            } else {
                                stack.push(Task::Settle(to));
                            }
                            stack.push(Task::Full(from, hs[from as usize].entry));
                        } else {
                            stack.push(Task::Settle(b));
                            stack.push(Task::Settle(a));
                        }
                    }
                }
            }
            settled[root as usize] = true;
        }

        // The pools.
        let mut pools = Vec::new();
        let mut pool_at = vec![NONE; n];
        let mut wet = vec![0.0; n];
        let mut injected = Vec::new();
        for x in 0..nh {
            let full = into[x] != NONE;
            if !full && !partial[x] {
                continue;
            }
            let hx = &hs[x];
            let index = pools.len() as u32;
            let mut cells = Vec::new();
            let mut mark = |c: CellId, w: f64, cells: &mut Vec<CellId>| {
                cells.push(c);
                wet[c as usize] = w;
                pool_at[c as usize] = index;
            };
            for k in self.post_order(x as u32) {
                if k as usize == x && !full {
                    break;
                }
                for &c in &hs[k as usize].cells {
                    mark(c, 1.0, &mut cells);
                }
            }
            let level = if full {
                hx.top
            } else {
                let w = share[x];
                let mut spent = 0.0;
                let mut level = hx.top;
                for &c in &hx.cells {
                    let l = loss[c as usize];
                    if spent + l < w {
                        spent += l;
                        mark(c, 1.0, &mut cells);
                    } else {
                        mark(c, ((w - spent) / l).min(1.0), &mut cells);
                        level = h[c as usize];
                        break;
                    }
                }
                level
            };
            let (mut area, mut volume) = (0.0, 0.0);
            for &c in &cells {
                let a = wet[c as usize] * areas[c as usize];
                area += a;
                volume += a * (level - h[c as usize]);
            }
            let inflow = water[x];
            let (pool_loss, outflow) = if full {
                let o = inflow - cap[x];
                injected.push((into[x], o));
                (cap[x], o)
            } else {
                (inflow, 0.0)
            };
            pools.push(Pool {
                hollow: x as u32,
                level,
                full,
                cells,
                area,
                volume,
                inflow,
                loss: pool_loss,
                outflow,
                into: into[x],
            });
        }

        let flow = down_receivers(routing, supply, &injected);
        Fill {
            pools,
            pool_at,
            wet,
            flow,
        }
    }
}

impl Hollows {
    /// Where the overflow of a full pool on `hollow` that enters `into`, an
    /// outlet, leaves the land: its exit sill, the last land cell its water
    /// crosses.
    ///
    /// - Up from `hollow` (itself included), the first hollow whose entry is
    ///   `into`: a root that overflows by a pit's sill ([`Way::Sill`]).
    /// - Among the pits of the leaves under it, the lowest index whose spill
    ///   height is that hollow's top and whose target is `into`: its sill.
    ///
    /// `None` if no hollow up from `hollow` enters `into`, or no such pit
    /// exists.
    ///
    /// # Panics
    /// If `hollow` is out of range.
    pub fn exit_sill(&self, routing: &Routing, hollow: u32, into: CellId) -> Option<CellId> {
        let mut x = hollow;
        while self.hollows[x as usize].entry != into {
            x = self.hollows[x as usize].parent;
            if x == NONE {
                return None;
            }
        }
        let hx = &self.hollows[x as usize];
        self.post_order(x)
            .into_iter()
            .filter_map(|k| {
                let pit = self.hollows[k as usize].pit;
                (self.hollows[k as usize].children.is_none()).then_some(pit)
            })
            .filter(|&i| {
                let p = &routing.pits[i as usize];
                p.target == into && p.spill_height == hx.top
            })
            .min()
            .map(|i| routing.pits[i as usize].sill)
    }
}

impl Routing {
    /// The land's `source` plus amounts added at given cells (`(cell,
    /// amount)`, in the order given), passed down the receivers alone in
    /// [`Routing::order`]: a pit passes nothing on, and an outlet holds what
    /// arrives. An amount added at an outlet stays there. [`Hollows::fill`]'s
    /// flow is this of the supply, the full pools' outflows added at the
    /// cells they enter.
    ///
    /// # Panics
    /// If `source` does not have one value per cell, or an added cell is out
    /// of range.
    pub fn accumulate_receivers(&self, source: &[f64], added: &[(CellId, f64)]) -> Vec<f64> {
        assert_eq!(source.len(), self.outlet.len(), "one source per cell");
        down_receivers(self, source, added)
    }
}

/// The land's heights with `-0.0` read as `0.0`; `−∞` at outlets.
///
/// # Panics
/// If a land height is not finite.
fn land_heights(routing: &Routing, heights: &[f64]) -> Vec<f64> {
    (0..heights.len())
        .map(|c| {
            if routing.outlet[c] {
                f64::NEG_INFINITY
            } else {
                assert!(
                    heights[c].is_finite(),
                    "land cell {c} has a height that is not finite: {}",
                    heights[c]
                );
                heights[c] + 0.0
            }
        })
        .collect()
}

/// The land's `source` plus amounts added at given cells, passed down the
/// receivers alone in [`Routing::order`]: a pit passes nothing on, and an
/// outlet holds what arrives.
fn down_receivers(routing: &Routing, source: &[f64], added: &[(CellId, f64)]) -> Vec<f64> {
    let n = routing.outlet.len();
    let mut acc: Vec<f64> = (0..n)
        .map(|c| if routing.outlet[c] { 0.0 } else { source[c] })
        .collect();
    for &(c, v) in added {
        acc[c as usize] += v;
    }
    for &c in &routing.order {
        let r = routing.receiver[c as usize];
        if r != NONE {
            acc[r as usize] += acc[c as usize];
        }
    }
    acc
}

#[cfg(test)]
mod tests;
