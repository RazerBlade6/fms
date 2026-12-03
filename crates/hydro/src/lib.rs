//! Runoff, flow routing, depression filling, lakes and basins.
//!
//! So far: a world's drainage network from its terrain and sea mask alone
//! ([`Drainage`]), the discharge a climate's runoff makes down it with every
//! hollow full and overflowing ([`Discharge`]), and the lakes the climate
//! makes in the hollows, the flow below them and the closed basins
//! ([`Lakes`]).
//!
//! See `docs/climate/PLAN.md` §4.4 for the design.
//!
//! # The network
//!
//! - [`Routing::new`] on the cells' heights as given (each terrain cell's
//!   mean), with the sea as the outlets. A world with no sea has the
//!   routing's lone outlet ([`Routing::lone_outlet`]), which then stands for
//!   the sea below.
//! - Every hollow is taken as full and overflowing: a pit's water goes on to
//!   its target, so every land cell reaches the sea.
//! - A land cell's mouth is the last land cell its water crosses before the
//!   sea. Down the receivers that is the land cell whose next cell is an
//!   outlet. A pit whose target is an outlet overflows across its sill, which
//!   is then the last land cell crossed (the sill has the outlet as its
//!   parent, so it is coastal and its own mouth).
//! - A basin is the set of land cells with one mouth, named by that mouth (a
//!   land cell, never the sea cell beyond it, which depends on the numbering).
//!
//! # Drainage area
//!
//! - [`Routing::accumulate`] of the cells' areas: a land cell holds its own
//!   area and that of every cell draining through it, by receivers and pit
//!   targets; a sea cell holds the land area that arrives there.
//! - A pit whose target is an outlet also adds what it holds to its sill,
//!   the mouth its water leaves by: so a mouth's area is its basin's. The sea
//!   cells' areas are unchanged by this. [`Drainage::accumulate`] passes any
//!   source down the network by the same rule.
//!
//! # Discharge
//!
//! - Runoff comes as a volume rate per climate cell. [`spread_over_land`]
//!   shares each climate cell's among its land terrain children in
//!   proportion to their areas, so every land child has the same rate per
//!   square metre and the climate cell's volume is kept. A climate cell with
//!   runoff but no land child cannot place it: it is counted as stranded.
//! - [`Discharge`] does so for each of twelve months and passes each month's
//!   runoff down the network ([`Drainage::accumulate`]), and the year's mean
//!   runoff too. Every hollow is full and overflowing and nothing is
//!   delayed: a month's runoff is that month's flow all the way down.
//!
//! # Lakes
//!
//! [`Lakes`] keeps standing water in the hollows ([`fms_routing::Hollows`])
//! from a climate's runoff ([`Discharge::runoff`]) and each land cell's
//! open-water balance `open` (m³/s): the open water's evaporation less the
//! precipitation over the cell's area, of any sign.
//!
//! - A flooded cell yields its rain less the open water's evaporation in
//!   place of its runoff, unless that is more than its runoff: a lake never
//!   adds water.
//! - The year sets the lakes. Supply is the year's runoff; a land cell's
//!   loss under water is its year's runoff plus its year's `open` (the twelve
//!   months summed in order, over 12) where that sum is above 0, else 0 (a
//!   lossless cell). [`fms_routing::Hollows::fill`] of them gives the pools,
//!   the lakes: a full one is open, one below its top closed. A dry pan is a
//!   pit no pool covers (no pool's hollow is its leaf or an ancestor of it).
//! - The lakes' extent is the year's in every month. A cell under water
//!   loses its month's runoff plus its month's `open` (0 for a lossless
//!   cell), which may be negative; a lake loses its cells' losses times their
//!   wet fractions.
//! - A lake's monthly inflow is what reaches the pits under its hollow down
//!   the receivers that month, plus that month's outflows of the open lakes
//!   whose water enters its ground (their entry drains to a pit it covers).
//!   Lakes are taken upstream first.
//! - A closed lake passes nothing on. An open lake is a bucket that spills
//!   when full: with `net = inflow − loss` and a deficit `D` below the sill,
//!   `outflow = max(0, net − D)`, then `D ← max(0, D − net)`, from `D = 0`
//!   over two years; the second year's are the lake's
//!   ([`LakeMonths`]).
//! - Each month's flow is the runoff plus the open lakes' outflows at the
//!   cells they enter, passed down the receivers alone. An open lake whose
//!   outflow enters the sea also adds it to its exit sill, the last land
//!   cell its water crosses ([`fms_routing::Hollows::exit_sill`]): the sill
//!   of the lowest-index pit under the lake whose spill height is the top it
//!   overflows at and whose target is the outlet. The year's flow is the
//!   fill's, with the same additions.
//! - A land cell's water ends ([`End`]) in the sea by a mouth (down the
//!   receivers, the land cell whose receiver is an outlet), in a closed lake,
//!   or in a dry pan. Through an open lake it goes on where the lake's
//!   outflow goes: to the exit sill, or as the cell the outflow enters.
//! - A basin by the climate ([`ClimateBasin`]) holds the land cells of one
//!   end; those ending in a lake or a pan are closed basins.
//!   [`lake_river_mouths`] are [`river_mouths`] on the lakes' flows and
//!   basins.
//! - With no pits, the flows, mouths and basins are [`Discharge`]'s and
//!   [`Drainage`]'s bit for bit. With no loss anywhere, every hollow is full
//!   and overflows where its pit's water goes, so the flows at the outlets
//!   and at the cells no lake covers, the ends, the basins and the mouths
//!   are theirs; under a lake the flows differ, as step 5 passes a pit's
//!   water along its own path.

pub use fms_routing::{Lake, NONE, Pit, Routing};

mod lakes;
pub use lakes::{ClimateBasin, End, LakeKind, LakeMonths, Lakes, lake_river_mouths};

use fms_grid::{CellId, SphereMesh, TwoLevelMap};

/// Months in a year.
const MONTHS: usize = 12;

/// A world's drainage network: the routing, the land area draining through
/// each cell, each land cell's mouth and the basins.
#[derive(Clone, Debug, PartialEq)]
pub struct Drainage {
    /// The flow routing on the heights given, the sea as outlets.
    pub routing: Routing,
    /// Land area draining through each cell, itself included (m²); at a sea
    /// cell, the land area that arrives there.
    pub area: Vec<f64>,
    /// Each land cell's mouth: the last land cell its water crosses before
    /// the sea (a pit's water goes on through its target); [`NONE`] at sea.
    pub mouth: Vec<CellId>,
    /// One basin per mouth, the largest first (equal areas by the lower mouth
    /// cell).
    pub basins: Vec<Basin>,
}

/// The land cells that share one mouth.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Basin {
    /// The mouth: a land cell next to the sea.
    pub mouth: CellId,
    /// The basin's area (m²): the sum of its cells' areas, in increasing
    /// cell index.
    pub area: f64,
    /// Its number of cells.
    pub cells: u32,
}

impl Drainage {
    /// The drainage network of a world: `elevation` in m (each cell's mean
    /// height), `sea` true where the cell is sea, `cell_areas` in m².
    ///
    /// # Panics
    /// If a slice does not have one value per cell of `mesh`, or as
    /// [`Routing::new`] does.
    pub fn new(mesh: &SphereMesh, elevation: &[f64], sea: &[bool], cell_areas: &[f64]) -> Self {
        let n = mesh.n_cells();
        assert_eq!(cell_areas.len(), n, "one area per cell");
        let routing = Routing::new(mesh, elevation, sea);
        let outlet = &routing.outlet;

        let area = accumulate(&routing, cell_areas);

        // Downstream cells first: each cell's next cell already has its mouth.
        let mut mouth = vec![NONE; n];
        for &c in routing.order.iter().rev() {
            let ci = c as usize;
            let pit = routing.pit_at[ci];
            let next = routing.downstream(c).expect("a land cell has a next cell");
            mouth[ci] = if !outlet[next as usize] {
                mouth[next as usize]
            } else if pit != NONE {
                routing.pits[pit as usize].sill
            } else {
                c
            };
        }

        let mut index = vec![NONE; n];
        let mut basins: Vec<Basin> = Vec::new();
        for c in 0..n {
            let m = mouth[c];
            if m == NONE {
                continue;
            }
            let k = &mut index[m as usize];
            if *k == NONE {
                *k = basins.len() as u32;
                basins.push(Basin {
                    mouth: m,
                    area: 0.0,
                    cells: 0,
                });
            }
            let b = &mut basins[*k as usize];
            b.area += cell_areas[c];
            b.cells += 1;
        }
        basins.sort_by(|a, b| b.area.total_cmp(&a.area).then(a.mouth.cmp(&b.mouth)));

        Self {
            routing,
            area,
            mouth,
            basins,
        }
    }

    /// What flows through each cell for a source per cell, down this
    /// network: [`Routing::accumulate`], then each pit whose target is an
    /// outlet adds what it holds to its sill, the mouth its water leaves by
    /// (as for [`Drainage::area`]). A sea cell holds what arrives there; the
    /// sources of outlets are ignored.
    ///
    /// # Panics
    /// If `source` does not have one value per cell.
    pub fn accumulate(&self, source: &[f64]) -> Vec<f64> {
        accumulate(&self.routing, source)
    }
}

/// [`Drainage::accumulate`] on `routing`.
fn accumulate(routing: &Routing, source: &[f64]) -> Vec<f64> {
    let mut flow = routing.accumulate(source);
    for p in &routing.pits {
        if routing.outlet[p.target as usize] {
            flow[p.sill as usize] += flow[p.cell as usize];
        }
    }
    flow
}

/// Each climate cell's value of `coarse` (a volume rate) shared among its
/// land terrain children (`land`, by fine cell) in proportion to their
/// areas (`fine_areas`): a child's share is `coarse × area / Σ`, `Σ` the
/// areas of the cell's land children summed in the map's order. Sea cells
/// get 0. The second result is the stranded total: the values of the
/// climate cells that are not 0 and have no land child.
///
/// # Panics
/// If the slices do not have one value per cell of their grid.
pub fn spread_over_land(
    map: &TwoLevelMap,
    land: &[bool],
    fine_areas: &[f64],
    coarse: &[f64],
) -> (Vec<f64>, f64) {
    assert_eq!(land.len(), map.n_fine(), "one land flag per terrain cell");
    assert_eq!(fine_areas.len(), map.n_fine(), "one area per terrain cell");
    assert_eq!(coarse.len(), map.n_coarse(), "one value per climate cell");
    let mut fine = vec![0.0; map.n_fine()];
    let mut stranded = 0.0;
    for (c, &value) in coarse.iter().enumerate() {
        let children = map.children(c as CellId);
        let land_area: f64 = children
            .iter()
            .filter(|&&f| land[f as usize])
            .map(|&f| fine_areas[f as usize])
            .sum();
        if land_area > 0.0 {
            for &f in children.iter().filter(|&&f| land[f as usize]) {
                fine[f as usize] = value * fine_areas[f as usize] / land_area;
            }
        } else if value != 0.0 {
            stranded += value;
        }
    }
    (fine, stranded)
}

/// A climate's runoff on the terrain grid and the discharge it makes down a
/// drainage network, for each month and for the year.
#[derive(Clone, Debug, PartialEq)]
pub struct Discharge {
    /// Runoff on each terrain cell (m³/s), `[month][cell]`, month 0
    /// beginning at the March equinox; 0 at sea.
    pub runoff: Vec<Vec<f64>>,
    /// What flows out of each land cell (m³/s), everything upstream
    /// included; at a sea cell, what arrives there.
    pub flow: Vec<Vec<f64>>,
    /// The year's mean of `runoff`: the twelve months summed in order, over
    /// 12.
    pub annual_runoff: Vec<f64>,
    /// [`Drainage::accumulate`] of `annual_runoff`.
    pub annual_flow: Vec<f64>,
    /// Runoff that could not be placed, by month (m³/s).
    pub stranded: [f64; 12],
}

impl Discharge {
    /// The discharge down `drainage` of `coarse_runoff`: twelve months of one
    /// volume rate per climate cell (m³/s), spread over the land terrain
    /// cells of `map` ([`spread_over_land`] with `land` and `fine_areas`).
    ///
    /// # Panics
    /// If `coarse_runoff` does not hold twelve months, or a slice does not
    /// have one value per cell of its grid.
    pub fn new(
        drainage: &Drainage,
        map: &TwoLevelMap,
        land: &[bool],
        fine_areas: &[f64],
        coarse_runoff: &[Vec<f64>],
    ) -> Self {
        assert_eq!(coarse_runoff.len(), MONTHS, "twelve months of runoff");
        let mut stranded = [0.0; MONTHS];
        let mut runoff = Vec::with_capacity(MONTHS);
        for (m, coarse) in coarse_runoff.iter().enumerate() {
            let (fine, lost) = spread_over_land(map, land, fine_areas, coarse);
            runoff.push(fine);
            stranded[m] = lost;
        }
        let flow = runoff.iter().map(|r| drainage.accumulate(r)).collect();
        let n = map.n_fine();
        let annual_runoff: Vec<f64> = (0..n)
            .map(|c| runoff.iter().map(|month| month[c]).sum::<f64>() / MONTHS as f64)
            .collect();
        let annual_flow = drainage.accumulate(&annual_runoff);
        Self {
            runoff,
            flow,
            annual_runoff,
            annual_flow,
            stranded,
        }
    }
}

/// A mouth whose river carries at least a threshold of flow: the year's
/// flow at the mouth ([`Discharge::annual_flow`]) is at least it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RiverMouth {
    /// The mouth: a land cell next to the sea.
    pub mouth: CellId,
    /// Its basin's area (m²).
    pub basin_area: f64,
    /// The year's flow at the mouth (m³/s).
    pub flow: f64,
    /// The mouth's flow each month (m³/s), month 0 beginning at the March
    /// equinox.
    pub monthly: [f64; 12],
    /// The months whose flow at the mouth is at least the threshold.
    pub months_flowing: u8,
}

/// Every mouth of `drainage` whose year's flow in `discharge` is at least
/// `threshold` (m³/s), the largest flow first (equal flows by the lower
/// mouth cell). A land cell is a river where its year's flow is at least
/// the threshold; a pit whose flow is, overflows along its path as a river.
pub fn river_mouths(drainage: &Drainage, discharge: &Discharge, threshold: f64) -> Vec<RiverMouth> {
    let mut mouths: Vec<RiverMouth> = drainage
        .basins
        .iter()
        .filter(|b| discharge.annual_flow[b.mouth as usize] >= threshold)
        .map(|b| {
            let m = b.mouth as usize;
            let monthly: [f64; MONTHS] = std::array::from_fn(|k| discharge.flow[k][m]);
            RiverMouth {
                mouth: b.mouth,
                basin_area: b.area,
                flow: discharge.annual_flow[m],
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
