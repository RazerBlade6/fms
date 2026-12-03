//! Runoff, flow routing, depression filling, lakes and basins.
//!
//! So far: a world's drainage network from its terrain and sea mask alone
//! ([`Drainage`]), with no water yet.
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
//!   cells' areas are unchanged by this.

pub use fms_routing::{Lake, NONE, Pit, Routing};

use fms_grid::{CellId, SphereMesh};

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

        let mut area = routing.accumulate(cell_areas);
        for p in &routing.pits {
            if outlet[p.target as usize] {
                area[p.sill as usize] += area[p.cell as usize];
            }
        }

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
}

#[cfg(test)]
mod tests;
