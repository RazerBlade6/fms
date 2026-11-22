//! External forcing of the dynamical core: heating, cooling and friction from
//! outside the adiabatic dynamics. Held–Suarez ([`crate::held_suarez`]) is
//! the first; radiation and surface fluxes replace it later.

use fms_restart::{Restart, RestartError};

use crate::layered::LayeredState;
use crate::timing::Timings;

/// A source of tendencies for the winds, `Θ` and humidity.
///
/// Both steppers treat forcing explicitly: RK4 at every stage, the
/// semi-implicit scheme lagged to the old time level. So rates must stay
/// well below `1/Δt`.
pub trait Forcing: Send + Sync {
    /// Add the forcing tendencies of `state` to `out` (winds, `Θ` and, for a
    /// moist state, `Q`; leave `out.ps` alone, so mass is conserved). The
    /// semi-implicit stepper calls this once per step, so a forcing may
    /// record what it applied (e.g. precipitation) for
    /// [`advance`](Self::advance) to account.
    fn add_tendency(&mut self, state: &LayeredState, out: &mut LayeredState);

    /// Called once after every completed time step of `dt` seconds with the
    /// new state: for forcing with state of its own (a surface) or work done
    /// every few steps (radiation). Default: nothing.
    fn advance(&mut self, _state: &LayeredState, _dt: f64) {}

    /// Energy exchanged with space and stored outside the atmosphere, for
    /// the planet's energy budget. `None` if the forcing has no such notion.
    fn budget(&self) -> Option<ForcingBudget> {
        None
    }

    /// Cell fields worth showing (surface temperature, outgoing longwave …).
    fn cell_fields(&self) -> Vec<CellField> {
        Vec::new()
    }

    /// Add the forcing's own state to a restart, under names of its own:
    /// what it carries between steps and what its outputs
    /// ([`budget`](Self::budget), [`cell_fields`](Self::cell_fields)) read,
    /// never its settings. The stepper calls this after saving its own.
    /// Default: nothing (no state).
    fn save_restart(&self, _out: &mut Restart) {}

    /// Load the state saved by [`save_restart`](Self::save_restart) over
    /// this forcing's. All or nothing: on an error nothing has changed.
    /// Arrays it doesn't know are ignored. Returns a sentence for each way
    /// the state was adapted because this forcing's settings differ from
    /// the saved one's; none means it continues exactly. Default: nothing.
    fn load_restart(&mut self, _from: &Restart) -> Result<Vec<String>, RestartError> {
        Ok(Vec::new())
    }

    /// Time spent in the forcing's own phases since it was built (see
    /// [`crate::timing`]). Default: none timed.
    fn timings(&self) -> Timings {
        Timings::default()
    }

    /// Each layer's heating by process for `state`, from what the forcing
    /// holds now (a diagnostic: nothing changes). Default: none.
    fn layer_heating(&self, _state: &LayeredState) -> Option<LayerHeating> {
        None
    }
}

/// Heating of each layer by process (K day⁻¹ of the layer's temperature at
/// fixed surface pressure, `Πₖ/p_s` times the `Θₖ` tendency), the terms
/// named by `names`, layers top first: [`value`](Self::value).
#[derive(Clone, Debug, PartialEq)]
pub struct LayerHeating {
    /// The terms' names.
    pub names: &'static [&'static str],
    /// Layers.
    pub layers: usize,
    /// Cell by cell, each cell's layers in turn, each layer's terms in turn.
    pub values: Vec<f64>,
}

impl LayerHeating {
    /// Term `term`'s heating of layer `k` in cell `i`.
    pub fn value(&self, term: usize, k: usize, i: usize) -> f64 {
        self.values[(i * self.layers + k) * self.names.len() + term]
    }
}

/// The name `prefix_lk` of a per-layer field, layer `k` counted from 1 at
/// the top: made once for each name and kept for the process.
pub fn layer_name(prefix: &str, k: usize) -> &'static str {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static NAMES: OnceLock<Mutex<HashMap<String, &'static str>>> = OnceLock::new();
    let name = format!("{prefix}_l{k}");
    let mut names = NAMES
        .get_or_init(Mutex::default)
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    names
        .entry(name)
        .or_insert_with_key(|name| Box::leak(name.clone().into_boxed_str()))
}

/// Energy a forcing exchanges outside the atmosphere (J, summed over the
/// planet since the start, except `stored`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ForcingBudget {
    /// Sunlight absorbed by the planet.
    pub absorbed: f64,
    /// Longwave emitted to space.
    pub outgoing: f64,
    /// Heat held outside the atmosphere now (e.g. a surface slab), relative
    /// to a fixed zero.
    pub stored: f64,
    /// The part of [`stored`](Self::stored) taken up by a prescribed sea, a
    /// reservoir that takes whatever arrives; 0 without one.
    pub reservoir: f64,
    /// Water evaporated into the atmosphere (kg).
    pub evaporated: f64,
    /// Water precipitated out of the atmosphere (kg).
    pub precipitated: f64,
    /// Kinetic energy the forcing removed from the winds and returned as
    /// heat (J; [`crate::dissipation`]).
    pub dissipated: f64,
    /// Water held in the soil now (kg).
    pub soil_water: f64,
    /// Water held as snow on land now (kg).
    pub snow: f64,
    /// Water that has run off the land (kg).
    pub runoff: f64,
    /// Evaporation minus precipitation over the ocean (kg).
    pub ocean_exchange: f64,
}

/// A named cell field.
#[derive(Clone, Debug, PartialEq)]
pub struct CellField {
    /// `namespace.field` name.
    pub name: &'static str,
    /// Description for legends.
    pub description: &'static str,
    /// Units.
    pub units: &'static str,
    /// One value per cell.
    pub values: Vec<f64>,
}

/// An energy rate (W) or amount (J) split by where it acts.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EnergyTerms {
    /// Through the winds.
    pub kinetic: f64,
    /// Through `Θ` (enthalpy).
    pub thermal: f64,
}

impl EnergyTerms {
    /// Kinetic plus thermal.
    pub fn total(&self) -> f64 {
        self.kinetic + self.thermal
    }

    /// `self + a · other`.
    pub fn add_scaled(&mut self, a: f64, other: Self) {
        self.kinetic += a * other.kinetic;
        self.thermal += a * other.thermal;
    }
}
