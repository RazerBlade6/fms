//! The land's surface resistance to its vapour (M3 step 7.1,
//! `land.surface_resistance`), in a coupled run on 642 cells with a
//! continent, sea ice and the physics held every other step: it lowers the
//! land's evaporation, it is the same on one thread and on four, and its
//! state after a short run is pinned. That no land means no effect, that
//! the budgets close and that the cells' evaporation adds up to the
//! budget's with it on are tested in `climate.rs`.

use std::sync::OnceLock;

use fms_atmos::column_physics::{
    CLIMATE_LEVELS, LandParams, initial_state, initial_surface_temperature_by_latitude,
};
use fms_atmos::williamson::{GRAVITY, RADIUS};
use fms_atmos::{
    ColumnPhysics, Gas, HyperdiffusionOptions, LayeredModel, LayeredSemiImplicit,
    LayeredSemiImplicitOptions, LayeredState, Levels, PhysicsParams,
};
use fms_grid::{LloydOptions, MeshGeometry, Operators, SphereMesh};
use fms_planet::Planet;
use glam::DVec3;

type Stepper = LayeredSemiImplicit<'static>;

/// Steps of each run.
const STEPS: u64 = 30;

fn mesh() -> &'static (SphereMesh, MeshGeometry) {
    static M: OnceLock<(SphereMesh, MeshGeometry)> = OnceLock::new();
    M.get_or_init(|| {
        let (m, _) = SphereMesh::centroidal(8, LloydOptions::default());
        let g = MeshGeometry::new(&m);
        (m, g)
    })
}

fn earth() -> &'static Planet {
    static P: OnceLock<Planet> = OnceLock::new();
    P.get_or_init(Planet::earth)
}

/// A continent within 45° of the prime meridian, with partly land cells
/// along its coasts.
fn continent(p: DVec3) -> f64 {
    let lon = fms_math::atan2(p.y, p.x).abs().to_degrees();
    ((45.0 - lon) / 10.0 + 0.5).clamp(0.0, 1.0)
}

/// The coupled run of `temperature_2m.rs`: the continent, cold poles with
/// sea ice and land ice, the physics every two steps; with
/// `land.surface_resistance` at `resistance` (s m⁻¹).
fn build(resistance: f64) -> Stepper {
    let (m, g) = mesh();
    let planet = earth();
    let centers = m.cell_centers();
    let model = LayeredModel::new(
        Operators::new(m, g, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        m.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        vec![0.0; m.n_cells()],
    );
    let params = PhysicsParams {
        physics_interval: 3600.0,
        land: LandParams {
            surface_resistance: resistance,
            ..LandParams::default()
        },
        ..PhysicsParams::default()
    };
    let (state, _) = initial_state(&model, planet, &params);
    let dt = LayeredSemiImplicit::stable_dt(&model, 240.0, 0.6);
    let dt = 86_400.0 / (86_400.0 / dt).ceil();
    let diffusion = HyperdiffusionOptions::strongest_for_step(model.operators(), 4, dt);
    let surface = initial_surface_temperature_by_latitude(&model, planet, &params, 280.0);
    let physics = ColumnPhysics::with_land(
        &model,
        planet,
        params.with_step(dt, planet.solar_day()),
        0.0,
        &state,
        surface,
        centers.iter().map(|&p| continent(p)).collect(),
    );
    let model = model
        .with_hyperdiffusion(diffusion)
        .with_dissipative_heating()
        .with_forcing(Box::new(physics));
    LayeredSemiImplicit::new(model, state, dt, LayeredSemiImplicitOptions::default(), 0.5)
}

fn run_to(si: &mut Stepper, steps: u64) {
    while si.steps() < steps {
        si.step();
        si.check().expect("the run blew up");
    }
}

/// FNV-1a hash of every prognostic field's bits (`climate.rs`'s).
fn state_hash(s: &LayeredState) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    let fields = std::iter::once(&s.ps)
        .chain(&s.u)
        .chain(&s.theta_ps)
        .chain(&s.q_ps);
    for x in fields.flatten() {
        h = (h ^ x.to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// The evaporation (kg) since the start over the cells that are all land,
/// where a cell's evaporation is the land tile's alone.
fn land_evaporation(si: &Stepper) -> f64 {
    let (m, g) = mesh();
    let fields = si.model().forcing().unwrap().cell_fields();
    let total = &fields
        .iter()
        .find(|f| f.name == "atm.evaporation_total")
        .expect("the physics reports the evaporation per cell")
        .values;
    m.cell_centers()
        .iter()
        .zip(total)
        .zip(&g.cell_areas)
        .filter(|((p, _), _)| continent(**p) == 1.0)
        .map(|((_, e), a)| e * a * RADIUS * RADIUS)
        .sum()
}

/// The state after [`STEPS`] steps of [`build`]`(70.0)`. Pinned at M3 step
/// 7.1 (2026-12-04), when the resistance came in off by default. If the
/// test fails, first ask whether the change was meant to alter the land's
/// evaporation or this world's climate; only then paste in the new value.
const RESISTANCE_GOLDEN: u64 = 0xbbe7_059d_49b0_9190;

#[test]
fn a_land_surface_resistance_lowers_the_lands_evaporation() {
    // From the same start over the same steps; a comparison of sign only.
    let (mut off, mut on) = (build(0.0), build(70.0));
    run_to(&mut off, STEPS);
    run_to(&mut on, STEPS);
    let (e_off, e_on) = (land_evaporation(&off), land_evaporation(&on));
    eprintln!(
        "the all-land cells' evaporation: {e_off:.6e} kg with none, {e_on:.6e} kg with 70 s/m"
    );
    assert!(e_off > 0.0, "no evaporation from the land");
    assert!(
        e_on < e_off,
        "{e_on:e} kg with 70 s/m, {e_off:e} kg with none"
    );
}

#[test]
fn a_land_surface_resistance_is_the_same_on_one_thread_and_four() {
    let pool = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    };
    let run = || {
        let mut si = build(70.0);
        run_to(&mut si, STEPS);
        si.save_restart().to_bytes()
    };
    let (one, four) = (pool(1).install(run), pool(4).install(run));
    assert!(one == four, "the restarts differ");
}

#[test]
fn a_land_surface_resistance_gives_the_pinned_state() {
    let mut si = build(70.0);
    run_to(&mut si, STEPS);
    let hash = state_hash(si.state());
    assert_eq!(hash, RESISTANCE_GOLDEN, "new hash: {hash:#018x}");
}
