//! The 2 m air temperature (M3 step 9), diagnosed for the maps alone
//! ([`ColumnPhysics::with_temperature_2m`]), in a coupled run on 642 cells
//! with a continent, sea ice and the physics held every other step: it
//! changes nothing in the run, its fields follow the land, it crosses a
//! restart bit for bit (and a file saved without it loads with the surface
//! air's temperature), and it is the same on one thread and on four.

use std::sync::OnceLock;

use fms_atmos::column_physics::{
    CLIMATE_LEVELS, initial_state, initial_surface_temperature_by_latitude,
};
use fms_atmos::williamson::{GRAVITY, RADIUS};
use fms_atmos::{
    CellField, ColumnPhysics, Gas, HyperdiffusionOptions, LayeredModel, LayeredSemiImplicit,
    LayeredSemiImplicitOptions, Levels, PhysicsParams, Restart,
};
use fms_grid::{LloydOptions, MeshGeometry, Operators, SphereMesh};
use fms_planet::Planet;
use glam::DVec3;

type Stepper = LayeredSemiImplicit<'static>;

/// The restart arrays of the 2 m temperatures.
const ARRAYS: [&str; 2] = ["physics.temperature_2m", "physics.land_temperature_2m"];
/// Steps of the straight runs, and the step a run is saved at: one that
/// holds the physics.
const STEPS: u64 = 30;
const SAVED_AT: u64 = 14;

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

/// The coupled run of `restart.rs`'s held-step test: the continent, cold
/// poles with sea ice and land ice, the physics every two steps; with the 2
/// m temperature or without.
fn build(screen: bool) -> Stepper {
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
    let physics = if screen {
        physics.with_temperature_2m()
    } else {
        physics
    };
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

/// Through the file format and back.
fn through_bytes(r: &Restart) -> Restart {
    Restart::read_from(&mut r.to_bytes().as_slice()).expect("a restart reads back")
}

fn fields(si: &Stepper) -> Vec<CellField> {
    si.model().forcing().unwrap().cell_fields()
}

fn field<'f>(fields: &'f [CellField], name: &str) -> &'f [f64] {
    &fields
        .iter()
        .find(|f| f.name == name)
        .unwrap_or_else(|| panic!("no field {name}"))
        .values
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// Every array of `r` but the 2 m temperatures', as bits.
fn model_arrays(r: &Restart) -> Vec<(String, Vec<u64>)> {
    r.arrays()
        .filter(|(n, _)| !ARRAYS.contains(n))
        .map(|(n, v)| (n.to_owned(), bits(v)))
        .collect()
}

/// `with` has every cell field of `without`, the same bit for bit and in the
/// same order, and then the two 2 m temperatures.
fn assert_fields_extend(without: &[CellField], with: &[CellField]) {
    assert_eq!(with.len(), without.len() + 2);
    for (a, b) in without.iter().zip(with) {
        assert_eq!(a.name, b.name);
        assert!(bits(&a.values) == bits(&b.values), "`{}` differs", a.name);
    }
    let added: Vec<&str> = with[without.len()..].iter().map(|f| f.name).collect();
    assert_eq!(added, ["atm.temperature_2m", "land.temperature_2m"]);
}

#[test]
fn the_2m_temperature_changes_nothing_in_the_run() {
    let (mut off, mut on) = (build(false), build(true));
    for step in 1..=STEPS {
        off.step();
        on.step();
        let (a, b) = (off.state(), on.state());
        let same = bits(&a.ps) == bits(&b.ps)
            && a.u.iter().zip(&b.u).all(|(x, y)| bits(x) == bits(y))
            && a.theta_ps
                .iter()
                .zip(&b.theta_ps)
                .all(|(x, y)| bits(x) == bits(y))
            && a.q_ps.iter().zip(&b.q_ps).all(|(x, y)| bits(x) == bits(y));
        assert!(same, "the states differ at step {step}");
    }
    let (a, b) = (off.save_restart(), on.save_restart());
    assert_eq!(model_arrays(&a), model_arrays(&b));
    for name in ARRAYS {
        assert!(a.arrays().all(|(n, _)| n != name), "{name} saved without");
        assert!(b.arrays().any(|(n, _)| n == name), "{name} not saved with");
    }
    let (without, with) = (fields(&off), fields(&on));
    assert_fields_extend(&without, &with);
    // Land, sea and ice, and 2 m temperatures that follow the land: the
    // land's is the cell's where a cell is all land or has none.
    let land: Vec<f64> = mesh()
        .0
        .cell_centers()
        .iter()
        .map(|&p| continent(p))
        .collect();
    assert!(field(&with, "ocean.ice_fraction").iter().any(|&c| c > 0.0));
    assert!(land.iter().any(|&f| f > 0.0 && f < 1.0));
    let (cell, on_land) = (
        field(&with, "atm.temperature_2m"),
        field(&with, "land.temperature_2m"),
    );
    let air = field(&with, "atm.surface_air_temperature");
    for i in 0..land.len() {
        assert!(cell[i].is_finite() && on_land[i].is_finite());
        // Within the skins' and the air's range, which spans tens of K.
        assert!(
            (cell[i] - air[i]).abs() < 40.0,
            "{i}: {} {}",
            cell[i],
            air[i]
        );
        if land[i] == 0.0 || land[i] == 1.0 {
            assert_eq!(cell[i].to_bits(), on_land[i].to_bits(), "{i}");
        }
    }
    assert!(
        (0..land.len()).any(|i| cell[i] != air[i]),
        "the 2 m temperature is the surface air's"
    );
}

#[test]
fn a_run_with_the_2m_temperature_resumes_bit_for_bit_from_a_held_step() {
    let mut a = build(true);
    run_to(&mut a, STEPS);
    let mut b = build(true);
    run_to(&mut b, SAVED_AT);
    let file = through_bytes(&b.save_restart());
    let clock = file.get_array::<7>("physics.clock").unwrap();
    assert_ne!(clock[6], 0.0, "saved on a step that holds the physics");
    let mut c = build(true);
    assert!(c.load_restart(&file).unwrap().is_empty());
    assert!(c.save_restart().to_bytes() == file.to_bytes());
    let (fb, fc) = (fields(&b), fields(&c));
    for (x, y) in fb.iter().zip(&fc) {
        assert!(bits(&x.values) == bits(&y.values), "`{}` differs", x.name);
    }
    run_to(&mut c, STEPS);
    assert!(a.save_restart().to_bytes() == c.save_restart().to_bytes());
    let (fa, fc) = (fields(&a), fields(&c));
    assert_eq!(fa.len(), fc.len());
    for (x, y) in fa.iter().zip(&fc) {
        assert!(bits(&x.values) == bits(&y.values), "`{}` differs", x.name);
    }
}

#[test]
fn a_file_without_the_2m_temperature_loads_with_the_surface_airs() {
    // Saved without, loaded with: the run goes on as the run without does,
    // the 2 m temperatures the surface air's until the next physics step.
    let mut straight = build(false);
    run_to(&mut straight, STEPS);
    let mut b = build(false);
    run_to(&mut b, SAVED_AT);
    let without = through_bytes(&b.save_restart());
    let mut c = build(true);
    assert!(c.load_restart(&without).unwrap().is_empty());
    let loaded = fields(&c);
    let air = field(&loaded, "atm.surface_air_temperature");
    for name in ["atm.temperature_2m", "land.temperature_2m"] {
        assert!(bits(field(&loaded, name)) == bits(air), "{name}");
    }
    run_to(&mut c, STEPS);
    assert_eq!(
        model_arrays(&straight.save_restart()),
        model_arrays(&c.save_restart())
    );
    assert_fields_extend(&fields(&straight), &fields(&c));
    // Saved with, loaded without: the arrays are not read, and the run is
    // the run without.
    let mut b = build(true);
    run_to(&mut b, SAVED_AT);
    let with = through_bytes(&b.save_restart());
    let mut d = build(false);
    assert!(d.load_restart(&with).unwrap().is_empty());
    run_to(&mut d, STEPS);
    assert!(straight.save_restart().to_bytes() == d.save_restart().to_bytes());
}

#[test]
fn the_2m_temperature_is_the_same_on_one_thread_and_four() {
    let pool = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    };
    let run = || {
        let mut si = build(true);
        run_to(&mut si, STEPS);
        (si.save_restart().to_bytes(), fields(&si))
    };
    let (one, four) = (pool(1).install(run), pool(4).install(run));
    assert!(one.0 == four.0, "the restarts differ");
    for name in ["atm.temperature_2m", "land.temperature_2m"] {
        assert!(
            bits(field(&one.1, name)) == bits(field(&four.1, name)),
            "{name}"
        );
    }
}
