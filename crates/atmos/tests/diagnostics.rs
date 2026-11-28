//! The column physics' diagnostics: the heating by process adds up to the
//! tendency the physics applies, and the new cell fields agree with the
//! old ones.

use fms_atmos::column_physics::{CLIMATE_LEVELS, initial_state};
use fms_atmos::williamson::{GRAVITY, RADIUS};
use fms_atmos::{
    ColumnPhysics, Forcing, Gas, LayeredModel, LayeredSemiImplicit, LayeredState, Levels,
    PhysicsParams,
};
use fms_grid::{LloydOptions, MeshGeometry, Operators, SphereMesh};
use fms_planet::Planet;

const DAY: f64 = 86_400.0;

/// `state` with every value zero.
fn zero_like(state: &LayeredState) -> LayeredState {
    let zero = |v: &Vec<Vec<f64>>| v.iter().map(|l| vec![0.0; l.len()]).collect();
    LayeredState::new(
        vec![0.0; state.ps.len()],
        zero(&state.u),
        zero(&state.theta_ps),
    )
    .with_humidity(zero(&state.q_ps))
}

#[test]
fn the_heating_by_process_adds_up_to_the_physics_tendency() {
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let n_cells = mesh.n_cells();
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        mesh.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        vec![0.0; n_cells],
    );
    // The condensation thresholds the test was written with, so that the
    // tripled layer condenses (the defaults since 2026-11-28 put its
    // threshold near 0.87, above the tripled humidity).
    let mut params = PhysicsParams::default();
    params.moisture.condensation_humidity = [0.68, 0.77, 0.82];
    let (mut state, ts) = initial_state(&model, &planet, &params);
    let dt = LayeredSemiImplicit::stable_dt(&model, 120.0, 0.6);
    let dt = DAY / (DAY / dt).ceil();
    let params = params.with_step(dt, planet.solar_day());
    // Winds for the drag and mixing to act on, sheared between the layers.
    let layers = state.u.len();
    for (k, u) in state.u.iter_mut().enumerate() {
        for (e, u) in u.iter_mut().enumerate() {
            *u = 12.0 * fms_math::sin(0.37 * e as f64) * (layers - k) as f64 / layers as f64;
        }
    }
    // A warm, moist bottom layer in the tropics, for convection.
    // The layer holding σ 0.375, mid-troposphere on any layers, is the one
    // supersaturated in the north.
    let middle = model.levels().layer_of(0.375);
    for (i, p) in mesh.cell_centers().iter().enumerate() {
        let tropics = 1.0 - p.z * p.z;
        state.theta_ps[layers - 1][i] += state.ps[i] * 3.0 * tropics;
        state.q_ps[layers - 1][i] *= 1.0 + 0.3 * tropics;
        // And supersaturated air aloft in the north, for condensation.
        if p.z > 0.5 {
            state.q_ps[middle][i] *= 3.0;
        }
    }
    // A continent with hills, and cold enough at the poles for sea ice.
    let land: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|p| {
            ((45.0 - fms_math::atan2(p.y, p.x).abs().to_degrees()) / 10.0 + 0.5).clamp(0.0, 1.0)
        })
        .collect();
    let start: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|p| ts + 20.0 - 60.0 * p.z * p.z)
        .collect();
    let mut physics =
        ColumnPhysics::with_land(&model, &planet, params, 0.0, &state, start, land.clone())
            .with_relief(vec![300.0; n_cells], &vec![0.0; n_cells]);
    for _ in 0..40 {
        let mut out = zero_like(&state);
        physics.add_tendency(&state, &mut out);
        physics.advance(&state, dt);
    }
    let mut out = zero_like(&state);
    physics.add_tendency(&state, &mut out);
    let heating = physics
        .layer_heating(&state)
        .expect("the physics splits its heating");
    // `[layer][cell]` of a term.
    let term = |name: &str| -> Vec<Vec<f64>> {
        let j = heating
            .names
            .iter()
            .position(|n| *n == name)
            .expect("a term");
        (0..layers)
            .map(|k| (0..n_cells).map(|i| heating.value(j, k, i)).collect())
            .collect()
    };
    let total = term("physics_total");
    let (gas, levels) = (model.gas(), model.levels());
    let (mut worst, mut largest) = (0.0f64, 0.0f64);
    let mut exner = vec![0.0; layers];
    for (i, &ps) in state.ps.iter().enumerate() {
        levels.layer_exner_into(gas, ps, &mut exner);
        for k in 0..layers {
            let applied = exner[k] / ps * out.theta_ps[k][i] * DAY;
            worst = worst.max((total[k][i] - applied).abs());
            largest = largest.max(applied.abs());
        }
    }
    println!("heating by process: largest mismatch {worst:.3e} K/day of {largest:.2} K/day");
    assert!(largest > 1.0, "the physics heats: {largest}");
    assert!(worst <= 1e-11 * largest, "{worst:e} against {largest}");
    // Every term is there: the dissipation from the drag, the boundary
    // layer's from the surface.
    let lowest = layers - 1;
    for name in ["dissipation", "boundary_layer", "shortwave", "longwave"] {
        let biggest = term(name)[lowest]
            .iter()
            .fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(biggest > 0.0, "{name}");
    }
    for name in [
        "convection",
        "condensation",
        "clear_shortwave",
        "clear_longwave",
    ] {
        assert!(term(name).iter().flatten().any(|v| *v != 0.0), "{name}");
    }
    assert!(term("dissipation")[0].iter().all(|v| *v == 0.0));

    // The cell fields: rain's parts make up the total, the sunlight
    // reaching the surface is at least what it absorbs, and the 10 m wind
    // has the speed of the old field.
    let fields = physics.cell_fields();
    let get = |name: &str| {
        &fields
            .iter()
            .find(|f| f.name == name)
            .unwrap_or_else(|| panic!("no field {name}"))
            .values
    };
    let (rain, convective, orographic, large_scale) = (
        get("atm.precipitation"),
        get("atm.convective_precipitation"),
        get("atm.orographic_precipitation"),
        get("atm.large_scale_precipitation"),
    );
    let (down, absorbed) = (
        get("rad.surface_downward_shortwave"),
        get("rad.surface_shortwave"),
    );
    let (east, north, speed) = (
        get("atm.wind_10m_east"),
        get("atm.wind_10m_north"),
        get("atm.surface_wind"),
    );
    let (up, net_loss, back) = (
        get("rad.surface_upward_longwave"),
        get("rad.surface_longwave"),
        get("rad.surface_downward_longwave"),
    );
    for i in 0..n_cells {
        let parts = convective[i] + orographic[i] + large_scale[i];
        assert!(
            (parts - rain[i]).abs() <= 1e-12 * rain[i].abs().max(1.0),
            "{i}"
        );
        assert!(down[i] >= absorbed[i] && absorbed[i] >= 0.0, "{i}");
        assert!(
            (fms_math::hypot(east[i], north[i]) - speed[i]).abs() < 1e-9,
            "{i}"
        );
        // Over open sea the emission is the last radiation call's.
        if land[i] == 0.0 && get("ocean.ice_fraction")[i] == 0.0 {
            assert!((up[i] - back[i] - net_loss[i]).abs() < 1e-9, "{i}");
        }
    }
    for k in 1..=layers {
        let name = fms_atmos::layer_name("atm.relative_humidity", k);
        assert!(get(name).iter().all(|rh| *rh >= 0.0));
    }
}
