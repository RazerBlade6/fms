//! Radiation and moisture (M2 steps 8–9) in 3-D: the two-layer model over a
//! slab aquaplanet with Earth's orbit. The planet's energy and water budgets
//! close, and (slow, run with `--ignored`) the equilibrium climate is that of
//! an ice-free, Earth-like aquaplanet.

use fms_atmos::column_physics::{
    ApeSst, CLIMATE_LEVELS, LATENT_HEAT, LandParams, OceanSpinUp, fixed_humidity, initial_state,
    initial_surface_temperature_by_latitude,
};
use fms_atmos::radiation::{RadiationParams, TopInterface};
use fms_atmos::surface_layer::{SurfaceLayerParams, TopCorrection};
use fms_atmos::williamson::{GRAVITY, RADIUS};
use fms_atmos::{
    ColumnPhysics, EARTH_ROTATION, EddyParams, EkmanParams, Forcing, Gas, GyreParams,
    HyperdiffusionOptions, JumpLayers, LayeredModel, LayeredSemiImplicit,
    LayeredSemiImplicitOptions, LayeredState, Levels, OceanParams, PhysicsParams, SingleColumn,
};
use fms_grid::{LatitudeBands, LloydOptions, MeshGeometry, Operators, SphereMesh};
use fms_planet::{Planet, PlanetParams};

const DAY: f64 = 86_400.0;
/// The most energy (W m⁻²) a 45-day budget run on 642 cells may fail to
/// account for: the time stepping's residual from a cold start. It moves
/// with how often radiation runs (measured at M2.13.2 with Ekman transport,
/// 21 steps a day: −0.089, −0.111, −0.071 and −0.050 for every 1, 2, 3 and
/// 6 steps; the run uses 2), without a trend. A year of Earth leaves 0.007.
const ENERGY_LIMIT: f64 = 0.15;
/// A callback run after each step.
type EachStep<'a> = &'a mut dyn FnMut(&LayeredSemiImplicit, &MeshGeometry, f64);
/// No terrain: a cell's sub-grid height spread and mean height (m).
const FLAT: fn(glam::DVec3) -> (f64, f64) = |_| (0.0, 0.0);

/// Run `days` on frequency `k` over a 10 m slab, which settles in a few
/// years, from the single-column equilibrium, calling `each` after every
/// step.
fn run(k: u32, days: f64, each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64)) {
    let params = PhysicsParams {
        ocean: OceanParams::slab(10.0),
        ..PhysicsParams::default()
    };
    let levels = Levels::new(&CLIMATE_LEVELS);
    run_over(params, k, days, levels, |_| 0.0, FLAT, each);
}

/// Land fraction of a continent within 45° of the prime meridian, with
/// partly land cells along its coasts.
fn continent_fraction(p: glam::DVec3) -> f64 {
    let lon = fms_math::atan2(p.y, p.x).abs().to_degrees();
    ((45.0 - lon) / 10.0 + 0.5).clamp(0.0, 1.0)
}

/// [`run`] on other layers, land and relief, over the default ocean.
fn run_with(
    k: u32,
    days: f64,
    levels: Levels,
    land: impl Fn(glam::DVec3) -> f64,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    let params = PhysicsParams::default();
    run_over(params, k, days, levels, land, relief, each);
}

/// [`run_with`] with any physics.
fn run_over(
    params: PhysicsParams,
    k: u32,
    days: f64,
    levels: Levels,
    land: impl Fn(glam::DVec3) -> f64,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    run_on(
        &Planet::earth(),
        params,
        k,
        days,
        levels,
        land,
        relief,
        each,
    );
}

/// [`run_over`] on any planet.
#[allow(clippy::too_many_arguments)]
fn run_on(
    planet: &Planet,
    params: PhysicsParams,
    k: u32,
    days: f64,
    levels: Levels,
    land: impl Fn(glam::DVec3) -> f64,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    run_on_with_ice(planet, params, k, days, levels, land, None, relief, each);
}

/// A cell's land starts as an ice sheet (`ColumnPhysics::with_land_and_ice`).
type IceStart<'a> = &'a dyn Fn(glam::DVec3) -> bool;

/// [`run_on`], with the land ice started where `ice` says, or by the
/// temperature rule for `None` (`ColumnPhysics::with_land`).
#[allow(clippy::too_many_arguments)]
fn run_on_with_ice(
    planet: &Planet,
    params: PhysicsParams,
    k: u32,
    days: f64,
    levels: Levels,
    land: impl Fn(glam::DVec3) -> f64,
    ice: Option<IceStart>,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    mut each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    let (mesh, _) = SphereMesh::centroidal(k, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        levels,
        mesh.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        mesh.cell_centers()
            .iter()
            .map(|&p| GRAVITY * relief(p).1)
            .collect(),
    );
    let (state, ts) = initial_state(&model, planet, &params);
    // Radiatively driven jets and storms reach ~100 m/s.
    let dt = LayeredSemiImplicit::stable_dt(&model, 120.0, 0.6);
    let dt = DAY / (DAY / dt).ceil();
    let diffusion = HyperdiffusionOptions::strongest_for_step(model.operators(), 4, dt);
    let params = params.with_step(dt, planet.solar_day());
    let start = vec![ts; mesh.n_cells()];
    let land: Vec<f64> = mesh.cell_centers().iter().map(|&p| land(p)).collect();
    let physics = match ice {
        None => ColumnPhysics::with_land(&model, planet, params, 0.0, &state, start, land),
        Some(ice) => {
            let mask: Vec<bool> = mesh.cell_centers().iter().map(|&p| ice(p)).collect();
            ColumnPhysics::with_land_and_ice(
                &model, planet, params, 0.0, &state, start, land, &mask,
            )
        }
    }
    .with_relief(
        mesh.cell_centers().iter().map(|&p| relief(p).0).collect(),
        &mesh
            .cell_centers()
            .iter()
            .map(|&p| relief(p).1)
            .collect::<Vec<_>>(),
    );
    let model = model
        .with_hyperdiffusion(diffusion)
        .with_dissipative_heating()
        .with_forcing(Box::new(physics));
    let mut si =
        LayeredSemiImplicit::new(model, state, dt, LayeredSemiImplicitOptions::default(), 0.5);
    while (si.steps() as f64) * dt < days * DAY {
        si.step();
        si.check().expect("the moist climate blew up");
        each(&si, &geometry, dt);
    }
}

/// FNV-1a hash of every prognostic field's bits.
fn state_hash(s: &fms_atmos::LayeredState) -> u64 {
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

/// The aquaplanet's state after [`run`]`(8, 5.0)`. Pinned from the
/// aquaplanet before land tiles existed (M2 step 10.2.2). If a test of it
/// fails, first ask whether the change was meant to alter the ocean-only
/// climate; only then paste in the new value. Last changed at M3 step 0.7
/// (2026-11-29), when `lapse_rate_with_gravity` became the default: the
/// tests' model uses the Williamson cases' gravity, 9.80616 m/s², so the
/// single column's rate is scaled by 9.80616/9.81 and the start moves
/// (before it, `0x38ea_3474_cc87_02fa`, the switch of the defaults at
/// M2.16.5 to the working set of 2026-11-28; before that,
/// `0x7a68_46e3_c157_ecc4`, the switch of 2026-11-24 to the working set on
/// six layers).
const AQUAPLANET_GOLDEN: u64 = 0xc0b7_59fb_bab0_4158;

#[test]
fn a_world_without_land_is_the_aquaplanet_bit_for_bit() {
    let mut hash = 0;
    run(8, 5.0, |si, _, _| hash = state_hash(si.state()));
    assert_eq!(hash, AQUAPLANET_GOLDEN, "new hash: {hash:#018x}");
}

#[test]
fn the_top_interface_profile_off_is_the_aquaplanet_bit_for_bit() {
    // [`run`] with `radiation.top_interface_profile` set to its default,
    // false, is the pinned aquaplanet bit for bit; set to true it runs and
    // differs.
    let hash_with = |on: &str| {
        let mut params = PhysicsParams {
            ocean: OceanParams::slab(10.0),
            ..PhysicsParams::default()
        };
        fms_atmos::settable::set(&mut params, "radiation.top_interface_profile", on).unwrap();
        let mut hash = 0;
        let levels = Levels::new(&CLIMATE_LEVELS);
        run_over(
            params,
            8,
            5.0,
            levels,
            |_| 0.0,
            FLAT,
            |si, _, _| hash = state_hash(si.state()),
        );
        hash
    };
    let off = hash_with("false");
    assert_eq!(off, AQUAPLANET_GOLDEN, "new hash: {off:#018x}");
    assert_ne!(hash_with("true"), AQUAPLANET_GOLDEN);
}

#[test]
fn the_planets_energy_and_water_budgets_close() {
    budgets_close(16, 90.0, |_| 0.0, FLAT, |_, _, _| ());
}

#[test]
fn the_planets_energy_and_water_budgets_close_with_land_tiles() {
    budgets_close(16, 90.0, continent_fraction, FLAT, |_, _, _| ());
}

#[test]
fn the_planets_energy_and_water_budgets_close_with_the_surface_air_on_a_lapse_rate() {
    // With land tiles, the surface air brought down from the bottom layer
    // along 6.5 K/km instead of the dry adiabat.
    let params = PhysicsParams {
        surface_layer: SurfaceLayerParams {
            air_lapse_rate: 6.5e-3,
            ..SurfaceLayerParams::default()
        },
        ..PhysicsParams::default()
    };
    budgets_close_with(params, 16, 90.0, continent_fraction, FLAT, |_, _, _| ());
}

/// Run `days` at frequency `k`, calling `each` after every step, and check
/// the planet's budgets over the run.
fn budgets_close(
    k: u32,
    days: f64,
    land: impl Fn(glam::DVec3) -> f64,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    budgets_close_with(PhysicsParams::default(), k, days, land, relief, each);
}

/// [`budgets_close`] with any physics.
fn budgets_close_with(
    params: PhysicsParams,
    k: u32,
    days: f64,
    land: impl Fn(glam::DVec3) -> f64,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    budgets_close_with_fixer(params, 1e-9, k, days, land, relief, each);
}

/// [`budgets_close_with`] with the humidity fixer allowed `fixer_limit` of
/// the water (1e-9 elsewhere).
fn budgets_close_with_fixer(
    params: PhysicsParams,
    fixer_limit: f64,
    k: u32,
    days: f64,
    land: impl Fn(glam::DVec3) -> f64,
    relief: impl Fn(glam::DVec3) -> (f64, f64),
    mut each: impl FnMut(&LayeredSemiImplicit, &MeshGeometry, f64),
) {
    // What the atmosphere (enthalpy and latent energy) and the ocean and
    // land gain equals sunlight absorbed minus longwave emitted (friction's
    // and diffusion's lost kinetic energy comes back as heat); only the
    // time-stepping error is left. A 50 m ocean starting at one uniform
    // temperature is still far from balance at the end of these runs, which
    // makes that error larger than the old 10 m slab's: −0.042 W/m² over 90
    // days (10 m: −0.022) and −0.064 over 425 days at 640 cells (10 m:
    // −0.024). It is not the ocean's transport: a 50 m slab with none gives
    // −0.064 too, and halving the step takes that to −0.022. The
    // atmosphere's water changes by evaporation minus precipitation (and
    // the time filter's trace), to round-off.
    let mut first = None;
    let mut last = None;
    let levels = Levels::new(&CLIMATE_LEVELS);
    run_over(params, k, days, levels, land, relief, |si, geometry, dt| {
        each(si, geometry, dt);
        let budget = si.model().forcing().unwrap().budget().unwrap();
        let row = (
            si.model().diagnostics(si.state()),
            si.energy_budget(),
            budget,
            si.steps() as f64 * dt,
            si.water(),
            si.water_budget(),
        );
        if first.is_none() {
            first = Some(row);
        }
        last = Some(row);
    });
    let ((d0, e0, b0, t0, w0, wb0), (d1, e1, b1, t1, w1, wb1)) = (first.unwrap(), last.unwrap());
    let area = 4.0 * std::f64::consts::PI * RADIUS * RADIUS;
    let wm2 = |j: f64| j / (t1 - t0) / area;
    let toa = (b1.absorbed - b0.absorbed) - (b1.outgoing - b0.outgoing);
    let uptake = (d1.energy - d0.energy) + (b1.stored - b0.stored) + LATENT_HEAT * (w1 - w0);
    // Friction's and diffusion's lost kinetic energy comes back as heat.
    let removed = (e1.forcing.kinetic - e0.forcing.kinetic)
        + (b1.dissipated - b0.dissipated)
        + (e1.diffusion.total() - e0.diffusion.total());
    let residual = toa - uptake + removed;
    eprintln!(
        "{days} days: net in at the top {:+.3} W/m², uptake {:+.3}, kinetic energy removed {:.3}, residual {:+.5}",
        wm2(toa),
        wm2(uptake),
        -wm2(removed),
        wm2(residual)
    );
    assert!(
        wm2(residual).abs() < 0.08,
        "residual {} W/m²",
        wm2(residual)
    );
    assert!((d1.mass / d0.mass - 1.0).abs() < 1e-13);

    let exchanged = (b1.evaporated - b0.evaporated) - (b1.precipitated - b0.precipitated);
    let (filter, fixer) = (wb1.filter - wb0.filter, wb1.fixer - wb0.fixer);
    let water_residual = (w1 - w0) - exchanged - filter - fixer;
    let mm_day = |kg: f64| kg / area / (t1 - t0) * DAY;
    eprintln!(
        "water: {:.1} kg/m², evaporation − precipitation {:+.4} mm/day, filter {:+.1e}, fixer {:+.1e}, residual {:+.1e} of the water",
        w1 / area,
        mm_day(exchanged),
        filter / w1,
        fixer / w1,
        water_residual / w1
    );
    assert!(
        water_residual.abs() < 1e-12 * w1,
        "water residual {water_residual:e} kg"
    );
    // The filter's trace wanders during spin-up, fully accounted for above.
    // Over the 50 m ocean: measured 6.1e-3 of the water at day 90 (the 10 m
    // slab's 1.6e-3), where the air has dried to 10 kg/m². Its sum grows with
    // the run: 2.1e-2 over 425 days at 640 cells (10 m: 7.3e-3).
    let filter_limit = 1e-2 * (days / 90.0).max(1.0);
    assert!(filter.abs() < filter_limit * w1 && fixer.abs() < fixer_limit * w1);

    // The land's share: atmosphere, soil, snow and what ran off together
    // change only by what the ocean tiles exchange with the air.
    let (soil, runoff) = (b1.soil_water - b0.soil_water, b1.runoff - b0.runoff);
    let snow = b1.snow - b0.snow;
    let ocean = b1.ocean_exchange - b0.ocean_exchange;
    let total_residual = (w1 - w0) + soil + snow + runoff - ocean - filter - fixer;
    eprintln!(
        "soil water {:+.4} mm/day, snow {:+.4} mm/day, runoff {:.4} mm/day, residual {:+.1e} of the water",
        mm_day(soil),
        mm_day(snow),
        mm_day(runoff),
        total_residual / w1
    );
    assert!(
        total_residual.abs() < 1e-11 * w1,
        "total residual {total_residual:e} kg"
    );
}

#[test]
fn the_runoff_per_cell_adds_up_to_the_budgets_runoff() {
    // Each cell's runoff since the start (per unit area of the whole cell),
    // summed over the planet's area, is the budget's runoff to round-off.
    let days = 30.0;
    let mut last = None;
    let levels = Levels::new(&CLIMATE_LEVELS);
    run_with(
        8,
        days,
        levels,
        continent_fraction,
        FLAT,
        |si, geometry, dt| {
            if (si.steps() as f64) * dt < days * DAY {
                return;
            }
            let forcing = si.model().forcing().unwrap();
            let fields = forcing.cell_fields();
            let total = &fields
                .iter()
                .find(|f| f.name == "land.runoff_total")
                .expect("the physics reports the runoff per cell")
                .values;
            let cells: f64 = total
                .iter()
                .zip(&geometry.cell_areas)
                .map(|(r, a)| r * a * RADIUS * RADIUS)
                .sum();
            last = Some((cells, forcing.budget().unwrap().runoff));
        },
    );
    let (cells, budget) = last.unwrap();
    eprintln!(
        "runoff over {days} days: {cells:.6e} kg from the cells, {budget:.6e} kg in the budget"
    );
    assert!(budget > 0.0, "no runoff");
    assert!(
        (cells - budget).abs() <= 1e-12 * budget,
        "the cells' runoff {cells:e} kg, the budget's {budget:e} kg"
    );
}

#[test]
fn the_cells_precipitation_and_evaporation_add_up_to_the_budgets() {
    // Each cell's precipitation and evaporation since the start (per unit
    // area of the whole cell), summed over the planet's area, is the
    // budget's own sum of them, after every step of 30 days over the
    // continent and the sea, and so over any span of steps: the change of
    // the cells' sum from step 6 to the end is the budget's change. Both
    // sides add the same products of area, step and rate, the cells' per
    // cell over the steps and then over the cells, the budget's over the
    // cells and then over the steps: they differ by the rounding of the two
    // orders of summation alone, at most about (steps + cells) × 1.1e-16 of
    // the sum (here 629 steps and 642 cells, 1.4e-13), which 1e-12 bounds
    // (the runoff's own test's bound; evaporation's dew, of the other sign,
    // is too small a share to matter). The
    // snowfall has no term of its own in the budget: in every cell it is
    // never negative and never more than the precipitation.
    let days = 30.0;
    let levels = Levels::new(&CLIMATE_LEVELS);
    let names = [
        "atm.precipitation_total",
        "atm.evaporation_total",
        "atm.snowfall_total",
    ];
    let mut at_six = None;
    let mut last = None;
    let mut checked = 0;
    run_with(
        8,
        days,
        levels,
        continent_fraction,
        FLAT,
        |si, geometry, _| {
            let forcing = si.model().forcing().unwrap();
            let fields = forcing.cell_fields();
            let total = |name: &str| {
                &fields
                    .iter()
                    .find(|f| f.name == name)
                    .unwrap_or_else(|| panic!("the physics reports {name} per cell"))
                    .values
            };
            let over_cells = |name: &str| -> f64 {
                total(name)
                    .iter()
                    .zip(&geometry.cell_areas)
                    .map(|(r, a)| r * a * RADIUS * RADIUS)
                    .sum()
            };
            let budget = forcing.budget().unwrap();
            let sums = [
                (over_cells(names[0]), budget.precipitated),
                (over_cells(names[1]), budget.evaporated),
            ];
            for ((cells, budget), name) in sums.iter().zip(names) {
                assert!(
                    (cells - budget).abs() <= 1e-12 * budget.abs(),
                    "step {}: {name}: the cells' {cells:e} kg, the budget's {budget:e} kg",
                    si.steps()
                );
            }
            let (precipitation, snowfall) = (total(names[0]), total(names[2]));
            for (s, p) in snowfall.iter().zip(precipitation) {
                assert!(
                    (0.0..=*p).contains(s),
                    "step {}: snowfall {s} kg/m², precipitation {p}",
                    si.steps()
                );
            }
            if si.steps() == 6 {
                at_six = Some(sums);
            }
            last = Some((sums, snowfall.iter().any(|&s| s > 0.0)));
            checked += 1;
        },
    );
    let (sums, snowed) = last.unwrap();
    let six = at_six.unwrap();
    for (((cells, budget), (cells_six, budget_six)), name) in sums.iter().zip(six).zip(names) {
        let (cells, budget) = (cells - cells_six, budget - budget_six);
        eprintln!(
            "{name} after step 6 to day {days}: {cells:.9e} kg from the cells, {budget:.9e} kg in \
             the budget, ratio - 1 {:.2e}",
            cells / budget - 1.0
        );
        assert!(budget > 0.0, "no {name}");
        assert!(
            (cells - budget).abs() <= 1e-12 * budget,
            "{name} after step 6: the cells' {cells:e} kg, the budget's {budget:e} kg"
        );
    }
    eprintln!("checked after each of {checked} steps");
    assert!(snowed, "no snow fell");
    assert!(checked > 6);
}

/// The default physics with `land.surface_resistance` at `resistance`
/// (s m⁻¹).
fn with_surface_resistance(params: PhysicsParams, resistance: f64) -> PhysicsParams {
    PhysicsParams {
        land: LandParams {
            surface_resistance: resistance,
            ..params.land
        },
        ..params
    }
}

#[test]
fn a_land_surface_resistance_leaves_the_aquaplanet_bit_for_bit() {
    // [`run`] with `land.surface_resistance` at 70 s/m: no land, no effect.
    let params = PhysicsParams {
        ocean: OceanParams::slab(10.0),
        ..PhysicsParams::default()
    };
    let params = with_surface_resistance(params, 70.0);
    let mut hash = 0;
    let levels = Levels::new(&CLIMATE_LEVELS);
    run_over(
        params,
        8,
        5.0,
        levels,
        |_| 0.0,
        FLAT,
        |si, _, _| hash = state_hash(si.state()),
    );
    assert_eq!(hash, AQUAPLANET_GOLDEN, "new hash: {hash:#018x}");
}

#[test]
fn a_dry_brightening_leaves_the_aquaplanet_bit_for_bit() {
    // [`run`] with `land.dry_brightening` at its anchored 0.207: no land, no
    // effect.
    let params = PhysicsParams {
        ocean: OceanParams::slab(10.0),
        ..PhysicsParams::default()
    };
    let params = PhysicsParams {
        land: LandParams {
            dry_brightening: 0.207,
            ..params.land
        },
        ..params
    };
    let mut hash = 0;
    let levels = Levels::new(&CLIMATE_LEVELS);
    run_over(
        params,
        8,
        5.0,
        levels,
        |_| 0.0,
        FLAT,
        |si, _, _| hash = state_hash(si.state()),
    );
    assert_eq!(hash, AQUAPLANET_GOLDEN, "new hash: {hash:#018x}");
}

#[test]
fn the_planets_energy_and_water_budgets_close_with_a_land_surface_resistance() {
    // [`the_planets_energy_and_water_budgets_close_with_land_tiles`] with
    // `land.surface_resistance` at 70 s/m, to the same tolerances.
    let params = with_surface_resistance(PhysicsParams::default(), 70.0);
    budgets_close_with(params, 16, 90.0, continent_fraction, FLAT, |_, _, _| ());
}

#[test]
fn the_cells_evaporation_adds_up_to_the_budgets_with_a_land_surface_resistance() {
    // [`the_cells_precipitation_and_evaporation_add_up_to_the_budgets`]'s
    // identity for the evaporation, with `land.surface_resistance` at 70
    // s/m: the cells' sum of `atm.evaporation_total` is the budget's
    // evaporated water after every step, and its change from step 6 to the
    // end is the budget's, to that test's 1e-12.
    let days = 30.0;
    let params = with_surface_resistance(PhysicsParams::default(), 70.0);
    let levels = Levels::new(&CLIMATE_LEVELS);
    let mut at_six = None;
    let mut last = None;
    run_over(
        params,
        8,
        days,
        levels,
        continent_fraction,
        FLAT,
        |si, geometry, _| {
            let forcing = si.model().forcing().unwrap();
            let fields = forcing.cell_fields();
            let total = &fields
                .iter()
                .find(|f| f.name == "atm.evaporation_total")
                .expect("the physics reports the evaporation per cell")
                .values;
            let cells: f64 = total
                .iter()
                .zip(&geometry.cell_areas)
                .map(|(r, a)| r * a * RADIUS * RADIUS)
                .sum();
            let budget = forcing.budget().unwrap().evaporated;
            assert!(
                (cells - budget).abs() <= 1e-12 * budget.abs(),
                "step {}: the cells' {cells:e} kg, the budget's {budget:e} kg",
                si.steps()
            );
            if si.steps() == 6 {
                at_six = Some((cells, budget));
            }
            last = Some((cells, budget));
        },
    );
    let ((cells, budget), (cells_six, budget_six)) = (last.unwrap(), at_six.unwrap());
    let (cells, budget) = (cells - cells_six, budget - budget_six);
    eprintln!(
        "evaporation after step 6 to day {days}: {cells:.9e} kg from the cells, {budget:.9e} kg \
         in the budget, ratio - 1 {:.2e}",
        cells / budget - 1.0
    );
    assert!(budget > 0.0, "no evaporation");
    assert!(
        (cells - budget).abs() <= 1e-12 * budget,
        "after step 6: the cells' {cells:e} kg, the budget's {budget:e} kg"
    );
}

#[test]
fn an_ocean_jump_moves_the_sea_and_stays_out_of_the_energy_budget() {
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 20.0,
        ..PlanetParams::earth()
    });
    let params = |jumps| PhysicsParams {
        spin_up: OceanSpinUp {
            jumps,
            ..OceanSpinUp::default()
        },
        ..PhysicsParams::default()
    };
    // A 20-day year, so the jump comes at the end of day 40.
    let with = budget_run(&planet, params(1), 45.0, |_| 0.0);
    let without = budget_run(&planet, params(0), 45.0, |_| 0.0);
    eprintln!(
        "residual {:+.5} W/m², without the jump {:+.5}",
        with.energy, without.energy
    );
    assert!(
        with.largest_change > 0.2,
        "largest step change {} K",
        with.largest_change
    );
    assert!(
        (40.0..40.1).contains(&with.largest_day),
        "at day {}",
        with.largest_day
    );
    // The jump adds tens of W/m² of heat over this run; none of it may show.
    assert!(
        (with.energy - without.energy).abs() < 0.03,
        "{} against {}",
        with.energy,
        without.energy
    );
}

#[test]
fn a_deep_ocean_jump_on_its_schedule_stays_out_of_the_energy_budget() {
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 20.0,
        ..PlanetParams::earth()
    });
    let params = |jumps| PhysicsParams {
        spin_up: OceanSpinUp {
            jumps,
            layers: JumpLayers::Deep,
            first_year: 3,
            every: 2,
            ..OceanSpinUp::default()
        },
        ..PhysicsParams::default()
    };
    // A 20-day year: measured over days 40–60, so the jump comes at the end
    // of day 60, not at day 40 as by default.
    let with = budget_run(&planet, params(1), 65.0, |_| 0.0);
    let without = budget_run(&planet, params(0), 65.0, |_| 0.0);
    eprintln!(
        "residual {:+.5} W/m², without the jump {:+.5}; deep layer's largest step change {:.3} K at day {:.2}",
        with.energy, without.energy, with.largest_deep_change, with.largest_deep_day
    );
    // Measured 0.88 K, against hundredths of a kelvin in a step.
    assert!(
        with.largest_deep_change > 0.05,
        "largest deep step change {} K",
        with.largest_deep_change
    );
    assert!(
        (60.0..60.1).contains(&with.largest_deep_day),
        "at day {}",
        with.largest_deep_day
    );
    assert!(
        (with.energy - without.energy).abs() < 0.03,
        "{} against {}",
        with.energy,
        without.energy
    );
}

#[test]
fn energy_and_water_close_through_freezing_and_melting() {
    // A dim planet with fast seasons and a shallow sea, so that it freezes
    // and thaws within the run.
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 40.0,
        luminosity: 0.9,
        ..PlanetParams::earth()
    });
    // One shallow layer, which can't carry currents: still water.
    let params = PhysicsParams {
        ocean: OceanParams {
            mixed_depth: 5.0,
            deep_depth: 0.0,
            ..OceanParams::still()
        },
        ..PhysicsParams::default()
    };
    let run = budget_run(&planet, params, 90.0, |_| 0.0);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, ice cover {:.3} to {:.3} of the planet",
        run.energy, run.water, run.least_ice, run.most_ice
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    assert!(run.most_ice > 0.05, "ice cover {}", run.most_ice);
    assert!(
        run.most_ice > run.least_ice + 0.005,
        "the ice never changed"
    );
}

#[test]
fn energy_and_water_close_as_land_becomes_an_ice_sheet() {
    // Polar land on a dim planet whose short year lets cells turn into ice
    // sheets within the run.
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 40.0,
        luminosity: 0.85,
        ..PlanetParams::earth()
    });
    let params = PhysicsParams {
        land: LandParams {
            snow_covering: 2.0,
            ice_sheet_years: 0.5,
            ice_sheet_start_temperature: 0.0,
            ..LandParams::default()
        },
        ..PhysicsParams::default()
    };
    let polar = |p: glam::DVec3| if p.z.abs() > 0.75 { 1.0 } else { 0.0 };
    let run = budget_run(&planet, params, 90.0, polar);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, ice sheets on {:.3} of the planet",
        run.energy, run.water, run.most_sheet
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    assert!(run.most_sheet > 0.02, "ice sheets {}", run.most_sheet);
}

#[test]
fn energy_and_water_close_with_a_seeded_ice_sheet() {
    // Everything starts colder than the threshold, so all the land starts
    // as ice sheet, and a pack this thin can melt away within the run.
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 40.0,
        ..PlanetParams::earth()
    });
    let params = PhysicsParams {
        land: LandParams {
            ice_sheet_start_temperature: 400.0,
            ice_sheet_start_pack: 30.0,
            ..LandParams::default()
        },
        ..PhysicsParams::default()
    };
    let polar = |p: glam::DVec3| if p.z.abs() > 0.75 { 1.0 } else { 0.0 };
    let run = budget_run(&planet, params, 45.0, polar);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, ice sheets on {:.3} of the planet",
        run.energy, run.water, run.most_sheet
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    assert!(run.most_sheet > 0.1, "ice sheets {}", run.most_sheet);
}

#[test]
fn energy_and_water_close_with_a_masked_ice_sheet_on_warm_land() {
    // The world says where its land ice starts: the tropical half of the
    // continent, which starts above freezing (the threshold of the
    // temperature rule is put out of reach, so the rule would seed
    // nothing). A pack this thin can melt away within the run.
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 40.0,
        ..PlanetParams::earth()
    });
    let params = PhysicsParams {
        land: LandParams {
            ice_sheet_start_temperature: 0.0,
            ice_sheet_start_pack: 30.0,
            ..LandParams::default()
        },
        ..PhysicsParams::default()
    };
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        vec![0.0; mesh.vertices().len()],
        vec![0.0; mesh.n_cells()],
    );
    let (_, start) = initial_state(&model, &planet, &params);
    assert!(start > 273.15, "the land starts at {start} K");
    let tropics = |p: glam::DVec3| p.z.abs() < 0.5;
    let run = budget_run_with_ice(&planet, params, 45.0, continent_fraction, Some(&tropics));
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, ice sheets on {:.3} of the planet",
        run.energy, run.water, run.most_sheet
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    assert!(run.most_sheet > 0.05, "ice sheets {}", run.most_sheet);
}

#[test]
fn energy_and_water_close_as_land_dries_and_brightens() {
    // The land's dry brightening at its anchored 0.207, on a planet whose
    // short year lets the land's year's mean wetness follow its soil as it
    // dries within the run, so the brightening acts.
    let (planet, _) = Planet::new(PlanetParams {
        year_days: 20.0,
        ..PlanetParams::earth()
    });
    let params = PhysicsParams {
        land: LandParams {
            dry_brightening: 0.207,
            ..LandParams::default()
        },
        ..PhysicsParams::default()
    };
    let run = budget_run(&planet, params, 90.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, the land's least year's mean \
         wetness {:.3}",
        run.energy, run.water, run.least_wetness_year
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    // Some land dried below the wetness at which it starts to brighten.
    let threshold = LandParams::default().dry_wetness;
    assert!(
        run.least_wetness_year < threshold,
        "the land's least year's mean wetness {}",
        run.least_wetness_year
    );
}

#[test]
fn energy_and_water_close_with_ekman_transport() {
    // The wind alone moves the ocean, against a continent's coasts.
    let params = PhysicsParams {
        ocean: OceanParams {
            ekman: Some(EkmanParams::default()),
            eddies: None,
            ..OceanParams::default()
        },
        ..PhysicsParams::default()
    };
    let run = budget_run(&Planet::earth(), params, 45.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, upwelling up to {:.1e} kg/m²/s",
        run.energy, run.water, run.most_upwelling
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    assert!(run.most_upwelling > 0.0, "the water never moved");
}

#[test]
fn energy_and_water_close_with_gyre_transport() {
    // The gyres alone move the ocean, round a continent: they answer the
    // running mean of the wind, so are most of the way up by the end.
    let params = PhysicsParams {
        ocean: OceanParams {
            ekman: None,
            eddies: None,
            gyres: Some(GyreParams::default()),
            ..OceanParams::default()
        },
        ..PhysicsParams::default()
    };
    let run = budget_run(&Planet::earth(), params, 45.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, gyre heating up to {:.1} W/m²",
        run.energy, run.water, run.most_gyre_heating
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
    assert!(run.most_gyre_heating > 0.5, "the gyres never moved heat");
}

#[test]
fn energy_and_water_close_with_eddy_transport() {
    // Eddies, the wind and the gyres move the ocean together, as by
    // default.
    let params = PhysicsParams::default();
    assert_eq!(
        params.ocean.eddies,
        Some(EddyParams::default()),
        "the default ocean has eddies"
    );
    let run = budget_run(&Planet::earth(), params, 45.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, upwelling up to {:.1e} kg/m²/s",
        run.energy, run.water, run.most_upwelling
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
}

#[test]
fn energy_and_water_close_with_the_physics_held_between_its_steps() {
    // As with eddy transport, with the moist physics and the surface fluxes
    // every two steps (the step is 4,114 s here, so 2 h rounds to two) and
    // held between: the held heat and water are what the surface and the
    // budgets count, though the surface pressure moves under them.
    let params = PhysicsParams {
        physics_interval: 2.0 * 3600.0,
        ..PhysicsParams::default()
    };
    let run = budget_run(&Planet::earth(), params, 45.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}, moist physics on {} of {} steps",
        run.energy, run.water, run.moisture_steps, run.steps
    );
    // Every second step (with a few more calls in the stepper's start).
    assert!(
        (run.steps / 2..run.steps / 2 + 20).contains(&run.moisture_steps),
        "not every second step"
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
}

#[test]
fn energy_and_water_close_with_the_boundary_top_bounded() {
    // As with the physics held, with the potential temperature carried
    // across the boundary layer's top kept within 4% of the leaving layer's:
    // the heat the bound returns leaves one layer for the other, so the
    // budgets close as tightly (measured: −0.063 W/m², against −0.085 with
    // the dynamics' own; the rest is the time stepping's, which moves with
    // the climate).
    let params = PhysicsParams {
        surface_layer: SurfaceLayerParams {
            top_excess: 0.04,
            ..SurfaceLayerParams::default()
        },
        ..PhysicsParams::default()
    };
    let run = budget_run(&Planet::earth(), params, 45.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}",
        run.energy, run.water
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
}

#[test]
fn energy_and_water_close_with_the_surface_air_on_a_lapse_rate() {
    // As with the boundary top bounded, with the surface air brought down
    // from the bottom layer along 6.5 K/km instead of the dry adiabat: the
    // surface fluxes change, but what the surface gives the air the air
    // takes, so the budgets close as tightly.
    let params = PhysicsParams {
        surface_layer: SurfaceLayerParams {
            air_lapse_rate: 6.5e-3,
            ..SurfaceLayerParams::default()
        },
        ..PhysicsParams::default()
    };
    let run = budget_run(&Planet::earth(), params, 45.0, continent_fraction);
    eprintln!(
        "energy residual {:+.5} W/m², water residual {:+.1e}",
        run.energy, run.water
    );
    assert!(
        run.energy.abs() < ENERGY_LIMIT,
        "energy residual {} W/m²",
        run.energy
    );
    assert!(run.water.abs() < 1e-11, "water residual {}", run.water);
}

#[test]
fn surface_air_on_a_lapse_rate_is_colder_and_takes_more_heat_and_water() {
    // The same state and surface, the surface warmer than the air: brought
    // down along 6.5 K/km the surface air is colder than on the dry
    // adiabat, so the surface gives it more sensible heat. Its specific
    // humidity is the bottom layer's either way (with
    // `surface_layer.air_humidity_profile` off, as here: it is on by default
    // since 2026-11-28), so the surface's humidity deficit is the same; the
    // denser, less stable air takes more latent heat too where water
    // evaporates.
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
    let (mut state, ts) = initial_state(&model, &planet, &PhysicsParams::default());
    let dt = LayeredSemiImplicit::stable_dt(&model, 120.0, 0.6);
    let dt = DAY / (DAY / dt).ceil();
    // Winds for the exchange.
    let layers = state.u.len();
    for (k, u) in state.u.iter_mut().enumerate() {
        for (e, u) in u.iter_mut().enumerate() {
            *u = 8.0 * fms_math::sin(0.37 * e as f64) * (layers - k) as f64 / layers as f64;
        }
    }
    let land: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|&p| continent_fraction(p))
        .collect();
    // Warmer than the single column's surface air (5 K above its surface),
    // more so in the tropics.
    let start: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|p| ts + 8.0 + 6.0 * (1.0 - p.z * p.z))
        .collect();
    let fields = |air_lapse_rate: f64| {
        let params = PhysicsParams {
            surface_layer: SurfaceLayerParams {
                air_lapse_rate,
                air_humidity_profile: false,
                ..SurfaceLayerParams::default()
            },
            ..PhysicsParams::default()
        };
        let physics = ColumnPhysics::with_land(
            &model,
            &planet,
            params.with_step(dt, planet.solar_day()),
            0.0,
            &state,
            start.clone(),
            land.clone(),
        );
        let fields = physics.cell_fields();
        let get = |name: &str| {
            fields
                .iter()
                .find(|f| f.name == name)
                .unwrap_or_else(|| panic!("no field {name}"))
                .values
                .clone()
        };
        (
            get("atm.surface_air_temperature"),
            get("atm.sensible_heat_flux"),
            get("atm.latent_heat_flux"),
        )
    };
    let (air_off, sensible_off, latent_off) = fields(0.0);
    let (air_on, sensible_on, latent_on) = fields(6.5e-3);
    let mut evaporating = 0;
    for i in 0..n_cells {
        assert!(start[i] > air_off[i], "{i}: the surface is warmer");
        assert!(air_on[i] < air_off[i], "{i}: {} {}", air_on[i], air_off[i]);
        assert!(
            sensible_off[i] > 0.0 && sensible_on[i] > sensible_off[i],
            "{i}: {} {}",
            sensible_on[i],
            sensible_off[i]
        );
        if latent_off[i] > 0.0 {
            evaporating += 1;
            assert!(
                latent_on[i] > latent_off[i],
                "{i}: {} {}",
                latent_on[i],
                latent_off[i]
            );
        }
    }
    assert_eq!(evaporating, n_cells, "the surface evaporates everywhere");
}

#[test]
fn with_the_humidity_profile_open_water_evaporates_less_into_moister_surface_air() {
    // The same state over an open sea warmer than the air, the surface air
    // on 6.5 K/km (the default): with `surface_layer.air_humidity_profile`
    // the surface air takes the bottom layer's relative humidity at its own
    // temperature, moister than the layer's mean, so the sea's humidity
    // deficit is smaller and it evaporates less. On is the default since
    // 2026-11-28; off is the model before, bit for bit.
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
    let (mut state, ts) = initial_state(&model, &planet, &PhysicsParams::default());
    let dt = LayeredSemiImplicit::stable_dt(&model, 120.0, 0.6);
    let dt = DAY / (DAY / dt).ceil();
    // Winds for the exchange.
    let layers = state.u.len();
    for (k, u) in state.u.iter_mut().enumerate() {
        for (e, u) in u.iter_mut().enumerate() {
            *u = 8.0 * fms_math::sin(0.37 * e as f64) * (layers - k) as f64 / layers as f64;
        }
    }
    let sea: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|p| ts + 8.0 + 6.0 * (1.0 - p.z * p.z))
        .collect();
    let latent = |params: PhysicsParams| {
        let physics = ColumnPhysics::new(
            &model,
            &planet,
            params.with_step(dt, planet.solar_day()),
            0.0,
            &state,
            sea.clone(),
        );
        physics
            .cell_fields()
            .into_iter()
            .find(|f| f.name == "atm.latent_heat_flux")
            .expect("no latent heat flux")
            .values
    };
    let with = |air_humidity_profile: bool| PhysicsParams {
        surface_layer: SurfaceLayerParams {
            air_humidity_profile,
            ..SurfaceLayerParams::default()
        },
        ..PhysicsParams::default()
    };
    let default = latent(PhysicsParams::default());
    let off = latent(with(false));
    let on = latent(with(true));
    assert_eq!(default, on, "on is the default");
    for i in 0..n_cells {
        assert!(off[i] > 0.0, "{i}: the sea evaporates");
        assert!(on[i] > 0.0 && on[i] < off[i], "{i}: {} {}", on[i], off[i]);
    }
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    eprintln!(
        "latent heat over the sea: {:.2} W/m² off, {:.2} W/m² with the profile",
        mean(&off),
        mean(&on)
    );
}

#[test]
fn six_layers_run_with_the_surface_air_on_a_lapse_rate() {
    // Ten days on the six layers with land, the surface air brought down
    // along 6.5 K/km: no blow-up, and every field finite.
    let params = PhysicsParams {
        surface_layer: SurfaceLayerParams {
            air_lapse_rate: 6.5e-3,
            ..SurfaceLayerParams::default()
        },
        ..PhysicsParams::default()
    };
    let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
    let mut finite = false;
    run_over(
        params,
        8,
        10.0,
        levels,
        continent_fraction,
        FLAT,
        |si, _, _| {
            finite = si
                .model()
                .forcing()
                .unwrap()
                .cell_fields()
                .iter()
                .all(|f| f.values.iter().all(|v| v.is_finite()));
        },
    );
    assert!(finite, "a field is not finite");
}

/// Uniform noise in −1 to 1, seeded by `seed`.
fn noise(n: usize, seed: u64) -> Vec<f64> {
    let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        })
        .collect()
}

#[test]
fn the_boundary_tops_bound_returns_the_excess_as_heat() {
    // For random states on three, six and five layers: the forcing's
    // tendency with a bound on the potential temperature carried across the
    // boundary layer's top less its tendency without one. Where the bound
    // does not bind nothing changes, bit for bit. Where it binds, the bottom
    // layer takes in or gives up air at the bounded value: with no excess
    // allowed, ascent no longer changes the layer's θ at all. The heat is
    // equal and opposite in the two lowest layers, and nothing else changes.
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let (nc, ne) = (mesh.n_cells(), mesh.n_edges());
    let land: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|&p| continent_fraction(p))
        .collect();
    let sets = [
        Levels::new(&[0.4, 0.85]),
        Levels::new(&CLIMATE_LEVELS),
        Levels::equal_mass(5),
    ];
    for (set, levels) in sets.into_iter().enumerate() {
        let n = levels.count();
        let (lowest, above) = (n - 1, n - 2);
        let model = LayeredModel::new(
            Operators::new(&mesh, &geometry, RADIUS),
            GRAVITY,
            Gas::EARTH_AIR,
            levels,
            mesh.vertices()
                .iter()
                .map(|p| 2.0 * planet.rotation_rate() * p.z)
                .collect(),
            vec![0.0; nc],
        );
        let ds = model.dsigma().to_vec();
        let (cp, g) = (model.gas().heat_capacity, model.gravity());
        // The single column's start, with random winds and θ.
        let (mut state, ts) = initial_state(&model, &planet, &PhysicsParams::default());
        let seed = 100 * set as u64;
        for k in 0..n {
            for (u, x) in state.u[k].iter_mut().zip(noise(ne, seed + k as u64)) {
                *u = 15.0 * x;
            }
            let ps = &state.ps;
            for (i, (t, x)) in state.theta_ps[k]
                .iter_mut()
                .zip(noise(nc, seed + 50 + k as u64))
                .enumerate()
            {
                *t += 8.0 * x * ps[i];
            }
        }
        let tendency = |top_excess: f64| {
            let params = PhysicsParams {
                surface_layer: SurfaceLayerParams {
                    top_excess,
                    top_profile: false,
                    ..SurfaceLayerParams::default()
                },
                ..PhysicsParams::default()
            };
            let mut physics = ColumnPhysics::with_land(
                &model,
                &planet,
                params,
                0.0,
                &state,
                vec![ts; nc],
                land.clone(),
            );
            let mut out = state.clone();
            out.ps.fill(0.0);
            for x in out
                .u
                .iter_mut()
                .chain(&mut out.theta_ps)
                .chain(&mut out.q_ps)
            {
                x.fill(0.0);
            }
            physics.add_tendency(&state, &mut out);
            out
        };
        let free = tendency(f64::INFINITY);
        for excess in [0.0, 0.02] {
            let out = tendency(excess);
            let top = TopCorrection::new(excess, model.levels(), model.gas(), g);
            // Nothing but θ in the two lowest layers changes.
            let same = |a: &LayeredState, b: &LayeredState| {
                a.u == b.u && a.q_ps == b.q_ps && a.theta_ps[..above] == b.theta_ps[..above]
            };
            assert!(same(&out, &free), "{n} layers, excess {excess}");
            // Columns where it does not bind, binds under ascent and binds
            // under descent; the worst relative errors; and the most the
            // layer above's θ differs from the mirror of the bottom layer's.
            let mut columns = [0; 3];
            let (mut worst_bottom, mut worst_above, mut worst_heat): (f64, f64, f64) =
                (0.0, 0.0, 0.0);
            let mut mirror: f64 = 0.0;
            for i in 0..nc {
                let ps = state.ps[i];
                let exner = model.layer_exner(ps);
                let theta = |k: usize| state.theta_ps[k][i] / ps;
                let (upper, low) = (theta(above), theta(lowest));
                let hat = 0.5 * (upper + low);
                let change = |k: usize| out.theta_ps[k][i] - free.theta_ps[k][i];
                let scale = |k: usize| out.theta_ps[k][i].abs() + free.theta_ps[k][i].abs();
                let h = top.heat(model.operators(), &state, i, exner[lowest]);
                let parts = model.bottom_layer_advection(&state, i);
                let w = parts.mass_flux;
                let leaving = if w < 0.0 { low } else { upper };
                if (hat - leaving).abs() <= excess * leaving {
                    columns[0] += 1;
                    assert_eq!(h, 0.0);
                    for k in [above, lowest] {
                        assert_eq!(out.theta_ps[k][i], free.theta_ps[k][i]);
                    }
                    continue;
                }
                columns[if w < 0.0 { 1 } else { 2 }] += 1;
                let face = leaving + (excess * leaving).copysign(hat - leaving);
                // The bottom layer takes the air crossing its top at `face`:
                // under ascent, W ε θ_L by the sign of the jump.
                let bottom = change(lowest) * ds[lowest] + parts.vertical;
                let error = (bottom - w * (face - low)).abs()
                    / (scale(lowest) * ds[lowest] + parts.vertical.abs());
                worst_bottom = worst_bottom.max(error);
                // The layer above gives up the same heat, `W (face − θ̂)` in
                // the bottom layer's Θ, so its own Θ by `P_L / P_{L−1}`.
                let d = w * (face - hat);
                let given = change(above) * ds[above];
                let expected = -d * exner[lowest] / exner[above];
                let error = (given - expected).abs() / (scale(above) * ds[above] + expected.abs());
                worst_above = worst_above.max(error);
                if w > 0.0 {
                    // Its net change from the air leaving its bottom, against
                    // the mirror `W ε θ_{L−1}` of the bottom layer's under
                    // ascent, as a share of the correction.
                    let net = -w * (hat - upper) + given;
                    let mirrored = -w * (face - upper);
                    mirror = mirror.max((net - mirrored).abs() / d.abs());
                }
                let heat = |k: usize| change(k) * ds[k] * cp * exner[k] / g;
                let heat_scale = |k: usize| scale(k) * ds[k] * cp * exner[k] / g;
                let error = [
                    (heat(lowest) - h).abs(),
                    (heat(above) + h).abs(),
                    (heat(lowest) + heat(above)).abs(),
                ]
                .into_iter()
                .fold(0.0, f64::max)
                    / (heat_scale(lowest) + heat_scale(above) + h.abs());
                worst_heat = worst_heat.max(error);
            }
            eprintln!(
                "{n} layers, excess {excess}: columns free, binding rising, binding sinking \
                 {columns:?}; worst relative error {worst_bottom:.1e} in the bottom layer, \
                 {worst_above:.1e} in the layer above, {worst_heat:.1e} in the heat; the layer \
                 above's θ off its mirror by up to {mirror:.3} of the correction"
            );
            if excess == 0.0 {
                assert!(columns[0] == 0, "{n} layers: {columns:?}");
            } else {
                assert!(columns[0] > nc / 10, "{n} layers: {columns:?}");
            }
            assert!(
                columns[1] > nc / 10 && columns[2] > nc / 10,
                "{n} layers, excess {excess}: {columns:?}"
            );
            for worst in [worst_bottom, worst_above, worst_heat] {
                assert!(worst < 1e-12, "{n} layers, excess {excess}: {worst:e}");
            }
        }
    }
}

#[test]
fn the_top_profile_moves_heat_and_water_between_the_two_lowest_layers_only() {
    // For a random state on six layers: the forcing's tendency with
    // `surface_layer.top_profile` less its tendency without. Only θ and q
    // in the two lowest layers change, and in every column the heat and
    // water the bottom layer gains the layer above loses.
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let (nc, ne) = (mesh.n_cells(), mesh.n_edges());
    let land: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|&p| continent_fraction(p))
        .collect();
    let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
    let n = levels.count();
    let (lowest, above) = (n - 1, n - 2);
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        levels,
        mesh.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        vec![0.0; nc],
    );
    let ds = model.dsigma().to_vec();
    let (cp, g) = (model.gas().heat_capacity, model.gravity());
    let (mut state, ts) = initial_state(&model, &planet, &PhysicsParams::default());
    for k in 0..n {
        for (u, x) in state.u[k].iter_mut().zip(noise(ne, 700 + k as u64)) {
            *u = 15.0 * x;
        }
        let ps = &state.ps;
        for (i, (t, x)) in state.theta_ps[k]
            .iter_mut()
            .zip(noise(nc, 750 + k as u64))
            .enumerate()
        {
            *t += 4.0 * x * ps[i];
        }
    }
    let tendency = |top_profile: bool| {
        let params = PhysicsParams {
            surface_layer: SurfaceLayerParams {
                top_profile,
                air_lapse_rate: 0.0065,
                ..SurfaceLayerParams::default()
            },
            ..PhysicsParams::default()
        };
        let mut physics = ColumnPhysics::with_land(
            &model,
            &planet,
            params,
            0.0,
            &state,
            vec![ts; nc],
            land.clone(),
        );
        let mut out = state.clone();
        out.ps.fill(0.0);
        for x in out
            .u
            .iter_mut()
            .chain(&mut out.theta_ps)
            .chain(&mut out.q_ps)
        {
            x.fill(0.0);
        }
        physics.add_tendency(&state, &mut out);
        out
    };
    let (off, on) = (tendency(false), tendency(true));
    assert!(
        on.u == off.u
            && on.ps == off.ps
            && on.theta_ps[..above] == off.theta_ps[..above]
            && on.q_ps[..above] == off.q_ps[..above]
    );
    let (mut changed, mut worst_heat, mut worst_water): (usize, f64, f64) = (0, 0.0, 0.0);
    for i in 0..nc {
        let exner = model.layer_exner(state.ps[i]);
        let heat = |x: &LayeredState, k: usize| x.theta_ps[k][i] * ds[k] * cp * exner[k] / g;
        let water = |x: &LayeredState, k: usize| x.q_ps[k][i] * ds[k];
        let gained = heat(&on, lowest) - heat(&off, lowest);
        let lost = heat(&off, above) - heat(&on, above);
        let scale: f64 = [lowest, above]
            .iter()
            .map(|&k| heat(&on, k).abs() + heat(&off, k).abs())
            .sum();
        worst_heat = worst_heat.max((gained - lost).abs() / scale);
        let gained_water = water(&on, lowest) - water(&off, lowest);
        let lost_water = water(&off, above) - water(&on, above);
        let scale: f64 = [lowest, above]
            .iter()
            .map(|&k| water(&on, k).abs() + water(&off, k).abs())
            .sum();
        worst_water = worst_water.max((gained_water - lost_water).abs() / scale);
        if gained != 0.0 || gained_water != 0.0 {
            changed += 1;
        }
    }
    eprintln!(
        "{changed} of {nc} columns change; worst relative imbalance {worst_heat:.1e} in heat, \
         {worst_water:.1e} in water"
    );
    assert!(changed > nc / 2, "{changed} of {nc}");
    assert!(
        worst_heat < 1e-12 && worst_water < 1e-12,
        "{worst_heat:e} {worst_water:e}"
    );
}

#[test]
fn the_top_interface_profile_moves_heat_between_the_top_two_layers_only() {
    // For a random state on six layers, with the top layer's profile capped
    // and not: the forcing's tendency with `radiation.top_interface_profile`
    // less its tendency without. Only θ in the top two layers changes; in
    // every column the heat layer 1 gains the top layer loses, and it is
    // `TopInterface::heat` of the core's mass flux across their interface
    // (recovered from the top layer's θ tendency,
    // `W₀ θ̂₀ = −∇·(F₀ θ₀,ₑ) − δσ₀ ∂Θ₀/∂t`); the heating by process reports
    // it under `top_bound`.
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let (nc, ne) = (mesh.n_cells(), mesh.n_edges());
    let land: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|&p| continent_fraction(p))
        .collect();
    let levels = Levels::new(&[0.25, 0.4, 0.55, 0.7, 0.85]);
    let n = levels.count();
    let mut model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        levels.clone(),
        mesh.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        vec![0.0; nc],
    );
    let ds = model.dsigma().to_vec();
    let (gas, g) = (model.gas(), model.gravity());
    let cp = gas.heat_capacity;
    let (mut state, ts) = initial_state(&model, &planet, &PhysicsParams::default());
    for k in 0..n {
        for (u, x) in state.u[k].iter_mut().zip(noise(ne, 800 + k as u64)) {
            *u = 15.0 * x;
        }
        let ps = &state.ps;
        for (i, (t, x)) in state.theta_ps[k]
            .iter_mut()
            .zip(noise(nc, 850 + k as u64))
            .enumerate()
        {
            *t += 4.0 * x * ps[i];
        }
    }
    let mut dynamics = state.clone();
    model.tendency(&state, &mut dynamics);
    let ops = model.operators();
    for capped_top_profile in [false, true] {
        let radiation = |top_interface_profile: bool| RadiationParams {
            capped_top_profile,
            top_interface_profile,
            ..RadiationParams::default()
        };
        let tendency = |top_interface_profile: bool| {
            let params = PhysicsParams {
                radiation: radiation(top_interface_profile),
                ..PhysicsParams::default()
            };
            let mut physics = ColumnPhysics::with_land(
                &model,
                &planet,
                params,
                0.0,
                &state,
                vec![ts; nc],
                land.clone(),
            );
            let mut out = state.clone();
            out.ps.fill(0.0);
            for x in out
                .u
                .iter_mut()
                .chain(&mut out.theta_ps)
                .chain(&mut out.q_ps)
            {
                x.fill(0.0);
            }
            physics.add_tendency(&state, &mut out);
            let heating = physics.layer_heating(&state).unwrap();
            (out, heating)
        };
        let ((off, off_heating), (on, on_heating)) = (tendency(false), tendency(true));
        assert!(
            on.u == off.u
                && on.ps == off.ps
                && on.q_ps == off.q_ps
                && on.theta_ps[2..] == off.theta_ps[2..],
            "capped {capped_top_profile}"
        );
        let params = radiation(true);
        let interface = TopInterface::new(&params, gas, &levels, g);
        let top_bound = on_heating
            .names
            .iter()
            .position(|&name| name == "top_bound")
            .unwrap();
        let (mut changed, mut rising, mut sinking) = (0, 0, 0);
        let (mut worst_balance, mut worst_heat, mut worst_report): (f64, f64, f64) =
            (0.0, 0.0, 0.0);
        for i in 0..nc {
            let ps = state.ps[i];
            let (mut exner, mut bottom) = (vec![0.0; n], vec![0.0; n]);
            levels.exner_into(gas, ps, &mut exner, &mut bottom);
            let heat = |x: &LayeredState, k: usize| x.theta_ps[k][i] * ds[k] * cp * exner[k] / g;
            let gained = heat(&on, 1) - heat(&off, 1);
            let lost = heat(&off, 0) - heat(&on, 0);
            let scale: f64 = [0, 1]
                .iter()
                .map(|&k| heat(&on, k).abs() + heat(&off, k).abs())
                .sum();
            worst_balance = worst_balance.max((gained - lost).abs() / scale);
            if gained != 0.0 {
                changed += 1;
            }
            // The core's mass flux across interface 0.
            let theta: Vec<f64> = (0..n).map(|k| state.theta_ps[k][i] / ps).collect();
            let advected = ops.divergence_at(i, |e| {
                let flux = ds[0] * ops.cell_to_edge_at(e, |c| state.ps[c]) * state.u[0][e];
                flux * ops.cell_to_edge_at(e, |c| state.theta_ps[0][c] / state.ps[c])
            });
            let stored = ds[0] * dynamics.theta_ps[0][i];
            let hat = 0.5 * (theta[0] + theta[1]);
            let w = (-advected - stored) / hat;
            let w_scale = (advected.abs() + stored.abs()) / hat;
            if w.abs() < 1e-9 * w_scale {
                continue;
            }
            if w < 0.0 {
                rising += 1;
            } else {
                sinking += 1;
            }
            let expected = interface.heat(ps, (&theta, &exner), bottom[0], w);
            // `θ_face − θ̂`, and the heat's scale from the flux's.
            let jump = expected / (cp * bottom[0] * w / g);
            let heat_scale = cp * bottom[0] * w_scale * jump.abs() / g + expected.abs();
            worst_heat = worst_heat.max((gained - expected).abs() / heat_scale);
            // Reported in K/day: zero in these layers without it.
            let per_flux = g / (cp * ps) * 86_400.0;
            for (k, sign) in [(0, -1.0), (1, 1.0)] {
                assert_eq!(off_heating.value(top_bound, k, i), 0.0);
                let reported = on_heating.value(top_bound, k, i);
                let expected = sign * gained * per_flux / ds[k];
                worst_report = worst_report
                    .max((reported - expected).abs() / (reported.abs() + scale * per_flux / ds[k]));
            }
        }
        eprintln!(
            "capped {capped_top_profile}: {changed} of {nc} columns change ({rising} rising, \
             {sinking} sinking); worst relative error {worst_balance:.1e} in the balance, \
             {worst_heat:.1e} in the heat, {worst_report:.1e} in the report"
        );
        assert!(changed > nc / 2, "{changed} of {nc}");
        assert!(rising > nc / 10 && sinking > nc / 10, "{rising} {sinking}");
        assert!(worst_balance < 1e-12, "{worst_balance:e}");
        assert!(worst_heat < 1e-12, "{worst_heat:e}");
        assert!(worst_report < 1e-12, "{worst_report:e}");
    }
}

#[test]
fn the_oceans_earth_turns_as_the_planets_does() {
    // So that the eddy coefficients are exactly their Earth values on Earth.
    assert_eq!(Planet::earth().rotation_rate(), EARTH_ROTATION);
}

/// The budgets of a run on [`CLIMATE_LEVELS`] at 642 cells.
struct BudgetRun {
    /// Energy residual (W/m²).
    energy: f64,
    /// Water residual, as a share of the atmosphere's water.
    water: f64,
    /// The sea's largest change in one step (K), and its day.
    largest_change: f64,
    largest_day: f64,
    /// The deep layer's largest change in one step (K), and its day.
    largest_deep_change: f64,
    largest_deep_day: f64,
    /// The least and most of the planet under ice (after the first day).
    least_ice: f64,
    most_ice: f64,
    /// The most of the planet that was ever ice sheet.
    most_sheet: f64,
    /// The fastest upwelling anywhere (kg m⁻² s⁻¹).
    most_upwelling: f64,
    /// The strongest heating or cooling by the gyres anywhere (W m⁻²).
    most_gyre_heating: f64,
    /// Steps, and how many of them ran the moist physics.
    steps: u64,
    moisture_steps: u64,
    /// The least year's mean wetness of the land (`land.wetness_year`)
    /// anywhere, after any step; infinite where it is not published.
    least_wetness_year: f64,
}

fn budget_run(
    planet: &Planet,
    params: PhysicsParams,
    days: f64,
    land: impl Fn(glam::DVec3) -> f64,
) -> BudgetRun {
    budget_run_with_ice(planet, params, days, land, None)
}

/// [`budget_run`], with the land ice started where `ice` says
/// ([`run_on_with_ice`]).
fn budget_run_with_ice(
    planet: &Planet,
    params: PhysicsParams,
    days: f64,
    land: impl Fn(glam::DVec3) -> f64,
    ice: Option<IceStart>,
) -> BudgetRun {
    let mut first = None;
    let mut last = None;
    let (mut previous, mut largest, mut when): (Option<Vec<f64>>, f64, f64) = (None, 0.0, 0.0);
    let (mut previous_deep, mut largest_deep, mut when_deep): (Option<Vec<f64>>, f64, f64) =
        (None, 0.0, 0.0);
    let (mut least_ice, mut most_ice) = (f64::INFINITY, 0.0f64);
    let mut most_sheet = 0.0f64;
    let mut most_upwelling = 0.0f64;
    let mut most_gyre_heating = 0.0f64;
    let (mut steps, mut moisture_steps) = (0, 0);
    let mut least_wetness_year = f64::INFINITY;
    let levels = Levels::new(&CLIMATE_LEVELS);
    run_on_with_ice(
        planet,
        params,
        8,
        days,
        levels,
        land,
        ice,
        FLAT,
        |si, geometry, dt| {
            let forcing = si.model().forcing().unwrap();
            let row = (
                si.model().diagnostics(si.state()),
                si.energy_budget(),
                forcing.budget().unwrap(),
                si.steps() as f64 * dt,
                si.water(),
                si.water_budget(),
            );
            first.get_or_insert(row);
            last = Some(row);
            steps = si.steps();
            moisture_steps = si.timings().calls(fms_atmos::Phase::Moisture);
            let fields = forcing.cell_fields();
            let field = |name: &str| &fields.iter().find(|f| f.name == name).unwrap().values;
            let sea = field("ocean.mixed_temperature");
            if let Some(before) = &previous {
                let change = sea
                    .iter()
                    .zip(before)
                    .map(|(a, b): (&f64, &f64)| (a - b).abs())
                    .fold(0.0, f64::max);
                if change > largest {
                    (largest, when) = (change, row.3 / DAY);
                }
            }
            previous = Some(sea.clone());
            let deep = field("ocean.deep_temperature");
            if let Some(before) = &previous_deep {
                let change = deep
                    .iter()
                    .zip(before)
                    .map(|(a, b): (&f64, &f64)| (a - b).abs())
                    .fold(0.0, f64::max);
                if change > largest_deep {
                    (largest_deep, when_deep) = (change, row.3 / DAY);
                }
            }
            previous_deep = Some(deep.clone());
            let sheet = field("land.ice_sheet")
                .iter()
                .zip(&geometry.cell_areas)
                .map(|(f, a)| f * a)
                .sum::<f64>()
                / (4.0 * std::f64::consts::PI);
            most_sheet = most_sheet.max(sheet);
            most_upwelling = field("ocean.upwelling")
                .iter()
                .fold(most_upwelling, |a, &w| a.max(w));
            most_gyre_heating = field("ocean.gyre_heating")
                .iter()
                .fold(most_gyre_heating, |a, &q| a.max(q.abs()));
            if let Some(w) = fields.iter().find(|f| f.name == "land.wetness_year") {
                least_wetness_year = w.values.iter().fold(least_wetness_year, |a, &w| a.min(w));
            }
            if row.3 > DAY {
                let ice = field("ocean.ice_fraction")
                    .iter()
                    .zip(&geometry.cell_areas)
                    .map(|(f, a)| f * a)
                    .sum::<f64>()
                    / (4.0 * std::f64::consts::PI);
                least_ice = least_ice.min(ice);
                most_ice = most_ice.max(ice);
            }
        },
    );
    let ((d0, e0, b0, t0, w0, wb0), (d1, e1, b1, t1, w1, wb1)) = (first.unwrap(), last.unwrap());
    let area = 4.0 * std::f64::consts::PI * RADIUS * RADIUS;
    let toa = (b1.absorbed - b0.absorbed) - (b1.outgoing - b0.outgoing);
    let uptake = (d1.energy - d0.energy) + (b1.stored - b0.stored) + LATENT_HEAT * (w1 - w0);
    let removed = (e1.forcing.kinetic - e0.forcing.kinetic)
        + (b1.dissipated - b0.dissipated)
        + (e1.diffusion.total() - e0.diffusion.total());
    let water = (w1 - w0) - (b1.ocean_exchange - b0.ocean_exchange)
        + (b1.soil_water - b0.soil_water)
        + (b1.snow - b0.snow)
        + (b1.runoff - b0.runoff)
        - (wb1.filter - wb0.filter)
        - (wb1.fixer - wb0.fixer);
    BudgetRun {
        energy: (toa - uptake + removed) / (t1 - t0) / area,
        water: water / w1,
        largest_change: largest,
        largest_day: when,
        largest_deep_change: largest_deep,
        largest_deep_day: when_deep,
        least_ice,
        most_ice,
        most_sheet,
        most_upwelling,
        most_gyre_heating,
        steps,
        moisture_steps,
        least_wetness_year,
    }
}

#[test]
fn the_latitude_start_keeps_the_mean_and_warms_the_equator() {
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        vec![0.0; mesh.n_vertices()],
        vec![0.0; mesh.n_cells()],
    );
    let params = PhysicsParams::default();
    let start = initial_surface_temperature_by_latitude(&model, &planet, &params, 288.0);
    let total: f64 = geometry.cell_areas.iter().sum();
    let mean = start
        .iter()
        .zip(&geometry.cell_areas)
        .map(|(t, a)| t * a)
        .sum::<f64>()
        / total;
    assert!((mean - 288.0).abs() < 1e-9, "mean {mean}");
    let at = |z: f64| {
        let centers = mesh.cell_centers();
        let i = (0..centers.len())
            .min_by(|&a, &b| {
                (centers[a].z - z)
                    .abs()
                    .total_cmp(&(centers[b].z - z).abs())
            })
            .unwrap();
        start[i]
    };
    assert!((295.0..301.0).contains(&at(0.0)), "equator {}", at(0.0));
    assert!((262.0..275.0).contains(&at(1.0)), "pole {}", at(1.0));
}

/// The start (over a ridge, so the columns at height are built too) is the
/// same bit for bit whether or not the top layer's in-layer profile is
/// capped, though the cap changes the fixed humidity it would give.
#[test]
fn the_start_does_not_depend_on_the_capped_top_profile() {
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let levels = Levels::new(&CLIMATE_LEVELS);
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        levels.clone(),
        vec![0.0; mesh.n_vertices()],
        mesh.cell_centers()
            .iter()
            .map(|&p| GRAVITY * ridge(p).1)
            .collect(),
    );
    let mut off = PhysicsParams::default();
    off.radiation.capped_top_profile = false;
    let mut on = off;
    on.radiation.capped_top_profile = true;
    let (a, ts_a) = initial_state(&model, &planet, &off);
    let (b, ts_b) = initial_state(&model, &planet, &on);
    assert_eq!(state_hash(&a), state_hash(&b));
    assert_eq!(ts_a.to_bits(), ts_b.to_bits());
    let theta: Vec<f64> = (0..levels.count())
        .map(|k| a.theta_ps[k][0] / a.ps[0])
        .collect();
    let q =
        |p: &PhysicsParams| fixed_humidity(p, Gas::EARTH_AIR, &levels, GRAVITY, a.ps[0], &theta);
    assert_ne!(q(&off)[0], q(&on)[0]);
}

/// The start takes the run's `lapse_rate_with_gravity`: on a planet of
/// gravity 3.7, its surface temperature is the single column's own
/// equilibrium with the switch as the run has it.
#[test]
fn the_start_takes_the_runs_lapse_rate_with_gravity() {
    let g = 3.7;
    let (planet, _) = Planet::new(PlanetParams {
        gravity: g,
        ..PlanetParams::earth()
    });
    let (mesh, _) = SphereMesh::centroidal(4, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        g,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        vec![0.0; mesh.n_vertices()],
        vec![0.0; mesh.n_cells()],
    );
    let column = |on: bool| {
        let mut c = SingleColumn::earth(planet.mean_flux());
        c.ps = planet.params().surface_pressure;
        c.gravity = g;
        c.params.lapse_rate_with_gravity = on;
        c.equilibrium().surface_temperature
    };
    for on in [false, true] {
        let params = PhysicsParams {
            lapse_rate_with_gravity: on,
            ..PhysicsParams::default()
        };
        let (_, ts) = initial_state(&model, &planet, &params);
        assert_eq!(ts.to_bits(), column(on).to_bits(), "switch {on}: {ts} K");
    }
    assert_ne!(column(false), column(true));
}

#[test]
fn a_year_on_land_swings_more_than_ocean_and_snow_comes_and_goes() {
    // A year after two months of spin-up, in the mid-latitudes of the
    // continent and of the ocean around it. Melting happens here, so the
    // budgets are checked across it.
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let band = |p: &glam::DVec3| (30.0..60.0).contains(&fms_math::asin(p.z).abs().to_degrees());
    let cells = |tile: f64| -> Vec<usize> {
        (0..mesh.n_cells())
            .filter(|&i| {
                let p = mesh.cell_centers()[i];
                continent_fraction(p) == tile && band(&p)
            })
            .collect()
    };
    let (land, ocean) = (cells(1.0), cells(0.0));
    assert!(land.len() >= 8 && ocean.len() >= 8);
    let spin_up = 60.0;
    let days = spin_up + 365.0;
    let mut record: Vec<Vec<f64>> = vec![Vec::new(); mesh.n_cells()];
    let mut per_day = 0;
    let (mut driest, mut wettest) = (f64::MAX, f64::MIN);
    let (mut most_snow, mut least_snow) = (vec![f64::MIN; land.len()], vec![f64::MAX; land.len()]);
    // The humidity fixer may take 1e-5 of the water here: it was exactly zero
    // on the defaults before 2026-11-28 by this run's luck; on the defaults
    // since it is 2.3e-6 of the water in the year, and each of five of the
    // eleven changed parameters alone makes it non-zero (5e-8 to 1.4e-6).
    // The filter is 5.2e-3, so the fixer stays a trace beside it.
    let params = PhysicsParams::default();
    budgets_close_with_fixer(
        params,
        1e-5,
        8,
        days,
        continent_fraction,
        FLAT,
        |si, _, dt| {
            per_day = (DAY / dt).round() as usize;
            let fields = si.model().forcing().unwrap().cell_fields();
            let water = fields.iter().find(|f| f.name == "land.soil_water").unwrap();
            for &i in &land {
                driest = driest.min(water.values[i]);
                wettest = wettest.max(water.values[i]);
            }
            if si.steps() as f64 * dt <= spin_up * DAY {
                return;
            }
            let snow = fields.iter().find(|f| f.name == "land.snow").unwrap();
            for (j, &i) in land.iter().enumerate() {
                most_snow[j] = most_snow[j].max(snow.values[i]);
                least_snow[j] = least_snow[j].min(snow.values[i]);
            }
            let ts = fields
                .iter()
                .find(|f| f.name == "rad.surface_temperature")
                .unwrap();
            for &i in land.iter().chain(&ocean) {
                record[i].push(ts.values[i]);
            }
        },
    );
    // The bucket stays within its limits and really does limit evaporation
    // somewhere: it starts at the critical level, 112.5 kg/m².
    let capacity = PhysicsParams::default().land.soil_water_capacity;
    eprintln!("soil water over mid-latitude land: {driest:.1} to {wettest:.1} kg/m²");
    assert!(driest >= 0.0 && wettest <= capacity + 1e-9);
    assert!(driest < 0.5 * capacity, "the soil never dried: {driest}");
    let average = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
    let (most, least) = (average(&most_snow), average(&least_snow));
    eprintln!(
        "snow over mid-latitude land: {least:.2} at the year's least, {most:.1} kg/m² at its most"
    );
    assert!(most > 5.0, "no winter snow: {most}");
    assert!(least < 0.5, "the snow never melted: {least}");
    let range = |x: &[f64]| {
        let max = x.iter().copied().fold(f64::MIN, f64::max);
        let min = x.iter().copied().fold(f64::MAX, f64::min);
        max - min
    };
    let mean = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
    let daily = |i: usize| {
        mean(
            &record[i]
                .chunks_exact(per_day)
                .map(range)
                .collect::<Vec<_>>(),
        )
    };
    let seasonal = |i: usize| {
        range(
            &record[i]
                .chunks_exact(10 * per_day)
                .map(mean)
                .collect::<Vec<_>>(),
        )
    };
    let over = |cells: &[usize], f: &dyn Fn(usize) -> f64| {
        cells.iter().map(|&i| f(i)).sum::<f64>() / cells.len() as f64
    };
    let (land_day, ocean_day) = (over(&land, &daily), over(&ocean, &daily));
    let (land_year, ocean_year) = (over(&land, &seasonal), over(&ocean, &seasonal));
    eprintln!(
        "daily range: land {land_day:.2} K, ocean {ocean_day:.2} K; \
         seasonal range: land {land_year:.1} K, ocean {ocean_year:.1} K"
    );
    assert!(
        land_day > 3.0 * ocean_day,
        "daily: land {land_day}, ocean {ocean_day}"
    );
    // Measured over the 50 m ocean: seasonal land 44.4 K, ocean 8.6 K, and
    // daily 10.3 K and 0.06 K.
    assert!(
        land_year > 3.0 * ocean_year,
        "seasonal: land {land_year}, ocean {ocean_year}"
    );
}

/// The sub-grid height spread and mean height (m) of a north–south ridge
/// along the prime meridian.
fn ridge(p: glam::DVec3) -> (f64, f64) {
    let lon = fms_math::atan2(p.y, p.x).to_degrees() / 8.0;
    let shape = fms_math::exp(-0.5 * lon * lon);
    (800.0 * shape, 2500.0 * shape)
}

#[test]
fn wind_up_a_slope_rains_on_the_windward_side_and_not_the_lee() {
    // A steady 10 m/s westerly in the boundary layer, on an all-land world
    // with the ridge's slope, and one evaluation of the physics.
    const WIND: f64 = 10.0;
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(16, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let params = PhysicsParams::default();
    let centers = mesh.cell_centers();
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        mesh.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        vec![0.0; mesh.n_cells()],
    );
    let (mut state, ts) = initial_state(&model, &planet, &params);
    for (u, edge) in state.u[CLIMATE_LEVELS.len()].iter_mut().zip(mesh.edges()) {
        let [a, b] = edge.cells.map(|c| centers[c as usize]);
        let east = glam::DVec3::Z.cross(a + b).normalize();
        *u = WIND * east.dot((b - a).normalize());
    }
    let mut physics = ColumnPhysics::with_land(
        &model,
        &planet,
        params,
        0.0,
        &state,
        vec![ts; mesh.n_cells()],
        vec![1.0; mesh.n_cells()],
    )
    .with_relief(
        centers.iter().map(|&p| ridge(p).0).collect(),
        &centers.iter().map(|&p| ridge(p).1).collect::<Vec<_>>(),
    );
    // The fluxes hold the ascent, so they need the relief first.
    physics.advance(&state, 1.0);
    let mut tendency = state.clone();
    physics.add_tendency(&state, &mut tendency);
    let fields = physics.cell_fields();
    let rain = &fields
        .iter()
        .find(|f| f.name == "atm.orographic_precipitation")
        .unwrap()
        .values;
    let flank = |west: f64, east: f64| {
        let cells: Vec<usize> = (0..mesh.n_cells())
            .filter(|&i| {
                let lon = fms_math::atan2(centers[i].y, centers[i].x).to_degrees();
                let lat = fms_math::asin(centers[i].z).abs().to_degrees();
                (west..east).contains(&lon) && lat < 60.0
            })
            .collect();
        cells.iter().map(|&i| rain[i]).sum::<f64>() / cells.len() as f64
    };
    let (windward, lee) = (flank(-16.0, -4.0), flank(4.0, 16.0));
    eprintln!("windward {windward:.2} mm/day, lee {lee:.4}");
    assert!(windward > 0.5, "windward rain {windward} mm/day");
    assert!(lee < 0.01 * windward, "lee rain {lee} mm/day");
    assert!(rain.iter().all(|r| *r >= 0.0));
}

#[test]
fn hidden_hills_slow_the_wind_and_return_its_energy_as_heat() {
    // Hills the atmosphere can't see, over land: nothing but their drag acts
    // on the wind. The budgets are checked across it, which closes only if
    // the wind's lost energy comes back as heat.
    let (mesh, _) = SphereMesh::centroidal(16, LloydOptions::default());
    let crest: Vec<usize> = (0..mesh.n_cells())
        .filter(|&i| ridge(mesh.cell_centers()[i]).0 > 400.0)
        .collect();
    let days = 60.0;
    let mesh = &mesh;
    let bottom = CLIMATE_LEVELS.len();
    let hills = |p: glam::DVec3| (ridge(p).0, 0.0);
    let measure = |run: &mut dyn FnMut(EachStep)| {
        let (mut speed, mut samples, mut heated) = (0.0, 0.0, 0.0);
        run(&mut |si, geometry, dt| {
            heated = si.model().forcing().unwrap().budget().unwrap().dissipated;
            if si.steps() as f64 * dt > 15.0 * DAY {
                let wind = geometry.reconstruct_vectors(mesh, &si.state().u[bottom]);
                speed += crest.iter().map(|&i| wind[i].length()).sum::<f64>() / crest.len() as f64;
                samples += 1.0;
            }
        });
        (speed / samples, heated)
    };
    let (speed, heated) =
        measure(&mut |each| budgets_close(16, days, continent_fraction, hills, each));
    let (flat_speed, flat_heated) = measure(&mut |each| {
        let levels = Levels::new(&CLIMATE_LEVELS);
        run_with(16, days, levels, continent_fraction, FLAT, each);
    });
    eprintln!(
        "wind on the crest {speed:.2} m/s, without the hills {flat_speed:.2}; \
         heat from friction {heated:.3e} J, without {flat_heated:.3e}"
    );
    assert!(
        speed < 0.9 * flat_speed,
        "wind {speed}, without {flat_speed}"
    );
    assert!(heated > flat_heated, "heat {heated}, without {flat_heated}");
}

#[test]
fn more_layers_run_the_moist_aquaplanet() {
    // Three layers (a thin bottom one) and five: 60 days from the single
    // column's equilibrium without blowing up, with the water budget exact,
    // no water conjured by the negative-humidity fixer, and the energy budget
    // closed over days 30–60 (measured: −0.007 and −0.003 W/m²; two layers
    // +0.023). The climate is calibrated for two layers only (O-25); step 10
    // recalibrates on three.
    for levels in [Levels::new(&[0.4, 0.85]), Levels::equal_mass(5)] {
        let n = levels.count();
        let mut first = None;
        let mut last = None;
        let mut fields: Vec<(String, f64)> = Vec::new();
        run_with(
            16,
            60.0,
            levels,
            |_| 0.0,
            FLAT,
            |si, geometry, dt| {
                let forcing = si.model().forcing().unwrap();
                let row = (
                    si.model().diagnostics(si.state()),
                    si.energy_budget(),
                    forcing.budget().unwrap(),
                    si.steps() as f64 * dt,
                    si.water(),
                    si.water_budget(),
                );
                if first.is_none() || (si.steps() as f64 * dt - 30.0 * 86_400.0).abs() < 0.5 * dt {
                    first = Some(row);
                }
                last = Some(row);
                let total: f64 = geometry.cell_areas.iter().sum();
                fields = forcing
                    .cell_fields()
                    .into_iter()
                    .map(|f| {
                        let mean = f
                            .values
                            .iter()
                            .zip(&geometry.cell_areas)
                            .map(|(v, a)| v * a)
                            .sum::<f64>()
                            / total;
                        (f.name.to_string(), mean)
                    })
                    .collect();
            },
        );
        let ((d0, e0, b0, t0, w0, wb0), (d1, e1, b1, t1, w1, wb1)) =
            (first.unwrap(), last.unwrap());
        let area = 4.0 * std::f64::consts::PI * RADIUS * RADIUS;
        let wm2 = |j: f64| j / (t1 - t0) / area;
        let toa = (b1.absorbed - b0.absorbed) - (b1.outgoing - b0.outgoing);
        let uptake = (d1.energy - d0.energy) + (b1.stored - b0.stored) + LATENT_HEAT * (w1 - w0);
        let removed = (e1.forcing.kinetic - e0.forcing.kinetic)
            + (b1.dissipated - b0.dissipated)
            + (e1.diffusion.total() - e0.diffusion.total());
        let residual = wm2(toa - uptake + removed);
        let exchanged = (b1.evaporated - b0.evaporated) - (b1.precipitated - b0.precipitated);
        let water_residual =
            (w1 - w0) - exchanged - (wb1.filter - wb0.filter) - (wb1.fixer - wb0.fixer);
        let get = |name: &str| fields.iter().find(|f| f.0 == name).unwrap().1;
        eprintln!(
            "{n} layers, day 60: T_s {:.1} K, OLR {:.1}, ASR {:.1} W/m², cloud {:.2}, water {:.1} kg/m², \
             precipitation {:.2} mm/day; days 30–60: energy residual {residual:+.4} W/m², water residual {:+.1e}",
            get("rad.surface_temperature"),
            get("rad.outgoing_longwave"),
            get("rad.absorbed_shortwave"),
            get("atm.cloud_cover"),
            get("atm.water_vapour"),
            get("atm.precipitation"),
            water_residual / w1
        );
        assert!(
            water_residual.abs() < 1e-12 * w1,
            "{n} layers: water residual {water_residual:e} kg"
        );
        assert!(
            (wb1.fixer - wb0.fixer).abs() < 1e-9 * w1,
            "{n} layers: fixer added water"
        );
        assert!(
            residual.abs() < 0.05,
            "{n} layers: energy residual {residual} W/m²"
        );
        assert!((d1.mass / d0.mass - 1.0).abs() < 1e-13);
    }
}

#[test]
#[ignore = "slow: five model years (~6 minutes); run with --ignored"]
fn the_equilibrium_climate_is_an_earthlike_aquaplanet() {
    let planet = Planet::earth();
    let year = planet.year_seconds();
    let years = 5.0;
    let mut start = None;
    let mut sums: Vec<f64> = Vec::new();
    let mut names: Vec<&str> = Vec::new();
    let mut n = 0.0;
    let mut end = None;
    run(16, years * year / DAY, |si, geometry, dt| {
        let t = si.steps() as f64 * dt;
        if t < (years - 1.0) * year {
            return;
        }
        let forcing = si.model().forcing().unwrap();
        let row = (
            forcing.budget().unwrap(),
            si.model().diagnostics(si.state()),
            si.energy_budget(),
            t,
            si.water(),
        );
        if start.is_none() {
            start = Some(row);
        }
        if si.steps() % 8 == 0 {
            let fields = forcing.cell_fields();
            let total: f64 = geometry.cell_areas.iter().sum();
            if sums.is_empty() {
                sums = vec![0.0; fields.len()];
                names = fields.iter().map(|f| f.name).collect();
            }
            for (s, f) in sums.iter_mut().zip(&fields) {
                *s += f
                    .values
                    .iter()
                    .zip(&geometry.cell_areas)
                    .map(|(v, a)| v * a)
                    .sum::<f64>()
                    / total;
            }
            n += 1.0;
        }
        end = Some(row);
    });
    let ((b0, d0, e0, t0, w0), (b1, d1, e1, t1, w1)) = (start.unwrap(), end.unwrap());
    let area = 4.0 * std::f64::consts::PI * RADIUS * RADIUS;
    let wm2 = |j: f64| j / (t1 - t0) / area;
    let (asr, olr) = (
        wm2(b1.absorbed - b0.absorbed),
        wm2(b1.outgoing - b0.outgoing),
    );
    let albedo = 1.0 - asr / (planet.mean_flux() / 4.0);
    let uptake = wm2((d1.energy - d0.energy) + (b1.stored - b0.stored) + LATENT_HEAT * (w1 - w0));
    let removed = -wm2((e1.forcing.kinetic - e0.forcing.kinetic)
        + (b1.dissipated - b0.dissipated)
        + (e1.diffusion.total() - e0.diffusion.total()));
    let mean = |name: &str| sums[names.iter().position(|n| *n == name).unwrap()] / n;
    let ts = mean("rad.surface_temperature");
    let (precipitation, cloud) = (mean("atm.precipitation"), mean("atm.cloud_cover"));
    let rh = [
        mean("atm.relative_humidity_upper"),
        mean("atm.relative_humidity_lower"),
    ];
    eprintln!(
        "final year: T_s {ts:.2} K, ASR {asr:.1}, OLR {olr:.1}, albedo {albedo:.3}, cloud {cloud:.2}, \
         RH {:.2}/{:.2}, P {precipitation:.2} mm/day, water {:.1} kg/m²; \
         ASR − OLR {:+.2} W/m² = uptake {uptake:+.2} + kinetic energy removed {removed:.2}",
        rh[0],
        rh[1],
        mean("atm.water_vapour"),
        asr - olr
    );
    // An ocean planet without ice or land is darker and warmer than Earth
    // (288 K, albedo 0.29 to 0.30), whose ice, snow and land brighten it.
    // "Upper" is the top layer (above 125 hPa on six layers), which is
    // nearly dry, and "lower" the boundary layer. Measured on the defaults
    // of 2026-11-28: T_s 293.98 K, OLR 255.5 W/m², albedo 0.248, cloud
    // 0.70, RH 0.01 and 0.79, P 3.94 mm/day; the cloud band reaches 0.75
    // because an aquaplanet is all ocean, and CERES EBAF's cloud area over
    // the oceans is 0.73 (2001-2020, docs/climate/OBSERVATIONS.md O-88). On
    // the defaults of 2026-11-24: T_s 292.99 K, OLR 253.4 W/m², albedo
    // 0.255, cloud 0.58, RH 0.01 (top layer) and 0.80 (boundary layer), P
    // 4.04 mm/day.
    // Before them, on four layers with the old cloud constants: 290.7 K,
    // OLR 230.7, albedo 0.322, cloud 0.71, RH 0.12 and 0.83, P 3.8.
    assert!((289.0..296.0).contains(&ts), "T_s {ts}");
    assert!((240.0..262.0).contains(&olr), "OLR {olr}");
    assert!((0.23..0.29).contains(&albedo), "albedo {albedo}");
    assert!((0.50..0.75).contains(&cloud), "cloud {cloud}");
    assert!(rh[0] < 0.05 && (rh[1] - 0.80).abs() < 0.04, "RH {rh:?}");
    // Too wet (O-24), but bounded.
    assert!((3.0..6.0).contains(&precipitation), "P {precipitation}");
    // Nearly settled: little heat still going into the atmosphere and slab
    // (measured 0.5 W/m²; the moist aquaplanet settles more slowly than the
    // fixed-humidity one did). The top of the atmosphere doesn't balance
    // exactly: friction and diffusion remove kinetic energy without
    // returning it as heat (O-21). The budget closes to the leapfrog's
    // time-stepping error, ~0.1 W/m² with moist physics (measured 0.12).
    assert!(uptake.abs() < 1.0, "still drifting: {uptake} W/m²");
    assert!((asr - olr - uptake - removed).abs() < 0.2);
}

#[test]
#[ignore = "slow: 180 days at fixed sea temperatures (~1.5 minutes); run with --ignored"]
fn the_fixed_sst_aquaplanet_has_trades_and_a_rain_belt() {
    // The Aqua-Planet Experiment's CONTROL sea temperatures on a perpetual
    // equinox, days 60–180 (the atmosphere settles in a month). Measured:
    // rain 2.5–2.9 mm/day at 25° and 5.9–6.1 at 5° (Earth's subtropics rain
    // ~2: O-22, a limit of the circulation rather than the boundary layer),
    // bottom-layer easterlies of about −6 m/s at 15° and westerlies of about
    // +6 at 35°.
    let planet = Planet::new(PlanetParams {
        obliquity_deg: 0.0,
        eccentricity: 0.0,
        ..PlanetParams::earth()
    })
    .0;
    let (mesh, _) = SphereMesh::centroidal(16, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let params = PhysicsParams::default();
    let model = LayeredModel::new(
        Operators::new(&mesh, &geometry, RADIUS),
        GRAVITY,
        Gas::EARTH_AIR,
        Levels::new(&CLIMATE_LEVELS),
        mesh.vertices()
            .iter()
            .map(|p| 2.0 * planet.rotation_rate() * p.z)
            .collect(),
        vec![0.0; mesh.n_cells()],
    )
    .with_humidity_profile(params.radiation);
    let (state, _) = initial_state(&model, &planet, &params);
    let dt = LayeredSemiImplicit::stable_dt(&model, 120.0, 0.6);
    let dt = DAY / (DAY / dt).ceil();
    let diffusion = HyperdiffusionOptions::strongest_for_step(model.operators(), 4, dt);
    let sst = mesh
        .cell_centers()
        .iter()
        .map(|&p| ApeSst::Control.at(fms_grid::coords::to_lat_lon(p).0))
        .collect();
    let physics = ColumnPhysics::new(
        &model,
        &planet,
        params.with_step(dt, planet.solar_day()),
        0.0,
        &state,
        sst,
    )
    .with_prescribed_surface();
    let model = model
        .with_hyperdiffusion(diffusion)
        .with_dissipative_heating()
        .with_forcing(Box::new(physics));
    let mut si =
        LayeredSemiImplicit::new(model, state, dt, LayeredSemiImplicitOptions::default(), 0.5);
    const BANDS: usize = 18;
    let band = |lat: f64| ((lat + 90.0) / 10.0) as usize;
    let bands = LatitudeBands::new(&mesh, &geometry, BANDS);
    let (mut rain, mut wind, mut samples) = (vec![0.0; BANDS], vec![0.0; BANDS], 0.0);
    let bottom = si.model().levels().count() - 1;
    while (si.steps() as f64) * dt < 180.0 * DAY {
        si.step();
        si.check().expect("the fixed-SST aquaplanet blew up");
        if (si.steps() as f64) * dt > 60.0 * DAY && si.steps() % 8 == 0 {
            let fields = si.model().forcing().unwrap().cell_fields();
            let p = fields
                .iter()
                .find(|f| f.name == "atm.precipitation")
                .unwrap();
            for (s, x) in rain.iter_mut().zip(bands.mean(&geometry, &p.values)) {
                *s += x;
            }
            let v = geometry.reconstruct_vectors(&mesh, &si.state().u[bottom]);
            let east: Vec<f64> = mesh
                .cell_centers()
                .iter()
                .zip(&v)
                .map(|(&p, &v)| fms_grid::zonal::east_north(p, v).0)
                .collect();
            for (s, x) in wind.iter_mut().zip(bands.mean(&geometry, &east)) {
                *s += x;
            }
            samples += 1.0;
        }
    }
    let rain_at = |lat: f64| rain[band(lat)] / samples;
    let wind_at = |lat: f64| wind[band(lat)] / samples;
    eprintln!(
        "rain 5°/25°: {:.2}/{:.2} N, {:.2}/{:.2} S mm/day; bottom-layer wind 15°/35°: {:+.1}/{:+.1} N, {:+.1}/{:+.1} S m/s",
        rain_at(5.0),
        rain_at(25.0),
        rain_at(-5.0),
        rain_at(-25.0),
        wind_at(15.0),
        wind_at(35.0),
        wind_at(-15.0),
        wind_at(-35.0),
    );
    for hemisphere in [1.0, -1.0] {
        let (equator, subtropics) = (rain_at(hemisphere * 5.0), rain_at(hemisphere * 25.0));
        assert!(subtropics < 3.3, "subtropics rain {subtropics} mm/day");
        assert!(equator > 1.5 * subtropics, "no rain belt: {equator}");
        let (trades, westerlies) = (wind_at(hemisphere * 15.0), wind_at(hemisphere * 35.0));
        assert!(trades < -2.0, "trades {trades} m/s");
        assert!(westerlies > 2.0, "westerlies {westerlies} m/s");
    }
}

#[test]
fn radiation_and_ocean_transport_run_every_whole_number_of_steps_on_any_day_length() {
    // The physics alone under a fixed atmosphere: each call moves the Sun,
    // so the stored fluxes change exactly when radiation runs. The steps
    // don't divide 3 h, and on the 5 h day an eighth of the day is the limit.
    for (day_hours, steps_per_day, every) in [(24.0, 42, 5), (5.0, 28, 3), (240.0, 420, 5)] {
        let (planet, _) = Planet::new(PlanetParams {
            solar_day: day_hours * 3600.0,
            ..PlanetParams::earth()
        });
        let dt = planet.solar_day() / f64::from(steps_per_day);
        let (mesh, _) = SphereMesh::centroidal(4, LloydOptions::default());
        let geometry = MeshGeometry::new(&mesh);
        let params = PhysicsParams::default().with_step(dt, planet.solar_day());
        assert_eq!(fms_atmos::radiation_steps(dt, planet.solar_day()), every);
        assert!((params.radiation_interval - f64::from(every) * dt).abs() < 1e-9);
        let model = LayeredModel::new(
            Operators::new(&mesh, &geometry, RADIUS),
            GRAVITY,
            Gas::EARTH_AIR,
            Levels::new(&CLIMATE_LEVELS),
            mesh.vertices()
                .iter()
                .map(|p| 2.0 * planet.rotation_rate() * p.z)
                .collect(),
            vec![0.0; mesh.n_cells()],
        );
        let (state, ts) = initial_state(&model, &planet, &params);
        let mut physics = ColumnPhysics::new(
            &model,
            &planet,
            params,
            0.0,
            &state,
            vec![ts; mesh.n_cells()],
        );
        let mut last = physics.fluxes().to_vec();
        let mut calls = Vec::new();
        for step in 1..=10 * steps_per_day {
            physics.advance(&state, dt);
            if physics.fluxes() != last.as_slice() {
                calls.push(step);
                last = physics.fluxes().to_vec();
            }
        }
        let expected: Vec<u32> = (1..=10 * steps_per_day / every)
            .map(|j| j * every)
            .collect();
        assert_eq!(calls, expected, "{day_hours} h day");
        // The ocean moves heat on the same steps.
        assert_eq!(physics.ocean_transports(), expected.len() as u64);
    }
}

#[test]
fn the_timings_count_every_phase_of_a_step_and_add_up_within_the_wall_time() {
    use fms_atmos::{Phase, Timings};
    use std::time::{Duration, Instant};
    // Two radiation intervals from the third step: each interval-bound
    // phase runs exactly twice, wherever the window starts.
    let (from, mut checked) = (3, false);
    let mut snapshot: Option<(Timings, Instant)> = None;
    run_with(
        8,
        2.0,
        Levels::new(&CLIMATE_LEVELS),
        |_| 0.0,
        FLAT,
        |si, _, dt| {
            let every = u64::from(fms_atmos::radiation_steps(dt, DAY));
            let n = 2 * every;
            if si.steps() == from {
                snapshot = Some((si.timings(), Instant::now()));
            }
            if si.steps() != from + n {
                return;
            }
            let (before, start) = snapshot.expect("the window has started");
            let wall = start.elapsed();
            let t = si.timings().since(&before);
            let every_step = [
                Phase::Step,
                Phase::Tendencies,
                Phase::Physics,
                Phase::Moisture,
                Phase::ColumnTendencies,
                Phase::Dynamics,
                Phase::Hyperdiffusion,
                Phase::BudgetsAndLagged,
                Phase::ImplicitRhs,
                Phase::HelmholtzSolves,
                Phase::InterfaceRatios,
                Phase::BackSubstitution,
                Phase::HumidityTransport,
                Phase::MassFluxes,
                Phase::FluxCorrectedTransport,
                Phase::TimeFilterAndFixers,
                Phase::Filter,
                Phase::NegativeHumidityFill,
                Phase::PhysicsAdvance,
                Phase::OceanSurface,
                Phase::LandAndBudgets,
                Phase::SurfaceFluxes,
            ];
            for p in every_step {
                assert_eq!(t.calls(p), n, "{p:?}");
            }
            for p in [
                Phase::Radiation,
                Phase::OceanTransport,
                Phase::SeaIceRearrangement,
            ] {
                assert_eq!(t.calls(p), 2, "{p:?}");
            }
            // No year ends; the loop's own phases belong to the runner.
            for p in [
                Phase::SpinUpJump,
                Phase::KeepLastGood,
                Phase::HealthCheck,
                Phase::Sampling,
                Phase::GifFrames,
            ] {
                assert_eq!(t.calls(p), 0, "{p:?}");
            }
            // The step's direct children partition its time; nested
            // phases partition theirs.
            let sum = |phases: &[Phase]| phases.iter().map(|&p| t.time(p)).sum::<Duration>();
            let children = sum(&[
                Phase::Tendencies,
                Phase::BudgetsAndLagged,
                Phase::ImplicitRhs,
                Phase::HelmholtzSolves,
                Phase::BackSubstitution,
                Phase::HumidityTransport,
                Phase::TimeFilterAndFixers,
                Phase::PhysicsAdvance,
            ]);
            assert!(children <= t.time(Phase::Step));
            assert!(t.time(Phase::Step) <= wall);
            assert!(
                sum(&[Phase::Moisture, Phase::ColumnTendencies]) <= t.time(Phase::Physics),
                "the column physics within its branch"
            );
            assert!(t.time(Phase::Physics) <= t.time(Phase::Tendencies));
            // The dynamics and the hyperdiffusion run beside each other and
            // beside the physics.
            assert!(t.time(Phase::Dynamics) <= t.time(Phase::Tendencies));
            assert!(t.time(Phase::Hyperdiffusion) <= t.time(Phase::Tendencies));
            let advance = sum(&[
                Phase::OceanSurface,
                Phase::OceanTransport,
                Phase::LandAndBudgets,
                Phase::SeaIceRearrangement,
                Phase::SurfaceFluxes,
                Phase::Radiation,
            ]);
            assert!(advance <= t.time(Phase::PhysicsAdvance));
            // Each vertical mode is solved once a step, beside the others.
            assert_eq!(si.solve_times().len(), CLIMATE_LEVELS.len() + 1);
            checked = true;
        },
    );
    assert!(checked, "the run ended before the window did");
}
