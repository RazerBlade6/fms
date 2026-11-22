//! A sea prescribed through the year (`ColumnPhysics::with_prescribed_sea`)
//! over a world with land: the sea's temperature and ice cover are the
//! prescribed values, interpolated in time, while the land evolves and the
//! planet's energy budget closes with the sea as a reservoir.

use fms_atmos::column_physics::{
    CLIMATE_LEVELS, LATENT_HEAT, initial_state, initial_surface_temperature_by_latitude,
};
use fms_atmos::prescribed_sea::PrescribedSea;
use fms_atmos::williamson::{GRAVITY, RADIUS};
use fms_atmos::{
    ColumnPhysics, Gas, HyperdiffusionOptions, LayeredModel, LayeredSemiImplicit,
    LayeredSemiImplicitOptions, Levels, PhysicsParams,
};
use fms_grid::{LloydOptions, MeshGeometry, Operators, SphereMesh};
use fms_planet::Planet;

const DAY: f64 = 86_400.0;
const SLICES: usize = 12;
const THICKNESS: f64 = 1.5;

/// Land fraction of a continent within 45° of the prime meridian, with
/// partly land cells along its coasts.
fn continent_fraction(p: glam::DVec3) -> f64 {
    let lon = fms_math::atan2(p.y, p.x).abs().to_degrees();
    ((45.0 - lon) / 10.0 + 0.5).clamp(0.0, 1.0)
}

/// Slice `s`'s sea temperature at latitude `lat` (degrees): colder than
/// freezing near the poles early in the year, and one kelvin warmer each
/// slice, so that between two slice centres it rises linearly.
fn temperature(lat: f64, s: usize) -> f64 {
    268.0 + 30.0 * fms_math::cos(lat.to_radians()) + s as f64
}

/// Slice `s`'s ice cover: steady growth poleward of 55°, and between 40°
/// and 55° none in slice 0 and more in each later slice, so that it goes
/// and comes back round the turn of the year.
fn cover(lat: f64, s: usize) -> f64 {
    let lat = lat.abs();
    if lat > 55.0 {
        0.5 + 0.04 * s as f64
    } else if lat > 40.0 {
        (0.1 * s as f64 - 0.05).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// What the run should hold at `phase` of the year, from the formulas:
/// slice `s` is centred at `(s + ½)/12`.
fn expected(lat: f64, phase: f64, freezing: f64) -> (f64, f64) {
    let x = phase * SLICES as f64 - 0.5;
    let below = x.floor();
    let w = x - below;
    let a = (below as i64).rem_euclid(SLICES as i64) as usize;
    let b = (a + 1) % SLICES;
    let t = (1.0 - w) * temperature(lat, a) + w * temperature(lat, b);
    let c = (1.0 - w) * cover(lat, a) + w * cover(lat, b);
    (t.max(freezing), c)
}

#[test]
fn the_sea_follows_its_prescription_while_land_evolves_and_energy_closes() {
    let planet = Planet::earth();
    let (mesh, _) = SphereMesh::centroidal(8, LloydOptions::default());
    let geometry = MeshGeometry::new(&mesh);
    let n = mesh.n_cells();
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
        vec![0.0; n],
    )
    .with_humidity_profile(params.radiation);
    let (state, ts) = initial_state(&model, &planet, &params);
    let dt = LayeredSemiImplicit::stable_dt(&model, 120.0, 0.6);
    let dt = DAY / (DAY / dt).ceil();
    let params = params.with_step(dt, planet.solar_day());
    let every = (params.radiation_interval / dt).round() as u64;
    let diffusion = HyperdiffusionOptions::strongest_for_step(model.operators(), 4, dt);
    let lats: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|&p| fms_grid::coords::to_lat_lon(p).0.to_degrees())
        .collect();
    let land: Vec<f64> = mesh
        .cell_centers()
        .iter()
        .map(|&p| continent_fraction(p))
        .collect();
    let sea = PrescribedSea::new(
        (0..SLICES)
            .map(|s| lats.iter().map(|&l| temperature(l, s)).collect())
            .collect(),
        (0..SLICES)
            .map(|s| lats.iter().map(|&l| cover(l, s)).collect())
            .collect(),
        THICKNESS,
    );
    let start = initial_surface_temperature_by_latitude(&model, &planet, &params, ts);
    let physics =
        ColumnPhysics::with_land(&model, &planet, params, 0.0, &state, start, land.clone())
            .with_prescribed_sea(sea, &state);
    let ice = params.ocean.ice.unwrap();
    let model = model
        .with_hyperdiffusion(diffusion)
        .with_dissipative_heating()
        .with_forcing(Box::new(physics));
    let mut si =
        LayeredSemiImplicit::new(model, state, dt, LayeredSemiImplicitOptions::default(), 0.5);
    let field = |si: &LayeredSemiImplicit, name: &str| {
        si.model()
            .forcing()
            .unwrap()
            .cell_fields()
            .into_iter()
            .find(|f| f.name == name)
            .unwrap()
            .values
    };
    let ocean_cells: Vec<usize> = (0..n).filter(|&i| land[i] < 1.0).collect();
    let land_cells: Vec<usize> = (0..n).filter(|&i| land[i] == 1.0).collect();
    assert!(!land_cells.is_empty() && !ocean_cells.is_empty());
    // At the start, the values for time 0.
    let check = |si: &LayeredSemiImplicit, phase: f64| -> (f64, f64, usize) {
        let (sst, cover) = (
            field(si, "ocean.mixed_temperature"),
            field(si, "ocean.ice_fraction"),
        );
        let (mut dt_max, mut dc_max, mut covered) = (0.0_f64, 0.0_f64, 0);
        for &i in &ocean_cells {
            let (t, c) = expected(lats[i], phase, ice.freezing);
            let c = if c < ice.min_fraction {
                0.0
            } else {
                c.min(ice.max_fraction)
            };
            dt_max = dt_max.max((sst[i] - t).abs());
            dc_max = dc_max.max((cover[i] - c).abs());
            covered += usize::from(cover[i] > 0.0);
        }
        (dt_max, dc_max, covered)
    };
    let (d_t, d_c, covered) = check(&si, 0.0);
    assert!(d_t < 1e-9 && d_c < 1e-12, "start: {d_t} K, {d_c}");
    assert!(covered > 0, "no ice at the start");
    let land_start = field(&si, "land.snow");
    let surface_start = field(&si, "rad.surface_temperature");
    let year = planet.year_seconds();
    let first = (
        si.model().diagnostics(si.state()),
        si.energy_budget(),
        si.model().forcing().unwrap().budget().unwrap(),
        si.water(),
    );
    // Through the turn of the first slices, where the cover between 40° and
    // 55° goes and comes back: the values the last radiation step set.
    let days = 50.0;
    let (mut held_phase, mut largest, mut checks) = (0.0, (0.0_f64, 0.0_f64), 0);
    let (mut least_covered, mut most_covered) = (usize::MAX, 0);
    while (si.steps() as f64) * dt < days * DAY {
        si.step();
        si.check().expect("the prescribed-sea run blew up");
        if si.steps() % every == 0 {
            held_phase = (si.steps() as f64 * dt).rem_euclid(year) / year;
        }
        if si.steps() % 7 == 0 {
            let (d_t, d_c, covered) = check(&si, held_phase);
            largest = (largest.0.max(d_t), largest.1.max(d_c));
            least_covered = least_covered.min(covered);
            most_covered = most_covered.max(covered);
            checks += 1;
        }
    }
    eprintln!(
        "{checks} checks: largest difference from the prescription {:.2e} K, cover {:.2e}; \
         {least_covered}–{most_covered} cells with ice",
        largest.0, largest.1
    );
    assert!(largest.0 < 1e-9, "sea temperature off by {} K", largest.0);
    assert!(largest.1 < 1e-9, "ice cover off by {}", largest.1);
    assert!(most_covered > least_covered, "the ice cover never changed");

    // The land evolves: its surface warms or cools by kelvins, and snow
    // falls or melts somewhere.
    let surface = field(&si, "rad.surface_temperature");
    let swing = land_cells
        .iter()
        .map(|&i| (surface[i] - surface_start[i]).abs())
        .fold(0.0, f64::max);
    assert!(swing > 1.0, "land surface moved at most {swing} K");
    let snow = field(&si, "land.snow");
    assert!(
        land_cells.iter().any(|&i| snow[i] != land_start[i]),
        "the land's snow never changed"
    );

    // The energy budget closes with the sea a reservoir.
    let (d0, e0, b0, w0) = first;
    let (d1, e1, b1, w1) = (
        si.model().diagnostics(si.state()),
        si.energy_budget(),
        si.model().forcing().unwrap().budget().unwrap(),
        si.water(),
    );
    let area = 4.0 * std::f64::consts::PI * RADIUS * RADIUS;
    let seconds = (si.steps() as f64) * dt;
    let toa = (b1.absorbed - b0.absorbed) - (b1.outgoing - b0.outgoing);
    let uptake = (d1.energy - d0.energy) + (b1.stored - b0.stored) + LATENT_HEAT * (w1 - w0);
    let removed = (e1.forcing.kinetic - e0.forcing.kinetic)
        + (b1.dissipated - b0.dissipated)
        + (e1.diffusion.total() - e0.diffusion.total());
    let residual = (toa - uptake + removed) / seconds / area;
    let reservoir = (b1.reservoir - b0.reservoir) / seconds / area;
    eprintln!(
        "energy: net in {:+.3} W/m², the sea's uptake {reservoir:+.3}, residual {residual:+.4}",
        toa / seconds / area
    );
    assert!(
        reservoir.abs() > 1.0,
        "the sea took up only {reservoir} W/m²"
    );
    // The time stepping's residual from a cold start (`ENERGY_LIMIT` of the
    // coupled budget runs).
    assert!(residual.abs() < 0.15, "energy residual {residual} W/m²");
}
