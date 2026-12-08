//! Dry land's brightness (M3 step 7.7.2, `land.dry_brightening`), in the
//! coupled run of `surface_resistance.rs` on 642 cells with a continent, sea
//! ice and the physics held every other step.
//!
//! The land's year's mean wetness takes a year of the planet to follow its
//! soil, and the soil starts at its critical water, so in a run of a few
//! dozen steps no land would dry. The runs here start instead from a
//! restart saved with the brightening off, a few steps in, whose soil on
//! the continent's eastern half is all but emptied, to [`DRY`] of its
//! critical water: the brightening, loading a file without its year's mean,
//! starts it from the loaded soil's wetness, as it does for any such file.
//! The east has dried; the west has stayed wet. (Not emptied outright: the
//! file's held surface fluxes, until the next physics step, evaporate what
//! the soil held before, and the bucket would run below 0.)
//!
//! With the brightening on: the year's mean starts from the loaded soil and
//! follows the land's water on every step; land that has dried is brighter
//! than land that stayed wet, and absorbs less sunlight than with the
//! brightening off; the run is the same on one thread and on four, and
//! saved and resumed part way it continues bit for bit; its state after a
//! short run is pinned. That the budgets close with it on is tested in
//! `climate.rs`; that with it off nothing changes, by the pinned tests.

use std::sync::OnceLock;

use fms_atmos::column_physics::{
    CLIMATE_LEVELS, LandParams, initial_state, initial_surface_temperature_by_latitude,
};
use fms_atmos::williamson::{GRAVITY, RADIUS};
use fms_atmos::{
    CellField, ColumnPhysics, Gas, HyperdiffusionOptions, LayeredModel, LayeredSemiImplicit,
    LayeredSemiImplicitOptions, LayeredState, Levels, PhysicsParams, Restart,
};
use fms_grid::{LloydOptions, MeshGeometry, Operators, SphereMesh};
use fms_planet::Planet;
use glam::DVec3;

type Stepper = LayeredSemiImplicit<'static>;

/// The anchored brightening (`scripts/anchor_land_albedo.py`).
const BRIGHTENING: f64 = 0.207;
/// The step the run with the brightening off is saved at, its soil then
/// emptied in the east.
const START: u64 = 4;
/// Steps run from there.
const STEPS: u64 = 30;
/// The step a run is saved at part way: one that holds the physics.
const SAVED_AT: u64 = START + 14;
/// The share of its critical water left in the soil that is dried.
const DRY: f64 = 0.05;
/// The restart array of the year's mean wetness, and its field.
const ARRAY: &str = "physics.wetness_year";
const FIELD: &str = "land.wetness_year";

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

/// Whether a cell's soil is dried: land east of the prime meridian.
fn dried(p: DVec3) -> bool {
    continent(p) > 0.0 && p.y > 0.0
}

/// The land with the dry brightening at `brightening`.
fn land(brightening: f64) -> LandParams {
    LandParams {
        dry_brightening: brightening,
        ..LandParams::default()
    }
}

/// The coupled run of `surface_resistance.rs`, with
/// `land.dry_brightening` at `brightening`, at its start.
fn build(brightening: f64) -> Stepper {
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
        land: land(brightening),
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

/// Through the file format and back.
fn through_bytes(r: &Restart) -> Restart {
    Restart::read_from(&mut r.to_bytes().as_slice()).expect("a restart reads back")
}

fn array<'r>(r: &'r Restart, name: &str) -> &'r [f64] {
    r.arrays()
        .find(|(n, _)| *n == name)
        .unwrap_or_else(|| panic!("no array {name}"))
        .1
}

/// The run with the brightening off, saved at [`START`] and through the
/// file format, its soil dried to [`DRY`] of its critical water where
/// [`dried`] says.
fn dried_restart() -> Restart {
    static R: OnceLock<Vec<u8>> = OnceLock::new();
    let bytes = R.get_or_init(|| {
        let mut off = build(0.0);
        run_to(&mut off, START);
        let saved = through_bytes(&off.save_restart());
        assert!(!saved.contains(ARRAY), "saved with the brightening off");
        let centers = mesh().0.cell_centers();
        let land = LandParams::default();
        let dry = DRY * land.critical_wetness * land.soil_water_capacity;
        let mut edited = Restart::new(saved.grid(), saved.step());
        for (name, values) in saved.arrays() {
            if name == "physics.soil_water" {
                let dried: Vec<f64> = values
                    .iter()
                    .zip(centers)
                    .map(|(&w, &p)| if dried(p) { dry } else { w })
                    .collect();
                edited.put(name, &dried);
            } else {
                edited.put(name, values);
            }
        }
        edited.to_bytes()
    });
    Restart::read_from(&mut bytes.as_slice()).expect("a restart reads back")
}

/// A fresh run with the brightening at `brightening`, loaded from
/// [`dried_restart`], and what loading said.
fn from_dried(brightening: f64) -> (Stepper, Vec<String>) {
    let mut si = build(brightening);
    let notes = si
        .load_restart(&dried_restart())
        .expect("the dried restart loads");
    assert_eq!(si.steps(), START);
    (si, notes)
}

fn fields(si: &Stepper) -> Vec<CellField> {
    si.model().forcing().unwrap().cell_fields()
}

fn field<'f>(fields: &'f [CellField], name: &str) -> Option<&'f [f64]> {
    fields
        .iter()
        .find(|f| f.name == name)
        .map(|f| &f.values[..])
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// The wetness the land's evaporation reads, of soil holding `water`
/// (kg m⁻², with any snow): as `LandParams::wetness` computes it.
fn wetness(water: f64) -> f64 {
    let land = LandParams::default();
    (water / (land.critical_wetness * land.soil_water_capacity)).min(1.0)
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

/// The state after [`STEPS`] steps of [`from_dried`]`(BRIGHTENING)`.
/// Pinned at M3 step 7.7.2 (2026-12-08), when the brightening came in off
/// by default, and again that day at the anchor's 0.207 and 0.4 (the user's
/// decision). If the test fails, first ask whether the change was meant to
/// alter the land's albedo or this world's climate; only then paste in the
/// new value.
const DRY_BRIGHTENING_GOLDEN: u64 = 0xb518_a9ba_60bc_c5d5;

#[test]
fn a_file_saved_without_the_years_mean_wetness_starts_it_from_its_soil() {
    let file = dried_restart();
    let (soil, snow) = (
        array(&file, "physics.soil_water"),
        array(&file, "physics.snow"),
    );
    let centers = mesh().0.cell_centers();
    // With the brightening on: the loaded soil's wetness, and a note.
    let (on, notes) = from_dried(BRIGHTENING);
    assert!(
        notes.iter().any(|n| n.contains("year's mean wetness")),
        "{notes:?}"
    );
    let saved = on.save_restart();
    let mean = array(&saved, ARRAY);
    for i in 0..mean.len() {
        let known = wetness(soil[i] + snow[i]);
        assert_eq!(mean[i].to_bits(), known.to_bits(), "{i}");
    }
    // Dried land well below the wetness at which it starts to brighten,
    // the rest near its critical water still.
    let threshold = LandParams::default().dry_wetness;
    let (mut bare, mut wet) = (0, 0);
    for (i, &p) in centers.iter().enumerate() {
        if dried(p) && snow[i] == 0.0 {
            assert!(mean[i] < 0.5 * threshold, "{i}: {}", mean[i]);
            bare += 1;
        } else if !dried(p) && continent(p) > 0.0 {
            assert!(mean[i] > 0.9, "{i}: {}", mean[i]);
            wet += 1;
        }
    }
    assert!(bare > 0 && wet > 0, "{bare} dried, {wet} wet");
    // Published, the same, within 0–1.
    let published = fields(&on);
    let field = field(&published, FIELD).expect("published with the brightening on");
    assert_eq!(bits(field), bits(mean));
    // With the brightening off: no note, no array, no field.
    let (off, notes) = from_dried(0.0);
    assert!(
        notes.iter().all(|n| !n.contains("year's mean wetness")),
        "{notes:?}"
    );
    assert!(!off.save_restart().contains(ARRAY));
    assert!(fields(&off).iter().all(|f| f.name != FIELD));
}

#[test]
fn the_years_mean_wetness_follows_the_lands_water_on_every_step() {
    let (mut si, _) = from_dried(BRIGHTENING);
    let year = earth().year_seconds();
    let factor = -fms_math::exp_m1(-si.dt() / year);
    let land: Vec<f64> = mesh()
        .0
        .cell_centers()
        .iter()
        .map(|&p| continent(p))
        .collect();
    let mut before = si.save_restart();
    let mut moved = 0;
    for _ in 0..6 {
        si.step();
        si.check().expect("the run blew up");
        let after = si.save_restart();
        let (old, new) = (array(&before, ARRAY), array(&after, ARRAY));
        let (soil, snow) = (
            array(&after, "physics.soil_water"),
            array(&after, "physics.snow"),
        );
        for i in 0..old.len() {
            let known = if land[i] > 0.0 {
                old[i] + factor * (wetness(soil[i] + snow[i]) - old[i])
            } else {
                old[i]
            };
            assert_eq!(new[i].to_bits(), known.to_bits(), "{i}");
            assert!((0.0..=1.0).contains(&new[i]), "{i}: {}", new[i]);
            if new[i] != old[i] {
                moved += 1;
            }
        }
        before = after;
    }
    assert!(moved > 0, "the year's mean never moved");
}

#[test]
fn land_that_has_dried_is_brighter_and_absorbs_less_sunlight() {
    let centers = mesh().0.cell_centers();
    // All-land cells within 40° of the equator, dried and wet.
    let group = |p: DVec3| -> Option<bool> {
        (continent(p) == 1.0 && p.z.abs() < fms_math::sin(40f64.to_radians())).then(|| dried(p))
    };
    let (mut on, _) = from_dried(BRIGHTENING);
    let (mut off, _) = from_dried(0.0);
    // Per group, the surface albedo (1 − absorbed over incoming, over
    // snow-free cells in sunlight) summed with its samples; and the dried
    // cells' sunlight absorbed at the surface, on and off.
    let (mut albedo, mut samples) = ([0.0; 2], [0usize; 2]);
    let mut absorbed = [0.0; 2];
    while on.steps() < START + STEPS {
        for (k, si) in [&mut on, &mut off].into_iter().enumerate() {
            si.step();
            si.check().expect("the run blew up");
            let fields = fields(si);
            let down = field(&fields, "rad.surface_downward_shortwave").unwrap();
            let up = field(&fields, "rad.surface_shortwave").unwrap();
            let snow = field(&fields, "land.snow").unwrap();
            for (i, &p) in centers.iter().enumerate() {
                let Some(dry) = group(p) else { continue };
                if dry {
                    absorbed[k] += up[i];
                }
                if k == 0 && snow[i] == 0.0 && down[i] > 20.0 {
                    let g = usize::from(dry);
                    albedo[g] += 1.0 - up[i] / down[i];
                    samples[g] += 1;
                }
            }
        }
    }
    let (wet, dry) = (albedo[0] / samples[0] as f64, albedo[1] / samples[1] as f64);
    eprintln!(
        "surface albedo: {dry:.4} over dried land ({} samples), {wet:.4} over wet ({}); \
         sunlight absorbed by dried land, summed over the steps: {:.1} W/m² on, {:.1} off",
        samples[1], samples[0], absorbed[0], absorbed[1]
    );
    assert!(samples[0] > 0 && samples[1] > 0, "{samples:?}");
    assert!(dry > wet, "dried {dry}, wet {wet}");
    assert!(
        absorbed[0] < absorbed[1],
        "on {}, off {}",
        absorbed[0],
        absorbed[1]
    );
    // The year's mean: dried land below the wetness at which the
    // brightening starts, wet land at or above it.
    let fields = fields(&on);
    let mean = field(&fields, FIELD).unwrap();
    let threshold = LandParams::default().dry_wetness;
    for (i, &p) in centers.iter().enumerate() {
        match group(p) {
            Some(true) => assert!(mean[i] < threshold, "{i}: {}", mean[i]),
            Some(false) => assert!(mean[i] >= threshold, "{i}: {}", mean[i]),
            None => {}
        }
        assert!((0.0..=1.0).contains(&mean[i]), "{i}: {}", mean[i]);
    }
}

#[test]
fn the_dry_brightening_is_the_same_on_one_thread_and_four() {
    let pool = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    };
    let run = || {
        let (mut si, _) = from_dried(BRIGHTENING);
        run_to(&mut si, START + STEPS);
        si.save_restart().to_bytes()
    };
    let (one, four) = (pool(1).install(run), pool(4).install(run));
    assert!(one == four, "the restarts differ");
}

#[test]
fn the_dry_brightening_crosses_a_restart_bit_for_bit() {
    let (mut straight, _) = from_dried(BRIGHTENING);
    run_to(&mut straight, START + STEPS);
    let (mut first, _) = from_dried(BRIGHTENING);
    run_to(&mut first, SAVED_AT);
    let saved = through_bytes(&first.save_restart());
    assert!(saved.contains(ARRAY));
    let mut resumed = build(BRIGHTENING);
    let notes = resumed.load_restart(&saved).expect("the restart loads");
    assert!(notes.is_empty(), "{notes:?}");
    run_to(&mut resumed, START + STEPS);
    assert!(
        straight.save_restart().to_bytes() == resumed.save_restart().to_bytes(),
        "the resumed run differs"
    );
}

#[test]
fn the_dry_brightening_gives_the_pinned_state() {
    let (mut si, _) = from_dried(BRIGHTENING);
    run_to(&mut si, START + STEPS);
    let hash = state_hash(si.state());
    assert_eq!(hash, DRY_BRIGHTENING_GOLDEN, "new hash: {hash:#018x}");
}
