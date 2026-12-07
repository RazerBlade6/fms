//! `fms-climate run --save-restart` and `--restart`: the run's final
//! state saved to a file, and a run started from one.
//!
//! A restarted run is built from its command line exactly as a fresh one,
//! then the file is loaded over the fresh state. The file never supplies
//! settings; the CLI adds a fingerprint of its run's (`run.settings`) so a
//! restart can say whether it continues the saved run exactly.

use std::fmt::Debug;
use std::path::Path;

use fms_atmos::prescribed_sea::PrescribedSea;
use fms_atmos::{HyperdiffusionOptions, LayeredSemiImplicit, PhysicsParams, Restart};
use fms_climatology::monthly::Restored;
use fms_planet::PlanetParams;
use fms_sim::RunNormals;

/// The CLI's array: the settings' fingerprint, its high and low 32 bits.
const SETTINGS: &str = "run.settings";

/// A 64-bit FNV-1a hash.
struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Self(0xcbf2_9ce4_8422_2325)
    }

    fn bytes(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }

    /// One part, its length first so that parts can't run into each other.
    fn part(&mut self, bytes: &[u8]) {
        self.bytes(&(bytes.len() as u64).to_le_bytes());
        self.bytes(bytes);
    }

    fn text(&mut self, value: &impl Debug) {
        self.part(format!("{value:?}").as_bytes());
    }

    fn values(&mut self, values: &[f64]) {
        let bytes: Vec<u8> = values.iter().flat_map(|v| v.to_le_bytes()).collect();
        self.part(&bytes);
    }
}

/// What shapes a climate run's computation, to fingerprint.
#[derive(Clone, Copy)]
pub struct Settings<'a> {
    pub planet: &'a PlanetParams,
    /// The physics as the run uses them (after the step and the ocean's
    /// interval are set).
    pub physics: &'a PhysicsParams,
    /// The σ interfaces.
    pub sigma: &'a [f64],
    pub dt: f64,
    /// The hyperdiffusion's options, or `None` when inviscid.
    pub diffusion: Option<HyperdiffusionOptions>,
    /// The terrain the model uses: the smoothed surface geopotential, the
    /// relief's spread, the surface height and the land fraction.
    pub terrain: [&'a [f64]; 4],
    /// The sea prescribed through the year (`--prescribed-sea`), if any.
    pub sea: Option<&'a PrescribedSea>,
}

impl Settings<'_> {
    /// The 64-bit FNV-1a fingerprint of the settings: their `Debug` text,
    /// and the bits of the numbers and arrays.
    pub fn fingerprint(&self) -> u64 {
        let mut h = Fnv::new();
        h.text(self.planet);
        h.part(physics_text(self.physics).as_bytes());
        h.values(self.sigma);
        h.values(&[self.dt]);
        h.text(&self.diffusion);
        for values in self.terrain {
            h.values(values);
        }
        // Only with one, so a run without keeps its fingerprint.
        if let Some(sea) = self.sea {
            h.values(sea.temperatures());
            h.values(sea.covers());
            h.values(&[sea.slices() as f64, sea.thickness()]);
        }
        h.0
    }
}

/// The physics' `Debug` text, as the fingerprint reads it: with the land's
/// dry brightening off, without its two parameters
/// (`land.dry_brightening`, `land.dry_wetness`), which then change nothing,
/// so a run without it keeps the fingerprint it had before they were added
/// and its restart files continue exactly.
fn physics_text(physics: &PhysicsParams) -> String {
    let text = format!("{physics:?}");
    let land = &physics.land;
    if land.dry_brightens() {
        return text;
    }
    let added = format!(
        "dry_brightening: {:?}, dry_wetness: {:?}, ",
        land.dry_brightening, land.dry_wetness
    );
    debug_assert!(text.contains(&added), "{text}");
    text.replacen(&added, "", 1)
}

/// Write the stepper's state, with the `settings` fingerprint and then the
/// `extra` arrays (the run's monthly normals), to `path`, creating its
/// directory if needed.
pub fn save(
    path: &Path,
    si: &LayeredSemiImplicit,
    settings: u64,
    extra: &[(String, Vec<f64>)],
) -> Result<(), String> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir)
            .map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    }
    let mut restart = si.save_restart();
    restart.put(
        SETTINGS,
        &[(settings >> 32) as f64, (settings & 0xffff_ffff) as f64],
    );
    for (name, values) in extra {
        restart.put(name, values);
    }
    restart
        .save(path)
        .map_err(|e| format!("cannot write the restart {}: {e}", path.display()))?;
    println!("restart -> {}", path.display());
    Ok(())
}

/// Load the state in `path` into the freshly built stepper, whose run has
/// the `settings` fingerprint. Returns how the state was adapted to this
/// run, its settings first (none means it continues the saved run exactly),
/// and the file, for the arrays the stepper does not read (the monthly
/// normals').
pub fn load(
    path: &Path,
    si: &mut LayeredSemiImplicit,
    settings: u64,
) -> Result<(Vec<String>, Restart), String> {
    let refused =
        |e: &dyn std::fmt::Display| format!("cannot restart from {}: {e}", path.display());
    let restart = Restart::load(path).map_err(|e| refused(&e))?;
    let loaded = si.load_restart(&restart).map_err(|e| refused(&e))?;
    let mut notes = Vec::new();
    match restart.get_array::<2>(SETTINGS) {
        Ok([high, low]) => {
            let same = high.to_bits() == ((settings >> 32) as f64).to_bits()
                && low.to_bits() == ((settings & 0xffff_ffff) as f64).to_bits();
            if !same {
                notes.push("settings differ from the saved run's".to_owned());
            }
        }
        Err(_) => notes.push(
            "the file has no record of its run's settings (it was not saved by fms-climate), \
             so they could not be compared"
                .to_owned(),
        ),
    }
    notes.extend(loaded);
    Ok((notes, restart))
}

/// The array called `name` in `restart`, of any length.
pub fn array<'a>(restart: &'a Restart, name: &str) -> Option<&'a [f64]> {
    restart
        .arrays()
        .find(|(n, _)| *n == name)
        .map(|(_, values)| values)
}

/// The restart report's line on the monthly normals, from what loading them
/// gave (`None`: not loaded, the restart being a warm start); `normals` is the
/// state they were loaded into (empty on an error).
pub fn normals_report(loaded: Option<&Result<Restored, String>>, normals: &RunNormals) -> String {
    let n = normals.normals();
    let mut line = match loaded {
        Some(Ok(Restored::Exact)) => {
            let held: Vec<usize> = (0..12).map(|m| n.years(m)).collect();
            format!(
                "monthly normals: restored exactly, {} to {} years held per month (window {} years)",
                held.iter().min().unwrap_or(&0),
                held.iter().max().unwrap_or(&0),
                n.window_years()
            )
        }
        Some(Ok(Restored::Empty)) => {
            "monthly normals: none in the file, the window starts empty".into()
        }
        Some(Ok(Restored::Adapted(text))) => format!("monthly normals: adapted: {text}"),
        Some(Err(e)) => format!("monthly normals: not restored ({e}), the window starts empty"),
        None => "monthly normals: not carried over a warm start, the window starts empty".into(),
    };
    if normals.leaves_out_month() {
        line.push_str("; the month in progress is left out");
    }
    line
}

/// What a restart from `path` is, for stderr and the run's description:
/// an exact continuation, or a warm start with each of its `notes` on a
/// line of its own. The stepper has just loaded it; a year is `per_year`
/// steps and a day `day` seconds.
pub fn report(
    path: &Path,
    si: &LayeredSemiImplicit,
    notes: &[String],
    per_year: u64,
    day: f64,
) -> String {
    let step = si.steps();
    let when = format!(
        "step {step} (day {:.1}, in year {})",
        step as f64 * si.dt() / day,
        step / per_year.max(1) + 1
    );
    if notes.is_empty() {
        return format!(
            "restart: an exact continuation of {} from {when}",
            path.display()
        );
    }
    let mut report = format!(
        "restart: a warm start from {} at {when}, not an exact continuation:",
        path.display()
    );
    for note in notes {
        report.push_str("\n  - ");
        report.push_str(note);
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fnv_1a_matches_its_reference_values() {
        let hash = |s: &str| {
            let mut h = Fnv::new();
            h.bytes(s.as_bytes());
            h.0
        };
        assert_eq!(hash(""), 0xcbf2_9ce4_8422_2325);
        assert_eq!(hash("a"), 0xaf63_dc4c_8601_ec8c);
        assert_eq!(hash("foobar"), 0x8594_4171_f739_67e8);
    }

    #[test]
    fn the_fingerprint_sees_every_setting() {
        let planet = PlanetParams::earth();
        let physics = PhysicsParams::default();
        let terrain = [vec![0.0; 4], vec![1.0; 4], vec![2.0; 4], vec![0.5; 4]];
        let base = Settings {
            planet: &planet,
            physics: &physics,
            sigma: &[0.0, 0.5, 1.0],
            dt: 1800.0,
            diffusion: None,
            terrain: terrain.each_ref().map(Vec::as_slice),
            sea: None,
        };
        let f = base.fingerprint();
        assert_eq!(f, base.fingerprint());
        let co2 = PhysicsParams {
            co2: 840.0,
            ..physics
        };
        let mut land = terrain.clone();
        land[3][2] = 0.6;
        let sea = PrescribedSea::new(vec![vec![280.0; 4]], vec![vec![0.0; 4]], 1.5);
        let thicker = PrescribedSea::new(vec![vec![280.0; 4]], vec![vec![0.0; 4]], 2.0);
        let others = [
            Settings {
                physics: &co2,
                ..base
            },
            Settings { dt: 1200.0, ..base },
            Settings {
                sigma: &[0.0, 0.4, 1.0],
                ..base
            },
            Settings {
                diffusion: Some(HyperdiffusionOptions::default()),
                ..base
            },
            Settings {
                terrain: land.each_ref().map(Vec::as_slice),
                ..base
            },
            Settings {
                sea: Some(&sea),
                ..base
            },
            Settings {
                sea: Some(&thicker),
                ..base
            },
        ];
        for other in &others {
            assert_ne!(other.fingerprint(), f);
        }
    }

    #[test]
    fn the_dry_brightening_enters_the_fingerprint_only_when_on() {
        let planet = PlanetParams::earth();
        let physics = PhysicsParams::default();
        let fingerprint = |physics: &PhysicsParams| {
            Settings {
                planet: &planet,
                physics,
                sigma: &[0.0, 0.5, 1.0],
                dt: 1800.0,
                diffusion: None,
                terrain: [&[], &[], &[], &[]],
                sea: None,
            }
            .fingerprint()
        };
        let with = |brightening: f64, wetness: f64| PhysicsParams {
            land: fms_atmos::column_physics::LandParams {
                dry_brightening: brightening,
                dry_wetness: wetness,
                ..physics.land
            },
            ..physics
        };
        // Off, the text hashed has neither parameter, whatever the wetness.
        let text = physics_text(&physics);
        assert!(
            !text.contains("dry_brightening") && !text.contains("dry_wetness"),
            "{text}"
        );
        assert!(
            text.contains("surface_resistance: 0.0, snow_albedo: "),
            "{text}"
        );
        let f = fingerprint(&physics);
        assert_eq!(fingerprint(&with(0.0, 0.7)), f);
        // On, it has both, and each is seen.
        let on = fingerprint(&with(0.193, 0.3));
        assert_ne!(on, f);
        assert_ne!(fingerprint(&with(0.193, 0.25)), on);
        assert_ne!(fingerprint(&with(0.1, 0.3)), on);
        assert!(
            physics_text(&with(0.193, 0.3)).contains("dry_brightening: 0.193, dry_wetness: 0.3")
        );
    }
}
