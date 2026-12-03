//! Planets other than Earth, run as the real binary: the larger planet of
//! `worlds/larger-planet.world` (radius, gravity and star moved together) on
//! the smallest world with a continent (162 cells, a 20-day year, a year and
//! a tenth in true time) closes its budgets and gives a pinned result; each
//! of several settings moved alone from Earth's runs to the end there; and
//! the settings that blow up on the idealized continent at 642 cells are
//! known gaps (O-103).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::OnceLock;
use std::time::{SystemTime, UNIX_EPOCH};

/// A fresh directory under the system's temporary one, removed when
/// dropped.
struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "fms-climate-planets-{name}-{}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn join(&self, path: &str) -> PathBuf {
        self.0.join(path)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The larger planet's settings, as `worlds/larger-planet.world` has them;
/// its own 207-day year is replaced by the smallest world's 20 days.
const LARGER_PLANET: [&str; 8] = [
    "--radius",
    "8000",
    "--gravity",
    "14.5",
    "--luminosity",
    "0.4",
    "--semi-major-axis",
    "0.63",
];

/// `fms-climate run` with `world` (the grid and the run's length), `args`
/// and its output in `out`, on one thread.
fn run(world: &[&str], args: &[&str], out: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .arg("run")
        .args(world)
        .args([
            "--width",
            "32",
            "--frames",
            "2",
            "--movie-days",
            "2",
            "--continent",
        ])
        .args(args)
        .arg("--out-dir")
        .arg(out)
        .output()
        .expect("the binary runs")
}

/// The smallest world, a year and a tenth of 20 days, on one thread.
const SMALLEST: [&str; 12] = [
    "--terrain-frequency",
    "8",
    "--climate-frequency",
    "4",
    "--year-days",
    "20",
    "--ocean-jumps",
    "0",
    "--years",
    "1.1",
    "--threads",
    "1",
];

/// `run` on the smallest world; it must succeed. Returns its summary.
fn summary_on_the_smallest_world(name: &str, args: &[&str]) -> String {
    let dir = TempDir::new(name);
    let out = dir.join("out");
    let output = run(&SMALLEST, args, &out);
    assert!(
        output.status.success(),
        "fms-climate run {args:?} failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    std::fs::read_to_string(out.join("climate/summary.txt")).unwrap()
}

/// The larger planet's summary on the smallest world, run once for the
/// tests that read it.
fn larger_planet_summary() -> &'static str {
    static SUMMARY: OnceLock<String> = OnceLock::new();
    SUMMARY.get_or_init(|| summary_on_the_smallest_world("larger", &LARGER_PLANET))
}

/// The line of `text` that starts with `start`.
fn line<'a>(text: &'a str, start: &str) -> &'a str {
    text.lines()
        .find(|l| l.starts_with(start))
        .unwrap_or_else(|| panic!("no line starting `{start}` in:\n{text}"))
}

/// The number after `label` in `text`.
fn number_after(text: &str, label: &str) -> f64 {
    let at = text
        .find(label)
        .unwrap_or_else(|| panic!("no `{label}` in:\n{text}"));
    text[at + label.len()..]
        .trim_start()
        .split(|c: char| !(c.is_ascii_digit() || "+-.e".contains(c)))
        .next()
        .unwrap()
        .parse()
        .unwrap_or_else(|e| panic!("`{label}`: {e}"))
}

#[test]
fn the_larger_planet_runs_and_closes_its_budgets() {
    let summary = larger_planet_summary();
    // The bound of the prescribed-sea test (`prescribed_sea.rs`): the
    // final year's residual wanders with the year measured, up to 0.53
    // W/m² in that test's runs on this world; 0.8 is 1.5 times the largest
    // seen and still catches a missing term of the budget's size.
    let energy = line(summary, "Final-year energy budget");
    let residual = number_after(energy, "residual");
    assert!(residual.abs() < 0.8, "energy residual {residual} W/m²");
    // The water budget closes to round-off: its terms are sums, over the
    // year's steps and cells, of masses differenced against an atmosphere
    // holding about 6e15 kg of water, each exact to about 1 kg (f64's
    // epsilon of that). The atmosphere's own tests bound the residual at
    // 1e-12 of the water held; evaporation − precipitation here is about a
    // sixtieth of that water, so the same bound is about 6e-11 of it. 1e-10
    // of it is that order, and ten million times smaller than the time
    // filter's term, the budget's smallest that is not zero.
    let water = line(summary, "Final-year water budget");
    let exchanged = number_after(water, "evaporation − precipitation");
    let residual = number_after(water, "residual");
    assert!(
        residual.abs() < 1e-10 * exchanged.abs(),
        "water residual {residual:e} kg against evaporation − precipitation {exchanged:e} kg"
    );
}

#[test]
fn the_larger_planet_gives_its_pinned_global_means() {
    // Pinned as summary.txt prints it. The pin moves only with the model's
    // defaults: it moved on 2026-11-29 when the single column's lapse rate
    // began to scale with gravity by default (`lapse_rate_with_gravity`), and
    // on 2026-12-03 when `TwoLevelMap` began to break parent ties by
    // position.
    assert_eq!(
        line(larger_planet_summary(), "Final-year global means"),
        "Final-year global means: surface temperature 277.38 K, absorbed sunlight 250.9 W/m², \
         outgoing longwave 241.0 W/m², planetary albedo 0.268"
    );
}

#[test]
fn a_result_for_every_planet_tried() {
    let cases: [&[&str]; 5] = [
        &["--radius", "1000"],
        &["--radius", "20000"],
        &["--gravity", "20"],
        &["--luminosity", "0.5"],
        &["--luminosity", "0.4", "--semi-major-axis", "0.63"],
    ];
    std::thread::scope(|scope| {
        let runs: Vec<_> = cases
            .iter()
            .enumerate()
            .map(|(i, args)| {
                scope.spawn(move || {
                    let summary = summary_on_the_smallest_world(&format!("case{i}"), args);
                    let means = line(&summary, "Final-year global means");
                    let temperature = number_after(means, "surface temperature");
                    assert!(temperature.is_finite(), "{args:?}: {means}");
                })
            })
            .collect();
        for (run, args) in runs.into_iter().zip(cases) {
            if let Err(e) = run.join() {
                let message = e
                    .downcast_ref::<String>()
                    .map(String::as_str)
                    .or_else(|| e.downcast_ref::<&str>().copied())
                    .unwrap_or("a panic");
                panic!("{args:?}: {message}");
            }
        }
    });
}

/// The idealized continent at 642 climate cells, three years in true time
/// on two threads: the configuration on which O-103's blow-ups were seen.
const CONTINENT_642: [&str; 10] = [
    "--terrain-frequency",
    "16",
    "--climate-frequency",
    "8",
    "--ocean-jumps",
    "0",
    "--years",
    "3",
    "--threads",
    "2",
];

/// `run` on the 642-cell continent with `args`; it must succeed. On a
/// failure the message shows the blow-up's report, if there is one, and the
/// last lines of standard error.
fn runs_on_the_642_cell_continent(name: &str, args: &[&str]) {
    let dir = TempDir::new(name);
    let output = run(&CONTINENT_642, args, &dir.join("out"));
    let stderr = String::from_utf8_lossy(&output.stderr);
    let report: Vec<&str> = stderr
        .lines()
        .skip_while(|l| !l.contains("blew up at step"))
        .take(4)
        .collect();
    let lines: Vec<&str> = stderr.lines().collect();
    let last = &lines[lines.len().saturating_sub(10)..];
    assert!(
        output.status.success(),
        "fms-climate run {args:?} failed ({}):\n{}\n...\n{}",
        output.status,
        report.join("\n"),
        last.join("\n")
    );
}

#[test]
#[ignore = "known gap (O-103): at gravity 1 m/s² the run blows up within a day"]
fn known_gap_gravity_1_runs() {
    runs_on_the_642_cell_continent("gravity-1", &["--gravity", "1"]);
}

#[test]
#[ignore = "known gap (O-103): at gravity 3.7 m/s² the run blows up in its third year"]
fn known_gap_gravity_3_7_runs() {
    runs_on_the_642_cell_continent("gravity-3.7", &["--gravity", "3.7"]);
}

#[test]
#[ignore = "known gap (O-103): at gravity 30 m/s² the run blows up within two days"]
fn known_gap_gravity_30_runs() {
    runs_on_the_642_cell_continent("gravity-30", &["--gravity", "30"]);
}

#[test]
#[ignore = "known gap (O-103): at 1.2 L☉ the run blows up within three days"]
fn known_gap_luminosity_1_2_runs() {
    runs_on_the_642_cell_continent("luminosity-1.2", &["--luminosity", "1.2"]);
}

#[test]
#[ignore = "known gap (O-103): at 2 L☉ the run blows up within five days"]
fn known_gap_luminosity_2_runs() {
    runs_on_the_642_cell_continent("luminosity-2", &["--luminosity", "2"]);
}

/// The switch that scales the single column's lapse rate with gravity
/// (O-103), on by default, turned off as `--set` takes it: the old rate per
/// metre.
const WITHOUT_GRAVITY: [&str; 2] = ["--set", "lapse_rate_with_gravity=false"];

/// `run` on the smallest world with `args`, in `dir`; it must succeed.
/// Returns its output directory and its standard error.
fn run_on_the_smallest_world(dir: &TempDir, name: &str, args: &[&str]) -> (PathBuf, String) {
    let out = dir.join(name);
    let output = run(&SMALLEST, args, &out);
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "fms-climate run {args:?} failed:\n{stderr}"
    );
    (out, stderr)
}

#[test]
fn the_lapse_rate_with_gravity_changes_nothing_on_earths_planet() {
    let dir = TempDir::new("with-gravity-earth");
    let (off, on) = std::thread::scope(|scope| {
        let off = scope.spawn(|| run_on_the_smallest_world(&dir, "off", &WITHOUT_GRAVITY).0);
        let on = scope.spawn(|| run_on_the_smallest_world(&dir, "on", &[]).0);
        (off.join().unwrap(), on.join().unwrap())
    });
    let read = |out: &Path, name: &str| {
        std::fs::read(out.join("climate").join(name))
            .unwrap_or_else(|e| panic!("{name} in {}: {e}", out.display()))
    };
    for name in ["annual_cells.csv", "global_means.csv"] {
        assert!(
            read(&off, name) == read(&on, name),
            "{name} differs without the lapse rate scaled with gravity at Earth's gravity"
        );
    }
    // The summaries differ only by the override's line.
    let off = String::from_utf8(read(&off, "summary.txt")).unwrap();
    let on = String::from_utf8(read(&on, "summary.txt")).unwrap();
    let overrides: Vec<&str> = off
        .lines()
        .filter(|l| l.starts_with("parameter override:"))
        .collect();
    assert_eq!(
        overrides,
        ["parameter override: lapse_rate_with_gravity = false (default true)"]
    );
    let rest: Vec<&str> = off
        .lines()
        .filter(|l| !l.starts_with("parameter override:"))
        .collect();
    assert_eq!(rest, on.lines().collect::<Vec<_>>());
}

#[test]
fn the_lapse_rate_with_gravity_moves_the_start_at_gravity_3_7() {
    // The single column's own equilibria at gravity 3.7, off and on (the
    // default): the pins of `fms-atmos`'s `radiation.rs` (321.25 and
    // 302.57 K).
    let dir = TempDir::new("with-gravity-3.7");
    let gravity = ["--gravity", "3.7"];
    let without_gravity = [gravity.as_slice(), WITHOUT_GRAVITY.as_slice()].concat();
    let (off, on) = std::thread::scope(|scope| {
        let off = scope.spawn(|| {
            let output = run(&SMALLEST, &without_gravity, &dir.join("off"));
            String::from_utf8_lossy(&output.stderr).into_owned()
        });
        let on = scope.spawn(|| {
            let output = run(&SMALLEST, &gravity, &dir.join("on"));
            String::from_utf8_lossy(&output.stderr).into_owned()
        });
        (off.join().unwrap(), on.join().unwrap())
    });
    assert!(
        off.contains("climate: single-column start at 321.3 K"),
        "{off}"
    );
    assert!(
        on.contains("climate: single-column start at 302.6 K"),
        "{on}"
    );
}
