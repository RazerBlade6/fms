//! `--world FILE` and `fms-climate world`, run as the real binary on the
//! smallest world (162 cells, a 20-day year, a year and a tenth in true
//! time): `world`'s output read back prints the same text, and a run given
//! the settings as a world file writes the same text files, byte for byte,
//! as the run given them as options; a sea level placed for an ocean
//! fraction is reported, and is the same world as that level given; and a
//! turned terrain is reported and changes the run, while a north pole of
//! 90,0 changes nothing.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};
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
            "fms-climate-world-{name}-{}-{nanos}",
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

/// The world's settings that differ from Earth's, mild enough for the
/// smallest world to stay stable.
const SETTINGS: [&str; 14] = [
    "--year-days",
    "20",
    "--radius",
    "5000",
    "--gravity",
    "9.2",
    "--solar-day",
    "30",
    "--surface-pressure",
    "0.9",
    "--co2",
    "350",
    "--obliquity",
    "15",
];

/// `fms-climate` with `args`; it must succeed.
fn fms(args: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .args(args)
        .output()
        .expect("the binary runs");
    assert!(
        output.status.success(),
        "fms-climate {args:?} failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// `fms-climate run` on the smallest world with `args`, its output in
/// `out`; returns the process's output.
fn run(out: &Path, args: &[&str]) -> Output {
    let out = out.to_str().unwrap();
    let mut all = vec![
        "run",
        "--terrain-frequency",
        "8",
        "--climate-frequency",
        "4",
        "--width",
        "32",
        "--frames",
        "2",
        "--movie-days",
        "2",
        "--ocean-jumps",
        "0",
        "--years",
        "1.1",
        "--out-dir",
        out,
    ];
    all.extend_from_slice(args);
    fms(&all)
}

#[test]
fn a_world_file_is_the_same_world_as_its_options() {
    let dir = TempDir::new("same");
    let mut options = SETTINGS.to_vec();
    options.extend(["--eccentricity", "0.03", "--perihelion", "100"]);

    // `world` prints a world file; read back, it prints the same text.
    let world = |args: &[&str]| {
        let mut all = vec!["world"];
        all.extend_from_slice(args);
        String::from_utf8(fms(&all).stdout).unwrap()
    };
    let text = world(&options);
    assert!(text.contains("\nradius = 5000 ") && text.contains("\nsurface-pressure = 0.9 "));
    let file = dir.join("mild.world");
    std::fs::write(&file, &text).unwrap();
    let path = file.to_str().unwrap();
    assert_eq!(world(&["--world", path]), text);

    // A run given the file writes what the run given the options writes.
    let by_options = dir.join("options");
    let by_file = dir.join("file");
    run(&by_options, &options);
    run(&by_file, &["--world", path]);
    for name in [
        "summary.txt",
        "annual_cells.csv",
        "global_means.csv",
        "world.txt",
    ] {
        let read = |out: &Path| {
            std::fs::read(out.join("climate").join(name))
                .unwrap_or_else(|e| panic!("{name} in {}: {e}", out.display()))
        };
        assert!(
            read(&by_options) == read(&by_file),
            "{name} differs between the options and the world file"
        );
    }
    // The run records its world as `world` prints it.
    let recorded = std::fs::read_to_string(by_file.join("climate/world.txt")).unwrap();
    assert_eq!(recorded, text);
}

/// `fms-climate world` with `args`: the world file it prints.
fn world(args: &[&str]) -> String {
    let mut all = vec!["world"];
    all.extend_from_slice(args);
    String::from_utf8(fms(&all).stdout).unwrap()
}

#[test]
fn a_placed_sea_level_is_reported_and_is_the_same_world_as_the_level_given() {
    let dir = TempDir::new("sea");
    // A 20-day year, as the other real-binary tests run.
    let options = [
        "--continent",
        "--ocean-fraction",
        "0.5",
        "--year-days",
        "20",
    ];
    let text = world(&options);
    assert!(text.contains("\nocean-fraction = 0.5 "), "{text}");
    let file = dir.join("half.world");
    std::fs::write(&file, &text).unwrap();
    let path = file.to_str().unwrap();
    assert_eq!(world(&["--world", path]), text);

    // The level the run places, at full precision, from the library.
    let mut settings = fms_sim::WorldSettings {
        terrain: fms_sim::Terrain::Continent,
        ..fms_sim::WorldSettings::default()
    };
    settings.set_ocean_fraction(0.5);
    let grid = fms_sim::GridOptions {
        terrain_frequency: 8,
        climate_frequency: 4,
        steps_per_day: 48,
    };
    let sea = settings.build(grid).unwrap().0.sea();
    assert_eq!(sea.placed_for, Some(0.5));

    let by_options = dir.join("options");
    let by_file = dir.join("file");
    let by_level = dir.join("level");
    run(&by_options, &options);
    run(&by_file, &["--world", path]);
    let level = format!("{}", sea.level);
    run(
        &by_level,
        &["--continent", "--sea-level", &level, "--year-days", "20"],
    );
    let read = |out: &Path, name: &str| {
        std::fs::read(out.join("climate").join(name))
            .unwrap_or_else(|e| panic!("{name} in {}: {e}", out.display()))
    };
    for name in [
        "summary.txt",
        "annual_cells.csv",
        "global_means.csv",
        "world.txt",
    ] {
        assert!(
            read(&by_options, name) == read(&by_file, name),
            "{name} differs between the options and the world file"
        );
    }
    // The summary's second line is the sea's, after the unchanged first.
    let summary = |out: &Path| String::from_utf8(read(out, "summary.txt")).unwrap();
    let placed = summary(&by_options);
    let lines: Vec<&str> = placed.lines().take(2).collect();
    assert!(
        lines[0].starts_with("fms-climate run: 162 cells, "),
        "{}",
        lines[0]
    );
    assert_eq!(lines[1], format!("sea: {sea}"));
    assert!(
        lines[1].starts_with("sea: level -1900 m (placed for an ocean fraction of 0.5), "),
        "{}",
        lines[1]
    );
    let given = summary(&by_level);
    assert_eq!(given.lines().next(), placed.lines().next());
    assert!(
        given
            .lines()
            .nth(1)
            .unwrap()
            .starts_with("sea: level -1900 m (given), "),
        "{given}"
    );
    // The level given is the world the fraction placed.
    for name in ["annual_cells.csv", "global_means.csv"] {
        assert!(
            read(&by_options, name) == read(&by_level, name),
            "{name} differs between the placed level and the level given"
        );
    }
}

#[test]
fn a_turned_continent_is_reported_and_changes_the_run_and_90_0_changes_nothing() {
    let dir = TempDir::new("turn");
    // A 20-day year, as the other real-binary tests run.
    let turned = ["--continent", "--north-pole", "0,0", "--year-days", "20"];
    let text = world(&turned);
    assert!(text.contains("\nnorth-pole = 0,0 "), "{text}");
    let file = dir.join("turned.world");
    std::fs::write(&file, &text).unwrap();
    let path = file.to_str().unwrap();
    assert_eq!(world(&["--world", path]), text);

    let by_options = dir.join("options");
    let by_file = dir.join("file");
    let unturned = dir.join("unturned");
    let ninety = dir.join("ninety");
    let stderr = |o: Output| String::from_utf8(o.stderr).unwrap();
    let options_err = stderr(run(&by_options, &turned));
    let file_err = stderr(run(&by_file, &["--world", path]));
    let unturned_err = stderr(run(&unturned, &["--continent", "--year-days", "20"]));
    let ninety_err = stderr(run(
        &ninety,
        &["--continent", "--north-pole", "90,0", "--year-days", "20"],
    ));
    let read = |out: &Path, name: &str| {
        std::fs::read(out.join("climate").join(name))
            .unwrap_or_else(|e| panic!("{name} in {}: {e}", out.display()))
    };
    for name in [
        "summary.txt",
        "annual_cells.csv",
        "global_means.csv",
        "world.txt",
    ] {
        assert!(
            read(&by_options, name) == read(&by_file, name),
            "{name} differs between the options and the world file"
        );
    }
    assert_eq!(read(&by_file, "world.txt"), text.as_bytes());
    // The turn is reported after the terrain, before the sea; an unturned
    // world says nothing of it.
    let line = "terrain: turned, its 0N 0E at the north pole and its north pole at 0N 180E";
    for err in [&options_err, &file_err] {
        let at = err
            .find(line)
            .unwrap_or_else(|| panic!("no `{line}` in\n{err}"));
        assert!(at < err.find("\nsea: ").unwrap(), "{err}");
    }
    for err in [&unturned_err, &ninety_err] {
        assert!(!err.contains("terrain: turned"), "{err}");
    }
    // Turned, the continent's climate is another.
    assert!(read(&by_options, "annual_cells.csv") != read(&unturned, "annual_cells.csv"));
    // A north pole of 90,0 is no turn: the same run.
    for name in ["annual_cells.csv", "global_means.csv", "summary.txt"] {
        assert!(
            read(&ninety, name) == read(&unturned, name),
            "{name} differs with --north-pole 90,0"
        );
    }
}
