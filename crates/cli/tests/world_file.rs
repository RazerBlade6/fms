//! `--world FILE` and `fms-climate world`, run as the real binary on the
//! smallest world (162 cells, a 20-day year, a year and a tenth in true
//! time): `world`'s output read back prints the same text, and a run given
//! the settings as a world file writes the same text files, byte for byte,
//! as the run given them as options.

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
/// `out`.
fn run(out: &Path, args: &[&str]) {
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
    fms(&all);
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
