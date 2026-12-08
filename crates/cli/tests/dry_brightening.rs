//! The land's dry brightening (M3 step 7.7.2, `land.dry_brightening`, off
//! by default) through the real binary: `fms-climate params` lists its two
//! parameters, bad values are refused, and a run on the smallest world with
//! a continent (162 cells, a 20-day year, a year and a tenth in true time)
//! with it on publishes the land's year's mean wetness, `land.wetness_year`,
//! in `annual_cells.csv` and `monthly_cells.csv` with every value within
//! 0–1, and draws its map under `--all-images`. A run with it off is covered
//! by the pinned tests: no file changes.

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
            "fms-climate-dry-{name}-{}-{nanos}",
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

/// The smallest world with a continent, for a year and a tenth.
const SMALL: [&str; 17] = [
    "--terrain-frequency",
    "8",
    "--climate-frequency",
    "4",
    "--year-days",
    "20",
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
    "--continent",
];

const FIELD: &str = "land.wetness_year";

fn climate(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .args(args)
        .output()
        .expect("the binary runs")
}

fn text(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The column `name` of the CSV `table`, as numbers.
fn column(table: &str, name: &str) -> Vec<f64> {
    let mut lines = table.lines();
    let header: Vec<&str> = lines.next().expect("a header").split(',').collect();
    let k = header
        .iter()
        .position(|h| *h == name)
        .unwrap_or_else(|| panic!("no column {name} in {header:?}"));
    lines
        .map(|line| {
            line.split(',')
                .nth(k)
                .expect("a full row")
                .parse()
                .expect("a number")
        })
        .collect()
}

#[test]
fn params_lists_the_dry_brightening_and_its_wetness() {
    let output = climate(&["params"]);
    assert!(output.status.success());
    let listed = String::from_utf8(output.stdout).unwrap();
    assert!(
        listed.contains("\nland.dry_brightening = 0.0\n"),
        "{listed}"
    );
    assert!(listed.contains("\nland.dry_wetness = 0.4\n"), "{listed}");
}

#[test]
fn a_dry_brightening_it_cannot_use_is_refused() {
    for set in [
        "land.dry_brightening=-0.1",
        "land.dry_wetness=0",
        "land.dry_wetness=inf",
    ] {
        let output = climate(&["params", "--set", set]);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let name = set.split('=').next().unwrap();
        assert!(!output.status.success(), "{set} was accepted");
        assert!(stderr.contains(name), "{set}: {stderr}");
    }
}

#[test]
fn a_run_with_the_dry_brightening_publishes_the_years_mean_wetness() {
    let dir = TempDir::new("run");
    let out = dir.join("on");
    let mut args = vec!["run"];
    args.extend(SMALL);
    args.extend([
        "--set",
        "land.dry_brightening=0.207",
        "--monthly-cells",
        "--all-images",
        "--out-dir",
        out.to_str().expect("a UTF-8 temporary path"),
    ]);
    let output = climate(&args);
    assert!(
        output.status.success(),
        "the run failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let climate = out.join("climate");
    let annual = text(&climate.join("annual_cells.csv"));
    let land = column(&annual, "land_fraction");
    let mean = column(&annual, FIELD);
    assert_eq!(mean.len(), land.len());
    assert!(
        mean.iter().all(|w| (0.0..=1.0).contains(w)),
        "{mean:?} outside 0–1"
    );
    // The land has a year's mean of its own; a cell without land keeps
    // its start, its soil's critical water, a wetness of 1.
    assert!(land.iter().any(|&f| f > 0.0) && land.contains(&0.0));
    for (w, f) in mean.iter().zip(&land) {
        if *f == 0.0 {
            assert_eq!(*w, 1.0);
        }
    }
    assert!(
        mean.iter().zip(&land).any(|(w, f)| *f > 0.0 && *w < 1.0),
        "no land's year's mean wetness moved"
    );
    let monthly = text(&climate.join("monthly_cells.csv"));
    let by_month = column(&monthly, FIELD);
    assert!(!by_month.is_empty());
    assert!(
        by_month.iter().all(|w| (0.0..=1.0).contains(w)),
        "monthly values outside 0–1"
    );
    assert!(
        climate.join(format!("{FIELD}.png")).exists(),
        "no map of {FIELD}"
    );
}
