//! `fms-climate run --prescribed-sea FILE` as shipped, on a small world
//! with a continent and a 20-day year, from a file the test writes: the run
//! holds the file's sea, its energy budget closes, an override is recorded,
//! and a run resumed from a restart continues it exactly.

use std::path::{Path, PathBuf};
use std::process::Command;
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
            "fms-climate-sea-{name}-{}-{nanos}",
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

/// A prescribed-sea file of 12 slices on a 2° grid: the sea colder towards
/// the poles (below freezing near them) and warming a kelvin a slice, with
/// ice poleward of 55° growing through the year.
fn write_sea(path: &Path) {
    let (nlat, nlon, slices) = (90, 180, 12);
    let mut bytes = format!("FMSSEA 1 {nlat} {nlon} {slices}\n").into_bytes();
    let lat = |j: usize| -90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64;
    let mut cover = Vec::new();
    for s in 0..slices {
        for j in 0..nlat {
            let t = 268.0 + 30.0 * fms_math::cos(lat(j).to_radians()) + s as f64;
            let c = if lat(j).abs() > 55.0 {
                0.5 + 0.04 * s as f64
            } else {
                0.0
            };
            for _ in 0..nlon {
                bytes.extend_from_slice(&(t as f32).to_le_bytes());
                cover.extend_from_slice(&(c as f32).to_le_bytes());
            }
        }
    }
    bytes.extend_from_slice(&cover);
    std::fs::write(path, bytes).unwrap();
}

/// `fms-climate run` on the small world with a continent, the sea in
/// `sea`, `args` and its output in `out`; returns its standard error.
fn run(sea: &Path, out: &Path, args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .arg("run")
        .args([
            "--terrain-frequency",
            "8",
            "--climate-frequency",
            "4",
            "--continent",
            "--year-days",
            "20",
            "--width",
            "32",
            "--frames",
            "2",
            "--movie-days",
            "2",
        ])
        .arg("--prescribed-sea")
        .arg(sea)
        .args(args)
        .arg("--out-dir")
        .arg(out)
        .output()
        .expect("the binary runs");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "fms-climate run {args:?} failed:\n{stderr}"
    );
    stderr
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
fn a_prescribed_sea_holds_the_file_closes_its_budget_and_resumes_exactly() {
    let dir = TempDir::new("run");
    let sea = dir.join("sea.bin");
    write_sea(&sea);
    let straight = dir.join("straight");
    let end = dir.join("straight.fmsrst");
    let end = end.to_str().unwrap();
    run(
        &sea,
        &straight,
        &[
            "--years",
            "2",
            "--set",
            "land.albedo=0.22",
            "--save-restart",
            end,
        ],
    );
    let summary = std::fs::read_to_string(straight.join("climate/summary.txt")).unwrap();
    assert!(
        summary.contains("parameter override: land.albedo = 0.22 (default 0.2389)"),
        "{summary}"
    );
    assert!(summary.contains("the prescribed sea's uptake"), "{summary}");
    // The residual of the final year wanders with the year measured, with
    // either set of defaults (the release binary on this small world, 162
    // cells and a 20-day year): old defaults on the old layers +0.04, −0.22
    // and −0.04 W/m² after 2, 8 and 16 years; new defaults +0.53, −0.13,
    // −0.12 and +0.27 after 2, 4, 8 and 16 years, beside an atmosphere's
    // uptake of ±1 to 12 W/m². So 0.05 was one run's luck, not the budget's
    // accuracy; 0.8 is 1.5 times the largest seen and still catches a
    // missing term of the budget's size. Full Earth runs close to 0.02 to
    // 0.07 W/m².
    let residual = number_after(&summary, "residual");
    assert!(residual.abs() < 0.8, "energy residual {residual} W/m²");
    // As set on the last radiation step.
    let departure = number_after(&summary, "at the last radiation step, sea temperature");
    assert!(departure < 1e-6, "sea temperature off by {departure} K");
    let cover = number_after(&summary, "K, ice cover");
    assert!(cover < 1e-6, "ice cover off by {cover}");
    assert!(!straight.join("climate/ocean_heat_transport.csv").exists());

    // In two legs.
    let (first, second) = (dir.join("first"), dir.join("second"));
    let (half, resumed) = (dir.join("half.fmsrst"), dir.join("resumed.fmsrst"));
    let half = half.to_str().unwrap();
    let resumed = resumed.to_str().unwrap();
    run(
        &sea,
        &first,
        &[
            "--years",
            "1",
            "--set",
            "land.albedo=0.22",
            "--save-restart",
            half,
        ],
    );
    let stderr = run(
        &sea,
        &second,
        &[
            "--years",
            "1",
            "--set",
            "land.albedo=0.22",
            "--restart",
            half,
            "--save-restart",
            resumed,
        ],
    );
    assert!(stderr.contains("an exact continuation"), "{stderr}");
    assert!(
        std::fs::read(end).unwrap() == std::fs::read(resumed).unwrap(),
        "the resumed run's end differs from the straight run's"
    );
    // A run with another prescribed ice is not the same run.
    let stderr = run(
        &sea,
        &dir.join("thicker"),
        &[
            "--years",
            "1",
            "--set",
            "land.albedo=0.22",
            "--prescribed-ice-thickness",
            "2",
            "--restart",
            half,
        ],
    );
    assert!(stderr.contains("settings differ"), "{stderr}");
}
