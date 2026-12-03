//! The images `fms-climate run` writes, run as the real binary on the
//! smallest world (162 cells, a 20-day year, a year and a tenth in true
//! time): four final-year mean maps, the terrain-grid climate's four maps,
//! the rivers' map and the basins' map by default, and with `--all-images`
//! the GIF, the charts and the other maps (the four `hydro.*` fields' among
//! them) as well.

use std::collections::BTreeSet;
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
            "fms-climate-images-{name}-{}-{nanos}",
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

/// `fms-climate run` on the smallest world with `args`, its output in
/// `out`; it must succeed. Returns the images (`.png` and `.gif`) it wrote
/// to `out/climate`, by file name.
fn images(out: &Path, args: &[&str]) -> BTreeSet<String> {
    let output = Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .arg("run")
        .args([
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
        ])
        .args(args)
        .arg("--out-dir")
        .arg(out)
        .output()
        .expect("the binary runs");
    assert!(
        output.status.success(),
        "fms-climate run {args:?} failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let dir = out.join("climate");
    assert!(dir.join("summary.txt").exists(), "no summary.txt");
    std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .filter(|name| name.ends_with(".png") || name.ends_with(".gif"))
        .collect()
}

#[test]
fn a_default_run_writes_four_maps_and_all_images_writes_the_rest() {
    let dir = TempDir::new("run");
    let default = images(&dir.join("default"), &[]);
    let expected: BTreeSet<String> = [
        "rad.surface_temperature.png",
        "atm.precipitation.png",
        "atm.evaporation.png",
        "land.ice_sheet.png",
        "climate.temperature.png",
        "climate.precipitation.png",
        "climate.koppen.png",
        "climate.biome.png",
        "hydro.rivers.png",
        "hydro.basins.png",
    ]
    .into_iter()
    .map(String::from)
    .collect();
    assert_eq!(default, expected);

    let all = images(&dir.join("all"), &["--all-images"]);
    for name in expected.iter().map(String::as_str).chain([
        "dyn.surface_pressure.gif",
        "dyn.surface_pressure.png",
        "zonal_mean.png",
        "overturning.png",
        "rain_belt.png",
        "ocean_heat_transport.png",
        "atm.sea_level_pressure.png",
        "ocean.basin.png",
        "ocean.gyre_streamfunction.png",
        "ocean.gyre_heating.png",
        "atm.cloud_cover.png",
        "hydro.drainage_area.png",
        "hydro.fill_depth.png",
        "hydro.runoff.png",
        "hydro.discharge.png",
        "land.open_water_evaporation.png",
    ]) {
        assert!(all.contains(name), "--all-images wrote no {name}: {all:?}");
    }
}
