//! `fms-climate drainage`, run as the real binary: on the idealized continent
//! at small grids it writes every file, with the stated headers, basins that
//! sum to the land's area, and maps of the expected size, and with
//! `--routing-height low` the same tables (the continent has nothing finer
//! than its cells); on Earth (slow tier, needs ETOPO) it runs and writes its
//! files with either routing height.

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
            "fms-climate-drainage-{name}-{}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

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

const FILES: [&str; 6] = [
    "summary.txt",
    "drainage.csv",
    "basins.csv",
    "pits.csv",
    "drainage.area.png",
    "hydro.fill_depth.png",
];

fn png_size(path: &Path) -> (u32, u32) {
    let file = std::fs::File::open(path).unwrap();
    let decoder = png::Decoder::new(std::io::BufReader::new(file));
    let reader = decoder.read_info().unwrap();
    let info = reader.info();
    (info.width, info.height)
}

/// Half a unit in the last digit of a number as printed.
fn half_unit(printed: &str) -> f64 {
    let mantissa = printed.split(['e', 'E']).next().unwrap();
    let exponent: i32 = printed
        .split(['e', 'E'])
        .nth(1)
        .map_or(0, |e| e.parse().unwrap());
    let decimals = mantissa.split('.').nth(1).map_or(0, str::len) as i32;
    0.5 * 10f64.powi(exponent - decimals)
}

#[test]
fn drainage_on_the_continent_writes_every_file() {
    let tmp = TempDir::new("continent");
    let out = tmp.0.to_str().unwrap();
    let width = 128;
    let output = fms(&[
        "drainage",
        "--continent",
        "--terrain-frequency",
        "20",
        "--climate-frequency",
        "8",
        "--width",
        &width.to_string(),
        "--largest",
        "3",
        "--out-dir",
        out,
    ]);
    let dir = tmp.0.join("drainage");
    for file in FILES {
        assert!(dir.join(file).is_file(), "{file} is missing");
    }
    let read = |name: &str| std::fs::read_to_string(dir.join(name)).unwrap();

    // The summary is what was printed, and it names the land's area.
    let summary = read("summary.txt");
    assert!(String::from_utf8_lossy(&output.stdout).starts_with(&summary));
    let land = summary
        .lines()
        .next()
        .unwrap()
        .split("; land ")
        .nth(1)
        .and_then(|s| s.split(" km2").next())
        .expect("the first line gives the land's area");
    let land_km2: f64 = land.parse().unwrap();

    let header = |text: &str| text.lines().next().unwrap().to_string();
    let drainage = read("drainage.csv");
    assert_eq!(
        header(&drainage),
        "cell,latitude_deg,longitude_deg,area_km2,height_m,level_m,downstream,\
         drainage_area_km2,mouth,pit"
    );
    let basins = read("basins.csv");
    assert_eq!(
        header(&basins),
        "basin,mouth,latitude_deg,longitude_deg,area_km2,cells"
    );
    let pits = read("pits.csv");
    assert_eq!(
        header(&pits),
        "pit,cell,latitude_deg,longitude_deg,height_m,sill,sill_latitude_deg,\
         sill_longitude_deg,spill_height_m,target,flooded_cells,flooded_area_km2,\
         flooded_volume_km3"
    );

    // The basins' areas sum to the land's to the printed digits, and their
    // cells to the land cells, one row each in drainage.csv.
    let (mut sum, mut slack, mut cells) = (0.0, half_unit(land), 0);
    for row in basins.lines().skip(1) {
        let columns: Vec<&str> = row.split(',').collect();
        sum += columns[4].parse::<f64>().unwrap();
        slack += half_unit(columns[4]);
        cells += columns[5].parse::<usize>().unwrap();
    }
    assert!(
        (sum - land_km2).abs() <= slack,
        "basins {sum} km2 against the land's {land_km2} (within {slack})"
    );
    assert_eq!(cells, drainage.lines().count() - 1);
    assert!(basins.lines().count() > 2);

    let size = (width, width / 2 + 44);
    for map in ["drainage.area.png", "hydro.fill_depth.png"] {
        assert_eq!(png_size(&dir.join(map)), size, "{map}");
    }
}

#[test]
fn the_continents_lows_give_the_same_tables_as_its_mean() {
    let run = |height: &str| {
        let tmp = TempDir::new(height);
        let output = fms(&[
            "drainage",
            "--continent",
            "--terrain-frequency",
            "20",
            "--climate-frequency",
            "8",
            "--width",
            "64",
            "--routing-height",
            height,
            "--out-dir",
            tmp.0.to_str().unwrap(),
        ]);
        let dir = tmp.0.join("drainage");
        let tables: Vec<String> = ["drainage.csv", "basins.csv", "pits.csv"]
            .iter()
            .map(|f| std::fs::read_to_string(dir.join(f)).unwrap())
            .collect();
        (tables, String::from_utf8_lossy(&output.stdout).into_owned())
    };
    let (mean, mean_out) = run("mean");
    let (low, low_out) = run("low");
    assert_eq!(mean, low);
    assert!(
        mean_out.contains("routing height: each cell's mean"),
        "{mean_out}"
    );
    assert!(
        low_out.contains("routing height: each cell's lowest point")
            && low_out.contains(" 0 land cells lie more than 1 m below their mean")
            && low_out.contains("; 0 land cells have a low below sea level"),
        "{low_out}"
    );
}

#[test]
fn a_routing_height_other_than_mean_or_low_is_refused() {
    let output = Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .args(["drainage", "--continent", "--routing-height", "median"])
        .output()
        .expect("the binary runs");
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("--routing-height") && stderr.contains("mean") && stderr.contains("low"),
        "{stderr}"
    );
}

/// Earth's drainage at the default grids on `height`; needs
/// `scripts/fetch-etopo.sh`. Its numbers are reported, never asserted.
fn drainage_on_earth(height: &str) {
    let tmp = TempDir::new(&format!("earth-{height}"));
    let world = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../worlds/earth.world");
    let output = fms(&[
        "drainage",
        "--world",
        world.to_str().unwrap(),
        "--routing-height",
        height,
        "--largest",
        "10",
        "--out-dir",
        tmp.0.to_str().unwrap(),
    ]);
    eprintln!("{}", String::from_utf8_lossy(&output.stdout));
    let dir = tmp.0.join("drainage");
    for file in FILES {
        assert!(dir.join(file).is_file(), "{file} is missing");
    }
}

#[test]
#[ignore = "needs data/ETOPO_2022_v1_60s_N90W180_surface.tif; run with --ignored (~10 s)"]
fn drainage_on_earth_writes_its_files() {
    drainage_on_earth("mean");
}

#[test]
#[ignore = "needs data/ETOPO_2022_v1_60s_N90W180_surface.tif; run with --ignored (~15 s)"]
fn drainage_on_earths_lows_writes_its_files() {
    drainage_on_earth("low");
}
