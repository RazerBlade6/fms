//! `fms-climate run --climate-temperature 2m` (M3 step 9, the default since
//! 2026-12-04), run as the real binary on the smallest world with a
//! continent (162 cells, a 20-day year of 480 steps): the run is the run
//! with `--climate-temperature surface-air` bit for bit, its normals gain
//! the land's 2 m temperature, which the terrain-grid climate reads; the
//! summary says so and gives the 2 m temperature's gap from the skin; a run
//! split in two legs continues it bit for bit, on any thread count;
//! changing the temperature between legs follows the normals' rule for
//! changed fields; a run with neither option is the `2m` run; and the
//! terrain-grid climate of each reading is pinned.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

use fms_restart::Restart;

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
            "fms-climate-2m-{name}-{}-{nanos}",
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

/// The smallest world with a continent, on the 162-cell climate grid, in
/// true time, its normals over two years (as `normals.rs`'s pinned run).
const SMALL: [&str; 20] = [
    "--terrain-frequency",
    "8",
    "--year-days",
    "20",
    "--width",
    "32",
    "--frames",
    "2",
    "--movie-days",
    "2",
    "--climate-frequency",
    "4",
    "--ocean-jumps",
    "0",
    "--continent",
    "--normal-years",
    "2",
    "--river-flow",
    "1000",
    "--all-images",
];

const TWO_METRES: [&str; 2] = ["--climate-temperature", "2m"];

/// The surface air's reading, which is not the default.
const SURFACE_AIR: [&str; 2] = ["--climate-temperature", "surface-air"];

/// `fms-climate run` on the small world with `args`, its output in `out`,
/// which must succeed; returns its standard error.
fn run(out: &Path, args: &[String]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_fms-climate"))
        .arg("run")
        .args(SMALL)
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

/// Each job's run (its output directory and arguments), four at a time;
/// their standard errors, in order.
fn run_all(jobs: &[(PathBuf, Vec<String>)]) -> Vec<String> {
    let mut out = Vec::new();
    for chunk in jobs.chunks(4) {
        std::thread::scope(|s| {
            let handles: Vec<_> = chunk
                .iter()
                .map(|(dir, args)| s.spawn(move || run(dir, args)))
                .collect();
            out.extend(handles.into_iter().map(|h| h.join().unwrap()));
        });
    }
    out
}

/// The arguments `parts`, as strings.
fn args(parts: &[&[&str]]) -> Vec<String> {
    parts.concat().iter().map(|a| a.to_string()).collect()
}

fn read(path: &Path) -> Vec<u8> {
    std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn text(path: &Path) -> String {
    String::from_utf8(read(path)).unwrap()
}

fn arg(path: &Path) -> &str {
    path.to_str().expect("a UTF-8 temporary path")
}

/// The 64-bit FNV-1a hash of `bytes`.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// The restart arrays of the 2 m temperatures.
const ARRAYS: [&str; 2] = ["physics.temperature_2m", "physics.land_temperature_2m"];

/// The model's arrays of a restart file (all but the normals' and the 2 m
/// temperatures'), as bits.
fn model_arrays(path: &Path) -> (u64, Vec<(String, Vec<u64>)>) {
    let r = Restart::load(path).unwrap();
    let arrays = r
        .arrays()
        .filter(|(n, _)| !n.starts_with("climatology.") && !ARRAYS.contains(n))
        .map(|(n, v)| (n.to_owned(), v.iter().map(|x| x.to_bits()).collect()))
        .collect();
    (r.step(), arrays)
}

fn has_array(path: &Path, name: &str) -> bool {
    Restart::load(path).unwrap().names().any(|n| n == name)
}

/// `csv` with only its first `columns` columns.
fn leading(csv: &str, columns: usize) -> String {
    csv.lines()
        .map(|line| {
            let kept: Vec<&str> = line.split(',').take(columns).collect();
            format!("{}\n", kept.join(","))
        })
        .collect()
}

/// The two files are the same byte for byte.
fn assert_same(a: &Path, b: &Path) {
    assert!(
        read(a) == read(b),
        "{} and {} differ",
        a.display(),
        b.display()
    );
}

/// A value printed as `{:+.2} K` after `after` in `line`.
fn kelvin(line: &str, after: &str) -> f64 {
    line.split(after)
        .nth(1)
        .and_then(|r| r.split(" K").next())
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| panic!("no `{after}` value in {line}"))
}

#[test]
fn with_the_2m_temperature_the_run_is_the_same_and_its_climate_reads_it() {
    let dir = TempDir::new("runs");
    let file = |name: &str| dir.join(&format!("{name}.fmsrst"));
    let save = |name: &str| ["--save-restart".to_owned(), arg(&file(name)).to_owned()];
    let leg = |years: &str, two: bool, name: &str| {
        let mut a = args(&[&["--years", years]]);
        a.extend(args(&[if two { &TWO_METRES } else { &SURFACE_AIR }]));
        a.extend(save(name));
        (dir.join(name), a)
    };
    // Two and a half years without and with; with on four threads (one by
    // default on this grid); each one's first leg, to step 504, in the
    // middle of month 13; and two and a half years with neither option.
    let mut four = leg("2.5", true, "four");
    four.1.extend(args(&[&["--threads", "4"]]));
    let mut default = args(&[&["--years", "2.5"]]);
    default.extend(save("default"));
    run_all(&[
        leg("2.5", false, "off"),
        leg("2.5", true, "on"),
        four,
        leg("1.05", true, "on-1"),
        leg("1.05", false, "off-1"),
        (dir.join("default"), default),
    ]);
    // Second legs: with from with, with from without, without from with.
    let second = |from: &str, two: bool, name: &str| {
        let mut a = args(&[&["--years", "1.45", "--restart", arg(&file(from))]]);
        a.extend(args(&[if two { &TWO_METRES } else { &SURFACE_AIR }]));
        a.extend(save(name));
        (dir.join(name), a)
    };
    let reports = run_all(&[
        second("on-1", true, "on-2"),
        second("off-1", true, "off-on"),
        second("on-1", false, "on-off"),
    ]);
    let climate = |run: &str, name: &str| dir.join(run).join("climate").join(name);

    // The model is the same bit for bit; only the run with the 2 m
    // temperature saves its arrays.
    assert_eq!(model_arrays(&file("off")), model_arrays(&file("on")));
    for name in ARRAYS {
        assert!(has_array(&file("on"), name) && !has_array(&file("off"), name));
    }
    // The normals gain the 2 m temperature's column; the others are the same.
    let (off, on) = (
        text(&climate("off", "monthly_normals.csv")),
        text(&climate("on", "monthly_normals.csv")),
    );
    let header = |csv: &str| csv.lines().next().unwrap().split(',').count();
    assert_eq!((header(&off), header(&on)), (3 + 8, 3 + 9));
    assert!(on.lines().next().unwrap().ends_with(",land.temperature_2m"));
    assert_eq!(leading(&on, 11), off);
    // The 2 m temperature's map, only with it.
    assert!(climate("on", "atm.temperature_2m.png").exists());
    assert!(!climate("off", "atm.temperature_2m.png").exists());
    // The summary says which temperature the climate read, and gives the
    // gap from the skin; without, neither.
    let (off, on) = (
        text(&climate("off", "summary.txt")),
        text(&climate("on", "summary.txt")),
    );
    let reads = "Terrain-grid climate: it reads the normals' land.temperature_2m";
    let gap = "2 m air temperature less the skin temperature, final-year mean (area-weighted): ";
    assert!(on.contains(reads) && on.contains("Land 2 m air temperature, annual mean: "));
    assert!(!off.contains(reads) && !off.contains(gap));
    let line = on.lines().find(|l| l.starts_with(gap)).unwrap();
    for after in ["land ", "sea "] {
        let v = kelvin(line, after);
        assert!(v.abs() < 10.0, "{line}");
    }
    assert!(line.ends_with("ice sheets -"), "no ice sheet here: {line}");
    assert!(
        on.contains("their annual means: land.temperature_2m "),
        "{on}"
    );
    // The terrain-grid climate differs: it reads another temperature.
    assert!(read(&climate("on", "land_climate.csv")) != read(&climate("off", "land_climate.csv")));

    // On four threads, and split in two legs, the same bit for bit.
    for run in ["four", "on-2"] {
        assert_same(&file("on"), &file(run));
        for name in [
            "monthly_normals.csv",
            "land_climate.csv",
            "koppen.csv",
            "biomes.csv",
            "summary.txt",
        ] {
            if name == "summary.txt" && run == "on-2" {
                continue;
            }
            assert_same(&climate("on", name), &climate(run, name));
        }
    }
    assert!(
        reports[0].contains("restart: an exact continuation")
            && reports[0].contains("monthly normals: restored exactly"),
        "{}",
        reports[0]
    );
    // From a file without the 2 m temperature: the model continues exactly,
    // the normals start empty and say why.
    assert!(
        reports[1].contains("restart: an exact continuation"),
        "{}",
        reports[1]
    );
    assert!(
        reports[1].contains(
            "monthly normals: adapted: the file lacks the field(s) land.temperature_2m: \
             the monthly normals start empty"
        ),
        "{}",
        reports[1]
    );
    assert_eq!(model_arrays(&file("off-on")), model_arrays(&file("off")));
    // From a file with it, without: the eight restored and the run is the
    // run without, its normals included.
    assert!(
        reports[2].contains(
            "monthly normals: adapted: the file holds 9 fields and this run 8: only this run's \
             are restored"
        ),
        "{}",
        reports[2]
    );
    assert_same(&file("off"), &file("on-off"));
    assert_same(
        &climate("off", "monthly_normals.csv"),
        &climate("on-off", "monthly_normals.csv"),
    );

    // With neither option, the run is the `2m` run: the default.
    for name in ["monthly_normals.csv", "land_climate.csv"] {
        assert_same(&climate("on", name), &climate("default", name));
    }

    // The pinned terrain-grid climate of the two-and-a-half-year run with
    // the 2 m temperature (`--terrain-frequency 8 --year-days 20
    // --climate-frequency 4 --ocean-jumps 0 --continent --normal-years 2
    // --years 2.5 --climate-temperature 2m`), taken when the 2 m
    // temperature was added (M3 step 9.2), and re-taken when the
    // precipitation's normal came to be made from its total (M3 step 10.2,
    // 2026-12-04; before it, `0xe567_23cc_271e_6362`). Re-pinned only when
    // the model's physics, the 2 m temperature's diagnosis, the downscaling,
    // the biome rule, the terrain cells' parents or how the normals are made
    // change.
    const PINNED: u64 = 0x33c0_0bad_600a_6f91;
    let hash = fnv1a(&read(&climate("on", "land_climate.csv")));
    assert_eq!(hash, PINNED, "land_climate.csv hashes to {hash:#018x}");
    // And of the same run with `--climate-temperature surface-air`, the
    // default before 2026-12-04: the pin `normals.rs` held for the run's
    // terrain-grid climate from M3 steps 1.3, 3.2 and 4.2, as re-taken on
    // 2026-12-03, moved here, and re-taken when the precipitation's normal
    // came to be made from its total (M3 step 10.2, 2026-12-04; before it,
    // `0x765e_466a_07df_29bc`). Re-pinned only when the model's physics, the
    // downscaling, the biome rule, the terrain cells' parents or how the
    // normals are made change.
    const PINNED_SURFACE_AIR: u64 = 0x1cba_bea2_8109_3c66;
    let hash = fnv1a(&read(&climate("off", "land_climate.csv")));
    assert_eq!(
        hash, PINNED_SURFACE_AIR,
        "the surface air's land_climate.csv hashes to {hash:#018x}"
    );
}
