//! `fms-climate run`'s monthly normals (`monthly_normals.csv`, `--normal-years`,
//! carried in restart files), run as the real binary on the smallest world
//! (162 cells, a 20-day year of 480 steps, a sample every 6 steps, months of
//! 40): a run made in two legs gives the unsplit run's normals byte for byte,
//! wherever it is split; a file from before the normals continues the model
//! exactly with an empty window; the normals never change the model's state.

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
            "fms-climate-normals-{name}-{}-{nanos}",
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

/// The smallest world and output, on the 162-cell climate grid, in true
/// time.
const SMALL: [&str; 14] = [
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
];

/// `fms-climate run` on the small world with `args`, its output in `out`,
/// which must succeed; returns its standard error.
fn run(out: &Path, args: &[&str]) -> String {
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

/// `args` followed by `path`.
fn with_file(args: &[&str], path: &Path) -> Vec<String> {
    let mut out: Vec<String> = args.iter().map(|a| a.to_string()).collect();
    out.push(arg(path).to_owned());
    out
}

/// Each job's run (its output directory and arguments), four at a time;
/// their standard errors, in order.
fn run_all(jobs: &[(PathBuf, Vec<String>)]) -> Vec<String> {
    let mut out = Vec::new();
    for chunk in jobs.chunks(4) {
        std::thread::scope(|s| {
            let handles: Vec<_> = chunk
                .iter()
                .map(|(dir, args)| {
                    s.spawn(move || {
                        let args: Vec<&str> = args.iter().map(String::as_str).collect();
                        run(dir, &args)
                    })
                })
                .collect();
            out.extend(handles.into_iter().map(|h| h.join().unwrap()));
        });
    }
    out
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

fn normals_csv(out: &Path) -> PathBuf {
    out.join("climate/monthly_normals.csv")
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

/// The model's arrays of a restart file (all but the normals'), as bits.
fn model_arrays(path: &Path) -> (u64, u64, Vec<(String, Vec<u64>)>) {
    let r = Restart::load(path).unwrap();
    let arrays = r
        .arrays()
        .filter(|(n, _)| !n.starts_with("climatology."))
        .map(|(n, v)| (n.to_owned(), v.iter().map(|x| x.to_bits()).collect()))
        .collect();
    (r.grid(), r.step(), arrays)
}

/// The 64-bit FNV-1a hash of `bytes`.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

/// A split of the three-year run: the first leg's `--years`, the second's,
/// and the window.
struct Split {
    name: &'static str,
    first: &'static str,
    second: &'static str,
    window: &'static str,
}

const SPLITS: [Split; 5] = [
    // At the end of year 2 (step 960, a regular sample).
    Split {
        name: "year",
        first: "2",
        second: "1",
        window: "5",
    },
    // Mid-month on a regular sample: step 504, in month 13 (ending at 520).
    Split {
        name: "mid",
        first: "1.05",
        second: "1.95",
        window: "5",
    },
    // Mid-month between samples: step 533, in month 14 (ending at 560); the
    // first leg's last sample is taken only because it ends there.
    Split {
        name: "between",
        first: "1.11",
        second: "1.89",
        window: "5",
    },
    // On month 13's end (step 520) between samples (516 and 522): the first
    // leg closes that month at 520, the unsplit run at 522.
    Split {
        name: "month-end",
        first: "1.0833333333",
        second: "1.9166666667",
        window: "5",
    },
    // At the end of year 2 with a window of one year.
    Split {
        name: "year-w1",
        first: "2",
        second: "1",
        window: "1",
    },
];

#[test]
fn split_runs_give_the_unsplit_normals_and_older_files_start_empty() {
    let dir = TempDir::new("split");
    let file = |name: &str| dir.join(&format!("{name}.fmsrst"));
    let unsplit = |window: &str| format!("unsplit-w{window}");

    // The unsplit runs, and each split's first leg.
    let mut jobs: Vec<(PathBuf, Vec<String>)> = ["5", "1"]
        .iter()
        .map(|window| {
            let name = unsplit(window);
            let args = ["--years", "3", "--normal-years", window, "--save-restart"];
            (dir.join(&name), with_file(&args, &file(&name)))
        })
        .collect();
    for split in &SPLITS {
        let name = format!("{}-1", split.name);
        let args = [
            "--years",
            split.first,
            "--normal-years",
            split.window,
            "--save-restart",
        ];
        jobs.push((dir.join(&name), with_file(&args, &file(&name))));
    }
    run_all(&jobs);

    // The year-end split's first leg, as a file from before the normals:
    // its `climatology.*` arrays stripped.
    let full = Restart::load(&file("year-1")).unwrap();
    assert!(full.names().any(|n| n == "climatology.meta"));
    let mut older = Restart::new(full.grid(), full.step());
    for (name, values) in full.arrays() {
        if !name.starts_with("climatology.") {
            older.put(name, values);
        }
    }
    older.save(&file("older")).unwrap();

    // The second legs, the continuation of the older file, and two warm
    // starts (another CO₂) from the mid-month file (step 504, in month 13).
    let mut legs: Vec<(&str, &str, &str, PathBuf)> = SPLITS
        .iter()
        .map(|s| (s.name, s.second, s.window, file(&format!("{}-1", s.name))))
        .collect();
    legs.push(("older", "1", "5", file("older")));
    legs.push(("warm", "1", "5", file("mid-1")));
    legs.push(("warm-long", "1.1", "5", file("mid-1")));
    let jobs: Vec<(PathBuf, Vec<String>)> = legs
        .iter()
        .map(|(name, years, window, from)| {
            let warm = name.starts_with("warm");
            let name = format!("{name}-2");
            let mut args = with_file(&["--restart"], from);
            args.extend(with_file(
                &["--years", years, "--normal-years", window, "--save-restart"],
                &file(&name),
            ));
            if warm {
                args.extend(["--co2".to_owned(), "840".to_owned()]);
            }
            (dir.join(&name), args)
        })
        .collect();
    let reports = run_all(&jobs);
    let report = |name: &str| &reports[legs.iter().position(|l| l.0 == name).unwrap()];

    // 1. Each split gives the unsplit run's normals, and its whole restart
    // file, byte for byte.
    for (split, report) in SPLITS.iter().zip(&reports) {
        assert!(
            report.contains("restart: an exact continuation")
                && report.contains("monthly normals: restored exactly"),
            "{}: {report}",
            split.name
        );
        let whole = unsplit(split.window);
        assert_same(
            &normals_csv(&dir.join(&whole)),
            &normals_csv(&dir.join(&format!("{}-2", split.name))),
        );
        assert_same(&file(&whole), &file(&format!("{}-2", split.name)));
    }
    // The first leg's own normals end with the sample its last step takes:
    // the month-end split closes month 13 at step 520.
    let first = text(&normals_csv(&dir.join("month-end-1")));
    assert!(
        first.lines().nth(1).unwrap().starts_with("1,0,2,"),
        "{first}"
    );
    // Three years held of every month, or one.
    for (window, years) in [("5", "3"), ("1", "1")] {
        let csv = text(&normals_csv(&dir.join(&unsplit(window))));
        let mut lines = csv.lines();
        assert_eq!(
            lines.next().unwrap(),
            "month,cell,years,atm.surface_air_temperature,atm.precipitation,atm.snowfall,\
             atm.evaporation,land.soil_water,land.snow"
        );
        let rows: Vec<&str> = lines.collect();
        assert_eq!(rows.len(), 12 * 162);
        assert!(rows.iter().all(|r| r.split(',').nth(2) == Some(years)));
        assert!(rows[0].starts_with("1,0,") && rows[12 * 162 - 1].starts_with("12,161,"));
    }

    // 2. The older file continues the model exactly, with an empty window.
    // It starts on a year's end, so nothing is left out.
    let older = report("older");
    assert!(
        older.contains("restart: an exact continuation")
            && older.contains("monthly normals: none in the file, the window starts empty\n"),
        "{older}"
    );
    let summary = text(&dir.join("older-2/climate/summary.txt"));
    assert!(
        summary.contains("monthly normals: none in the file")
            && summary.contains("Monthly normals: a window of 5 years, 1 to 1 years held"),
        "{summary}"
    );
    assert_eq!(
        model_arrays(&file("older-2")),
        model_arrays(&file("year-2"))
    );

    // A warm start carries no normals over, and leaves out the month in
    // progress (13, ending at step 520): a year from step 504 then closes
    // only 11 months it keeps, and writes no normals; 1.1 years (to step
    // 1032, past month 25's end at 1000) close all 12, one year each.
    for name in ["warm", "warm-long"] {
        let r = report(name);
        assert!(
            r.contains("not an exact continuation")
                && r.contains(
                    "monthly normals: not carried over a warm start, the window starts empty; \
                     the month in progress is left out"
                ),
            "{name}: {r}"
        );
    }
    assert!(!normals_csv(&dir.join("warm-2")).exists());
    let summary = text(&dir.join("warm-2/climate/summary.txt"));
    assert!(
        summary.contains(
            "Monthly normals: a window of 5 years, 0 to 1 years held per month; \
             monthly_normals.csv is not written: 1 of the 12 months hold no year yet"
        ),
        "{summary}"
    );
    let csv = text(&normals_csv(&dir.join("warm-long-2")));
    let rows: Vec<&str> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 12 * 162);
    assert!(rows.iter().all(|r| r.split(',').nth(2) == Some("1")));

    // 3. The window never changes the model's state.
    assert_eq!(
        model_arrays(&file(&unsplit("1"))),
        model_arrays(&file(&unsplit("5")))
    );
    assert_ne!(
        read(&file(&unsplit("1"))),
        read(&file(&unsplit("5"))),
        "the windows' normals differ"
    );

    // 5. The pinned normals of the unsplit three-year run with a window of
    // five years (`--terrain-frequency 8 --year-days 20 --climate-frequency 4
    // --ocean-jumps 0 --years 3 --normal-years 5`), taken when the normals
    // were built (M3 step 2.2). Re-pinned only when the model's physics
    // changes.
    const PINNED: u64 = 0x4604_e42e_342c_202f;
    let hash = fnv1a(&read(&normals_csv(&dir.join(&unsplit("5")))));
    assert_eq!(hash, PINNED, "monthly_normals.csv hashes to {hash:#018x}");
}
