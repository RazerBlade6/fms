//! `fms-climate run`'s monthly normals (`monthly_normals.csv`, `--normal-years`,
//! carried in restart files), run as the real binary on the smallest world
//! (162 cells, a 20-day year of 480 steps, a sample every 6 steps, months of
//! 40): a run made in two legs gives the unsplit run's normals byte for byte,
//! wherever it is split; a file from before the normals continues the model
//! exactly with an empty window; the normals never change the model's state;
//! with land, a run split between two samples gives the same normals of the
//! runoff and of open water's evaporation.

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

/// `csv` with only the first `columns` of its fields' columns (after
/// `month,cell,years`) on each line.
fn leading(csv: &str, columns: usize) -> String {
    csv.lines()
        .map(|line| {
            let kept: Vec<&str> = line.split(',').take(3 + columns).collect();
            format!("{}\n", kept.join(","))
        })
        .collect()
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
    // Three years held of every month, or one; no runoff and no open water
    // at the land without land; and the 2 m temperature's column, which the
    // terrain-grid climate reads by default.
    for (window, years) in [("5", "3"), ("1", "1")] {
        let csv = text(&normals_csv(&dir.join(&unsplit(window))));
        let mut lines = csv.lines();
        assert_eq!(
            lines.next().unwrap(),
            "month,cell,years,atm.surface_air_temperature,atm.precipitation,atm.snowfall,\
             atm.evaporation,land.soil_water,land.snow,land.runoff,land.open_water_evaporation,\
             land.temperature_2m"
        );
        let rows: Vec<&str> = lines.collect();
        assert_eq!(rows.len(), 12 * 162);
        assert!(rows.iter().all(|r| r.split(',').nth(2) == Some(years)));
        assert!(rows[0].starts_with("1,0,") && rows[12 * 162 - 1].starts_with("12,161,"));
        assert!(rows.iter().all(|r| r.split(',').nth(9) == Some("0")));
        assert!(rows.iter().all(|r| r.split(',').nth(10) == Some("0")));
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
    // changes. The runoff's column, open water's and the 2 m temperature's
    // came after (M3 steps 5.3, 6.1 and 9, the last kept by default since
    // 2026-12-04): the hash is of the file without them, the six fields'
    // columns as they were. Re-taken when the precipitation's, snowfall's and
    // evaporation's normals came to be made from totals (M3 step 10.2,
    // 2026-12-04; before it, `0x4604_e42e_342c_202f`), the other three
    // columns unchanged.
    const PINNED: u64 = 0xd35f_8d96_3d70_063e;
    let six = leading(&text(&normals_csv(&dir.join(&unsplit("5")))), 6);
    let hash = fnv1a(six.as_bytes());
    assert_eq!(
        hash, PINNED,
        "monthly_normals.csv's first six fields hash to {hash:#018x}"
    );
}

/// The rivers of the continent's run at 1000 m³/s: `rivers.csv` and
/// `land_rivers.csv` beside it, against each other and the summary, and the
/// map's size.
fn check_rivers(summary: &str, rivers: &Path) {
    const THRESHOLD: f64 = 1000.0;
    let dir = rivers.parent().unwrap();
    let rivers_csv = text(rivers);
    let land_rivers = text(&dir.join("land_rivers.csv"));
    let mut rows = rivers_csv.lines();
    assert_eq!(
        rows.next().unwrap(),
        "river,mouth,latitude_deg,longitude_deg,basin_area_km2,discharge_m3s,months_flowing,\
         m01,m02,m03,m04,m05,m06,m07,m08,m09,m10,m11,m12"
    );
    let rows: Vec<Vec<&str>> = rows.map(|l| l.split(',').collect()).collect();
    assert!(!rows.is_empty());
    let flow = |r: &Vec<&str>| r[5].parse::<f64>().unwrap();
    for (k, r) in rows.iter().enumerate() {
        assert_eq!(r.len(), 19);
        assert_eq!(r[0], (k + 1).to_string());
        assert!(flow(r) >= THRESHOLD, "{r:?}");
        let months: usize = r[6].parse().unwrap();
        let flowing = r[7..]
            .iter()
            .filter(|q| q.parse::<f64>().unwrap() >= THRESHOLD)
            .count();
        // Seven digits can round a month across the threshold.
        assert!(months.abs_diff(flowing) <= 1, "{r:?}");
    }
    assert!(rows.windows(2).all(|w| flow(&w[0]) >= flow(&w[1])));

    // land_rivers.csv: one row per land terrain cell, and its mouths that
    // are rivers are rivers.csv's.
    let mut lines = land_rivers.lines();
    assert_eq!(
        lines.next().unwrap(),
        "cell,latitude_deg,longitude_deg,area_km2,downstream,mouth,drainage_area_km2,\
         runoff_mm_day,discharge_m3s,river"
    );
    let cells: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    let land_climate = text(&dir.join("land_climate.csv"));
    assert_eq!(cells.len(), land_climate.lines().count() - 1);
    let mut mouths: Vec<&str> = cells
        .iter()
        .filter(|c| c[0] == c[5] && c[9] == "1")
        .map(|c| c[0])
        .collect();
    mouths.sort_unstable();
    let mut listed: Vec<&str> = rows.iter().map(|r| r[1]).collect();
    listed.sort_unstable();
    assert_eq!(mouths, listed);
    for c in &cells {
        let q: f64 = c[8].parse().unwrap();
        assert_eq!(c[9] == "1", q >= THRESHOLD, "{c:?}");
    }
    let river_cells = cells.iter().filter(|c| c[9] == "1").count();
    assert!(
        summary.contains(&format!(
            "Rivers, a yearly mean flow of at least 1000 m³/s: {river_cells} land cells, "
        )) && summary.contains(&format!("; {} river mouths\n", rows.len())),
        "{summary}"
    );

    // The map: the run's width (32), half of it high, and the legend.
    let file = std::fs::File::open(dir.join("hydro.rivers.png")).unwrap();
    let reader = png::Decoder::new(std::io::BufReader::new(file))
        .read_info()
        .unwrap();
    assert_eq!((reader.info().width, reader.info().height), (32, 16 + 44));

    // The pinned rivers of this run, taken when the rivers were extracted
    // (M3 step 5.5). Re-pinned only when the model's physics, the routing,
    // the discharge or the rivers' rule change.
    const PINNED: u64 = 0x8894_35a8_b71c_98e1;
    let hash = fnv1a(rivers_csv.as_bytes());
    assert_eq!(hash, PINNED, "rivers.csv hashes to {hash:#018x}");
}

/// Half a unit in the last digit of a number as printed.
fn half_unit(printed: &str) -> f64 {
    let mut parts = printed.split(['e', 'E']);
    let mantissa = parts.next().unwrap();
    let exponent: i32 = parts.next().map_or(0, |e| e.parse().unwrap());
    let decimals = mantissa.split('.').nth(1).map_or(0, str::len) as i32;
    0.5 * 10f64.powi(exponent - decimals)
}

/// The share of the land in `summary.txt`'s terrain-grid line, in percent.
fn land_percent(summary: &str) -> f64 {
    let line = summary
        .lines()
        .find(|l| l.starts_with("Terrain grid: "))
        .unwrap_or_else(|| panic!("no terrain-grid line: {summary}"));
    let after = line.split("land ").nth(1).unwrap();
    after.split('%').next().unwrap().parse().unwrap()
}

#[test]
fn the_run_writes_its_terrain_climate() {
    let dir = TempDir::new("terrain");
    let file = |name: &str| dir.join(&format!("{name}.fmsrst"));
    // The window is the two years the table pinned below was taken with (the
    // default then).
    // Rivers from 1000 m³/s, which this coarse world's land reaches.
    let land = ["--continent", "--normal-years", "2", "--river-flow", "1000"];
    // A run of two and a half years with land, the same run split mid-month
    // (step 504, in month 13), and one without land.
    run_all(&[
        (
            dir.join("unsplit"),
            with_file(
                &[&land[..], &["--years", "2.5", "--save-restart"]].concat(),
                &file("unsplit"),
            ),
        ),
        (
            dir.join("first"),
            with_file(
                &[&land[..], &["--years", "1.05", "--save-restart"]].concat(),
                &file("first"),
            ),
        ),
        (dir.join("sea"), vec!["--years".into(), "1.1".into()]),
    ]);
    let mut second = with_file(&[&land[..], &["--restart"]].concat(), &file("first"));
    second.extend(["--years".to_owned(), "1.45".to_owned()]);
    let report = run_all(&[(dir.join("second"), second)]).remove(0);
    assert!(
        report.contains("restart: an exact continuation"),
        "{report}"
    );

    let climate = |run: &str, name: &str| dir.join(run).join("climate").join(name);
    for png in [
        "climate.temperature.png",
        "climate.precipitation.png",
        "climate.koppen.png",
        "climate.biome.png",
    ] {
        for run in ["unsplit", "sea"] {
            assert!(climate(run, png).exists(), "{run}: no {png}");
        }
    }

    // koppen.csv: thirty classes whose shares of the land sum to 1.
    let koppen = text(&climate("unsplit", "koppen.csv"));
    let rows: Vec<&str> = koppen.lines().collect();
    assert_eq!(rows[0], "class,code,name,group,land_share,area_km2");
    assert_eq!(rows.len(), 31);
    let share = |row: &str| -> f64 { row.split(',').nth(4).unwrap().parse().unwrap() };
    let total: f64 = rows[1..].iter().map(|r| share(r)).sum();
    assert!((total - 1.0).abs() < 1e-5, "the shares sum to {total}");

    // land_climate.csv: one row per land terrain cell (of 642), distinct,
    // their area the summary's share of the land.
    let summary = text(&climate("unsplit", "summary.txt"));
    let land_climate = text(&climate("unsplit", "land_climate.csv"));
    let mut lines = land_climate.lines();
    assert_eq!(
        lines.next().unwrap(),
        "cell,latitude_deg,longitude_deg,area_km2,height_m,temperature_k,\
         precipitation_mm_day,warmest_month_k,coldest_month_k,koppen,moisture,biome"
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    assert!(
        !rows.is_empty() && rows.len() < 642,
        "{} land rows",
        rows.len()
    );
    let cells: std::collections::BTreeSet<usize> =
        rows.iter().map(|r| r[0].parse().unwrap()).collect();
    assert_eq!(cells.len(), rows.len());
    assert!(cells.iter().all(|&c| c < 642));
    let area: f64 = rows.iter().map(|r| r[3].parse::<f64>().unwrap()).sum();
    let sphere = 4.0 * std::f64::consts::PI * 6371.0_f64.powi(2);
    let percent = 100.0 * area / sphere;
    assert!(
        (percent - land_percent(&summary)).abs() <= 0.006,
        "land rows cover {percent}% of the area: {summary}"
    );
    assert!(
        summary.contains("Köppen groups, share of the land: A "),
        "{summary}"
    );
    // The rivers: the land's runoff on the two grids agrees to the printed
    // digits, and all of it reaches the sea; the five largest mouths and the
    // routing height (the continent's lows are its elevation).
    let rivers = summary
        .lines()
        .find(|l| l.starts_with("Land runoff, annual mean of the monthly normals: "))
        .unwrap_or_else(|| panic!("no runoff line: {summary}"));
    let printed = |after: &str| -> &str {
        rivers
            .split(after)
            .nth(1)
            .and_then(|r| r.split(' ').next())
            .unwrap_or_else(|| panic!("no `{after}` in {rivers}"))
    };
    let (on_climate, terrain, to_sea) = (
        printed("climate grid "),
        printed("terrain grid "),
        printed("reaching the sea "),
    );
    let value = |s: &str| s.parse::<f64>().unwrap();
    assert!(value(on_climate) > 0.0, "{rivers}");
    for other in [terrain, to_sea] {
        assert!(
            (value(other) - value(on_climate)).abs() <= half_unit(other) + half_unit(on_climate),
            "{rivers}"
        );
    }
    assert_eq!(printed("stranded "), "0", "{rivers}");
    // Open water's evaporation at the land follows the runoff's line.
    let after = summary
        .lines()
        .skip_while(|l| *l != rivers)
        .nth(1)
        .unwrap_or_default();
    assert!(
        after.starts_with(
            "Open-water evaporation at land cells, annual mean of the monthly normals: "
        ),
        "{summary}"
    );
    assert_eq!(printed("(ratio "), "1),", "{rivers}");
    let mouths = summary
        .split("Largest river mouths by annual discharge (latitude, longitude: m³/s, basin km²):\n")
        .nth(1)
        .unwrap_or_else(|| panic!("no mouths: {summary}"));
    let rows: Vec<&str> = mouths.lines().take_while(|l| l.starts_with("  ")).collect();
    assert_eq!(rows.len(), 5, "{summary}");
    let flows: Vec<f64> = rows
        .iter()
        .map(|r| value(r.split(": ").nth(1).unwrap().split(' ').next().unwrap()))
        .collect();
    assert!(flows.windows(2).all(|w| w[0] >= w[1]), "{flows:?}");
    assert!(flows.iter().sum::<f64>() <= value(to_sea) * (1.0 + 1e-6));
    assert!(
        summary.contains(
            "River routing height: each cell's lowest point; 0 land cells lie more than 1 m \
             below their mean, by up to 0 m; 0 land cells have a low below sea level"
        ),
        "{summary}"
    );
    check_rivers(&summary, &climate("unsplit", "rivers.csv"));

    // A split run writes the same tables, and the same normals.
    for name in [
        "koppen.csv",
        "biomes.csv",
        "land_climate.csv",
        "rivers.csv",
        "land_rivers.csv",
        "monthly_normals.csv",
    ] {
        assert_same(&climate("unsplit", name), &climate("second", name));
    }

    // Without land: no land rows, and the summary says so.
    let sea = text(&climate("sea", "land_climate.csv"));
    assert_eq!(sea.lines().count(), 1, "{sea}");
    let summary = text(&climate("sea", "summary.txt"));
    assert!(
        summary.contains("Land 2 m air temperature: no land")
            && summary.contains("Köppen classes and biomes: no land"),
        "{summary}"
    );
    assert!(
        summary.contains(
            "Land runoff, annual mean of the monthly normals: climate grid 0 m³/s (no land over \
             the model's land), terrain grid 0 m³/s (ratio none), stranded 0 m³/s; reaching the \
             sea 0 m³/s\nOpen-water evaporation at land cells: no land\n"
        ),
        "{summary}"
    );

    // The pinned terrain-grid climate of the two-and-a-half-year run with
    // land (`--terrain-frequency 8 --year-days 20 --climate-frequency 4
    // --ocean-jumps 0 --continent --years 2.5`, the default window of two
    // years), taken when the run first wrote the table with its biome
    // columns (M3 steps 1.3, 3.2 and 4.2), re-taken when `TwoLevelMap`
    // began to break parent ties by position (2026-12-03), and re-taken when
    // the terrain-grid climate came to read the 2 m air temperature by
    // default (2026-12-04; the surface air's reading is pinned in
    // `temperature_2m.rs`), and re-taken when the precipitation's normal came
    // to be made from its total (M3 step 10.2, 2026-12-04; before it,
    // `0xe567_23cc_271e_6362`). Re-pinned only when the model's physics, the
    // 2 m temperature's diagnosis, the downscaling, the biome rule, the
    // terrain cells' parents or how the normals are made change.
    const PINNED: u64 = 0x33c0_0bad_600a_6f91;
    let hash = fnv1a(&read(&climate("unsplit", "land_climate.csv")));
    assert_eq!(hash, PINNED, "land_climate.csv hashes to {hash:#018x}");
}

/// The array `name` of the restart file at `path`.
fn file_array(path: &Path, name: &str) -> Vec<f64> {
    Restart::load(path)
        .unwrap()
        .arrays()
        .find(|(n, _)| *n == name)
        .unwrap_or_else(|| panic!("{}: no {name}", path.display()))
        .1
        .to_vec()
}

#[test]
fn split_runs_with_land_give_the_unsplit_runoff_normals() {
    // Three years with land and a window of one year, so that the normals
    // hold year 3; the same run split between two samples (step 533, in
    // month 14), its first leg's last sample taken only because it ends
    // there; and continued from the end of year 2 (step 960, a month's end)
    // from that file stripped of its normals, so that the window starts
    // empty and the runoff at the start is the loaded physics'.
    let dir = TempDir::new("runoff");
    let file = |name: &str| dir.join(&format!("{name}.fmsrst"));
    let land = ["--continent", "--normal-years", "1"];
    let leg = |name: &str, years: &str| {
        (
            dir.join(name),
            with_file(
                &[&land[..], &["--years", years, "--save-restart"]].concat(),
                &file(name),
            ),
        )
    };
    run_all(&[leg("unsplit", "3"), leg("first", "1.11"), leg("year", "2")]);
    let full = Restart::load(&file("year")).unwrap();
    let mut older = Restart::new(full.grid(), full.step());
    for (name, values) in full.arrays() {
        if !name.starts_with("climatology.") {
            older.put(name, values);
        }
    }
    older.save(&file("older")).unwrap();
    let second = |from: &str, years: &str| {
        let mut args = with_file(&[&land[..], &["--restart"]].concat(), &file(from));
        args.extend(["--years".to_owned(), years.to_owned()]);
        (dir.join(&format!("{from}-2")), args)
    };
    let reports = run_all(&[second("first", "1.89"), second("older", "1")]);
    assert!(
        reports[0].contains("restart: an exact continuation")
            && reports[0].contains("monthly normals: restored exactly"),
        "{}",
        reports[0]
    );
    assert!(
        reports[1].contains("restart: an exact continuation")
            && reports[1].contains("monthly normals: none in the file, the window starts empty\n"),
        "{}",
        reports[1]
    );
    let csv_of = |run: &str| normals_csv(&dir.join(run));
    assert_same(&csv_of("unsplit"), &csv_of("first-2"));
    assert_same(&csv_of("unsplit"), &csv_of("older-2"));

    // Year 3's runoff from the normals: each month's normal (mm/day of the
    // whole cell) over each cell's area and the seconds the month covered,
    // in kg; and from the budget, the change in its runoff
    // (`physics.budget`'s eighth value) over the same span, from the end of
    // year 2 to the end of year 3. A month covers the steps from the sample
    // that closed the month before to the sample that closed it: the first
    // sample at or after its end, samples every 6 steps from step 0.
    let csv = text(&csv_of("unsplit"));
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let column = header.iter().position(|&h| h == "land.runoff").unwrap();
    let grid = fms_sim::Grid::new(4);
    let areas = &grid.geometry.cell_areas;
    let end = Restart::load(&file("unsplit")).unwrap().step();
    let start = full.step();
    let per_year = end - start;
    let every = 6;
    let closed_at = |month: u64| {
        let month_end = fms_sim::month_end_step(month, per_year);
        month_end.div_ceil(every) * every
    };
    let first_month = start / per_year * 12;
    assert_eq!(closed_at(first_month), start);
    assert_eq!(closed_at(first_month + 12), end);
    let dt = file_array(&file("unsplit"), "dynamics.dt")[0];
    let radius = fms_planet::PlanetParams::earth().radius;
    let mut normals = 0.0;
    let mut equal_weight = 0.0;
    for line in lines {
        let row: Vec<&str> = line.split(',').collect();
        assert_eq!(row[2], "1", "{line}");
        let month: u64 = row[0].parse().unwrap();
        let cell: usize = row[1].parse().unwrap();
        let rate: f64 = row[column].parse().unwrap();
        let m = first_month + month;
        let seconds = (closed_at(m) - closed_at(m - 1)) as f64 * dt;
        let kg_per_second = rate * areas[cell] * radius * radius / 86_400.0;
        normals += kg_per_second * seconds;
        equal_weight += kg_per_second * (end - start) as f64 * dt / 12.0;
    }
    let budget = file_array(&file("unsplit"), "physics.budget")[7]
        - file_array(&file("year"), "physics.budget")[7];
    eprintln!(
        "runoff over year 3: normals {normals:.9e} kg, budget {budget:.9e} kg, ratio - 1 {:.2e}",
        normals / budget - 1.0
    );
    // Reported, not asserted: the twelve normals weighing the same, as a
    // twelfth of the year each, though months close on samples and cover 36
    // to 42 steps of the 480-step year.
    eprintln!(
        "runoff over year 3 with the twelve months weighing the same: ratio to the budget {:.6}",
        equal_weight / budget
    );
    assert!(budget > 0.0, "no runoff");
    assert!(
        (normals / budget - 1.0).abs() <= 1e-5,
        "the normals' runoff {normals:e} kg, the budget's {budget:e} kg"
    );

    // Open water's evaporation at the land over year 3 in the same way: each
    // month's normal (mm/day per unit area of open water) over each cell's
    // area and the month's seconds, against the change in its total since
    // the start (`physics.open_water_cells`, kg/m² per unit area of open
    // water) over each cell's area.
    let column = header
        .iter()
        .position(|&h| h == "land.open_water_evaporation")
        .unwrap();
    let mut normals = 0.0;
    let mut annual = vec![0.0; areas.len()];
    let mut land_evaporation = vec![0.0; areas.len()];
    let evaporation = header.iter().position(|&h| h == "atm.evaporation").unwrap();
    for line in csv.lines().skip(1) {
        let row: Vec<&str> = line.split(',').collect();
        let month: u64 = row[0].parse().unwrap();
        let cell: usize = row[1].parse().unwrap();
        let rate: f64 = row[column].parse().unwrap();
        let m = first_month + month;
        let seconds = (closed_at(m) - closed_at(m - 1)) as f64 * dt;
        normals += rate / 86_400.0 * areas[cell] * radius * radius * seconds;
        annual[cell] += rate / 12.0;
        land_evaporation[cell] += row[evaporation].parse::<f64>().unwrap() / 12.0;
    }
    let (end_total, start_total) = (
        file_array(&file("unsplit"), "physics.open_water_cells"),
        file_array(&file("year"), "physics.open_water_cells"),
    );
    let total: f64 = (0..areas.len())
        .map(|c| (end_total[c] - start_total[c]) * areas[c] * radius * radius)
        .sum();
    eprintln!(
        "open water over year 3: normals {normals:.9e} kg, totals {total:.9e} kg, ratio - 1 {:.2e}",
        normals / total - 1.0
    );
    assert!(total > 0.0, "no open-water evaporation");
    assert!(
        (normals / total - 1.0).abs() <= 1e-5,
        "the normals' open water {normals:e} kg, the totals' {total:e} kg"
    );
    // Reported, not asserted: the annual means at the land's cells.
    let land = file_array(&file("unsplit"), "physics.land_fraction");
    let spread = |values: &[f64], cells: &[usize]| {
        let (mut least, mut most, mut sum, mut weight) =
            (f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0);
        for &c in cells {
            least = least.min(values[c]);
            most = most.max(values[c]);
            sum += values[c] * areas[c] * land[c];
            weight += areas[c] * land[c];
        }
        format!(
            "least {least:.3}, land-area mean {:.3}, most {most:.3}",
            sum / weight
        )
    };
    for (what, cells) in [
        (
            "cells with land",
            (0..land.len())
                .filter(|&c| land[c] > 0.0)
                .collect::<Vec<_>>(),
        ),
        (
            "cells all land",
            (0..land.len()).filter(|&c| land[c] == 1.0).collect(),
        ),
    ] {
        let below = cells
            .iter()
            .filter(|&&c| annual[c] < land_evaporation[c])
            .count();
        eprintln!(
            "{what} ({}): open water {} mm/day; atm.evaporation {} mm/day; open water below \
             atm.evaporation at {below}",
            cells.len(),
            spread(&annual, &cells),
            spread(&land_evaporation, &cells),
        );
    }

    // The pinned normals of the unsplit three-year run with land
    // (`--terrain-frequency 8 --year-days 20 --climate-frequency 4
    // --ocean-jumps 0 --continent --normal-years 1 --years 3`), the first
    // seven fields, taken when the runoff's normal was built (M3 step 5.3);
    // and all nine, with open water's (M3 step 6.1) and the 2 m
    // temperature's, taken when the run came to keep the 2 m temperature's
    // normal by default (2026-12-04). Both re-taken when the precipitation's,
    // snowfall's and evaporation's normals came to be made from totals (M3
    // step 10.2, 2026-12-04; before it, `0x7346_2ba5_6508_ebd6` and
    // `0x284a_8a7b_e3a7_2b35`), the other columns unchanged. Re-pinned only
    // when the model's physics, the 2 m temperature's diagnosis or how the
    // normals are made changes.
    const PINNED: u64 = 0x5e20_73de_1f32_9615;
    let hash = fnv1a(leading(&csv, 7).as_bytes());
    assert_eq!(
        hash, PINNED,
        "monthly_normals.csv's first seven fields hash to {hash:#018x}"
    );
    const PINNED_NINE: u64 = 0x58b9_8681_eac6_187e;
    let hash = fnv1a(csv.as_bytes());
    assert_eq!(
        hash, PINNED_NINE,
        "monthly_normals.csv hashes to {hash:#018x}"
    );
}

/// The most a value printed to seven significant digits
/// (`climate_outputs::significant`) can be from the value it was printed
/// from: half a unit in its seventh digit, of the printed number's own
/// order (an order too large where the rounding carried into the next);
/// nothing for `0`, printed only for zero itself.
fn half_seventh_digit(printed: &str) -> f64 {
    let p: f64 = printed.parse().unwrap();
    if p == 0.0 {
        return 0.0;
    }
    0.5 * 10f64.powi(fms_math::log10(p.abs()).floor() as i32 - 6)
}

#[test]
fn the_normals_of_rain_snowfall_and_evaporation_count_every_kilogram() {
    // Three years with land and a window of one year, so that the normals
    // hold year 3 alone, and the same run's first two years, which save the
    // physics at their end (step 960; a run is longer than a year). Samples come every 6 steps, so each
    // sample's rate is a total's change over 6 steps; a month's mean of its
    // samples is its total's change over the steps from the sample that
    // closed the month before to the sample that closed it, `N_m` steps,
    // over `N_m × dt`. So, per cell, for the precipitation, the snowfall and
    // the evaporation:
    //
    //   Σ_m normal_m × N_m × dt / 86,400 = total(1440) − total(960)
    //
    // (`physics.*_cells` of the two restart files), in kg/m², the normals in
    // mm/day. The table prints seven significant digits: the two sides may
    // differ by the sum of each term's weight times half a unit in its
    // seventh digit, and by float rounding, which is below 1e-12 of the
    // larger of the totals and the sum of the terms' sizes (about 20
    // roundings of 1.1e-16 each per sample).
    //
    // Over a cold run's whole length the same sum is the total at the end
    // less the total after step 1, which the stepper takes when it is built
    // and no output gives: the normals' clock starts at step 0, the totals
    // they start from are taken at step 1, and the first sample's rate
    // spreads steps 2 to 6 over six steps.
    let dir = TempDir::new("kilograms");
    let file = |name: &str| dir.join(&format!("{name}.fmsrst"));
    let leg = |name: &str, years: &str| {
        (
            dir.join(name),
            with_file(
                &[
                    "--continent",
                    "--normal-years",
                    "1",
                    "--years",
                    years,
                    "--save-restart",
                ],
                &file(name),
            ),
        )
    };
    run_all(&[leg("whole", "3"), leg("first", "2")]);
    let csv = text(&normals_csv(&dir.join("whole")));
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    let (start, end) = (
        Restart::load(&file("first")).unwrap().step(),
        Restart::load(&file("whole")).unwrap().step(),
    );
    let per_year = end - start;
    assert_eq!((start, end), (960, 1440));
    let every = 6;
    let closed_at = |month: u64| fms_sim::month_end_step(month, per_year).div_ceil(every) * every;
    assert_eq!((closed_at(24), closed_at(36)), (start, end));
    let dt = file_array(&file("whole"), "dynamics.dt")[0];
    for (normal, stored) in [
        ("atm.precipitation", "physics.precipitation_cells"),
        ("atm.snowfall", "physics.snowfall_cells"),
        ("atm.evaporation", "physics.evaporation_cells"),
    ] {
        let column = header.iter().position(|&h| h == normal).unwrap();
        let (at_end, at_start) = (
            file_array(&file("whole"), stored),
            file_array(&file("first"), stored),
        );
        let mut sums = vec![0.0; at_end.len()];
        let mut printing = vec![0.0; at_end.len()];
        let mut sizes = vec![0.0; at_end.len()];
        for row in &rows {
            assert_eq!(row[2], "1", "{row:?}");
            let month: u64 = row[0].parse().unwrap();
            let cell: usize = row[1].parse().unwrap();
            let m = 24 + month;
            let weight = (closed_at(m) - closed_at(m - 1)) as f64 * dt / 86_400.0;
            let rate: f64 = row[column].parse().unwrap();
            sums[cell] += weight * rate;
            printing[cell] += weight * half_seventh_digit(row[column]);
            sizes[cell] += weight * rate.abs();
        }
        let mut worst: f64 = 0.0;
        for c in 0..at_end.len() {
            let total = at_end[c] - at_start[c];
            let scale = at_end[c].abs().max(at_start[c].abs()).max(sizes[c]);
            let bound = printing[c] + 1e-12 * scale;
            let gap = (sums[c] - total).abs();
            assert!(
                gap <= bound,
                "{normal} at cell {c}: the normals give {} kg/m² over year 3, {stored} {total} \
                 kg/m², more apart than {bound:e}",
                sums[c]
            );
            if bound > 0.0 {
                worst = worst.max(gap / bound);
            }
        }
        let most = (0..at_end.len()).fold(0.0f64, |m, c| m.max((at_end[c] - at_start[c]).abs()));
        eprintln!(
            "{normal} over year 3: per cell the normals and {stored} agree within {worst:.2} of \
             the printing's bound; the largest change {most:.3} kg/m²"
        );
        assert!(most > 0.0, "no {normal}");
    }
}

#[test]
fn on_the_continent_with_no_hollow_the_lakes_change_no_river() {
    // The continent's terrain has no pit: with the lakes or without
    // (`--no-lakes`), the run writes the same rivers, and the lakes' line
    // finds none.
    let dir = TempDir::new("lakes");
    let lakes: Vec<String> = [
        "--continent",
        "--normal-years",
        "1",
        "--river-flow",
        "1000",
        "--years",
        "1.1",
    ]
    .iter()
    .map(|a| a.to_string())
    .collect();
    let mut none = lakes.clone();
    none.push("--no-lakes".into());
    run_all(&[(dir.join("lakes"), lakes), (dir.join("none"), none)]);
    let climate = |run: &str, name: &str| dir.join(run).join("climate").join(name);
    for name in ["rivers.csv", "land_rivers.csv", "hydro.rivers.png"] {
        assert_same(&climate("lakes", name), &climate("none", name));
    }
    assert!(text(&climate("lakes", "rivers.csv")).lines().count() > 1);
    let with = text(&climate("lakes", "summary.txt"));
    let without = text(&climate("none", "summary.txt"));
    assert!(
        with.contains(
            "\nLakes, from the year's balance of the monthly normals: 0 open, 0 km² losing 0 m³/s; \
             0 closed, 0 km² losing 0 m³/s; 0 dry pans; closed basins 0 km², 0.00% of the land's \
             area\nRivers, "
        ),
        "{with}"
    );
    assert!(
        without.contains(
            "\nLakes: not worked out (--no-lakes); every hollow is full and overflowing\nRivers, "
        ),
        "{without}"
    );
    // The rivers' lines are the same: the runoff, what reaches the sea, the
    // river cells and mouths, the largest mouths and the routing height.
    let rivers = |s: &str| -> String {
        let runoff = s
            .lines()
            .find(|l| l.starts_with("Land runoff, "))
            .unwrap()
            .to_string();
        let from = s.find("\nRivers, ").unwrap();
        let to = s[from..].find("\nRiver routing height: ").unwrap() + from;
        let end = s[to + 1..].find('\n').unwrap() + to + 1;
        format!("{runoff}\n{}", &s[from..end])
    };
    assert_eq!(rivers(&with), rivers(&without));
}

/// `run` on the continent with the lakes and with `--no-lakes`, from a year
/// of normals, in `dir`'s `lakes` and `none`.
fn lakes_and_none(dir: &TempDir) {
    let lakes: Vec<String> = [
        "--continent",
        "--normal-years",
        "1",
        "--river-flow",
        "1000",
        "--years",
        "1.1",
    ]
    .iter()
    .map(|a| a.to_string())
    .collect();
    let mut none = lakes.clone();
    none.push("--no-lakes".into());
    run_all(&[(dir.join("lakes"), lakes), (dir.join("none"), none)]);
}

#[test]
fn with_the_lakes_the_run_writes_their_table() {
    // On the continent, which has no hollow: with the lakes the run writes a
    // table of no lake; with `--no-lakes`, none.
    let dir = TempDir::new("table");
    lakes_and_none(&dir);
    let climate = |run: &str, name: &str| dir.join(run).join("climate").join(name);
    assert_eq!(
        text(&climate("lakes", "lakes.csv")),
        "lake,kind,cell,latitude_deg,longitude_deg,cells,area_km2,level_m,depth_m,volume_km3,\
         inflow_m3s,loss_m3s,outflow_m3s,months_spilling,exit,into,end,end_cell,basin_area_km2,\
         in01,in02,in03,in04,in05,in06,in07,in08,in09,in10,in11,in12,out01,out02,out03,out04,\
         out05,out06,out07,out08,out09,out10,out11,out12\n"
    );
    assert!(!climate("none", "lakes.csv").exists());
}

#[test]
fn the_run_writes_its_basins_map_with_the_lakes_or_without() {
    // On the continent, which has no hollow: the same basins map with the
    // lakes and with `--no-lakes`, at the run's width.
    let dir = TempDir::new("basins");
    lakes_and_none(&dir);
    let climate = |run: &str, name: &str| dir.join(run).join("climate").join(name);
    for run in ["lakes", "none"] {
        let file = std::fs::File::open(climate(run, "hydro.basins.png")).unwrap();
        let reader = png::Decoder::new(std::io::BufReader::new(file))
            .read_info()
            .unwrap();
        assert_eq!((reader.info().width, reader.info().height), (32, 16 + 44));
    }
    assert_same(
        &climate("lakes", "hydro.basins.png"),
        &climate("none", "hydro.basins.png"),
    );
}
