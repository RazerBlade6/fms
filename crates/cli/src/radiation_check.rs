//! `fms-climate radiation-check`: the model's clear-sky radiation fed
//! observed columns (`scripts/build_columns.py`), against the observed
//! clear-sky fluxes: CERES's outgoing longwave and NCEP's downward longwave
//! at the surface.
//!
//! The columns are on a set of σ layers, any the model supports: those of
//! `--levels`, the climate's by default. A columns file states the interior
//! interfaces it was built on in its first line, `# sigma_interfaces 0.25
//! 0.5 0.85` (σ, top down, space-separated; nothing after the name for a
//! single layer), and is refused if they are not the check's.
//!
//! Each row becomes a [`Column`] as the model's radiation builds one from its
//! state: the σ layers' temperatures (as potential temperatures over
//! the layers' mean Exner functions at the row's surface pressure) and mean
//! specific humidities, a black surface at the skin temperature, the run's
//! CO₂, Earth's gravity and air, and no clouds. Everything else is the
//! radiation's own, as in a run: the interfaces' temperatures from the
//! layers' lapse-rate profiles (the top's the top layer's mean, the surface
//! air's the bottom layer's profile at σ = 1), the water spread within each
//! layer by its profile, the CO₂ band's width from the surface pressure.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use clap::{Args, ValueEnum};
use fms_atmos::column_physics::CLIMATE_LEVELS;
use fms_atmos::radiation::{
    Column, Fluxes, Humidity, INTERVAL_GROUPS, LongwaveSplit, RadiationParams, clear_sky_split,
    layer_saturation,
};
use fms_atmos::{Gas, Levels, PhysicsParams, settable};
use rayon::prelude::*;

/// Width of the latitude bands (degrees).
const BAND: f64 = 10.0;
/// What a columns file's first line starts with: its interior interfaces follow.
const INTERFACES: &str = "# sigma_interfaces";
/// Interfaces closer than this are the same layer set (as scripts/scorecard.py).
const SIGMA_TOLERANCE: f64 = 1e-6;

#[derive(Args)]
pub struct RadiationCheckArgs {
    /// Observed columns: `data/reference/columns.csv` from
    /// `scripts/build_columns.py` (or a run's, from
    /// `scripts/build_model_columns.py`), built on the layers of `--levels`.
    #[arg(long)]
    columns: PathBuf,
    /// Interior layer interfaces in σ = p/p_s, top down, comma-separated, as
    /// `run --levels`. Default: the climate's six layers,
    /// `0.125,0.25,0.4,0.6,0.85`. The columns file must
    /// state the same ones.
    #[arg(long, value_delimiter = ',', num_args = 1..)]
    levels: Option<Vec<f64>>,
    /// Set a physics parameter by name (repeatable; as `run --set`).
    #[arg(long = "set", value_name = "NAME=VALUE")]
    set: Vec<String>,
    /// A parameter file (as `run --params`), applied before any `--set`.
    #[arg(long = "params", value_name = "FILE")]
    params_file: Option<PathBuf>,
    /// CO₂ (ppm). Default: Earth's 420, as a run.
    #[arg(long)]
    co2: Option<f64>,
    /// Layer 1's temperature: `mass`, its plain mass-weighted mean, or
    /// `theta`, its mean potential temperature times its mean Exner function
    /// (21 K warmer: it takes in the stratosphere's high potential
    /// temperature). The other layers always take the latter, the model's
    /// definition.
    #[arg(long, value_enum, default_value_t = TopTemperature::Mass)]
    top_temperature: TopTemperature,
    /// Layer 1's specific humidity: `extended` (the 300 hPa relative
    /// humidity carried up to 100 hPa), `ncep` (none above 300 hPa: zero), or
    /// a value (kg/kg) for every column.
    #[arg(long, default_value = "extended", value_parser = parse_top_humidity)]
    top_humidity: TopHumidity,
    /// Write the results as CSV here.
    #[arg(long)]
    out: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum TopTemperature {
    Theta,
    Mass,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum TopHumidity {
    Ncep,
    Extended,
    Value(f64),
}

fn parse_top_humidity(s: &str) -> Result<TopHumidity, String> {
    match s {
        "ncep" => Ok(TopHumidity::Ncep),
        "extended" => Ok(TopHumidity::Extended),
        _ => match s.parse::<f64>() {
            Ok(q) if (0.0..0.1).contains(&q) => Ok(TopHumidity::Value(q)),
            _ => Err(format!(
                "expected ncep, extended or a specific humidity in kg/kg, found {s}"
            )),
        },
    }
}

/// One observed column and the fluxes to compare with; the layered values
/// top first.
#[derive(Clone, Debug, PartialEq)]
struct Observed {
    month: u32,
    latitude: f64,
    weight: f64,
    ps: f64,
    t_skin: f64,
    t_2m: f64,
    t_theta: Vec<f64>,
    t_mass: Vec<f64>,
    q: Vec<f64>,
    q_l1_extended: f64,
    clear_olr: f64,
    clear_dlw: f64,
}

/// σ interfaces as a list for messages: `[0.25, 0.5, 0.85]`.
fn show(interior: &[f64]) -> String {
    format!("{interior:?}")
}

/// The interior interfaces stated by a columns file's first line, `line`.
fn parse_interfaces(line: &str, source: &str) -> Result<Vec<f64>, String> {
    let rest = line
        .trim()
        .strip_prefix(INTERFACES)
        .filter(|r| r.is_empty() || r.starts_with(char::is_whitespace))
        .ok_or(format!(
            "{source}: the first line must state the layers' interior interfaces, \
             \"{INTERFACES} 0.25 0.5 0.85\" (scripts/build_columns.py); found \"{line}\""
        ))?;
    let interior = rest
        .split_whitespace()
        .map(|x| x.parse::<f64>().ok().filter(|s| s.is_finite()))
        .collect::<Option<Vec<f64>>>()
        .ok_or(format!("{source}: interfaces not numbers: {}", rest.trim()))?;
    Ok(interior)
}

/// The rows of the columns CSV text `text` (from `source`), by header name,
/// after its first line has been checked to state the interior interfaces
/// `interior` (to within [`SIGMA_TOLERANCE`]).
fn parse_columns(text: &str, source: &str, interior: &[f64]) -> Result<Vec<Observed>, String> {
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty());
    let (_, first) = lines.next().ok_or(format!("{source}: empty"))?;
    let stated = parse_interfaces(first, source)?;
    if stated.len() != interior.len()
        || stated
            .iter()
            .zip(interior)
            .any(|(a, b)| (a - b).abs() > SIGMA_TOLERANCE)
    {
        return Err(format!(
            "{source} was built on the interfaces σ = {}, not those of the check, σ = {} \
             (--levels)",
            show(&stated),
            show(interior)
        ));
    }
    let layers = interior.len() + 1;
    let (_, header) = lines.next().ok_or(format!("{source}: no header"))?;
    let names: Vec<&str> = header.split(',').map(str::trim).collect();
    let find = |name: &str| {
        names
            .iter()
            .position(|&n| n == name)
            .ok_or(format!("{source}: no column {name}"))
    };
    let layered = |stem: &str| -> Result<Vec<usize>, String> {
        let beyond = format!("{stem}{}", layers + 1);
        if names.contains(&beyond.as_str()) {
            return Err(format!(
                "{source}: a column {beyond}, beyond the {layers} layers of its first line"
            ));
        }
        (1..=layers).map(|k| find(&format!("{stem}{k}"))).collect()
    };
    let (month, latitude, weight) = (find("month")?, find("latitude_deg")?, find("area_weight")?);
    let (ps, t_skin, t_2m) = (find("ps_pa")?, find("t_skin")?, find("t_2m")?);
    let (t_theta, t_mass, q) = (layered("t_theta_l")?, layered("t_mass_l")?, layered("q_l")?);
    let q_l1_extended = find("q_l1_extended")?;
    let (clear_olr, clear_dlw) = (find("ceres_clear_olr")?, find("ncep_clear_dlw")?);
    lines
        .map(|(n, line)| {
            let fields: Vec<&str> = line.split(',').map(str::trim).collect();
            if fields.len() != names.len() {
                return Err(format!(
                    "{source}:{}: {} fields, the header has {}",
                    n + 1,
                    fields.len(),
                    names.len()
                ));
            }
            let get = |i: usize| -> Result<f64, String> {
                fields[i]
                    .parse::<f64>()
                    .ok()
                    .filter(|x| x.is_finite())
                    .ok_or(format!(
                        "{source}:{}: {}: not a number: {}",
                        n + 1,
                        names[i],
                        fields[i]
                    ))
            };
            let each = |idx: &[usize]| -> Result<Vec<f64>, String> {
                idx.iter().map(|&i| get(i)).collect()
            };
            let m = get(month)?;
            if !(1.0..=12.0).contains(&m) || m.fract() != 0.0 {
                return Err(format!("{source}:{}: month {m}", n + 1));
            }
            let row = Observed {
                month: m as u32,
                latitude: get(latitude)?,
                weight: get(weight)?,
                ps: get(ps)?,
                t_skin: get(t_skin)?,
                t_2m: get(t_2m)?,
                t_theta: each(&t_theta)?,
                t_mass: each(&t_mass)?,
                q: each(&q)?,
                q_l1_extended: get(q_l1_extended)?,
                clear_olr: get(clear_olr)?,
                clear_dlw: get(clear_dlw)?,
            };
            if !(row.weight >= 0.0 && row.ps > 0.0) {
                return Err(format!(
                    "{source}:{}: weight or pressure out of range",
                    n + 1
                ));
            }
            Ok(row)
        })
        .collect()
}

/// What the radiation is given besides the columns.
struct Setup {
    params: RadiationParams,
    co2: f64,
    gas: Gas,
    gravity: f64,
    levels: Levels,
    top_temperature: TopTemperature,
    top_humidity: TopHumidity,
}

/// One column's results: the clear sky's fluxes and split, and the outgoing
/// longwave with doubled CO₂, and 1 K warmer at unchanged relative
/// humidity: everything, the surface (skin) alone, the air alone.
#[derive(Clone, Debug)]
struct Result1 {
    fluxes: Fluxes,
    split: LongwaveSplit,
    doubled: f64,
    warmer: f64,
    warmer_skin: f64,
    warmer_air: f64,
}

impl Setup {
    /// Layer temperatures and humidities of `row`, top first.
    fn layers(&self, row: &Observed) -> (Vec<f64>, Vec<f64>) {
        let mut t = row.t_theta.clone();
        let mut q = row.q.clone();
        if self.top_temperature == TopTemperature::Mass {
            t[0] = row.t_mass[0];
        }
        q[0] = match self.top_humidity {
            TopHumidity::Ncep => row.q[0],
            TopHumidity::Extended => row.q_l1_extended,
            TopHumidity::Value(v) => v,
        };
        (t, q)
    }

    /// Clear-sky fluxes of a column with layer temperatures `t`, humidities
    /// `q`, skin `skin` and CO₂ `co2`, as the model's radiation builds it.
    fn fluxes(
        &self,
        ps: f64,
        t: &[f64],
        q: &[f64],
        skin: f64,
        co2: f64,
    ) -> (Fluxes, LongwaveSplit) {
        let exner = self.levels.layer_exner(self.gas, ps);
        let theta: Vec<f64> = t.iter().zip(&exner).map(|(t, e)| t / e).collect();
        let column = Column {
            ps,
            surface_temperature: skin,
            theta: &theta,
            levels: &self.levels,
            gravity: self.gravity,
            insolation: 0.0,
            co2,
            humidity: Humidity::Layers(q),
            clouds: &[],
            sun_cosine: self.params.mu,
            direct_albedo: self.params.albedo,
        };
        clear_sky_split(&self.params, self.gas, &column)
    }

    fn run(&self, row: &Observed) -> Result1 {
        let (t, q) = self.layers(row);
        let (fluxes, split) = self.fluxes(row.ps, &t, &q, row.t_skin, self.co2);
        let doubled = self
            .fluxes(row.ps, &t, &q, row.t_skin, 2.0 * self.co2)
            .0
            .outgoing;
        // 1 K warmer at unchanged relative humidity: each layer's water
        // scaled by its saturation along the profile the radiation spreads
        // it with, so the profile's relative humidity is unchanged.
        let warm: Vec<f64> = t.iter().map(|t| t + 1.0).collect();
        let sat = |t: &[f64]| {
            layer_saturation(
                &self.params,
                self.gas,
                &self.levels,
                row.ps,
                self.gravity,
                t,
            )
        };
        let (cold, hot) = (sat(&t), sat(&warm));
        let moist: Vec<f64> = (0..q.len())
            .map(|k| {
                if cold[k].shaped > 0.0 {
                    q[k] * hot[k].shaped / cold[k].shaped
                } else {
                    q[k]
                }
            })
            .collect();
        let olr =
            |t: &[f64], q: &[f64], skin: f64| self.fluxes(row.ps, t, q, skin, self.co2).0.outgoing;
        Result1 {
            doubled,
            warmer: olr(&warm, &moist, row.t_skin + 1.0),
            warmer_skin: olr(&t, &q, row.t_skin + 1.0),
            warmer_air: olr(&warm, &moist, row.t_skin),
            fluxes,
            split,
        }
    }
}

/// One line of the results: a measure, the band it is for (`None`:
/// global), the model's value and the observed one (NaN if none).
struct Line {
    measure: String,
    band: Option<f64>,
    model: f64,
    observed: f64,
}

/// The results over all rows: global annual means, by band, the RMS over
/// bands and months, the splits and the changes.
fn summarize(rows: &[Observed], results: &[Result1], layers: usize) -> Vec<Line> {
    let total: f64 = rows.iter().map(|r| r.weight).sum();
    let mean = |f: &dyn Fn(&Observed, &Result1) -> f64| -> f64 {
        rows.iter()
            .zip(results)
            .map(|(o, r)| o.weight * f(o, r))
            .sum::<f64>()
            / total
    };
    let mut lines = Vec::new();
    let mut push = |measure: &str, band: Option<f64>, model: f64, observed: f64| {
        lines.push(Line {
            measure: measure.into(),
            band,
            model,
            observed,
        });
    };
    type Pair = (&'static str, fn(&Observed, &Result1) -> (f64, f64));
    let compared: [Pair; 2] = [
        ("clear_olr", |o, r| (r.fluxes.outgoing, o.clear_olr)),
        ("clear_surface_down", |o, r| {
            (r.fluxes.surface_down, o.clear_dlw)
        }),
    ];
    for (name, f) in compared {
        push(name, None, mean(&|o, r| f(o, r).0), mean(&|o, r| f(o, r).1));
    }
    // By band, annual; and the RMS of the band-and-month means' differences,
    // weighted by area.
    let bands = (180.0 / BAND) as usize;
    let band_of = |lat: f64| (((lat + 90.0) / BAND).floor().max(0.0) as usize).min(bands - 1);
    for (name, f) in compared {
        // [band][month]: (weight, model sum, observed sum).
        let mut sums = vec![[(0.0, 0.0, 0.0); 12]; bands];
        for (o, r) in rows.iter().zip(results) {
            let (m, obs) = f(o, r);
            let s = &mut sums[band_of(o.latitude)][o.month as usize - 1];
            s.0 += o.weight;
            s.1 += o.weight * m;
            s.2 += o.weight * obs;
        }
        let (mut square, mut weight) = (0.0, 0.0);
        for (b, months) in sums.iter().enumerate() {
            let w: f64 = months.iter().map(|s| s.0).sum();
            if w > 0.0 {
                let model = months.iter().map(|s| s.1).sum::<f64>() / w;
                let observed = months.iter().map(|s| s.2).sum::<f64>() / w;
                push(name, Some(-90.0 + (b as f64 + 0.5) * BAND), model, observed);
            }
            for s in months.iter().filter(|s| s.0 > 0.0) {
                let d = (s.1 - s.2) / s.0;
                square += s.0 * d * d;
                weight += s.0;
            }
        }
        push(
            &format!("{name}_rms_bands_months"),
            None,
            (square / weight).sqrt(),
            f64::NAN,
        );
        // And over the rows themselves (points or cells, and months).
        let rows_square = mean(&|o, r| {
            let (m, obs) = f(o, r);
            (m - obs) * (m - obs)
        });
        push(
            &format!("{name}_rms_rows"),
            None,
            rows_square.sqrt(),
            f64::NAN,
        );
    }
    for (g, name) in INTERVAL_GROUPS.iter().enumerate() {
        push(
            &format!("clear_olr_{name}"),
            None,
            mean(&|_, r| r.split.intervals[g]),
            f64::NAN,
        );
    }
    for (g, name) in INTERVAL_GROUPS.iter().enumerate() {
        push(
            &format!("clear_surface_down_{name}"),
            None,
            mean(&|_, r| r.split.surface_down[g]),
            f64::NAN,
        );
    }
    for k in 0..layers {
        push(
            &format!("clear_olr_from_layer{}", k + 1),
            None,
            mean(&|_, r| r.split.layers[k]),
            f64::NAN,
        );
    }
    push(
        "clear_olr_from_surface",
        None,
        mean(&|_, r| r.split.surface),
        f64::NAN,
    );
    let base = |r: &Result1| r.fluxes.outgoing;
    push(
        "olr_drop_2xco2",
        None,
        mean(&|_, r| base(r) - r.doubled),
        f64::NAN,
    );
    push(
        "olr_rise_plus_1k",
        None,
        mean(&|_, r| r.warmer - base(r)),
        f64::NAN,
    );
    push(
        "olr_rise_plus_1k_skin_only",
        None,
        mean(&|_, r| r.warmer_skin - base(r)),
        f64::NAN,
    );
    push(
        "olr_rise_plus_1k_air_only",
        None,
        mean(&|_, r| r.warmer_air - base(r)),
        f64::NAN,
    );
    // The edge temperatures the longwave used, and the observed surface's.
    for e in 0..=layers {
        let name = match e {
            0 => "edge_temperature_top".to_string(),
            e if e == layers => "edge_temperature_surface_air".to_string(),
            e => format!("edge_temperature_interface{e}"),
        };
        push(&name, None, mean(&|_, r| r.split.edges[e]), f64::NAN);
    }
    push("t_2m_observed", None, f64::NAN, mean(&|o, _| o.t_2m));
    push("t_skin_observed", None, f64::NAN, mean(&|o, _| o.t_skin));
    // The clear sky's longwave heating of each layer, top first, and of the
    // surface: the net longwave converging in it (negative: cooling). The
    // columns have no sunlight, so a layer's net radiative heating is its
    // longwave alone; with the outgoing longwave they close the budget,
    // the layers' and the surface's summing to minus it.
    for k in 0..layers {
        push(
            &format!("clear_lw_heating_layer{}", k + 1),
            None,
            mean(&|_, r| r.fluxes.layers[k]),
            f64::NAN,
        );
    }
    push(
        "clear_lw_heating_surface",
        None,
        mean(&|_, r| r.fluxes.surface_down - r.fluxes.surface_up),
        f64::NAN,
    );
    lines
}

fn number(x: f64) -> String {
    if x.is_nan() {
        String::new()
    } else {
        format!("{x:.3}")
    }
}

fn table(lines: &[Line]) -> String {
    let mut text = format!(
        "{:<34} {:>7} {:>10} {:>10} {:>10}\n",
        "measure", "band", "model", "observed", "difference"
    );
    for l in lines {
        let _ = writeln!(
            text,
            "{:<34} {:>7} {:>10} {:>10} {:>10}",
            l.measure,
            l.band.map_or("global".into(), |b| format!("{b:.0}")),
            number(l.model),
            number(l.observed),
            number(l.model - l.observed),
        );
    }
    text
}

fn csv(lines: &[Line]) -> String {
    let mut text = String::from("measure,latitude_deg,model,observed,difference\n");
    for l in lines {
        let _ = writeln!(
            text,
            "{},{},{},{},{}",
            l.measure,
            l.band.map_or(String::new(), |b| format!("{b:.1}")),
            number(l.model),
            number(l.observed),
            number(l.model - l.observed),
        );
    }
    text
}

/// The setup the options ask for: the physics parameters after the
/// overrides, Earth's gravity and air, the layers of `--levels` (the
/// climate's by default).
fn setup(args: &RadiationCheckArgs) -> Result<(Setup, String), String> {
    let interior = args.levels.as_deref().unwrap_or(&CLIMATE_LEVELS);
    crate::layered_run::check_levels(interior)?;
    let co2 = args
        .co2
        .unwrap_or(fms_sim::WorldConfig::default().planet.co2_ppm);
    let mut params = PhysicsParams {
        co2,
        ..PhysicsParams::default()
    };
    let assignments = crate::overrides::read(args.params_file.as_deref(), &args.set)?;
    let done = settable::apply(&mut params, &assignments)?;
    Ok((
        Setup {
            params: params.radiation,
            co2: params.co2,
            gas: Gas::EARTH_AIR,
            gravity: fms_planet::PlanetParams::default().gravity,
            levels: Levels::new(interior),
            top_temperature: args.top_temperature,
            top_humidity: args.top_humidity,
        },
        crate::overrides::describe(&done),
    ))
}

fn check(setup: &Setup, rows: &[Observed]) -> Vec<Line> {
    let results: Vec<Result1> = rows.par_iter().map(|r| setup.run(r)).collect();
    summarize(rows, &results, setup.levels.count())
}

fn read(path: &Path, interior: &[f64]) -> Result<Vec<Observed>, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("--columns: cannot read {}: {e}", path.display()))?;
    let rows = parse_columns(&text, &path.display().to_string(), interior)?;
    if rows.is_empty() {
        return Err(format!("{}: no rows", path.display()));
    }
    Ok(rows)
}

pub fn run(args: RadiationCheckArgs) -> Result<(), String> {
    let (setup, overrides) = setup(&args)?;
    let rows = read(&args.columns, setup.levels.interior())?;
    let lines = check(&setup, &rows);
    println!(
        "radiation-check: {} columns, CO₂ {} ppm, layer 1 at {:?} temperature, humidity {:?}{overrides}",
        rows.len(),
        setup.co2,
        setup.top_temperature,
        setup.top_humidity
    );
    print!("{}", table(&lines));
    if let Some(out) = &args.out {
        std::fs::write(out, csv(&lines))
            .map_err(|e| format!("cannot write {}: {e}", out.display()))?;
        println!("wrote {}", out.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The four layers the tiny file is built on.
    const FOUR: [f64; 3] = [0.25, 0.5, 0.85];
    const HEADER: &str = "month,latitude_deg,longitude_deg,area_weight,land_fraction,ps_pa,t_skin,t_2m,\
        t_theta_l1,t_theta_l2,t_theta_l3,t_theta_l4,t_mass_l1,t_mass_l2,t_mass_l3,t_mass_l4,\
        q_l1,q_l2,q_l3,q_l4,q_l1_extended,ceres_clear_olr,ceres_olr,ncep_clear_dlw,ncep_dlw";

    /// Two columns, a tropical and a polar one, in two months.
    fn tiny() -> String {
        format!(
            "# sigma_interfaces 0.25 0.5 0.85\n\
             {HEADER}\n\
             1,1.25,0,0.75,0,101000,300,299,240,250,280,295,210,249,279,294,0,4e-4,5e-3,1.5e-2,3e-5,290,260,400,420\n\
             7,-71.25,90,0.25,1,70000,240,242,232,222,236,244,212,221,235,243,0,1e-4,4e-4,9e-4,1e-5,190,180,150,180\n"
        )
    }

    /// The options of a check on the layers `levels`, all else default.
    fn args(levels: &[f64]) -> RadiationCheckArgs {
        RadiationCheckArgs {
            columns: PathBuf::new(),
            levels: Some(levels.to_vec()),
            set: vec![],
            params_file: None,
            co2: None,
            top_temperature: TopTemperature::Mass,
            top_humidity: TopHumidity::Extended,
            out: None,
        }
    }

    #[test]
    fn the_reader_takes_columns_by_name_and_refuses_bad_rows() {
        let rows = parse_columns(&tiny(), "tiny", &FOUR).unwrap();
        assert_eq!(rows.len(), 2);
        let r = &rows[1];
        assert_eq!(
            (r.month, r.latitude, r.weight, r.ps),
            (7, -71.25, 0.25, 70_000.0)
        );
        assert_eq!(r.t_theta, [232.0, 222.0, 236.0, 244.0]);
        assert_eq!(r.t_mass[0], 212.0);
        assert_eq!(r.q, [0.0, 1e-4, 4e-4, 9e-4]);
        assert_eq!(
            (r.q_l1_extended, r.clear_olr, r.clear_dlw),
            (1e-5, 190.0, 150.0)
        );
        // Columns in another order read the same.
        let swapped: String = tiny()
            .lines()
            .enumerate()
            .map(|(n, l)| {
                let mut f: Vec<&str> = l.split(',').collect();
                if n > 0 {
                    f.swap(0, 5);
                }
                f.join(",") + "\n"
            })
            .collect();
        assert_eq!(parse_columns(&swapped, "s", &FOUR).unwrap(), rows);
        let missing = tiny().replace("q_l1_extended", "q_l1_ext");
        assert!(
            parse_columns(&missing, "m", &FOUR)
                .unwrap_err()
                .contains("no column q_l1_extended")
        );
        let short = format!("# sigma_interfaces 0.25 0.5 0.85\n{HEADER}\n1,2,3\n");
        assert!(
            parse_columns(&short, "s", &FOUR)
                .unwrap_err()
                .contains("3 fields")
        );
        let bad = tiny().replace("101000", "x");
        assert!(
            parse_columns(&bad, "b", &FOUR)
                .unwrap_err()
                .contains("ps_pa")
        );
        let month = tiny().replace("\n7,", "\n13,");
        assert!(
            parse_columns(&month, "b", &FOUR)
                .unwrap_err()
                .contains("month 13")
        );
    }

    #[test]
    fn a_file_on_other_layers_is_refused_naming_both() {
        // Another layer set, by count or by place, is refused, with both sets named.
        for other in [&[0.25, 0.4, 0.55, 0.7, 0.85][..], &[0.25, 0.45, 0.85]] {
            let e = parse_columns(&tiny(), "tiny", other).unwrap_err();
            assert!(
                e.contains("[0.25, 0.5, 0.85]") && e.contains(&show(other)),
                "{e}"
            );
        }
        // Within the tolerance it is the same set.
        assert!(parse_columns(&tiny(), "t", &[0.25, 0.5 + 1e-9, 0.85]).is_ok());
        // A file without the line, or with a broken one, is refused.
        let none = tiny().replace("# sigma_interfaces 0.25 0.5 0.85\n", "");
        assert!(
            parse_columns(&none, "n", &FOUR)
                .unwrap_err()
                .contains("first line must state")
        );
        let broken = tiny().replace("0.25 0.5 0.85", "0.25 half 0.85");
        assert!(
            parse_columns(&broken, "b", &FOUR)
                .unwrap_err()
                .contains("not numbers")
        );
        let glued = tiny().replace("# sigma_interfaces 0.25", "# sigma_interfaces0.25");
        assert!(parse_columns(&glued, "g", &FOUR).is_err());
        // A layer column beyond the stated layers is refused.
        let extra = tiny().replace("ncep_dlw\n", "t_theta_l5\n");
        assert!(
            parse_columns(&extra, "e", &FOUR)
                .unwrap_err()
                .contains("t_theta_l5, beyond the 4 layers")
        );
        // A single layer states no interfaces.
        assert_eq!(parse_interfaces("# sigma_interfaces", "s"), Ok(vec![]));
        // Bad --levels are refused as by `run`.
        assert!(setup(&args(&[0.5, 0.25])).is_err());
        assert!(setup(&args(&[f64::NAN])).is_err());
    }

    /// The tiny file's columns on six layers: each four-layer column's layers
    /// 1, 2, 2, 3, 3, 4 (the top and bottom kept, the middle two each split).
    fn tiny_six() -> String {
        "# sigma_interfaces 0.25 0.4 0.55 0.7 0.85\n\
         month,latitude_deg,longitude_deg,area_weight,land_fraction,ps_pa,t_skin,t_2m,\
         t_theta_l1,t_theta_l2,t_theta_l3,t_theta_l4,t_theta_l5,t_theta_l6,\
         t_mass_l1,t_mass_l2,t_mass_l3,t_mass_l4,t_mass_l5,t_mass_l6,\
         q_l1,q_l2,q_l3,q_l4,q_l5,q_l6,q_l1_extended,ceres_clear_olr,ceres_olr,ncep_clear_dlw,ncep_dlw\n\
         1,1.25,0,0.75,0,101000,300,299,240,250,250,280,280,295,210,249,249,279,279,294,\
         0,4e-4,4e-4,5e-3,5e-3,1.5e-2,3e-5,290,260,400,420\n\
         7,-71.25,90,0.25,1,70000,240,242,232,222,222,236,236,244,212,221,221,235,235,243,\
         0,1e-4,1e-4,4e-4,4e-4,9e-4,1e-5,190,180,150,180\n"
            .into()
    }

    #[test]
    fn six_layers_read_and_check_as_six() {
        const SIX: [f64; 5] = [0.25, 0.4, 0.55, 0.7, 0.85];
        let text = tiny_six();
        let rows = parse_columns(&text, "six", &SIX).unwrap();
        assert_eq!(rows[1].t_theta, [232.0, 222.0, 222.0, 236.0, 236.0, 244.0]);
        assert_eq!(rows[1].q, [0.0, 1e-4, 1e-4, 4e-4, 4e-4, 9e-4]);
        assert!(parse_columns(&text, "six", &FOUR).is_err());
        let (setup, _) = setup(&args(&SIX)).unwrap();
        assert_eq!(setup.levels.count(), 6);
        let lines = check(&setup, &rows);
        let get = |name: &str| get_model(&lines, name);
        let olr = get("clear_olr");
        // The sources add up over the six layers and the surface, and every
        // interface has its edge temperature.
        let sources: f64 = (1..=6)
            .map(|k| get(&format!("clear_olr_from_layer{k}")))
            .sum::<f64>()
            + get("clear_olr_from_surface");
        assert!((sources - olr).abs() < 1e-9);
        assert!(
            lines
                .iter()
                .any(|l| l.measure == "edge_temperature_interface5")
        );
        assert!(!lines.iter().any(|l| l.measure == "clear_olr_from_layer7"));
        // The layers' and the surface's longwave heating close the budget
        // with the outgoing longwave, and come after every other row.
        let heating: f64 = (1..=6)
            .map(|k| get(&format!("clear_lw_heating_layer{k}")))
            .sum::<f64>()
            + get("clear_lw_heating_surface");
        assert!((heating + olr).abs() < 1e-9, "{heating} against {olr}");
        assert!(!lines.iter().any(|l| l.measure == "clear_lw_heating_layer7"));
        let first = lines
            .iter()
            .position(|l| l.measure == "clear_lw_heating_layer1")
            .unwrap();
        assert_eq!(lines[first - 1].measure, "t_skin_observed");
        assert_eq!(lines.len(), first + 7);
        // Much the same column on finer layers radiates much the same.
        let (four, _) = setup_four();
        let four_olr = get_model(
            &check(&four, &parse_columns(&tiny(), "t", &FOUR).unwrap()),
            "clear_olr",
        );
        assert!((olr - four_olr).abs() < 10.0, "{olr} against {four_olr}");
    }

    fn setup_four() -> (Setup, String) {
        setup(&args(&FOUR)).unwrap()
    }

    #[test]
    fn the_check_of_a_tiny_file_is_pinned() {
        let rows = parse_columns(&tiny(), "tiny", &FOUR).unwrap();
        let (setup, overrides) = setup_four();
        assert!(overrides.is_empty());
        let lines = check(&setup, &rows);
        let get = |name: &str| {
            let l = lines
                .iter()
                .find(|l| l.measure == name && l.band.is_none())
                .unwrap();
            (l.model, l.observed)
        };
        let (olr, observed) = get("clear_olr");
        assert_eq!(observed, 0.75 * 290.0 + 0.25 * 190.0);
        // The parts add up.
        let parts: f64 = INTERVAL_GROUPS
            .iter()
            .map(|g| get(&format!("clear_olr_{g}")).0)
            .sum();
        assert!((parts - olr).abs() < 1e-9);
        let sources: f64 = (1..=4)
            .map(|k| get(&format!("clear_olr_from_layer{k}")).0)
            .sum::<f64>()
            + get("clear_olr_from_surface").0;
        assert!((sources - olr).abs() < 1e-9);
        // The RMS over rows is at least the mean's error (and is the band
        // RMS here, each row being its own band and month).
        let rms_rows = get("clear_olr_rms_rows").0;
        assert!(rms_rows >= (olr - observed).abs());
        assert!((rms_rows - get("clear_olr_rms_bands_months").0).abs() < 1e-9);
        // Two bands, each with its own annual mean.
        let bands: Vec<f64> = lines
            .iter()
            .filter(|l| l.measure == "clear_olr")
            .filter_map(|l| l.band)
            .collect();
        assert_eq!(bands, [-75.0, 5.0]);
        let pinned = [
            ("clear_olr", 252.914_084_117_229_52),
            ("clear_surface_down", 320.909_837_915_373_43),
            ("olr_drop_2xco2", 3.406_794_701_758_052),
            ("olr_rise_plus_1k", 1.857_173_074_628_917_7),
        ];
        let got: Vec<(&str, f64)> = pinned.iter().map(|&(n, _)| (n, get(n).0)).collect();
        eprintln!("{got:?}");
        for ((name, want), (_, value)) in pinned.iter().zip(&got) {
            assert!(
                (value - want).abs() < 1e-6,
                "{name}: {value} against {want}"
            );
        }
        // Layer 1 at its potential temperature's value is warmer, so it
        // radiates more.
        let theta = Setup {
            top_temperature: TopTemperature::Theta,
            ..setup
        };
        assert!(get_model(&check(&theta, &rows), "clear_olr") > olr);
    }

    fn get_model(lines: &[Line], name: &str) -> f64 {
        lines
            .iter()
            .find(|l| l.measure == name && l.band.is_none())
            .unwrap()
            .model
    }

    #[test]
    fn the_top_humidity_is_ncep_extended_or_a_value() {
        assert_eq!(parse_top_humidity("ncep"), Ok(TopHumidity::Ncep));
        assert_eq!(parse_top_humidity("extended"), Ok(TopHumidity::Extended));
        assert_eq!(
            parse_top_humidity("0.000135"),
            Ok(TopHumidity::Value(0.000135))
        );
        assert!(parse_top_humidity("wet").is_err());
        assert!(parse_top_humidity("-1").is_err());
    }
}
