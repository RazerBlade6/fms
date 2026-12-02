//! `fms-climate observed`: the downscaling operator
//! ([`fms_climatology::downscale`]) judged on observed Earth, where the
//! answer is known.
//!
//! ERA5's climate on the terrain grid is the truth. Its area mean on the
//! climate grid is the coarse climate, which the operator brings back to
//! the terrain grid: temperature with a lapse-rate correction from the
//! climate cells' heights to each terrain cell's own, at no rate, at
//! `--lapse-rate` and at the single rate that fits best; precipitation by
//! each [`Spread`]. The errors are those of the operator alone, with no
//! model error in them.
//!
//! The observed climate is a file written by
//! `scripts/build_observed_climate.py`: one ASCII header line,
//! `FMSOBS 1 <nlat> <nlon>\n`, then little-endian `f32` arrays of
//! `nlat × nlon` in C order (latitude, longitude): height (m), land share
//! (0–1), then 12 × temperature (K) and 12 × precipitation (mm/day) for
//! the calendar months (January first), then the same two blocks for the
//! model's months (twelfths of the year from the March equinox). The grid
//! is regular and cell-centred, latitudes `−90 + (j + ½)·180/nlat` from
//! south to north and longitudes `−180 + (i + ½)·360/nlon`. Every value is
//! finite.
//!
//! Each terrain cell takes the area-weighted mean of the file's points
//! inside it ([`fms_worldgen::resample()`]). A terrain cell is land if its
//! land share is at least ½. Errors are downscaled minus truth, weighted by
//! terrain-cell area over the land cells unless said otherwise.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Args;
use fms_climatology::downscale::{self, Spread};
use fms_climatology::koppen::{self, Koppen};
use fms_fields::ColorScale;
use fms_grid::coords::to_lat_lon;
use fms_grid::{SphereMesh, TwoLevelMap};
use fms_sim::Grid;
use fms_worldgen::Raster;
use rayon::prelude::*;

use crate::climate_products::{ClassMap, LandClimateColumns, class_image, write_land_climate};
use crate::colormap::Colormap;
use crate::render::{CellRaster, Legend, format_value, image_height, render, write_png};
use crate::{ImageArgs, ensure_dir};

/// The file's first word.
const MAGIC: &str = "FMSOBS";
/// The only version there is.
const VERSION: &str = "1";
/// Months in a year of the file and of the model.
pub const MONTHS: usize = 12;
/// Arrays of `nlat × nlon` in the file: height, land share, and the two
/// sets of twelve months of temperature and precipitation.
const ARRAYS: usize = 2 + 4 * MONTHS;
/// Temperatures outside this range (K) are refused as not a surface's.
const TEMPERATURE_RANGE: (f32, f32) = (150.0, 350.0);
/// A terrain cell is land if its land share is at least this.
const LAND: f64 = 0.5;
/// Edges of the latitude bands (degrees of |latitude|).
const BAND_EDGES: (f64, f64) = (30.0, 60.0);
/// Edges of the classes of |interpolated coarse height − own height| (m).
const HEIGHT_EDGES: (f64, f64) = (100.0, 500.0);
/// The error maps' colour range is ± this quantile of the error's magnitude
/// over land.
const ERROR_QUANTILE: f64 = 0.995;

/// The options of `fms-climate observed`.
#[derive(Args)]
pub struct ObservedArgs {
    /// The observed climate, from `scripts/build_observed_climate.py`.
    #[arg(long, default_value = "data/reference/observed_climate.bin")]
    observed: PathBuf,
    /// Terrain grid frequency (10·f² + 2 cells; 160 ≈ 256k cells, about
    /// 48 km).
    #[arg(long, default_value_t = 160)]
    terrain_frequency: u32,
    /// Climate grid frequency (32 ≈ 10k cells, about 240 km; 16 ≈ 2.5k).
    /// At most half the terrain grid's.
    #[arg(long, default_value_t = 32)]
    climate_frequency: u32,
    /// The fixed lapse rate of the temperature correction (K/km, positive =
    /// colder higher).
    #[arg(long, default_value_t = 6.5, allow_hyphen_values = true)]
    lapse_rate: f64,
    /// Threads (default: every core, or `RAYON_NUM_THREADS`).
    #[arg(long)]
    threads: Option<usize>,
    /// Maps go to `<out-dir>/observed/`, with `--width` and `--smooth`;
    /// the other image options are not used.
    #[command(flatten)]
    image: ImageArgs,
}

/// Twelve months of temperature and precipitation, each `12 × nlat × nlon`.
#[derive(Clone, Debug, PartialEq)]
pub struct Months {
    /// Temperature (K).
    pub temperature: Vec<f32>,
    /// Precipitation (mm/day).
    pub precipitation: Vec<f32>,
}

/// The file's contents, as read.
#[derive(Clone, Debug, PartialEq)]
pub struct ObservedFile {
    /// Latitudes, south to north.
    pub nlat: usize,
    /// Longitudes, from −180°.
    pub nlon: usize,
    /// Surface height (m).
    pub height: Vec<f32>,
    /// Land share (0–1).
    pub land_share: Vec<f32>,
    /// The calendar months, January first.
    pub calendar: Months,
    /// The model's months, from the March equinox.
    pub model: Months,
}

/// Read and check an observed-climate file's `bytes`.
pub fn parse(bytes: &[u8]) -> Result<ObservedFile, String> {
    let end = bytes
        .iter()
        .take(256)
        .position(|&b| b == b'\n')
        .ok_or("no header line (`FMSOBS 1 <nlat> <nlon>`) at its start")?;
    let header =
        std::str::from_utf8(&bytes[..end]).map_err(|_| "its header line is not text".to_owned())?;
    let words: Vec<&str> = header.split_ascii_whitespace().collect();
    let [magic, version, nlat, nlon] = words[..] else {
        return Err(format!(
            "its header `{header}` is not `FMSOBS 1 <nlat> <nlon>`"
        ));
    };
    if magic != MAGIC {
        return Err(format!(
            "it is not an observed-climate file (header `{header}`)"
        ));
    }
    if version != VERSION {
        return Err(format!(
            "it is version {version} of the format; this build reads version {VERSION}"
        ));
    }
    let size = |word: &str, what: &str| -> Result<usize, String> {
        match word.parse::<usize>() {
            Ok(n) if n > 0 => Ok(n),
            _ => Err(format!(
                "its {what} `{word}` is not a positive whole number"
            )),
        }
    };
    let (nlat, nlon) = (
        size(nlat, "number of latitudes")?,
        size(nlon, "number of longitudes")?,
    );
    let n = nlat
        .checked_mul(nlon)
        .filter(|n| *n <= 1 << 26)
        .ok_or("its sizes are too large")?;
    let data = &bytes[end + 1..];
    if data.len() != ARRAYS * n * 4 {
        return Err(format!(
            "{nlat} × {nlon} needs {} bytes after the header ({ARRAYS} arrays of 4-byte floats), \
             and it has {}",
            ARRAYS * n * 4,
            data.len()
        ));
    }
    let values: Vec<f32> = data
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let block = MONTHS * n;
    let (fixed, rest) = values.split_at(2 * n);
    let (height, land_share) = fixed.split_at(n);
    let (calendar, model) = rest.split_at(2 * block);
    let name = |k: usize| -> String {
        if k < n {
            return "height".into();
        }
        if k < 2 * n {
            return "land share".into();
        }
        let k = k - 2 * n;
        let (set, k) = if k < 2 * block {
            ("calendar", k)
        } else {
            ("model", k - 2 * block)
        };
        let field = if k < block {
            "temperature"
        } else {
            "precipitation"
        };
        format!("{set}-month {field} (month {})", (k % block) / n)
    };
    if let Some(k) = values.iter().position(|v| !v.is_finite()) {
        return Err(format!("its {} has a value that is not finite", name(k)));
    }
    if let Some(s) = land_share.iter().find(|s| !(0.0..=1.0).contains(*s)) {
        return Err(format!("its land share has {s}, outside 0–1"));
    }
    let (low, high) = TEMPERATURE_RANGE;
    let months = |set: &[f32], offset: usize| -> Result<Months, String> {
        let (temperature, precipitation) = set.split_at(block);
        if let Some(k) = temperature.iter().position(|t| !(low..=high).contains(t)) {
            return Err(format!(
                "its {} has {} K, outside {low}–{high} K (is it in kelvin?)",
                name(offset + k),
                temperature[k]
            ));
        }
        if let Some(k) = precipitation.iter().position(|p| *p < 0.0) {
            return Err(format!(
                "its {} has {} mm/day, below 0",
                name(offset + block + k),
                precipitation[k]
            ));
        }
        Ok(Months {
            temperature: temperature.to_vec(),
            precipitation: precipitation.to_vec(),
        })
    };
    Ok(ObservedFile {
        nlat,
        nlon,
        height: height.to_vec(),
        land_share: land_share.to_vec(),
        calendar: months(calendar, 2 * n)?,
        model: months(model, 2 * n + 2 * block)?,
    })
}

/// The bytes of an observed-climate file of `nlat × nlon` points, its
/// arrays in the file's order (height, land share, then the four blocks of
/// twelve months), for tests.
#[cfg(test)]
pub fn encode(nlat: usize, nlon: usize, arrays: &[f32]) -> Vec<u8> {
    let mut bytes = format!("{MAGIC} {VERSION} {nlat} {nlon}\n").into_bytes();
    for v in arrays {
        bytes.extend_from_slice(&v.to_le_bytes());
    }
    bytes
}

/// The observed climate on the terrain grid, the model's months: the truth.
#[derive(Clone, Debug)]
pub struct Truth {
    /// Surface height (m).
    pub height: Vec<f64>,
    /// Land share (0–1).
    pub land_share: Vec<f64>,
    /// Temperature (K), one array per model month.
    pub temperature: Vec<Vec<f64>>,
    /// Precipitation (mm/day), one array per model month.
    pub precipitation: Vec<Vec<f64>>,
    /// Temperature (K), one array per calendar month, January first.
    pub calendar_temperature: Vec<Vec<f64>>,
    /// Precipitation (mm/day), one array per calendar month.
    pub calendar_precipitation: Vec<Vec<f64>>,
}

impl ObservedFile {
    /// `values` (`nlat × nlon`, south to north) as a raster.
    fn raster(&self, values: &[f32]) -> Raster {
        let (nlat, nlon) = (self.nlat, self.nlon);
        // A raster's rows run north to south.
        let mut rows = Vec::with_capacity(nlat * nlon);
        for j in (0..nlat).rev() {
            rows.extend_from_slice(&values[j * nlon..(j + 1) * nlon]);
        }
        Raster::global(nlon, nlat, rows).expect("the sizes match and every value is finite")
    }

    /// The height, land share and both sets of months on `mesh`'s cells: the
    /// area-weighted mean of the points inside each, else a bilinear sample
    /// at its centre.
    pub fn on_cells(&self, mesh: &SphereMesh) -> Truth {
        let n = self.nlat * self.nlon;
        let cells = |values: &[f32]| fms_worldgen::resample(&self.raster(values), mesh);
        let months =
            |values: &[f32]| -> Vec<Vec<f64>> { values.chunks_exact(n).map(cells).collect() };
        Truth {
            height: cells(&self.height),
            land_share: cells(&self.land_share),
            temperature: months(&self.model.temperature),
            precipitation: months(&self.model.precipitation),
            calendar_temperature: months(&self.calendar.temperature),
            calendar_precipitation: months(&self.calendar.precipitation),
        }
    }
}

/// An error's root mean square and mean (downscaled minus truth).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Error {
    /// Root mean square.
    pub rms: f64,
    /// Mean.
    pub bias: f64,
}

/// Area-weighted sums of an error and its square.
#[derive(Clone, Copy, Debug, Default)]
struct Sums {
    weight: f64,
    error: f64,
    square: f64,
}

impl Sums {
    fn add(&mut self, weight: f64, error: f64) {
        self.weight += weight;
        self.error += weight * error;
        self.square += weight * error * error;
    }

    fn error(&self) -> Error {
        if self.weight > 0.0 {
            Error {
                rms: (self.square / self.weight).sqrt(),
                bias: self.error / self.weight,
            }
        } else {
            Error {
                rms: f64::NAN,
                bias: f64::NAN,
            }
        }
    }
}

/// A group of land cells and its temperature errors at one rate.
#[derive(Clone, Debug)]
pub struct Group {
    /// What the groups split by: `all`, `band`, `height` or `coast`.
    pub kind: &'static str,
    /// The group.
    pub name: &'static str,
    /// Its share of the land area.
    pub land_share: f64,
    /// The annual mean's error.
    pub annual: Error,
    /// Each model month's error.
    pub months: Vec<Error>,
    /// The root of the mean over months of the monthly mean square error.
    pub monthly_rms: f64,
}

/// The temperature downscaled at one lapse rate.
#[derive(Clone, Debug)]
pub struct Rate {
    /// `none`, `fixed` or `best fit`.
    pub name: &'static str,
    /// The rate (K/km).
    pub k_per_km: f64,
    /// Every group, all land first.
    pub groups: Vec<Group>,
}

/// A least-squares lapse rate over some of the land cells.
#[derive(Clone, Debug)]
pub struct Fit {
    /// `all`, `month` or `band`.
    pub scope: &'static str,
    /// The month or band.
    pub name: String,
    /// The rate (K/km).
    pub k_per_km: f64,
}

/// The precipitation brought back by one [`Spread`].
#[derive(Clone, Debug)]
pub struct SpreadErrors {
    /// `parent`, `interpolated` or `conserving`.
    pub name: &'static str,
    /// The annual mean's error over land (mm/day).
    pub annual: Error,
    /// The annual mean's mean absolute error over land (mm/day).
    pub annual_mae: f64,
    /// The mean over months of the monthly RMS error over land (mm/day).
    pub monthly_rms: f64,
    /// Downscaled over truth minus 1, of the area-weighted total over every
    /// terrain cell.
    pub global_total: f64,
    /// The same over the land cells.
    pub land_total: f64,
}

/// Annual means on the terrain grid, for maps.
#[derive(Clone, Debug)]
pub struct AnnualMaps {
    /// The observed temperature (K).
    pub temperature: Vec<f64>,
    /// The observed precipitation (mm/day).
    pub precipitation: Vec<f64>,
    /// The temperature's error at the fixed rate (K), land only (NaN at sea).
    pub temperature_error: Vec<f64>,
    /// The conserving precipitation's error (mm/day), land only.
    pub precipitation_error: Vec<f64>,
}

/// Everything the command reports.
#[derive(Clone, Debug)]
pub struct Assessment {
    /// The land's share of the sphere, on the terrain grid.
    pub land_share: f64,
    /// Land terrain cells.
    pub land_cells: usize,
    /// The temperature at no rate, the fixed rate and the best-fit rate.
    pub rates: Vec<Rate>,
    /// The best-fit rate over all land and months, then by month, then by band.
    pub fits: Vec<Fit>,
    /// Each spread's precipitation.
    pub spreads: Vec<SpreadErrors>,
    /// The standard deviation of the observed annual precipitation over land
    /// (mm/day).
    pub rain_spread: f64,
    /// Maps.
    pub maps: AnnualMaps,
    /// The Köppen–Geiger classes.
    pub koppen: KoppenAssessment,
}

/// Names of the latitude bands, north to south.
const BANDS: [&str; 6] = ["N >=60", "N 30-60", "N 0-30", "S 0-30", "S 30-60", "S >=60"];
/// Names of the height-difference classes.
const HEIGHTS: [&str; 3] = ["dh <100 m", "dh 100-500 m", "dh >=500 m"];
/// Groups: all land, the bands, the height classes, coast and interior.
const GROUPS: usize = 1 + BANDS.len() + HEIGHTS.len() + 2;

/// The latitude band of `latitude` (degrees).
fn band(latitude: f64) -> usize {
    let a = latitude.abs();
    let k = if a >= BAND_EDGES.1 {
        0
    } else if a >= BAND_EDGES.0 {
        1
    } else {
        2
    };
    if latitude >= 0.0 { k } else { 5 - k }
}

/// The class of a height difference `dh` (m).
fn height_class(dh: f64) -> usize {
    let a = dh.abs();
    if a < HEIGHT_EDGES.0 {
        0
    } else if a < HEIGHT_EDGES.1 {
        1
    } else {
        2
    }
}

/// Kind and name of group `g`.
fn group_name(g: usize) -> (&'static str, &'static str) {
    match g {
        0 => ("all", "all land"),
        g if g <= BANDS.len() => ("band", BANDS[g - 1]),
        g if g <= BANDS.len() + HEIGHTS.len() => ("height", HEIGHTS[g - 1 - BANDS.len()]),
        g if g == GROUPS - 2 => ("coast", "coast"),
        _ => ("coast", "interior"),
    }
}

/// The [`Spread`]s, in the order reported.
fn spread(k: usize) -> (&'static str, Spread) {
    match k {
        0 => ("parent", Spread::Parent),
        1 => ("interpolated", Spread::Interpolated),
        _ => ("conserving", Spread::Conserving),
    }
}

/// Mean over months of twelve fields.
fn annual(months: &[Vec<f64>]) -> Vec<f64> {
    let n = months[0].len();
    let mut mean = vec![0.0; n];
    for m in months {
        for (a, v) in mean.iter_mut().zip(m) {
            *a += v;
        }
    }
    let k = months.len() as f64;
    mean.iter_mut().for_each(|a| *a /= k);
    mean
}

/// Judge the operator on `truth`, on the terrain grid of `map` whose cells
/// have `areas`, latitudes `latitude` and longitudes `longitude` (degrees),
/// with the fixed `lapse_rate` (K/km).
pub fn assess(
    map: &TwoLevelMap,
    areas: &[f64],
    latitude: &[f64],
    longitude: &[f64],
    truth: &Truth,
    lapse_rate: f64,
) -> Assessment {
    let (nf, nc) = (map.n_fine(), map.n_coarse());
    assert_eq!(areas.len(), nf);
    assert_eq!(latitude.len(), nf);
    assert_eq!(longitude.len(), nf);
    assert_eq!(truth.calendar_temperature.len(), MONTHS);
    assert_eq!(truth.calendar_precipitation.len(), MONTHS);
    assert_eq!(truth.temperature.len(), MONTHS);
    assert_eq!(truth.precipitation.len(), MONTHS);
    let land: Vec<bool> = truth.land_share.iter().map(|&s| s >= LAND).collect();
    let land_flag: Vec<f64> = land.iter().map(|&l| f64::from(u8::from(l))).collect();
    let restrict = |fine: &[f64]| {
        let mut coarse = vec![0.0; nc];
        map.restrict_mean(fine, &mut coarse);
        coarse
    };
    let coarse_height = restrict(&truth.height);
    let land_fraction = restrict(&land_flag);
    let coarse_t: Vec<Vec<f64>> = truth.temperature.iter().map(|t| restrict(t)).collect();
    let coarse_p: Vec<Vec<f64>> = truth.precipitation.iter().map(|p| restrict(p)).collect();
    let mut interpolated_height = vec![0.0; nf];
    map.prolong(&coarse_height, &mut interpolated_height);
    let dh: Vec<f64> = interpolated_height
        .iter()
        .zip(&truth.height)
        .map(|(c, h)| c - h)
        .collect();

    // Each land cell's groups.
    let coast: Vec<bool> = (0..nf)
        .map(|f| {
            map.interpolation(f as u32)
                .0
                .iter()
                .any(|&c| land_fraction[c as usize] < LAND)
        })
        .collect();
    let groups_of = |f: usize| -> [usize; 4] {
        [
            0,
            1 + band(latitude[f]),
            1 + BANDS.len() + height_class(dh[f]),
            if coast[f] { GROUPS - 2 } else { GROUPS - 1 },
        ]
    };
    let land_area: f64 = (0..nf).filter(|&f| land[f]).map(|f| areas[f]).sum();
    let total_area: f64 = areas.iter().sum();
    let mut group_area = [0.0; GROUPS];
    for f in (0..nf).filter(|&f| land[f]) {
        for g in groups_of(f) {
            group_area[g] += areas[f];
        }
    }

    let downscale_t = |rate_k_per_km: f64| -> Vec<Vec<f64>> {
        let rate = vec![rate_k_per_km / 1000.0; nc];
        coarse_t
            .iter()
            .map(|coarse| {
                let mut fine = vec![0.0; nf];
                downscale::temperature(
                    map,
                    coarse,
                    &rate,
                    &coarse_height,
                    &truth.height,
                    &mut fine,
                );
                fine
            })
            .collect()
    };

    // The best-fit rate: Σ a·r·dh / Σ a·dh², r = truth − plain interpolation.
    let plain = downscale_t(0.0);
    let mut fit_all = (0.0, 0.0);
    let mut fit_month = [(0.0, 0.0); MONTHS];
    let mut fit_band = [(0.0, 0.0); BANDS.len()];
    for (m, (t, p)) in truth.temperature.iter().zip(&plain).enumerate() {
        for f in (0..nf).filter(|&f| land[f]) {
            let (xy, xx) = (areas[f] * (t[f] - p[f]) * dh[f], areas[f] * dh[f] * dh[f]);
            for s in [
                &mut fit_all,
                &mut fit_month[m],
                &mut fit_band[band(latitude[f])],
            ] {
                s.0 += xy;
                s.1 += xx;
            }
        }
    }
    let slope = |(xy, xx): (f64, f64)| 1000.0 * xy / xx;
    let best = slope(fit_all);
    let mut fits = vec![Fit {
        scope: "all",
        name: "all land, all months".into(),
        k_per_km: best,
    }];
    fits.extend(fit_month.iter().enumerate().map(|(m, &s)| Fit {
        scope: "month",
        name: format!("M{m}"),
        k_per_km: slope(s),
    }));
    fits.extend(BANDS.iter().zip(fit_band).map(|(b, s)| Fit {
        scope: "band",
        name: (*b).into(),
        k_per_km: slope(s),
    }));

    // Temperature errors at each rate.
    let truth_t_annual = annual(&truth.temperature);
    let mut temperature_error = Vec::new();
    let mut returned_t = Vec::new();
    let mut rates = Vec::new();
    for (name, k_per_km) in [("none", 0.0), ("fixed", lapse_rate), ("best fit", best)] {
        let down = if k_per_km == 0.0 {
            plain.clone()
        } else {
            downscale_t(k_per_km)
        };
        let mut sums = vec![[Sums::default(); 1 + MONTHS]; GROUPS];
        let down_annual = annual(&down);
        for f in (0..nf).filter(|&f| land[f]) {
            let groups = groups_of(f);
            let e = down_annual[f] - truth_t_annual[f];
            for &g in &groups {
                sums[g][0].add(areas[f], e);
            }
            for m in 0..MONTHS {
                let e = down[m][f] - truth.temperature[m][f];
                for &g in &groups {
                    sums[g][1 + m].add(areas[f], e);
                }
            }
        }
        if name == "fixed" {
            temperature_error = (0..nf)
                .map(|f| {
                    if land[f] {
                        down_annual[f] - truth_t_annual[f]
                    } else {
                        f64::NAN
                    }
                })
                .collect();
            returned_t = down.clone();
        }
        let groups = sums
            .iter()
            .enumerate()
            .map(|(g, s)| {
                let (kind, name) = group_name(g);
                let months: Vec<Error> = s[1..].iter().map(Sums::error).collect();
                Group {
                    kind,
                    name,
                    land_share: group_area[g] / land_area,
                    annual: s[0].error(),
                    monthly_rms: (months.iter().map(|e| e.rms * e.rms).sum::<f64>()
                        / MONTHS as f64)
                        .sqrt(),
                    months,
                }
            })
            .collect();
        rates.push(Rate {
            name,
            k_per_km,
            groups,
        });
    }

    // Precipitation by each spread.
    let truth_p_annual = annual(&truth.precipitation);
    let total = |values: &[f64], only_land: bool| -> f64 {
        (0..nf)
            .filter(|&f| !only_land || land[f])
            .map(|f| areas[f] * values[f])
            .sum()
    };
    let (truth_global, truth_land) = (total(&truth_p_annual, false), total(&truth_p_annual, true));
    let mut precipitation_error = Vec::new();
    let (mut parent_p, mut conserving_p) = (Vec::new(), Vec::new());
    let mut spreads = Vec::new();
    for k in 0..3 {
        let (name, _) = spread(k);
        let down: Vec<Vec<f64>> = coarse_p
            .iter()
            .map(|coarse| {
                let mut fine = vec![0.0; nf];
                downscale::spread(map, spread(k).1, coarse, &mut fine);
                fine
            })
            .collect();
        let down_annual = annual(&down);
        let (mut sums, mut absolute) = (Sums::default(), 0.0);
        let mut monthly = [Sums::default(); MONTHS];
        for f in (0..nf).filter(|&f| land[f]) {
            let e = down_annual[f] - truth_p_annual[f];
            sums.add(areas[f], e);
            absolute += areas[f] * e.abs();
            for m in 0..MONTHS {
                monthly[m].add(areas[f], down[m][f] - truth.precipitation[m][f]);
            }
        }
        if name == "conserving" {
            precipitation_error = (0..nf)
                .map(|f| {
                    if land[f] {
                        down_annual[f] - truth_p_annual[f]
                    } else {
                        f64::NAN
                    }
                })
                .collect();
        }
        spreads.push(SpreadErrors {
            name,
            annual: sums.error(),
            annual_mae: absolute / land_area,
            monthly_rms: monthly.iter().map(|s| s.error().rms).sum::<f64>() / MONTHS as f64,
            global_total: total(&down_annual, false) / truth_global - 1.0,
            land_total: total(&down_annual, true) / truth_land - 1.0,
        });
        match name {
            "parent" => parent_p = down,
            "conserving" => conserving_p = down,
            _ => {}
        }
    }
    let land_mean = truth_land / land_area;
    let rain_spread = ((0..nf)
        .filter(|&f| land[f])
        .map(|f| areas[f] * (truth_p_annual[f] - land_mean).powi(2))
        .sum::<f64>()
        / land_area)
        .sqrt();

    let koppen = assess_koppen(
        &land,
        areas,
        (latitude, longitude),
        truth,
        [
            (
                format!("rate {lapse_rate:.2} K/km, conserving rain (the ceiling)"),
                &returned_t[..],
                &conserving_p[..],
            ),
            (
                "rate 0, conserving rain".to_owned(),
                &plain[..],
                &conserving_p[..],
            ),
            (
                format!("rate {lapse_rate:.2} K/km, parent rain"),
                &returned_t[..],
                &parent_p[..],
            ),
        ],
    );

    Assessment {
        koppen,
        land_share: land_area / total_area,
        land_cells: land.iter().filter(|&&l| l).count(),
        rates,
        fits,
        spreads,
        rain_spread,
        maps: AnnualMaps {
            temperature: truth_t_annual,
            precipitation: truth_p_annual,
            temperature_error,
            precipitation_error,
        },
    }
}

/// Days of each calendar month, January first, in a 365-day year.
const CALENDAR_DAYS: [f64; MONTHS] = [
    31.0, 28.0, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0,
];
/// 0 °C (K).
const KELVIN: f64 = 273.15;
/// The calendar month that starts Peel et al.'s summer half (April, as
/// their AMJJAS) and the model month that starts it (the March equinox).
const CALENDAR_HALF: usize = 3;
const MODEL_HALF: usize = 0;
/// Peel, Finlayson & McMahon (2007), shares of the land area on their
/// station-based map: the two largest classes (abstract) and the five
/// groups (§4). Reported beside ERA5's, never asserted.
const PEEL_CLASSES: [(Koppen, f64); 2] = [(Koppen::BWh, 0.142), (Koppen::Aw, 0.115)];
const PEEL_GROUPS: [f64; 5] = [0.190, 0.302, 0.134, 0.246, 0.128];
/// Disagreeing class pairs printed in the summary.
const PAIRS: usize = 5;
/// Earth's radius (km), for the tables' cell areas.
const EARTH_RADIUS_KM: f64 = 6371.0;
/// The class maps: file name, which classes, stamp.
const CLASS_MAPS: [(&str, Classes, &str); 2] = [
    ("koppen_observed", Classes::Model, "ERA5, MODEL MONTHS"),
    (
        "koppen_returned",
        Classes::Returned,
        "RETURNED FROM THE CLIMATE GRID",
    ),
];
/// The per-cell tables: file name, which classes, whose annual values.
const TABLES: [(&str, Classes, Classes); 3] = [
    ("land_climate.csv", Classes::Model, Classes::Model),
    (
        "land_climate_calendar.csv",
        Classes::Calendar,
        Classes::Model,
    ),
    (
        "land_climate_returned.csv",
        Classes::Returned,
        Classes::Returned,
    ),
];

/// One of the three sets of classes (and, for the model months and the
/// returned climate, of annual values).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Classes {
    /// The truth by the model's months.
    Model,
    /// The truth by the calendar months.
    Calendar,
    /// The climate returned from the climate grid (the ceiling's).
    Returned,
}

/// How far two sets of classes agree, as shares of the land area.
#[derive(Clone, Debug)]
pub struct Agreement {
    /// What was classified.
    pub name: String,
    /// What it is compared with.
    pub reference: &'static str,
    /// The share of the land on which the classes are the same.
    pub same_class: f64,
    /// The share on which their first letters ([`koppen::Group`]) are.
    pub same_group: f64,
}

/// A climate's annual values on the terrain grid, one per cell, from its
/// twelve model months.
#[derive(Clone, Debug)]
pub struct AnnualValues {
    /// Mean temperature (K).
    pub temperature_k: Vec<f64>,
    /// The warmest month's (K).
    pub warmest_month_k: Vec<f64>,
    /// The coldest month's (K).
    pub coldest_month_k: Vec<f64>,
    /// Mean precipitation (mm/day).
    pub precipitation_mm_day: Vec<f64>,
}

impl AnnualValues {
    /// The annual values of twelve months of `temperature` (K) and
    /// `precipitation` (mm/day).
    fn of(temperature: &[Vec<f64>], precipitation: &[Vec<f64>]) -> Self {
        let n = temperature[0].len();
        let t = |f: usize| months_of(temperature, f);
        AnnualValues {
            temperature_k: annual(temperature),
            warmest_month_k: (0..n)
                .map(|f| t(f).into_iter().fold(f64::NEG_INFINITY, f64::max))
                .collect(),
            coldest_month_k: (0..n)
                .map(|f| t(f).into_iter().fold(f64::INFINITY, f64::min))
                .collect(),
            precipitation_mm_day: annual(precipitation),
        }
    }
}

/// The terrain cells' climates, for the class maps and the per-cell tables:
/// every array is one value per terrain cell; classes are
/// [`Koppen::index`], 0 at sea.
#[derive(Clone, Debug)]
pub struct LandClimate {
    /// Latitude (degrees).
    pub latitude: Vec<f64>,
    /// Longitude (degrees).
    pub longitude: Vec<f64>,
    /// Area (unit sphere).
    pub area: Vec<f64>,
    /// Height (m), ERA5's: the truth's and the returned temperature's.
    pub height: Vec<f64>,
    /// The truth's class from the model's months.
    pub model_class: Vec<u8>,
    /// The truth's class from the calendar months.
    pub calendar_class: Vec<u8>,
    /// The class of the climate returned from the climate grid (temperature
    /// at the fixed rate, conserving rain).
    pub returned_class: Vec<u8>,
    /// The truth's annual values, model months.
    pub truth: AnnualValues,
    /// The returned climate's.
    pub returned: AnnualValues,
}

/// The Köppen–Geiger classes of the truth and of the returned climates.
#[derive(Clone, Debug)]
pub struct KoppenAssessment {
    /// The calendar months' classes against the model months' (O-94).
    pub calendar: Agreement,
    /// Every pair of differing classes (model months, calendar months) with
    /// its share of the land, largest first.
    pub disagreements: Vec<(Koppen, Koppen, f64)>,
    /// Each returned climate against the model months' classes, the
    /// ceiling first.
    pub returns: Vec<Agreement>,
    /// Each class's share of the land, in [`Koppen::ALL`]'s order: model
    /// months, calendar months, the returned climate (the ceiling's).
    pub shares: Vec<[f64; 3]>,
    /// Per cell.
    pub cells: LandClimate,
}

impl KoppenAssessment {
    /// The classes of `which`.
    fn classes(&self, which: Classes) -> &[u8] {
        match which {
            Classes::Model => &self.cells.model_class,
            Classes::Calendar => &self.cells.calendar_class,
            Classes::Returned => &self.cells.returned_class,
        }
    }

    /// The annual values of `which` (the calendar months have none of
    /// their own: the model months').
    fn values(&self, which: Classes) -> &AnnualValues {
        match which {
            Classes::Model | Classes::Calendar => &self.cells.truth,
            Classes::Returned => &self.cells.returned,
        }
    }

    /// A `land_climate.csv` of the land cells: the classes of `classes` and
    /// the annual values of `values`, in `fms-climate run`'s format.
    fn land_climate(&self, classes: Classes, values: Classes) -> Vec<u8> {
        let c = &self.cells;
        let cells: Vec<usize> = (0..c.model_class.len())
            .filter(|&f| c.model_class[f] != 0)
            .collect();
        let of = |v: &[f64]| -> Vec<f64> { cells.iter().map(|&f| v[f]).collect() };
        let class_of = self.classes(classes);
        let koppen: Vec<Koppen> = cells.iter().map(|&f| class(class_of[f])).collect();
        let r2 = EARTH_RADIUS_KM * EARTH_RADIUS_KM;
        let area: Vec<f64> = cells.iter().map(|&f| c.area[f] * r2).collect();
        let v = self.values(values);
        let mut out = Vec::new();
        write_land_climate(
            &mut out,
            &LandClimateColumns {
                cell: &cells,
                latitude_deg: &of(&c.latitude),
                longitude_deg: &of(&c.longitude),
                area_km2: &area,
                height_m: &of(&c.height),
                temperature_k: &of(&v.temperature_k),
                precipitation_mm_day: &of(&v.precipitation_mm_day),
                warmest_month_k: &of(&v.warmest_month_k),
                coldest_month_k: &of(&v.coldest_month_k),
                koppen: &koppen,
                biome: None,
            },
        )
        .expect("writing to memory does not fail");
        out
    }

    /// The per-cell tables, by file name.
    pub fn tables(&self) -> Vec<(&'static str, Vec<u8>)> {
        TABLES
            .iter()
            .map(|&(name, classes, values)| (name, self.land_climate(classes, values)))
            .collect()
    }

    /// The class maps on `grid` (the terrain grid), `width` wide: file name
    /// without `.png`, indexed pixels and height.
    pub fn maps(&self, grid: &Grid, width: usize) -> Vec<(&'static str, Vec<u8>, usize)> {
        CLASS_MAPS
            .iter()
            .map(|&(name, which, stamp)| {
                let (pixels, height) =
                    class_image(grid, self.classes(which), ClassMap::Koppen, width, stamp);
                (name, pixels, height)
            })
            .collect()
    }

    /// Each group's share of the land, A to E: model months, calendar
    /// months, returned.
    pub fn group_shares(&self) -> [[f64; 3]; 5] {
        let mut out = [[0.0; 3]; 5];
        for (class, share) in Koppen::ALL.iter().zip(&self.shares) {
            let g = usize::from(class.group().index());
            for k in 0..3 {
                out[g][k] += share[k];
            }
        }
        out
    }

    /// The share of the land in `class`: model months, calendar months,
    /// returned.
    pub fn share(&self, class: Koppen) -> [f64; 3] {
        self.shares[usize::from(class.index()) - 1]
    }
}

/// A climate returned from the climate grid: its name, then twelve model
/// months of temperature (K) and precipitation (mm/day) on the terrain grid.
type Returned<'a> = (String, &'a [Vec<f64>], &'a [Vec<f64>]);

/// Twelve months of cell `f` of `fields`.
fn months_of(fields: &[Vec<f64>], f: usize) -> [f64; MONTHS] {
    std::array::from_fn(|m| fields[m][f])
}

/// The class of each land cell (0 at sea) of `temperature` (K) and
/// `precipitation` (mm/day): the model's months (totals over twelfths of
/// Earth's year, halves from the equinox) or, if `calendar`, the calendar
/// months (totals over each month's days, halves from April).
fn classes(
    land: &[bool],
    temperature: &[Vec<f64>],
    precipitation: &[Vec<f64>],
    calendar: bool,
) -> Vec<u8> {
    (0..land.len())
        .into_par_iter()
        .map(|f| {
            if !land[f] {
                return 0;
            }
            let t = months_of(temperature, f).map(|k| k - KELVIN);
            let rate = months_of(precipitation, f);
            let (p, half) = if calendar {
                (
                    std::array::from_fn(|m| rate[m] * CALENDAR_DAYS[m]),
                    CALENDAR_HALF,
                )
            } else {
                (koppen::monthly_totals(&rate), MODEL_HALF)
            };
            koppen::classify(&t, &p, half).index()
        })
        .collect()
}

/// The class of index `k`.
fn class(k: u8) -> Koppen {
    Koppen::from_index(k).expect("a land cell has a class")
}

/// Shares of the land (cells with a class in `a`) where `a` and `b` have
/// the same class and the same group.
fn agree(areas: &[f64], a: &[u8], b: &[u8]) -> (f64, f64) {
    let (mut land, mut same, mut group) = (0.0, 0.0, 0.0);
    for f in (0..a.len()).filter(|&f| a[f] != 0) {
        land += areas[f];
        if a[f] == b[f] {
            same += areas[f];
        }
        if class(a[f]).group() == class(b[f]).group() {
            group += areas[f];
        }
    }
    (same / land, group / land)
}

/// The classes of `truth` two ways and of each returned climate
/// (`(name, temperature, precipitation)` on the terrain grid, model months).
fn assess_koppen(
    land: &[bool],
    areas: &[f64],
    (latitude, longitude): (&[f64], &[f64]),
    truth: &Truth,
    returns: [Returned<'_>; 3],
) -> KoppenAssessment {
    let model = classes(land, &truth.temperature, &truth.precipitation, false);
    let calendar = classes(
        land,
        &truth.calendar_temperature,
        &truth.calendar_precipitation,
        true,
    );
    let (same_class, same_group) = agree(areas, &model, &calendar);
    let land_area: f64 = (0..land.len()).filter(|&f| land[f]).map(|f| areas[f]).sum();
    let mut pairs = std::collections::BTreeMap::new();
    for f in (0..land.len()).filter(|&f| land[f] && model[f] != calendar[f]) {
        *pairs.entry((model[f], calendar[f])).or_insert(0.0) += areas[f] / land_area;
    }
    let mut disagreements: Vec<(Koppen, Koppen, f64)> = pairs
        .into_iter()
        .map(|((a, b), share)| (class(a), class(b), share))
        .collect();
    disagreements.sort_by(|a, b| b.2.total_cmp(&a.2));

    let mut agreements = Vec::new();
    let mut returned_class = Vec::new();
    let returned_values = AnnualValues::of(returns[0].1, returns[0].2);
    for (name, t, p) in returns {
        let returned = classes(land, t, p, false);
        let (same_class, same_group) = agree(areas, &model, &returned);
        agreements.push(Agreement {
            name,
            reference: "model months",
            same_class,
            same_group,
        });
        if returned_class.is_empty() {
            returned_class = returned;
        }
    }
    let mut shares = vec![[0.0; 3]; Koppen::ALL.len()];
    for f in (0..land.len()).filter(|&f| land[f]) {
        for (k, set) in [&model, &calendar, &returned_class].iter().enumerate() {
            shares[usize::from(set[f]) - 1][k] += areas[f] / land_area;
        }
    }
    let cells = LandClimate {
        latitude: latitude.to_vec(),
        longitude: longitude.to_vec(),
        area: areas.to_vec(),
        height: truth.height.clone(),
        model_class: model,
        calendar_class: calendar,
        returned_class,
        truth: AnnualValues::of(&truth.temperature, &truth.precipitation),
        returned: returned_values,
    };
    KoppenAssessment {
        calendar: Agreement {
            name: "calendar months".into(),
            reference: "model months",
            same_class,
            same_group,
        },
        disagreements,
        returns: agreements,
        shares,
        cells,
    }
}

impl Assessment {
    /// The report, as text.
    pub fn summary(&self) -> String {
        let mut s = String::new();
        let rate_names: Vec<String> = self
            .rates
            .iter()
            .map(|r| format!("{} {:.2}", r.name, r.k_per_km))
            .collect();
        let _ = writeln!(
            s,
            "Land (land share >= 0.5): {:.1}% of the sphere, {} terrain cells. Errors are downscaled \
             minus truth, area-weighted over land; months are the model's, M0 starting at the \
             March equinox.\n",
            100.0 * self.land_share,
            self.land_cells
        );

        let _ = writeln!(s, "Temperature over land (K), by lapse rate (K/km)");
        let _ = writeln!(
            s,
            "  {:<16} {:>10} {:>11} {:>11}   {:<26}",
            "rate", "annual RMS", "annual bias", "monthly RMS", "worst month (RMS, bias)"
        );
        for r in &self.rates {
            let all = &r.groups[0];
            let (m, worst) = all
                .months
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.rms.total_cmp(&b.1.rms))
                .expect("twelve months");
            let _ = writeln!(
                s,
                "  {:<16} {:>10.3} {:>+11.3} {:>11.3}   M{m} ({:.3}, {:+.3})",
                format!("{} {:.2}", r.name, r.k_per_km),
                all.annual.rms,
                all.annual.bias,
                all.monthly_rms,
                worst.rms,
                worst.bias
            );
        }
        let _ = writeln!(
            s,
            "\nBy group: annual RMS / bias (K), and [monthly RMS], at each rate"
        );
        let _ = writeln!(
            s,
            "  {:<14} {:>6}   {:<27}   {:<27}   {:<27}",
            "group", "land", rate_names[0], rate_names[1], rate_names[2]
        );
        for g in 0..self.rates[0].groups.len() {
            let group = &self.rates[0].groups[g];
            let _ = write!(s, "  {:<14} {:>5.1}%", group.name, 100.0 * group.land_share);
            for r in &self.rates {
                let e = &r.groups[g];
                let _ = write!(
                    s,
                    "   {:<27}",
                    format!(
                        "{:.3} / {:+.3} [{:.3}]",
                        e.annual.rms, e.annual.bias, e.monthly_rms
                    )
                );
            }
            let _ = writeln!(s);
        }
        let _ = writeln!(s, "\nBy month, all land: RMS / bias (K)");
        let _ = writeln!(
            s,
            "  {:<5} {:<20} {:<20} {:<20}",
            "month", rate_names[0], rate_names[1], rate_names[2]
        );
        for m in 0..MONTHS {
            let _ = write!(s, "  M{m:<4}");
            for r in &self.rates {
                let e = &r.groups[0].months[m];
                let _ = write!(s, " {:<20}", format!("{:.3} / {:+.3}", e.rms, e.bias));
            }
            let _ = writeln!(s);
        }

        let _ = writeln!(
            s,
            "\nBest-fit single lapse rate (K/km): the area-weighted least-squares slope through the \
             origin of (truth - interpolation) on (interpolated coarse height - own height), over land"
        );
        let month_fits: Vec<&Fit> = self.fits.iter().filter(|f| f.scope == "month").collect();
        let (low, high) = month_fits
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                (lo.min(f.k_per_km), hi.max(f.k_per_km))
            });
        let _ = writeln!(s, "  all months: {:.3}", self.fits[0].k_per_km);
        let _ = writeln!(
            s,
            "  by month (range {low:.2} to {high:.2}): {}",
            month_fits
                .iter()
                .map(|f| format!("{} {:.2}", f.name, f.k_per_km))
                .collect::<Vec<_>>()
                .join(", ")
        );
        let _ = writeln!(
            s,
            "  by band: {}",
            self.fits
                .iter()
                .filter(|f| f.scope == "band")
                .map(|f| format!("{} {:.2}", f.name, f.k_per_km))
                .collect::<Vec<_>>()
                .join(", ")
        );

        let _ = writeln!(s, "\nPrecipitation over land (mm/day), by spread");
        let _ = writeln!(
            s,
            "  {:<13} {:>10} {:>10} {:>11} {:>11} {:>11} {:>14}",
            "spread",
            "annual RMS",
            "annual MAE",
            "annual bias",
            "monthly RMS",
            "global total",
            "land total"
        );
        for p in &self.spreads {
            let _ = writeln!(
                s,
                "  {:<13} {:>10.3} {:>10.3} {:>+11.4} {:>11.3} {:>+11.2e} {:>+14.2e}",
                p.name,
                p.annual.rms,
                p.annual_mae,
                p.annual.bias,
                p.monthly_rms,
                p.global_total,
                p.land_total
            );
        }
        let _ = writeln!(
            s,
            "  (totals: downscaled over truth minus 1, area-weighted over every terrain cell and over \
             land; monthly RMS: the mean over months of each month's RMS)"
        );

        let _ = writeln!(s, "\nKnown limits measured");
        let (none, fixed, best) = (
            &self.rates[0].groups[0],
            &self.rates[1].groups[0],
            &self.rates[2].groups[0],
        );
        let removed = |a: f64, b: f64| 100.0 * (1.0 - b / a);
        let _ = writeln!(
            s,
            "  Lapse-rate correction: at {:.2} K/km the annual RMS over land goes from {:.3} to {:.3} K \
             ({:.1}% of the RMS, {:.1}% of the mean square removed), the monthly RMS from {:.3} to \
             {:.3} K ({:.1}%); the best-fit {:.2} K/km removes {:.1}% (annual) and {:.1}% (monthly).",
            self.rates[1].k_per_km,
            none.annual.rms,
            fixed.annual.rms,
            removed(none.annual.rms, fixed.annual.rms),
            removed(none.annual.rms.powi(2), fixed.annual.rms.powi(2)),
            none.monthly_rms,
            fixed.monthly_rms,
            removed(none.monthly_rms, fixed.monthly_rms),
            self.rates[2].k_per_km,
            removed(none.annual.rms, best.annual.rms),
            removed(none.monthly_rms, best.monthly_rms)
        );
        let (parent, conserving) = (&self.spreads[0], &self.spreads[2]);
        let _ = writeln!(
            s,
            "  Uniform-in-cell rain (parent): annual RMS {:.3} mm/day over land, the rain's variation \
             inside the climate cells; that is {:.1}% of the variance of the land's annual rain (its \
             standard deviation {:.3} mm/day). The conserving spread's RMS is {:.3} mm/day: it \
             recovers {:.1}% of the mean square that uniform rain loses.",
            parent.annual.rms,
            100.0 * (parent.annual.rms / self.rain_spread).powi(2),
            self.rain_spread,
            conserving.annual.rms,
            removed(parent.annual.rms.powi(2), conserving.annual.rms.powi(2))
        );
        s.push_str(&self.koppen_summary());
        s
    }

    /// The Köppen–Geiger part of the report.
    fn koppen_summary(&self) -> String {
        let k = &self.koppen;
        let pct = |x: f64| 100.0 * x;
        let mut s = String::new();
        let _ = writeln!(
            s,
            "\nKoppen-Geiger classes over land (Peel et al. 2007's criteria, fms_climatology::koppen)"
        );
        let _ = writeln!(
            s,
            "  Model months against calendar months (O-94): the truth classified from the model's months \
             (twelfths of the year from the March equinox, summer half from M0, totals over twelfths of \
             Earth's year) and from the calendar months (summer half April-September, totals over each \
             month's days); the share of land where the two agree."
        );
        let _ = writeln!(
            s,
            "    same class {:.2}%, same first letter {:.2}%",
            pct(k.calendar.same_class),
            pct(k.calendar.same_group)
        );
        let _ = writeln!(
            s,
            "    largest disagreements (model months -> calendar months, share of land): {}",
            k.disagreements
                .iter()
                .take(PAIRS)
                .map(|(a, b, x)| format!("{} -> {} {:.2}%", a.code(), b.code(), pct(*x)))
                .collect::<Vec<_>>()
                .join(", ")
        );
        let _ = writeln!(
            s,
            "  The climate grid's ceiling: the truth's model-month classes against those of the climate \
             averaged onto the climate grid and brought back; the first is the most a perfect model on \
             this climate grid could score, the others show what each part of the downscaling buys."
        );
        for a in &k.returns {
            let _ = writeln!(
                s,
                "    {:<46} same class {:>6.2}%, same first letter {:>6.2}%",
                a.name,
                pct(a.same_class),
                pct(a.same_group)
            );
        }
        let _ = writeln!(
            s,
            "  Group shares of the land (%): the truth by model months and by calendar months, the \
             ceiling's returned climate, and Peel et al. (2007, section 4, their station-based map; a \
             comparison, not a target)"
        );
        let _ = writeln!(
            s,
            "    {:<6} {:>7} {:>9} {:>9} {:>9}",
            "group", "model", "calendar", "returned", "Peel"
        );
        for (g, (shares, peel)) in koppen::Group::ALL
            .iter()
            .zip(k.group_shares().iter().zip(PEEL_GROUPS))
        {
            let _ = writeln!(
                s,
                "    {:<6} {:>7.2} {:>9.2} {:>9.2} {:>9.1}",
                g.code(),
                pct(shares[0]),
                pct(shares[1]),
                pct(shares[2]),
                pct(peel)
            );
        }
        let _ = writeln!(
            s,
            "  Peel et al. (2007, abstract): {}",
            PEEL_CLASSES
                .iter()
                .map(|(c, peel)| format!(
                    "{} {:.1}% of the land, ERA5 by calendar months {:.2}%",
                    c.code(),
                    pct(*peel),
                    pct(k.share(*c)[1])
                ))
                .collect::<Vec<_>>()
                .join("; ")
        );
        let _ = writeln!(
            s,
            "  Per-cell tables (one row per land terrain cell, fms-climate run's columns; areas with \
             Earth's radius, 6,371 km; heights ERA5's): land_climate.csv, the truth by model months, \
             the reference a model's run is scored against; land_climate_calendar.csv, the same but \
             for its koppen column, the calendar months' classes (its temperatures and precipitation \
             are the model months'); land_climate_returned.csv, the climate returned from the \
             climate grid (the ceiling's), its classes and its own annual temperature, extremes and \
             precipitation. Maps: koppen_observed.png (the truth by model months) and \
             koppen_returned.png (the returned climate)."
        );
        let _ = writeln!(
            s,
            "  Class shares of the land (%): model months / calendar months / returned"
        );
        for (c, x) in Koppen::ALL.iter().zip(&k.shares) {
            let _ = writeln!(
                s,
                "    {:<4} {:>6.2} {:>6.2} {:>6.2}  {}",
                c.code(),
                pct(x[0]),
                pct(x[1]),
                pct(x[2]),
                c.name()
            );
        }
        s
    }

    /// `koppen_shares.csv`: each class's share of the land.
    pub fn koppen_shares_csv(&self) -> String {
        let mut s = String::from("class,code,name,group,model_months,calendar_months,returned\n");
        for (c, x) in Koppen::ALL.iter().zip(&self.koppen.shares) {
            let _ = writeln!(
                s,
                "{},{},{},{},{:.6},{:.6},{:.6}",
                c.index(),
                c.code(),
                c.name(),
                c.group().code(),
                x[0],
                x[1],
                x[2]
            );
        }
        s
    }

    /// `koppen_agreement.csv`: the shares of the land where two sets of
    /// classes agree.
    pub fn koppen_agreement_csv(&self) -> String {
        let mut s = String::from("comparison,reference,same_class,same_group\n");
        for a in std::iter::once(&self.koppen.calendar).chain(&self.koppen.returns) {
            let _ = writeln!(
                s,
                "{},{},{:.6},{:.6}",
                a.name, a.reference, a.same_class, a.same_group
            );
        }
        s
    }

    /// `koppen_disagreements.csv`: every pair of differing classes, model
    /// months against calendar months, with its share of the land.
    pub fn koppen_disagreements_csv(&self) -> String {
        let mut s = String::from("model_months,calendar_months,land_area_share\n");
        for (a, b, x) in &self.koppen.disagreements {
            let _ = writeln!(s, "{},{},{:.6}", a.code(), b.code(), x);
        }
        s
    }

    /// `temperature.csv`: each rate, group and period (annual or a month).
    pub fn temperature_csv(&self) -> String {
        let mut s = String::from(
            "rate,rate_k_per_km,group_kind,group,land_area_share,period,rms_k,bias_k\n",
        );
        for r in &self.rates {
            for g in &r.groups {
                let mut row = |period: String, e: &Error| {
                    let _ = writeln!(
                        s,
                        "{},{:.4},{},{},{:.5},{period},{:.5},{:.5}",
                        r.name, r.k_per_km, g.kind, g.name, g.land_share, e.rms, e.bias
                    );
                };
                row("annual".into(), &g.annual);
                for (m, e) in g.months.iter().enumerate() {
                    row(format!("M{m}"), e);
                }
                row(
                    "monthly".into(),
                    &Error {
                        rms: g.monthly_rms,
                        bias: f64::NAN,
                    },
                );
            }
        }
        s
    }

    /// `lapse_rate_fit.csv`: the best-fit rate overall, by month and by band.
    pub fn fit_csv(&self) -> String {
        let mut s = String::from("scope,name,rate_k_per_km\n");
        for f in &self.fits {
            let _ = writeln!(s, "{},{},{:.4}", f.scope, f.name, f.k_per_km);
        }
        s
    }

    /// `precipitation.csv`: each spread.
    pub fn precipitation_csv(&self) -> String {
        let mut s = String::from(
            "spread,annual_rms_mm_day,annual_mae_mm_day,annual_bias_mm_day,monthly_rms_mm_day,\
             global_total_relative_error,land_total_relative_error\n",
        );
        for p in &self.spreads {
            let _ = writeln!(
                s,
                "{},{:.5},{:.5},{:.6},{:.5},{:.3e},{:.3e}",
                p.name,
                p.annual.rms,
                p.annual_mae,
                p.annual.bias,
                p.monthly_rms,
                p.global_total,
                p.land_total
            );
        }
        s
    }
}

/// Latitudes and longitudes (degrees) of `mesh`'s cell centres.
fn positions(mesh: &SphereMesh) -> (Vec<f64>, Vec<f64>) {
    mesh.cell_centers()
        .iter()
        .map(|&p| {
            let (lat, lon) = to_lat_lon(p);
            (lat.to_degrees(), lon.to_degrees())
        })
        .unzip()
}

/// `± the ERROR_QUANTILE` of `values`' finite magnitudes.
fn symmetric_range(values: &[f64]) -> (f64, f64) {
    let mut a: Vec<f64> = values
        .iter()
        .filter(|v| v.is_finite())
        .map(|v| v.abs())
        .collect();
    if a.is_empty() {
        return (-1.0, 1.0);
    }
    a.sort_by(f64::total_cmp);
    let k = ((a.len() - 1) as f64 * ERROR_QUANTILE).round() as usize;
    let r = a[k].max(1e-12);
    (-r, r)
}

/// A PNG of `values` on `raster`'s grid.
fn write_map(
    dir: &Path,
    name: &str,
    title: &str,
    raster: &CellRaster,
    values: &[f64],
    scale: ColorScale,
    range: (f64, f64),
) -> Result<(), String> {
    let colormap = Colormap::new(scale, range.0, range.1);
    let legend = Legend {
        title,
        subtitle: "ERA5 1991-2020",
    };
    let pixels = render(raster, values, &colormap, &legend, None);
    let path = dir.join(format!("{name}.png"));
    write_png(
        &path,
        raster.width,
        image_height(raster),
        &pixels,
        colormap.palette(),
    )
    .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!(
        "{name} [{} .. {}] -> {}",
        format_value(range.0),
        format_value(range.1),
        path.display()
    );
    Ok(())
}

/// Write `contents` to `dir/name`.
fn write_text(dir: &Path, name: &str, contents: &str) -> Result<(), String> {
    let path = dir.join(name);
    std::fs::write(&path, contents).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// The command: read the file, judge the operator, write the report and maps.
pub fn run(args: ObservedArgs) -> Result<(), String> {
    if !args.lapse_rate.is_finite() {
        return Err(format!("--lapse-rate {} is not a number", args.lapse_rate));
    }
    if args.climate_frequency == 0 || args.terrain_frequency < 2 * args.climate_frequency {
        return Err(format!(
            "the terrain grid's frequency ({}) must be at least twice the climate grid's ({})",
            args.terrain_frequency, args.climate_frequency
        ));
    }
    if let Some(n) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n.max(1))
            .build_global()
            .map_err(|e| format!("--threads: {e}"))?;
    }
    let dir = args.image.out_dir.join("observed");
    ensure_dir(&dir)?;
    let start = Instant::now();
    let bytes = std::fs::read(&args.observed)
        .map_err(|e| format!("--observed: cannot read {}: {e}", args.observed.display()))?;
    let file = parse(&bytes)
        .map_err(|e| format!("--observed: {} is refused: {e}", args.observed.display()))?;
    drop(bytes);
    let read = start.elapsed().as_secs_f64();

    let t = Instant::now();
    let terrain = Grid::new(args.terrain_frequency);
    let climate = Grid::new(args.climate_frequency);
    let map = TwoLevelMap::new(&climate.mesh, &terrain.mesh, &terrain.geometry.cell_areas);
    let grids = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let truth = file.on_cells(&terrain.mesh);
    let regrid = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let (latitude, longitude) = positions(&terrain.mesh);
    let assessment = assess(
        &map,
        &terrain.geometry.cell_areas,
        &latitude,
        &longitude,
        &truth,
        args.lapse_rate,
    );
    let assess_time = t.elapsed().as_secs_f64();

    let mut summary = String::new();
    let _ = writeln!(
        summary,
        "fms-climate observed: the downscaling operator on observed Earth\n\
         Truth: {} ({} x {}), the model's months, on the terrain grid (frequency {}, {} cells). \
         Coarse: its area mean on the climate grid (frequency {}, {} cells). Downscaled: the coarse \
         brought back by fms_climatology::downscale.\n\
         Times: read {read:.1} s, grids {grids:.1} s, file onto the terrain grid {regrid:.1} s, \
         assessment {assess_time:.1} s; {} threads.\n",
        args.observed.display(),
        file.nlat,
        file.nlon,
        args.terrain_frequency,
        terrain.mesh.n_cells(),
        args.climate_frequency,
        climate.mesh.n_cells(),
        rayon::current_num_threads()
    );
    summary.push_str(&assessment.summary());
    print!("{summary}");
    write_text(&dir, "summary.txt", &summary)?;
    write_text(&dir, "temperature.csv", &assessment.temperature_csv())?;
    write_text(&dir, "lapse_rate_fit.csv", &assessment.fit_csv())?;
    write_text(&dir, "precipitation.csv", &assessment.precipitation_csv())?;
    write_text(&dir, "koppen_shares.csv", &assessment.koppen_shares_csv())?;
    write_text(
        &dir,
        "koppen_agreement.csv",
        &assessment.koppen_agreement_csv(),
    )?;
    write_text(
        &dir,
        "koppen_disagreements.csv",
        &assessment.koppen_disagreements_csv(),
    )?;

    let raster = CellRaster::new(&terrain, args.image.width, args.image.smooth);
    let maps = &assessment.maps;
    let range = |v: &[f64]| crate::data_range(v);
    write_map(
        &dir,
        "observed_temperature",
        "OBSERVED TEMPERATURE, ANNUAL (K)",
        &raster,
        &maps.temperature,
        ColorScale::Temperature,
        range(&maps.temperature),
    )?;
    write_map(
        &dir,
        "observed_precipitation",
        "OBSERVED PRECIPITATION, ANNUAL (MM/DAY)",
        &raster,
        &maps.precipitation,
        ColorScale::Moisture,
        range(&maps.precipitation),
    )?;
    write_map(
        &dir,
        "temperature_error",
        &format!(
            "TEMPERATURE ERROR AT {:.2} K/KM, ANNUAL (K)",
            args.lapse_rate
        ),
        &raster,
        &maps.temperature_error,
        ColorScale::Diverging,
        symmetric_range(&maps.temperature_error),
    )?;
    write_map(
        &dir,
        "precipitation_error",
        "CONSERVING PRECIPITATION ERROR, ANNUAL (MM/DAY)",
        &raster,
        &maps.precipitation_error,
        ColorScale::Diverging,
        symmetric_range(&maps.precipitation_error),
    )?;
    for (name, bytes) in assessment.koppen.tables() {
        let path = dir.join(name);
        std::fs::write(&path, bytes)
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("{name} -> {}", path.display());
    }
    let palette = ClassMap::Koppen.palette();
    for (name, pixels, height) in assessment.koppen.maps(&terrain, args.image.width) {
        let path = dir.join(format!("{name}.png"));
        write_png(&path, args.image.width, height, &pixels, &palette)
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("{name} -> {}", path.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The arrays of a file of `nlat × nlon` points, each value `f(array,
    /// latitude, longitude)` in degrees, arrays in the file's order.
    fn arrays(nlat: usize, nlon: usize, f: impl Fn(usize, f64, f64) -> f64) -> Vec<f32> {
        (0..ARRAYS)
            .flat_map(|k| {
                let f = &f;
                (0..nlat).flat_map(move |j| {
                    let lat = -90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64;
                    (0..nlon).map(move |i| {
                        let lon = -180.0 + (i as f64 + 0.5) * 360.0 / nlon as f64;
                        f(k, lat, lon) as f32
                    })
                })
            })
            .collect()
    }

    /// A plain file: height 100 m, half land, 280 K and 2 mm/day.
    fn plain(k: usize, _: f64, _: f64) -> f64 {
        match k {
            0 => 100.0,
            1 => 0.5,
            k if ((k - 2) / MONTHS).is_multiple_of(2) => 280.0,
            _ => 2.0,
        }
    }

    #[test]
    fn a_good_file_reads_back() {
        let (nlat, nlon) = (4, 8);
        let values = arrays(nlat, nlon, |k, lat, lon| {
            plain(k, lat, lon) + k as f64 * 0.01
        });
        let read = parse(&encode(nlat, nlon, &values)).unwrap();
        let n = nlat * nlon;
        assert_eq!((read.nlat, read.nlon), (nlat, nlon));
        assert_eq!(read.height, values[..n]);
        assert_eq!(read.land_share, values[n..2 * n]);
        let block = MONTHS * n;
        let at = |b: usize| &values[2 * n + b * block..2 * n + (b + 1) * block];
        assert_eq!(read.calendar.temperature, at(0));
        assert_eq!(read.calendar.precipitation, at(1));
        assert_eq!(read.model.temperature, at(2));
        assert_eq!(read.model.precipitation, at(3));
    }

    #[test]
    fn bad_files_are_refused_with_the_reason() {
        let (nlat, nlon) = (4, 8);
        let values = arrays(nlat, nlon, plain);
        let good = encode(nlat, nlon, &values);
        let err = |bytes: &[u8]| parse(bytes).unwrap_err();
        assert!(err(b"").contains("header"));
        let mut magic = good.clone();
        magic[0] = b'X';
        assert!(err(&magic).contains("not an observed-climate file"));
        let mut version = good.clone();
        version[7] = b'2';
        assert!(err(&version).contains("version 2"));
        assert!(err(&encode(0, nlon, &[])).contains("number of latitudes"));
        assert!(err(&encode(nlat + 1, nlon, &values)).contains("bytes"));
        assert!(err(&good[..good.len() - 4]).contains("bytes"));
        let n = nlat * nlon;
        let mut nan = values.clone();
        nan[2 * n + 2 * MONTHS * n + 5] = f32::NAN;
        assert!(err(&encode(nlat, nlon, &nan)).contains("model-month temperature (month 0)"));
        assert!(err(&encode(nlat, nlon, &nan)).contains("not finite"));
        let mut infinite = values.clone();
        infinite[3] = f32::INFINITY;
        assert!(
            err(&encode(nlat, nlon, &infinite)).contains("height has a value that is not finite")
        );
        let mut celsius = values.clone();
        celsius[2 * n + 3 * n] = 15.0;
        assert!(err(&encode(nlat, nlon, &celsius)).contains("kelvin"));
        let mut dry = values.clone();
        dry[2 * n + 3 * MONTHS * n + n] = -0.1;
        assert!(err(&encode(nlat, nlon, &dry)).contains("model-month precipitation (month 1)"));
        let mut land = values.clone();
        land[n] = 1.5;
        assert!(err(&encode(nlat, nlon, &land)).contains("land share"));
    }

    /// The climate (frequency 8) and terrain (20) grids and their map.
    fn grids() -> (Grid, TwoLevelMap) {
        let terrain = Grid::new(20);
        let climate = Grid::new(8);
        let map = TwoLevelMap::new(&climate.mesh, &terrain.mesh, &terrain.geometry.cell_areas);
        (terrain, map)
    }

    /// Height of the synthetic world (m): hills up to 3 km on half the globe.
    fn height(lat: f64, lon: f64) -> f64 {
        let (lat, lon) = (lat.to_radians(), lon.to_radians());
        let hills = fms_math::sin(3.0 * lat) * fms_math::cos(4.0 * lon)
            + 0.5 * fms_math::cos(7.0 * lon + lat);
        (1500.0 + 1000.0 * hills).max(0.0) * f64::from(u8::from(fms_math::cos(lon) > -0.2))
    }

    /// Assess a synthetic world whose array `k` is `f(k, lat, lon)`.
    fn synthetic(lapse_rate: f64, f: impl Fn(usize, f64, f64) -> f64) -> Assessment {
        let (nlat, nlon) = (90, 180);
        let file = parse(&encode(nlat, nlon, &arrays(nlat, nlon, f))).unwrap();
        let (terrain, map) = grids();
        let truth = file.on_cells(&terrain.mesh);
        let (latitude, longitude) = positions(&terrain.mesh);
        assess(
            &map,
            &terrain.geometry.cell_areas,
            &latitude,
            &longitude,
            &truth,
            lapse_rate,
        )
    }

    /// Land on the eastern half (where the hills are).
    fn land(lon: f64) -> f64 {
        f64::from(u8::from(fms_math::cos(lon.to_radians()) > 0.0))
    }

    #[test]
    fn a_temperature_on_one_lapse_rate_comes_back_at_that_rate() {
        // T = T0(month) − Γ·height everywhere, Γ = 6.5 K/km.
        let gamma = 6.5e-3;
        let a = synthetic(6.5, |k, lat, lon| match k {
            0 => height(lat, lon),
            1 => land(lon),
            k if (2..2 + 2 * MONTHS).contains(&k) => plain(k, lat, lon),
            k if k < 2 + 3 * MONTHS => {
                270.0 + (k - 2 - 2 * MONTHS) as f64 - gamma * height(lat, lon)
            }
            _ => 2.0,
        });
        let (none, fixed, best) = (&a.rates[0], &a.rates[1], &a.rates[2]);
        println!(
            "rms at 0: {:.3e}, at 6.5: {:.3e}, best fit {:.6} K/km, its rms {:.3e}",
            none.groups[0].annual.rms,
            fixed.groups[0].annual.rms,
            best.k_per_km,
            best.groups[0].annual.rms
        );
        assert!(
            none.groups[0].annual.rms > 0.1,
            "{}",
            none.groups[0].annual.rms
        );
        for g in &fixed.groups {
            if g.land_share > 0.0 {
                assert!(g.monthly_rms < 1e-4, "{}: {}", g.name, g.monthly_rms);
                assert!(g.annual.bias.abs() < 1e-4, "{}: {}", g.name, g.annual.bias);
            }
        }
        assert!((best.k_per_km - 6.5).abs() < 1e-4, "{}", best.k_per_km);
        for f in &a.fits {
            if f.k_per_km.is_finite() {
                assert!(
                    (f.k_per_km - 6.5).abs() < 1e-3,
                    "{}: {}",
                    f.name,
                    f.k_per_km
                );
            }
        }
    }

    #[test]
    fn uniform_rain_comes_back_by_every_spread() {
        let a = synthetic(6.5, |k, lat, lon| match k {
            0 => height(lat, lon),
            1 => land(lon),
            k if (k - 2) / MONTHS % 2 == 1 => 3.0,
            k => plain(k, lat, lon),
        });
        for p in &a.spreads {
            println!(
                "{}: rms {:.3e}, global {:.3e}",
                p.name, p.annual.rms, p.global_total
            );
            // Measured: 3e-16 mm/day and 0.
            assert!(p.annual.rms < 1e-12, "{}: {}", p.name, p.annual.rms);
            assert!(p.monthly_rms < 1e-12, "{}: {}", p.name, p.monthly_rms);
            assert!(
                p.global_total.abs() < 1e-12,
                "{}: {}",
                p.name,
                p.global_total
            );
        }
    }

    #[test]
    fn the_conserving_spread_keeps_the_global_total() {
        let a = synthetic(6.5, |k, lat, lon| match k {
            0 => height(lat, lon),
            1 => land(lon),
            k if (2..2 + 3 * MONTHS).contains(&k) => plain(k, lat, lon),
            k => {
                let (la, lo) = (lat.to_radians(), lon.to_radians());
                let m = (k - 2 - 3 * MONTHS) as f64;
                (3.0 + 2.5 * fms_math::sin(2.0 * la + 0.3 * m) * fms_math::cos(3.0 * lo)).max(0.0)
            }
        });
        let conserving = &a.spreads[2];
        println!(
            "conserving: global {:.3e}, land {:.3e}; parent global {:.3e}; interpolated global {:.3e}",
            conserving.global_total,
            conserving.land_total,
            a.spreads[0].global_total,
            a.spreads[1].global_total
        );
        assert!(
            conserving.global_total.abs() < 1e-12,
            "{}",
            conserving.global_total
        );
        assert!(
            a.spreads[0].global_total.abs() < 1e-12,
            "{}",
            a.spreads[0].global_total
        );
        assert!(conserving.annual.rms > 0.0);
    }

    /// One terrain cell's climate in a directly given truth: height (m),
    /// land share, twelve temperatures (K) and rates (mm/day), the same for
    /// both sets of months.
    type CellClimate = (f64, f64, [f64; MONTHS], [f64; MONTHS]);

    /// Assess a truth given directly on the terrain cells by `f(lat, lon)`
    /// (degrees).
    fn direct(lapse_rate: f64, f: impl Fn(f64, f64) -> CellClimate) -> Assessment {
        let (terrain, map) = grids();
        let (latitude, longitude) = positions(&terrain.mesh);
        let cells: Vec<CellClimate> = latitude
            .iter()
            .zip(&longitude)
            .map(|(&lat, &lon)| f(lat, lon))
            .collect();
        let months = |k: usize| -> Vec<Vec<f64>> {
            (0..MONTHS)
                .map(|m| {
                    cells
                        .iter()
                        .map(|c| if k == 0 { c.2[m] } else { c.3[m] })
                        .collect()
                })
                .collect()
        };
        let truth = Truth {
            height: cells.iter().map(|c| c.0).collect(),
            land_share: cells.iter().map(|c| c.1).collect(),
            temperature: months(0),
            precipitation: months(1),
            calendar_temperature: months(0),
            calendar_precipitation: months(1),
        };
        assess(
            &map,
            &terrain.geometry.cell_areas,
            &latitude,
            &longitude,
            &truth,
            lapse_rate,
        )
    }

    /// The number of different classes among the land cells.
    fn distinct(classes: &[u8]) -> usize {
        let set: std::collections::BTreeSet<u8> =
            classes.iter().copied().filter(|&c| c != 0).collect();
        set.len()
    }

    #[test]
    fn calendar_and_model_months_holding_the_same_year_give_the_same_classes() {
        // Calendar month m and model month s = m − 3 (mod 12) hold the same
        // temperature and the same total: the model's halves from the
        // equinox are then the calendar's April and October halves.
        let temperature = |m: usize, lat: f64, lon: f64| -> f64 {
            let peak = if lat >= 0.0 { 6.5 } else { 0.5 };
            let phase = std::f64::consts::TAU * (m as f64 - peak) / MONTHS as f64;
            273.15 + 28.0 - 0.5 * lat.abs()
                + 3.0 * fms_math::sin(lon.to_radians())
                + 0.35 * lat.abs() * fms_math::cos(phase)
        };
        let total = |m: usize, lat: f64, lon: f64| -> f64 {
            let peak = if lat >= 0.0 { 6.5 } else { 0.5 } + 3.0 * fms_math::cos(lon.to_radians());
            let phase = std::f64::consts::TAU * (m as f64 - peak) / MONTHS as f64;
            let wet = fms_math::cos(lat.to_radians()).powi(2)
                * (1.0 + fms_math::cos(2.0 * lon.to_radians()))
                / 2.0;
            (5.0 + 220.0 * wet) * (1.0 + 0.9 * fms_math::cos(phase))
        };
        let a = synthetic(6.5, |k, lat, lon| {
            let (block, m) = ((k.max(2) - 2) / MONTHS, (k.max(2) - 2) % MONTHS);
            let calendar_month = (m + 3) % MONTHS;
            match (k, block) {
                (0, _) => 0.0,
                (1, _) => 1.0,
                (_, 0) => temperature(m, lat, lon),
                (_, 1) => total(m, lat, lon) / CALENDAR_DAYS[m],
                (_, 2) => temperature(calendar_month, lat, lon),
                _ => total(calendar_month, lat, lon) / koppen::EARTH_MONTH_DAYS,
            }
        });
        let k = &a.koppen;
        println!(
            "{} classes; same class {}, same group {}",
            distinct(&k.cells.model_class),
            k.calendar.same_class,
            k.calendar.same_group
        );
        assert!(distinct(&k.cells.model_class) >= 5);
        assert_eq!(k.cells.model_class, k.cells.calendar_class);
        assert_eq!((k.calendar.same_class, k.calendar.same_group), (1.0, 1.0));
        assert!(k.disagreements.is_empty());
    }

    #[test]
    fn a_climate_uniform_across_whole_stencils_has_a_ceiling_of_one() {
        // Three climates in latitude zones split at ±40°, land only well
        // inside them (|lat| < 15° and > 65°), so that every climate cell a
        // land cell's return reads, and its parent's children's, lies in
        // one zone.
        let a = direct(6.5, |lat, _| {
            let (t, p): ([f64; MONTHS], [f64; MONTHS]) = if lat.abs() < 40.0 {
                (
                    std::array::from_fn(|m| 299.3 + 0.7 * fms_math::cos(m as f64)),
                    [7.3; MONTHS],
                )
            } else if lat > 0.0 {
                (
                    std::array::from_fn(|m| {
                        271.1 + 17.3 * fms_math::sin(std::f64::consts::TAU * m as f64 / 12.0)
                    }),
                    [2.1; MONTHS],
                )
            } else {
                ([241.7; MONTHS], [0.3; MONTHS])
            };
            let land = f64::from(u8::from(lat.abs() < 15.0 || lat.abs() > 65.0));
            (250.0, land, t, p)
        });
        let k = &a.koppen;
        println!(
            "{} classes; {:?}",
            distinct(&k.cells.model_class),
            k.returns
                .iter()
                .map(|r| (r.same_class, r.same_group))
                .collect::<Vec<_>>()
        );
        assert_eq!(distinct(&k.cells.model_class), 3);
        for r in &k.returns {
            assert_eq!((r.same_class, r.same_group), (1.0, 1.0), "{}", r.name);
        }
    }

    #[test]
    fn a_climate_differing_only_by_height_has_a_ceiling_of_one_at_its_lapse_rate() {
        // T = T0(month) − Γ·height with Γ = 6.5 K/km, sea-level coldest
        // month 22 °C and warmest 30 °C, so that the hills cross the A/C and
        // a/b/c thresholds; rain uniform.
        let a = direct(6.5, |lat, lon| {
            let h = height(lat, lon);
            let t = std::array::from_fn(|m| {
                273.15 + 26.0 + 4.0 * fms_math::cos(std::f64::consts::TAU * m as f64 / 12.0)
                    - 6.5e-3 * h
            });
            (h, 1.0, t, [5.0; MONTHS])
        });
        let k = &a.koppen;
        println!(
            "{} classes; {:?}",
            distinct(&k.cells.model_class),
            k.returns
                .iter()
                .map(|r| (r.name.as_str(), r.same_class, r.same_group))
                .collect::<Vec<_>>()
        );
        assert!(distinct(&k.cells.model_class) >= 3);
        let (ceiling, flat, parent) = (&k.returns[0], &k.returns[1], &k.returns[2]);
        assert_eq!((ceiling.same_class, ceiling.same_group), (1.0, 1.0));
        assert_eq!((parent.same_class, parent.same_group), (1.0, 1.0));
        assert!(flat.same_class < 1.0, "{}", flat.same_class);
    }

    #[test]
    fn the_tables_hold_every_land_cell_and_the_maps_draw_narrow() {
        let (nlat, nlon) = (90, 180);
        let values = arrays(nlat, nlon, |k, lat, lon| match k {
            0 => height(lat, lon),
            1 => land(lon),
            k if ((k - 2) / MONTHS).is_multiple_of(2) => {
                let m = (k - 2) % MONTHS;
                273.15 + 25.0 - 0.6 * lat.abs()
                    + 0.3 * lat * fms_math::cos(std::f64::consts::TAU * m as f64 / 12.0)
                    - 6.5e-3 * height(lat, lon)
            }
            _ => 0.2 + 6.0 * fms_math::cos(lat.to_radians()).powi(4),
        });
        let file = parse(&encode(nlat, nlon, &values)).unwrap();
        let (terrain, map) = grids();
        let truth = file.on_cells(&terrain.mesh);
        let (latitude, longitude) = positions(&terrain.mesh);
        let a = assess(
            &map,
            &terrain.geometry.cell_areas,
            &latitude,
            &longitude,
            &truth,
            6.5,
        );
        let codes: std::collections::BTreeSet<&str> =
            Koppen::ALL.iter().map(|k| k.code()).collect();
        let tables = a.koppen.tables();
        assert_eq!(tables.len(), 3);
        for (name, bytes) in &tables {
            let text = std::str::from_utf8(bytes).unwrap();
            let mut lines = text.lines();
            let header: Vec<&str> = lines.next().unwrap().split(',').collect();
            assert_eq!(
                header.join(","),
                crate::climate_products::LAND_CLIMATE_HEADER,
                "{name}"
            );
            let column = |c: &str| header.iter().position(|h| *h == c).unwrap();
            let (cell, koppen, area) = (column("cell"), column("koppen"), column("area_km2"));
            let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
            assert_eq!(rows.len(), a.land_cells, "{name}");
            let mut seen = std::collections::BTreeSet::new();
            let mut total = 0.0;
            for row in &rows {
                assert_eq!(row.len(), header.len(), "{name}");
                assert!(codes.contains(row[koppen]), "{name}: {}", row[koppen]);
                let f: usize = row[cell].parse().unwrap();
                assert!(truth.land_share[f] >= LAND && seen.insert(f), "{name}: {f}");
                total += row[area].parse::<f64>().unwrap();
            }
            let land_km2 = a.land_share * 4.0 * std::f64::consts::PI * EARTH_RADIUS_KM.powi(2);
            assert!(
                (total / land_km2 - 1.0).abs() < 1e-5,
                "{name}: {total} {land_km2}"
            );
        }
        for width in [2, 16, 40, 200] {
            for (name, pixels, height) in a.koppen.maps(&terrain, width) {
                assert_eq!(pixels.len(), width * height, "{name} at {width}");
            }
        }
    }

    #[test]
    fn groups_and_bands_are_where_they_say() {
        assert_eq!(band(75.0), 0);
        assert_eq!(band(45.0), 1);
        assert_eq!(band(0.0), 2);
        assert_eq!(band(-10.0), 3);
        assert_eq!(band(-30.0), 4);
        assert_eq!(band(-60.0), 5);
        assert_eq!(height_class(-99.0), 0);
        assert_eq!(height_class(100.0), 1);
        assert_eq!(height_class(-500.0), 2);
        assert_eq!(group_name(GROUPS - 1), ("coast", "interior"));
        assert_eq!(group_name(1 + BANDS.len()), ("height", "dh <100 m"));
    }
}
