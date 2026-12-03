//! The diagnostic outputs of `fms-climate run` for the tuning pass, and the
//! eddy fluxes it shares with `fms-climate held-suarez`: the dynamics'
//! cell fields (surface and sea-level pressure, each layer's temperature,
//! winds and humidity), `global_means.csv`, `heating_zonal.csv`,
//! `eddy_fluxes.csv`, `monthly_cells.csv` and the summary's extra line.

use std::fmt::Write as _;
use std::path::Path;

use fms_atmos::eddies::{EddyRow, LayerSample};
use fms_atmos::{CellField, LayerHeating, LayeredModel, LayeredState, Levels, layer_name};
use fms_climatology::monthly::MonthlyNormals;
use fms_grid::{LatitudeBands, MeshGeometry};

/// Lapse rate of the reduction to sea level (K m⁻¹).
pub const SEA_LEVEL_LAPSE_RATE: f64 = 6.5e-3;

/// The cell fields this module adds to the final-year files after the
/// physics' own, in order, for a model of `layers` layers: the physics'
/// diagnostics ([`fms_atmos::ColumnPhysics`]'s cell fields) and the
/// dynamics' ([`dynamics_fields`]).
pub fn new_names(layers: usize) -> Vec<&'static str> {
    let mut names = vec![
        "atm.sea_level_pressure",
        "atm.wind_10m_east",
        "atm.wind_10m_north",
        "atm.surface_wind",
        "atm.surface_stress_north",
        "rad.clear_outgoing_longwave",
        "rad.clear_absorbed_shortwave",
        "rad.surface_downward_longwave",
        "rad.clear_surface_downward_longwave",
        "rad.surface_downward_shortwave",
        "rad.surface_upward_longwave",
        "atm.surface_net_heat",
        "atm.large_scale_precipitation",
        "dyn.surface_pressure",
    ];
    for prefix in [
        "dyn.temperature",
        "dyn.wind_east",
        "dyn.wind_north",
        "atm.specific_humidity",
        "atm.relative_humidity",
    ] {
        names.extend((1..=layers).map(|k| layer_name(prefix, k)));
    }
    names
}

/// The fields of `monthly_cells.csv`, in order.
pub const MONTHLY_CELLS: [&str; 21] = [
    "rad.surface_temperature",
    "atm.surface_air_temperature",
    "atm.precipitation",
    "atm.convective_precipitation",
    "atm.evaporation",
    "atm.sea_level_pressure",
    "atm.wind_10m_east",
    "atm.wind_10m_north",
    "atm.surface_stress_east",
    "atm.surface_stress_north",
    "atm.cloud_cover",
    "rad.outgoing_longwave",
    "rad.absorbed_shortwave",
    "rad.clear_outgoing_longwave",
    "rad.clear_absorbed_shortwave",
    "rad.shortwave_cloud_effect",
    "rad.longwave_cloud_effect",
    "atm.surface_net_heat",
    "land.snow",
    "land.soil_water",
    "ocean.ice_fraction",
];

/// Surface pressure `ps` (Pa) reduced to sea level from height `z` (m)
/// with surface air temperature `t` (K): `ps (1 + Γ z / T)^(g / (R Γ))`,
/// with Γ [`SEA_LEVEL_LAPSE_RATE`].
pub fn sea_level_pressure(ps: f64, z: f64, t: f64, gravity: f64, gas_constant: f64) -> f64 {
    let lapse = SEA_LEVEL_LAPSE_RATE;
    ps * fms_math::pow(1.0 + lapse * z / t, gravity / (gas_constant * lapse))
}

/// The dynamics' cell fields of `state` (whose layers are `sample`), with
/// the sea-level pressure from the `physics` field
/// `atm.surface_air_temperature` and the height of the terrain the
/// atmosphere sees.
pub fn dynamics_fields(
    model: &LayeredModel,
    sample: &LayerSample,
    state: &LayeredState,
    physics: &[CellField],
) -> Vec<CellField> {
    let field = |name, description, units, values| CellField {
        name,
        description,
        units,
        values,
    };
    let (g, r) = (model.gravity(), model.gas().gas_constant);
    let air = &physics
        .iter()
        .find(|f| f.name == "atm.surface_air_temperature")
        .expect("the physics reports its surface air temperature")
        .values;
    let phi = model.surface_geopotential();
    let mut fields = vec![
        field(
            "atm.sea_level_pressure",
            "Surface pressure reduced to sea level along 6.5 K/km from the surface air temperature",
            "hPa",
            (0..state.ps.len())
                .map(|i| sea_level_pressure(state.ps[i], phi[i] / g, air[i], g, r) / 100.0)
                .collect(),
        ),
        field(
            "dyn.surface_pressure",
            "Surface pressure",
            "Pa",
            state.ps.clone(),
        ),
    ];
    let layers = [
        (
            "dyn.temperature",
            "Layer temperature",
            "K",
            &sample.temperature,
        ),
        (
            "dyn.wind_east",
            "Eastward wind at the cell centre (Perot)",
            "m s-1",
            &sample.east,
        ),
        (
            "dyn.wind_north",
            "Northward wind at the cell centre (Perot)",
            "m s-1",
            &sample.north,
        ),
        (
            "atm.specific_humidity",
            "Layer specific humidity",
            "kg kg-1",
            &sample.humidity,
        ),
    ];
    for (prefix, description, units, values) in layers {
        for (k, v) in values.iter().enumerate() {
            fields.push(field(
                layer_name(prefix, k + 1),
                description,
                units,
                v.clone(),
            ));
        }
    }
    fields
}

/// The midpoint in σ of each layer.
fn sigma_mid(levels: &Levels) -> Vec<f64> {
    (0..levels.count())
        .map(|k| {
            let (top, bottom) = levels.bounds(k);
            0.5 * (top + bottom)
        })
        .collect()
}

/// `v` with 7 significant digits, trailing zeros dropped.
pub fn significant(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let exponent = fms_math::log10(v.abs()).floor() as i32;
    if (-4..7).contains(&exponent) {
        let s = format!("{:.*}", (6 - exponent) as usize, v);
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    } else {
        format!("{v:.6e}")
    }
}

/// The area-weighted means of `values` over the globe, over land (weighted
/// by `land` fraction) and over sea (by its complement); `None` where there
/// is no land or no sea.
pub fn global_land_sea(areas: &[f64], land: &[f64], values: &[f64]) -> [Option<f64>; 3] {
    let (mut sums, mut weights) = ([0.0; 3], [0.0; 3]);
    for ((&a, &f), &v) in areas.iter().zip(land).zip(values) {
        for (j, w) in [a, a * f, a * (1.0 - f)].into_iter().enumerate() {
            sums[j] += w * v;
            weights[j] += w;
        }
    }
    std::array::from_fn(|j| (weights[j] > 0.0).then(|| sums[j] / weights[j]))
}

/// Writes `global_means.csv`: `field,units,global,land,sea` for each of
/// the `names` with its `units` and final-year mean per cell `means`.
pub fn write_global_means(
    path: &Path,
    names: &[&str],
    units: &[&str],
    means: &[Vec<f64>],
    geometry: &MeshGeometry,
    land: &[f64],
) -> Result<(), String> {
    let mut csv = String::from("field,units,global,land,sea\n");
    for ((name, units), mean) in names.iter().zip(units).zip(means) {
        let _ = write!(csv, "{name},{units}");
        for v in global_land_sea(&geometry.cell_areas, land, mean) {
            match v {
                Some(v) => {
                    let _ = write!(csv, ",{}", significant(v));
                }
                None => csv.push(','),
            }
        }
        csv.push('\n');
    }
    std::fs::write(path, csv).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// Sums of [`LayerHeating`] samples.
#[derive(Default)]
pub struct HeatingSums {
    names: &'static [&'static str],
    layers: usize,
    sums: Vec<f64>,
    samples: f64,
}

impl HeatingSums {
    /// Add one sample.
    pub fn add(&mut self, heating: &LayerHeating) {
        if self.sums.is_empty() {
            self.names = heating.names;
            self.layers = heating.layers;
            self.sums = heating.values.clone();
        } else {
            for (s, v) in self.sums.iter_mut().zip(&heating.values) {
                *s += v;
            }
        }
        self.samples += 1.0;
    }

    /// Writes `heating_zonal.csv`: the time-mean heating of each layer by
    /// process, by latitude band (K/day). Nothing without samples.
    pub fn write(
        &self,
        path: &Path,
        bands: &LatitudeBands,
        geometry: &MeshGeometry,
        levels: &Levels,
    ) -> Result<(), String> {
        if self.sums.is_empty() {
            return Ok(());
        }
        let (terms, layers) = (self.names.len(), self.layers);
        let cells = self.sums.len() / (terms * layers);
        // `[term][layer][band]`.
        let zonal: Vec<Vec<Vec<f64>>> = (0..terms)
            .map(|j| {
                (0..layers)
                    .map(|k| {
                        let mean: Vec<f64> = (0..cells)
                            .map(|i| self.sums[(i * layers + k) * terms + j] / self.samples)
                            .collect();
                        bands.mean(geometry, &mean)
                    })
                    .collect()
            })
            .collect();
        let mut csv = format!("latitude_deg,layer,sigma_mid,{}\n", self.names.join(","));
        let sigma = sigma_mid(levels);
        for (b, latitude) in bands.latitudes().iter().enumerate() {
            for (k, sigma) in sigma.iter().enumerate() {
                let _ = write!(csv, "{:.3},{},{sigma:.4}", latitude.to_degrees(), k + 1);
                for term in &zonal {
                    let _ = write!(csv, ",{}", significant(term[k][b]));
                }
                csv.push('\n');
            }
        }
        std::fs::write(path, csv).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("heating by process -> {}", path.display());
        Ok(())
    }
}

/// Writes `eddy_fluxes.csv` from the decomposition's `rows`, with the
/// humidity's columns when `moist`.
pub fn write_eddy_fluxes(
    path: &Path,
    rows: &[EddyRow],
    levels: &Levels,
    moist: bool,
) -> Result<(), String> {
    let mut csv = String::from("latitude_deg,layer,sigma_mid,u_mean,v_mean,t_mean,");
    if moist {
        csv.push_str("q_mean,");
    }
    csv.push_str(
        "uv_total,uv_mean_flow,uv_stationary,uv_transient,vt_total,vt_mean_flow,vt_stationary,vt_transient,",
    );
    if moist {
        csv.push_str("vq_total,vq_mean_flow,vq_stationary,vq_transient,");
    }
    csv.push_str("eddy_kinetic_energy\n");
    let sigma = sigma_mid(levels);
    for r in rows {
        let _ = write!(
            csv,
            "{:.3},{},{:.4}",
            r.latitude,
            r.layer + 1,
            sigma[r.layer]
        );
        let mut values: Vec<f64> = r.mean[..if moist { 4 } else { 3 }].to_vec();
        values.extend(r.uv);
        values.extend(r.vt);
        if moist {
            values.extend(r.vq);
        }
        values.push(r.eddy_kinetic_energy);
        for v in values {
            let _ = write!(csv, ",{}", significant(v));
        }
        csv.push('\n');
    }
    std::fs::write(path, csv).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    println!("eddy fluxes -> {}", path.display());
    Ok(())
}

/// One month's rows of `monthly_cells.csv`: `month,cell,<fields>` for each
/// cell, from the month's `sums` of `samples` samples.
pub fn monthly_cell_rows(month: u64, sums: &[Vec<f64>], samples: f64) -> String {
    let cells = sums.first().map_or(0, Vec::len);
    let mut rows = String::with_capacity(cells * (12 + 11 * sums.len()));
    for i in 0..cells {
        let _ = write!(rows, "{month},{i}");
        for s in sums {
            let _ = write!(rows, ",{}", significant(s[i] / samples));
        }
        rows.push('\n');
    }
    rows
}

/// Writes `monthly_normals.csv`: `month,cell,years,<fields>`, month 1 to
/// 12 from the March equinox (as `monthly_zonal.csv` numbers them), the
/// climate cell, the years held of that month and each field's normal with 7
/// significant digits; rows by month, then cell. Writes nothing and returns
/// `false` unless every month holds a year.
pub fn write_monthly_normals(path: &Path, normals: &MonthlyNormals) -> Result<bool, String> {
    if !normals.is_complete() {
        return Ok(false);
    }
    let fields = normals.fields();
    let mut csv = format!("month,cell,years,{}\n", fields.join(","));
    for month in 0..12 {
        let values: Vec<Vec<f64>> = (0..fields.len())
            .map(|f| normals.normal(f, month).expect("a complete window"))
            .collect();
        let years = normals.years(month);
        for cell in 0..normals.cells() {
            let _ = write!(csv, "{},{cell},{years}", month + 1);
            for v in &values {
                let _ = write!(csv, ",{}", significant(v[cell]));
            }
            csv.push('\n');
        }
    }
    std::fs::write(path, csv).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    Ok(true)
}

/// Each cell's annual mean of field `field` of complete `normals`: the mean
/// of its 12 monthly normals.
pub fn annual_normal(normals: &MonthlyNormals, field: usize) -> Vec<f64> {
    let months = normals.normals(field).expect("a complete window");
    let mut out = vec![0.0; normals.cells()];
    for month in &months {
        for (o, v) in out.iter_mut().zip(month) {
            *o += v;
        }
    }
    for o in &mut out {
        *o /= months.len() as f64;
    }
    out
}

/// The summary's line on the monthly normals: the window, the years held
/// (fewest and most over the months), and, when every month holds a year,
/// the normals' area-weighted annual means of surface air temperature
/// (global, and over land weighted by land fraction) and of precipitation,
/// beside the final year's (`final_year`: the same three).
pub fn normals_summary(
    normals: &MonthlyNormals,
    areas: &[f64],
    land: &[f64],
    final_year: [Option<f64>; 3],
) -> String {
    normals_summary_of(
        normals,
        areas,
        land,
        final_year,
        ("atm.surface_air_temperature", "surface air temperature"),
    )
}

/// [`normals_summary`] with another of the normals' temperatures: the field
/// `temperature.0`, named `temperature.1` in the line (`final_year`'s first
/// two its final year's means, global and over land).
pub fn normals_summary_of(
    normals: &MonthlyNormals,
    areas: &[f64],
    land: &[f64],
    final_year: [Option<f64>; 3],
    (temperature_field, temperature_name): (&str, &str),
) -> String {
    let held: Vec<usize> = (0..12).map(|m| normals.years(m)).collect();
    let (fewest, most) = (
        held.iter().copied().min().unwrap_or(0),
        held.iter().copied().max().unwrap_or(0),
    );
    let mut line = format!(
        "Monthly normals: a window of {} years, {fewest} to {most} years held per month",
        normals.window_years()
    );
    let field = |name: &str| {
        normals
            .field(name)
            .unwrap_or_else(|| panic!("the normals hold {name}"))
    };
    if normals.is_complete() {
        let temperature = annual_normal(normals, field(temperature_field));
        let precipitation = annual_normal(normals, field("atm.precipitation"));
        let [t, t_land, _] = global_land_sea(areas, land, &temperature);
        let [p, _, _] = global_land_sea(areas, land, &precipitation);
        let k = |v: Option<f64>| v.map_or("-".to_string(), |v| format!("{v:.3} K"));
        let mm = |v: Option<f64>| v.map_or("-".to_string(), |v| format!("{v:.3} mm/day"));
        let _ = write!(
            line,
            "; their annual means: {temperature_name} {} (land {}), precipitation {} \
             (the final year's samples: {} (land {}), {})",
            k(t),
            k(t_land),
            mm(p),
            k(final_year[0]),
            k(final_year[1]),
            mm(final_year[2]),
        );
    } else {
        let empty = held.iter().filter(|&&n| n == 0).count();
        let _ = write!(
            line,
            "; monthly_normals.csv is not written: {empty} of the 12 months hold no year yet"
        );
    }
    line.push('\n');
    line
}

/// The fields [`ScreenGaps::add`] reads, in order.
pub const SCREEN_GAP_FIELDS: [&str; 7] = [
    "atm.temperature_2m",
    "land.temperature_2m",
    "rad.surface_temperature",
    "ocean.mixed_temperature",
    "ocean.ice_fraction",
    "ocean.ice_temperature",
    "land.ice_sheet",
];

/// The 2 m air temperature less the skin temperature over the land, the sea
/// and the ice sheets, summed over samples and cells, each with its weight:
/// the area-weighted mean over the samples taken, to compare with ERA5's
/// `t2m − skt`.
///
/// With `f` a cell's land fraction and `s` its share of ice sheet
/// (`land.ice_sheet`, `f` or 0), the sea's skin `T_sea` (the mixed layer's
/// temperature, or with ice cover `c` `(1 − c) T_mixed + c T_ice`) and the
/// cell's skin `T_s` (`rad.surface_temperature`, `(1 − f) T_sea + f T_land`),
/// a sample adds over the land `a (f T_2m,land − T_s + (1 − f) T_sea)`
/// (which is `a f (T_2m,land − T_land)`) with weight `a f`, over the ice
/// sheets the same with weight `a s`, and over the sea
/// `a (T_2m − f T_2m,land − (1 − f) T_sea)` (which is
/// `a (1 − f) (T_2m,sea − T_sea)`, the cell's 2 m temperature being the
/// tiles' mean) with weight `a (1 − f)`; `a` is the cell's area.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ScreenGaps {
    /// Land, sea and ice sheets: the sums and their weights.
    sums: [f64; 3],
    weights: [f64; 3],
}

impl ScreenGaps {
    /// Add one sample: `fields` are those of [`SCREEN_GAP_FIELDS`] in order,
    /// one value a cell, over cells of `areas` and land fractions `land`.
    pub fn add(&mut self, fields: [&[f64]; 7], areas: &[f64], land: &[f64]) {
        let [cell, on_land, skin, mixed, cover, ice, sheet] = fields;
        for i in 0..areas.len() {
            let (a, f) = (areas[i], land[i]);
            let sea = match cover[i] {
                0.0 => mixed[i],
                c => (1.0 - c) * mixed[i] + c * ice[i],
            };
            let land_gap = f * on_land[i] - skin[i] + (1.0 - f) * sea;
            let sea_gap = cell[i] - f * on_land[i] - (1.0 - f) * sea;
            let sheet_share = if sheet[i] > 0.0 { 1.0 } else { 0.0 };
            for (j, (sum, weight)) in [
                (a * land_gap, a * f),
                (a * sea_gap, a * (1.0 - f)),
                (a * sheet_share * land_gap, a * sheet[i]),
            ]
            .into_iter()
            .enumerate()
            {
                self.sums[j] += sum;
                self.weights[j] += weight;
            }
        }
    }

    /// The means over the land, the sea and the ice sheets (K); `None`
    /// where nothing weighs.
    pub fn means(&self) -> [Option<f64>; 3] {
        std::array::from_fn(|j| (self.weights[j] > 0.0).then(|| self.sums[j] / self.weights[j]))
    }

    /// The summary's line.
    pub fn summary(&self) -> String {
        let k = |v: Option<f64>| v.map_or("-".to_string(), |v| format!("{v:+.2} K"));
        let [land, sea, sheets] = self.means();
        format!(
            "2 m air temperature less the skin temperature, final-year mean (area-weighted): \
             land {}, sea {}, ice sheets {}\n",
            k(land),
            k(sea),
            k(sheets)
        )
    }
}

/// The summary's line on open water's evaporation at the land
/// ([`fms_sim::OPEN_WATER`]), from complete `normals` over cells of `areas`
/// and land fractions `land`: the annual mean of the monthly normals, its
/// mean over the land's area (each cell weighed by its area times its land
/// fraction), and its least and greatest over the cells with land.
pub fn open_water_summary(normals: &MonthlyNormals, areas: &[f64], land: &[f64]) -> String {
    let field = normals
        .field(fms_sim::OPEN_WATER)
        .unwrap_or_else(|| panic!("the normals hold {}", fms_sim::OPEN_WATER));
    let annual = annual_normal(normals, field);
    let [_, mean, _] = global_land_sea(areas, land, &annual);
    let on_land = || {
        annual
            .iter()
            .zip(land)
            .filter(|(_, f)| **f > 0.0)
            .map(|(v, _)| *v)
    };
    match mean {
        Some(mean) => format!(
            "Open-water evaporation at land cells, annual mean of the monthly normals: {mean:.3} \
             mm/day (land-area mean); least {:.3}, most {:.3} mm/day\n",
            on_land().fold(f64::INFINITY, f64::min),
            on_land().fold(f64::NEG_INFINITY, f64::max),
        ),
        None => "Open-water evaporation at land cells: no land\n".to_string(),
    }
}

/// The summary's line of the new global means, from `g`, the global mean
/// of a field by name.
pub fn summary_line(g: impl Fn(&str) -> f64) -> String {
    format!(
        "More global means: clear-sky absorbed sunlight {:.1} W/m², clear-sky outgoing longwave {:.1} W/m²; \
         surface downward longwave {:.1} W/m² ({:.1} under clear skies), downward sunlight {:.1} W/m², \
         net heat into the surface {:+.2} W/m²; precipitation {:.2} mm/day large-scale, {:.2} convective, \
         {:.2} orographic; 10 m wind speed {:.2} m/s; sea-level pressure {:.2} hPa\n",
        g("rad.clear_absorbed_shortwave"),
        g("rad.clear_outgoing_longwave"),
        g("rad.surface_downward_longwave"),
        g("rad.clear_surface_downward_longwave"),
        g("rad.surface_downward_shortwave"),
        g("atm.surface_net_heat"),
        g("atm.large_scale_precipitation"),
        g("atm.convective_precipitation"),
        g("atm.orographic_precipitation"),
        g("atm.surface_wind"),
        g("atm.sea_level_pressure"),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sea_level_pressure_is_surface_pressure_at_sea_level() {
        let ps = 98_765.4;
        assert_eq!(sea_level_pressure(ps, 0.0, 288.0, 9.81, 287.0), ps);
        // 1 km up at 281.5 K: the standard atmosphere's ~12% more.
        let p = sea_level_pressure(89_875.0, 1000.0, 281.65, 9.80665, 287.05);
        assert!((p - 101_325.0).abs() < 30.0, "{p}");
    }

    #[test]
    fn the_global_means_of_a_constant_field_are_the_constant() {
        let areas = [0.3, 0.1, 0.25, 0.35];
        let land = [0.0, 1.0, 0.5, 0.2];
        let means = global_land_sea(&areas, &land, &[4.2; 4]);
        for m in means {
            assert!((m.unwrap() - 4.2).abs() < 1e-14);
        }
        // Land weighs each cell by its land fraction.
        let [global, land_mean, sea] = global_land_sea(&areas, &land, &[0.0, 1.0, 2.0, 3.0]);
        let expected_land = (0.1 + 0.25 * 0.5 * 2.0 + 0.35 * 0.2 * 3.0) / (0.1 + 0.125 + 0.07);
        assert!((land_mean.unwrap() - expected_land).abs() < 1e-14);
        assert!((global.unwrap() - (0.1 + 0.5 + 1.05)).abs() < 1e-14);
        assert!(sea.is_some());
        // An aquaplanet has no land mean.
        assert_eq!(global_land_sea(&areas, &[0.0; 4], &[1.0; 4])[1], None);
    }

    #[test]
    fn values_keep_seven_significant_digits() {
        assert_eq!(significant(288.123456789), "288.1235");
        assert_eq!(significant(-0.0123456789), "-0.01234568");
        assert_eq!(significant(1013.25), "1013.25");
        assert_eq!(significant(0.0), "0");
        assert_eq!(significant(2.0), "2");
        assert_eq!(significant(1.234567891e-7), "1.234568e-7");
        assert_eq!(significant(98765432.1), "9.876543e7");
    }

    #[test]
    fn the_new_names_cover_every_layer() {
        let names = new_names(4);
        assert_eq!(names.len(), 14 + 5 * 4);
        assert!(
            names.contains(&"dyn.temperature_l1") && names.contains(&"atm.relative_humidity_l4")
        );
        let unique: std::collections::HashSet<_> = names.iter().collect();
        assert_eq!(unique.len(), names.len());
    }

    /// Normals of the eight fields over 2 cells, `months` months closed from
    /// month 0, each sample's values `base + field + cell`.
    fn normals(months: usize) -> MonthlyNormals {
        let names = fms_sim::NORMAL_FIELDS;
        let mut n = MonthlyNormals::new(&names, 2, 2);
        for m in 0..months {
            let base = 280.0 + m as f64;
            let values: Vec<Vec<f64>> = (0..names.len())
                .map(|f| (0..2).map(|c| base + f as f64 + c as f64).collect())
                .collect();
            let sample: Vec<&[f64]> = values.iter().map(Vec::as_slice).collect();
            n.add(&sample);
            n.close_month(m % 12);
        }
        n
    }

    #[test]
    fn monthly_normals_are_written_only_when_every_month_holds_a_year() {
        let dir = std::env::temp_dir().join(format!("fms-normals-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("monthly_normals.csv");
        let (areas, land) = ([1.0, 3.0], [0.0, 0.5]);

        // Eleven months: nothing written, and the summary says why.
        let short = normals(11);
        assert!(!write_monthly_normals(&path, &short).unwrap());
        assert!(!path.exists());
        let line = normals_summary(&short, &areas, &land, [None; 3]);
        assert_eq!(
            line,
            "Monthly normals: a window of 2 years, 0 to 1 years held per month; \
             monthly_normals.csv is not written: 1 of the 12 months hold no year yet\n"
        );

        // Thirteen: month 1 holds two years, the others one.
        let full = normals(13);
        assert!(write_monthly_normals(&path, &full).unwrap());
        let csv = std::fs::read_to_string(&path).unwrap();
        let rows: Vec<&str> = csv.lines().collect();
        assert_eq!(rows.len(), 1 + 24);
        assert_eq!(
            rows[0],
            "month,cell,years,atm.surface_air_temperature,atm.precipitation,atm.snowfall,\
             atm.evaporation,land.soil_water,land.snow,land.runoff,land.open_water_evaporation"
        );
        // Month 1: the mean of 280 and 292.
        assert_eq!(rows[1], "1,0,2,286,287,288,289,290,291,292,293");
        assert_eq!(rows[2], "1,1,2,287,288,289,290,291,292,293,294");
        assert_eq!(rows[24], "12,1,1,292,293,294,295,296,297,298,299");
        // Annual means: cell 0 is (286 + 281 + ... + 291) / 12, cell 1 one
        // more; global weights 1 and 3, land only cell 1.
        let annual0 = (286.0 + (281..=291).map(f64::from).sum::<f64>()) / 12.0;
        let line = normals_summary(&full, &areas, &land, [Some(1.0), Some(2.0), Some(3.0)]);
        let expect = format!(
            "Monthly normals: a window of 2 years, 1 to 2 years held per month; their annual \
             means: surface air temperature {:.3} K (land {:.3} K), precipitation {:.3} mm/day \
             (the final year's samples: 1.000 K (land 2.000 K), 3.000 mm/day)\n",
            annual0 + 0.75,
            annual0 + 1.0,
            annual0 + 1.75,
        );
        assert_eq!(line, expect);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_open_water_line_weighs_the_land_and_spans_its_cells() {
        // Open water's normals are the month (from 0) plus the cell, over
        // cells with land fractions 0, 1 and 0.5: the first, with no land,
        // is left out of the least and the most.
        let k = fms_sim::NORMAL_FIELDS
            .iter()
            .position(|&f| f == fms_sim::OPEN_WATER)
            .unwrap();
        let mut n = MonthlyNormals::new(&fms_sim::NORMAL_FIELDS, 3, 1);
        for m in 0..12 {
            let values: Vec<Vec<f64>> = (0..fms_sim::NORMAL_FIELDS.len())
                .map(|f| {
                    (0..3)
                        .map(|c| if f == k { m as f64 + c as f64 } else { 0.0 })
                        .collect()
                })
                .collect();
            let sample: Vec<&[f64]> = values.iter().map(Vec::as_slice).collect();
            n.add(&sample);
            n.close_month(m);
        }
        let (areas, land) = ([1.0, 2.0, 4.0], [0.0, 1.0, 0.5]);
        // Annual means 5.5, 6.5, 7.5; the land mean (2 × 6.5 + 2 × 7.5) / 4.
        assert_eq!(
            open_water_summary(&n, &areas, &land),
            "Open-water evaporation at land cells, annual mean of the monthly normals: 7.000 \
             mm/day (land-area mean); least 6.500, most 7.500 mm/day\n"
        );
        assert_eq!(
            open_water_summary(&n, &areas, &[0.0; 3]),
            "Open-water evaporation at land cells: no land\n"
        );
    }

    #[test]
    fn the_screen_gaps_split_each_cell_between_its_land_and_its_sea() {
        // Three cells of areas 1, 2 and 4: all sea (2 m 280 K over a 281 K
        // sea), all land on an ice sheet (2 m 270 K over a 272 K skin), and
        // half land (2 m 289 K over 290 K) and half sea, half of it under ice
        // (open water 275 K, ice 265 K, so a 270 K skin, its 2 m 268 K).
        let areas = [1.0, 2.0, 4.0];
        let land = [0.0, 1.0, 0.5];
        let cell = [280.0, 270.0, 0.5 * 268.0 + 0.5 * 289.0];
        let on_land = [280.0, 270.0, 289.0];
        let skin = [281.0, 272.0, 0.5 * 270.0 + 0.5 * 290.0];
        let mixed = [281.0, 281.0, 275.0];
        let cover = [0.0, 0.0, 0.5];
        let ice = [271.35, 271.35, 265.0];
        let sheet = [0.0, 1.0, 0.0];
        let mut gaps = ScreenGaps::default();
        assert_eq!(gaps.means(), [None; 3]);
        gaps.add(
            [&cell, &on_land, &skin, &mixed, &cover, &ice, &sheet],
            &areas,
            &land,
        );
        let [l, s, i] = gaps.means().map(Option::unwrap);
        // Land: (2·(−2) + 2·(−1)) / 4; sea: (1·(−1) + 2·(−2)) / 3; the
        // ice sheet's −2.
        assert!((l + 1.5).abs() < 1e-12, "{l}");
        assert!((s + 5.0 / 3.0).abs() < 1e-12, "{s}");
        assert!((i + 2.0).abs() < 1e-12, "{i}");
        assert_eq!(
            gaps.summary(),
            "2 m air temperature less the skin temperature, final-year mean (area-weighted): \
             land -1.50 K, sea -1.67 K, ice sheets -2.00 K\n"
        );
        // A second sample weighs as much as the first; no ice sheet, none.
        let mut twice = gaps.clone();
        twice.add(
            [&cell, &on_land, &skin, &mixed, &cover, &ice, &sheet],
            &areas,
            &land,
        );
        for (a, b) in twice.means().iter().zip(gaps.means()) {
            assert!((a.unwrap() - b.unwrap()).abs() < 1e-12);
        }
        let mut bare = ScreenGaps::default();
        bare.add(
            [&cell, &on_land, &skin, &mixed, &cover, &ice, &[0.0; 3]],
            &areas,
            &land,
        );
        assert!(
            bare.summary().ends_with("ice sheets -\n"),
            "{}",
            bare.summary()
        );
    }

    #[test]
    fn the_normals_line_names_the_temperature_it_reads() {
        let (areas, land) = ([1.0, 3.0], [0.0, 0.5]);
        let full = normals(13);
        let final_year = [Some(281.0), Some(282.0), Some(2.5)];
        let default = normals_summary(&full, &areas, &land, final_year);
        assert_eq!(
            normals_summary_of(
                &full,
                &areas,
                &land,
                final_year,
                ("atm.surface_air_temperature", "surface air temperature")
            ),
            default
        );
        let other = normals_summary_of(
            &full,
            &areas,
            &land,
            final_year,
            ("atm.precipitation", "land.temperature_2m"),
        );
        assert!(
            other.contains("their annual means: land.temperature_2m "),
            "{other}"
        );
        assert_ne!(other, default);
    }
}
