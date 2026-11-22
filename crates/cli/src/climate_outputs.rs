//! The diagnostic outputs of `fms-climate run` for the tuning pass, and the
//! eddy fluxes it shares with `fms-climate held-suarez`: the dynamics'
//! cell fields (surface and sea-level pressure, each layer's temperature,
//! winds and humidity), `global_means.csv`, `heating_zonal.csv`,
//! `eddy_fluxes.csv`, `monthly_cells.csv` and the summary's extra line.

use std::fmt::Write as _;
use std::path::Path;

use fms_atmos::eddies::{EddyRow, LayerSample};
use fms_atmos::{CellField, LayerHeating, LayeredModel, LayeredState, Levels, layer_name};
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
}
