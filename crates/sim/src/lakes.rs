//! A run's lakes ([`fms_hydro::Lakes`]): the standing water its monthly
//! normals keep in the world's hollows, the discharge below them and the
//! closed basins.
//!
//! - [`build`] reads the twelve normals of precipitation
//!   ([`PRECIPITATION`]) and of open water's evaporation
//!   ([`OPEN_WATER`]), both mm per 86,400 s. Each land terrain cell's
//!   open-water balance (m³/s) is its parent climate cell's
//!   `(E_ow − P) × 1e-3 / 86400 × A`, `A` the terrain cell's area in m²,
//!   the climate cell's values taken as they are; 0 at sea (`terrain.sea`
//!   not 0). With the runoff's discharge ([`crate::discharge::build`]) it
//!   makes the lakes.
//! - [`publish`] writes the lakes' yearly flow into `hydro.discharge` (the
//!   field [`crate::discharge::register`] adds; 0 at sea), in place of the
//!   flow with every hollow full and overflowing.

use fms_climatology::monthly::MonthlyNormals;
use fms_hydro::{Discharge, Drainage, Lakes};

use crate::World;
use crate::discharge::DischargeFields;
use crate::normals::OPEN_WATER;
use crate::terrain_climate::PRECIPITATION;

/// Months in a year.
const MONTHS: usize = 12;
/// Seconds in the day the normals' millimetres are counted over.
const DAY: f64 = 86_400.0;

/// The twelve months of the normal `name`, each checked finite.
fn twelve(normals: &MonthlyNormals, name: &str) -> Result<Vec<Vec<f64>>, String> {
    let field = normals
        .field(name)
        .ok_or_else(|| format!("the monthly normals lack the field {name}"))?;
    let months = normals
        .normals(field)
        .ok_or_else(|| format!("the monthly normals of {name} are not complete"))?;
    for (m, month) in months.iter().enumerate() {
        if let Some(c) = month.iter().position(|v| !v.is_finite()) {
            return Err(format!(
                "the normal of {name} of month {m} is {} mm/day in climate cell {c}, not a \
                 finite amount",
                month[c]
            ));
        }
    }
    Ok(months)
}

/// Each land terrain cell's open-water balance (m³/s), `[month][cell]`,
/// from `normals` on `world`'s climate grid; 0 at sea.
///
/// An error (a sentence) if the normals are not complete, lack
/// precipitation or open water's evaporation, are not on the climate grid,
/// or hold a value of either that is not finite.
pub fn open_water_balance(
    world: &World,
    normals: &MonthlyNormals,
) -> Result<Vec<Vec<f64>>, String> {
    let n_coarse = world.two_level.n_coarse();
    if !normals.is_complete() {
        return Err("the monthly normals are not complete".to_string());
    }
    if normals.cells() != n_coarse {
        return Err(format!(
            "the monthly normals hold {} cells, the climate grid {n_coarse}",
            normals.cells()
        ));
    }
    let precipitation = twelve(normals, PRECIPITATION)?;
    let evaporation = twelve(normals, OPEN_WATER)?;
    let sea = world.fields.read(world.core.terrain.sea);
    let parents = world.two_level.parents();
    let r2 = world.planet.params().radius.powi(2);
    let areas = &world.terrain.geometry.cell_areas;
    Ok((0..MONTHS)
        .map(|m| {
            (0..sea.len())
                .map(|c| {
                    if sea[c] != 0.0 {
                        return 0.0;
                    }
                    let k = parents[c] as usize;
                    (evaporation[m][k] - precipitation[m][k]) * 1e-3 / DAY * (areas[c] * r2)
                })
                .collect()
        })
        .collect())
}

/// The lakes of `normals` (held on `world`'s climate grid) on `drainage`
/// (`world`'s network, routed on `heights`, one per terrain cell, m), whose
/// runoff's discharge is `discharge`.
///
/// An error (a sentence) as [`open_water_balance`] gives.
pub fn build(
    world: &World,
    drainage: &Drainage,
    heights: &[f64],
    discharge: &Discharge,
    normals: &MonthlyNormals,
) -> Result<Lakes, String> {
    let open = open_water_balance(world, normals)?;
    let r2 = world.planet.params().radius.powi(2);
    let areas: Vec<f64> = world
        .terrain
        .geometry
        .cell_areas
        .iter()
        .map(|a| a * r2)
        .collect();
    Ok(Lakes::new(
        &world.terrain.mesh,
        drainage,
        heights,
        &areas,
        discharge,
        &open,
    ))
}

/// Write the lakes' yearly flow ([`Lakes::annual_flow`]) into
/// `hydro.discharge`, 0 at sea. The runoff's field is left as
/// [`crate::discharge::publish`] wrote it.
pub fn publish(world: &World, lakes: &Lakes, fields: &DischargeFields) {
    let sea = world.fields.read(world.core.terrain.sea);
    for ((out, &q), &s) in world
        .fields
        .write(fields.discharge)
        .iter_mut()
        .zip(&lakes.annual_flow)
        .zip(sea.iter())
    {
        *out = if s != 0.0 { 0.0 } else { q };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::WorldConfig;
    use crate::normals::RUNOFF;

    /// The idealized continent on small grids with a hollow: its highest
    /// cell and that cell's neighbours sunk to 100 m.
    fn world_with_a_hollow() -> World {
        let mut w = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        w.set_idealized_continent();
        let mut elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let top = (0..elevation.len())
            .max_by(|&a, &b| elevation[a].total_cmp(&elevation[b]))
            .unwrap();
        for &c in w.terrain.mesh.cell_neighbors(top as u32) {
            elevation[c as usize] = 100.0;
        }
        elevation[top] = 100.0;
        w.set_elevation(elevation);
        w
    }

    /// Normals of one year of the fields named, each month's values from
    /// `f(field, cell, month)`.
    fn normals(
        world: &World,
        names: &[&str],
        f: &dyn Fn(usize, usize, usize) -> f64,
    ) -> MonthlyNormals {
        let n = world.climate.mesh.n_cells();
        let mut normals = MonthlyNormals::new(names, n, 1);
        for m in 0..MONTHS {
            let values: Vec<Vec<f64>> = (0..names.len())
                .map(|k| (0..n).map(|c| f(k, c, m)).collect())
                .collect();
            let sample: Vec<&[f64]> = values.iter().map(Vec::as_slice).collect();
            normals.add(&sample);
            normals.close_month(m);
        }
        normals
    }

    const FIELDS: [&str; 3] = [RUNOFF, PRECIPITATION, OPEN_WATER];

    /// Runoff, precipitation and open water's evaporation (mm/day) by field,
    /// climate cell and month: runoff over the land; more rain than open
    /// water evaporates in some cells and months, less in others.
    fn known(world: &World) -> impl Fn(usize, usize, usize) -> f64 + '_ {
        let land = world.fields.read(world.core.terrain.land_fraction).to_vec();
        move |k, c, m| match k {
            0 => land[c] * (0.5 + 0.1 * (c % 7) as f64),
            1 => 1.0 + 0.25 * ((c + m) % 9) as f64,
            _ => 3.0 - 0.5 * (m % 4) as f64,
        }
    }

    #[test]
    fn the_open_water_balance_is_the_parents_over_each_land_cells_area() {
        let w = world_with_a_hollow();
        let f = known(&w);
        let open = open_water_balance(&w, &normals(&w, &FIELDS, &f)).unwrap();
        let sea = w.fields.read(w.core.terrain.sea);
        let parents = w.two_level.parents();
        let r2 = w.planet.params().radius.powi(2);
        let (mut positive, mut negative) = (0, 0);
        assert_eq!(open.len(), MONTHS);
        for (m, month) in open.iter().enumerate() {
            for c in 0..sea.len() {
                if sea[c] != 0.0 {
                    assert_eq!(month[c], 0.0, "sea cell {c}");
                    continue;
                }
                let k = parents[c] as usize;
                let a = w.terrain.geometry.cell_areas[c] * r2;
                let want = (f(2, k, m) - f(1, k, m)) * 1e-3 / DAY * a;
                assert_eq!(month[c], want, "month {m}, cell {c}");
                positive += usize::from(want > 0.0);
                negative += usize::from(want < 0.0);
            }
        }
        assert!(positive > 0 && negative > 0, "{positive} {negative}");

        // The lakes of these normals: some water stands in the hollow.
        let d = crate::drainage::build(&w);
        assert!(!d.routing.pits.is_empty());
        let all = normals(&w, &FIELDS, &f);
        let q = crate::discharge::build(&w, &d, &all).unwrap();
        let elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let lakes = build(&w, &d, &elevation, &q, &all).unwrap();
        assert_eq!(
            lakes,
            Lakes::new(
                &w.terrain.mesh,
                &d,
                &elevation,
                &w.fields.read(w.core.terrain_cell_area),
                &q,
                &open
            )
        );
        assert!(!lakes.fill.pools.is_empty());
    }

    #[test]
    fn wrong_normals_are_errors() {
        let w = world_with_a_hollow();
        let d = crate::drainage::build(&w);
        let elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let f = known(&w);
        let q = crate::discharge::build(&w, &d, &normals(&w, &FIELDS, &f)).unwrap();
        let n = w.climate.mesh.n_cells();
        let err = |normals: &MonthlyNormals| build(&w, &d, &elevation, &q, normals).unwrap_err();

        let mut incomplete = MonthlyNormals::new(&FIELDS, n, 1);
        for m in 0..11 {
            let v = vec![0.0; n];
            incomplete.add(&[&v, &v, &v]);
            incomplete.close_month(m);
        }
        let e = err(&incomplete);
        assert_eq!(e, "the monthly normals are not complete");
        for lacking in [PRECIPITATION, OPEN_WATER] {
            let names: Vec<&str> = FIELDS.iter().copied().filter(|&x| x != lacking).collect();
            let e = err(&normals(&w, &names, &|_, _, _| 1.0));
            assert_eq!(e, format!("the monthly normals lack the field {lacking}"));
        }
        let mut other = MonthlyNormals::new(&FIELDS, n + 1, 1);
        for m in 0..MONTHS {
            let v = vec![0.0; n + 1];
            other.add(&[&v, &v, &v]);
            other.close_month(m);
        }
        let e = err(&other);
        assert_eq!(
            e,
            format!(
                "the monthly normals hold {} cells, the climate grid {n}",
                n + 1
            )
        );
        for (k, name) in [(1, PRECIPITATION), (2, OPEN_WATER)] {
            for bad in [f64::NAN, f64::INFINITY] {
                let e = err(&normals(&w, &FIELDS, &|j, c, m| {
                    if j == k && c == 3 && m == 7 { bad } else { 1.0 }
                }));
                assert_eq!(
                    e,
                    format!(
                        "the normal of {name} of month 7 is {bad} mm/day in climate cell 3, not \
                         a finite amount"
                    )
                );
            }
        }
    }

    #[test]
    fn the_lakes_flow_is_published_zero_at_sea() {
        let mut w = world_with_a_hollow();
        let fields = crate::discharge::register(&mut w.fields).unwrap();
        let d = crate::drainage::build(&w);
        let all = normals(&w, &FIELDS, &known(&w));
        let q = crate::discharge::build(&w, &d, &all).unwrap();
        let elevation = w.fields.read(w.core.terrain.elevation).to_vec();
        let lakes = build(&w, &d, &elevation, &q, &all).unwrap();
        crate::discharge::publish(&w, &q, &fields);
        let runoff = w.fields.read(fields.runoff).to_vec();
        publish(&w, &lakes, &fields);
        assert_eq!(*w.fields.read(fields.runoff), runoff[..]);
        let sea = w.fields.read(w.core.terrain.sea);
        let discharge = w.fields.read(fields.discharge);
        for c in 0..sea.len() {
            let want = if sea[c] != 0.0 {
                0.0
            } else {
                lakes.annual_flow[c]
            };
            assert_eq!(discharge[c], want, "{c}");
        }
        assert_eq!(w.fields.first_invalid(fields.discharge.key()), None);
    }
}
