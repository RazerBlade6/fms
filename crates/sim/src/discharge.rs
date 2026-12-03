//! A run's runoff on the terrain grid, and the discharge it makes down the
//! world's drainage network ([`fms_hydro::Discharge`]), for each month and
//! for the year, from the run's monthly normals.
//!
//! - [`build`] reads the twelve normals of the land's runoff ([`RUNOFF`],
//!   mm per 86,400 s per unit area of the whole climate cell) and turns each
//!   into a volume rate per climate cell, `mm/day × 1e-3 × A / 86400` m³/s
//!   with `A` the climate cell's own area in m². Each climate cell's volume
//!   is kept and shared evenly over its land terrain cells
//!   ([`fms_hydro::spread_over_land`], land where `terrain.sea` is 0, the
//!   terrain cells' areas in m²), then passed down the network.
//! - [`register`] adds two terrain-cell fields, not saved, and [`publish`]
//!   writes them:
//!   - `hydro.runoff` (mm/day): the year's mean runoff over the cell's own
//!     area; 0 at sea.
//!   - `hydro.discharge` (m³/s): the year's mean flow out of each land cell,
//!     everything upstream included; 0 at sea.
//!
//! They are registered by whoever runs a climate, not by [`World::new`].

use fms_climatology::monthly::MonthlyNormals;
use fms_fields::{FieldError, FieldId, FieldRegistry, FieldSpec, Location};
use fms_hydro::{Discharge, Drainage};

use crate::World;
use crate::normals::RUNOFF;

/// Months in a year.
const MONTHS: usize = 12;
/// Seconds in the day the runoff's millimetres are counted over.
const DAY: f64 = 86_400.0;

/// The discharge of the runoff of `normals` (held on `world`'s climate grid)
/// down `drainage` (`world`'s network).
///
/// An error (a sentence) if the normals are not complete, lack the runoff,
/// are not on the climate grid, or hold a runoff that is negative or not
/// finite.
pub fn build(
    world: &World,
    drainage: &Drainage,
    normals: &MonthlyNormals,
) -> Result<Discharge, String> {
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
    let field = normals
        .field(RUNOFF)
        .ok_or_else(|| format!("the monthly normals lack the field {RUNOFF}"))?;
    let months = normals
        .normals(field)
        .ok_or_else(|| format!("the monthly normals of {RUNOFF} are not complete"))?;
    let r2 = world.planet.params().radius.powi(2);
    let mut coarse = Vec::with_capacity(MONTHS);
    for (m, month) in months.iter().enumerate() {
        if let Some(c) = month.iter().position(|v| !(v.is_finite() && *v >= 0.0)) {
            return Err(format!(
                "the runoff's normal of month {m} is {} mm/day in climate cell {c}, \
                 not a finite amount of at least 0",
                month[c]
            ));
        }
        coarse.push(
            month
                .iter()
                .zip(&world.climate.geometry.cell_areas)
                .map(|(&v, &a)| v * 1e-3 * (a * r2) / DAY)
                .collect::<Vec<f64>>(),
        );
    }
    let land: Vec<bool> = world
        .fields
        .read(world.core.terrain.sea)
        .iter()
        .map(|&s| s == 0.0)
        .collect();
    let areas = terrain_areas(world);
    Ok(Discharge::new(
        drainage,
        &world.two_level,
        &land,
        &areas,
        &coarse,
    ))
}

/// The terrain cells' areas in m².
fn terrain_areas(world: &World) -> Vec<f64> {
    let r2 = world.planet.params().radius.powi(2);
    world
        .terrain
        .geometry
        .cell_areas
        .iter()
        .map(|a| a * r2)
        .collect()
}

/// Handles to the discharge's fields.
#[derive(Clone, Copy, Debug)]
pub struct DischargeFields {
    /// The year's mean runoff of each terrain cell over its own area
    /// (mm/day); 0 at sea.
    pub runoff: FieldId<f64>,
    /// The year's mean flow out of each land terrain cell (m³/s); 0 at sea.
    pub discharge: FieldId<f64>,
}

/// Register the discharge's fields: `hydro.runoff` and `hydro.discharge`, on
/// terrain cells, not persistent.
pub fn register(fields: &mut FieldRegistry) -> Result<DischargeFields, FieldError> {
    let derived = |name, description, units| FieldSpec {
        description,
        persistent: false,
        ..FieldSpec::new(name, units, Location::TERRAIN_CELLS)
    };
    Ok(DischargeFields {
        runoff: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 1000.0)),
                ..derived(
                    "hydro.runoff",
                    "Annual mean runoff over the cell's own area; 0 at sea",
                    "mm day-1",
                )
            },
            0.0,
        )?,
        discharge: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 1e9)),
                ..derived(
                    "hydro.discharge",
                    "Annual mean flow out of the cell, everything upstream included; 0 at sea",
                    "m3 s-1",
                )
            },
            0.0,
        )?,
    })
}

/// Write `discharge` (of `world`, from [`build`]) into the fields
/// [`register`] added to `world`'s registry.
pub fn publish(world: &World, discharge: &Discharge, fields: &DischargeFields) {
    let sea = world.fields.read(world.core.terrain.sea);
    let areas = terrain_areas(world);
    for (((out, &q), &a), &s) in world
        .fields
        .write(fields.runoff)
        .iter_mut()
        .zip(&discharge.annual_runoff)
        .zip(&areas)
        .zip(sea.iter())
    {
        *out = if s != 0.0 { 0.0 } else { q / a * DAY * 1e3 };
    }
    for ((out, &q), &s) in world
        .fields
        .write(fields.discharge)
        .iter_mut()
        .zip(&discharge.annual_flow)
        .zip(sea.iter())
    {
        *out = if s != 0.0 { 0.0 } else { q };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::WorldConfig;

    fn small_world() -> World {
        let mut w = World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        });
        w.set_idealized_continent();
        w
    }

    /// The runoff of climate cell `c` in month `m` (mm/day): over its land,
    /// varying by cell and season; 0 where it has none.
    fn known(world: &World) -> impl Fn(usize, usize) -> f64 + '_ {
        let land = world.fields.read(world.core.terrain.land_fraction).to_vec();
        move |c, m| land[c] * (0.5 + 0.1 * (c % 7) as f64) * (1.0 + 0.5 * season(m))
    }

    fn season(m: usize) -> f64 {
        fms_math::sin(std::f64::consts::TAU * (m as f64 + 0.5) / 12.0)
    }

    /// Normals of one year whose month `m` is `f(c, m)` for every field
    /// named.
    fn normals(world: &World, names: &[&str], f: &dyn Fn(usize, usize) -> f64) -> MonthlyNormals {
        let n = world.climate.mesh.n_cells();
        let mut normals = MonthlyNormals::new(names, n, 1);
        for m in 0..MONTHS {
            let values: Vec<f64> = (0..n).map(|c| f(c, m)).collect();
            let sample: Vec<&[f64]> = names.iter().map(|_| values.as_slice()).collect();
            normals.add(&sample);
            normals.close_month(m);
        }
        normals
    }

    fn relative(a: f64, b: f64) -> f64 {
        (a - b).abs() / a.abs().max(b.abs())
    }

    /// FNV-1a over 64-bit words.
    fn hash(words: impl IntoIterator<Item = u64>) -> u64 {
        words.into_iter().fold(0xcbf2_9ce4_8422_2325u64, |h, v| {
            (h ^ v).wrapping_mul(0x0100_0000_01b3)
        })
    }

    #[test]
    fn the_climate_cells_runoff_reaches_the_terrain_and_the_sea_whole() {
        let w = small_world();
        let d = crate::drainage::build(&w);
        let f = known(&w);
        let q = build(&w, &d, &normals(&w, &[RUNOFF], &f)).unwrap();
        assert_eq!(q.stranded, [0.0; 12]);
        let r2 = w.planet.params().radius.powi(2);
        let sea = w.fields.read(w.core.terrain.sea);
        for m in 0..MONTHS {
            let expected: f64 = w
                .climate
                .geometry
                .cell_areas
                .iter()
                .enumerate()
                .map(|(c, &a)| f(c, m) * 1e-3 * (a * r2) / DAY)
                .sum();
            let terrain: f64 = q.runoff[m].iter().sum();
            let at_sea: f64 = (0..sea.len())
                .filter(|&c| sea[c] != 0.0)
                .map(|c| q.flow[m][c])
                .sum();
            assert!(expected > 0.0);
            assert!(
                relative(terrain, expected) <= 1e-12,
                "{terrain} against {expected}"
            );
            assert!(
                relative(at_sea, expected) <= 1e-12,
                "{at_sea} against {expected}"
            );
        }
    }

    #[test]
    fn wrong_normals_are_errors() {
        let w = small_world();
        let d = crate::drainage::build(&w);
        let n = w.climate.mesh.n_cells();
        let mut incomplete = MonthlyNormals::new(&[RUNOFF], n, 1);
        for m in 0..11 {
            incomplete.add(&[&vec![0.0; n]]);
            incomplete.close_month(m);
        }
        let e = build(&w, &d, &incomplete).unwrap_err();
        assert!(e.contains("not complete"), "{e}");
        let e = build(&w, &d, &normals(&w, &["land.snow"], &|_, _| 1.0)).unwrap_err();
        assert!(e.contains("lack") && e.contains(RUNOFF), "{e}");
        let mut other = MonthlyNormals::new(&[RUNOFF], n + 1, 1);
        for m in 0..MONTHS {
            other.add(&[&vec![0.0; n + 1]]);
            other.close_month(m);
        }
        let e = build(&w, &d, &other).unwrap_err();
        assert!(e.contains("cells"), "{e}");
        for bad in [-1e-9, f64::NAN, f64::INFINITY] {
            let e = build(
                &w,
                &d,
                &normals(&w, &[RUNOFF], &|c, m| {
                    if c == 3 && m == 7 { bad } else { 1.0 }
                }),
            )
            .unwrap_err();
            assert!(e.contains("month 7") && e.contains("cell 3"), "{e}");
        }
    }

    #[test]
    fn the_fields_are_published_and_zero_at_sea() {
        let mut w = small_world();
        let fields = register(&mut w.fields).unwrap();
        let d = crate::drainage::build(&w);
        let q = build(&w, &d, &normals(&w, &[RUNOFF], &known(&w))).unwrap();
        publish(&w, &q, &fields);
        let sea = w.fields.read(w.core.terrain.sea);
        let areas = terrain_areas(&w);
        let runoff = w.fields.read(fields.runoff);
        let discharge = w.fields.read(fields.discharge);
        let mut wet = 0;
        for c in 0..sea.len() {
            if sea[c] != 0.0 {
                assert_eq!((runoff[c], discharge[c]), (0.0, 0.0), "sea cell {c}");
                continue;
            }
            assert_eq!(runoff[c], q.annual_runoff[c] / areas[c] * DAY * 1e3);
            assert_eq!(discharge[c], q.annual_flow[c]);
            wet += usize::from(runoff[c] > 0.0);
        }
        assert!(wet > 100, "{wet}");
        for key in [fields.runoff.key(), fields.discharge.key()] {
            assert_eq!(w.fields.first_invalid(key), None);
            assert!(!w.fields.meta(key).spec.persistent);
        }
    }

    #[test]
    fn the_pinned_result_is_unchanged() {
        // The idealized continent on the small world, routed on its
        // elevation, with the known runoff: the bits of the year's flow,
        // taken when the discharge was built (M3 step 5.4).
        const PINNED: u64 = 0xf014_77f6_ec79_ad97;
        let w = small_world();
        let d = crate::drainage::build(&w);
        let q = build(&w, &d, &normals(&w, &[RUNOFF], &known(&w))).unwrap();
        let now = hash(q.annual_flow.iter().map(|v| v.to_bits()));
        let sea = w.fields.read(w.core.terrain.sea);
        let to_sea: f64 = (0..sea.len())
            .filter(|&c| sea[c] != 0.0)
            .map(|c| q.annual_flow[c])
            .sum();
        eprintln!("pinned: {now:#018x}; {to_sea:.1} m3/s reach the sea");
        assert_eq!(now, PINNED, "{now:#018x}");
    }
}
