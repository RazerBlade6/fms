//! A run's climate on the terrain grid, from its monthly normals on the
//! climate grid.
//!
//! [`TerrainClimate::new`] reads four fields of a [`MonthlyNormals`] held on
//! the climate grid (a temperature, [`TerrainClimateSettings::temperature`]:
//! [`TEMPERATURE`] by default, or the land's 2 m air temperature
//! [`crate::normals::TEMPERATURE_2M`]; and [`PRECIPITATION`],
//! [`SOIL_WATER`], [`SNOW`]) and puts each month on the terrain grid with
//! [`fms_climatology::downscale`]:
//!
//! - Land and sea: a terrain cell is land where the world's sea mask says so
//!   (`terrain.sea` is 0), land below sea level in a dry depression included.
//! - Height: each terrain cell's temperature is at its elevation where it is
//!   land, below sea level included, and at 0 where it is sea.
//! - Temperature: [`downscale::temperature`] with one lapse rate
//!   ([`TerrainClimateSettings::lapse_rate`]) for every climate cell, from the
//!   height of the terrain the atmosphere sees in each climate cell to each
//!   terrain cell's height.
//! - Precipitation: [`Spread::Conserving`], so each climate cell's mean over
//!   its children is its normal.
//! - Soil water and snow: [`downscale::land_tile`] with the climate grid's
//!   land fraction, per unit area of land. The soil's wetness is its water
//!   over [`TerrainClimateSettings::soil_capacity`], clamped to 0..=1. Both
//!   are 0 on sea cells.
//! - Köppen: on land cells, [`classify`] of the twelve temperatures (°C) and
//!   of the twelve precipitation rates as totals over Earth's months
//!   ([`monthly_totals`]), with the halves months 0–5 and 6–11
//!   (`half_start = 0`). Sea cells are 0.
//! - Biome: on land cells, [`biome::classify`] of the twelve temperatures
//!   (°C), soil wetnesses and snows above, with
//!   [`TerrainClimateSettings::biome`]'s limits; the summer is dry exactly
//!   when the cell's Köppen class has `s` as its second letter (Cs and Ds).
//!   The moisture index is [`biome::moisture`]'s, NaN on a land cell with no
//!   growing month. Sea cells are 0 in both.
//!
//! Every month and every quantity is computed per terrain cell, so the result
//! does not depend on the thread count.
//!
//! [`register`] adds the fields a map or a viewer reads (the annual means,
//! the Köppen classes and the biomes) and [`TerrainClimate::publish`] writes them. They are
//! registered by whoever runs a climate, not by [`World::new`].

use fms_climatology::biome::{self, Biome, BiomeParams};
use fms_climatology::downscale::{self, Spread};
use fms_climatology::koppen::{Koppen, classify, monthly_totals};
use fms_climatology::monthly::MonthlyNormals;
use fms_fields::{ColorScale, FieldError, FieldId, FieldRegistry, FieldSpec, Location};
use rayon::prelude::*;

use crate::World;

/// Months in a year.
const MONTHS: usize = 12;
/// 0 °C in kelvin.
const ZERO_CELSIUS: f64 = 273.15;

/// The normals' surface air temperature (K).
pub const TEMPERATURE: &str = "atm.surface_air_temperature";
/// The normals' precipitation (mm per 86,400 s, whatever the planet's day).
pub const PRECIPITATION: &str = "atm.precipitation";
/// The normals' soil water of the land tile (kg m⁻², per unit area of the
/// whole climate cell).
pub const SOIL_WATER: &str = "land.soil_water";
/// The normals' snow of the land tile (kg m⁻², per unit area of the whole
/// climate cell).
pub const SNOW: &str = "land.snow";

/// The constants [`TerrainClimate::new`] takes from the run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TerrainClimateSettings {
    /// Lapse rate of the temperature's height correction (K per metre,
    /// positive = colder higher).
    pub lapse_rate: f64,
    /// Capacity of the soil's water (kg m⁻²): soil water over this is the
    /// soil's wetness.
    pub soil_capacity: f64,
    /// The limits of the biome rule.
    pub biome: BiomeParams,
    /// The normals' temperature the climate reads (K): [`TEMPERATURE`], the
    /// surface air's, by default, or the land's 2 m air temperature
    /// ([`crate::normals::TEMPERATURE_2M`]). Brought to each terrain cell's
    /// height along [`lapse_rate`](Self::lapse_rate) either way.
    pub temperature: &'static str,
}

impl TerrainClimateSettings {
    /// The settings with the biome rule's default limits
    /// ([`BiomeParams::default`]), reading the surface air temperature
    /// ([`TEMPERATURE`]).
    pub fn new(lapse_rate: f64, soil_capacity: f64) -> Self {
        Self {
            lapse_rate,
            soil_capacity,
            biome: BiomeParams::default(),
            temperature: TEMPERATURE,
        }
    }
}

/// Whether a Köppen class has a dry summer: `s` is its second letter (Csa,
/// Csb, Csc, Dsa, Dsb, Dsc, Dsd).
pub fn dry_summer(class: Koppen) -> bool {
    matches!(
        class,
        Koppen::Csa
            | Koppen::Csb
            | Koppen::Csc
            | Koppen::Dsa
            | Koppen::Dsb
            | Koppen::Dsc
            | Koppen::Dsd
    )
}

/// A run's climate on the terrain grid, from its monthly normals.
///
/// Monthly arrays are indexed `[month][cell]`, month 0 beginning at the
/// March equinox.
#[derive(Clone, Debug, PartialEq)]
pub struct TerrainClimate {
    /// Per terrain cell: the world's sea mask says land.
    pub land: Vec<bool>,
    /// The height each terrain cell's temperature is at (m): its elevation on
    /// land, 0 on sea.
    pub height: Vec<f64>,
    /// The normals' temperature ([`TerrainClimateSettings::temperature`]) at
    /// the terrain cell's height (K).
    pub temperature: Vec<Vec<f64>>,
    /// Precipitation (mm day⁻¹).
    pub precipitation: Vec<Vec<f64>>,
    /// The soil's wetness, 0..=1 on land, 0 on sea.
    pub soil_wetness: Vec<Vec<f64>>,
    /// Snow (kg m⁻² of land), 0 on sea.
    pub snow: Vec<Vec<f64>>,
    /// [`Koppen::index`] on land, 0 on sea.
    pub koppen: Vec<u8>,
    /// [`Biome::index`] on land, 0 on sea.
    pub biome: Vec<u8>,
    /// The moisture index ([`biome::moisture`]) on land, NaN where a land
    /// cell has no growing month; 0 on sea.
    pub moisture: Vec<f64>,
}

/// The twelve normals of a field, or a sentence naming what is wrong.
fn twelve(normals: &MonthlyNormals, name: &str) -> Result<Vec<Vec<f64>>, String> {
    let field = normals
        .field(name)
        .ok_or_else(|| format!("the monthly normals lack the field {name}"))?;
    normals
        .normals(field)
        .ok_or_else(|| format!("the monthly normals of {name} are not complete"))
}

impl TerrainClimate {
    /// The climate of `normals` (held on `world`'s climate grid) on the
    /// terrain grid.
    ///
    /// `seen_height`: per climate cell, the height (m) of the terrain the
    /// atmosphere sees there, which is the height its surface air temperature
    /// belongs to.
    ///
    /// An error (a sentence) if the normals are not complete, lack a field or
    /// are not on the climate grid, if `seen_height` is not one value per
    /// climate cell, or if a setting is not finite or the soil's capacity not
    /// positive.
    pub fn new(
        world: &World,
        normals: &MonthlyNormals,
        seen_height: &[f64],
        settings: &TerrainClimateSettings,
    ) -> Result<Self, String> {
        let map = &world.two_level;
        let (n_coarse, n_fine) = (map.n_coarse(), map.n_fine());
        if !normals.is_complete() {
            let missing = (0..MONTHS)
                .filter(|&m| normals.years(m) == 0)
                .map(|m| m.to_string())
                .collect::<Vec<_>>()
                .join(", ");
            return Err(format!(
                "the monthly normals are not complete: no year of month {missing}"
            ));
        }
        if normals.cells() != n_coarse {
            return Err(format!(
                "the monthly normals hold {} cells, the climate grid {n_coarse}",
                normals.cells()
            ));
        }
        if seen_height.len() != n_coarse {
            return Err(format!(
                "the seen height holds {} cells, the climate grid {n_coarse}",
                seen_height.len()
            ));
        }
        if !settings.lapse_rate.is_finite() {
            return Err(format!(
                "the lapse rate {} is not finite",
                settings.lapse_rate
            ));
        }
        if !(settings.soil_capacity.is_finite() && settings.soil_capacity > 0.0) {
            return Err(format!(
                "the soil's capacity {} kg m-2 is not a positive number",
                settings.soil_capacity
            ));
        }
        let temperature_normals = twelve(normals, settings.temperature)?;
        let precipitation_normals = twelve(normals, PRECIPITATION)?;
        let soil_normals = twelve(normals, SOIL_WATER)?;
        let snow_normals = twelve(normals, SNOW)?;

        let terrain = world.core.terrain;
        let land: Vec<bool> = world
            .fields
            .read(terrain.sea)
            .iter()
            .map(|&s| s == 0.0)
            .collect();
        let height: Vec<f64> = world
            .fields
            .read(terrain.elevation)
            .iter()
            .zip(&land)
            .map(|(&z, &l)| if l { z } else { 0.0 })
            .collect();
        let land_fraction = world.fields.read(terrain.land_fraction).to_vec();
        let lapse = vec![settings.lapse_rate; n_coarse];

        let per_month = |f: &dyn Fn(&[f64], &mut [f64]), normals: &[Vec<f64>]| {
            normals
                .iter()
                .map(|coarse| {
                    let mut fine = vec![0.0; n_fine];
                    f(coarse, &mut fine);
                    fine
                })
                .collect::<Vec<_>>()
        };
        let temperature = per_month(
            &|coarse, fine| downscale::temperature(map, coarse, &lapse, seen_height, &height, fine),
            &temperature_normals,
        );
        let precipitation = per_month(
            &|coarse, fine| downscale::spread(map, Spread::Conserving, coarse, fine),
            &precipitation_normals,
        );
        let capacity = settings.soil_capacity;
        let soil_wetness = per_month(
            &|coarse, fine| {
                downscale::land_tile(map, coarse, &land_fraction, fine);
                fine.par_iter_mut().zip(&land).for_each(|(v, &l)| {
                    *v = if l {
                        (*v / capacity).clamp(0.0, 1.0)
                    } else {
                        0.0
                    }
                });
            },
            &soil_normals,
        );
        let snow = per_month(
            &|coarse, fine| {
                downscale::land_tile(map, coarse, &land_fraction, fine);
                fine.par_iter_mut()
                    .zip(&land)
                    .filter(|(_, l)| !**l)
                    .for_each(|(v, _)| *v = 0.0);
            },
            &snow_normals,
        );

        let params = settings.biome;
        let classes: Vec<(u8, u8, f64)> = (0..n_fine)
            .into_par_iter()
            .map(|c| {
                if !land[c] {
                    return (0, 0, 0.0);
                }
                let of = |months: &[Vec<f64>]| -> [f64; MONTHS] {
                    std::array::from_fn(|m| months[m][c])
                };
                let t = of(&temperature).map(|t| t - ZERO_CELSIUS);
                let class = classify(&t, &monthly_totals(&of(&precipitation)), 0);
                let (wetness, snow) = (of(&soil_wetness), of(&snow));
                let year = biome::Climate {
                    temperature: &t,
                    soil_wetness: &wetness,
                    snow: &snow,
                    dry_summer: dry_summer(class),
                };
                let moisture = biome::moisture(&year, &params).unwrap_or(f64::NAN);
                (
                    class.index(),
                    biome::classify(&year, &params).index(),
                    moisture,
                )
            })
            .collect();
        let koppen = classes.iter().map(|c| c.0).collect();
        let biome = classes.iter().map(|c| c.1).collect();
        let moisture = classes.iter().map(|c| c.2).collect();

        Ok(Self {
            land,
            height,
            temperature,
            precipitation,
            soil_wetness,
            snow,
            koppen,
            biome,
            moisture,
        })
    }

    /// The plain mean of twelve months, per cell: their sum, month 0 first,
    /// over their number.
    ///
    /// # Panics
    /// If `months` is empty or its months differ in length.
    pub fn annual(months: &[Vec<f64>]) -> Vec<f64> {
        assert!(!months.is_empty(), "a mean needs at least one month");
        let n = months[0].len();
        assert!(
            months.iter().all(|m| m.len() == n),
            "every month holds one value per cell"
        );
        let count = months.len() as f64;
        (0..n)
            .into_par_iter()
            .map(|c| months.iter().map(|m| m[c]).sum::<f64>() / count)
            .collect()
    }

    /// Each class's share of the land's area (terrain-cell areas), all thirty
    /// in [`Koppen::ALL`]'s order. All zeros where there is no land.
    pub fn koppen_shares(&self, world: &World) -> Vec<(Koppen, f64)> {
        let areas = &world.terrain.geometry.cell_areas;
        let mut sums = [0.0; 30];
        let mut land = 0.0;
        for ((&class, &is_land), &a) in self.koppen.iter().zip(&self.land).zip(areas) {
            if is_land {
                land += a;
                if let Some(k) = Koppen::from_index(class) {
                    sums[usize::from(k.index()) - 1] += a;
                }
            }
        }
        Koppen::ALL
            .iter()
            .zip(sums)
            .map(|(&k, s)| (k, if land > 0.0 { s / land } else { 0.0 }))
            .collect()
    }

    /// Each biome's share of the land's area (terrain-cell areas), all twelve
    /// in [`Biome::ALL`]'s order. All zeros where there is no land.
    pub fn biome_shares(&self, world: &World) -> Vec<(Biome, f64)> {
        let areas = &world.terrain.geometry.cell_areas;
        let mut sums = [0.0; 12];
        let mut land = 0.0;
        for ((&class, &is_land), &a) in self.biome.iter().zip(&self.land).zip(areas) {
            if is_land {
                land += a;
                if let Some(b) = Biome::from_index(class) {
                    sums[usize::from(b.index()) - 1] += a;
                }
            }
        }
        Biome::ALL
            .iter()
            .zip(sums)
            .map(|(&b, s)| (b, if land > 0.0 { s / land } else { 0.0 }))
            .collect()
    }

    /// Write the annual means, the Köppen classes and the biomes into the
    /// fields [`register`] added to `world`'s registry.
    pub fn publish(&self, world: &World, fields: &ClimateFields) {
        world
            .fields
            .write(fields.temperature)
            .copy_from_slice(&Self::annual(&self.temperature));
        world
            .fields
            .write(fields.precipitation)
            .copy_from_slice(&Self::annual(&self.precipitation));
        for (out, &k) in world
            .fields
            .write(fields.koppen)
            .iter_mut()
            .zip(&self.koppen)
        {
            *out = f64::from(k);
        }
        for (out, &b) in world.fields.write(fields.biome).iter_mut().zip(&self.biome) {
            *out = f64::from(b);
        }
    }
}

/// Handles to the terrain-grid climate's fields.
#[derive(Clone, Copy, Debug)]
pub struct ClimateFields {
    /// Annual mean surface air temperature at the terrain's height (K).
    pub temperature: FieldId<f64>,
    /// Annual mean precipitation (mm day⁻¹).
    pub precipitation: FieldId<f64>,
    /// Köppen–Geiger class ([`Koppen::index`]), 0 on sea.
    pub koppen: FieldId<f64>,
    /// Biome ([`Biome::index`]), 0 on sea.
    pub biome: FieldId<f64>,
}

/// Register the terrain-grid climate's fields: `climate.temperature`,
/// `climate.precipitation`, `climate.koppen` and `climate.biome`, on terrain
/// cells, not
/// persistent. Called by whoever runs a climate.
pub fn register(fields: &mut FieldRegistry) -> Result<ClimateFields, FieldError> {
    let derived = |name, description, units| FieldSpec {
        description,
        persistent: false,
        ..FieldSpec::new(name, units, Location::TERRAIN_CELLS)
    };
    Ok(ClimateFields {
        temperature: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 500.0)),
                color_scale: ColorScale::Temperature,
                ..derived(
                    "climate.temperature",
                    "Annual mean surface air temperature at the terrain's height",
                    "K",
                )
            },
            0.0,
        )?,
        precipitation: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 1000.0)),
                color_scale: ColorScale::Moisture,
                ..derived(
                    "climate.precipitation",
                    "Annual mean precipitation",
                    "mm day-1",
                )
            },
            0.0,
        )?,
        koppen: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 30.0)),
                color_scale: ColorScale::Categorical,
                ..derived(
                    "climate.koppen",
                    "Koppen-Geiger class (1 to 30, Peel et al. 2007); 0 on sea",
                    "",
                )
            },
            0.0,
        )?,
        biome: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 12.0)),
                color_scale: ColorScale::Categorical,
                ..derived("climate.biome", "Biome (1 to 12); 0 on sea", "")
            },
            0.0,
        )?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::WorldConfig;
    use crate::normals::TEMPERATURE_2M;
    use fms_grid::coords::to_lat_lon;
    use std::collections::BTreeSet;

    const LAPSE: f64 = 6.5e-3;
    const CAPACITY: f64 = 150.0;

    fn settings() -> TerrainClimateSettings {
        TerrainClimateSettings::new(LAPSE, CAPACITY)
    }

    fn small_world() -> World {
        World::new(WorldConfig {
            terrain_frequency: 20,
            climate_frequency: 8,
            ..WorldConfig::default()
        })
    }

    /// Latitude and longitude (radians) of each cell of a grid.
    fn lat_lon(grid: &crate::Grid) -> Vec<(f64, f64)> {
        grid.mesh
            .cell_centers()
            .iter()
            .map(|&p| to_lat_lon(p))
            .collect()
    }

    /// A terrain from a function of latitude and longitude (radians).
    fn set_terrain(world: &mut World, f: impl Fn(f64, f64) -> f64) {
        let elevation = lat_lon(&world.terrain)
            .into_iter()
            .map(|(lat, lon)| f(lat, lon))
            .collect();
        world.set_elevation(elevation);
    }

    /// The height the atmosphere sees: the climate cells' mean surface height.
    fn seen(world: &World) -> Vec<f64> {
        world
            .fields
            .read(world.core.terrain.surface_height)
            .to_vec()
    }

    /// Per climate cell `c` and month `m`: temperature (K), precipitation
    /// (mm/day), soil water and snow (kg m⁻² of the whole cell).
    type Climate<'a> = &'a dyn Fn(usize, usize) -> [f64; 4];

    /// Normals of one year whose every month is `climate`.
    fn normals_of(world: &World, climate: Climate) -> MonthlyNormals {
        let n = world.climate.mesh.n_cells();
        let mut normals =
            MonthlyNormals::new(&[TEMPERATURE, PRECIPITATION, SOIL_WATER, SNOW], n, 1);
        for m in 0..MONTHS {
            let values: Vec<[f64; 4]> = (0..n).map(|c| climate(c, m)).collect();
            let columns: Vec<Vec<f64>> = (0..4)
                .map(|k| values.iter().map(|v| v[k]).collect())
                .collect();
            let sample: Vec<&[f64]> = columns.iter().map(Vec::as_slice).collect();
            normals.add(&sample);
            normals.close_month(m);
        }
        normals
    }

    /// The seasonal cycle: positive in months 0–5 (the north's summer half).
    fn season(m: usize) -> f64 {
        fms_math::sin(std::f64::consts::TAU * (m as f64 + 0.5) / 12.0)
    }

    /// A synthetic climate on `world`: a function of the climate cells'
    /// latitude and the month, with the temperature at the seen height.
    fn synthetic(world: &World) -> MonthlyNormals {
        let ll = lat_lon(&world.climate);
        let seen = seen(world);
        let land = world.fields.read(world.core.terrain.land_fraction).to_vec();
        normals_of(world, &|c, m| {
            let (lat, _) = ll[c];
            let s = fms_math::sin(lat);
            let t = 300.0 - 45.0 * s * s + 12.0 * s * season(m) - LAPSE * seen[c];
            let wet = 0.5
                + 6.0 * fms_math::exp(-(lat / 0.25) * (lat / 0.25))
                + 2.5 * fms_math::exp(-((lat.abs() - 0.85) / 0.2) * ((lat.abs() - 0.85) / 0.2));
            let p = wet * (1.0 + 0.6 * s * season(m));
            let soil = land[c] * (40.0 + 30.0 * wet);
            let snow = land[c] * (20.0 * (s * s - 0.3) * (1.0 - season(m) * s.signum())).max(0.0);
            [t, p, soil, snow]
        })
    }

    fn hash(values: &[f64]) -> u64 {
        values.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, v| {
            (h ^ v.to_bits()).wrapping_mul(0x0100_0000_01b3)
        })
    }

    /// FNV-1a over bytes.
    fn hash_bytes(values: &[u8]) -> u64 {
        values.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &v| {
            (h ^ u64::from(v)).wrapping_mul(0x0100_0000_01b3)
        })
    }

    fn bits(values: &[Vec<f64>]) -> Vec<Vec<u64>> {
        values
            .iter()
            .map(|v| v.iter().map(|x| x.to_bits()).collect())
            .collect()
    }

    // 1.
    #[test]
    fn a_climate_linear_in_height_is_recovered_at_every_cells_height() {
        let mut w = small_world();
        set_terrain(&mut w, |lat, lon| {
            if fms_math::cos(lon) > 0.1 {
                50.0 + 6500.0 * (0.5 + 0.5 * fms_math::sin(4.0 * lon + 2.0 * lat))
            } else {
                -3000.0
            }
        });
        let seen = seen(&w);
        let t0 = |m: usize| 302.0 + 10.0 * season(m);
        let rain = 3.0;
        let normals = normals_of(&w, &|c, m| [t0(m) - LAPSE * seen[c], rain, 0.0, 0.0]);
        let tc = TerrainClimate::new(&w, &normals, &seen, &settings()).unwrap();
        let mut largest: f64 = 0.0;
        for m in 0..MONTHS {
            for (c, &t) in tc.temperature[m].iter().enumerate() {
                largest = largest.max((t - (t0(m) - LAPSE * tc.height[c])).abs());
            }
            for &p in &tc.precipitation[m] {
                assert!((p - rain).abs() <= 1e-12 * rain, "{p}");
            }
        }
        assert!(largest < 1e-9, "{largest:e}");
        let mut classes = BTreeSet::new();
        let mut land_cells = 0;
        for c in 0..tc.land.len() {
            if !tc.land[c] {
                assert_eq!(tc.height[c], 0.0);
                continue;
            }
            land_cells += 1;
            let elevation = w.fields.read(w.core.terrain.elevation)[c];
            assert_eq!(tc.height[c], elevation);
            let t: [f64; 12] = std::array::from_fn(|m| t0(m) - LAPSE * tc.height[c] - ZERO_CELSIUS);
            let expected = classify(&t, &monthly_totals(&[rain; 12]), 0);
            assert_eq!(tc.koppen[c], expected.index(), "cell {c}");
            classes.insert(expected.code());
        }
        eprintln!("{land_cells} land cells, classes {classes:?}");
        assert!(classes.len() >= 5, "{classes:?}");
    }

    /// The cell each terrain cell becomes with the hemispheres swapped.
    fn mirror(grid: &crate::Grid) -> Vec<usize> {
        let perm: Vec<usize> = grid
            .mesh
            .cell_centers()
            .iter()
            .map(|&p| {
                let mut q = p;
                q.z = -q.z;
                grid.locator.locate(&grid.mesh, q) as usize
            })
            .collect();
        let mut seen = vec![false; perm.len()];
        for &i in &perm {
            assert!(!seen[i], "the mirror is not a permutation");
            seen[i] = true;
        }
        perm
    }

    // 2.
    #[test]
    fn mirrored_seasons_give_the_same_class_at_mirrored_latitudes() {
        // The terrain is a function of |latitude| and longitude, the
        // temperature's seasonal cycle is opposite in the two hemispheres and
        // the rain falls in summer. `TwoLevelMap` breaks a terrain centre's
        // tie between climate centres by a rule that commutes with the
        // mirror, so the climate grid's surface height and the conserving
        // spread mirror but for terrain centres on the equator tied between a
        // climate cell and its own mirror image. Measured when the rule was
        // adopted (2026-12-03): no terrain cell differs in class from its
        // mirror, of 11 classes present (12 cells, 0.75% of the land's area,
        // before it, when round-off chose the parent of a tied centre).
        let mut w = small_world();
        set_terrain(&mut w, |lat, lon| {
            let a = lat.abs();
            if fms_math::cos(lon) > 0.2 && a < 1.25 {
                100.0
                    + 2800.0
                        * fms_math::sin(3.0 * lon)
                        * fms_math::sin(3.0 * lon)
                        * fms_math::cos(a)
            } else {
                -3000.0
            }
        });
        let normals = synthetic(&w);
        let tc = TerrainClimate::new(&w, &normals, &seen(&w), &settings()).unwrap();
        let mf = mirror(&w.terrain);
        let areas = &w.terrain.geometry.cell_areas;
        let (mut land, mut differ, mut cells) = (0.0, 0.0, 0);
        let mut classes = BTreeSet::new();
        for g in 0..mf.len() {
            if !(tc.land[g] || tc.land[mf[g]]) {
                continue;
            }
            land += areas[g];
            classes.insert(tc.koppen[g]);
            if tc.koppen[g] != tc.koppen[mf[g]] {
                differ += areas[g];
                cells += 1;
            }
        }
        let share = differ / land;
        eprintln!(
            "mirror: {cells} cells, {:.3}% of the land area, differ in class; classes {classes:?}",
            100.0 * share
        );
        assert!(classes.len() >= 4, "{classes:?}");
        assert_eq!(cells, 0, "{share}");
    }

    // 3.
    #[test]
    fn precipitation_keeps_each_climate_cells_normal() {
        let mut w = small_world();
        w.set_idealized_continent();
        let normals = synthetic(&w);
        let tc = TerrainClimate::new(&w, &normals, &seen(&w), &settings()).unwrap();
        let p = normals
            .normals(normals.field(PRECIPITATION).unwrap())
            .unwrap();
        let mut largest: f64 = 0.0;
        for (fine, normal) in tc.precipitation.iter().zip(&p) {
            let mut mean = vec![0.0; w.two_level.n_coarse()];
            w.two_level.restrict_mean(fine, &mut mean);
            for (a, b) in mean.iter().zip(normal) {
                largest = largest.max((a - b).abs() / b.abs());
            }
        }
        assert!(largest < 1e-12, "{largest:e}");
    }

    // 4.
    #[test]
    fn sea_cells_are_empty_and_land_cells_classed_in_any_climate() {
        let mut w = small_world();
        w.set_idealized_continent();
        let land = w.fields.read(w.core.terrain.land_fraction).to_vec();
        let climates: [(f64, f64); 4] = [(290.0, 2.0), (150.0, 1.0), (340.0, 10.0), (300.0, 0.0)];
        let mut seen_classes = BTreeSet::new();
        for (t, p) in climates {
            let normals = normals_of(&w, &|c, m| {
                [t + 5.0 * season(m), p, 100.0 * land[c], 50.0 * land[c]]
            });
            let tc = TerrainClimate::new(&w, &normals, &seen(&w), &settings()).unwrap();
            assert!(tc.land.iter().any(|&l| l) && tc.land.iter().any(|&l| !l));
            for c in 0..tc.land.len() {
                if tc.land[c] {
                    assert!((1..=30).contains(&tc.koppen[c]), "{}", tc.koppen[c]);
                    seen_classes.insert(Koppen::from_index(tc.koppen[c]).unwrap().code());
                } else {
                    assert_eq!(tc.koppen[c], 0);
                    for m in 0..MONTHS {
                        assert_eq!(tc.soil_wetness[m][c], 0.0);
                        assert_eq!(tc.snow[m][c], 0.0);
                    }
                }
            }
        }
        // The very cold climate is frost, the rainless one desert.
        assert!(
            seen_classes.contains("EF") && seen_classes.contains("BWh"),
            "{seen_classes:?}"
        );
    }

    // 5.
    #[test]
    fn uniform_soil_water_of_the_land_is_its_wetness_on_every_land_cell() {
        let mut w = small_world();
        w.set_idealized_continent();
        let land = w.fields.read(w.core.terrain.land_fraction).to_vec();
        for (per_land, wetness) in [(60.0, 0.4), (450.0, 1.0)] {
            let normals = normals_of(&w, &|c, _| [288.0, 2.0, per_land * land[c], 0.0]);
            let tc = TerrainClimate::new(&w, &normals, &seen(&w), &settings()).unwrap();
            for m in 0..MONTHS {
                for (c, &v) in tc.soil_wetness[m].iter().enumerate() {
                    if tc.land[c] {
                        assert!((v - wetness).abs() < 1e-12, "{v}");
                        assert!(v <= 1.0);
                    }
                }
            }
        }
    }

    // 6.
    #[test]
    fn incomplete_normals_and_a_missing_field_are_errors() {
        let mut w = small_world();
        w.set_idealized_continent();
        let n = w.climate.mesh.n_cells();
        let fields = [TEMPERATURE, PRECIPITATION, SOIL_WATER, SNOW];
        let zeros = vec![0.0; n];
        let mut incomplete = MonthlyNormals::new(&fields, n, 1);
        for m in 0..11 {
            incomplete.add(&[&zeros, &zeros, &zeros, &zeros]);
            incomplete.close_month(m);
        }
        let e = TerrainClimate::new(&w, &incomplete, &seen(&w), &settings()).unwrap_err();
        assert!(e.contains("not complete") && e.contains("11"), "{e}");

        let mut lacking = MonthlyNormals::new(&[TEMPERATURE, PRECIPITATION, SOIL_WATER], n, 1);
        for m in 0..MONTHS {
            lacking.add(&[&zeros, &zeros, &zeros]);
            lacking.close_month(m);
        }
        let e = TerrainClimate::new(&w, &lacking, &seen(&w), &settings()).unwrap_err();
        assert!(e.contains("lack") && e.contains(SNOW), "{e}");
    }

    // 7.
    #[test]
    fn the_result_does_not_depend_on_the_thread_count() {
        // A world is not `Sync`: each pool builds its own.
        let run = || {
            let mut w = small_world();
            w.set_idealized_continent();
            let tc = TerrainClimate::new(&w, &synthetic(&w), &seen(&w), &settings()).unwrap();
            let mut out = Vec::new();
            for months in [
                &tc.temperature,
                &tc.precipitation,
                &tc.soil_wetness,
                &tc.snow,
            ] {
                out.extend(bits(months));
            }
            out.push(tc.koppen.iter().map(|&k| u64::from(k)).collect());
            out.push(tc.biome.iter().map(|&b| u64::from(b)).collect());
            out.push(tc.moisture.iter().map(|x| x.to_bits()).collect());
            out.push(
                TerrainClimate::annual(&tc.temperature)
                    .iter()
                    .map(|x| x.to_bits())
                    .collect(),
            );
            out
        };
        let pool = |n| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap()
        };
        assert_eq!(pool(1).install(run), pool(4).install(run));
    }

    // 8.
    #[test]
    fn the_pinned_result_is_unchanged() {
        // The idealized continent on the small world with the synthetic
        // climate. The Köppen classes (as `f64`) and the annual temperature
        // were taken when the stage was built (M3 steps 1.3 and 3.2); the
        // biomes and the Köppen classes as bytes when the biomes were added
        // (M3 step 4.2). The second hash of the classes exists because the
        // first is of their values as `f64`, whose low 48 bits are zero for a
        // small integer: only its top 16 bits depend on the classes. The
        // byte hashes are FNV-1a over the indices. The classes and the
        // temperature were re-taken when `TwoLevelMap` began to break parent
        // ties by position (M3, 2026-12-03).
        const PINNED: [u64; 4] = [
            0x1e42_0b09_70a6_8c6d,
            0xe6e8_08d6_adc6_5719,
            0xd5d3_d71e_5405_2605,
            0xb85f_a3ef_e639_86e0,
        ];
        let mut w = small_world();
        w.set_idealized_continent();
        let tc = TerrainClimate::new(&w, &synthetic(&w), &seen(&w), &settings()).unwrap();
        let classes: Vec<f64> = tc.koppen.iter().map(|&k| f64::from(k)).collect();
        let now = [
            hash(&classes),
            hash(&TerrainClimate::annual(&tc.temperature)),
            hash_bytes(&tc.biome),
            hash_bytes(&tc.koppen),
        ];
        let shares: Vec<_> = tc
            .koppen_shares(&w)
            .into_iter()
            .filter(|&(_, s)| s > 0.0)
            .map(|(k, s)| format!("{} {:.3}", k.code(), s))
            .collect();
        let biome_shares: Vec<_> = tc
            .biome_shares(&w)
            .into_iter()
            .filter(|&(_, s)| s > 0.0)
            .map(|(b, s)| format!("{} {:.3}", b.key(), s))
            .collect();
        eprintln!("pinned: {now:#018x?}; classes {shares:?}; biomes {biome_shares:?}");
        assert_eq!(now, PINNED, "{now:#018x?}");
    }

    // 9.
    #[test]
    fn the_shares_sum_to_one_over_land_and_are_zero_without_it() {
        let mut w = small_world();
        let ocean = TerrainClimate::new(&w, &synthetic(&w), &seen(&w), &settings()).unwrap();
        assert!(ocean.land.iter().all(|&l| !l));
        let shares = ocean.koppen_shares(&w);
        assert_eq!(shares.len(), 30);
        assert!(shares.iter().all(|&(_, s)| s == 0.0));
        let biomes = ocean.biome_shares(&w);
        assert_eq!(biomes.len(), 12);
        assert!(biomes.iter().all(|&(_, s)| s == 0.0));
        w.set_idealized_continent();
        let tc = TerrainClimate::new(&w, &synthetic(&w), &seen(&w), &settings()).unwrap();
        let shares = tc.koppen_shares(&w);
        assert_eq!(shares.iter().map(|s| s.0).collect::<Vec<_>>(), Koppen::ALL);
        let total: f64 = shares.iter().map(|s| s.1).sum();
        assert!((total - 1.0).abs() < 1e-12, "{total}");
        let biomes = tc.biome_shares(&w);
        assert_eq!(biomes.iter().map(|s| s.0).collect::<Vec<_>>(), Biome::ALL);
        let total: f64 = biomes.iter().map(|s| s.1).sum();
        assert!((total - 1.0).abs() < 1e-12, "{total}");
    }

    #[test]
    fn publish_writes_the_annual_means_and_classes() {
        let mut w = small_world();
        w.set_idealized_continent();
        let fields = register(&mut w.fields).unwrap();
        let tc = TerrainClimate::new(&w, &synthetic(&w), &seen(&w), &settings()).unwrap();
        tc.publish(&w, &fields);
        assert_eq!(
            *w.fields.read(fields.temperature),
            TerrainClimate::annual(&tc.temperature)[..]
        );
        assert_eq!(
            *w.fields.read(fields.precipitation),
            TerrainClimate::annual(&tc.precipitation)[..]
        );
        let k = w.fields.read(fields.koppen);
        assert!(k.iter().zip(&tc.koppen).all(|(&a, &b)| a == f64::from(b)));
        let b = w.fields.read(fields.biome);
        assert!(b.iter().zip(&tc.biome).all(|(&a, &b)| a == f64::from(b)));
        for key in [
            fields.temperature.key(),
            fields.precipitation.key(),
            fields.koppen.key(),
            fields.biome.key(),
        ] {
            assert_eq!(w.fields.first_invalid(key), None);
        }
    }

    // 10.
    #[test]
    fn each_land_cells_biome_follows_the_rule_on_its_own_months() {
        let mut w = small_world();
        w.set_idealized_continent();
        let tc = TerrainClimate::new(&w, &synthetic(&w), &seen(&w), &settings()).unwrap();
        let params = BiomeParams::default();
        let mut found = BTreeSet::new();
        for c in 0..tc.land.len() {
            if !tc.land[c] {
                assert_eq!((tc.biome[c], tc.moisture[c]), (0, 0.0));
                continue;
            }
            let of = |months: &[Vec<f64>]| -> [f64; 12] { std::array::from_fn(|m| months[m][c]) };
            let t = of(&tc.temperature).map(|t| t - ZERO_CELSIUS);
            let (wetness, snow) = (of(&tc.soil_wetness), of(&tc.snow));
            let class = Koppen::from_index(tc.koppen[c]).unwrap();
            let year = biome::Climate {
                temperature: &t,
                soil_wetness: &wetness,
                snow: &snow,
                dry_summer: class.code().as_bytes()[1] == b's',
            };
            let expected = biome::classify(&year, &params);
            assert_eq!(tc.biome[c], expected.index(), "cell {c}");
            match biome::moisture(&year, &params) {
                Some(m) => assert_eq!(tc.moisture[c].to_bits(), m.to_bits()),
                None => assert!(tc.moisture[c].is_nan()),
            }
            found.insert(expected.key());
        }
        eprintln!("biomes {found:?}");
        assert!(found.len() >= 4, "{found:?}");
    }

    /// Flat land at 100 m east of 72° W and west of 72° E, sea elsewhere.
    fn flat_world() -> World {
        let mut w = small_world();
        set_terrain(&mut w, |_, lon| {
            if fms_math::cos(lon) > 0.3 {
                100.0
            } else {
                -3000.0
            }
        });
        w
    }

    // 11.
    #[test]
    fn uniform_wet_and_rainless_climates_are_one_biome_each() {
        let w = flat_world();
        let land = w.fields.read(w.core.terrain.land_fraction).to_vec();
        for (rain, wetness, expected) in [
            (8.0, 1.0, Biome::TropicalRainforest),
            (0.0, 0.0, Biome::HotDesert),
        ] {
            let normals = normals_of(&w, &|c, _| [300.0, rain, wetness * CAPACITY * land[c], 0.0]);
            let tc = TerrainClimate::new(&w, &normals, &seen(&w), &settings()).unwrap();
            assert!(tc.land.iter().filter(|&&l| l).count() > 100);
            for c in 0..tc.land.len() {
                let want = if tc.land[c] { expected.index() } else { 0 };
                assert_eq!(tc.biome[c], want, "cell {c}");
            }
            let shares = tc.biome_shares(&w);
            assert_eq!(shares[usize::from(expected.index()) - 1].1, 1.0);
        }
    }

    // 12.
    #[test]
    fn a_dry_summer_is_koppens() {
        // A summer half (months 0–5) 16 K warmer than the winter half, the
        // soil at half the free-evaporation share (moisture 0.5, between the
        // shrubland and forest limits). With winter rain and a dry summer the
        // land is Csa and Mediterranean; with the same rain every month, Cfa
        // and temperate grassland.
        let w = flat_world();
        let land = w.fields.read(w.core.terrain.land_fraction).to_vec();
        let wetness = 0.5 * BiomeParams::default().free_evaporation;
        let summer_rain = |m: usize| if m < 6 { 0.2 } else { 3.0 };
        let even_rain = |_: usize| 3.0;
        type Rain<'a> = &'a dyn Fn(usize) -> f64;
        let cases: [(Rain, Koppen, Biome); 2] = [
            (&summer_rain, Koppen::Csa, Biome::Mediterranean),
            (&even_rain, Koppen::Cfa, Biome::TemperateGrassland),
        ];
        for (rain, class, expected) in cases {
            let normals = normals_of(&w, &|c, m| {
                [
                    288.0 + 8.0 * season(m),
                    rain(m),
                    wetness * CAPACITY * land[c],
                    0.0,
                ]
            });
            let tc = TerrainClimate::new(&w, &normals, &seen(&w), &settings()).unwrap();
            for c in (0..tc.land.len()).filter(|&c| tc.land[c]) {
                assert_eq!(tc.koppen[c], class.index(), "cell {c}");
                assert_eq!(dry_summer(class), class == Koppen::Csa);
                assert!((tc.moisture[c] - 0.5).abs() < 1e-12, "{}", tc.moisture[c]);
                assert_eq!(tc.biome[c], expected.index(), "cell {c}");
            }
        }
        let dry: Vec<&str> = Koppen::ALL
            .iter()
            .filter(|&&k| dry_summer(k))
            .map(|k| k.code())
            .collect();
        assert_eq!(dry, ["Csa", "Csb", "Csc", "Dsa", "Dsb", "Dsc", "Dsd"]);
    }

    #[test]
    fn the_climate_reads_the_temperature_its_settings_name() {
        // The surface air tropical and the 2 m air below freezing, under the
        // same rain: the classes follow the temperature chosen, and reading
        // the 2 m temperature is the climate of normals whose surface air
        // temperature is it.
        let mut w = small_world();
        w.set_idealized_continent();
        let n = w.climate.mesh.n_cells();
        let seen = seen(&w);
        let fields = [TEMPERATURE, PRECIPITATION, SOIL_WATER, SNOW, TEMPERATURE_2M];
        let air = |c: usize| 300.0 - LAPSE * seen[c];
        let cold = |c: usize| 250.0 - LAPSE * seen[c];
        let both = |surface_air: &dyn Fn(usize) -> f64, extra: bool| {
            let mut normals = MonthlyNormals::new(&fields[..if extra { 5 } else { 4 }], n, 1);
            let columns: Vec<Vec<f64>> = vec![
                (0..n).map(surface_air).collect(),
                vec![8.0; n],
                vec![100.0; n],
                vec![0.0; n],
                (0..n).map(cold).collect(),
            ];
            let sample: Vec<&[f64]> = columns
                .iter()
                .take(normals.fields().len())
                .map(Vec::as_slice)
                .collect();
            for m in 0..MONTHS {
                normals.add(&sample);
                normals.close_month(m);
            }
            normals
        };
        let normals = both(&air, true);
        let surface_air = TerrainClimate::new(&w, &normals, &seen, &settings()).unwrap();
        let two_metres = TerrainClimateSettings {
            temperature: TEMPERATURE_2M,
            ..settings()
        };
        let screen = TerrainClimate::new(&w, &normals, &seen, &two_metres).unwrap();
        let land: Vec<usize> = (0..surface_air.land.len())
            .filter(|&c| surface_air.land[c])
            .collect();
        assert!(!land.is_empty());
        // Tropical but on the highest ground; ice cap everywhere.
        let tropical = land
            .iter()
            .filter(|&&c| surface_air.koppen[c] == Koppen::Af.index())
            .count();
        assert!(2 * tropical > land.len(), "{tropical} of {}", land.len());
        for &c in &land {
            assert_eq!(screen.koppen[c], Koppen::EF.index(), "{c}");
        }
        let as_surface_air =
            TerrainClimate::new(&w, &both(&cold, false), &seen, &settings()).unwrap();
        // Bit for bit (the moisture index is NaN where nothing grows).
        let b = as_surface_air;
        assert_eq!(bits(&screen.temperature), bits(&b.temperature));
        assert_eq!(bits(&screen.precipitation), bits(&b.precipitation));
        assert_eq!((&screen.koppen, &screen.biome), (&b.koppen, &b.biome));
        assert_eq!(
            bits(std::slice::from_ref(&screen.moisture)),
            bits(std::slice::from_ref(&b.moisture))
        );
        // Without the field it reads, an error naming it.
        let e = TerrainClimate::new(&w, &both(&air, false), &seen, &two_metres).unwrap_err();
        assert!(e.contains(TEMPERATURE_2M), "{e}");
    }
}
