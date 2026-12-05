//! Terrain: elevation on the terrain grid, and the fields derived from it on
//! both grids (slope and the sea mask, and the climate grid's sub-grid
//! statistics).
//!
//! Elevation is the saved state; everything else is recomputed by
//! [`World::set_elevation`] whenever it changes.
//!
//! A terrain's heights (a heightmap's, the idealized continent's, the blank
//! ocean's floor) are in their own datum; the world's sea level `L`, in that
//! datum, is subtracted from them to give the elevation, the height above
//! sea level ([`World::set_heights`]). `L` is given, 0 by default, or placed
//! so that the sea covers the planet's ocean fraction
//! ([`fms_worldgen::place_sea_level`]).
//!
//! A heightmap or the idealized continent may be turned on the sphere
//! first ([`NorthPole`], [`fms_worldgen::Turn`]): the world's cells read the
//! terrain at their points rotated into the terrain's frame. The sea level
//! is applied after the turn, as for an unturned terrain.
//!
//! A heightmap terrain may have a bedrock: a second raster of the relief
//! under the world's land ice, read and turned as the heightmap is. Where the
//! land's surface stands above it, the land is ice; the climate grid's cells
//! whose land is mostly ice start as ice sheets ([`World::land_ice`],
//! [`LandIce`]). The surface stays the heightmap's.

use std::path::{Path, PathBuf};
use std::time::Instant;

use fms_fields::{ColorScale, FieldError, FieldId, FieldRegistry, FieldSpec, Location};
use fms_worldgen::subgrid::{slope, smooth_height, surface_height};
use fms_worldgen::turn::check_north_pole;
use fms_worldgen::{
    Continent, HeightmapError, LoadOptions, Reduce, SeaMask, TerrainStats, Turn, place_sea_level,
};

use crate::World;

/// Elevation of a world with no terrain yet: a uniform ocean floor (m), about
/// Earth's mean ocean depth.
pub const BLANK_OCEAN_ELEVATION: f64 = -4000.0;

/// Pixels per terrain-cell spacing to keep when reading a heightmap. Finer
/// files are box-averaged down to this while loading; ~16 pixels per cell is
/// plenty for a good cell mean.
const PIXELS_PER_CELL_SPACING: f64 = 4.0;

/// Smoothing passes for the terrain the atmosphere sees. On Earth at 10k
/// cells, ten bring the persistent σ-coordinate wind error from 5.7 to
/// 0.87 m/s, near the 0.58 of forty, for 9% of the highest cell's height
/// ([`smooth_height`]; `docs/climate/OBSERVATIONS.md` O-30).
pub const SURFACE_SMOOTHING_PASSES: usize = 10;

/// The least thickness (m) of land ice: a terrain cell is ice where its
/// surface stands more than this above its bedrock ([`World::land_ice`]).
pub const ICE_MIN_THICKNESS: f64 = 1.0;

/// The least share of a climate cell's land that is ice for the cell to
/// start as an ice sheet ([`World::land_ice`]).
pub const ICE_MIN_SHARE: f64 = 0.5;

/// How a world's sea level is set.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SeaLevel {
    /// Given: the level (m, in the terrain heights' datum). The default is
    /// 0, the heights as they are.
    Given(f64),
    /// Placed so that the sea's share of the sphere is as near the planet's
    /// [`ocean_fraction`](fms_planet::PlanetParams::ocean_fraction) as the
    /// terrain grid allows.
    Placed,
}

impl Default for SeaLevel {
    fn default() -> Self {
        SeaLevel::Given(0.0)
    }
}

/// The point of a terrain, in the terrain's own latitude and longitude
/// (degrees), that is the world's north pole: the terrain is turned about
/// the horizontal axis through the point's meridian until the point is at
/// the pole ([`Turn`]). The default, `90,0`, and any latitude of exactly
/// 90 are no turn. Written `LAT,LON`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NorthPole {
    lat: f64,
    lon: f64,
}

impl Default for NorthPole {
    fn default() -> Self {
        Self {
            lat: 90.0,
            lon: 0.0,
        }
    }
}

impl NorthPole {
    /// The terrain's point at `lat` north, `lon` east (degrees). An error
    /// unless the latitude is finite and within −90..=90 and the longitude
    /// finite. A zero given as `-0` is kept as `0`.
    pub fn new(lat: f64, lon: f64) -> Result<Self, String> {
        check_north_pole(lat, lon)?;
        // `-0 + 0` is `0`, so a `-0` never prints.
        Ok(Self {
            lat: lat + 0.0,
            lon: lon + 0.0,
        })
    }

    /// The point's latitude in the terrain (degrees north).
    pub fn lat(&self) -> f64 {
        self.lat
    }

    /// The point's longitude in the terrain (degrees east).
    pub fn lon(&self) -> f64 {
        self.lon
    }

    /// Whether the terrain is turned: a latitude other than 90.
    pub fn is_turned(&self) -> bool {
        self.lat != 90.0
    }

    /// The turn, or `None` for no turn.
    pub fn turn(&self) -> Option<Turn> {
        Turn::new(self.lat, self.lon).expect("a north pole is checked when it is made")
    }
}

impl std::fmt::Display for NorthPole {
    /// `LAT,LON`, each as Rust prints an `f64` (the shortest decimal that
    /// reads back to the same bits).
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{},{}", self.lat, self.lon)
    }
}

impl std::str::FromStr for NorthPole {
    type Err = String;

    /// `LAT,LON` in degrees, spaces round either allowed.
    fn from_str(s: &str) -> Result<Self, String> {
        let (lat, lon) = s.split_once(',').ok_or("expected LAT,LON in degrees")?;
        let number = |what: &str, x: &str| {
            x.trim()
                .parse::<f64>()
                .map_err(|_| format!("the {what} `{}` is not a number", x.trim()))
        };
        Self::new(number("latitude", lat)?, number("longitude", lon)?)
    }
}

/// A world's sea, as its terrain was last set.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sea {
    /// Sea level (m, in the terrain heights' datum): what was subtracted from
    /// the heights to give the elevation.
    pub level: f64,
    /// The sea's share of the sphere (0–1): the area of the terrain cells
    /// the sea mask calls sea over the sphere's.
    pub share: f64,
    /// The ocean fraction the level was placed for, or `None` if the level
    /// was given.
    pub placed_for: Option<f64>,
}

impl std::fmt::Display for Sea {
    /// `level -134.21 m (placed for an ocean fraction of 0.6), 60.00% of the
    /// sphere is sea`: the level to the centimetre, without trailing zeros,
    /// and the share to a hundredth of a percent.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut level = format!("{:.2}", self.level);
        if level.contains('.') {
            level = level.trim_end_matches('0').trim_end_matches('.').to_owned();
        }
        if level == "-0" {
            level = "0".to_owned();
        }
        let how = match self.placed_for {
            Some(target) => format!("placed for an ocean fraction of {target}"),
            None => "given".to_owned(),
        };
        write!(
            f,
            "level {level} m ({how}), {:.2}% of the sphere is sea",
            100.0 * self.share
        )
    }
}

/// Handles to the terrain fields.
#[derive(Clone, Copy, Debug)]
pub struct TerrainFields {
    /// Height above sea level of each terrain cell (m); negative is sea floor.
    pub elevation: FieldId<f64>,
    /// Surface slope of each terrain cell (m per m).
    pub slope: FieldId<f64>,
    /// Whether each terrain cell is sea (1) or land (0), from [`SeaMask`]:
    /// land below sea level away from the ocean is land.
    pub sea: FieldId<f64>,
    /// Land fraction of each climate cell.
    pub land_fraction: FieldId<f64>,
    /// Mean surface height of each climate cell (m; sea level over ocean).
    pub surface_height: FieldId<f64>,
    /// Sub-grid standard deviation of surface height in each climate cell (m).
    pub surface_height_stddev: FieldId<f64>,
    /// Mean slope within each climate cell (m per m).
    pub mean_slope: FieldId<f64>,
}

/// What a world remembers of the heightmap its terrain was read from: enough
/// to read it again ([`World::terrain_lows`]).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct HeightmapSource {
    path: PathBuf,
    png_range: Option<(f64, f64)>,
    turn: Option<Turn>,
}

/// What [`World::load_heightmap`] read, and how long it took.
#[derive(Clone, Copy, Debug)]
pub struct HeightmapImport {
    /// Raster size after any averaging while reading (columns, rows).
    pub size: (usize, usize),
    /// Reading and decoding the file (s).
    pub read_seconds: f64,
    /// Resampling onto the terrain grid and recomputing derived fields (s).
    pub resample_seconds: f64,
}

/// Where a world's land ice is, from its bedrock ([`World::land_ice`]).
#[derive(Clone, Debug, PartialEq)]
pub struct LandIce {
    /// Whether each terrain cell is ice: land (as the land fraction counts
    /// it, [`TerrainFields::sea`]) whose surface stands more than
    /// [`ICE_MIN_THICKNESS`] above its bedrock.
    pub terrain: Vec<bool>,
    /// Whether each climate cell starts as an ice sheet: it has land, and at
    /// least [`ICE_MIN_SHARE`] of its land's area is ice, by the terrain
    /// cells' areas and the mapping the land fraction is made with.
    pub climate: Vec<bool>,
}

impl LandIce {
    /// The climate cells that start as ice sheets.
    pub fn climate_cells(&self) -> usize {
        self.climate.iter().filter(|&&ice| ice).count()
    }
}

pub(crate) fn register(fields: &mut FieldRegistry) -> Result<TerrainFields, FieldError> {
    let derived = |name, description, units, location| FieldSpec {
        description,
        persistent: false,
        ..FieldSpec::new(name, units, location)
    };
    let slope_spec = |name, description, location| FieldSpec {
        valid_range: Some((0.0, 10.0)),
        ..derived(name, description, "m m-1", location)
    };
    Ok(TerrainFields {
        elevation: fields.register(
            FieldSpec {
                description: "Height above sea level; negative is sea floor",
                valid_range: Some((-12_000.0, 10_000.0)),
                color_scale: ColorScale::Elevation,
                ..FieldSpec::new("terrain.elevation", "m", Location::TERRAIN_CELLS)
            },
            BLANK_OCEAN_ELEVATION,
        )?,
        slope: fields.register(
            slope_spec(
                "terrain.slope",
                "Surface slope (sea surface over ocean)",
                Location::TERRAIN_CELLS,
            ),
            0.0,
        )?,
        sea: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 1.0)),
                color_scale: ColorScale::Categorical,
                ..derived(
                    "terrain.sea",
                    "1 where the cell is sea, 0 where it is land (including land below sea level)",
                    "",
                    Location::TERRAIN_CELLS,
                )
            },
            1.0,
        )?,
        land_fraction: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 1.0)),
                ..derived(
                    "terrain.land_fraction",
                    "Fraction of the cell that is land",
                    "",
                    Location::CLIMATE_CELLS,
                )
            },
            0.0,
        )?,
        surface_height: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 10_000.0)),
                color_scale: ColorScale::Elevation,
                ..derived(
                    "terrain.surface_height",
                    "Mean surface height (sea level over ocean)",
                    "m",
                    Location::CLIMATE_CELLS,
                )
            },
            0.0,
        )?,
        surface_height_stddev: fields.register(
            FieldSpec {
                valid_range: Some((0.0, 5_000.0)),
                ..derived(
                    "terrain.surface_height_stddev",
                    "Sub-grid spread of surface height",
                    "m",
                    Location::CLIMATE_CELLS,
                )
            },
            0.0,
        )?,
        mean_slope: fields.register(
            slope_spec(
                "terrain.mean_slope",
                "Mean surface slope of the terrain cells inside",
                Location::CLIMATE_CELLS,
            ),
            0.0,
        )?,
    })
}

impl World {
    /// Replace the terrain-grid elevation (m, height above sea level) and
    /// recompute every field derived from it. The sea level is then 0 in the
    /// elevation's datum, given ([`sea`](Self::sea)).
    ///
    /// # Panics
    /// If `elevation` doesn't have one value per terrain cell.
    pub fn set_elevation(&mut self, elevation: Vec<f64>) {
        self.set_heights(elevation, SeaLevel::default());
    }

    /// Make `heights` (m, one per terrain cell, in any datum) the terrain
    /// with the sea level `sea_level` subtracted: the elevation is
    /// `height − L`, and every field derived from it is recomputed. A level
    /// given as 0 subtracts nothing, so the elevation is `heights` bit for
    /// bit, as [`set_elevation`](Self::set_elevation) sets it. A placed
    /// level takes the planet's ocean fraction as its target
    /// ([`fms_worldgen::place_sea_level`]).
    ///
    /// # Panics
    /// If `heights` doesn't have one value per terrain cell, or a given level
    /// (or, for a placed one, a height) is not finite.
    pub fn set_heights(&mut self, mut heights: Vec<f64>, sea_level: SeaLevel) {
        assert_eq!(
            heights.len(),
            self.terrain.mesh.n_cells(),
            "one elevation per terrain cell"
        );
        let (level, placed_for) = match sea_level {
            SeaLevel::Given(level) => {
                assert!(level.is_finite(), "the sea level {level} is finite");
                (level, None)
            }
            SeaLevel::Placed => {
                let target = self.planet.params().ocean_fraction;
                let placed = place_sea_level(
                    &heights,
                    &self.terrain.mesh,
                    &self.terrain.geometry.cell_areas,
                    target,
                );
                (placed.level, Some(target))
            }
        };
        if level != 0.0 {
            for h in &mut heights {
                *h -= level;
            }
        }
        self.fields
            .write(self.core.terrain.elevation)
            .copy_from_slice(&heights);
        self.update_terrain();
        self.sea.level = level;
        self.sea.placed_for = placed_for;
        self.heightmap = None;
    }

    /// The sea: its level in the terrain heights' datum, how it was set, and
    /// its share of the sphere, as the terrain was last set.
    pub fn sea(&self) -> Sea {
        self.sea
    }

    /// Read a global heightmap (GeoTIFF, or greyscale PNG with `png_range` the
    /// elevations of black and white) and make it the terrain, with its
    /// heights as heights above sea level.
    pub fn load_heightmap(
        &mut self,
        path: &Path,
        png_range: Option<(f64, f64)>,
    ) -> Result<HeightmapImport, HeightmapError> {
        self.load_heightmap_with_sea(path, png_range, SeaLevel::default())
    }

    /// [`load_heightmap`](Self::load_heightmap) with the sea level
    /// `sea_level` ([`set_heights`](Self::set_heights)).
    pub fn load_heightmap_with_sea(
        &mut self,
        path: &Path,
        png_range: Option<(f64, f64)>,
        sea_level: SeaLevel,
    ) -> Result<HeightmapImport, HeightmapError> {
        self.load_heightmap_turned(path, png_range, sea_level, None)
    }

    /// [`load_heightmap_with_sea`](Self::load_heightmap_with_sea) with the
    /// heightmap turned by `turn` ([`fms_worldgen::resample_turned`]), or
    /// not turned for `None`.
    pub fn load_heightmap_turned(
        &mut self,
        path: &Path,
        png_range: Option<(f64, f64)>,
        sea_level: SeaLevel,
        turn: Option<&Turn>,
    ) -> Result<HeightmapImport, HeightmapError> {
        let t = Instant::now();
        let raster = fms_worldgen::load(path, &self.heightmap_options(png_range, Reduce::Mean))?;
        let read_seconds = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let heights = match turn {
            None => fms_worldgen::resample(&raster, &self.terrain.mesh),
            Some(turn) => fms_worldgen::resample_turned(&raster, &self.terrain.mesh, turn),
        };
        self.set_heights(heights, sea_level);
        self.heightmap = Some(HeightmapSource {
            path: path.to_path_buf(),
            png_range,
            turn: turn.copied(),
        });
        Ok(HeightmapImport {
            size: (raster.width(), raster.height()),
            read_seconds,
            resample_seconds: t.elapsed().as_secs_f64(),
        })
    }

    /// How a heightmap is read for the terrain grid: blocks of pixels
    /// reduced by `reduce` to no finer than a quarter of a cell's spacing.
    fn heightmap_options(&self, png_range: Option<(f64, f64)>, reduce: Reduce) -> LoadOptions {
        LoadOptions {
            png_range,
            target_spacing: Some(self.terrain.mesh.mean_spacing() / PIXELS_PER_CELL_SPACING),
            reduce,
        }
    }

    /// Each terrain cell's lowest point (m above sea level), in the
    /// elevation's datum.
    ///
    /// - A terrain read from a heightmap: the file is read again as it was
    ///   ([`load_heightmap_turned`](Self::load_heightmap_turned)), with the
    ///   blocks of pixels reduced by their minimum
    ///   ([`fms_worldgen::Reduce::Min`]) instead of their mean, resampled to
    ///   each cell's lowest pixel ([`fms_worldgen::resample_low`], turned as
    ///   the terrain was), and the world's sea level subtracted as from the
    ///   elevation. Not clamped: a land cell holding sea or a floor below sea
    ///   level has a negative low.
    /// - Any other terrain (the continent, a blank ocean, heights set
    ///   directly) has nothing finer than its cells: the lows are the
    ///   elevation.
    ///
    /// Registers no field and changes nothing in the world. An error if the
    /// heightmap cannot be read again.
    pub fn terrain_lows(&self) -> Result<Vec<f64>, HeightmapError> {
        let Some(source) = &self.heightmap else {
            return Ok(self.fields.read(self.core.terrain.elevation).to_vec());
        };
        let options = self.heightmap_options(source.png_range, Reduce::Min);
        let raster = fms_worldgen::load(&source.path, &options)?;
        let mut lows = match &source.turn {
            None => fms_worldgen::resample_low(&raster, &self.terrain.mesh),
            Some(turn) => fms_worldgen::resample_low_turned(&raster, &self.terrain.mesh, turn),
        };
        let level = self.sea.level;
        if level != 0.0 {
            for h in &mut lows {
                *h -= level;
            }
        }
        Ok(lows)
    }

    /// Where the land ice is, from `bedrock`: a raster of the relief under
    /// the land ice, in the heightmap's units and frame (a GeoTIFF, or a
    /// greyscale PNG read with the heightmap's `png_range`).
    ///
    /// The bedrock is read as the terrain's heightmap was, with its options
    /// and the mean of its blocks of pixels, and resampled onto the terrain
    /// grid with the terrain's turn ([`load_heightmap_turned`](Self::load_heightmap_turned));
    /// the two rasters may differ in size. Then [`land_ice_on`](Self::land_ice_on).
    /// Returns what was read, as for the heightmap. Changes nothing in the
    /// world.
    ///
    /// An error if the file cannot be read, or if the terrain was not read
    /// from a heightmap.
    pub fn land_ice(&self, bedrock: &Path) -> Result<(LandIce, HeightmapImport), HeightmapError> {
        let Some(source) = &self.heightmap else {
            return Err(HeightmapError::Unsupported(
                bedrock.to_path_buf(),
                "a bedrock needs a terrain read from a heightmap".into(),
            ));
        };
        let t = Instant::now();
        let options = self.heightmap_options(source.png_range, Reduce::Mean);
        let raster = fms_worldgen::load(bedrock, &options)?;
        let read_seconds = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let heights = match &source.turn {
            None => fms_worldgen::resample(&raster, &self.terrain.mesh),
            Some(turn) => fms_worldgen::resample_turned(&raster, &self.terrain.mesh, turn),
        };
        let ice = self.land_ice_on(heights);
        Ok((
            ice,
            HeightmapImport {
                size: (raster.width(), raster.height()),
                read_seconds,
                resample_seconds: t.elapsed().as_secs_f64(),
            },
        ))
    }

    /// Where the land ice is over `bedrock`, one height per terrain cell
    /// (m) in the terrain heights' datum: the world's sea level is
    /// subtracted from it as from the heights, so the two are compared on
    /// the same footing. A terrain cell is ice where it is land and its
    /// elevation is more than [`ICE_MIN_THICKNESS`] above its bedrock's; a
    /// bedrock above the surface is no ice. A climate cell starts as an ice
    /// sheet where it has land and the ice's share of its land, each
    /// terrain cell weighted as in the land fraction
    /// ([`fms_grid::TwoLevelMap::restrict_mean`]), is at least
    /// [`ICE_MIN_SHARE`].
    ///
    /// # Panics
    /// If `bedrock` doesn't have one value per terrain cell.
    pub fn land_ice_on(&self, mut bedrock: Vec<f64>) -> LandIce {
        let f = self.core.terrain;
        assert_eq!(
            bedrock.len(),
            self.terrain.mesh.n_cells(),
            "one bedrock height per terrain cell"
        );
        let level = self.sea.level;
        if level != 0.0 {
            for b in &mut bedrock {
                *b -= level;
            }
        }
        let elevation = self.fields.read(f.elevation);
        let sea = self.fields.read(f.sea);
        let terrain: Vec<bool> = (0..bedrock.len())
            .map(|c| sea[c] == 0.0 && elevation[c] - bedrock[c] > ICE_MIN_THICKNESS)
            .collect();
        let indicator = |on: &dyn Fn(usize) -> bool| -> Vec<f64> {
            let fine: Vec<f64> = (0..terrain.len())
                .map(|c| if on(c) { 1.0 } else { 0.0 })
                .collect();
            let mut coarse = vec![0.0; self.two_level.n_coarse()];
            self.two_level.restrict_mean(&fine, &mut coarse);
            coarse
        };
        let land = indicator(&|c| sea[c] == 0.0);
        let iced = indicator(&|c| terrain[c]);
        let climate = land
            .iter()
            .zip(&iced)
            .map(|(&land, &iced)| land > 0.0 && iced >= ICE_MIN_SHARE * land)
            .collect();
        LandIce { terrain, climate }
    }

    /// Make the terrain the default idealized [`Continent`].
    pub fn set_idealized_continent(&mut self) {
        self.set_idealized_continent_with_sea(SeaLevel::default());
    }

    /// [`set_idealized_continent`](Self::set_idealized_continent) with the
    /// sea level `sea_level` ([`set_heights`](Self::set_heights)).
    pub fn set_idealized_continent_with_sea(&mut self, sea_level: SeaLevel) {
        self.set_idealized_continent_turned(sea_level, None);
    }

    /// [`set_idealized_continent_with_sea`](Self::set_idealized_continent_with_sea)
    /// with the continent turned by `turn`: each cell takes the continent's
    /// height at its centre rotated into the continent's frame. `None` is
    /// no turn.
    pub fn set_idealized_continent_turned(&mut self, sea_level: SeaLevel, turn: Option<&Turn>) {
        let centers = self.terrain.mesh.cell_centers();
        let heights = match turn {
            None => Continent::default().elevation(centers),
            Some(turn) => Continent::default().elevation(&turn.terrain_points(centers)),
        };
        self.set_heights(heights, sea_level);
    }

    /// Surface geopotential of each climate cell (m² s⁻²): gravity times the
    /// mean surface height, smoothed so the σ-coordinate dynamics can carry
    /// it. Exactly zero on a world with no land.
    pub fn surface_geopotential(&self) -> Vec<f64> {
        self.surface_geopotential_smoothed(SURFACE_SMOOTHING_PASSES)
    }

    /// [`surface_geopotential`](Self::surface_geopotential) with `passes`
    /// smoothing passes instead of the default, for experiments; 0 is the
    /// plain cell means.
    pub fn surface_geopotential_smoothed(&self, passes: usize) -> Vec<f64> {
        let gravity = self.planet.params().gravity;
        smooth_height(
            &self.fields.read(self.core.terrain.surface_height),
            &self.climate.mesh,
            &self.climate.geometry,
            passes,
        )
        .iter()
        .map(|z| gravity * z)
        .collect()
    }

    /// Recompute slope, the sea mask (and the sea's share) and the climate
    /// grid's terrain statistics from the current elevation.
    pub(crate) fn update_terrain(&mut self) {
        let f = self.core.terrain;
        let elevation = self.fields.read(f.elevation).to_vec();
        let radius = self.planet.params().radius;
        let s = slope(
            &surface_height(&elevation),
            &self.terrain.mesh,
            &self.terrain.geometry,
            radius,
        );
        let mask = SeaMask::new(
            &elevation,
            &self.terrain.mesh,
            &self.terrain.geometry.cell_areas,
        );
        self.sea.share = mask.share(&self.terrain.geometry.cell_areas);
        let sea = mask.sea;
        let stats = TerrainStats::compute(&elevation, &sea, &s, &self.two_level);
        self.fields.write(f.slope).copy_from_slice(&s);
        for (out, &sea) in self.fields.write(f.sea).iter_mut().zip(&sea) {
            *out = if sea { 1.0 } else { 0.0 };
        }
        for (id, values) in [
            (f.land_fraction, &stats.land_fraction),
            (f.surface_height, &stats.surface_height),
            (f.surface_height_stddev, &stats.surface_height_stddev),
            (f.mean_slope, &stats.mean_slope),
        ] {
            self.fields.write(id).copy_from_slice(values);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::WorldConfig;
    use fms_grid::coords::from_lat_lon;
    use fms_worldgen::MIN_SEA_FRACTION;
    use glam::DVec3;

    fn world(terrain_frequency: u32, climate_frequency: u32, radius: f64) -> World {
        let mut config = WorldConfig {
            terrain_frequency,
            climate_frequency,
            ..WorldConfig::default()
        };
        config.planet.radius = radius;
        World::new(config)
    }

    fn hash(values: &[f64]) -> u64 {
        values.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, v| {
            (h ^ v.to_bits()).wrapping_mul(0x0100_0000_01b3)
        })
    }

    #[test]
    fn the_blank_ocean_and_the_continent_are_as_before_the_sea_mask_bit_for_bit() {
        // Hashes of `terrain.land_fraction` (blank ocean, then the idealized
        // continent) and of the continent's other climate-grid statistics,
        // taken before the sea mask existed, when land was `elevation > 0`.
        // The continent's were re-taken when `TwoLevelMap` began to break
        // parent ties by position (M3, 2026-12-03); the blank ocean's are as
        // first taken.
        const BEFORE: [(u32, u32, [u64; 5]); 2] = [
            (
                20,
                8,
                [
                    0xb877_cbdc_903d_31ed,
                    0xb5c6_8fc3_ddde_4342,
                    0x9a55_5bbc_c016_b542,
                    0x0cac_29ff_8d01_2511,
                    0xffd8_9d4f_b535_5fcc,
                ],
            ),
            (
                64,
                16,
                [
                    0xdc0e_1f65_c1aa_77ed,
                    0x7454_55e5_cd2c_c71a,
                    0xa2bb_ac27_978f_1af8,
                    0xbbf3_5652_34e8_0047,
                    0xe44e_7ab3_5a41_2a58,
                ],
            ),
        ];
        for (terrain, climate, before) in BEFORE {
            let mut w = world(terrain, climate, 6.371e6);
            let t = w.core.terrain;
            assert!(w.fields.read(t.sea).iter().all(|&s| s == 1.0));
            let blank = hash(&w.fields.read(t.land_fraction));
            w.set_idealized_continent();
            let mut now = vec![blank];
            for id in [
                t.land_fraction,
                t.surface_height,
                t.surface_height_stddev,
                t.mean_slope,
            ] {
                now.push(hash(&w.fields.read(id)));
            }
            assert_eq!(now, before, "{terrain}/{climate}: {now:#018x?}");
            let elevation = w.fields.read(t.elevation);
            for (s, z) in w.fields.read(t.sea).iter().zip(elevation.iter()) {
                assert_eq!(*s == 1.0, *z <= 0.0);
            }
        }
    }

    #[test]
    fn the_turned_continents_land_fraction_is_pinned() {
        // The idealized continent turned so that its 0° N 0° E is the north
        // pole (`north-pole = 0,0`), on the small world; taken when the turn
        // was built (M3 step 0.3) and re-taken when `TwoLevelMap` began to
        // break parent ties by position (M3, 2026-12-03).
        const PINNED: u64 = 0xf14f_f395_e33c_bb0e;
        let mut w = world(20, 8, 6.371e6);
        let turn = NorthPole::new(0.0, 0.0).unwrap().turn();
        assert!(turn.is_some());
        w.set_idealized_continent_turned(SeaLevel::default(), turn.as_ref());
        let now = hash(&w.fields.read(w.core.terrain.land_fraction));
        assert_eq!(now, PINNED, "{now:#018x}");
        // Turned, the continent's land is elsewhere than unturned.
        let mut unturned = world(20, 8, 6.371e6);
        unturned.set_idealized_continent();
        assert_ne!(
            now,
            hash(&unturned.fields.read(unturned.core.terrain.land_fraction))
        );
    }

    #[test]
    fn a_climate_cell_starts_iced_where_at_least_half_of_its_land_is_ice() {
        // Land at 100 m north of the equator, sea at -4000 m south of it.
        let mut w = world(32, 8, 6.371e6);
        let heights: Vec<f64> = w
            .terrain
            .mesh
            .cell_centers()
            .iter()
            .map(|p| if p.z > 0.0 { 100.0 } else { -4000.0 })
            .collect();
        w.set_elevation(heights.clone());
        let t = w.core.terrain;
        let sea = w.fields.read(t.sea).to_vec();
        let land_fraction = w.fields.read(t.land_fraction).to_vec();
        let areas = w.terrain.geometry.cell_areas.clone();
        let children = |k: usize| w.two_level.children(k as u32).to_vec();
        let land_children = |k: usize| -> Vec<u32> {
            children(k)
                .into_iter()
                .filter(|&c| sea[c as usize] == 0.0)
                .collect()
        };
        let area = |cells: &[u32]| cells.iter().map(|&c| areas[c as usize]).sum::<f64>();
        // Land children of `k`, in order, until their share of its land
        // reaches `at_least`, or as many as stay within `at_most`.
        let pick = |k: usize, at_least: Option<f64>, at_most: f64| -> Vec<u32> {
            let land = land_children(k);
            let total = area(&land);
            let mut picked = Vec::new();
            for c in land {
                if let Some(target) = at_least
                    && area(&picked) / total >= target
                {
                    break;
                }
                if at_least.is_none() && (area(&picked) + areas[c as usize]) / total > at_most {
                    break;
                }
                picked.push(c);
            }
            picked
        };
        let all_land: Vec<usize> = (0..land_fraction.len())
            .filter(|&k| land_fraction[k] == 1.0)
            .collect();
        let coasts: Vec<usize> = (0..land_fraction.len())
            .filter(|&k| (0.3..0.6).contains(&land_fraction[k]))
            .collect();
        assert!(all_land.len() >= 2 && coasts.len() >= 2);
        // Two all-land cells, most and least of their land iced; a coast
        // whose iced land is most of its land but under half the cell; and
        // a coast whose iced land is under half its land, with ice "under"
        // its sea that is not land and does not count.
        let cases = [
            (all_land[0], pick(all_land[0], Some(0.6), 1.0), true),
            (all_land[1], pick(all_land[1], None, 0.4), false),
            (coasts[0], pick(coasts[0], Some(0.6), 1.0), true),
            (coasts[1], pick(coasts[1], None, 0.3), false),
        ];
        let mut bedrock = heights.clone();
        for (k, iced, _) in &cases {
            assert!(!iced.is_empty(), "{k}");
            for &c in iced {
                bedrock[c as usize] -= 50.0;
            }
        }
        for c in children(coasts[1]) {
            if sea[c as usize] == 1.0 {
                bedrock[c as usize] -= 50.0;
            }
        }
        let ice = w.land_ice_on(bedrock);
        for (k, iced, expected) in &cases {
            let share = area(iced) / area(&land_children(*k));
            assert_eq!(share >= ICE_MIN_SHARE, *expected, "{k}: {share}");
            assert!((share - ICE_MIN_SHARE).abs() > 0.05, "{k}: {share}");
            assert_eq!(ice.climate[*k], *expected, "{k}: {share} of the land");
        }
        // The first coast's ice is under half of the whole cell; the
        // second's, with its sea, over it.
        assert!(area(&cases[2].1) < 0.5 * area(&children(coasts[0])));
        let sea_and_ice: Vec<u32> = children(coasts[1])
            .into_iter()
            .filter(|&c| sea[c as usize] == 1.0)
            .chain(cases[3].1.iter().copied())
            .collect();
        assert!(area(&sea_and_ice) > 0.5 * area(&children(coasts[1])));
        // The terrain's ice is the lowered land; no other cell starts iced.
        for (c, &iced) in ice.terrain.iter().enumerate() {
            let lowered = cases
                .iter()
                .any(|(_, cells, _)| cells.contains(&(c as u32)));
            assert_eq!(iced, lowered, "terrain cell {c}");
        }
        assert_eq!(ice.climate_cells(), 2);
    }

    #[test]
    fn a_dry_depression_is_land_and_an_enclosed_sea_is_sea_on_any_planet() {
        // At frequency 128 a terrain cell is about 6e-6 of the sphere: a
        // depression of 0.4 of the threshold has a few cells and a sea of 4
        // times it a few dozen. Both lie inside a continent covering the
        // northern hemisphere.
        let cap = |fraction: f64| fms_math::acos(1.0 - 2.0 * fraction);
        let angle = |a: DVec3, b: DVec3| fms_math::atan2(a.cross(b).length(), a.dot(b));
        let dry = from_lat_lon(0.6, 0.0);
        let sea = from_lat_lon(0.6, 1.5);
        let holes = [
            (dry, cap(0.4 * MIN_SEA_FRACTION), -80.0),
            (sea, cap(4.0 * MIN_SEA_FRACTION), -300.0),
        ];
        let mut masks = Vec::new();
        for radius in [6.371e6, 3.39e6] {
            let mut w = world(128, 8, radius);
            let elevation = w
                .terrain
                .mesh
                .cell_centers()
                .iter()
                .map(|&p| {
                    if p.z < 0.0 {
                        return -4000.0;
                    }
                    holes
                        .iter()
                        .find(|&&(c, r, _)| angle(p, c) <= r)
                        .map_or(500.0, |h| h.2)
                })
                .collect();
            w.set_elevation(elevation);
            let t = w.core.terrain;
            let elevation = w.fields.read(t.elevation).to_vec();
            let mask = w.fields.read(t.sea).to_vec();
            let cells = |depth: f64| {
                (0..elevation.len())
                    .filter(|&c| elevation[c] == depth)
                    .collect::<Vec<_>>()
            };
            let (dry_cells, sea_cells) = (cells(-80.0), cells(-300.0));
            assert!(dry_cells.len() >= 2 && sea_cells.len() >= 20);
            assert!(dry_cells.iter().all(|&c| mask[c] == 0.0));
            assert!(sea_cells.iter().all(|&c| mask[c] == 1.0));
            // The depression's climate cell is all land.
            let parent = w.two_level.parents()[dry_cells[0]] as usize;
            assert!(w.fields.read(t.land_fraction)[parent] > 1.0 - 1e-12);
            masks.push(mask);
        }
        assert_eq!(masks[0], masks[1]);
    }
}
