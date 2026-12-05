//! World files: a world's terrain, its sea and its planet as plain text, read by
//! `fms-climate --world FILE` and printed by `fms-climate world`.
//!
//! One `name = value` per line. Blank lines are allowed, and `#` starts a
//! comment at the start of a line or after whitespace (so a path may hold a
//! `#` that follows no space). The value is the rest of the line, trimmed,
//! so a path may hold spaces. Each key is spelled as its command-line option
//! without the `--`, and takes that option's units:
//!
//! - the terrain: `heightmap` (a path, relative to the world file's
//!   directory), `heightmap-range` (`MIN,MAX` in m, PNG only),
//!   `bedrock` (a path, relative to the world file's directory: a raster
//!   of the relief under the land ice, of the heightmap's kind, units and
//!   frame, read with its `heightmap-range`; a heightmap terrain only;
//!   [`WorldSettings::bedrock`]), `continent` (`true` or `false`) and
//!   `north-pole` (`LAT,LON` in degrees: the terrain's point turned to the
//!   world's north pole, for a heightmap or the continent; [`NorthPole`]);
//! - the sea, one of: `sea-level` (m, in the terrain's heights, subtracted
//!   from them) or `ocean-fraction` (0–1: the level is placed so that the sea
//!   covers that share of the sphere; [`OCEAN_FRACTION_KEY`]);
//! - the planet: one key per field of [`PlanetParams`] ([`PLANET_KEYS`]),
//!   but its ocean fraction, which is the sea's key.
//!
//! A key left out keeps Earth's value, the terrain defaults to a blank
//! ocean, unturned (`north-pole = 90,0`), and the sea level to 0, so a
//! file may hold a single line. The grid (its frequencies and steps per
//! day) is not part of a world: one world runs on any grid.
//!
//! Numbers outside their ranges are not errors here: [`Planet::new`] clamps
//! them, and [`describe_adjustment`] reports what it changed in the keys'
//! units; a sea level that is not a finite number is an error, and so are
//! `sea-level` and `ocean-fraction` together, and so is a `north-pole`
//! that is not a finite latitude within −90..90 and a finite longitude,
//! and so is a `bedrock` without a `heightmap`.
//! The printer writes each value as the shortest decimal that reads back to
//! the same bits, so a printed world reads back exactly.

use std::fmt::{self, Write as _};
use std::path::{Path, PathBuf};

use fms_planet::{Adjustment, Planet, PlanetParams};
use fms_worldgen::{HeightmapError, Turn};

use crate::{
    BLANK_OCEAN_ELEVATION, HeightmapImport, LandIce, NorthPole, SeaLevel, World, WorldConfig,
};

/// Where a world's terrain comes from.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Terrain {
    /// A uniform ocean floor ([`crate::BLANK_OCEAN_ELEVATION`]).
    #[default]
    BlankOcean,
    /// The idealized continent ([`World::set_idealized_continent`]).
    Continent,
    /// A global heightmap ([`World::load_heightmap`]).
    Heightmap {
        /// The file: a GeoTIFF, or a greyscale PNG.
        path: PathBuf,
        /// Elevations (m) of black and white, for a PNG.
        png_range: Option<(f64, f64)>,
    },
}

/// A world: its terrain and its planet. `Default` is a blank ocean on
/// Earth at sea level 0, unturned.
///
/// The sea level is given, or placed for the planet's
/// [`ocean_fraction`](PlanetParams::ocean_fraction), which is in force only
/// then: with a given level the world uses Earth's ocean fraction whatever
/// `planet` holds ([`planet_params`](Self::planet_params)), and
/// [`set_sea_level`](Self::set_sea_level) and
/// [`set_ocean_fraction`](Self::set_ocean_fraction) keep the two in step.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WorldSettings {
    /// Where the terrain comes from.
    pub terrain: Terrain,
    /// The terrain's point that is the world's north pole: a turn of a
    /// heightmap or the continent, unused on a blank ocean
    /// ([`turn`](Self::turn)).
    pub north_pole: NorthPole,
    /// How the sea level is set.
    pub sea_level: SeaLevel,
    /// The planet, as given (before [`Planet::new`]'s validation).
    pub planet: PlanetParams,
    /// The relief under the world's land ice: a raster of the heightmap's
    /// kind, in its units and frame (`bedrock = PATH`), or `None`. Only a
    /// heightmap terrain has one. It says where the land ice starts on a
    /// cold start ([`land_ice`](Self::land_ice)); the surface stays the
    /// heightmap's. Without one the physics seeds its sheets by its
    /// temperature rule.
    pub bedrock: Option<PathBuf>,
}

/// The grids a world is built on and its base step. Not part of a world's
/// settings: one world runs on any grid.
#[derive(Clone, Copy, Debug)]
pub struct GridOptions {
    /// Terrain grid frequency (`10·f² + 2` cells).
    pub terrain_frequency: u32,
    /// Climate grid frequency.
    pub climate_frequency: u32,
    /// Base steps per solar day.
    pub steps_per_day: u32,
}

/// One planet setting of a world file, and of the command line.
#[derive(Clone, Copy, Debug)]
pub struct PlanetKey {
    /// The key, spelled as the command-line option without `--`.
    pub name: &'static str,
    /// The field of [`PlanetParams`] it sets, as [`Adjustment`] names it.
    pub field: &'static str,
    /// The key's unit, in words, for the printer's comments (empty for a
    /// pure number).
    pub unit: &'static str,
    /// The unit's symbol after a number in messages, with its space
    /// (`" km"`, `"°"`; empty for a pure number).
    pub symbol: &'static str,
    /// The field's value is the key's times this.
    pub scale: f64,
    /// The smallest supported value, in the key's unit.
    pub min: f64,
    /// The largest supported value, in the key's unit.
    pub max: f64,
    /// Whether values outside `min..max` wrap round instead of being
    /// clamped.
    pub wraps: bool,
    set_si: fn(&mut PlanetParams, f64),
    get_si: fn(&PlanetParams) -> f64,
}

impl PlanetKey {
    /// Set the key's field of `planet` to `value`, in the key's unit
    /// (`value × scale`, the expression the command-line options use).
    pub fn set(&self, planet: &mut PlanetParams, value: f64) {
        (self.set_si)(planet, value * self.scale);
    }

    /// The key's field of `planet`, in the field's own (SI) unit.
    pub fn si(&self, planet: &PlanetParams) -> f64 {
        (self.get_si)(planet)
    }

    /// `si`, a value of the field, as the shortest decimal in the key's
    /// unit that [`set`](Self::set) turns back into the same bits.
    pub fn text(&self, si: f64) -> String {
        shortest_decimal(si, self.scale)
    }

    /// The supported range, in the key's unit: `MIN–MAX`, with `, wraps`
    /// for a key that wraps.
    pub fn range_text(&self) -> String {
        let wraps = if self.wraps { ", wraps" } else { "" };
        format!("{}–{}{wraps}", self.min, self.max)
    }
}

macro_rules! planet_key {
    ($name:literal, $field:ident, $unit:literal, $symbol:literal, $scale:expr, $min:expr, $max:expr, $wraps:expr) => {
        PlanetKey {
            name: $name,
            field: stringify!($field),
            unit: $unit,
            symbol: $symbol,
            scale: $scale,
            min: $min,
            max: $max,
            wraps: $wraps,
            set_si: |p, v| p.$field = v,
            get_si: |p| p.$field,
        }
    };
}

/// The planet's keys, in the order of [`PlanetParams`]' fields. Their ranges
/// are those `Planet::new` clamps to, in the keys' units.
pub const PLANET_KEYS: [PlanetKey; 11] = [
    planet_key!(
        "radius", radius, "km", " km", 1.0e3, 1000.0, 20_000.0, false
    ),
    planet_key!("gravity", gravity, "m/s²", " m/s²", 1.0, 1.0, 30.0, false),
    planet_key!(
        "solar-day",
        solar_day,
        "hours",
        " h",
        3600.0,
        4.0,
        240.0,
        false
    ),
    planet_key!(
        "year-days",
        year_days,
        "solar days",
        " solar days",
        1.0,
        20.0,
        5000.0,
        false
    ),
    planet_key!(
        "obliquity",
        obliquity_deg,
        "degrees",
        "°",
        1.0,
        0.0,
        60.0,
        false
    ),
    planet_key!("eccentricity", eccentricity, "", "", 1.0, 0.0, 0.3, false),
    planet_key!(
        "perihelion",
        perihelion_longitude_deg,
        "degrees of solar longitude",
        "°",
        1.0,
        0.0,
        360.0,
        true
    ),
    planet_key!(
        "luminosity",
        luminosity,
        "L☉",
        " L☉",
        1.0,
        0.05,
        20.0,
        false
    ),
    planet_key!(
        "semi-major-axis",
        semi_major_axis_au,
        "AU",
        " AU",
        1.0,
        0.05,
        50.0,
        false
    ),
    planet_key!(
        "surface-pressure",
        surface_pressure,
        "bar",
        " bar",
        1.0e5,
        0.1,
        10.0,
        false
    ),
    planet_key!("co2", co2_ppm, "ppm", " ppm", 1.0, 0.0, 100_000.0, false),
];

/// The planet's ocean fraction as a key of the sea, not of [`PLANET_KEYS`]:
/// it is read and printed with the terrain, as the other way to set the sea
/// level, and is in force only when the level is placed
/// ([`SeaLevel::Placed`]).
pub const OCEAN_FRACTION_KEY: PlanetKey = planet_key!(
    "ocean-fraction",
    ocean_fraction,
    "",
    "",
    1.0,
    0.0,
    1.0,
    false
);

/// The terrain's keys, the turn's (`north-pole`), and the sea's two
/// (`sea-level` and [`OCEAN_FRACTION_KEY`]'s), of which a world takes one.
pub const TERRAIN_KEYS: [&str; 7] = [
    "heightmap",
    "heightmap-range",
    "bedrock",
    "continent",
    "north-pole",
    "sea-level",
    "ocean-fraction",
];

/// The values of the fields [`PLANET_KEYS`] set, in its order (SI units).
///
/// The destructuring names every field of [`PlanetParams`] (no `..`), so a
/// field added there fails to compile here until it is given a key or listed
/// as excluded.
fn si_values(planet: &PlanetParams) -> [f64; PLANET_KEYS.len()] {
    let PlanetParams {
        radius,
        gravity,
        solar_day,
        year_days,
        obliquity_deg,
        eccentricity,
        perihelion_longitude_deg,
        luminosity,
        semi_major_axis_au,
        surface_pressure,
        co2_ppm,
        // The sea's key, not a planet key: `OCEAN_FRACTION_KEY`, read and
        // printed with the terrain (`parse`, `WorldSettings::to_text`).
        ocean_fraction: _,
    } = *planet;
    [
        radius,
        gravity,
        solar_day,
        year_days,
        obliquity_deg,
        eccentricity,
        perihelion_longitude_deg,
        luminosity,
        semi_major_axis_au,
        surface_pressure,
        co2_ppm,
    ]
}

/// Every key of a world file: the terrain's, then the planet's.
pub fn keys() -> impl Iterator<Item = &'static str> {
    TERRAIN_KEYS
        .into_iter()
        .chain(PLANET_KEYS.iter().map(|k| k.name))
}

/// The planet key called `name`, if there is one.
pub fn planet_key(name: &str) -> Option<&'static PlanetKey> {
    PLANET_KEYS.iter().find(|k| k.name == name)
}

/// The shortest decimal `v` for which `v × scale` is `si` bit for bit,
/// written as Rust writes a float (no exponent). Falls back to `si / scale`
/// when no decimal of up to 17 digits gives `si` back.
pub fn shortest_decimal(si: f64, scale: f64) -> String {
    let quotient = si / scale;
    if scale != 1.0 && quotient.is_finite() {
        for digits in 0..17 {
            let v: f64 = format!("{quotient:.digits$e}")
                .parse()
                .expect("a formatted float parses");
            if (v * scale).to_bits() == si.to_bits() {
                return format!("{v}");
            }
        }
    }
    format!("{quotient}")
}

/// `MIN,MAX` (spaces round either allowed), with MAX above MIN: a heightmap
/// range, and the command line's colour ranges.
pub fn parse_range(s: &str) -> Result<(f64, f64), String> {
    let (a, b) = s.split_once(',').ok_or("expected MIN,MAX")?;
    let parse = |x: &str| x.trim().parse::<f64>().map_err(|e| e.to_string());
    let (min, max) = (parse(a)?, parse(b)?);
    if max > min {
        Ok((min, max))
    } else {
        Err("MAX must be greater than MIN".into())
    }
}

/// Why a world file could not be read.
#[derive(Debug)]
pub enum WorldFileError {
    /// The file could not be read.
    Io(PathBuf, std::io::Error),
    /// A line is wrong.
    Line {
        /// The file, as given to [`parse`].
        origin: String,
        /// The line's number, from 1.
        line: usize,
        /// What is wrong with it.
        message: String,
    },
}

impl fmt::Display for WorldFileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            WorldFileError::Io(path, e) => write!(f, "cannot read {}: {e}", path.display()),
            WorldFileError::Line {
                origin,
                line,
                message,
            } => write!(f, "{origin}:{line}: {message}"),
        }
    }
}

impl std::error::Error for WorldFileError {}

/// The line without its comment: from a `#` at the line's start or after
/// whitespace.
fn strip_comment(line: &str) -> &str {
    let mut after_space = true;
    for (i, c) in line.char_indices() {
        if c == '#' && after_space {
            return &line[..i];
        }
        after_space = c.is_whitespace();
    }
    line
}

/// Read the world file at `path`; a relative heightmap or bedrock in it is
/// relative to the file's directory.
pub fn read(path: &Path) -> Result<WorldSettings, WorldFileError> {
    let text =
        std::fs::read_to_string(path).map_err(|e| WorldFileError::Io(path.to_path_buf(), e))?;
    let base = path.parent().unwrap_or(Path::new(""));
    parse(&text, &path.display().to_string(), base)
}

/// The world of a world file's `text`. `origin` names the file in errors
/// (`origin:LINE: …`); a relative `heightmap` or `bedrock` is joined to
/// `base`, the file's directory.
pub fn parse(text: &str, origin: &str, base: &Path) -> Result<WorldSettings, WorldFileError> {
    let error = |line: usize, message: String| WorldFileError::Line {
        origin: origin.to_owned(),
        line,
        message,
    };
    let mut seen: Vec<(&str, usize)> = Vec::new();
    let mut planet = PlanetParams::earth();
    let mut heightmap: Option<(PathBuf, usize)> = None;
    let mut png_range = None;
    let mut bedrock: Option<(PathBuf, usize)> = None;
    let mut continent: Option<(bool, usize)> = None;
    let mut north_pole = NorthPole::default();
    let mut sea_level: Option<(f64, usize)> = None;
    let mut ocean_fraction: Option<(f64, usize)> = None;
    for (k, raw) in text.lines().enumerate() {
        let line = k + 1;
        let content = strip_comment(raw).trim();
        if content.is_empty() {
            continue;
        }
        let not_assignment = || error(line, format!("`{content}` is not NAME = VALUE"));
        let (name, value) = content.split_once('=').ok_or_else(not_assignment)?;
        let (name, value) = (name.trim(), value.trim());
        if name.is_empty() || value.is_empty() {
            return Err(not_assignment());
        }
        let number = |value: &str| {
            value
                .parse::<f64>()
                .map_err(|_| format!("`{name} = {value}`: the value is not a number"))
        };
        let Some(name) = keys().find(|&key| key == name) else {
            return Err(error(
                line,
                format!(
                    "unknown key `{name}`; the keys are {}",
                    keys().collect::<Vec<_>>().join(", ")
                ),
            ));
        };
        if let Some(&(_, first)) = seen.iter().find(|(key, _)| *key == name) {
            return Err(error(
                line,
                format!("`{name}` is given twice (first on line {first})"),
            ));
        }
        seen.push((name, line));
        match name {
            "heightmap" => heightmap = Some((base.join(value), line)),
            "bedrock" => bedrock = Some((base.join(value), line)),
            "heightmap-range" => {
                png_range = Some(
                    parse_range(value)
                        .map_err(|e| error(line, format!("`heightmap-range = {value}`: {e}")))?,
                );
            }
            "continent" => {
                let on = match value {
                    "true" => true,
                    "false" => false,
                    _ => {
                        return Err(error(
                            line,
                            format!("`continent` is `true` or `false`, not `{value}`"),
                        ));
                    }
                };
                continent = Some((on, line));
            }
            "north-pole" => {
                north_pole = value
                    .parse()
                    .map_err(|e| error(line, format!("`north-pole = {value}`: {e}")))?;
            }
            "sea-level" => {
                let v = number(value).map_err(|e| error(line, e))?;
                check_sea_level(v).map_err(|e| error(line, e))?;
                sea_level = Some((v, line));
            }
            "ocean-fraction" => {
                ocean_fraction = Some((number(value).map_err(|e| error(line, e))?, line));
            }
            _ => {
                let key = planet_key(name).expect("every other key is a planet key");
                key.set(&mut planet, number(value).map_err(|e| error(line, e))?);
            }
        }
    }
    let terrain = match (heightmap, continent) {
        (Some((_, a)), Some((true, b))) => {
            return Err(error(
                a.max(b),
                format!(
                    "`heightmap` (line {a}) and `continent = true` (line {b}) are both given; \
                     the terrain is one or the other"
                ),
            ));
        }
        (Some((path, _)), _) => Terrain::Heightmap { path, png_range },
        (None, Some((true, _))) => Terrain::Continent,
        (None, _) => Terrain::BlankOcean,
    };
    if let Some((_, line)) = &bedrock
        && let Some(terrain) = bedrock_refused(&terrain)
    {
        return Err(error(
            *line,
            format!(
                "`bedrock` needs a heightmap terrain (`heightmap = FILE`): it is the relief \
                 under the heightmap's land ice; this world's terrain is {terrain}"
            ),
        ));
    }
    let mut settings = WorldSettings {
        terrain,
        north_pole,
        planet,
        bedrock: bedrock.map(|(path, _)| path),
        ..WorldSettings::default()
    };
    match (sea_level, ocean_fraction) {
        (Some((_, a)), Some((_, b))) => {
            return Err(error(
                a.max(b),
                format!(
                    "`sea-level` (line {a}) and `ocean-fraction` (line {b}) are both given; \
                     the sea level is given or placed for an ocean fraction, not both"
                ),
            ));
        }
        (Some((level, _)), None) => settings
            .set_sea_level(level)
            .expect("the level was checked"),
        (None, Some((fraction, _))) => settings.set_ocean_fraction(fraction),
        (None, None) => {}
    }
    Ok(settings)
}

/// What a terrain that cannot have a bedrock is, in words, or `None` for a
/// heightmap, which can.
fn bedrock_refused(terrain: &Terrain) -> Option<&'static str> {
    match terrain {
        Terrain::Heightmap { .. } => None,
        Terrain::Continent => Some("the idealized continent"),
        Terrain::BlankOcean => Some("a blank ocean"),
    }
}

/// A sea level (m) is any finite number.
fn check_sea_level(metres: f64) -> Result<(), String> {
    if metres.is_finite() {
        Ok(())
    } else {
        Err(format!(
            "sea-level is a finite number of metres, not {metres}"
        ))
    }
}

/// `adjustment`, one of [`Planet::new`]'s, in the words and units of the
/// key it concerns: `solar-day 1 h is outside 4–240 h; using 4`.
pub fn describe_adjustment(adjustment: &Adjustment) -> String {
    let key = |field: &str| {
        PLANET_KEYS
            .iter()
            .chain([&OCEAN_FRACTION_KEY])
            .find(|k| k.field == field)
    };
    match *adjustment {
        Adjustment::Clamped {
            parameter,
            from,
            to,
        } => match key(parameter) {
            Some(k) => format!(
                "{} {}{} is outside {}–{}{}; using {}",
                k.name,
                k.text(from),
                k.symbol,
                k.min,
                k.max,
                k.symbol,
                k.text(to)
            ),
            None => adjustment.to_string(),
        },
        Adjustment::Replaced { parameter, to } => match key(parameter) {
            Some(k) => format!(
                "{} was not a finite number; using Earth's {}{}",
                k.name,
                k.text(to),
                k.symbol
            ),
            None => adjustment.to_string(),
        },
        Adjustment::Wrapped { from, to } => match key("perihelion_longitude_deg") {
            Some(k) => format!(
                "{} {}{} wrapped to {}{}",
                k.name,
                k.text(from),
                k.symbol,
                k.text(to),
                k.symbol
            ),
            None => adjustment.to_string(),
        },
        Adjustment::ExtremeFlux { .. } => adjustment.to_string(),
    }
}

impl WorldSettings {
    /// Give the sea level directly: `metres` in the terrain heights' datum,
    /// subtracted from them. The planet's ocean fraction goes back to
    /// Earth's, unused. An error if `metres` is not a finite number.
    pub fn set_sea_level(&mut self, metres: f64) -> Result<(), String> {
        check_sea_level(metres)?;
        self.sea_level = SeaLevel::Given(metres);
        self.planet.ocean_fraction = PlanetParams::earth().ocean_fraction;
        Ok(())
    }

    /// Place the sea level so that the sea covers `fraction` of the sphere
    /// (0–1; [`Planet::new`] clamps it, as the planet's ocean fraction).
    pub fn set_ocean_fraction(&mut self, fraction: f64) {
        self.sea_level = SeaLevel::Placed;
        self.planet.ocean_fraction = fraction;
    }

    /// Replace the sea with the command line's: a `sea_level` or an
    /// `ocean_fraction` replaces either of the settings', and neither leaves
    /// it. An error if both are given or the level is not finite; the error
    /// begins with the key's name.
    pub fn override_sea(
        &mut self,
        sea_level: Option<f64>,
        ocean_fraction: Option<f64>,
    ) -> Result<(), String> {
        match (sea_level, ocean_fraction) {
            (Some(_), Some(_)) => Err(
                "sea-level and ocean-fraction are both given; the sea level is given \
                     or placed, not both"
                    .into(),
            ),
            (Some(metres), None) => self.set_sea_level(metres),
            (None, Some(fraction)) => {
                self.set_ocean_fraction(fraction);
                Ok(())
            }
            (None, None) => Ok(()),
        }
    }

    /// The planet the world uses: `planet`, with Earth's ocean fraction when
    /// the sea level is given (the field is in force only for a placed
    /// level).
    pub fn planet_params(&self) -> PlanetParams {
        let mut planet = self.planet;
        if let SeaLevel::Given(_) = self.sea_level {
            planet.ocean_fraction = PlanetParams::earth().ocean_fraction;
        }
        planet
    }

    /// The settings with the planet as [`Planet::new`] validates it (values
    /// clamped, wrapped or replaced), and what it changed.
    pub fn validated(&self) -> (WorldSettings, Vec<Adjustment>) {
        let (planet, adjustments) = Planet::new(self.planet_params());
        (
            WorldSettings {
                terrain: self.terrain.clone(),
                north_pole: self.north_pole,
                sea_level: self.sea_level,
                planet: *planet.params(),
                bedrock: self.bedrock.clone(),
            },
            adjustments,
        )
    }

    /// The settings with a heightmap's and a bedrock's paths made absolute
    /// against the working directory ([`std::path::absolute`]: not
    /// canonicalised, and the files need not exist).
    pub fn with_absolute_paths(&self) -> std::io::Result<WorldSettings> {
        let terrain = match &self.terrain {
            Terrain::Heightmap { path, png_range } => Terrain::Heightmap {
                path: std::path::absolute(path)?,
                png_range: *png_range,
            },
            other => other.clone(),
        };
        Ok(WorldSettings {
            terrain,
            north_pole: self.north_pole,
            sea_level: self.sea_level,
            planet: self.planet,
            bedrock: self
                .bedrock
                .as_deref()
                .map(std::path::absolute)
                .transpose()?,
        })
    }

    /// The world file `fms-climate world` prints for these settings, and the
    /// planet's adjustments: the validated values, a heightmap's and a
    /// bedrock's paths absolute.
    pub fn resolved_text(&self) -> std::io::Result<(String, Vec<Adjustment>)> {
        let (settings, adjustments) = self.validated();
        Ok((settings.with_absolute_paths()?.to_text(), adjustments))
    }

    /// Replace the terrain with the command line's: `continent` (the
    /// `--continent` flag) or a `heightmap` replaces it whole, and drops
    /// the settings' bedrock with it; a `png_range` alone applies to the
    /// current heightmap (and its bedrock), and is unused without one.
    pub fn override_terrain(
        &mut self,
        heightmap: Option<PathBuf>,
        png_range: Option<(f64, f64)>,
        continent: bool,
    ) {
        if continent {
            self.terrain = Terrain::Continent;
            self.bedrock = None;
        } else if let Some(path) = heightmap {
            self.terrain = Terrain::Heightmap { path, png_range };
            self.bedrock = None;
        } else if let (Some(range), Terrain::Heightmap { png_range, .. }) =
            (png_range, &mut self.terrain)
        {
            *png_range = Some(range);
        }
    }

    /// Replace the bedrock with the command line's (`--bedrock`), after
    /// [`override_terrain`](Self::override_terrain); `None` leaves it. An
    /// error, beginning with the key's name, if a bedrock is given and the
    /// terrain is not a heightmap.
    pub fn override_bedrock(&mut self, bedrock: Option<PathBuf>) -> Result<(), String> {
        let Some(path) = bedrock else {
            return Ok(());
        };
        if let Some(terrain) = bedrock_refused(&self.terrain) {
            return Err(format!(
                "bedrock needs a heightmap terrain (--heightmap, or a world file's \
                 `heightmap`): it is the relief under the heightmap's land ice; this world's \
                 terrain is {terrain}"
            ));
        }
        self.bedrock = Some(path);
        Ok(())
    }

    /// Where the world's land ice starts, from its bedrock, on `world` as
    /// [`apply_terrain`](Self::apply_terrain) made it ([`World::land_ice`]),
    /// with what reading the bedrock took; `None` without a bedrock, when
    /// nothing is read.
    pub fn land_ice(
        &self,
        world: &World,
    ) -> Result<Option<(LandIce, HeightmapImport)>, HeightmapError> {
        self.bedrock
            .as_deref()
            .map(|path| world.land_ice(path))
            .transpose()
    }

    /// The settings as a world file, which [`parse`] reads back to the same
    /// settings: a header, the terrain's keys that are set (`bedrock` only
    /// when there is one), its
    /// `north-pole` (for a heightmap or the continent, also when it is
    /// `90,0`; a blank ocean's is unused, not printed, and so reads back as
    /// `90,0`), and the sea's one key (`sea-level`, also when it is 0, or
    /// `ocean-fraction`), then every planet key with its unit and range.
    pub fn to_text(&self) -> String {
        let mut text = String::from(
            "# A world for fms-climate: its terrain and its planet. `--world FILE` reads this\n\
             # file; a key left out keeps Earth's value, and an option given with --world\n\
             # replaces its key. `fms-climate world` prints one.\n\n",
        );
        let planet: Vec<(String, String)> = PLANET_KEYS
            .iter()
            .zip(si_values(&self.planet))
            .map(|(k, si)| {
                let unit = if k.unit.is_empty() {
                    String::new()
                } else {
                    format!("{} ", k.unit)
                };
                (
                    format!("{} = {}", k.name, k.text(si)),
                    format!("{unit}({})", k.range_text()),
                )
            })
            .collect();
        let width = planet
            .iter()
            .map(|(l, _)| l.chars().count())
            .max()
            .unwrap_or(0)
            + 2;
        let line = |text: &mut String, assignment: &str, comment: &str| {
            let pad = width.saturating_sub(assignment.chars().count()).max(2);
            let _ = writeln!(text, "{assignment}{:pad$}# {comment}", "");
        };
        match &self.terrain {
            Terrain::BlankOcean => {
                let _ = writeln!(
                    text,
                    "# Terrain: a uniform floor at {BLANK_OCEAN_ELEVATION} m. Set `heightmap = FILE` (relative to\n\
                     # this file's directory) or `continent = true` for relief."
                );
            }
            Terrain::Continent => {
                text.push_str("# Terrain\n");
                line(&mut text, "continent = true", "the idealized continent");
            }
            Terrain::Heightmap { path, png_range } => {
                text.push_str("# Terrain\n");
                line(
                    &mut text,
                    &format!("heightmap = {}", path.display()),
                    "GeoTIFF, or greyscale PNG",
                );
                if let Some((min, max)) = png_range {
                    line(
                        &mut text,
                        &format!("heightmap-range = {min},{max}"),
                        "m at black and white, PNG only",
                    );
                }
            }
        }
        if let Some(path) = &self.bedrock {
            line(
                &mut text,
                &format!("bedrock = {}", path.display()),
                "the relief under the land ice, as the heightmap",
            );
        }
        if self.terrain != Terrain::BlankOcean {
            line(
                &mut text,
                &format!("north-pole = {}", self.north_pole),
                "the terrain's LAT,LON put at the pole; 90,0 is no turn",
            );
        }
        match self.sea_level {
            SeaLevel::Given(metres) => line(
                &mut text,
                &format!("sea-level = {metres}"),
                "m in the terrain's heights; or ocean-fraction = 0–1",
            ),
            SeaLevel::Placed => line(
                &mut text,
                &format!(
                    "ocean-fraction = {}",
                    OCEAN_FRACTION_KEY.text(self.planet.ocean_fraction)
                ),
                "the sea's share of the sphere (0–1); or sea-level = M",
            ),
        }
        text.push_str("\n# Planet\n");
        for (assignment, comment) in &planet {
            line(&mut text, assignment, comment);
        }
        text
    }

    /// A world on `grid` with this planet ([`planet_params`](Self::planet_params))
    /// and a blank ocean at sea level 0 (see
    /// [`apply_terrain`](Self::apply_terrain)); its
    /// [`adjustments`](World::adjustments) say what validating the planet
    /// changed.
    pub fn new_world(&self, grid: GridOptions) -> World {
        World::new(WorldConfig {
            terrain_frequency: grid.terrain_frequency,
            climate_frequency: grid.climate_frequency,
            steps_per_day: grid.steps_per_day,
            planet: self.planet_params(),
        })
    }

    /// Give `world` this terrain, turned ([`turn`](Self::turn)), at this sea
    /// level ([`World::set_heights`]; a placed level's target is `world`'s
    /// planet's ocean fraction). A blank ocean at a given level of 0 is the
    /// new world's terrain as it is, and is left alone. Returns what a
    /// heightmap's import read.
    pub fn apply_terrain(
        &self,
        world: &mut World,
    ) -> Result<Option<HeightmapImport>, HeightmapError> {
        match &self.terrain {
            Terrain::BlankOcean => {
                if self.sea_level != SeaLevel::default() {
                    let n = world.terrain.mesh.n_cells();
                    world.set_heights(vec![BLANK_OCEAN_ELEVATION; n], self.sea_level);
                }
                Ok(None)
            }
            Terrain::Continent => {
                world.set_idealized_continent_turned(self.sea_level, self.turn().as_ref());
                Ok(None)
            }
            Terrain::Heightmap { path, png_range } => world
                .load_heightmap_turned(path, *png_range, self.sea_level, self.turn().as_ref())
                .map(Some),
        }
    }

    /// The turn the terrain is given: `None` when the north pole is no
    /// turn, and for a blank ocean, which a turn does not change.
    pub fn turn(&self) -> Option<Turn> {
        match self.terrain {
            Terrain::BlankOcean => None,
            _ => self.north_pole.turn(),
        }
    }

    /// The world: [`new_world`](Self::new_world), then
    /// [`apply_terrain`](Self::apply_terrain).
    pub fn build(
        &self,
        grid: GridOptions,
    ) -> Result<(World, Option<HeightmapImport>), HeightmapError> {
        let mut world = self.new_world(grid);
        let import = self.apply_terrain(&mut world)?;
        Ok((world, import))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_key_table_reads_the_fields_it_sets() {
        for (i, key) in PLANET_KEYS.iter().enumerate() {
            let mut planet = PlanetParams::earth();
            key.set(&mut planet, 7.0);
            let values = si_values(&planet);
            let earth = si_values(&PlanetParams::earth());
            for j in 0..PLANET_KEYS.len() {
                if i == j {
                    assert_eq!(values[j], 7.0 * key.scale, "{}", key.name);
                } else {
                    assert_eq!(
                        values[j], earth[j],
                        "{} set {}",
                        key.name, PLANET_KEYS[j].name
                    );
                }
            }
            assert_eq!(key.si(&planet), 7.0 * key.scale);
        }
    }

    #[test]
    fn comments_start_at_the_line_or_after_whitespace() {
        assert_eq!(strip_comment("# all"), "");
        assert_eq!(strip_comment("a = 1 # one"), "a = 1 ");
        assert_eq!(strip_comment("a = 1\t# one"), "a = 1\t");
        assert_eq!(strip_comment("p = maps/#3.png"), "p = maps/#3.png");
        assert_eq!(strip_comment("p = a#b # c"), "p = a#b ");
    }
}
