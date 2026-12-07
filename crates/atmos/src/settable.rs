//! The physics' parameters by name, so that any of them can be changed for
//! one run without recompiling (`fms-climate run --set NAME=VALUE`,
//! `--params FILE`) and a tuned set is plain text.
//!
//! A name is a dotted path through [`PhysicsParams`] and the structs inside
//! it: `radiation.co2_width`, `moisture.clouds.albedo`,
//! `ocean.ice.freezing`, `co2`. A value is written as its type reads it: a
//! number (`inf` allowed, NaN refused), `true` or `false`, a fixed array or
//! pair of numbers as `a,b`, or an enum's variant by name.
//!
//! Every struct lists its fields in the `settable!` macro, whose destructuring has no
//! `..`: a field added later does not compile until it is listed as settable
//! or as excluded, with the option that sets it instead. The intervals and
//! the ocean's spin-up schedule are excluded: the command line derives them
//! from the time step and its own options.
//!
//! Parameter files have one `name = value` per line; `#` starts a comment,
//! and blank lines are allowed. [`list`] writes every name in that format, so
//! its output is itself a valid file.

use std::fmt::Write as _;

use fms_ocean::{EddyParams, EkmanParams, GyreParams, IceParams, JumpLayers, OceanParams};

use crate::column_physics::{LandParams, OrographyParams, PhysicsParams};
use crate::moisture::{CloudParams, MoistureParams};
use crate::radiation::RadiationParams;
use crate::surface_layer::SurfaceLayerParams;

/// Why a value could not be set, below the top level.
#[derive(Clone, Debug, PartialEq)]
pub enum SetError {
    /// No such name.
    Unknown,
    /// The value doesn't read as the field's type.
    Value {
        /// The field's type, as a user writes it.
        type_name: &'static str,
        /// What was wrong.
        why: String,
    },
    /// The name exists but is set another way.
    NotSettable(&'static str),
    /// The name is in a group this run doesn't have (an `Option` that is
    /// `None`), such as Ekman transport turned off.
    Absent,
}

/// Something with parameters that can be listed and set by name.
pub trait Settable {
    /// Append every settable name under `prefix` with its value as text.
    fn list(&self, prefix: &str, out: &mut Vec<(String, String)>);
    /// Set the parameter at `path` (dotted, relative to this; empty for this
    /// value itself) from `value`.
    fn set(&mut self, path: &str, value: &str) -> Result<(), SetError>;
}

/// A value that is set whole from text.
trait Leaf: Sized {
    /// The type as the error messages name it.
    const TYPE: &'static str;
    fn parse(text: &str) -> Result<Self, String>;
    fn show(&self) -> String;
}

/// [`Settable`] for [`Leaf`] types.
macro_rules! leaf_settable {
    ($($ty:ty),* $(,)?) => {
        $(
            impl Settable for $ty {
                fn list(&self, prefix: &str, out: &mut Vec<(String, String)>) {
                    out.push((prefix.to_owned(), Leaf::show(self)));
                }
                fn set(&mut self, path: &str, value: &str) -> Result<(), SetError> {
                    if !path.is_empty() {
                        return Err(SetError::Unknown);
                    }
                    *self = <$ty as Leaf>::parse(value.trim()).map_err(|why| SetError::Value {
                        type_name: <$ty as Leaf>::TYPE,
                        why,
                    })?;
                    Ok(())
                }
            }
        )*
    };
}

fn parse_number(text: &str) -> Result<f64, String> {
    let value: f64 = text
        .trim()
        .parse()
        .map_err(|_| format!("`{}` is not a number", text.trim()))?;
    if value.is_nan() {
        return Err("NaN is not allowed".into());
    }
    Ok(value)
}

impl Leaf for f64 {
    const TYPE: &'static str = "a number";
    fn parse(text: &str) -> Result<Self, String> {
        parse_number(text)
    }
    fn show(&self) -> String {
        format!("{self:?}")
    }
}

impl Leaf for bool {
    const TYPE: &'static str = "true or false";
    fn parse(text: &str) -> Result<Self, String> {
        match text {
            "true" => Ok(true),
            "false" => Ok(false),
            other => Err(format!("`{other}` is neither true nor false")),
        }
    }
    fn show(&self) -> String {
        self.to_string()
    }
}

macro_rules! integer_leaf {
    ($($ty:ty: $name:literal),* $(,)?) => {
        $(
            impl Leaf for $ty {
                const TYPE: &'static str = $name;
                fn parse(text: &str) -> Result<Self, String> {
                    text.parse()
                        .map_err(|_| format!("`{text}` is not {}", $name))
                }
                fn show(&self) -> String {
                    self.to_string()
                }
            }
        )*
    };
}

integer_leaf!(u32: "a whole number from 0", usize: "a whole number from 0", i64: "a whole number");

/// Numbers separated by commas, exactly `n` of them.
fn parse_numbers(text: &str, n: usize) -> Result<Vec<f64>, String> {
    let values = text
        .split(',')
        .map(parse_number)
        .collect::<Result<Vec<_>, _>>()?;
    if values.len() != n {
        return Err(format!("`{text}` has {} values, not {n}", values.len()));
    }
    Ok(values)
}

fn show_numbers(values: &[f64]) -> String {
    let parts: Vec<String> = values.iter().map(|v| format!("{v:?}")).collect();
    parts.join(",")
}

impl Leaf for [f64; 2] {
    const TYPE: &'static str = "two numbers, a,b";
    fn parse(text: &str) -> Result<Self, String> {
        let v = parse_numbers(text, 2)?;
        Ok([v[0], v[1]])
    }
    fn show(&self) -> String {
        show_numbers(self)
    }
}

impl Leaf for [f64; 3] {
    const TYPE: &'static str = "three numbers, a,b,c";
    fn parse(text: &str) -> Result<Self, String> {
        let v = parse_numbers(text, 3)?;
        Ok([v[0], v[1], v[2]])
    }
    fn show(&self) -> String {
        show_numbers(self)
    }
}

impl Leaf for [f64; 4] {
    const TYPE: &'static str = "four numbers, a,b,c,d";
    fn parse(text: &str) -> Result<Self, String> {
        let v = parse_numbers(text, 4)?;
        Ok([v[0], v[1], v[2], v[3]])
    }
    fn show(&self) -> String {
        show_numbers(self)
    }
}

impl Leaf for (f64, f64) {
    const TYPE: &'static str = "two numbers, a,b";
    fn parse(text: &str) -> Result<Self, String> {
        let v = parse_numbers(text, 2)?;
        Ok((v[0], v[1]))
    }
    fn show(&self) -> String {
        show_numbers(&[self.0, self.1])
    }
}

/// [`Leaf`] for a field-less enum, by the names of its variants.
macro_rules! enum_leaf {
    ($ty:ident: $type_name:literal { $($variant:ident = $name:literal),* $(,)? }) => {
        impl Leaf for $ty {
            const TYPE: &'static str = $type_name;
            fn parse(text: &str) -> Result<Self, String> {
                match text {
                    $( $name => Ok($ty::$variant), )*
                    other => Err(format!("`{other}` is not {}", $type_name)),
                }
            }
            fn show(&self) -> String {
                match self {
                    $( $ty::$variant => $name.to_owned(), )*
                }
            }
        }
    };
}

enum_leaf!(JumpLayers: "both or deep" { Both = "both", Deep = "deep" });

leaf_settable!(
    f64,
    bool,
    u32,
    usize,
    i64,
    [f64; 2],
    [f64; 3],
    [f64; 4],
    (f64, f64),
    JumpLayers
);

/// A group that a run may not have: its fields are listed and set only when
/// it is there.
impl<T: Settable> Settable for Option<T> {
    fn list(&self, prefix: &str, out: &mut Vec<(String, String)>) {
        if let Some(inner) = self {
            inner.list(prefix, out);
        }
    }
    fn set(&mut self, path: &str, value: &str) -> Result<(), SetError> {
        match self {
            Some(inner) => inner.set(path, value),
            None => Err(SetError::Absent),
        }
    }
}

/// `prefix.name`, or `name` at the top.
fn join(prefix: &str, name: &str) -> String {
    if prefix.is_empty() {
        name.to_owned()
    } else {
        format!("{prefix}.{name}")
    }
}

/// The first segment of a dotted path and the rest.
fn split(path: &str) -> (&str, &str) {
    path.split_once('.').unwrap_or((path, ""))
}

/// [`Settable`] for a struct of settable fields. Every field is named, as
/// settable or excluded with the reason (and the option that sets it), in an
/// exhaustive destructuring: a field added to the struct doesn't compile
/// until it is listed here.
macro_rules! settable {
    (
        $ty:ident { $($field:ident),* $(,)? }
        $(excluded { $($skip:ident: $why:expr),* $(,)? })?
    ) => {
        impl Settable for $ty {
            fn list(&self, prefix: &str, out: &mut Vec<(String, String)>) {
                let $ty { $($field,)* $($($skip: _,)*)? } = self;
                $( $field.list(&join(prefix, stringify!($field)), out); )*
            }
            fn set(&mut self, path: &str, value: &str) -> Result<(), SetError> {
                let $ty { $($field,)* $($($skip: _,)*)? } = self;
                let (head, rest) = split(path);
                match head {
                    $( stringify!($field) => $field.set(rest, value), )*
                    $($( stringify!($skip) => Err(SetError::NotSettable($why)), )*)?
                    _ => Err(SetError::Unknown),
                }
            }
        }
    };
}

settable!(PhysicsParams {
    radiation,
    moisture,
    co2,
    ocean,
    land,
    orography,
    surface_layer,
    transfer,
    gust,
    lapse_rate,
    lapse_rate_with_gravity,
    convection_time,
} excluded {
    spin_up: "the ocean's spin-up schedule is set with --ocean-jumps, --jump-years, --jump-limit, \
              --jump-layers, --jump-first-year and --jump-every",
    radiation_interval: "the radiation's interval follows from the time step: the most whole steps \
                         within 3 h and an eighth of the solar day",
    transport_interval: "the ocean transport's interval is set with --ocean-interval",
    physics_interval: "the column physics' interval is set with --physics-interval",
});

settable!(RadiationParams {
    co2_width,
    co2_wing,
    co2_reference,
    co2_opacity,
    water_opacity,
    water_edge,
    water_rotation,
    water_rotation_edge,
    water_spread,
    water_weights,
    continuum_opacity,
    surface_humidity,
    ozone_absorption,
    water_absorption,
    near_infrared,
    lapse_rate,
    capped_top_profile,
    top_interface_profile,
    mu,
    sun_angle,
    shortwave_pressure_path,
    albedo,
    cloud_albedo,
    rayleigh,
});

settable!(MoistureParams {
    condensation_humidity,
    condensation_time,
    orographic_humidity,
    convection_humidity,
    convection_time,
    reevaporation,
    snow_temperature,
    clouds,
    exact_condensation_level,
    stratosphere_factor,
    convection_below_top_layer,
});

settable!(CloudParams {
    sigma,
    albedo,
    emissivity,
    critical_humidity,
    overcast_humidity,
    convective,
    max_convective,
    freeze_dry_humidity,
    inversion_cover,
    anvil_temperature,
});

settable!(SurfaceLayerParams {
    charnock,
    gust,
    calm,
    calm_over_land,
    entrainment,
    max_entrainment,
    cumulus,
    drag_factor,
    top_lapse_factor,
    top_excess,
    top_profile,
    wetness_in_buoyancy,
    air_lapse_rate,
    air_humidity_profile,
});

settable!(LandParams {
    albedo,
    roughness,
    soil_depth,
    soil_heat_capacity,
    skin_conductance,
    soil_water_capacity,
    critical_wetness,
    surface_resistance,
    dry_brightening,
    dry_wetness,
    snow_albedo,
    snow_covering,
    ice_sheet_albedo,
    ice_sheet_roughness,
    ice_sheet_years,
    ice_sheet_start_temperature,
    ice_sheet_start_pack,
});

settable!(OrographyParams {
    rain_efficiency,
    full_relief,
    hill_spacing,
    drag,
    max_drag_rate,
});

settable!(OceanParams {
    density,
    specific_heat,
    mixed_depth,
    deep_depth,
    diffusivity,
    convective_adjustment,
    deep_start_limit,
    ice,
    ekman,
    eddies,
    gyres,
    rotation_scaling,
});

settable!(IceParams {
    freezing,
    melting,
    density,
    specific_heat,
    conductivity,
    fusion,
    snow_density,
    snow_conductivity,
    snow_critical,
    snow_albedo,
    snow_blown,
    min_thickness,
    thin,
    thick,
    new,
    max_thickness,
    min_fraction,
    max_fraction,
    albedo_limit,
    albedo_depth,
    roughness,
    sea_density,
    ocean_exchange,
    min_friction_velocity,
});

settable!(EkmanParams { friction, sverdrup });

settable!(EddyParams {
    diffusivity,
    max_slope,
    separation,
    min_contrast,
});

settable!(GyreParams {
    friction,
    depth,
    averaging,
    interval,
});

/// Every settable name of `params` with its value, in the order of the
/// structs' fields.
pub fn list(params: &PhysicsParams) -> Vec<(String, String)> {
    let mut out = Vec::new();
    params.list("", &mut out);
    out
}

/// [`list`] as a parameter file: one `name = value` per line.
pub fn list_text(params: &PhysicsParams) -> String {
    let mut text = String::new();
    for (name, value) in list(params) {
        let _ = writeln!(text, "{name} = {value}");
    }
    text
}

/// Levenshtein distance, in characters.
fn distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, &cb) in b.iter().enumerate() {
            let above = row[j + 1];
            row[j + 1] = (diagonal + usize::from(ca != cb))
                .min(row[j] + 1)
                .min(above + 1);
            diagonal = above;
        }
    }
    row[b.len()]
}

/// Up to three settable names closest to `name`: those ending in the same
/// field first, then those whose field contains its last part, then the
/// nearest in spelling.
fn suggestions(name: &str) -> Vec<String> {
    let names: Vec<String> = list(&PhysicsParams::default())
        .into_iter()
        .map(|(n, _)| n)
        .collect();
    let last = name.rsplit('.').next().unwrap_or(name);
    let mut scored: Vec<(usize, &String)> = names
        .iter()
        .map(|n| {
            let tail = n.rsplit('.').next().unwrap_or(n);
            let score = if tail == last {
                0
            } else if tail.contains(last) || n.starts_with(name) {
                1
            } else {
                2 + distance(name, n).min(distance(last, tail) + 2)
            };
            (score, n)
        })
        .collect();
    scored.sort();
    let limit = 1 + (name.chars().count() / 3).max(3);
    scored
        .into_iter()
        .filter(|(score, _)| *score <= limit)
        .take(3)
        .map(|(_, n)| n.clone())
        .collect()
}

/// Set the parameter `name` of `params` to `value`, with an error that says
/// what to do instead.
pub fn set(params: &mut PhysicsParams, name: &str, value: &str) -> Result<(), String> {
    let name = name.trim();
    if name.is_empty() || name.split('.').any(str::is_empty) {
        return Err(format!("`{name}` is not a parameter name"));
    }
    params.set(name, value).map_err(|e| match e {
        SetError::Unknown => {
            let near = suggestions(name);
            let hint = if near.is_empty() {
                String::new()
            } else {
                format!("; did you mean {}?", near.join(", "))
            };
            format!(
                "no parameter `{name}`{hint} (`fms-climate params` lists every parameter that can be set)"
            )
        }
        SetError::Value { type_name, why } => {
            format!("parameter `{name}` takes {type_name}: {why}")
        }
        SetError::NotSettable(why) => format!("`{name}` cannot be set by name: {why}"),
        SetError::Absent => {
            let group = name.rsplit_once('.').map_or(name, |(g, _)| g);
            format!("`{name}` cannot be set: this run has no `{group}` (it is turned off)")
        }
    })
}

/// The value of the settable `name` in `params`, if there is one.
pub fn get(params: &PhysicsParams, name: &str) -> Option<String> {
    list(params)
        .into_iter()
        .find(|(n, _)| n == name)
        .map(|(_, v)| v)
}

/// One `name = value` of a parameter file or of `--set`.
#[derive(Clone, Debug, PartialEq)]
pub struct Assignment {
    /// The parameter's name.
    pub name: String,
    /// Its value, as written.
    pub value: String,
    /// Where it came from, for errors: `--set` or `FILE:LINE`.
    pub origin: String,
}

/// `name=value` (spaces round either allowed), from `origin`.
pub fn parse_assignment(text: &str, origin: &str) -> Result<Assignment, String> {
    let Some((name, value)) = text.split_once('=') else {
        return Err(format!("{origin}: `{}` is not NAME = VALUE", text.trim()));
    };
    let (name, value) = (name.trim(), value.trim());
    if name.is_empty() || value.is_empty() {
        return Err(format!("{origin}: `{}` is not NAME = VALUE", text.trim()));
    }
    Ok(Assignment {
        name: name.to_owned(),
        value: value.to_owned(),
        origin: origin.to_owned(),
    })
}

/// The assignments of a parameter file's `text`, read from `file` (for
/// errors): one `name = value` per line, `#` starting a comment.
pub fn parse_file(text: &str, file: &str) -> Result<Vec<Assignment>, String> {
    let mut out = Vec::new();
    for (k, line) in text.lines().enumerate() {
        let line = line
            .split_once('#')
            .map_or(line, |(before, _)| before)
            .trim();
        if line.is_empty() {
            continue;
        }
        out.push(parse_assignment(line, &format!("{file}:{}", k + 1))?);
    }
    Ok(out)
}

/// One parameter the overrides changed: its name, its value now and before.
#[derive(Clone, Debug, PartialEq)]
pub struct Override {
    /// The parameter's name.
    pub name: String,
    /// Its value after every assignment.
    pub value: String,
    /// Its value before any.
    pub default: String,
}

/// Apply `assignments` to `params` in order (later wins), and return one
/// [`Override`] per name assigned, in the order each first appears. The
/// result is then checked as a whole ([`RadiationParams::check`]: the water
/// weights; [`LandParams::check`]: the dry brightening); values they refuse
/// are an error, not corrected.
pub fn apply(
    params: &mut PhysicsParams,
    assignments: &[Assignment],
) -> Result<Vec<Override>, String> {
    let before = *params;
    let mut names: Vec<String> = Vec::new();
    for a in assignments {
        set(params, &a.name, &a.value).map_err(|e| format!("{}: {e}", a.origin))?;
        if !names.contains(&a.name) {
            names.push(a.name.clone());
        }
    }
    params.radiation.check()?;
    params.land.check()?;
    Ok(names
        .into_iter()
        .map(|name| Override {
            value: get(params, &name).expect("a name just set is listed"),
            default: get(&before, &name).expect("a name just set is listed"),
            name,
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The names that can't be set by name: the excluded fields at the top.
    const EXCLUDED: [&str; 4] = [
        "spin_up",
        "radiation_interval",
        "transport_interval",
        "physics_interval",
    ];

    #[test]
    fn numbers_set_and_nan_is_refused() {
        let mut p = PhysicsParams::default();
        set(&mut p, "radiation.co2_width", "170").unwrap();
        assert_eq!(p.radiation.co2_width, 170.0);
        set(&mut p, "surface_layer.top_excess", "inf").unwrap();
        assert_eq!(p.surface_layer.top_excess, f64::INFINITY);
        set(&mut p, "co2", "1e3").unwrap();
        assert_eq!(p.co2, 1000.0);
        let e = set(&mut p, "land.albedo", "NaN").unwrap_err();
        assert!(e.contains("land.albedo") && e.contains("NaN"), "{e}");
        let e = set(&mut p, "land.albedo", "bright").unwrap_err();
        assert!(e.contains("takes a number"), "{e}");
        assert_eq!(p.land.albedo, LandParams::default().albedo);
    }

    #[test]
    fn booleans_arrays_pairs_and_nested_groups_set() {
        let mut p = PhysicsParams::default();
        set(&mut p, "ocean.convective_adjustment", "false").unwrap();
        assert!(!p.ocean.convective_adjustment);
        assert!(set(&mut p, "ocean.convective_adjustment", "no").is_err());
        set(&mut p, "moisture.clouds.albedo", "0.45, 0.55").unwrap();
        assert_eq!(p.moisture.clouds.albedo, [0.45, 0.55]);
        let e = set(&mut p, "moisture.clouds.albedo", "0.45").unwrap_err();
        assert!(e.contains("two numbers"), "{e}");
        set(&mut p, "moisture.condensation_humidity", "0.4,0.7,0.85").unwrap();
        assert_eq!(p.moisture.condensation_humidity, [0.4, 0.7, 0.85]);
        set(&mut p, "radiation.water_weights", "0.1,0.2,0.3,0.4").unwrap();
        assert_eq!(p.radiation.water_weights, [0.1, 0.2, 0.3, 0.4]);
        let e = set(&mut p, "radiation.water_weights", "0.5,0.5").unwrap_err();
        assert!(e.contains("four numbers"), "{e}");
        set(&mut p, "moisture.snow_temperature", "270,276").unwrap();
        assert_eq!(p.moisture.snow_temperature, (270.0, 276.0));
        set(&mut p, "ocean.ice.freezing", "271").unwrap();
        assert_eq!(p.ocean.ice.unwrap().freezing, 271.0);
        set(&mut p, "ocean.ekman.sverdrup", "false").unwrap();
        assert!(!p.ocean.ekman.unwrap().sverdrup);
        assert!(p.radiation.capped_top_profile);
        set(&mut p, "radiation.capped_top_profile", "false").unwrap();
        assert!(!p.radiation.capped_top_profile);
        assert_eq!(
            get(&p, "radiation.capped_top_profile").as_deref(),
            Some("false")
        );
        assert!(set(&mut p, "radiation.capped_top_profile", "1").is_err());
        assert!(!p.radiation.top_interface_profile);
        set(&mut p, "radiation.top_interface_profile", "true").unwrap();
        assert!(p.radiation.top_interface_profile);
        assert_eq!(
            get(&p, "radiation.top_interface_profile").as_deref(),
            Some("true")
        );
        assert!(set(&mut p, "radiation.top_interface_profile", "1").is_err());
        set(&mut p, "radiation.top_interface_profile", "false").unwrap();
        assert!(!p.radiation.top_interface_profile);
        assert!(!p.radiation.sun_angle);
        set(&mut p, "radiation.sun_angle", "true").unwrap();
        assert!(p.radiation.sun_angle);
        assert_eq!(get(&p, "radiation.sun_angle").as_deref(), Some("true"));
        assert!(set(&mut p, "radiation.sun_angle", "1").is_err());
        assert!(p.radiation.shortwave_pressure_path);
        set(&mut p, "radiation.shortwave_pressure_path", "false").unwrap();
        assert!(!p.radiation.shortwave_pressure_path);
        assert_eq!(
            get(&p, "radiation.shortwave_pressure_path").as_deref(),
            Some("false")
        );
        assert!(set(&mut p, "radiation.shortwave_pressure_path", "1").is_err());
        assert!(!p.moisture.clouds.inversion_cover);
        set(&mut p, "moisture.clouds.inversion_cover", "true").unwrap();
        assert!(p.moisture.clouds.inversion_cover);
        assert_eq!(
            get(&p, "moisture.clouds.inversion_cover").as_deref(),
            Some("true")
        );
        assert!(set(&mut p, "moisture.clouds.inversion_cover", "1").is_err());
        assert_eq!(p.moisture.stratosphere_factor, 0.926);
        set(&mut p, "moisture.stratosphere_factor", "0.9").unwrap();
        assert_eq!(p.moisture.stratosphere_factor, 0.9);
        assert_eq!(
            get(&p, "moisture.stratosphere_factor").as_deref(),
            Some("0.9")
        );
        assert!(!p.moisture.convection_below_top_layer);
        set(&mut p, "moisture.convection_below_top_layer", "true").unwrap();
        assert!(p.moisture.convection_below_top_layer);
        assert_eq!(
            get(&p, "moisture.convection_below_top_layer").as_deref(),
            Some("true")
        );
        assert!(set(&mut p, "moisture.convection_below_top_layer", "1").is_err());
        assert_eq!(p.moisture.clouds.anvil_temperature, 0.0);
        set(&mut p, "moisture.clouds.anvil_temperature", "220").unwrap();
        assert_eq!(p.moisture.clouds.anvil_temperature, 220.0);
        assert_eq!(
            get(&p, "moisture.clouds.anvil_temperature").as_deref(),
            Some("220.0")
        );
        assert_eq!(p.surface_layer.air_lapse_rate, 0.0065);
        set(&mut p, "surface_layer.air_lapse_rate", "0").unwrap();
        assert_eq!(p.surface_layer.air_lapse_rate, 0.0);
        assert_eq!(
            get(&p, "surface_layer.air_lapse_rate").as_deref(),
            Some("0.0")
        );
        assert!(p.surface_layer.top_profile);
        set(&mut p, "surface_layer.top_profile", "false").unwrap();
        assert!(!p.surface_layer.top_profile);
        assert_eq!(
            get(&p, "surface_layer.top_profile").as_deref(),
            Some("false")
        );
        assert!(set(&mut p, "surface_layer.top_profile", "1").is_err());
        assert!(p.surface_layer.air_humidity_profile);
        set(&mut p, "surface_layer.air_humidity_profile", "false").unwrap();
        assert!(!p.surface_layer.air_humidity_profile);
        assert_eq!(
            get(&p, "surface_layer.air_humidity_profile").as_deref(),
            Some("false")
        );
        assert!(set(&mut p, "surface_layer.air_humidity_profile", "1").is_err());
        assert_eq!(p.surface_layer.calm_over_land, 1.3);
        assert_eq!(
            get(&p, "surface_layer.calm_over_land").as_deref(),
            Some("1.3")
        );
        set(&mut p, "surface_layer.calm_over_land", "0.5").unwrap();
        assert_eq!(p.surface_layer.calm_over_land, 0.5);
        set(&mut p, "ocean.eddies.max_slope", "0.003").unwrap();
        set(&mut p, "ocean.gyres.depth", "800").unwrap();
        assert_eq!(p.ocean.gyres.unwrap().depth, 800.0);
    }

    #[test]
    fn the_water_rotation_and_its_edge_set_and_read_back() {
        let mut p = PhysicsParams::default();
        assert_eq!(p.radiation.water_rotation, 1.0);
        assert_eq!(p.radiation.water_rotation_edge, 350.0);
        set(&mut p, "radiation.water_rotation", "20").unwrap();
        assert_eq!(p.radiation.water_rotation, 20.0);
        assert_eq!(get(&p, "radiation.water_rotation").as_deref(), Some("20.0"));
        set(&mut p, "radiation.water_rotation_edge", "300").unwrap();
        assert_eq!(p.radiation.water_rotation_edge, 300.0);
        assert_eq!(
            get(&p, "radiation.water_rotation_edge").as_deref(),
            Some("300.0")
        );
        let text = list_text(&p);
        let mut back = PhysicsParams::default();
        apply(&mut back, &parse_file(&text, "list").unwrap()).unwrap();
        assert_eq!(format!("{back:?}"), format!("{p:?}"));
    }

    #[test]
    fn the_lands_surface_resistance_sets_and_reads_back() {
        let name = "land.surface_resistance";
        let mut p = PhysicsParams::default();
        assert_eq!(p.land.surface_resistance, 0.0);
        assert_eq!(get(&p, name).as_deref(), Some("0.0"));
        set(&mut p, name, "70").unwrap();
        assert_eq!(p.land.surface_resistance, 70.0);
        assert_eq!(get(&p, name).as_deref(), Some("70.0"));
        let text = list_text(&p);
        let mut back = PhysicsParams::default();
        apply(&mut back, &parse_file(&text, "list").unwrap()).unwrap();
        assert_eq!(format!("{back:?}"), format!("{p:?}"));
        set(&mut p, name, "0").unwrap();
        assert_eq!(p, PhysicsParams::default());
    }

    #[test]
    fn the_lands_dry_brightening_sets_reads_back_and_refuses_bad_values() {
        let names = list(&PhysicsParams::default());
        for (name, default) in [("land.dry_brightening", "0.0"), ("land.dry_wetness", "0.3")] {
            assert!(
                names.iter().any(|(n, v)| n == name && v == default),
                "{name} is not listed at {default}"
            );
        }
        let mut p = PhysicsParams::default();
        assert_eq!(p.land.dry_brightening, 0.0);
        assert_eq!(p.land.dry_wetness, 0.3);
        set(&mut p, "land.dry_brightening", "0.193").unwrap();
        set(&mut p, "land.dry_wetness", "0.25").unwrap();
        assert_eq!(p.land.dry_brightening, 0.193);
        assert_eq!(p.land.dry_wetness, 0.25);
        assert_eq!(get(&p, "land.dry_brightening").as_deref(), Some("0.193"));
        assert_eq!(get(&p, "land.dry_wetness").as_deref(), Some("0.25"));
        // The listing read back onto the defaults sets them again.
        let text = list_text(&p);
        let mut back = PhysicsParams::default();
        apply(&mut back, &parse_file(&text, "list").unwrap()).unwrap();
        assert_eq!(format!("{back:?}"), format!("{p:?}"));
        set(&mut p, "land.dry_brightening", "0").unwrap();
        set(&mut p, "land.dry_wetness", "0.3").unwrap();
        assert_eq!(p, PhysicsParams::default());
        // NaN is refused by name; the rest by the land's check, as the
        // water weights are by the radiation's.
        assert!(set(&mut p, "land.dry_brightening", "NaN").is_err());
        assert!(set(&mut p, "land.dry_wetness", "NaN").is_err());
        for (name, bad) in [
            ("land.dry_brightening", "-0.1"),
            ("land.dry_brightening", "inf"),
            ("land.dry_wetness", "0"),
            ("land.dry_wetness", "-0.3"),
            ("land.dry_wetness", "inf"),
        ] {
            let mut p = PhysicsParams::default();
            let assignment = parse_assignment(&format!("{name}={bad}"), "--set").unwrap();
            let e = apply(&mut p, &[assignment]).unwrap_err();
            assert!(e.contains(name), "{name} = {bad}: {e}");
        }
        // The edges that are allowed.
        let mut p = PhysicsParams::default();
        let fine = parse_file("land.dry_brightening = 0\nland.dry_wetness = 1e-9\n", "f").unwrap();
        apply(&mut p, &fine).unwrap();
    }

    #[test]
    fn the_single_columns_lapse_rate_with_gravity_sets_and_reads_back() {
        let name = "lapse_rate_with_gravity";
        let mut p = PhysicsParams::default();
        assert!(p.lapse_rate_with_gravity);
        assert!(list(&p).iter().any(|(n, v)| n == name && v == "true"));
        set(&mut p, name, "false").unwrap();
        assert!(!p.lapse_rate_with_gravity);
        assert_eq!(get(&p, name).as_deref(), Some("false"));
        let e = set(&mut p, name, "1").unwrap_err();
        assert!(
            e.contains(name) && e.contains("neither true nor false"),
            "{e}"
        );
        assert!(!p.lapse_rate_with_gravity);
        // The listing read back onto the defaults sets it again.
        let text = list_text(&p);
        assert!(text.contains("lapse_rate_with_gravity = false\n"), "{text}");
        let mut back = PhysicsParams::default();
        apply(&mut back, &parse_file(&text, "list").unwrap()).unwrap();
        assert_eq!(format!("{back:?}"), format!("{p:?}"));
        set(&mut p, name, "true").unwrap();
        assert_eq!(p, PhysicsParams::default());
    }

    #[test]
    fn integers_and_enums_read_their_text() {
        let mut n = 3_u32;
        n.set("", "7").unwrap();
        assert_eq!(n, 7);
        assert!(matches!(n.set("", "-1"), Err(SetError::Value { .. })));
        let mut layers = JumpLayers::Both;
        layers.set("", "deep").unwrap();
        assert_eq!(layers, JumpLayers::Deep);
        assert!(layers.set("", "shallow").is_err());
        let mut out = Vec::new();
        layers.list("layers", &mut out);
        assert_eq!(out, [("layers".to_owned(), "deep".to_owned())]);
    }

    #[test]
    fn an_absent_group_says_so() {
        let mut p = PhysicsParams {
            ocean: OceanParams::still(),
            ..PhysicsParams::default()
        };
        let e = set(&mut p, "ocean.ekman.friction", "2e-5").unwrap_err();
        assert!(e.contains("no `ocean.ekman`"), "{e}");
        assert!(!list(&p).iter().any(|(n, _)| n.starts_with("ocean.ekman")));
    }

    #[test]
    fn unknown_names_suggest_the_nearest() {
        let mut p = PhysicsParams::default();
        let e = set(&mut p, "freeze_dry_humidity", "0").unwrap_err();
        assert!(e.contains("moisture.clouds.freeze_dry_humidity"), "{e}");
        assert!(e.contains("fms-climate params"), "{e}");
        let e = set(&mut p, "radiation.co2_widht", "1").unwrap_err();
        assert!(e.contains("radiation.co2_width"), "{e}");
        // A leaf has no fields below it.
        let e = set(&mut p, "co2.width", "1").unwrap_err();
        assert!(e.contains("no parameter"), "{e}");
        assert!(set(&mut p, "radiation", "1").is_err());
        assert!(set(&mut p, "radiation..mu", "1").is_err());
    }

    #[test]
    fn the_intervals_and_spin_up_name_their_options() {
        let mut p = PhysicsParams::default();
        let e = set(&mut p, "physics_interval", "60").unwrap_err();
        assert!(e.contains("--physics-interval"), "{e}");
        let e = set(&mut p, "spin_up.jumps", "0").unwrap_err();
        assert!(e.contains("--ocean-jumps"), "{e}");
        let e = set(&mut p, "transport_interval", "1").unwrap_err();
        assert!(e.contains("--ocean-interval"), "{e}");
        let e = set(&mut p, "radiation_interval", "1").unwrap_err();
        assert!(e.contains("time step"), "{e}");
        assert!(
            !list(&p)
                .iter()
                .any(|(n, _)| EXCLUDED.iter().any(|x| n.starts_with(x)))
        );
    }

    #[test]
    fn the_file_parser_reads_names_values_and_comments() {
        let text = "# tuning\n\nradiation.mu = 0.55   # a comment\n  co2=280\nland.albedo = 0.25\n";
        let a = parse_file(text, "f.txt").unwrap();
        assert_eq!(a.len(), 3);
        assert_eq!(a[0].name, "radiation.mu");
        assert_eq!(a[0].value, "0.55");
        assert_eq!(a[0].origin, "f.txt:3");
        assert_eq!(a[1].value, "280");
        let e = parse_file("radiation.mu 0.5\n", "f.txt").unwrap_err();
        assert!(e.starts_with("f.txt:1"), "{e}");
        assert!(parse_file("co2 =\n", "f.txt").is_err());
        assert!(parse_assignment("=1", "--set").is_err());
    }

    #[test]
    fn later_assignments_win_and_each_name_is_recorded_once() {
        let mut p = PhysicsParams::default();
        let a = parse_file("co2 = 280\nland.albedo = 0.3\nco2 = 560\n", "f").unwrap();
        let done = apply(&mut p, &a).unwrap();
        assert_eq!(p.co2, 560.0);
        assert_eq!(
            done,
            [
                Override {
                    name: "co2".into(),
                    value: "560.0".into(),
                    default: "420.0".into()
                },
                Override {
                    name: "land.albedo".into(),
                    value: "0.3".into(),
                    default: "0.2389".into()
                },
            ]
        );
        let e = apply(&mut p, &[parse_assignment("nope=1", "--set").unwrap()]).unwrap_err();
        assert!(e.starts_with("--set: no parameter"), "{e}");
    }

    #[test]
    fn water_weights_that_are_not_shares_are_refused() {
        let mut p = PhysicsParams::default();
        let done = apply(
            &mut p,
            &[parse_assignment("radiation.water_weights = 0.1,0.2,0.3,0.4", "--set").unwrap()],
        )
        .unwrap();
        assert_eq!(done[0].value, "0.1,0.2,0.3,0.4");
        assert_eq!(
            done[0].default,
            "0.0260684499,0.0769300909,0.227026882,0.6699745773"
        );
        for bad in ["0.1,0.2,0.3,0.5", "0.6,0.5,0.0,-0.1", "0.2,0.2,0.2,0.2"] {
            let mut p = PhysicsParams::default();
            let set = format!("radiation.water_weights={bad}");
            let e = apply(&mut p, &[parse_assignment(&set, "--set").unwrap()]).unwrap_err();
            assert!(e.contains("radiation.water_weights"), "{e}");
        }
    }

    #[test]
    fn the_list_read_back_changes_nothing() {
        // Values chosen to exercise formatting: small, large, infinite,
        // arrays and pairs.
        let mut p = PhysicsParams::default();
        set(&mut p, "surface_layer.top_excess", "inf").unwrap();
        set(&mut p, "orography.max_drag_rate", "9.259259259259259e-5").unwrap();
        set(&mut p, "ocean.ice.fusion", "333999.99999999994").unwrap();
        set(&mut p, "radiation.capped_top_profile", "true").unwrap();
        set(&mut p, "radiation.sun_angle", "true").unwrap();
        set(&mut p, "radiation.shortwave_pressure_path", "true").unwrap();
        set(&mut p, "radiation.top_interface_profile", "true").unwrap();
        set(&mut p, "moisture.clouds.inversion_cover", "true").unwrap();
        set(&mut p, "moisture.stratosphere_factor", "0.9").unwrap();
        set(&mut p, "moisture.convection_below_top_layer", "true").unwrap();
        set(&mut p, "moisture.clouds.anvil_temperature", "219.5").unwrap();
        set(&mut p, "surface_layer.air_lapse_rate", "0.0065").unwrap();
        set(&mut p, "surface_layer.top_profile", "true").unwrap();
        set(&mut p, "surface_layer.air_humidity_profile", "true").unwrap();
        set(&mut p, "surface_layer.calm_over_land", "0.5").unwrap();
        for params in [PhysicsParams::default(), p] {
            let text = list_text(&params);
            let mut back = PhysicsParams {
                co2: 1.0,
                land: LandParams {
                    albedo: 0.9,
                    ..LandParams::default()
                },
                ..params
            };
            apply(&mut back, &parse_file(&text, "list").unwrap()).unwrap();
            assert_eq!(format!("{back:?}"), format!("{params:?}"));
        }
    }

    #[test]
    fn every_field_is_listed_once() {
        let names: Vec<String> = list(&PhysicsParams::default())
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        let mut unique = names.clone();
        unique.sort();
        unique.dedup();
        assert_eq!(unique.len(), names.len());
        // Each top-level struct's own field count (the destructuring in
        // `settable!` already makes a missing field a compile error).
        let count = |prefix: &str| names.iter().filter(|n| n.starts_with(prefix)).count();
        assert_eq!(count("radiation."), 24);
        assert_eq!(count("moisture.clouds."), 10);
        assert_eq!(count("moisture."), 10 + 10);
        assert_eq!(count("surface_layer."), 14);
        assert_eq!(count("land."), 17);
        assert_eq!(count("orography."), 5);
        assert_eq!(count("ocean.ice."), 24);
        assert_eq!(count("ocean.ekman."), 2);
        assert_eq!(count("ocean.eddies."), 4);
        assert_eq!(count("ocean.gyres."), 4);
        assert_eq!(count("ocean."), 8 + 24 + 2 + 4 + 4);
        assert_eq!(names.len(), 24 + 20 + 14 + 17 + 5 + 42 + 6);
        // Every name sets.
        let mut p = PhysicsParams::default();
        for (name, value) in list(&PhysicsParams::default()) {
            set(&mut p, &name, &value).unwrap();
        }
        assert_eq!(p, PhysicsParams::default());
    }
}
