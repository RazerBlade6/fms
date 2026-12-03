//! The biome a climate supports.
//!
//! A biome is read off a year of one place's monthly climate, as an output
//! only. The rule, applied in this order (Thot and Tcold the warmest and
//! coldest month, MAT the plain mean of the twelve):
//!
//! 1. **Ice**: Thot ≤ 0 °C, or snow of at least `snow_cover` lies in every
//!    month.
//! 2. A *growing month* is at least `growing_temperature` warm with less snow
//!    than `snow_cover`. **Tundra**: Thot is not above `tree_line`, or no month
//!    is a growing month.
//! 3. The moisture index M is the mean over the growing months of
//!    `min(1, soil wetness / free_evaporation)`: the share of the
//!    atmosphere's demand the soil can meet. **Hot desert** or **Cold desert**
//!    where M < `desert`, hot where MAT ≥ `hot`.
//! 4. **Xeric shrubland** where M < `shrubland`.
//! 5. Otherwise by thermal zone: *tropical* where Tcold ≥ `tropical`;
//!    *boreal* where fewer than `boreal_months` months are above `tree_line`;
//!    *temperate* else.
//!    - Tropical: **Tropical rainforest** from `rainforest`, **Tropical
//!      seasonal forest** from `seasonal_forest`, else **Savanna**.
//!    - Temperate: **Temperate forest** from `forest`, else
//!      **Mediterranean** with a dry summer, else **Temperate grassland**.
//!    - Boreal: **Boreal forest** from `forest`, else **Temperate
//!      grassland**.
//!
//! The rule is not read off the Köppen class. Köppen judges water by rain
//! against a temperature-based demand; this rule judges it by the model's own
//! soil water, counted only in the growing season, and judges the season by
//! the model's snow as well as its temperature. It borrows from Köppen only
//! the thermal limits and the dry-summer flag.
//!
//! The rule uses no half-years, so rotating the twelve months leaves the
//! biome and the moisture index unchanged, exactly: the sums behind MAT and M
//! are taken in ascending order of their terms.
//!
//! Where the numbers come from:
//!
//! - The thermal limits (`tree_line`, `tropical`, `boreal_months`, `hot`) are
//!   Köppen's as given by Peel et al. (2007), Table 1: E below 10 °C, A from
//!   18 °C, the `c` summers with fewer than four months above 10 °C, `h` from
//!   a mean of 18 °C.
//! - `free_evaporation` and `snow_cover` are the model's land's: its soil
//!   evaporates freely above 75 % of its capacity, and 10 kg m⁻² of snow
//!   covers it fully. A run passes its own values.
//! - The growing threshold and the five moisture limits are values of
//!   Prentice et al. (1992), Table 1: degree-days are counted over a 5 °C
//!   base; warm grasses and shrubs need a moisture of 0.18 and cool ones 0.33,
//!   trees outside the tropics 0.65 and tropical evergreen trees 0.80, and
//!   tropical raingreen trees bear no more than 0.95. Their use here is this
//!   rule's own: the paper's moisture is the year's actual over equilibrium
//!   evaporation, and it has degree-day sums and further limits that the rule
//!   leaves out (observation O-104).

/// The twelve biomes, numbered 1..=12 in this order (0 is kept for "none",
/// e.g. sea).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Biome {
    /// Land under permanent ice or snow.
    Ice = 1,
    /// Too cold for trees.
    Tundra,
    /// Conifer forest of short summers.
    BorealForest,
    /// Forest of the temperate zone.
    TemperateForest,
    /// Grassland of the temperate and boreal zones.
    TemperateGrassland,
    /// Woodland and scrub of dry summers.
    Mediterranean,
    /// Evergreen forest of the wet tropics.
    TropicalRainforest,
    /// Forest of the tropics with a dry season.
    TropicalSeasonalForest,
    /// Tropical grassland with scattered trees.
    Savanna,
    /// Dry shrubland.
    XericShrubland,
    /// Desert with a mean temperature of at least `hot`.
    HotDesert,
    /// Desert with a mean temperature below `hot`.
    ColdDesert,
}

impl Biome {
    /// Every biome, in index order.
    pub const ALL: [Biome; 12] = [
        Biome::Ice,
        Biome::Tundra,
        Biome::BorealForest,
        Biome::TemperateForest,
        Biome::TemperateGrassland,
        Biome::Mediterranean,
        Biome::TropicalRainforest,
        Biome::TropicalSeasonalForest,
        Biome::Savanna,
        Biome::XericShrubland,
        Biome::HotDesert,
        Biome::ColdDesert,
    ];

    /// The biome's number, 1..=12.
    pub fn index(self) -> u8 {
        self as u8
    }

    /// The biome numbered `index`, or `None` outside 1..=12.
    pub fn from_index(index: u8) -> Option<Biome> {
        match index {
            1..=12 => Some(Biome::ALL[usize::from(index) - 1]),
            _ => None,
        }
    }

    /// The biome's name, for people.
    pub fn name(self) -> &'static str {
        match self {
            Biome::Ice => "Ice",
            Biome::Tundra => "Tundra",
            Biome::BorealForest => "Boreal forest",
            Biome::TemperateForest => "Temperate forest",
            Biome::TemperateGrassland => "Temperate grassland",
            Biome::Mediterranean => "Mediterranean",
            Biome::TropicalRainforest => "Tropical rainforest",
            Biome::TropicalSeasonalForest => "Tropical seasonal forest",
            Biome::Savanna => "Savanna",
            Biome::XericShrubland => "Xeric shrubland",
            Biome::HotDesert => "Hot desert",
            Biome::ColdDesert => "Cold desert",
        }
    }

    /// The biome's stable snake_case key, for files.
    pub fn key(self) -> &'static str {
        match self {
            Biome::Ice => "ice",
            Biome::Tundra => "tundra",
            Biome::BorealForest => "boreal_forest",
            Biome::TemperateForest => "temperate_forest",
            Biome::TemperateGrassland => "temperate_grassland",
            Biome::Mediterranean => "mediterranean",
            Biome::TropicalRainforest => "tropical_rainforest",
            Biome::TropicalSeasonalForest => "tropical_seasonal_forest",
            Biome::Savanna => "savanna",
            Biome::XericShrubland => "xeric_shrubland",
            Biome::HotDesert => "hot_desert",
            Biome::ColdDesert => "cold_desert",
        }
    }

    /// The biome's colour on maps (sRGB).
    pub fn color(self) -> [u8; 3] {
        match self {
            Biome::Ice => [255, 255, 255],
            Biome::Tundra => [160, 185, 170],
            Biome::BorealForest => [30, 95, 75],
            Biome::TemperateForest => [70, 150, 65],
            Biome::TemperateGrassland => [190, 205, 115],
            Biome::Mediterranean => [165, 140, 55],
            Biome::TropicalRainforest => [0, 80, 30],
            Biome::TropicalSeasonalForest => [115, 175, 35],
            Biome::Savanna => [225, 190, 75],
            Biome::XericShrubland => [205, 160, 120],
            Biome::HotDesert => [245, 225, 160],
            Biome::ColdDesert => [180, 165, 185],
        }
    }
}

/// A year of one place's climate.
///
/// Inputs are expected finite. Soil wetness is clamped to 0..=1 and snow to
/// at least 0 before use.
#[derive(Clone, Copy, Debug)]
pub struct Climate<'a> {
    /// Twelve monthly mean temperatures (°C).
    pub temperature: &'a [f64; 12],
    /// Twelve monthly means of the soil's water as a share of its capacity
    /// (0–1).
    pub soil_wetness: &'a [f64; 12],
    /// Twelve monthly means of the snow on the ground (kg m⁻²).
    pub snow: &'a [f64; 12],
    /// Whether the rain has a dry summer by Köppen's criterion (the class's
    /// second letter is `s`).
    pub dry_summer: bool,
}

impl Climate<'_> {
    /// Whether every input is finite.
    fn is_finite(&self) -> bool {
        self.temperature
            .iter()
            .chain(self.soil_wetness)
            .chain(self.snow)
            .all(|v| v.is_finite())
    }
}

/// The limits of the biome rule. See the module documentation for where each
/// comes from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BiomeParams {
    /// Trees need a warmest month above this (°C).
    pub tree_line: f64,
    /// Tropical where the coldest month is at least this (°C).
    pub tropical: f64,
    /// Boreal where fewer months than this are above `tree_line`.
    pub boreal_months: usize,
    /// A desert is hot where the year's mean is at least this (°C).
    pub hot: f64,
    /// Plants grow in months at least this warm (°C) …
    pub growing_temperature: f64,
    /// … with less snow on the ground than this (kg m⁻²).
    pub snow_cover: f64,
    /// The soil evaporates freely above this share of its capacity.
    pub free_evaporation: f64,
    /// Moisture below this is desert.
    pub desert: f64,
    /// Moisture below this is xeric shrubland.
    pub shrubland: f64,
    /// Moisture of at least this is forest, outside the tropics.
    pub forest: f64,
    /// Moisture of at least this is seasonal forest, in the tropics.
    pub seasonal_forest: f64,
    /// Moisture of at least this is rainforest, in the tropics.
    pub rainforest: f64,
}

impl Default for BiomeParams {
    fn default() -> Self {
        BiomeParams {
            tree_line: 10.0,
            tropical: 18.0,
            boreal_months: 4,
            hot: 18.0,
            growing_temperature: 5.0,
            snow_cover: 10.0,
            free_evaporation: 0.75,
            desert: 0.18,
            shrubland: 0.33,
            forest: 0.65,
            seasonal_forest: 0.80,
            rainforest: 0.95,
        }
    }
}

/// Whether month `m` is a growing month.
fn is_growing(climate: &Climate<'_>, params: &BiomeParams, m: usize) -> bool {
    climate.temperature[m] >= params.growing_temperature
        && climate.snow[m].max(0.0) < params.snow_cover
}

/// The sum of `values`, taken in ascending order so that it does not depend
/// on the order the values come in.
fn ordered_sum(values: &mut [f64]) -> f64 {
    values.sort_unstable_by(f64::total_cmp);
    values.iter().sum()
}

/// The number of growing months: months at least `growing_temperature` warm
/// with less snow than `snow_cover`.
///
/// A climate with a non-finite input has none (and debug builds panic).
pub fn growing_months(climate: &Climate<'_>, params: &BiomeParams) -> usize {
    debug_assert!(climate.is_finite(), "non-finite climate input");
    count_growing(climate, params)
}

/// [`growing_months`] without the debug assertion.
fn count_growing(climate: &Climate<'_>, params: &BiomeParams) -> usize {
    if !climate.is_finite() {
        return 0;
    }
    (0..12).filter(|&m| is_growing(climate, params, m)).count()
}

/// The moisture index: the mean over the growing months of
/// `min(1, soil_wetness / free_evaporation)`; `None` when no month is a
/// growing month.
///
/// A `free_evaporation` that is not positive counts every soil as
/// unstressed (a term of 1). A climate with a non-finite input has no growing
/// month, so `None` (and debug builds panic).
pub fn moisture(climate: &Climate<'_>, params: &BiomeParams) -> Option<f64> {
    debug_assert!(climate.is_finite(), "non-finite climate input");
    moisture_index(climate, params)
}

/// [`moisture`] without the debug assertion.
fn moisture_index(climate: &Climate<'_>, params: &BiomeParams) -> Option<f64> {
    if !climate.is_finite() {
        return None;
    }
    let mut terms = [0.0; 12];
    let mut n = 0;
    for m in 0..12 {
        if is_growing(climate, params, m) {
            let wetness = climate.soil_wetness[m].clamp(0.0, 1.0);
            terms[n] = if params.free_evaporation > 0.0 {
                (wetness / params.free_evaporation).min(1.0)
            } else {
                1.0
            };
            n += 1;
        }
    }
    if n == 0 {
        return None;
    }
    Some(ordered_sum(&mut terms[..n]) / n as f64)
}

/// The biome the climate supports, by the rule in the module documentation.
///
/// A climate with a non-finite input is [`Biome::Ice`] (and debug builds
/// panic).
pub fn classify(climate: &Climate<'_>, params: &BiomeParams) -> Biome {
    debug_assert!(climate.is_finite(), "non-finite climate input");
    biome_of(climate, params)
}

/// [`classify`] without the debug assertion.
fn biome_of(climate: &Climate<'_>, params: &BiomeParams) -> Biome {
    if !climate.is_finite() {
        return Biome::Ice;
    }
    let t = climate.temperature;
    let t_hot = t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let t_cold = t.iter().copied().fold(f64::INFINITY, f64::min);

    // 1. Ice.
    if t_hot <= 0.0
        || climate
            .snow
            .iter()
            .all(|&s| s.max(0.0) >= params.snow_cover)
    {
        return Biome::Ice;
    }

    // 2. Tundra.
    let Some(m) = moisture_index(climate, params) else {
        return Biome::Tundra;
    };
    if t_hot <= params.tree_line {
        return Biome::Tundra;
    }

    // 3. Deserts.
    if m < params.desert {
        let mut temperatures = *t;
        let mat = ordered_sum(&mut temperatures) / 12.0;
        return if mat >= params.hot {
            Biome::HotDesert
        } else {
            Biome::ColdDesert
        };
    }

    // 4. Xeric shrubland.
    if m < params.shrubland {
        return Biome::XericShrubland;
    }

    // 5. By thermal zone.
    if t_cold >= params.tropical {
        if m >= params.rainforest {
            Biome::TropicalRainforest
        } else if m >= params.seasonal_forest {
            Biome::TropicalSeasonalForest
        } else {
            Biome::Savanna
        }
    } else if t.iter().filter(|&&v| v > params.tree_line).count() < params.boreal_months {
        if m >= params.forest {
            Biome::BorealForest
        } else {
            Biome::TemperateGrassland
        }
    } else if m >= params.forest {
        Biome::TemperateForest
    } else if climate.dry_summer {
        Biome::Mediterranean
    } else {
        Biome::TemperateGrassland
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An owned climate, for building test cases.
    #[derive(Clone, Debug)]
    struct Owned {
        t: [f64; 12],
        w: [f64; 12],
        s: [f64; 12],
        dry: bool,
    }

    impl Owned {
        /// Twelve months of temperature `t`, wetness `w`, no snow.
        fn flat(t: f64, w: f64) -> Owned {
            Owned {
                t: [t; 12],
                w: [w; 12],
                s: [0.0; 12],
                dry: false,
            }
        }

        fn climate(&self) -> Climate<'_> {
            Climate {
                temperature: &self.t,
                soil_wetness: &self.w,
                snow: &self.s,
                dry_summer: self.dry,
            }
        }

        fn biome(&self) -> Biome {
            classify(&self.climate(), &BiomeParams::default())
        }

        fn moisture(&self) -> Option<f64> {
            moisture(&self.climate(), &BiomeParams::default())
        }

        fn growing(&self) -> usize {
            growing_months(&self.climate(), &BiomeParams::default())
        }

        /// The same climate with its months shifted by `k`.
        fn rotated(&self, k: usize) -> Owned {
            let mut r = self.clone();
            r.t.rotate_left(k);
            r.w.rotate_left(k);
            r.s.rotate_left(k);
            r
        }
    }

    /// A temperate year: −2 °C to 20 °C, every month wetness `w`.
    /// Months: −2, 0, 4, 8, 12, 16, 20, 18, 14, 10, 6, 2 °C.
    /// Growing (≥ 5 °C): 8, 12, 16, 20, 18, 14, 10, 6 (eight months).
    /// Above the tree line (> 10 °C): 12, 16, 20, 18, 14 (five months).
    fn temperate(w: f64) -> Owned {
        Owned {
            t: [
                -2.0, 0.0, 4.0, 8.0, 12.0, 16.0, 20.0, 18.0, 14.0, 10.0, 6.0, 2.0,
            ],
            w: [w; 12],
            s: [0.0; 12],
            dry: false,
        }
    }

    /// A boreal year: −25 °C to 16 °C, every month wetness `w`, snow in the
    /// cold months. Three months above the tree line (12, 16, 14 °C).
    fn boreal(w: f64) -> Owned {
        Owned {
            t: [
                -25.0, -22.0, -14.0, -4.0, 6.0, 12.0, 16.0, 14.0, 7.0, -2.0, -12.0, -20.0,
            ],
            w: [w; 12],
            s: [
                80.0, 90.0, 100.0, 60.0, 0.0, 0.0, 0.0, 0.0, 0.0, 20.0, 50.0, 70.0,
            ],
            dry: false,
        }
    }

    /// A tropical year at 26 °C, for hitting a moisture limit exactly. Four
    /// months lie under snow, so eight are growing and the mean is an exact
    /// division by eight (a mean over twelve can skip the limit). One growing
    /// month has wetness `w`, the rest the wetness whose term is about
    /// `target`; stepping `w` by one ulp moves the sum by at most one of its
    /// ulps, so some `w` gives `target` exactly.
    fn tropical(target: f64) -> impl Fn(f64) -> Owned {
        move |w| {
            let mut c = Owned::flat(26.0, target * BiomeParams::default().free_evaporation);
            c.s[..4].fill(50.0);
            c.w[4] = w;
            c
        }
    }

    /// The wetness `w` at which `make(w)` has a moisture index of exactly
    /// `target`, found by stepping one ulp at a time from the first guess.
    fn wetness_at(make: &impl Fn(f64) -> Owned, target: f64) -> f64 {
        let mut w = target * BiomeParams::default().free_evaporation;
        for _ in 0..10_000 {
            let m = make(w).moisture().unwrap();
            if m == target {
                return w;
            }
            w = if m < target {
                w.next_up()
            } else {
                w.next_down()
            };
        }
        panic!("no wetness gives a moisture index of exactly {target}");
    }

    /// The largest wetness below `w` whose moisture index is below `target`.
    fn wetness_below(make: &impl Fn(f64) -> Owned, w: f64, target: f64) -> f64 {
        let mut v = w;
        while make(v).moisture().unwrap() >= target {
            v = v.next_down();
        }
        v
    }

    // ---- 1. One climate for each biome. ----

    #[test]
    fn one_climate_per_biome() {
        let ice = Owned::flat(-10.0, 0.5);
        assert_eq!(ice.biome(), Biome::Ice);

        let mut tundra = Owned::flat(-15.0, 0.6);
        tundra.t[5] = 6.0;
        tundra.t[6] = 8.0;
        assert_eq!(tundra.biome(), Biome::Tundra);

        assert_eq!(boreal(0.6).biome(), Biome::BorealForest);
        assert_eq!(temperate(0.6).biome(), Biome::TemperateForest);
        assert_eq!(temperate(0.4).biome(), Biome::TemperateGrassland);

        let mut med = temperate(0.4);
        med.dry = true;
        assert_eq!(med.biome(), Biome::Mediterranean);

        assert_eq!(Owned::flat(26.0, 0.8).biome(), Biome::TropicalRainforest);
        assert_eq!(
            Owned::flat(26.0, 0.65).biome(),
            Biome::TropicalSeasonalForest
        );
        assert_eq!(Owned::flat(26.0, 0.45).biome(), Biome::Savanna);
        assert_eq!(Owned::flat(26.0, 0.2).biome(), Biome::XericShrubland);
        assert_eq!(Owned::flat(26.0, 0.05).biome(), Biome::HotDesert);
        assert_eq!(temperate(0.05).biome(), Biome::ColdDesert);
    }

    // ---- 2. Growing months and the moisture index by hand. ----

    #[test]
    fn moisture_all_months_growing() {
        // Wetness 0.3 everywhere: 0.3 / 0.75 = 0.4 each month.
        let c = Owned::flat(20.0, 0.3);
        assert_eq!(c.growing(), 12);
        assert!((c.moisture().unwrap() - 0.4).abs() < 1e-15);
    }

    #[test]
    fn moisture_some_months_too_cold() {
        // Eight growing months; wetness 0.6 in them (0.8 each), 0 elsewhere.
        let mut c = temperate(0.0);
        for m in [3, 4, 5, 6, 7, 8, 9, 10] {
            c.w[m] = 0.6;
        }
        assert_eq!(c.growing(), 8);
        assert!((c.moisture().unwrap() - 0.8).abs() < 1e-15);
        // Half the growing months at 0.15 (0.2 each): mean (4·0.8 + 4·0.2) / 8.
        for m in [3, 5, 7, 9] {
            c.w[m] = 0.15;
        }
        assert!((c.moisture().unwrap() - 0.5).abs() < 1e-15);
    }

    #[test]
    fn moisture_warm_months_under_snow_not_counted() {
        // Twelve warm months; four snow-covered with dry soil.
        let mut c = Owned::flat(12.0, 0.45);
        for m in 0..4 {
            c.s[m] = 50.0;
            c.w[m] = 0.0;
        }
        assert_eq!(c.growing(), 8);
        assert!((c.moisture().unwrap() - 0.6).abs() < 1e-15);
    }

    #[test]
    fn moisture_none_without_growing_month() {
        let c = Owned::flat(4.0, 0.5);
        assert_eq!(c.growing(), 0);
        assert_eq!(c.moisture(), None);
        let mut snowy = Owned::flat(12.0, 0.5);
        snowy.s = [10.0; 12];
        assert_eq!(snowy.growing(), 0);
        assert_eq!(snowy.moisture(), None);
    }

    #[test]
    fn moisture_wet_soil_counts_as_one() {
        let c = Owned::flat(20.0, 0.9);
        assert_eq!(c.moisture(), Some(1.0));
        // Exactly at free evaporation, and above 1 (clamped): still 1.
        assert_eq!(Owned::flat(20.0, 0.75).moisture(), Some(1.0));
        assert_eq!(Owned::flat(20.0, 1.2).moisture(), Some(1.0));
        // Mixed: half at 1.0 (term 1), half at 0.375 (term 0.5).
        let mut m = Owned::flat(20.0, 1.0);
        for v in m.w.iter_mut().step_by(2) {
            *v = 0.375;
        }
        assert_eq!(m.moisture(), Some(0.75));
    }

    #[test]
    fn negative_wetness_and_snow_are_clamped() {
        let c = Owned::flat(20.0, -0.1);
        assert_eq!(c.moisture(), Some(0.0));
        let mut s = Owned::flat(20.0, 0.9);
        s.s = [-5.0; 12];
        assert_eq!(s.growing(), 12);
        assert_eq!(s.biome(), Biome::TropicalRainforest);
    }

    #[test]
    fn free_evaporation_not_positive_means_unstressed() {
        for fe in [0.0, -0.5] {
            let p = BiomeParams {
                free_evaporation: fe,
                ..BiomeParams::default()
            };
            let c = Owned::flat(26.0, 0.0);
            assert_eq!(moisture(&c.climate(), &p), Some(1.0));
            assert_eq!(classify(&c.climate(), &p), Biome::TropicalRainforest);
        }
    }

    // ---- 3. Each limit from both sides. ----

    #[test]
    fn limit_ice_warmest_month() {
        let mut c = Owned::flat(-10.0, 0.6);
        c.t[6] = 0.0;
        assert_eq!(c.biome(), Biome::Ice);
        c.t[6] = 0.0_f64.next_up();
        assert_eq!(c.biome(), Biome::Tundra);
    }

    #[test]
    fn limit_tree_line() {
        // Warm enough to grow in four months, the warmest exactly at 10 °C.
        let mut c = Owned::flat(-10.0, 0.6);
        c.t[5] = 8.0;
        c.t[6] = 10.0;
        c.t[7] = 9.0;
        c.t[8] = 6.0;
        assert_eq!(c.biome(), Biome::Tundra);
        c.t[6] = 10.0_f64.next_up();
        assert_eq!(c.biome(), Biome::BorealForest);
    }

    #[test]
    fn limit_snow_cover() {
        let mut c = Owned::flat(15.0, 0.6);
        c.s = [10.0; 12];
        assert_eq!(c.biome(), Biome::Ice);
        c.s[3] = 10.0_f64.next_down();
        assert_eq!(c.growing(), 1);
        assert_eq!(c.biome(), Biome::TemperateForest);
    }

    #[test]
    fn limit_desert() {
        let p = BiomeParams::default();
        let make = tropical(p.desert);
        let w = wetness_at(&make, p.desert);
        assert_eq!(make(w).biome(), Biome::XericShrubland);
        let below = wetness_below(&make, w, p.desert);
        assert_eq!(make(below).biome(), Biome::HotDesert);
    }

    #[test]
    fn limit_shrubland() {
        let p = BiomeParams::default();
        let w = wetness_at(&temperate, p.shrubland);
        assert_eq!(temperate(w).biome(), Biome::TemperateGrassland);
        let below = wetness_below(&temperate, w, p.shrubland);
        assert_eq!(temperate(below).biome(), Biome::XericShrubland);
    }

    #[test]
    fn limit_forest() {
        let p = BiomeParams::default();
        let w = wetness_at(&temperate, p.forest);
        assert_eq!(temperate(w).biome(), Biome::TemperateForest);
        let below = wetness_below(&temperate, w, p.forest);
        assert_eq!(temperate(below).biome(), Biome::TemperateGrassland);
        // The same limit in the boreal zone.
        let w = wetness_at(&boreal, p.forest);
        assert_eq!(boreal(w).biome(), Biome::BorealForest);
        let below = wetness_below(&boreal, w, p.forest);
        assert_eq!(boreal(below).biome(), Biome::TemperateGrassland);
    }

    #[test]
    fn limit_seasonal_forest() {
        let p = BiomeParams::default();
        let make = tropical(p.seasonal_forest);
        let w = wetness_at(&make, p.seasonal_forest);
        assert_eq!(make(w).biome(), Biome::TropicalSeasonalForest);
        let below = wetness_below(&make, w, p.seasonal_forest);
        assert_eq!(make(below).biome(), Biome::Savanna);
    }

    #[test]
    fn limit_rainforest() {
        let p = BiomeParams::default();
        let make = tropical(p.rainforest);
        let w = wetness_at(&make, p.rainforest);
        assert_eq!(make(w).biome(), Biome::TropicalRainforest);
        let below = wetness_below(&make, w, p.rainforest);
        assert_eq!(make(below).biome(), Biome::TropicalSeasonalForest);
    }

    #[test]
    fn limit_tropical() {
        let mut c = Owned::flat(26.0, 0.9);
        c.t[0] = 18.0;
        assert_eq!(c.biome(), Biome::TropicalRainforest);
        c.t[0] = 18.0_f64.next_down();
        assert_eq!(c.biome(), Biome::TemperateForest);
    }

    #[test]
    fn limit_boreal_months() {
        // Four months above the tree line: temperate.
        let mut c = Owned::flat(-5.0, 0.6);
        c.t[4] = 11.0;
        c.t[5] = 14.0;
        c.t[6] = 16.0;
        c.t[7] = 12.0;
        assert_eq!(c.biome(), Biome::TemperateForest);
        // Three above it and one exactly at it: boreal.
        c.t[7] = 10.0;
        assert_eq!(c.biome(), Biome::BorealForest);
        c.t[7] = 10.0_f64.next_up();
        assert_eq!(c.biome(), Biome::TemperateForest);
    }

    #[test]
    fn limit_hot_desert() {
        let c = Owned::flat(18.0, 0.05);
        assert_eq!(c.biome(), Biome::HotDesert);
        let mut below = c.clone();
        below.t[0] = 18.0 - 1e-9;
        assert_eq!(below.biome(), Biome::ColdDesert);
    }

    #[test]
    fn limit_dry_summer() {
        let mut c = temperate(0.4);
        assert_eq!(c.biome(), Biome::TemperateGrassland);
        c.dry = true;
        assert_eq!(c.biome(), Biome::Mediterranean);
        // At the forest limit the dry summer makes no difference.
        let mut f = temperate(0.6);
        f.dry = true;
        assert_eq!(f.biome(), Biome::TemperateForest);
        // Nor below it in the boreal zone.
        let mut b = boreal(0.4);
        b.dry = true;
        assert_eq!(b.biome(), Biome::TemperateGrassland);
    }

    #[test]
    fn limit_growing_temperature() {
        let mut c = Owned::flat(0.0, 0.6);
        c.t[6] = 5.0;
        assert_eq!(c.growing(), 1);
        c.t[6] = 5.0_f64.next_down();
        assert_eq!(c.growing(), 0);
    }

    // ---- 4. Order of the rule. ----

    #[test]
    fn order_frozen_and_dry_is_ice() {
        assert_eq!(Owned::flat(-20.0, 0.0).biome(), Biome::Ice);
    }

    #[test]
    fn order_cold_and_dry_is_tundra() {
        let mut c = Owned::flat(-10.0, 0.0);
        c.t[5] = 7.0;
        c.t[6] = 9.0;
        assert_eq!(c.moisture(), Some(0.0));
        assert_eq!(c.biome(), Biome::Tundra);
    }

    #[test]
    fn order_dry_tropics_is_desert_or_shrubland() {
        assert_eq!(Owned::flat(28.0, 0.1).biome(), Biome::HotDesert);
        assert_eq!(Owned::flat(28.0, 0.2).biome(), Biome::XericShrubland);
        assert_eq!(Owned::flat(28.0, 0.3).biome(), Biome::Savanna);
    }

    // ---- 5 and 6. A biome for every input; rotation. ----

    /// A small linear congruential generator (Knuth's MMIX constants).
    struct Lcg(u64);

    impl Lcg {
        /// A uniform number in [0, 1), from the top 53 bits.
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }

        fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.next()
        }
    }

    /// The sweep's climates: half with a seasonal cycle, half with every
    /// month drawn independently, all within −90..60 °C, wetness −0.2..1.2
    /// and snow −5..500 kg m⁻².
    fn sweep(n: usize) -> Vec<Owned> {
        let mut rng = Lcg(0x5eed_b10e);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mut c = Owned::flat(0.0, 0.0);
            c.dry = rng.next() < 0.5;
            if i % 2 == 0 {
                let mean = rng.uniform(-90.0, 60.0);
                let amp = rng.uniform(0.0, 30.0);
                let w_mean = rng.uniform(-0.2, 1.2);
                let w_amp = rng.uniform(0.0, 0.5);
                let phase = rng.uniform(0.0, 12.0);
                let snowy = rng.uniform(0.0, 500.0);
                for m in 0..12 {
                    let x = std::f64::consts::TAU * (m as f64 + phase) / 12.0;
                    c.t[m] =
                        (mean + amp * fms_math::cos(x) + rng.uniform(-3.0, 3.0)).clamp(-90.0, 60.0);
                    c.w[m] = (w_mean + w_amp * fms_math::sin(x) + rng.uniform(-0.1, 0.1))
                        .clamp(-0.2, 1.2);
                    c.s[m] = if c.t[m] < 0.0 {
                        snowy
                    } else {
                        rng.uniform(-5.0, 15.0)
                    };
                }
            } else {
                for m in 0..12 {
                    c.t[m] = rng.uniform(-90.0, 60.0);
                    c.w[m] = rng.uniform(-0.2, 1.2);
                    c.s[m] = rng.uniform(-5.0, 500.0);
                }
            }
            out.push(c);
        }
        out
    }

    const SWEEP: usize = 200_000;

    #[test]
    fn every_input_has_a_biome_and_every_biome_occurs() {
        let mut counts = [0usize; 13];
        for c in sweep(SWEEP) {
            let b = c.biome();
            counts[usize::from(b.index())] += 1;
        }
        for b in Biome::ALL {
            println!("{:<26}{:>8}", b.name(), counts[usize::from(b.index())]);
        }
        assert_eq!(counts[0], 0);
        assert_eq!(counts.iter().sum::<usize>(), SWEEP);
        for b in Biome::ALL {
            assert!(
                counts[usize::from(b.index())] > 0,
                "{} never occurs",
                b.name()
            );
        }
    }

    #[test]
    fn rotating_the_months_changes_nothing() {
        for c in sweep(SWEEP) {
            let b = c.biome();
            let m = c.moisture().map(f64::to_bits);
            for k in 1..12 {
                let r = c.rotated(k);
                assert_eq!(r.biome(), b, "{c:?} rotated by {k}");
                assert_eq!(r.moisture().map(f64::to_bits), m, "{c:?} rotated by {k}");
            }
        }
    }

    #[test]
    fn non_finite_input_does_not_panic_without_the_assertion() {
        let p = BiomeParams::default();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for series in 0..3 {
                let mut c = Owned::flat(20.0, 0.6);
                match series {
                    0 => c.t[3] = bad,
                    1 => c.w[3] = bad,
                    _ => c.s[3] = bad,
                }
                assert_eq!(biome_of(&c.climate(), &p), Biome::Ice);
                assert_eq!(moisture_index(&c.climate(), &p), None);
                assert_eq!(count_growing(&c.climate(), &p), 0);
            }
        }
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "non-finite climate input")]
    fn non_finite_input_asserts_in_debug() {
        let mut c = Owned::flat(20.0, 0.6);
        c.t[3] = f64::NAN;
        c.biome();
    }

    // ---- 7. Helpers. ----

    #[test]
    fn index_round_trips() {
        for (i, b) in Biome::ALL.into_iter().enumerate() {
            assert_eq!(usize::from(b.index()), i + 1);
            assert_eq!(Biome::from_index(b.index()), Some(b));
        }
        assert_eq!(Biome::from_index(0), None);
        assert_eq!(Biome::from_index(13), None);
        assert_eq!(Biome::from_index(u8::MAX), None);
    }

    #[test]
    fn names_keys_and_colours_are_unique() {
        let names: std::collections::HashSet<_> = Biome::ALL.iter().map(|b| b.name()).collect();
        let keys: std::collections::HashSet<_> = Biome::ALL.iter().map(|b| b.key()).collect();
        let colours: std::collections::HashSet<_> = Biome::ALL.iter().map(|b| b.color()).collect();
        assert_eq!(names.len(), 12);
        assert_eq!(keys.len(), 12);
        assert_eq!(colours.len(), 12);
        for b in Biome::ALL {
            let k = b.key();
            assert!(k.chars().all(|c| c.is_ascii_lowercase() || c == '_'), "{k}");
            assert_eq!(k, b.name().to_ascii_lowercase().replace(' ', "_"));
        }
    }

    // ---- 8. Changed parameters. ----

    #[test]
    fn changed_parameters_change_the_answer() {
        let p = BiomeParams::default();
        let c = temperate(0.6);
        assert_eq!(classify(&c.climate(), &p), Biome::TemperateForest);
        let higher_forest = BiomeParams { forest: 0.9, ..p };
        assert_eq!(
            classify(&c.climate(), &higher_forest),
            Biome::TemperateGrassland
        );

        let lower_tree_line = BiomeParams {
            tree_line: 5.0,
            ..p
        };
        let mut t = Owned::flat(-10.0, 0.6);
        t.t[5] = 6.0;
        t.t[6] = 8.0;
        assert_eq!(classify(&t.climate(), &p), Biome::Tundra);
        assert_eq!(
            classify(&t.climate(), &lower_tree_line),
            Biome::BorealForest
        );

        let warmer_tropics = BiomeParams {
            tropical: 30.0,
            ..p
        };
        let r = Owned::flat(26.0, 0.9);
        assert_eq!(classify(&r.climate(), &p), Biome::TropicalRainforest);
        assert_eq!(
            classify(&r.climate(), &warmer_tropics),
            Biome::TemperateForest
        );

        let hotter = BiomeParams { hot: 30.0, ..p };
        let d = Owned::flat(26.0, 0.05);
        assert_eq!(classify(&d.climate(), &hotter), Biome::ColdDesert);

        let deeper_snow = BiomeParams {
            snow_cover: 100.0,
            ..p
        };
        let mut s = Owned::flat(15.0, 0.6);
        s.s = [50.0; 12];
        assert_eq!(classify(&s.climate(), &p), Biome::Ice);
        assert_eq!(classify(&s.climate(), &deeper_snow), Biome::TemperateForest);

        let fewer_boreal = BiomeParams {
            boreal_months: 3,
            ..p
        };
        assert_eq!(classify(&boreal(0.6).climate(), &p), Biome::BorealForest);
        assert_eq!(
            classify(&boreal(0.6).climate(), &fewer_boreal),
            Biome::TemperateForest
        );
    }
}
