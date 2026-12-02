//! The Köppen–Geiger classification of a year of monthly normals.
//!
//! The criteria are those of Peel, Finlayson & McMahon (2007), "Updated world
//! map of the Köppen–Geiger climate classification", HESS 11, 1633–1644,
//! Table 1 and §2. Precipitation is in mm, temperature in °C.
//!
//! - MAP: the year's total precipitation. MAT: the mean temperature.
//! - Thot, Tcold: the hottest and the coldest month. Tmon10: the number of
//!   months above 10. Pdry: the driest month.
//! - Psdry, Pswet: the driest and the wettest month of summer. Pwdry, Pwwet:
//!   the same of winter. Summer and winter are the warmer and the cooler of
//!   two fixed six-month halves.
//! - Pthreshold: 2·MAT if 70% of MAP falls in winter, 2·MAT + 28 if 70% falls
//!   in summer, otherwise 2·MAT + 14.
//!
//! The classes, B first:
//!
//! - B: MAP < 10·Pthreshold. W: MAP < 5·Pthreshold, otherwise S. h: MAT ≥ 18,
//!   otherwise k.
//! - A: Tcold ≥ 18. f: Pdry ≥ 60. m: not f and Pdry ≥ 100 − MAP/25.
//!   w: otherwise.
//! - C: Thot > 10 and 0 < Tcold < 18. D: Thot > 10 and Tcold ≤ 0.
//!   - s: Psdry < 40 and Psdry < Pwwet/3. w: Pwdry < Pswet/10. f: neither.
//!     Both: w if summer's precipitation exceeds winter's, otherwise s.
//!   - a: Thot ≥ 22. b: not a and Tmon10 ≥ 4. d (D only): not a or b and
//!     Tcold < −38. c: the rest.
//! - E: Thot < 10. T: Thot > 0. F: Thot ≤ 0.
//!
//! Decisions:
//!
//! - The halves are fixed by the caller: months `half_start .. half_start + 6`
//!   (cyclically) and the rest. The model's months count from the March
//!   equinox, `half_start = 0`; calendar months from January,
//!   `half_start = 3` (April to September, as the paper's AMJJAS).
//! - Summer is the half with the higher mean temperature; on an exact tie, the
//!   half that begins at `half_start`.
//! - "70% of MAP" is at least 70%.
//! - A year with no precipitation takes the "otherwise" rule, 2·MAT + 14,
//!   where the paper is silent: neither half holds 70% of no rain, and the
//!   winter rule would class a rainless place with MAT between −7 and 0 as
//!   without dry season instead of arid.
//! - Thot exactly 10 falls in no class of the paper; it is E here.
//! - Negative precipitation counts as 0. Inputs are expected finite; in
//!   release, a non-finite one gives EF.
//! - MAT is the plain mean of the twelve months.
//! - The thresholds are in mm per Earth year and per Earth month: a model's
//!   mean rates become totals through [`monthly_totals`].

/// Days in a twelfth of Earth's year, 365.2422 / 12: a monthly total (mm) is a
/// mean rate (mm/day) times this.
pub const EARTH_MONTH_DAYS: f64 = 365.2422 / 12.0;

/// Twelve monthly totals (mm) from twelve mean rates (mm/day), each month a
/// twelfth of Earth's year.
///
/// A model's months are twelfths of its own year, whatever its length, but
/// Köppen's thresholds are written in mm per Earth year and per Earth month.
/// Totals are therefore taken over Earth's month on any planet, so that a long
/// year does not read as wet (observation O-95).
pub fn monthly_totals(rate: &[f64; 12]) -> [f64; 12] {
    rate.map(|r| r * EARTH_MONTH_DAYS)
}

/// A main climate group, the first letter of a class.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Group {
    /// A.
    Tropical,
    /// B.
    Arid,
    /// C.
    Temperate,
    /// D.
    Cold,
    /// E.
    Polar,
}

impl Group {
    /// The five groups, A to E.
    pub const ALL: [Group; 5] = [
        Group::Tropical,
        Group::Arid,
        Group::Temperate,
        Group::Cold,
        Group::Polar,
    ];

    /// The letter, 'A' to 'E'.
    pub fn code(self) -> char {
        match self {
            Group::Tropical => 'A',
            Group::Arid => 'B',
            Group::Temperate => 'C',
            Group::Cold => 'D',
            Group::Polar => 'E',
        }
    }

    /// 0 to 4, A to E.
    pub fn index(self) -> u8 {
        self as u8
    }
}

/// The thirty Köppen–Geiger classes of Peel et al. (2007).
///
/// [`Koppen::index`] is 1 to 30 in declaration order; 0 is kept for "no
/// class", such as sea.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Koppen {
    /// Tropical rainforest.
    Af = 1,
    /// Tropical monsoon.
    Am,
    /// Tropical savannah.
    Aw,
    /// Arid desert hot.
    BWh,
    /// Arid desert cold.
    BWk,
    /// Arid steppe hot.
    BSh,
    /// Arid steppe cold.
    BSk,
    /// Temperate dry summer hot summer.
    Csa,
    /// Temperate dry summer warm summer.
    Csb,
    /// Temperate dry summer cold summer.
    Csc,
    /// Temperate dry winter hot summer.
    Cwa,
    /// Temperate dry winter warm summer.
    Cwb,
    /// Temperate dry winter cold summer.
    Cwc,
    /// Temperate without dry season hot summer.
    Cfa,
    /// Temperate without dry season warm summer.
    Cfb,
    /// Temperate without dry season cold summer.
    Cfc,
    /// Cold dry summer hot summer.
    Dsa,
    /// Cold dry summer warm summer.
    Dsb,
    /// Cold dry summer cold summer.
    Dsc,
    /// Cold dry summer very cold winter.
    Dsd,
    /// Cold dry winter hot summer.
    Dwa,
    /// Cold dry winter warm summer.
    Dwb,
    /// Cold dry winter cold summer.
    Dwc,
    /// Cold dry winter very cold winter.
    Dwd,
    /// Cold without dry season hot summer.
    Dfa,
    /// Cold without dry season warm summer.
    Dfb,
    /// Cold without dry season cold summer.
    Dfc,
    /// Cold without dry season very cold winter.
    Dfd,
    /// Polar tundra.
    ET,
    /// Polar frost.
    EF,
}

/// Code, name and display colour of each class, in index order.
const TABLE: [(Koppen, &str, &str, [u8; 3]); 30] = [
    (Koppen::Af, "Af", "Tropical rainforest", [0, 0, 255]),
    (Koppen::Am, "Am", "Tropical monsoon", [0, 120, 255]),
    (Koppen::Aw, "Aw", "Tropical savannah", [70, 170, 250]),
    (Koppen::BWh, "BWh", "Arid desert hot", [255, 0, 0]),
    (Koppen::BWk, "BWk", "Arid desert cold", [255, 150, 150]),
    (Koppen::BSh, "BSh", "Arid steppe hot", [245, 165, 0]),
    (Koppen::BSk, "BSk", "Arid steppe cold", [255, 220, 100]),
    (
        Koppen::Csa,
        "Csa",
        "Temperate dry summer hot summer",
        [255, 255, 0],
    ),
    (
        Koppen::Csb,
        "Csb",
        "Temperate dry summer warm summer",
        [200, 200, 0],
    ),
    (
        Koppen::Csc,
        "Csc",
        "Temperate dry summer cold summer",
        [150, 150, 0],
    ),
    (
        Koppen::Cwa,
        "Cwa",
        "Temperate dry winter hot summer",
        [150, 255, 150],
    ),
    (
        Koppen::Cwb,
        "Cwb",
        "Temperate dry winter warm summer",
        [100, 200, 100],
    ),
    (
        Koppen::Cwc,
        "Cwc",
        "Temperate dry winter cold summer",
        [50, 150, 50],
    ),
    (
        Koppen::Cfa,
        "Cfa",
        "Temperate without dry season hot summer",
        [200, 255, 80],
    ),
    (
        Koppen::Cfb,
        "Cfb",
        "Temperate without dry season warm summer",
        [100, 255, 80],
    ),
    (
        Koppen::Cfc,
        "Cfc",
        "Temperate without dry season cold summer",
        [50, 200, 0],
    ),
    (
        Koppen::Dsa,
        "Dsa",
        "Cold dry summer hot summer",
        [255, 0, 255],
    ),
    (
        Koppen::Dsb,
        "Dsb",
        "Cold dry summer warm summer",
        [200, 0, 200],
    ),
    (
        Koppen::Dsc,
        "Dsc",
        "Cold dry summer cold summer",
        [150, 50, 150],
    ),
    (
        Koppen::Dsd,
        "Dsd",
        "Cold dry summer very cold winter",
        [150, 100, 150],
    ),
    (
        Koppen::Dwa,
        "Dwa",
        "Cold dry winter hot summer",
        [170, 175, 255],
    ),
    (
        Koppen::Dwb,
        "Dwb",
        "Cold dry winter warm summer",
        [90, 120, 220],
    ),
    (
        Koppen::Dwc,
        "Dwc",
        "Cold dry winter cold summer",
        [75, 80, 180],
    ),
    (
        Koppen::Dwd,
        "Dwd",
        "Cold dry winter very cold winter",
        [50, 0, 135],
    ),
    (
        Koppen::Dfa,
        "Dfa",
        "Cold without dry season hot summer",
        [0, 255, 255],
    ),
    (
        Koppen::Dfb,
        "Dfb",
        "Cold without dry season warm summer",
        [55, 200, 255],
    ),
    (
        Koppen::Dfc,
        "Dfc",
        "Cold without dry season cold summer",
        [0, 125, 125],
    ),
    (
        Koppen::Dfd,
        "Dfd",
        "Cold without dry season very cold winter",
        [0, 70, 95],
    ),
    (Koppen::ET, "ET", "Polar tundra", [178, 178, 178]),
    (Koppen::EF, "EF", "Polar frost", [102, 102, 102]),
];

impl Koppen {
    /// The thirty classes in index order.
    pub const ALL: [Koppen; 30] = {
        let mut all = [Koppen::Af; 30];
        let mut i = 0;
        while i < 30 {
            all[i] = TABLE[i].0;
            i += 1;
        }
        all
    };

    /// 1 to 30, in the order of [`Koppen::ALL`]; 0 is never a class.
    pub fn index(self) -> u8 {
        self as u8
    }

    /// The class of an index, or `None` outside 1 to 30.
    pub fn from_index(index: u8) -> Option<Koppen> {
        match index {
            1..=30 => Some(TABLE[usize::from(index) - 1].0),
            _ => None,
        }
    }

    /// The code, such as "Af" or "BWh".
    pub fn code(self) -> &'static str {
        TABLE[self.slot()].1
    }

    /// The name, from the descriptions of Peel et al. (2007), Table 1.
    pub fn name(self) -> &'static str {
        TABLE[self.slot()].2
    }

    /// The main group, the code's first letter.
    pub fn group(self) -> Group {
        match self.index() {
            1..=3 => Group::Tropical,
            4..=7 => Group::Arid,
            8..=16 => Group::Temperate,
            17..=28 => Group::Cold,
            _ => Group::Polar,
        }
    }

    /// A display colour, RGB: those commonly used for Peel et al.'s map, not
    /// checked against the paper's figure value by value.
    pub fn color(self) -> [u8; 3] {
        TABLE[self.slot()].3
    }

    fn slot(self) -> usize {
        usize::from(self.index()) - 1
    }
}

/// The class of a year of twelve monthly normals.
///
/// `temperature`: 12 monthly means (°C). `precipitation`: 12 monthly totals
/// (mm), Earth months (see [`monthly_totals`]). One half of the year is months
/// `half_start .. half_start + 6`, cyclically (`half_start` is taken modulo
/// 12), the other the rest; summer is the warmer, a tie going to the half that
/// begins at `half_start`.
///
/// Inputs are expected finite (asserted in debug builds). In release, any
/// non-finite input gives [`Koppen::EF`].
pub fn classify(temperature: &[f64; 12], precipitation: &[f64; 12], half_start: usize) -> Koppen {
    debug_assert!(
        temperature
            .iter()
            .chain(precipitation)
            .all(|v| v.is_finite()),
        "Köppen classification of non-finite input"
    );
    classify_any(temperature, precipitation, half_start)
}

/// [`classify`] without the debug assertion: non-finite input gives EF.
fn classify_any(temperature: &[f64; 12], precipitation: &[f64; 12], half_start: usize) -> Koppen {
    if !temperature
        .iter()
        .chain(precipitation)
        .all(|v| v.is_finite())
    {
        return Koppen::EF;
    }
    Stats::new(temperature, precipitation, half_start).class()
}

/// The variables of Table 1.
#[derive(Debug)]
struct Stats {
    map: f64,
    mat: f64,
    thot: f64,
    tcold: f64,
    tmon10: u32,
    pdry: f64,
    psdry: f64,
    pswet: f64,
    pwdry: f64,
    pwwet: f64,
    p_summer: f64,
    p_winter: f64,
}

/// Second letter of C and D.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DrySeason {
    Summer,
    Winter,
    Neither,
}

impl Stats {
    fn new(temperature: &[f64; 12], precipitation: &[f64; 12], half_start: usize) -> Stats {
        let start = half_start % 12;
        let first: [usize; 6] = std::array::from_fn(|i| (start + i) % 12);
        let second: [usize; 6] = std::array::from_fn(|i| (start + 6 + i) % 12);
        let p = precipitation.map(|v| v.max(0.0));
        // Each half is summed from its own first month, so that the sums do
        // not depend on where the caller's months start.
        let t_first: f64 = first.iter().map(|&m| temperature[m]).sum();
        let t_second: f64 = second.iter().map(|&m| temperature[m]).sum();
        let (summer, winter) = if t_first >= t_second {
            (first, second)
        } else {
            (second, first)
        };
        let p_summer: f64 = summer.iter().map(|&m| p[m]).sum();
        let p_winter: f64 = winter.iter().map(|&m| p[m]).sum();
        let min = |half: &[usize; 6]| half.iter().map(|&m| p[m]).fold(f64::INFINITY, f64::min);
        let max = |half: &[usize; 6]| half.iter().map(|&m| p[m]).fold(0.0, f64::max);
        Stats {
            map: p_summer + p_winter,
            mat: (t_first + t_second) / 12.0,
            thot: temperature
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max),
            tcold: temperature.iter().copied().fold(f64::INFINITY, f64::min),
            tmon10: temperature.iter().filter(|&&t| t > 10.0).count() as u32,
            pdry: p.iter().copied().fold(f64::INFINITY, f64::min),
            psdry: min(&summer),
            pswet: max(&summer),
            pwdry: min(&winter),
            pwwet: max(&winter),
            p_summer,
            p_winter,
        }
    }

    /// Pthreshold (mm): "70%" is at least 70%; no precipitation, the last rule.
    fn threshold(&self) -> f64 {
        // With no precipitation, neither half holds 70% of it.
        let rainy = self.map > 0.0;
        if rainy && 10.0 * self.p_winter >= 7.0 * self.map {
            2.0 * self.mat
        } else if rainy && 10.0 * self.p_summer >= 7.0 * self.map {
            2.0 * self.mat + 28.0
        } else {
            2.0 * self.mat + 14.0
        }
    }

    fn is_arid(&self) -> bool {
        self.map < 10.0 * self.threshold()
    }

    fn dry_summer(&self) -> bool {
        self.psdry < 40.0 && self.psdry < self.pwwet / 3.0
    }

    fn dry_winter(&self) -> bool {
        self.pwdry < self.pswet / 10.0
    }

    fn dry_season(&self) -> DrySeason {
        match (self.dry_summer(), self.dry_winter()) {
            (true, true) if self.p_summer > self.p_winter => DrySeason::Winter,
            (true, _) => DrySeason::Summer,
            (false, true) => DrySeason::Winter,
            (false, false) => DrySeason::Neither,
        }
    }

    fn class(&self) -> Koppen {
        use Koppen::*;
        if self.is_arid() {
            let desert = self.map < 5.0 * self.threshold();
            let hot = self.mat >= 18.0;
            return match (desert, hot) {
                (true, true) => BWh,
                (true, false) => BWk,
                (false, true) => BSh,
                (false, false) => BSk,
            };
        }
        if self.tcold >= 18.0 {
            return if self.pdry >= 60.0 {
                Af
            } else if self.pdry >= 100.0 - self.map / 25.0 {
                Am
            } else {
                Aw
            };
        }
        if self.thot <= 10.0 {
            return if self.thot > 0.0 { ET } else { EF };
        }
        // Thot > 10, so Tmon10 ≥ 1: "c" needs no lower bound.
        let summer = if self.thot >= 22.0 {
            0
        } else if self.tmon10 >= 4 {
            1
        } else if self.tcold < -38.0 {
            3
        } else {
            2
        };
        // C's Tcold is above 0, never below −38: its last column is unused.
        let rows = if self.tcold > 0.0 {
            [
                [Csa, Csb, Csc, Csc],
                [Cwa, Cwb, Cwc, Cwc],
                [Cfa, Cfb, Cfc, Cfc],
            ]
        } else {
            [
                [Dsa, Dsb, Dsc, Dsd],
                [Dwa, Dwb, Dwc, Dwd],
                [Dfa, Dfb, Dfc, Dfd],
            ]
        };
        let row = match self.dry_season() {
            DrySeason::Summer => 0,
            DrySeason::Winter => 1,
            DrySeason::Neither => 2,
        };
        rows[row][summer]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// Six months of one value, then six of another.
    fn halves(first: f64, second: f64) -> [f64; 12] {
        std::array::from_fn(|m| if m < 6 { first } else { second })
    }

    fn class(t: [f64; 12], p: [f64; 12]) -> Koppen {
        classify(&t, &p, 0)
    }

    // Precipitation patterns for C and D (months 0..6 are summer).
    const WET: [f64; 12] = [100.0; 12];

    fn dry_summer() -> [f64; 12] {
        halves(10.0, 150.0)
    }

    fn dry_winter() -> [f64; 12] {
        halves(150.0, 5.0)
    }

    // Temperatures for the third letter of C and D.
    fn t_a(winter: f64) -> [f64; 12] {
        halves(24.0, winter)
    }

    fn t_b(winter: f64) -> [f64; 12] {
        halves(18.0, winter)
    }

    fn t_c(winter: f64) -> [f64; 12] {
        let mut t = halves(5.0, winter);
        t[0] = 12.0;
        t[1] = 12.0;
        t[2] = 12.0;
        t
    }

    // Herberton Post Office, Peel et al. (2007), Table 2, January first.
    const HERBERTON_P: [f64; 12] = [
        238.4, 229.7, 214.4, 86.0, 46.9, 33.3, 22.0, 18.2, 16.5, 25.3, 77.3, 137.9,
    ];
    const HERBERTON_T: [f64; 12] = [
        23.2, 22.8, 21.9, 20.0, 17.9, 16.0, 15.5, 16.5, 18.6, 21.0, 22.4, 23.3,
    ];

    #[test]
    fn herberton_is_cwa() {
        let s = Stats::new(&HERBERTON_T, &HERBERTON_P, 3);
        // MAP 1146 mm and MAT 19.9 °C to the table's rounding.
        assert_eq!(s.map.round(), 1146.0);
        assert!((s.map - 1145.9).abs() < 1e-9);
        assert_eq!((s.mat * 10.0).round() / 10.0, 19.9);
        // Summer is ONDJFM and over 70% of MAP falls in it.
        assert!(s.p_summer > 0.7 * s.map);
        assert!((s.p_summer - 923.0).abs() < 1e-9);
        // B threshold: 10·(2·19.9 + 28) = 678 with the table's MAT; 678.5
        // with the unrounded MAT of 19.925.
        assert!((10.0 * (2.0 * 19.9_f64 + 28.0) - 678.0).abs() < 1e-9);
        assert!((10.0 * s.threshold() - 678.5).abs() < 1e-9);
        assert!(!s.is_arid());
        // Not A (Tcold 15.5), C.
        assert_eq!(s.tcold, 15.5);
        assert!(s.thot > 10.0 && s.tcold > 0.0 && s.tcold < 18.0);
        // Both Cs and Cw, with the paper's months.
        assert_eq!(
            (s.psdry, s.pwwet, s.pwdry, s.pswet),
            (25.3, 86.0, 16.5, 238.4)
        );
        assert!(s.dry_summer());
        assert!(s.dry_winter());
        assert_eq!(s.dry_season(), DrySeason::Winter);
        // Thot 23.3 ≥ 22: a.
        assert_eq!(s.thot, 23.3);
        assert_eq!(classify(&HERBERTON_T, &HERBERTON_P, 3), Koppen::Cwa);
        // The other half_start of the same pair of halves, and the model's
        // months (from the March equinox, i.e. from April here, rotated).
        assert_eq!(classify(&HERBERTON_T, &HERBERTON_P, 9), Koppen::Cwa);
        let t: [f64; 12] = std::array::from_fn(|m| HERBERTON_T[(m + 3) % 12]);
        let p: [f64; 12] = std::array::from_fn(|m| HERBERTON_P[(m + 3) % 12]);
        assert_eq!(classify(&t, &p, 0), Koppen::Cwa);
    }

    /// One hand-built climate per class.
    fn examples() -> Vec<(Koppen, [f64; 12], [f64; 12])> {
        use Koppen::*;
        let hot = halves(27.0, 25.0);
        let mut am = halves(300.0, 100.0);
        am[11] = 30.0;
        vec![
            (Af, hot, WET),
            (Am, hot, am),
            (Aw, hot, halves(200.0, 5.0)),
            (BWh, halves(30.0, 25.0), [5.0; 12]),
            (BWk, halves(15.0, 0.0), [5.0; 12]),
            (BSh, halves(30.0, 25.0), [40.0; 12]),
            (BSk, halves(15.0, 0.0), [20.0; 12]),
            (Csa, t_a(8.0), dry_summer()),
            (Csb, t_b(8.0), dry_summer()),
            (Csc, t_c(3.0), dry_summer()),
            (Cwa, t_a(8.0), dry_winter()),
            (Cwb, t_b(8.0), dry_winter()),
            (Cwc, t_c(3.0), dry_winter()),
            (Cfa, t_a(8.0), WET),
            (Cfb, t_b(8.0), WET),
            (Cfc, t_c(3.0), WET),
            (Dsa, t_a(-10.0), dry_summer()),
            (Dsb, t_b(-10.0), dry_summer()),
            (Dsc, t_c(-10.0), dry_summer()),
            (Dsd, t_c(-40.0), dry_summer()),
            (Dwa, t_a(-10.0), dry_winter()),
            (Dwb, t_b(-10.0), dry_winter()),
            (Dwc, t_c(-10.0), dry_winter()),
            (Dwd, t_c(-40.0), dry_winter()),
            (Dfa, t_a(-10.0), WET),
            (Dfb, t_b(-10.0), WET),
            (Dfc, t_c(-10.0), WET),
            (Dfd, t_c(-40.0), WET),
            (ET, halves(5.0, -20.0), WET),
            (EF, halves(-5.0, -30.0), WET),
        ]
    }

    #[test]
    fn every_class_has_a_climate() {
        let examples = examples();
        assert_eq!(examples.len(), 30);
        for (i, (expected, t, p)) in examples.iter().enumerate() {
            assert_eq!(*expected, Koppen::ALL[i]);
            assert_eq!(class(*t, *p), *expected, "{}", expected.code());
        }
    }

    #[test]
    fn tcold_18_is_tropical() {
        assert_eq!(class(halves(25.0, 18.0), WET), Koppen::Af);
        assert_eq!(class(halves(25.0, 17.99), WET), Koppen::Cfa);
    }

    #[test]
    fn tcold_0_is_cold() {
        assert_eq!(class(t_a(0.0), WET), Koppen::Dfa);
        assert_eq!(class(t_a(0.01), WET), Koppen::Cfa);
    }

    #[test]
    fn thot_10_is_polar() {
        assert_eq!(class(halves(10.0, 5.0), WET), Koppen::ET);
        assert_eq!(class(halves(10.0, -5.0), WET), Koppen::ET);
        // Just above 10: six months above 10, so b.
        assert_eq!(class(halves(10.01, 5.0), WET), Koppen::Cfb);
        assert_eq!(class(halves(10.01, -5.0), WET), Koppen::Dfb);
    }

    #[test]
    fn thot_22_is_hot_summer() {
        assert_eq!(class(halves(22.0, 8.0), WET), Koppen::Cfa);
        assert_eq!(class(halves(21.99, 8.0), WET), Koppen::Cfb);
        assert_eq!(class(halves(22.0, -10.0), WET), Koppen::Dfa);
        assert_eq!(class(halves(21.99, -10.0), WET), Koppen::Dfb);
    }

    #[test]
    fn tmon10_4_is_warm_summer() {
        // Four months above 10, one exactly 10 (not above).
        let mut t = halves(5.0, 3.0);
        t[..4].copy_from_slice(&[15.0, 15.0, 15.0, 15.0]);
        t[4] = 10.0;
        assert_eq!(class(t, WET), Koppen::Cfb);
        t[3] = 10.0;
        assert_eq!(class(t, WET), Koppen::Cfc);
    }

    #[test]
    fn tcold_minus_38_is_not_very_cold() {
        assert_eq!(class(t_c(-38.0), WET), Koppen::Dfc);
        assert_eq!(class(t_c(-38.01), WET), Koppen::Dfd);
        // a and b come before d.
        assert_eq!(class(t_a(-40.0), WET), Koppen::Dfa);
        assert_eq!(class(t_b(-40.0), WET), Koppen::Dfb);
    }

    #[test]
    fn map_at_ten_thresholds_is_not_arid() {
        // MAT 20, no half with 70%: Pthreshold 54, 10· = 540, 5· = 270.
        let t = halves(21.0, 19.0);
        assert_eq!(Stats::new(&t, &[45.0; 12], 0).threshold(), 54.0);
        assert_eq!(class(t, [45.0; 12]), Koppen::Aw);
        assert_eq!(class(t, [539.0 / 12.0; 12]), Koppen::BSh);
        assert_eq!(class(t, [22.5; 12]), Koppen::BSh);
        assert_eq!(class(t, [269.0 / 12.0; 12]), Koppen::BWh);
    }

    #[test]
    fn pdry_60_is_rainforest() {
        let t = halves(27.0, 25.0);
        let mut p = [200.0; 12];
        p[3] = 60.0;
        assert_eq!(class(t, p), Koppen::Af);
        p[3] = 59.99;
        assert_eq!(class(t, p), Koppen::Am);
    }

    #[test]
    fn pdry_at_monsoon_line_is_monsoon() {
        // MAP 1500: the line is 100 − 60 = 40.
        let t = halves(27.0, 25.0);
        let mut p = halves(130.0, 120.0);
        p[6] = 40.0;
        p[7] = 200.0;
        let s = Stats::new(&t, &p, 0);
        assert_eq!(s.map, 1500.0);
        assert_eq!(s.pdry, 100.0 - s.map / 25.0);
        assert_eq!(class(t, p), Koppen::Am);
        p[6] = 39.99;
        p[7] = 200.01;
        assert_eq!(class(t, p), Koppen::Aw);
    }

    #[test]
    fn mat_18_is_hot_arid() {
        assert_eq!(class(halves(20.0, 16.0), [5.0; 12]), Koppen::BWh);
        assert_eq!(class(halves(20.0, 15.98), [5.0; 12]), Koppen::BWk);
    }

    #[test]
    fn seventy_percent_is_at_least() {
        // MAT 10; precipitation 70 of 100 in one half.
        let t = halves(15.0, 5.0);
        let seventy = [20.0, 10.0, 10.0, 10.0, 10.0, 10.0];
        let thirty = [5.0; 6];
        let join = |a: [f64; 6], b: [f64; 6]| -> [f64; 12] {
            std::array::from_fn(|m| if m < 6 { a[m] } else { b[m - 6] })
        };
        let s = Stats::new(&t, &join(seventy, thirty), 0);
        assert_eq!((s.p_summer, s.map), (70.0, 100.0));
        assert_eq!(s.threshold(), 2.0 * 10.0 + 28.0);
        let s = Stats::new(&t, &join(thirty, seventy), 0);
        assert_eq!((s.p_winter, s.map), (70.0, 100.0));
        assert_eq!(s.threshold(), 2.0 * 10.0);
        let sixty_nine = [19.0, 10.0, 10.0, 10.0, 10.0, 10.0];
        let thirty_one = [6.0, 5.0, 5.0, 5.0, 5.0, 5.0];
        let s = Stats::new(&t, &join(sixty_nine, thirty_one), 0);
        assert_eq!(s.threshold(), 2.0 * 10.0 + 14.0);
        let s = Stats::new(&t, &join(thirty_one, sixty_nine), 0);
        assert_eq!(s.threshold(), 2.0 * 10.0 + 14.0);
        // The rule reaches the class. MAT 10.25, MAP 300: winter 70% gives
        // 10·Pthreshold 205, not B; winter 69% gives 345, B.
        let t = halves(20.0, 0.5);
        assert_eq!(class(t, halves(15.0, 35.0)), Koppen::Cfb);
        let p = [
            18.0, 15.0, 15.0, 15.0, 15.0, 15.0, 32.0, 35.0, 35.0, 35.0, 35.0, 35.0,
        ];
        assert_eq!(class(t, p), Koppen::BSk);
    }

    #[test]
    fn zero_precipitation_takes_the_otherwise_rule() {
        // MAT −3, warm summer: Pthreshold 8, so B, and W.
        let t = halves(12.0, -18.0);
        let s = Stats::new(&t, &[0.0; 12], 0);
        assert_eq!(s.threshold(), 2.0 * -3.0 + 14.0);
        assert_eq!(class(t, [0.0; 12]), Koppen::BWk);
        // MAT −10: Pthreshold −6, so not B.
        let t = halves(15.0, -35.0);
        assert_eq!(Stats::new(&t, &[0.0; 12], 0).threshold(), -6.0);
        assert_eq!(class(t, [0.0; 12]), Koppen::Dfb);
    }

    #[test]
    fn psdry_40_is_not_dry_summer() {
        let mut p = halves(40.0, 200.0);
        assert_eq!(class(t_b(8.0), p), Koppen::Cfb);
        p[0] = 39.99;
        assert_eq!(class(t_b(8.0), p), Koppen::Csb);
        // Psdry = Pwwet/3 exactly: not s.
        let mut p = halves(60.0, 30.0);
        p[3] = 30.0;
        p[8] = 90.0;
        assert_eq!(class(t_b(8.0), p), Koppen::Cfb);
        p[3] = 29.99;
        assert_eq!(class(t_b(8.0), p), Koppen::Csb);
    }

    #[test]
    fn pwdry_at_a_tenth_is_not_dry_winter() {
        let mut p = halves(150.0, 15.0);
        assert_eq!(class(t_b(8.0), p), Koppen::Cfb);
        p[6] = 14.99;
        assert_eq!(class(t_b(8.0), p), Koppen::Cwb);
    }

    #[test]
    fn thot_0_is_frost() {
        assert_eq!(class(halves(0.0, -20.0), WET), Koppen::EF);
        assert_eq!(class(halves(0.01, -20.0), WET), Koppen::ET);
    }

    #[test]
    fn arid_comes_before_tropical() {
        let t = halves(30.0, 25.0);
        assert!(Stats::new(&t, &[5.0; 12], 0).tcold >= 18.0);
        assert_eq!(class(t, [5.0; 12]), Koppen::BWh);
    }

    #[test]
    fn both_dry_seasons_go_by_the_wetter_half() {
        let p = [
            5.0, 300.0, 5.0, 5.0, 5.0, 5.0, 10.0, 400.0, 400.0, 10.0, 10.0, 10.0,
        ];
        let s = Stats::new(&t_b(8.0), &p, 0);
        assert!(s.dry_summer() && s.dry_winter());
        assert!(s.p_winter > s.p_summer);
        assert_eq!(class(t_b(8.0), p), Koppen::Csb);
        // The same months with the halves' seasons swapped: summer wetter.
        assert_eq!(class(halves(8.0, 18.0), p), Koppen::Cwb);
        // Equal halves: s.
        let p = [
            5.0, 300.0, 5.0, 5.0, 5.0, 5.0, 10.0, 280.0, 10.0, 5.0, 10.0, 10.0,
        ];
        let s = Stats::new(&t_b(8.0), &p, 0);
        assert!(s.dry_summer() && s.dry_winter());
        assert_eq!(s.p_summer, s.p_winter);
        assert_eq!(class(t_b(8.0), p), Koppen::Csb);
    }

    #[test]
    fn tie_takes_the_half_at_half_start() {
        // Flat temperature; precipitation dry in months 0..6.
        let t = [15.0; 12];
        let p = halves(10.0, 150.0);
        assert_eq!(classify(&t, &p, 0), Koppen::Csb);
        assert_eq!(classify(&t, &p, 6), Koppen::Cwb);
        assert_eq!(classify(&t, &p, 12), Koppen::Csb);
    }

    #[test]
    fn negative_precipitation_is_zero() {
        let t = halves(30.0, 25.0);
        assert_eq!(classify(&t, &[-5.0; 12], 0), classify(&t, &[0.0; 12], 0));
        let mut p = [100.0; 12];
        p[4] = -3.0;
        let s = Stats::new(&t, &p, 0);
        assert_eq!((s.pdry, s.map), (0.0, 1100.0));
    }

    #[test]
    fn non_finite_input_is_polar_frost_in_release() {
        let t = halves(30.0, 25.0);
        let mut bad_t = t;
        bad_t[2] = f64::NAN;
        assert_eq!(classify_any(&bad_t, &WET, 0), Koppen::EF);
        bad_t[2] = f64::INFINITY;
        assert_eq!(classify_any(&bad_t, &WET, 0), Koppen::EF);
        let mut bad_p = WET;
        bad_p[7] = f64::NEG_INFINITY;
        assert_eq!(classify_any(&t, &bad_p, 0), Koppen::EF);
        bad_p[7] = f64::NAN;
        assert_eq!(classify_any(&t, &bad_p, 0), Koppen::EF);
    }

    /// A small deterministic generator (Knuth's MMIX LCG).
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            self.0 >> 11
        }

        /// Uniform in [0, 1).
        fn unit(&mut self) -> f64 {
            self.next() as f64 / (1u64 << 53) as f64
        }

        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.unit()
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    /// One climate of the sweep, with its `half_start`.
    fn random_climate(rng: &mut Lcg) -> ([f64; 12], [f64; 12], usize) {
        let mut t = [0.0; 12];
        match rng.below(20) {
            // Flat years.
            0 => t = [rng.range(-90.0, 60.0).round(); 12],
            // Months independent over the whole range.
            1 => t = std::array::from_fn(|_| rng.range(-90.0, 60.0)),
            // A seasonal cycle with noise.
            _ => {
                let mean = rng.range(-60.0, 40.0);
                let amplitude = rng.range(0.0, 35.0);
                let phase = rng.range(0.0, 12.0);
                for (m, v) in t.iter_mut().enumerate() {
                    // A triangle wave, 1 at `phase` and −1 six months on.
                    let x = ((m as f64 - phase) / 12.0).rem_euclid(1.0);
                    let wave = 4.0 * (x - 0.5).abs() - 1.0;
                    let noise = rng.range(-1.5, 1.5);
                    *v = (mean + amplitude * wave + noise).clamp(-90.0, 60.0);
                }
            }
        }
        let level = 3000.0 * rng.unit().powi(3);
        let wet_start = rng.below(12) as usize;
        let dry = match rng.below(4) {
            0 => 0.0,
            1 => rng.range(0.0, 0.1),
            _ => rng.range(0.0, 1.0),
        };
        let mut p = [0.0; 12];
        match rng.below(10) {
            // Dry years.
            0 => {}
            // Flat years.
            1 => p = [level.round(); 12],
            // Months independent over the whole range, with zeros.
            2 => {
                for v in p.iter_mut() {
                    if rng.below(3) > 0 {
                        *v = rng.range(0.0, 3000.0);
                    }
                }
            }
            // A wet half and a drier half.
            _ => {
                for (m, v) in p.iter_mut().enumerate() {
                    let wet = (m + 12 - wet_start) % 12 < 6;
                    let scale = if wet { 1.0 } else { dry };
                    *v = (level * scale * rng.range(0.3, 1.0)).min(3000.0);
                    if rng.below(12) == 0 {
                        *v = 0.0;
                    }
                }
            }
        }
        (t, p, rng.below(12) as usize)
    }

    const SWEEP: usize = 200_000;

    fn halves_tie(t: &[f64; 12], half_start: usize) -> bool {
        let sum = |k: usize| (0..6).map(|i| t[(half_start + k + i) % 12]).sum::<f64>();
        sum(0) == sum(6)
    }

    fn rotate(v: &[f64; 12], k: usize) -> [f64; 12] {
        std::array::from_fn(|m| v[(m + k) % 12])
    }

    #[test]
    fn sweep_gives_every_class() {
        let mut rng = Lcg(0x6b6f_7070_656e);
        let mut counts: HashMap<Koppen, usize> = HashMap::new();
        for _ in 0..SWEEP {
            let (t, p, h) = random_climate(&mut rng);
            *counts.entry(classify(&t, &p, h)).or_default() += 1;
        }
        for k in Koppen::ALL {
            println!(
                "{:>4} {:>7}",
                k.code(),
                counts.get(&k).copied().unwrap_or(0)
            );
        }
        let missing: Vec<_> = Koppen::ALL
            .iter()
            .filter(|k| !counts.contains_key(k))
            .map(|k| k.code())
            .collect();
        assert!(missing.is_empty(), "classes never reached: {missing:?}");
        assert_eq!(counts.values().sum::<usize>(), SWEEP);
    }

    #[test]
    fn other_hemisphere_gives_the_same_class() {
        let mut rng = Lcg(0x6865_6d69);
        let mut checked = 0;
        for _ in 0..SWEEP {
            let (t, p, h) = random_climate(&mut rng);
            if halves_tie(&t, h) {
                continue;
            }
            checked += 1;
            let (t6, p6) = (rotate(&t, 6), rotate(&p, 6));
            assert_eq!(
                classify(&t, &p, h),
                classify(&t6, &p6, h),
                "{t:?} {p:?} {h}"
            );
        }
        assert!(checked > SWEEP / 2);
    }

    #[test]
    fn half_start_and_rotation_give_the_same_class() {
        let mut rng = Lcg(0x726f_7461);
        for _ in 0..SWEEP {
            let (t, p, h) = random_climate(&mut rng);
            let class = classify(&t, &p, h);
            let k = rng.below(12) as usize;
            // Months rotated with half_start: the same halves.
            let (tk, pk) = (rotate(&t, k), rotate(&p, k));
            assert_eq!(classify(&tk, &pk, (h + 12 - k) % 12), class);
            if !halves_tie(&t, h) {
                assert_eq!(classify(&t, &p, h + 6), class, "{t:?} {p:?} {h}");
            }
        }
    }

    #[test]
    fn index_round_trips() {
        for (i, k) in Koppen::ALL.iter().enumerate() {
            assert_eq!(usize::from(k.index()), i + 1);
            assert_eq!(Koppen::from_index(k.index()), Some(*k));
        }
        assert_eq!(Koppen::from_index(0), None);
        assert_eq!(Koppen::from_index(31), None);
        assert_eq!(Koppen::from_index(255), None);
    }

    #[test]
    fn codes_names_and_colours_are_unique() {
        let codes: std::collections::HashSet<_> = Koppen::ALL.iter().map(|k| k.code()).collect();
        let names: std::collections::HashSet<_> = Koppen::ALL.iter().map(|k| k.name()).collect();
        let colours: std::collections::HashSet<_> = Koppen::ALL.iter().map(|k| k.color()).collect();
        assert_eq!((codes.len(), names.len(), colours.len()), (30, 30, 30));
        for k in Koppen::ALL {
            assert_eq!(format!("{k:?}"), k.code());
        }
    }

    #[test]
    fn group_is_the_first_letter() {
        for k in Koppen::ALL {
            assert_eq!(k.code().chars().next(), Some(k.group().code()));
        }
        for (i, g) in Group::ALL.iter().enumerate() {
            assert_eq!(usize::from(g.index()), i);
            assert_eq!(g.code(), (b'A' + i as u8) as char);
        }
    }

    #[test]
    fn monthly_totals_use_earth_months() {
        let totals = monthly_totals(&[1.0; 12]);
        assert!(totals.iter().all(|&v| v == EARTH_MONTH_DAYS));
        assert!((totals.iter().sum::<f64>() - 365.2422).abs() < 1e-9);
        assert_eq!(monthly_totals(&[2.0; 12])[5], 2.0 * EARTH_MONTH_DAYS);
    }
}
