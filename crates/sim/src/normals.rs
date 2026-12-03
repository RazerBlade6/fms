//! A run's monthly normals: the physics' fields sampled in the run's loop
//! into rolling monthly normals ([`fms_climatology::monthly::MonthlyNormals`]),
//! on the run's month clock, and carried in restart files.
//!
//! The year is 12 equal months by steps, counted from the run's very first
//! step (the March equinox): month `m` (from 1) ends at
//! [`month_end_step`]`(m, steps_per_year)`. A sample is added to the month
//! open, then the month closes if the sample's step has reached its end: the
//! month a sample falls in and the moment a month closes are the run's
//! (`fms-climate run`'s `monthly_zonal.csv`).
//!
//! The clock stands at the step of the last sample taken, or at the start step
//! before the first; the months closed are those that end at or before it.
//! [`RunNormals::save`] writes the clock beside the normals' arrays as
//! `climatology.run_clock` (`steps_per_year`, the clock's step, the months
//! closed, and 1 if the month in progress is to be left out, else 0), so a run
//! continued from the file goes on with the very month it had open. A clock of
//! three values (written before the fourth existed) leaves nothing out.
//!
//! A partial month is not a year: when the window starts empty in the middle of
//! a month, the samples up to that month's end are left out, and the month's
//! close records nothing. A start on a month's end (step 0 included) records
//! its first month. Normals only read the fields; they never change a run.
//!
//! The runoff's normal ([`RUNOFF`]) is not sampled from a field of its own:
//! the bucket overflows in bursts, which a few samples a day would catch
//! only by chance. Each sample is handed the physics' runoff since the run's
//! start ([`RUNOFF_TOTAL`]), summed over every step, and the sample's value
//! is the mean rate since the sample before (or the start):
//! `(total − total before) / ((step − clock's step) × step length)`, in mm
//! a day. The total at the clock's step is kept: [`RunNormals::resolve`]
//! takes it from the fields at the run's start, or [`RunNormals::load`] from
//! a restart file (`climatology.runoff_before`) with the clock.

use fms_atmos::CellField;
use fms_climatology::monthly::{MonthlyNormals, Restored};

use crate::terrain_climate;

/// The monthly normals a run keeps, in order: of the physics' cell fields of
/// these names, the four the terrain-grid climate reads
/// ([`crate::terrain_climate`]'s names) and snowfall and evaporation; and
/// the land's runoff ([`RUNOFF`]), made from [`RUNOFF_TOTAL`].
pub const NORMAL_FIELDS: [&str; 7] = [
    terrain_climate::TEMPERATURE,
    terrain_climate::PRECIPITATION,
    "atm.snowfall",
    "atm.evaporation",
    terrain_climate::SOIL_WATER,
    terrain_climate::SNOW,
    RUNOFF,
];

/// The runoff's normal: the land's runoff per unit area of the whole climate
/// cell (mm day⁻¹), each sample the mean rate since the sample before.
pub const RUNOFF: &str = "land.runoff";

/// The physics' cell field the runoff's samples are made from: the runoff
/// since the run's start, per unit area of the whole cell (kg m⁻²).
pub const RUNOFF_TOTAL: &str = "land.runoff_total";

/// The cell fields a sample reads, in order: those of the first six of
/// [`NORMAL_FIELDS`], and [`RUNOFF_TOTAL`] for the seventh.
const SOURCES: [&str; 7] = [
    terrain_climate::TEMPERATURE,
    terrain_climate::PRECIPITATION,
    "atm.snowfall",
    "atm.evaporation",
    terrain_climate::SOIL_WATER,
    terrain_climate::SNOW,
    RUNOFF_TOTAL,
];
/// Where [`RUNOFF_TOTAL`] sits in [`SOURCES`].
const TOTAL: usize = 6;

/// Name of the clock's array in a restart file.
const CLOCK: &str = "climatology.run_clock";
/// Name of the normals' meta array ([`MonthlyNormals::save`]).
const META: &str = "climatology.meta";
/// Name of the array of the runoff since the start at the clock's step.
const RUNOFF_BEFORE: &str = "climatology.runoff_before";
/// Seconds in a day.
const DAY: f64 = 86_400.0;
/// Months in a year.
const MONTHS: u64 = 12;
/// Largest integer an `f64` holds exactly.
const MAX_EXACT: f64 = 9_007_199_254_740_992.0;

/// The step at which month `month` ends, months counted from 1 at the run's
/// very first step: `round(month × steps_per_year / 12)`. Month 0 "ends" at
/// step 0.
pub fn month_end_step(month: u64, steps_per_year: u64) -> u64 {
    (month as f64 * steps_per_year as f64 / MONTHS as f64).round() as u64
}

/// Months that end at or before `step`.
pub fn months_ended(step: u64, steps_per_year: u64) -> u64 {
    assert!(steps_per_year > 0, "a year has at least one step");
    let mut done = 0;
    while month_end_step(done + 1, steps_per_year) <= step {
        done += 1;
    }
    done
}

/// A count stored as an `f64`, if it is a non-negative integer held exactly.
fn as_count(x: f64) -> Option<u64> {
    (x.is_finite() && x >= 0.0 && x.fract() == 0.0 && x <= MAX_EXACT).then_some(x as u64)
}

/// The monthly normals of [`NORMAL_FIELDS`] over a run, with the run's month
/// clock.
#[derive(Debug, Clone)]
pub struct RunNormals {
    normals: MonthlyNormals,
    steps_per_year: u64,
    /// The length of the run's step (s).
    step_seconds: f64,
    /// The step the run starts at.
    start_step: u64,
    /// The step of the last sample taken, or the start step before the first.
    clock: u64,
    /// Months closed: those that end at or before `clock`.
    months_done: u64,
    /// Where each of [`SOURCES`] sits in the fields given to
    /// [`RunNormals::sample`], once found.
    positions: Option<[usize; 7]>,
    /// Each cell's [`RUNOFF_TOTAL`] at the clock's step, once known.
    runoff_before: Option<Vec<f64>>,
    /// Samples taken by this run.
    taken: u64,
    /// The month in progress is left out: the window started empty in its
    /// middle, and its close records nothing.
    leave_out: bool,
}

impl RunNormals {
    /// Normals over `cells` cells and a window of `window_years` (≥ 1) years
    /// per month, for a run whose year is `steps_per_year` (> 0) steps of
    /// `step_seconds` (> 0) seconds and which starts at `start_step`: months
    /// ending at or before it count as complete. The window starts empty; if
    /// `start_step` is not a month's end, the month in progress is left out.
    ///
    /// # Panics
    /// If `step_seconds` is not a positive finite number.
    pub fn new(
        cells: usize,
        window_years: usize,
        steps_per_year: u64,
        start_step: u64,
        step_seconds: f64,
    ) -> Self {
        assert!(
            step_seconds.is_finite() && step_seconds > 0.0,
            "a step of {step_seconds} s"
        );
        let months_done = months_ended(start_step, steps_per_year);
        Self {
            normals: MonthlyNormals::new(&NORMAL_FIELDS, cells, window_years),
            steps_per_year,
            step_seconds,
            start_step,
            clock: start_step,
            months_done,
            positions: None,
            runoff_before: None,
            taken: 0,
            leave_out: month_end_step(months_done, steps_per_year) != start_step,
        }
    }

    /// Whether the month in progress will be left out (the window started
    /// empty in its middle).
    pub fn leaves_out_month(&self) -> bool {
        self.leave_out
    }

    /// The normals.
    pub fn normals(&self) -> &MonthlyNormals {
        &self.normals
    }

    /// Months closed so far, counted from the run's very first step; the
    /// month open is the next.
    pub fn months_done(&self) -> u64 {
        self.months_done
    }

    /// The step of the last sample taken, or the start step before the first
    /// (and, after [`RunNormals::load`], the file's).
    pub fn clock_step(&self) -> u64 {
        self.clock
    }

    /// The runoff since the start at the clock's step, per cell (kg m⁻²), once
    /// known: from [`RunNormals::resolve`], or a file's with its clock.
    pub fn runoff_before(&self) -> Option<&[f64]> {
        self.runoff_before.as_deref()
    }

    /// Find the fields the samples read in `fields`, by name, and keep their
    /// positions for the samples to come; and, unless a file's was loaded,
    /// take the runoff since the start at the clock's step from their
    /// [`RUNOFF_TOTAL`]. `fields` are the physics' fields at the run's start
    /// step, after any [`RunNormals::load`] and before the first sample. An
    /// error naming the first field missing, or one with the wrong number of
    /// values; nothing is changed then.
    pub fn resolve(&mut self, fields: &[CellField]) -> Result<(), String> {
        let positions = find(fields)?;
        if self.runoff_before.is_none() {
            let total = &fields[positions[TOTAL]].values;
            let cells = self.normals.cells();
            if total.len() != cells {
                return Err(format!(
                    "the field {RUNOFF_TOTAL} has {} values, the monthly normals {cells}",
                    total.len()
                ));
            }
            self.runoff_before = Some(total.clone());
        }
        self.positions = Some(positions);
        Ok(())
    }

    /// Add one sample, taken at `step`, to the month open: of the first six
    /// of [`NORMAL_FIELDS`], the fields of those names in `fields`; of the
    /// runoff, the mean rate since the clock's step, from `fields`'
    /// [`RUNOFF_TOTAL`], which then becomes the total at the clock's step.
    /// Then close that month if `step` has reached its end. An error, adding
    /// nothing, if a field is missing or has the wrong number of values, if
    /// `step` is not after the clock's, or if the runoff at the clock's step
    /// is not known ([`RunNormals::resolve`] was never given the start's
    /// fields).
    pub fn sample(&mut self, step: u64, fields: &[CellField]) -> Result<(), String> {
        if step <= self.clock {
            return Err(format!(
                "a monthly-normals sample at step {step}, not after the last at {}",
                self.clock
            ));
        }
        let Some(before) = self.runoff_before.as_deref() else {
            return Err(format!(
                "a monthly-normals sample at step {step} without the runoff at step {}: the \
                 fields at the run's start were never resolved",
                self.clock
            ));
        };
        let fits = |p: &[usize; 7]| {
            p.iter()
                .zip(SOURCES)
                .all(|(&k, name)| fields.get(k).is_some_and(|f| f.name == name))
        };
        let positions = match self.positions {
            Some(p) if fits(&p) => p,
            _ => find(fields)?,
        };
        let cells = self.normals.cells();
        for (&k, name) in positions.iter().zip(SOURCES) {
            let values = fields[k].values.len();
            if values != cells {
                return Err(format!(
                    "the field {name} has {values} values, the monthly normals {cells}"
                ));
            }
        }
        let total = fields[positions[TOTAL]].values.as_slice();
        let seconds = (step - self.clock) as f64 * self.step_seconds;
        let runoff: Vec<f64> = total
            .iter()
            .zip(before)
            .map(|(now, then)| (now - then) / seconds * DAY)
            .collect();
        let mut sample: Vec<&[f64]> = positions[..TOTAL]
            .iter()
            .map(|&k| fields[k].values.as_slice())
            .collect();
        sample.push(&runoff);
        self.normals.add(&sample);
        self.positions = Some(positions);
        self.runoff_before
            .as_mut()
            .expect("known")
            .copy_from_slice(total);
        self.clock = step;
        self.taken += 1;
        if step >= month_end_step(self.months_done + 1, self.steps_per_year) {
            if self.leave_out {
                // Nothing is held yet: the window started empty.
                debug_assert!((0..MONTHS as usize).all(|m| self.normals.years(m) == 0));
                self.normals.clear();
                self.leave_out = false;
            } else {
                self.normals
                    .close_month((self.months_done % MONTHS) as usize);
            }
            self.months_done += 1;
        }
        Ok(())
    }

    /// The whole state as named arrays, for a restart file: the normals'
    /// (`climatology.*`), the clock's (`climatology.run_clock`) and, once
    /// known, the runoff since the start at the clock's step
    /// (`climatology.runoff_before`).
    pub fn save(&self) -> Vec<(String, Vec<f64>)> {
        let mut out = self.normals.save();
        out.push((
            CLOCK.to_string(),
            vec![
                self.steps_per_year as f64,
                self.clock as f64,
                self.months_done as f64,
                f64::from(u8::from(self.leave_out)),
            ],
        ));
        if let Some(before) = &self.runoff_before {
            out.push((RUNOFF_BEFORE.to_string(), before.clone()));
        }
        out
    }

    /// Restore from a restart file's arrays, looked up by name, before the
    /// first sample.
    ///
    /// A file without normals gives [`Restored::Empty`]. The file's clock must
    /// square with this run's start: the same steps a year, and a step at or
    /// before the start by less than the shortest month, with the months
    /// closed those that end by it. A file saved for another length of year
    /// is [`Restored::Adapted`] with the window empty, as is a file without
    /// one of [`NORMAL_FIELDS`] (one written before the runoff's normal
    /// existed). A clock that does not square, or normals that
    /// [`MonthlyNormals::load`] refuses, are errors, with the window left
    /// empty. The file's clock is taken only with every field; with it are
    /// taken whether the month in progress is left out and the runoff since
    /// the start at the clock's step (`climatology.runoff_before`), which
    /// must then be there, one value a cell, or the load is an error with the
    /// window left empty. Otherwise the month left out stays as
    /// [`RunNormals::new`] set it, and the runoff at the clock's step is left
    /// for [`RunNormals::resolve`].
    ///
    /// # Panics
    /// If called after a sample: a programming error.
    pub fn load<'a>(
        &mut self,
        get: impl Fn(&str) -> Option<&'a [f64]>,
    ) -> Result<Restored, String> {
        assert_eq!(self.taken, 0, "the monthly normals load before any sample");
        let Some(clock) = get(CLOCK) else {
            if get(META).is_some() {
                return Err(format!(
                    "the file holds monthly normals without their clock ({CLOCK})"
                ));
            }
            return Ok(Restored::Empty);
        };
        // Three values, or four with the month left out.
        let counts: Vec<Option<u64>> = clock.iter().map(|&x| as_count(x)).collect();
        let (spy, step, done, leave_out) = match counts[..] {
            [Some(spy), Some(step), Some(done)] => (spy, step, done, false),
            [Some(spy), Some(step), Some(done), Some(flag @ (0 | 1))] => {
                (spy, step, done, flag == 1)
            }
            _ => {
                return Err(format!(
                    "{CLOCK} holds {clock:?}, not three counts and a 0 or 1 after them"
                ));
            }
        };
        if spy != self.steps_per_year {
            return Ok(Restored::Adapted(format!(
                "the file's year is {spy} steps and this run's {}: the monthly normals start empty",
                self.steps_per_year
            )));
        }
        if spy == 0 || done != months_ended(step, spy) {
            return Err(format!(
                "{CLOCK}: {done} months closed by step {step} of a {spy}-step year, \
                 which closes {}",
                months_ended(step, spy.max(1))
            ));
        }
        let start = self.start_step;
        let shortest = spy / MONTHS;
        if step > start || (start > step && start - step >= shortest) {
            return Err(format!(
                "the file's monthly normals stop at step {step}, which does not square with \
                 this run's start at step {start}"
            ));
        }
        let restored = self.normals.load(&get)?;
        if restored == Restored::Empty {
            return Err(format!(
                "the file holds the monthly normals' clock ({CLOCK}) without the normals"
            ));
        }
        // A file without one of this run's fields restores nothing
        // (`MonthlyNormals::load`): the clock stays at the run's start, as with
        // no file.
        let every_field = NORMAL_FIELDS
            .iter()
            .all(|f| get(&format!("climatology.{f}.open")).is_some());
        if !every_field {
            return Ok(restored);
        }
        if leave_out && (0..MONTHS as usize).any(|m| self.normals.years(m) > 0) {
            self.normals.clear();
            return Err(format!(
                "{CLOCK} leaves out the month in progress, but the file holds years"
            ));
        }
        let cells = self.normals.cells();
        let before = match get(RUNOFF_BEFORE) {
            Some(values) if values.len() == cells => values.to_vec(),
            Some(values) => {
                self.normals.clear();
                return Err(format!(
                    "{RUNOFF_BEFORE} holds {} values, not {cells}",
                    values.len()
                ));
            }
            None => {
                self.normals.clear();
                return Err(format!(
                    "the file holds the monthly normals and their clock without {RUNOFF_BEFORE}"
                ));
            }
        };
        self.clock = step;
        self.months_done = done;
        self.leave_out = leave_out;
        self.runoff_before = Some(before);
        Ok(restored)
    }
}

/// Where each of [`SOURCES`] sits in `fields`, by name: an error naming the
/// first missing.
fn find(fields: &[CellField]) -> Result<[usize; 7], String> {
    let mut positions = [0; 7];
    for (p, name) in positions.iter_mut().zip(SOURCES) {
        *p = fields
            .iter()
            .position(|f| f.name == name)
            .ok_or_else(|| format!("the monthly normals need the field {name}"))?;
    }
    Ok(positions)
}

#[cfg(test)]
mod tests {
    use super::*;

    const CELLS: usize = 3;
    /// The step's length (s).
    const DT: f64 = 1800.0;

    /// The seven fields a sample reads, each cell's value `base + 1000 ×
    /// field + cell` (the runoff since the start the seventh), with a decoy
    /// field first so that positions are not trivial, and a decoy named as
    /// the runoff's normal last, which no sample reads.
    fn fields(base: f64) -> Vec<CellField> {
        let mut out = vec![CellField {
            name: "atm.decoy",
            description: "",
            units: "",
            values: vec![-1.0; CELLS],
        }];
        for (k, name) in SOURCES.into_iter().enumerate().rev() {
            out.push(CellField {
                name,
                description: "",
                units: "",
                values: (0..CELLS)
                    .map(|i| base + 1000.0 * k as f64 + i as f64)
                    .collect(),
            });
        }
        out.push(CellField {
            name: RUNOFF,
            description: "",
            units: "",
            values: vec![f64::NAN; CELLS],
        });
        out
    }

    /// Normals started at `start`, resolved with [`fields`]`(start)`.
    fn started(window: usize, spy: u64, start: u64) -> RunNormals {
        let mut n = RunNormals::new(CELLS, window, spy, start, DT);
        n.resolve(&fields(start as f64)).unwrap();
        n
    }

    fn lookup<'a>(saved: &'a [(String, Vec<f64>)]) -> impl Fn(&str) -> Option<&'a [f64]> + 'a {
        move |name| {
            saved
                .iter()
                .find(|(n, _)| n == name)
                .map(|(_, v)| v.as_slice())
        }
    }

    fn bits(n: &RunNormals) -> Vec<(String, Vec<u64>)> {
        n.save()
            .into_iter()
            .map(|(k, v)| (k, v.iter().map(|x| x.to_bits()).collect()))
            .collect()
    }

    /// The CLI's rule, written out: sample, then close if the step reached
    /// the open month's end; a start in the middle of a month leaves that
    /// month out. Returns, for each month recorded, its number from 0 and the
    /// steps of its samples, and the number of months closed.
    fn reference(steps: &[u64], start: u64, spy: u64) -> (Vec<(u64, Vec<u64>)>, u64) {
        let end = |m: u64| (m as f64 * spy as f64 / 12.0).round() as u64;
        let mut done = 0;
        while end(done + 1) <= start {
            done += 1;
        }
        let mut leave_out = end(done) != start;
        let mut out = Vec::new();
        let mut open = Vec::new();
        let mut closed = 0;
        for &s in steps {
            open.push(s);
            if s >= end(done + 1) {
                let samples = std::mem::take(&mut open);
                if !leave_out {
                    out.push((done, samples));
                }
                leave_out = false;
                done += 1;
                closed += 1;
            }
        }
        (out, closed)
    }

    /// Feed samples at `steps`, each valued by its step, and check each
    /// month's mean is that of the reference's steps.
    fn check_months(spy: u64, start: u64, steps: &[u64]) {
        let mut n = started(50, spy, start);
        for &s in steps {
            n.sample(s, &fields(s as f64)).unwrap();
        }
        let (months, closed) = reference(steps, start, spy);
        assert_eq!(n.months_done(), months_ended(start, spy) + closed);
        for m in 0..12 {
            let held: Vec<&Vec<u64>> = months
                .iter()
                .filter(|(k, _)| k % 12 == m)
                .map(|(_, s)| s)
                .collect();
            assert_eq!(n.normals().years(m as usize), held.len(), "month {m}");
            if held.is_empty() {
                continue;
            }
            // The mean of the years' means, as MonthlyNormals sums them.
            let mut total = 0.0;
            for s in &held {
                total += s.iter().map(|&x| x as f64).sum::<f64>() / s.len() as f64;
            }
            let expect = total / held.len() as f64;
            let got = n.normals().normal(0, m as usize).unwrap();
            assert_eq!(got[0].to_bits(), expect.to_bits(), "month {m}");
            let got = n.normals().normal(5, m as usize).unwrap();
            assert!((got[2] - (expect + 5002.0)).abs() < 1e-9, "month {m}");
        }
    }

    #[test]
    fn month_ends_are_the_rounded_twelfths() {
        assert_eq!(month_end_step(0, 480), 0);
        assert_eq!(month_end_step(1, 480), 40);
        assert_eq!(month_end_step(12, 480), 480);
        assert_eq!(month_end_step(13, 480), 520);
        // 100 / 12 = 8.33: 8, 17 (16.67), 25.
        assert_eq!(
            (1..=4).map(|m| month_end_step(m, 100)).collect::<Vec<_>>(),
            [8, 17, 25, 33]
        );
        assert_eq!(months_ended(0, 100), 0);
        assert_eq!(months_ended(7, 100), 0);
        assert_eq!(months_ended(8, 100), 1);
        assert_eq!(months_ended(100, 100), 12);
        assert_eq!(months_ended(101, 100), 12);
    }

    #[test]
    fn samples_land_in_the_right_months() {
        // Every step, every sixth (month ends off the samples' grid) and an
        // uneven year, over three years.
        for (spy, every) in [(480, 1), (480, 6), (100, 3), (35_063, 24)] {
            let steps: Vec<u64> = (1..=3 * spy).filter(|s| s % every == 0).collect();
            check_months(spy, 0, &steps);
        }
    }

    #[test]
    fn months_close_at_their_ends() {
        let spy = 100;
        let mut n = started(2, spy, 0);
        let mut closes = Vec::new();
        for s in 1..=2 * spy {
            let before = n.months_done();
            n.sample(s, &fields(1.0)).unwrap();
            if n.months_done() > before {
                closes.push(s);
            }
        }
        let ends: Vec<u64> = (1..=24).map(|m| month_end_step(m, spy)).collect();
        assert_eq!(closes, ends);
        assert!(n.normals().is_complete());
        // A step that passes an end closes that month at the next sample.
        let mut n = started(2, spy, 0);
        n.sample(7, &fields(1.0)).unwrap();
        assert_eq!(n.months_done(), 0);
        n.sample(10, &fields(1.0)).unwrap();
        assert_eq!(n.months_done(), 1);
        assert_eq!(n.normals().years(0), 1);
    }

    #[test]
    fn a_clock_started_mid_year_closes_the_right_months() {
        let spy = 480;
        // Started in month 8 (index 7), half way through it, and on an end.
        for start in [300, 280, 2 * spy + 13] {
            let n = RunNormals::new(CELLS, 3, spy, start, DT);
            assert_eq!(n.months_done(), months_ended(start, spy));
            let steps: Vec<u64> = (start + 1..=start + 2 * spy)
                .filter(|s| s % 6 == 0)
                .collect();
            check_months(spy, start, &steps);
        }
        // From step 300, the first month closed is month 8 (index 7): in
        // progress at the start, it is left out; month 9 is recorded.
        let mut n = started(3, spy, 300);
        for s in (306..=324).step_by(6) {
            n.sample(s, &fields(2.0)).unwrap();
        }
        assert_eq!(n.months_done(), 8);
        assert_eq!((0..12).map(|m| n.normals().years(m)).sum::<usize>(), 0);
        for s in (330..=360).step_by(6) {
            n.sample(s, &fields(2.0)).unwrap();
        }
        assert_eq!(n.normals().years(8), 1);
        assert_eq!((0..12).map(|m| n.normals().years(m)).sum::<usize>(), 1);
    }

    #[test]
    fn a_partial_first_month_is_not_a_year() {
        let spy = 480;
        // Starts on a month's end (step 0 among them) record their first
        // month; a start in the middle of one does not.
        for (start, leaves_out) in [(0, false), (280, false), (960, false), (300, true)] {
            let n = RunNormals::new(CELLS, 2, spy, start, DT);
            assert_eq!(n.leaves_out_month(), leaves_out, "start {start}");
        }
        let mut n = started(2, spy, 300);
        n.sample(306, &fields(1.0)).unwrap();
        n.sample(322, &fields(1.0)).unwrap();
        // Month 8 (index 7) closed, holding no year; the next holds one.
        assert_eq!(n.normals().years(7), 0);
        assert_eq!(n.normals().open_samples(), 0);
        assert!(!n.leaves_out_month());
        n.sample(340, &fields(3.0)).unwrap();
        n.sample(360, &fields(5.0)).unwrap();
        assert_eq!(n.normals().years(8), 1);
        assert_eq!(n.normals().normal(0, 8).unwrap()[0], 4.0);
        // A month left out survives a save: the second leg leaves it out too.
        let mut first = started(2, spy, 300);
        first.sample(306, &fields(1.0)).unwrap();
        let saved = first.save();
        let mut second = RunNormals::new(CELLS, 2, spy, 306, DT);
        assert_eq!(second.load(lookup(&saved)), Ok(Restored::Exact));
        second.resolve(&fields(1.0)).unwrap();
        assert!(second.leaves_out_month());
        second.sample(322, &fields(1.0)).unwrap();
        assert_eq!(second.normals().years(7), 0);
        // A clock of three values (from before the fourth) leaves nothing
        // out; a fourth that is not 0 or 1 is an error.
        let mut src = started(2, spy, 0);
        src.sample(6, &fields(1.0)).unwrap();
        let mut three = src.save();
        three.iter_mut().find(|(k, _)| k == CLOCK).unwrap().1.pop();
        let mut n = RunNormals::new(CELLS, 2, spy, 6, DT);
        assert_eq!(n.load(lookup(&three)), Ok(Restored::Exact));
        assert!(!n.leaves_out_month());
        let mut bad = src.save();
        bad.iter_mut().find(|(k, _)| k == CLOCK).unwrap().1[3] = 2.0;
        assert!(
            RunNormals::new(CELLS, 2, spy, 6, DT)
                .load(lookup(&bad))
                .is_err()
        );
        // A file leaving its month out while holding years is an error.
        let mut full = started(2, spy, 0);
        for s in (6..=60).step_by(6) {
            full.sample(s, &fields(1.0)).unwrap();
        }
        let mut bad = full.save();
        bad.iter_mut().find(|(k, _)| k == CLOCK).unwrap().1[3] = 1.0;
        let mut n = RunNormals::new(CELLS, 2, spy, 60, DT);
        assert!(n.load(lookup(&bad)).is_err());
        assert_eq!(bits(&n), bits(&RunNormals::new(CELLS, 2, spy, 60, DT)));
    }

    #[test]
    fn a_missing_or_short_field_is_an_error() {
        let mut n = started(2, 480, 0);
        let mut f = fields(0.0);
        f.retain(|c| c.name != "land.snow");
        let e = n.sample(6, &f).unwrap_err();
        assert!(e.contains("land.snow"), "{e}");
        assert!(n.resolve(&f).unwrap_err().contains("land.snow"));
        let mut f = fields(0.0);
        f[2].values.pop();
        let e = n.sample(6, &f).unwrap_err();
        assert!(e.contains(f[2].name), "{e}");
        // Nothing was added.
        assert_eq!(n.normals().open_samples(), 0);
        assert_eq!(n.clock_step(), 0);
    }

    #[test]
    fn positions_follow_the_fields() {
        let mut a = started(2, 480, 0);
        let mut b = started(2, 480, 0);
        let mut moved = fields(5.0);
        moved.reverse();
        a.sample(6, &fields(5.0)).unwrap();
        a.sample(12, &moved).unwrap();
        b.sample(6, &moved).unwrap();
        b.sample(12, &fields(5.0)).unwrap();
        assert_eq!(bits(&a), bits(&b));
    }

    #[test]
    fn samples_must_move_forward() {
        let mut n = started(2, 480, 100);
        assert!(n.sample(100, &fields(0.0)).is_err());
        n.sample(106, &fields(0.0)).unwrap();
        assert!(n.sample(106, &fields(0.0)).is_err());
    }

    #[test]
    fn save_and_load_continue_exactly() {
        let spy = 480;
        let steps: Vec<u64> = (1..=3 * spy).filter(|s| s % 6 == 0).collect();
        let mut whole = started(2, spy, 0);
        for &s in &steps {
            whole.sample(s, &fields(s as f64 * 0.37)).unwrap();
        }
        for split in [1, 7, 80, 81, 100, 160, 200] {
            let mut first = started(2, spy, 0);
            for &s in &steps[..split] {
                first.sample(s, &fields(s as f64 * 0.37)).unwrap();
            }
            let saved = first.save();
            // The second leg starts where the first's state was saved: at its
            // last sample, or up to a sample's spacing after it (a split at a
            // step that is not a sample). The run's loop resolves the fields
            // at its start after loading; the file's runoff is kept.
            for start in [steps[split - 1], steps[split - 1] + 5] {
                let mut second = RunNormals::new(CELLS, 2, spy, start, DT);
                assert_eq!(second.load(lookup(&saved)), Ok(Restored::Exact));
                second.resolve(&fields(start as f64 * 0.37)).unwrap();
                assert_eq!(second.months_done(), first.months_done());
                assert_eq!(second.runoff_before(), first.runoff_before());
                for &s in &steps[split..] {
                    second.sample(s, &fields(s as f64 * 0.37)).unwrap();
                }
                assert_eq!(bits(&second), bits(&whole), "split {split} start {start}");
            }
        }
    }

    #[test]
    fn loads_that_do_not_square_leave_the_window_empty() {
        let spy = 480;
        let mut src = started(2, spy, 0);
        for s in (6..=500).step_by(6) {
            src.sample(s, &fields(1.0)).unwrap();
        }
        let saved = src.save();
        let fresh = |start| RunNormals::new(CELLS, 2, spy, start, DT);
        // Nothing in the file.
        let mut n = fresh(498);
        assert_eq!(n.load(|_| None), Ok(Restored::Empty));
        assert_eq!(bits(&n), bits(&fresh(498)));
        // Another year.
        let mut n = RunNormals::new(CELLS, 2, 500, 498, DT);
        assert!(matches!(n.load(lookup(&saved)), Ok(Restored::Adapted(_))));
        assert_eq!(bits(&n), bits(&RunNormals::new(CELLS, 2, 500, 498, DT)));
        // A start before the file's clock, or a month or more after it.
        for start in [490, 498 + 40, 498 + 200] {
            let mut n = fresh(start);
            assert!(n.load(lookup(&saved)).is_err(), "start {start}");
            assert_eq!(bits(&n), bits(&fresh(start)));
        }
        // The normals without their clock, and the clock without them.
        let no_clock: Vec<_> = saved.iter().filter(|(k, _)| k != CLOCK).cloned().collect();
        let mut n = fresh(498);
        assert!(n.load(lookup(&no_clock)).is_err());
        let clock_only: Vec<_> = saved.iter().filter(|(k, _)| k == CLOCK).cloned().collect();
        let mut n = fresh(498);
        assert!(n.load(lookup(&clock_only)).is_err());
        assert_eq!(bits(&n), bits(&fresh(498)));
        // A clock that contradicts itself.
        let mut bad = saved.clone();
        bad.iter_mut().find(|(k, _)| k == CLOCK).unwrap().1[2] += 1.0;
        let mut n = fresh(498);
        assert!(n.load(lookup(&bad)).is_err());
        // Another window adapts and keeps the clock.
        let mut n = RunNormals::new(CELLS, 1, spy, 500, DT);
        assert!(matches!(n.load(lookup(&saved)), Ok(Restored::Adapted(_))));
        assert_eq!(n.months_done(), src.months_done());
        assert_eq!(n.clock_step(), 498);
        assert_eq!(n.runoff_before(), src.runoff_before());
    }

    /// [`fields`]`(0)` with the runoff since the start `totals`.
    fn with_totals(totals: [f64; CELLS]) -> Vec<CellField> {
        let mut f = fields(0.0);
        f.iter_mut()
            .find(|c| c.name == RUNOFF_TOTAL)
            .unwrap()
            .values = totals.to_vec();
        f
    }

    /// Where the runoff's normal sits among [`NORMAL_FIELDS`].
    fn runoff_index() -> usize {
        NORMAL_FIELDS.iter().position(|&f| f == RUNOFF).unwrap()
    }

    #[test]
    fn the_runoff_normal_is_the_mean_rate_since_the_sample_before() {
        assert_eq!(SOURCES[..TOTAL], NORMAL_FIELDS[..TOTAL]);
        assert_eq!(
            (NORMAL_FIELDS[TOTAL], SOURCES[TOTAL]),
            (RUNOFF, RUNOFF_TOTAL)
        );
        // Steps of 2048 s and samples every 4 steps, 8192 s (a power of two,
        // so that the rates are exact), with one gap of 8 steps. Cell 0 has
        // run off 1000 kg/m² at the start and runs off 0.75 kg/m² a step:
        // 31.640625 mm/day at every sample, whatever its gap. Cell 1 runs off
        // 8 kg/m² in a burst before the samples at steps 8 and 28 only:
        // 84.375 mm/day at each of them, a mean of 18.75 over the month's
        // nine samples. Cell 2 runs off nothing.
        let spy = 480;
        let mut n = RunNormals::new(CELLS, 2, spy, 0, 2048.0);
        let total = |s: u64| {
            let bursts = [8, 28].iter().filter(|&&b| b <= s).count() as f64;
            [1000.0 + 0.75 * s as f64, 8.0 * bursts, 0.0]
        };
        n.resolve(&with_totals(total(0))).unwrap();
        assert_eq!(n.runoff_before().unwrap(), total(0));
        for s in [4, 8, 16, 20, 24, 28, 32, 36, 40] {
            n.sample(s, &with_totals(total(s))).unwrap();
        }
        assert_eq!(n.months_done(), 1);
        assert_eq!(
            n.normals().normal(runoff_index(), 0).unwrap(),
            [31.640625, 18.75, 0.0]
        );
        assert_eq!(n.runoff_before().unwrap(), total(40));
    }

    #[test]
    fn a_window_started_empty_in_mid_run_takes_the_runoff_at_its_start_from_resolve() {
        // Cell 0 has run off 1000 kg/m² at step 0 and 0.75 kg/m² a step since.
        // Started on month 7's end (step 280), the first month recorded
        // (index 7) holds the rates from there. Started in the middle of
        // month 8 (step 300), that month is left out, yet each of its samples
        // moves the runoff on: month 9 (index 8) holds only its own rates.
        let spy = 480;
        let total = |s: u64| [1000.0 + 0.75 * s as f64, 0.0, 0.0];
        for (start, month) in [(280, 7), (300, 8)] {
            let mut n = RunNormals::new(CELLS, 2, spy, start, 2048.0);
            assert_eq!(n.runoff_before(), None);
            n.resolve(&with_totals(total(start))).unwrap();
            assert_eq!(n.runoff_before().unwrap(), total(start));
            for s in (start + 4..=360).step_by(4) {
                n.sample(s, &with_totals(total(s))).unwrap();
            }
            assert_eq!(n.normals().years(month), 1, "start {start}");
            assert_eq!(
                n.normals().normal(runoff_index(), month).unwrap(),
                [31.640625, 0.0, 0.0],
                "start {start}"
            );
        }
    }

    #[test]
    fn a_sample_without_the_runoff_at_the_start_is_an_error() {
        let mut n = RunNormals::new(CELLS, 2, 480, 0, DT);
        let e = n.sample(6, &fields(1.0)).unwrap_err();
        assert!(e.contains("never resolved"), "{e}");
        assert_eq!(n.normals().open_samples(), 0);
        assert_eq!(n.clock_step(), 0);
        // A resolve that fails leaves it unknown: without the total, or with
        // one of the wrong length.
        let mut f = fields(0.0);
        f.retain(|c| c.name != RUNOFF_TOTAL);
        assert!(n.resolve(&f).unwrap_err().contains(RUNOFF_TOTAL));
        let mut f = fields(0.0);
        f.iter_mut()
            .find(|c| c.name == RUNOFF_TOTAL)
            .unwrap()
            .values
            .pop();
        assert!(n.resolve(&f).unwrap_err().contains(RUNOFF_TOTAL));
        assert_eq!(n.runoff_before(), None);
        assert!(n.sample(6, &fields(1.0)).is_err());
        assert_eq!(bits(&n), bits(&RunNormals::new(CELLS, 2, 480, 0, DT)));
        // Resolved, it samples.
        n.resolve(&fields(0.0)).unwrap();
        n.sample(6, &fields(1.0)).unwrap();
        assert_eq!(n.normals().open_samples(), 1);
    }

    #[test]
    fn a_file_with_six_fields_starts_empty_and_says_so() {
        // A file written before the runoff's normal: the six fields' normals,
        // three months closed and one sample of the fourth, and the clock at
        // step 126, as the run saved them then.
        let spy = 480;
        let mut old = MonthlyNormals::new(&NORMAL_FIELDS[..6], CELLS, 2);
        let values: Vec<Vec<f64>> = (0..6).map(|k| vec![k as f64; CELLS]).collect();
        let sample: Vec<&[f64]> = values.iter().map(Vec::as_slice).collect();
        for m in 0..3 {
            old.add(&sample);
            old.close_month(m);
        }
        old.add(&sample);
        let mut saved = old.save();
        saved.push((CLOCK.to_string(), vec![spy as f64, 126.0, 3.0, 0.0]));
        // Loaded at step 130: adapted, naming the field it lacks, with the
        // window empty and the clock at the run's start, which is in the
        // middle of month 4 (ending at 160), so that month is left out.
        let fresh = || RunNormals::new(CELLS, 2, spy, 130, DT);
        let mut n = fresh();
        let Ok(Restored::Adapted(note)) = n.load(lookup(&saved)) else {
            panic!("a file with six fields is adapted");
        };
        assert!(
            note.contains(RUNOFF) && note.contains("start empty"),
            "{note}"
        );
        assert_eq!(bits(&n), bits(&fresh()));
        assert_eq!((n.clock_step(), n.months_done()), (130, 3));
        assert!(n.leaves_out_month());
        assert_eq!(n.runoff_before(), None);
        // The runoff at the start is then the fields'.
        n.resolve(&fields(130.0)).unwrap();
        assert_eq!(n.runoff_before().unwrap(), [6130.0, 6131.0, 6132.0]);
        n.sample(136, &fields(136.0)).unwrap();
    }

    #[test]
    fn a_file_with_seven_fields_but_no_runoff_at_its_clock_is_refused() {
        let spy = 480;
        let mut src = started(2, spy, 0);
        for s in (6..=126).step_by(6) {
            src.sample(s, &fields(s as f64)).unwrap();
        }
        let saved = src.save();
        let fresh = || RunNormals::new(CELLS, 2, spy, 130, DT);
        assert_eq!(fresh().load(lookup(&saved)), Ok(Restored::Exact));
        let missing: Vec<_> = saved
            .iter()
            .filter(|(k, _)| k != RUNOFF_BEFORE)
            .cloned()
            .collect();
        let mut short = saved.clone();
        short
            .iter_mut()
            .find(|(k, _)| k == RUNOFF_BEFORE)
            .unwrap()
            .1
            .pop();
        for (file, what) in [(missing, "missing"), (short, "short")] {
            let mut n = fresh();
            let e = n.load(lookup(&file)).unwrap_err();
            assert!(e.contains(RUNOFF_BEFORE), "{what}: {e}");
            assert_eq!(bits(&n), bits(&fresh()), "{what}");
            assert_eq!(n.clock_step(), 130, "{what}");
        }
    }
}
