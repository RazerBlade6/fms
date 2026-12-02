//! Rolling monthly normals of a run's fields.
//!
//! A run samples its fields a few times a day and divides each model year into
//! 12 equal months, counted from the March equinox. [`MonthlyNormals`] turns
//! those samples into rolling normals: for each field and each month, the mean
//! over the last `window_years` years of that month's mean. It only reads; it
//! never changes a run.
//!
//! Rules:
//!
//! - A month's mean is the plain mean of its samples: their sum, in the order
//!   they came, divided by their number.
//! - A normal is the plain mean of the year-means held, each year weighing the
//!   same, summed from the oldest year to the newest. The order of every sum is
//!   fixed, so a normal does not depend on the storage's layout or on where a
//!   run was split.
//! - Closing a month makes the open month's mean the newest year of that month;
//!   the oldest year drops out once `window_years` are held. A month closed with
//!   no samples records nothing. Months may be closed starting anywhere in the
//!   year, and each month counts its own years.
//! - [`MonthlyNormals::save`] writes the whole state: the year-means held, the
//!   count of years per month, the open month's sums and its sample count. A run
//!   that saves, loads into a fresh instance with the same arguments and goes on
//!   gives bit-identical normals to one that never stopped, wherever it was
//!   split.
//! - The arrays are named `climatology.meta` (format version 1, `cells`,
//!   `window_years`, the number of fields, the open month's sample count and the
//!   12 year-counts), and per field `climatology.<field>.open` (the open month's
//!   sums, `cells` long) and `climatology.<field>.years` (the year-means, month
//!   by month, oldest year first, unused slots zero; `12 × window_years × cells`
//!   long).
//! - [`MonthlyNormals::load`] restores all fields or none: a file that lacks one
//!   of this instance's fields leaves the window empty. A file with a different
//!   window keeps, for every month, the newest years that fit. A wrong version,
//!   a different `cells`, a malformed meta or an array of the wrong length is an
//!   error, and the state is left untouched.
//! - Panics are kept for programming errors: a sample with the wrong number of
//!   fields or cells, a month of 12 or more, a field index out of range, a
//!   window of zero years or two fields with the same name.

/// Months in a year.
const MONTHS: usize = 12;
/// Format version written in `climatology.meta`.
const FORMAT_VERSION: u64 = 1;
/// Name of the meta array.
const META: &str = "climatology.meta";
/// Length of the meta array: version, cells, window, fields, open count and
/// the 12 year-counts.
const META_LEN: usize = 5 + MONTHS;
/// Largest integer an `f64` holds exactly.
const MAX_EXACT: f64 = 9_007_199_254_740_992.0;

/// How [`MonthlyNormals::load`] restored the state.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Restored {
    /// The file holds no normals: the window starts empty.
    Empty,
    /// Restored exactly: the run continues as if it had never stopped.
    Exact,
    /// Restored with a change, which the text describes.
    Adapted(String),
}

/// Rolling monthly normals of a set of fields.
#[derive(Debug, Clone)]
pub struct MonthlyNormals {
    /// Field names, in the order samples come.
    fields: Vec<String>,
    /// Values per field.
    cells: usize,
    /// Years held per month at most.
    window: usize,
    /// Per field: year-means, indexed `((month × window) + slot) × cells + cell`,
    /// slot 0 the oldest year; unused slots zero.
    years: Vec<Vec<f64>>,
    /// Years held per month.
    counts: [usize; MONTHS],
    /// Per field: the open month's sums.
    open: Vec<Vec<f64>>,
    /// Samples in the open month.
    open_count: u64,
}

/// Name of a field's open-month array.
fn open_name(field: &str) -> String {
    format!("climatology.{field}.open")
}

/// Name of a field's year-means array.
fn years_name(field: &str) -> String {
    format!("climatology.{field}.years")
}

/// A count stored as an `f64`, if it is a non-negative integer held exactly.
fn as_count(x: f64) -> Option<u64> {
    if x.is_finite() && x >= 0.0 && x.fract() == 0.0 && x <= MAX_EXACT {
        Some(x as u64)
    } else {
        None
    }
}

impl MonthlyNormals {
    /// `fields`: names, in the order samples will come. `cells`: values per
    /// field. `window_years` ≥ 1.
    pub fn new(fields: &[&str], cells: usize, window_years: usize) -> Self {
        assert!(window_years >= 1, "window_years must be at least 1");
        for (k, name) in fields.iter().enumerate() {
            assert!(!fields[..k].contains(name), "field {name:?} is named twice");
        }
        Self {
            fields: fields.iter().map(|s| s.to_string()).collect(),
            cells,
            window: window_years,
            years: vec![vec![0.0; MONTHS * window_years * cells]; fields.len()],
            counts: [0; MONTHS],
            open: vec![vec![0.0; cells]; fields.len()],
            open_count: 0,
        }
    }

    /// Field names, in the order samples come.
    pub fn fields(&self) -> &[String] {
        &self.fields
    }

    /// Values per field.
    pub fn cells(&self) -> usize {
        self.cells
    }

    /// Years held per month at most.
    pub fn window_years(&self) -> usize {
        self.window
    }

    /// Index of a field by name.
    pub fn field(&self, name: &str) -> Option<usize> {
        self.fields.iter().position(|f| f == name)
    }

    /// Add one sample of every field, in the fields' order, to the month now
    /// open.
    pub fn add(&mut self, sample: &[&[f64]]) {
        assert_eq!(
            sample.len(),
            self.fields.len(),
            "a sample holds one slice per field"
        );
        for (sums, values) in self.open.iter_mut().zip(sample) {
            assert_eq!(
                values.len(),
                self.cells,
                "a field's sample holds one value per cell"
            );
            for (s, v) in sums.iter_mut().zip(values.iter()) {
                *s += *v;
            }
        }
        self.open_count += 1;
    }

    /// Samples in the open month.
    pub fn open_samples(&self) -> u64 {
        self.open_count
    }

    /// Close the open month as month `month` (0..12) of the year: the mean of
    /// its samples becomes the newest year of that month, and the oldest year
    /// drops out once `window_years` are held. A month with no samples records
    /// nothing.
    pub fn close_month(&mut self, month: usize) {
        assert!(month < MONTHS, "month {month} is not in 0..12");
        if self.open_count == 0 {
            return;
        }
        let (w, c) = (self.window, self.cells);
        let base = month * w * c;
        let slot = if self.counts[month] == w {
            for data in &mut self.years {
                data.copy_within(base + c..base + w * c, base);
            }
            w - 1
        } else {
            self.counts[month] += 1;
            self.counts[month] - 1
        };
        let n = self.open_count as f64;
        let off = base + slot * c;
        for (data, sums) in self.years.iter_mut().zip(&mut self.open) {
            for (y, s) in data[off..off + c].iter_mut().zip(sums.iter_mut()) {
                *y = *s / n;
                *s = 0.0;
            }
        }
        self.open_count = 0;
    }

    /// Years held of `month` (0..=window_years).
    pub fn years(&self, month: usize) -> usize {
        assert!(month < MONTHS, "month {month} is not in 0..12");
        self.counts[month]
    }

    /// Whether every month holds at least one year.
    pub fn is_complete(&self) -> bool {
        self.counts.iter().all(|&n| n >= 1)
    }

    /// The normal of field `field` for `month`: the mean over the years held;
    /// `None` if none.
    pub fn normal(&self, field: usize, month: usize) -> Option<Vec<f64>> {
        assert!(field < self.fields.len(), "field {field} is out of range");
        assert!(month < MONTHS, "month {month} is not in 0..12");
        let n = self.counts[month];
        if n == 0 {
            return None;
        }
        let (w, c) = (self.window, self.cells);
        let data = &self.years[field];
        let mut out = vec![0.0; c];
        for slot in 0..n {
            let off = (month * w + slot) * c;
            for (o, y) in out.iter_mut().zip(&data[off..off + c]) {
                *o += *y;
            }
        }
        let nf = n as f64;
        for o in &mut out {
            *o /= nf;
        }
        Some(out)
    }

    /// The twelve normals of a field (month 0 first); `None` unless complete.
    pub fn normals(&self, field: usize) -> Option<Vec<Vec<f64>>> {
        assert!(field < self.fields.len(), "field {field} is out of range");
        if !self.is_complete() {
            return None;
        }
        (0..MONTHS).map(|m| self.normal(field, m)).collect()
    }

    /// Forget every year and the open month.
    pub fn clear(&mut self) {
        for data in self.years.iter_mut().chain(self.open.iter_mut()) {
            data.fill(0.0);
        }
        self.counts = [0; MONTHS];
        self.open_count = 0;
    }

    /// The whole state as named arrays, for a restart file.
    pub fn save(&self) -> Vec<(String, Vec<f64>)> {
        let mut meta = vec![
            FORMAT_VERSION as f64,
            self.cells as f64,
            self.window as f64,
            self.fields.len() as f64,
            self.open_count as f64,
        ];
        meta.extend(self.counts.iter().map(|&n| n as f64));
        let mut out = vec![(META.to_string(), meta)];
        for (k, name) in self.fields.iter().enumerate() {
            out.push((open_name(name), self.open[k].clone()));
            out.push((years_name(name), self.years[k].clone()));
        }
        out
    }

    /// Restore from a file's arrays, looked up by name.
    ///
    /// On an error the state is left untouched. A file that holds fields this
    /// instance lacks restores this instance's fields and says so.
    pub fn load<'a>(
        &mut self,
        get: impl Fn(&str) -> Option<&'a [f64]>,
    ) -> Result<Restored, String> {
        let Some(meta) = get(META) else {
            return Ok(Restored::Empty);
        };
        if meta.len() != META_LEN {
            return Err(format!(
                "{META} holds {} values, not {META_LEN}",
                meta.len()
            ));
        }
        let count = |k: usize, what: &str| {
            as_count(meta[k])
                .ok_or_else(|| format!("{META}: the {what} is {}, not a count", meta[k]))
        };
        let version = count(0, "format version")?;
        if version != FORMAT_VERSION {
            return Err(format!(
                "{META}: format version {version}, this build reads {FORMAT_VERSION}"
            ));
        }
        let cells = count(1, "number of cells")?;
        if cells != self.cells as u64 {
            return Err(format!(
                "{META}: the file has {cells} cells, this run {}",
                self.cells
            ));
        }
        let file_window = count(2, "window")?;
        if file_window == 0 {
            return Err(format!("{META}: the window is 0 years"));
        }
        let file_fields = count(3, "number of fields")?;
        let open_count = count(4, "open month's sample count")?;
        let mut file_counts = [0usize; MONTHS];
        for (m, n) in file_counts.iter_mut().enumerate() {
            let held = count(5 + m, "year-count")?;
            if held > file_window {
                return Err(format!(
                    "{META}: month {m} holds {held} years, more than the window of {file_window}"
                ));
            }
            *n = held as usize;
        }
        let file_window = usize::try_from(file_window)
            .map_err(|_| format!("{META}: the window of {file_window} years is too large"))?;
        let c = self.cells;
        let years_len = file_window
            .checked_mul(MONTHS * c)
            .ok_or_else(|| format!("{META}: the window of {file_window} years is too large"))?;

        let mut missing = Vec::new();
        let mut found = Vec::new();
        for name in &self.fields {
            let (on, yn) = (open_name(name), years_name(name));
            match (get(&on), get(&yn)) {
                (None, None) => missing.push(name.clone()),
                (Some(_), None) => return Err(format!("{yn} is missing while {on} is present")),
                (None, Some(_)) => return Err(format!("{on} is missing while {yn} is present")),
                (Some(o), Some(y)) => {
                    if o.len() != c {
                        return Err(format!("{on} holds {} values, not {c}", o.len()));
                    }
                    if y.len() != years_len {
                        return Err(format!("{yn} holds {} values, not {years_len}", y.len()));
                    }
                    found.push((o, y));
                }
            }
        }
        if !missing.is_empty() {
            self.clear();
            return Ok(Restored::Adapted(format!(
                "the file lacks the field(s) {}: the monthly normals start empty",
                missing.join(", ")
            )));
        }
        if file_fields < self.fields.len() as u64 {
            return Err(format!(
                "{META}: the file holds {file_fields} fields, but all {} of this run's are present",
                self.fields.len()
            ));
        }

        let w = self.window;
        let mut counts = [0usize; MONTHS];
        let mut years = vec![vec![0.0; MONTHS * w * c]; self.fields.len()];
        for (m, &held) in file_counts.iter().enumerate() {
            let keep = held.min(w);
            counts[m] = keep;
            for (dst, (_, src)) in years.iter_mut().zip(&found) {
                for k in 0..keep {
                    let s = (m * file_window + held - keep + k) * c;
                    let d = (m * w + k) * c;
                    dst[d..d + c].copy_from_slice(&src[s..s + c]);
                }
            }
        }
        self.years = years;
        self.counts = counts;
        for (dst, (src, _)) in self.open.iter_mut().zip(&found) {
            dst.copy_from_slice(src);
        }
        self.open_count = open_count;

        let mut notes = Vec::new();
        if file_window != w {
            notes.push(format!(
                "the file's window of {file_window} years is restored into one of {w} years, \
                 keeping the newest years that fit"
            ));
        }
        if file_fields > self.fields.len() as u64 {
            notes.push(format!(
                "the file holds {file_fields} fields and this run {}: only this run's are restored",
                self.fields.len()
            ));
        }
        if notes.is_empty() {
            Ok(Restored::Exact)
        } else {
            Ok(Restored::Adapted(notes.join("; ")))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A deterministic pseudo-random generator (64-bit LCG).
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            self.0 >> 11
        }
        /// A value in [0, 1).
        fn unit(&mut self) -> f64 {
            self.next() as f64 / (1u64 << 53) as f64
        }
        /// An integer in `lo..=hi`.
        fn range(&mut self, lo: u64, hi: u64) -> u64 {
            lo + self.next() % (hi - lo + 1)
        }
    }

    /// One step of a run: a sample of every field, or a month's close.
    #[derive(Clone)]
    enum Event {
        Add(Vec<Vec<f64>>),
        Close(usize),
    }

    fn apply(n: &mut MonthlyNormals, events: &[Event]) {
        for e in events {
            match e {
                Event::Add(s) => {
                    let refs: Vec<&[f64]> = s.iter().map(|v| v.as_slice()).collect();
                    n.add(&refs);
                }
                Event::Close(m) => n.close_month(*m),
            }
        }
    }

    /// A synthetic series of `months` months starting at `first_month`, with a
    /// pseudo-random number of samples per month (1 to 5) and pseudo-random
    /// values, then `tail` samples left open.
    fn series(
        fields: usize,
        cells: usize,
        first_month: usize,
        months: usize,
        tail: usize,
        seed: u64,
    ) -> Vec<Event> {
        let mut rng = Lcg(seed);
        let sample = |rng: &mut Lcg| {
            Event::Add(
                (0..fields)
                    .map(|_| (0..cells).map(|_| 250.0 + 60.0 * rng.unit()).collect())
                    .collect(),
            )
        };
        let mut out = Vec::new();
        for k in 0..months {
            for _ in 0..rng.range(1, 5) {
                out.push(sample(&mut rng));
            }
            out.push(Event::Close((first_month + k) % MONTHS));
        }
        for _ in 0..tail {
            out.push(sample(&mut rng));
        }
        out
    }

    fn lookup<'a>(saved: &'a [(String, Vec<f64>)]) -> impl Fn(&str) -> Option<&'a [f64]> + 'a {
        move |name| {
            saved
                .iter()
                .find(|(n, _)| n == name)
                .map(|(_, v)| v.as_slice())
        }
    }

    fn bits(v: &[f64]) -> Vec<u64> {
        v.iter().map(|x| x.to_bits()).collect()
    }

    fn save_bits(n: &MonthlyNormals) -> Vec<(String, Vec<u64>)> {
        n.save().into_iter().map(|(k, v)| (k, bits(&v))).collect()
    }

    /// Every normal of every field, as bits (`None` where a month holds none).
    fn all_normals(n: &MonthlyNormals) -> Vec<Option<Vec<u64>>> {
        let mut out = Vec::new();
        for f in 0..n.fields().len() {
            for m in 0..MONTHS {
                out.push(n.normal(f, m).map(|v| bits(&v)));
            }
        }
        out
    }

    // --- Known answers ---

    #[test]
    fn constant_samples_give_the_constant() {
        let mut n = MonthlyNormals::new(&["t", "p"], 3, 2);
        for _year in 0..3 {
            for m in 0..MONTHS {
                for _ in 0..4 {
                    n.add(&[&[287.15; 3], &[0.1; 3]]);
                }
                n.close_month(m);
            }
        }
        for m in 0..MONTHS {
            assert_eq!(n.normal(0, m).unwrap(), vec![287.15; 3]);
            assert_eq!(n.normal(1, m).unwrap(), vec![0.1; 3]);
        }
        let all = n.normals(0).unwrap();
        assert_eq!(all.len(), MONTHS);
        assert!(all.iter().all(|v| v == &vec![287.15; 3]));
    }

    /// The value of sample `k` in month `m` of year `y` at cell `i`.
    fn known(m: usize, y: usize, i: usize, k: usize) -> f64 {
        10.0 * m as f64 + 0.37 * (y * y) as f64 + 1.1 * i as f64 + 0.1 * k as f64
    }

    /// Samples per month in the known series.
    fn known_samples(m: usize) -> usize {
        1 + m % 4
    }

    fn feed_known_year(n: &mut MonthlyNormals, y: usize, cells: usize) {
        for m in 0..MONTHS {
            for k in 0..known_samples(m) {
                let v: Vec<f64> = (0..cells).map(|i| known(m, y, i, k)).collect();
                n.add(&[&v]);
            }
            n.close_month(m);
        }
    }

    #[test]
    fn known_series_gives_the_mean_of_the_last_years() {
        let (cells, window) = (4, 3);
        let mut n = MonthlyNormals::new(&["x"], cells, window);
        for years_fed in 1..=window + 2 {
            feed_known_year(&mut n, years_fed - 1, cells);
            let held = years_fed.min(window);
            let first = years_fed - held;
            for m in 0..MONTHS {
                assert_eq!(n.years(m), held);
                let got = n.normal(0, m).unwrap();
                let s = known_samples(m);
                for (i, g) in got.iter().enumerate() {
                    // Hand-summed, oldest year to newest.
                    let mut total = 0.0;
                    for y in first..years_fed {
                        let mut sum = 0.0;
                        for k in 0..s {
                            sum += known(m, y, i, k);
                        }
                        total += sum / s as f64;
                    }
                    let hand = total / held as f64;
                    assert_eq!(g.to_bits(), hand.to_bits(), "month {m} cell {i}");
                    // Analytic, to round-off.
                    let mean_y2 =
                        (first..years_fed).map(|y| (y * y) as f64).sum::<f64>() / held as f64;
                    let exact = 10.0 * m as f64
                        + 0.37 * mean_y2
                        + 1.1 * i as f64
                        + 0.1 * (s - 1) as f64 / 2.0;
                    assert!((g - exact).abs() <= 1e-12 * exact.abs().max(1.0));
                }
            }
        }
        // After window + 2 years the first two have no influence.
        let mut last = MonthlyNormals::new(&["x"], cells, window);
        for y in 2..window + 2 {
            feed_known_year(&mut last, y, cells);
        }
        assert_eq!(all_normals(&n), all_normals(&last));
    }

    #[test]
    fn each_month_is_the_mean_of_its_own_samples() {
        let mut n = MonthlyNormals::new(&["x"], 2, 1);
        for m in 0..MONTHS {
            for k in 0..=m {
                n.add(&[&[k as f64, 2.0 * k as f64]]);
            }
            n.close_month(m);
        }
        for m in 0..MONTHS {
            let half = m as f64 / 2.0;
            assert_eq!(n.normal(0, m).unwrap(), vec![half, 2.0 * half]);
        }
    }

    #[test]
    fn empty_closes_and_incomplete_years() {
        let mut n = MonthlyNormals::new(&["x"], 2, 2);
        let fresh = save_bits(&n);
        n.close_month(3);
        assert_eq!(save_bits(&n), fresh);
        for m in 0..MONTHS {
            assert_eq!(n.normal(0, m), None);
            assert_eq!(n.years(m), 0);
        }
        assert!(!n.is_complete());
        assert_eq!(n.normals(0), None);
        for m in 0..MONTHS {
            n.add(&[&[m as f64, 1.0]]);
            n.close_month(m);
            // A second close with no samples changes nothing.
            let before = save_bits(&n);
            n.close_month(m);
            assert_eq!(save_bits(&n), before);
            assert_eq!(n.years(m), 1);
            assert!(n.normal(0, m).is_some());
            assert_eq!(n.is_complete(), m == MONTHS - 1);
            assert_eq!(n.normals(0).is_some(), m == MONTHS - 1);
            assert_eq!(n.is_complete(), (0..MONTHS).all(|k| n.years(k) >= 1));
        }
    }

    #[test]
    fn months_may_start_anywhere_in_the_year() {
        let mut n = MonthlyNormals::new(&["x"], 1, 3);
        // Months 7..11, then a full year, then months 0..3.
        let order: Vec<usize> = (7..MONTHS).chain(0..MONTHS).chain(0..4).collect();
        for (k, &m) in order.iter().enumerate() {
            n.add(&[&[k as f64]]);
            n.close_month(m);
        }
        for m in 0..MONTHS {
            let expect = order.iter().filter(|&&o| o == m).count();
            assert_eq!(n.years(m), expect, "month {m}");
            let values: Vec<f64> = order
                .iter()
                .enumerate()
                .filter(|&(_, &o)| o == m)
                .map(|(k, _)| k as f64)
                .collect();
            let mean = values.iter().sum::<f64>() / values.len() as f64;
            assert_eq!(n.normal(0, m).unwrap(), vec![mean]);
        }
        assert!(n.is_complete());
    }

    // --- Invariants ---

    #[test]
    fn split_anywhere_is_exact() {
        let (fields, cells, window) = (2, 5, 2);
        let names = ["t", "p"];
        let events = series(fields, cells, 0, 3 * MONTHS, 0, 0x5eed);
        let mut whole = MonthlyNormals::new(&names, cells, window);
        apply(&mut whole, &events);
        assert!(whole.is_complete());
        let whole_normals = all_normals(&whole);
        let whole_save = save_bits(&whole);
        for split in 0..=events.len() {
            let mut first = MonthlyNormals::new(&names, cells, window);
            apply(&mut first, &events[..split]);
            let saved = first.save();
            let mut second = MonthlyNormals::new(&names, cells, window);
            assert_eq!(second.load(lookup(&saved)), Ok(Restored::Exact));
            assert_eq!(save_bits(&second), save_bits(&first), "split {split}");
            apply(&mut second, &events[split..]);
            assert_eq!(all_normals(&second), whole_normals, "split {split}");
            assert_eq!(save_bits(&second), whole_save, "split {split}");
        }
    }

    #[test]
    fn load_from_nothing_is_empty_and_untouched() {
        let mut n = MonthlyNormals::new(&["x"], 3, 2);
        apply(&mut n, &series(1, 3, 0, 15, 2, 7));
        let before = save_bits(&n);
        assert_eq!(n.load(|_| None), Ok(Restored::Empty));
        assert_eq!(save_bits(&n), before);
    }

    /// The series of the window tests: years 0..4 and months 0..6 of year 4,
    /// then three open samples; values a function of (year, month, sample).
    fn window_events(from_year: usize, from_month: usize) -> Vec<Event> {
        let cells = 3;
        let mut out = Vec::new();
        let push = |y: usize, m: usize, k: usize, out: &mut Vec<Event>| {
            out.push(Event::Add(vec![
                (0..cells).map(|i| known(m, y, i, k)).collect(),
                (0..cells).map(|i| -known(m, y, i, k) * 0.3).collect(),
            ]));
        };
        for y in 0..5 {
            for m in 0..MONTHS {
                if y == 4 && m == 6 {
                    break;
                }
                if (y, m) < (from_year, from_month) {
                    continue;
                }
                for k in 0..known_samples(m) {
                    push(y, m, k, &mut out);
                }
                out.push(Event::Close(m));
            }
        }
        for k in 0..3 {
            push(4, 6, k, &mut out);
        }
        out
    }

    #[test]
    fn load_into_another_window_keeps_the_newest_years() {
        let names = ["a", "b"];
        let mut src = MonthlyNormals::new(&names, 3, 3);
        apply(&mut src, &window_events(0, 0));
        let saved = src.save();

        // Smaller: months 6..11 hold years 2, 3; months 0..5 hold years 3, 4.
        let mut smaller = MonthlyNormals::new(&names, 3, 2);
        let r = smaller.load(lookup(&saved)).unwrap();
        let Restored::Adapted(text) = r else {
            panic!("expected Adapted, got {r:?}");
        };
        assert!(text.contains('3') && text.contains('2'), "{text}");
        let mut reference = MonthlyNormals::new(&names, 3, 2);
        apply(&mut reference, &window_events(2, 6));
        assert_eq!(save_bits(&smaller), save_bits(&reference));

        // Larger: everything the source held, years 1..3 and 2..4.
        let mut larger = MonthlyNormals::new(&names, 3, 5);
        let r = larger.load(lookup(&saved)).unwrap();
        let Restored::Adapted(text) = r else {
            panic!("expected Adapted, got {r:?}");
        };
        assert!(text.contains('3') && text.contains('5'), "{text}");
        let mut reference = MonthlyNormals::new(&names, 3, 5);
        apply(&mut reference, &window_events(1, 6));
        assert_eq!(save_bits(&larger), save_bits(&reference));
    }

    #[test]
    fn load_with_a_missing_field_starts_empty() {
        let mut src = MonthlyNormals::new(&["a", "b"], 3, 2);
        apply(&mut src, &series(2, 3, 0, 14, 1, 11));
        let saved = src.save();
        let mut dst = MonthlyNormals::new(&["a", "b", "c"], 3, 2);
        apply(&mut dst, &series(3, 3, 0, 5, 2, 12));
        let r = dst.load(lookup(&saved)).unwrap();
        let Restored::Adapted(text) = r else {
            panic!("expected Adapted, got {r:?}");
        };
        assert!(text.contains("field(s) c"), "{text}");
        let fresh = MonthlyNormals::new(&["a", "b", "c"], 3, 2);
        assert_eq!(save_bits(&dst), save_bits(&fresh));
    }

    #[test]
    fn load_with_an_extra_field_restores_this_runs_fields() {
        let events = series(3, 3, 0, 14, 1, 13);
        let mut src = MonthlyNormals::new(&["a", "b", "c"], 3, 2);
        apply(&mut src, &events);
        let saved = src.save();
        let mut dst = MonthlyNormals::new(&["c", "a"], 3, 2);
        assert!(matches!(dst.load(lookup(&saved)), Ok(Restored::Adapted(_))));
        assert_eq!(dst.open_samples(), src.open_samples());
        for m in 0..MONTHS {
            assert_eq!(dst.years(m), src.years(m));
            assert_eq!(dst.normal(0, m), src.normal(2, m));
            assert_eq!(dst.normal(1, m), src.normal(0, m));
        }
    }

    #[test]
    fn load_rejects_bad_files_and_leaves_the_state() {
        let mut src = MonthlyNormals::new(&["a"], 3, 2);
        apply(&mut src, &series(1, 3, 0, 14, 1, 17));
        let saved = src.save();
        let mut dst = MonthlyNormals::new(&["a"], 3, 2);
        apply(&mut dst, &series(1, 3, 0, 4, 2, 18));
        let before = save_bits(&dst);

        // Wrong cells.
        let mut other = MonthlyNormals::new(&["a"], 4, 2);
        let e = other.load(lookup(&saved)).unwrap_err();
        assert!(e.contains("climatology.meta"), "{e}");

        // Wrong version.
        let mut bad = saved.clone();
        bad[0].1[0] = 2.0;
        let e = dst.load(lookup(&bad)).unwrap_err();
        assert!(e.contains("climatology.meta"), "{e}");
        assert_eq!(save_bits(&dst), before);

        // Malformed meta.
        let mut bad = saved.clone();
        bad[0].1.pop();
        let e = dst.load(lookup(&bad)).unwrap_err();
        assert!(e.contains("climatology.meta"), "{e}");
        let mut bad = saved.clone();
        bad[0].1[5] = 3.0; // more years than the window
        assert!(dst.load(lookup(&bad)).is_err());
        assert_eq!(save_bits(&dst), before);

        // Wrong lengths.
        for name in ["climatology.a.open", "climatology.a.years"] {
            let mut bad = saved.clone();
            bad.iter_mut().find(|(n, _)| n == name).unwrap().1.pop();
            let e = dst.load(lookup(&bad)).unwrap_err();
            assert!(e.contains(name), "{e}");
            assert_eq!(save_bits(&dst), before);
        }

        // One array of a field without the other.
        let bad: Vec<_> = saved
            .iter()
            .filter(|(n, _)| n != "climatology.a.years")
            .cloned()
            .collect();
        let e = dst.load(lookup(&bad)).unwrap_err();
        assert!(e.contains("climatology.a.years"), "{e}");
        assert_eq!(save_bits(&dst), before);
    }

    #[test]
    fn permuting_cells_permutes_normals() {
        let cells = 7;
        let perm = [3usize, 6, 0, 5, 1, 4, 2];
        let events = series(2, cells, 4, 30, 2, 23);
        let permuted: Vec<Event> = events
            .iter()
            .map(|e| match e {
                Event::Add(s) => Event::Add(
                    s.iter()
                        .map(|v| perm.iter().map(|&p| v[p]).collect())
                        .collect(),
                ),
                Event::Close(m) => Event::Close(*m),
            })
            .collect();
        let mut a = MonthlyNormals::new(&["t", "p"], cells, 2);
        let mut b = MonthlyNormals::new(&["t", "p"], cells, 2);
        apply(&mut a, &events);
        apply(&mut b, &permuted);
        for f in 0..2 {
            for m in 0..MONTHS {
                let na = a.normal(f, m).unwrap();
                let nb = b.normal(f, m).unwrap();
                for (i, &p) in perm.iter().enumerate() {
                    assert_eq!(nb[i].to_bits(), na[p].to_bits());
                }
            }
        }
    }

    #[test]
    fn clear_gives_a_new_instance() {
        let mut n = MonthlyNormals::new(&["t", "p"], 4, 3);
        apply(&mut n, &series(2, 4, 5, 40, 3, 29));
        n.clear();
        let fresh = MonthlyNormals::new(&["t", "p"], 4, 3);
        assert_eq!(save_bits(&n), save_bits(&fresh));
        assert_eq!(n.open_samples(), 0);
        assert!(!n.is_complete());
    }

    // --- Programming errors ---

    #[test]
    #[should_panic]
    fn zero_window_panics() {
        MonthlyNormals::new(&["x"], 1, 0);
    }

    #[test]
    #[should_panic]
    fn duplicate_field_panics() {
        MonthlyNormals::new(&["x", "x"], 1, 1);
    }

    #[test]
    #[should_panic]
    fn wrong_field_count_panics() {
        MonthlyNormals::new(&["x", "y"], 1, 1).add(&[&[1.0]]);
    }

    #[test]
    #[should_panic]
    fn wrong_cell_count_panics() {
        MonthlyNormals::new(&["x"], 2, 1).add(&[&[1.0]]);
    }

    #[test]
    #[should_panic]
    fn month_twelve_panics() {
        MonthlyNormals::new(&["x"], 1, 1).close_month(12);
    }

    #[test]
    #[should_panic]
    fn field_out_of_range_panics() {
        let _ = MonthlyNormals::new(&["x"], 1, 1).normal(1, 0);
    }
}
