//! The inversion watch of `fms-climate run` (docs/climate/OBSERVATIONS.md
//! O-56, O-58): every step, how far the bottom layer's potential
//! temperature falls below the layer above's, the step-to-step sawtooth of
//! the bottom layer in the columns where it falls furthest, and the most
//! top-heavy pair of layers above. Written as `inversions.csv` and a block
//! of the summary; not saved in restart files, so it covers one run's steps.

use std::fmt::Write as _;
use std::path::Path;

use fms_atmos::LayeredState;
use fms_grid::coords::to_lat_lon;
use glam::DVec3;

use crate::coord_label;

/// The jump in potential temperature across the lowest interface (K) beyond
/// which the one-column arithmetic of the step grows (O-56).
pub const JUMP_LIMIT: f64 = 63.0;
/// The jump (K) from which a column's sawtooth is watched.
pub const SAWTOOTH_JUMP: f64 = 58.0;

/// A largest value, and the cell and step it came at.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Extreme {
    value: f64,
    cell: usize,
    step: u64,
}

/// Keeps `value` in `slot` if it is larger than the one there (a NaN never
/// is).
fn offer(slot: &mut Option<Extreme>, value: f64, cell: usize, step: u64) {
    if value > slot.map_or(f64::NEG_INFINITY, |e| e.value) {
        *slot = Some(Extreme { value, cell, step });
    }
}

/// The watch's running record over the steps it has seen.
pub struct InversionWatch {
    /// The bottom layer's θ one and two steps back, per cell (K).
    last: Vec<f64>,
    before: Vec<f64>,
    /// Steps seen.
    steps: u64,
    /// The largest jump `θ_{L−1} − θ_L` across the lowest interface.
    jump: Option<Extreme>,
    /// Cell-steps with a jump over [`JUMP_LIMIT`], the cells that ever had
    /// one, and the most at one step with that step.
    over: u64,
    ever_over: Vec<bool>,
    cells_over: usize,
    most_over: (usize, u64),
    /// The largest `|θ_L(n) − 2θ_L(n−1) + θ_L(n−2)| / 4` where the jump is
    /// over [`SAWTOOTH_JUMP`].
    sawtooth: Option<Extreme>,
    /// The largest `θ_{k+1} − θ_k > 0` above the lowest interface, with the
    /// upper layer `k` of the pair.
    top_heavy: Option<(Extreme, usize)>,
}

impl InversionWatch {
    /// A watch over `cells` cells that has seen no step.
    pub fn new(cells: usize) -> Self {
        Self {
            last: vec![0.0; cells],
            before: vec![0.0; cells],
            steps: 0,
            jump: None,
            over: 0,
            ever_over: vec![false; cells],
            cells_over: 0,
            most_over: (0, 0),
            sawtooth: None,
            top_heavy: None,
        }
    }

    /// Takes in `state`, the state after step `step`: one pass over the
    /// cells, on this thread. The sawtooth needs two steps before it.
    // Layers and cells index several arrays together.
    #[allow(clippy::needless_range_loop)]
    pub fn update(&mut self, state: &LayeredState, step: u64) {
        let lowest = state.layers() - 1;
        let mut over_now = 0;
        let mut top_heavy = self.top_heavy;
        for i in 0..state.ps.len() {
            let ps = state.ps[i];
            let theta = |k: usize| state.theta_ps[k][i] / ps;
            let bottom = theta(lowest);
            let jump = theta(lowest - 1) - bottom;
            offer(&mut self.jump, jump, i, step);
            if jump > JUMP_LIMIT {
                over_now += 1;
                if !self.ever_over[i] {
                    self.ever_over[i] = true;
                    self.cells_over += 1;
                }
            }
            if self.steps >= 2 && jump > SAWTOOTH_JUMP {
                let sawtooth = (bottom - 2.0 * self.last[i] + self.before[i]).abs() / 4.0;
                offer(&mut self.sawtooth, sawtooth, i, step);
            }
            self.before[i] = self.last[i];
            self.last[i] = bottom;
            for k in 0..lowest - 1 {
                let excess = theta(k + 1) - theta(k);
                if excess > 0.0 && excess > top_heavy.map_or(0.0, |(e, _)| e.value) {
                    top_heavy = Some((
                        Extreme {
                            value: excess,
                            cell: i,
                            step,
                        },
                        k,
                    ));
                }
            }
        }
        self.top_heavy = top_heavy;
        self.over += over_now as u64;
        if over_now > self.most_over.0 {
            self.most_over = (over_now, step);
        }
        self.steps += 1;
    }

    /// The watch's measures as `measure,value` rows, with the cells'
    /// places from `centers` and days from the step `dt` (s) and the solar
    /// `day` (s); a measure nothing set is left empty.
    pub fn csv(&self, centers: &[DVec3], dt: f64, day: f64) -> String {
        let mut csv = String::from("measure,value\n");
        let mut row = |name: &str, value: Option<f64>| {
            let _ = match value {
                Some(v) => writeln!(csv, "{name},{v}"),
                None => writeln!(csv, "{name},"),
            };
        };
        row("steps_watched", Some(self.steps as f64));
        row("jump_limit_k", Some(JUMP_LIMIT));
        row("sawtooth_jump_k", Some(SAWTOOTH_JUMP));
        let mut extreme = |name: &str, e: Option<Extreme>| {
            let place = e.map(|e| to_lat_lon(centers[e.cell]));
            row(&format!("{name}_k"), e.map(|e| e.value));
            row(&format!("{name}_cell"), e.map(|e| e.cell as f64));
            row(
                &format!("{name}_latitude_deg"),
                place.map(|p| p.0.to_degrees()),
            );
            row(
                &format!("{name}_longitude_deg"),
                place.map(|p| p.1.to_degrees()),
            );
            row(&format!("{name}_step"), e.map(|e| e.step as f64));
            row(&format!("{name}_day"), e.map(|e| e.step as f64 * dt / day));
        };
        extreme("largest_jump", self.jump);
        extreme("largest_sawtooth", self.sawtooth);
        extreme("largest_top_heavy", self.top_heavy.map(|(e, _)| e));
        row(
            "largest_top_heavy_upper_layer",
            self.top_heavy.map(|(_, k)| k as f64),
        );
        row("cell_steps_over_limit", Some(self.over as f64));
        row("cells_ever_over_limit", Some(self.cells_over as f64));
        row(
            "most_cells_over_limit_at_once",
            Some(self.most_over.0 as f64),
        );
        row(
            "most_cells_over_limit_step",
            (self.most_over.0 > 0).then_some(self.most_over.1 as f64),
        );
        csv
    }

    /// Writes [`csv`](Self::csv) to `dir/inversions.csv`.
    pub fn write(&self, dir: &Path, centers: &[DVec3], dt: f64, day: f64) -> Result<(), String> {
        let path = dir.join("inversions.csv");
        std::fs::write(&path, self.csv(centers, dt, day))
            .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        println!("inversion watch -> {}", path.display());
        Ok(())
    }

    /// The summary's block.
    pub fn summary(&self, centers: &[DVec3], dt: f64, day: f64) -> String {
        let at = |e: Extreme| {
            let (lat, lon) = to_lat_lon(centers[e.cell]);
            format!(
                "at {} (cell {}) on step {} (day {:.2})",
                coord_label(lat.to_degrees(), lon.to_degrees(), " "),
                e.cell,
                e.step,
                e.step as f64 * dt / day
            )
        };
        let mut out = format!(
            "\nInversion watch, every step of this run ({} steps; not saved in restart files):\n",
            self.steps
        );
        match self.jump {
            Some(e) => {
                let over = if self.over == 0 {
                    format!("The jump never passed {JUMP_LIMIT} K.")
                } else {
                    format!(
                        "The jump passed {JUMP_LIMIT} K in {} cell-steps, in {} cells at some \
                         time and at most {} at once (step {}).",
                        self.over, self.cells_over, self.most_over.0, self.most_over.1
                    )
                };
                let _ = writeln!(
                    out,
                    "  The bottom layer's potential temperature fell furthest below the layer \
                     above's by {:.2} K, {}. {over}",
                    e.value,
                    at(e),
                );
            }
            None => out.push_str("  No step was watched.\n"),
        }
        match self.sawtooth {
            Some(e) => {
                let _ = writeln!(
                    out,
                    "  The bottom layer's largest sawtooth (|θ(n) − 2θ(n−1) + θ(n−2)| / 4) where \
                     the jump was over {SAWTOOTH_JUMP} K: {:.3} K, {}.",
                    e.value,
                    at(e)
                );
            }
            None => {
                let _ = writeln!(
                    out,
                    "  No jump passed {SAWTOOTH_JUMP} K, so no sawtooth was measured."
                );
            }
        }
        match self.top_heavy {
            Some((e, k)) => {
                let _ = writeln!(
                    out,
                    "  The most top-heavy pair of layers above the lowest interface: layer {} \
                     (counting from 0 at the top) warmer in potential temperature than layer {k} \
                     by {:.2} K, {}.",
                    k + 1,
                    e.value,
                    at(e)
                );
            }
            None => out.push_str("  No pair of layers above the lowest interface was top-heavy.\n"),
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A state on three layers with these potential temperatures (K) per
    /// cell, at rest under 1000 hPa.
    fn state(theta: [Vec<f64>; 3]) -> LayeredState {
        let ps = vec![1.0e5; theta[0].len()];
        LayeredState::new(ps, vec![vec![0.0; 1]; 3], theta.to_vec())
    }

    #[test]
    fn the_watch_finds_the_jumps_the_sawtooth_and_the_top_heavy_pairs() {
        let mut watch = InversionWatch::new(3);
        // Cell 1 jumps 70 K, cell 2 60 K (watched for the sawtooth only), and
        // cell 0 has its middle layer 5 K warmer than its top.
        let bottom = [
            [250.0, 230.0, 240.0],
            [250.0, 231.0, 240.0],
            [250.0, 229.0, 240.0],
        ];
        for (step, b) in bottom.iter().enumerate() {
            watch.update(
                &state([
                    vec![300.0, 310.0, 310.0],
                    vec![305.0, 300.0, 300.0],
                    b.to_vec(),
                ]),
                10 + step as u64,
            );
        }
        let jump = watch.jump.unwrap();
        assert_eq!((jump.cell, jump.step), (1, 12));
        assert!((jump.value - 71.0).abs() < 1e-9);
        assert_eq!(
            (watch.over, watch.cells_over, watch.most_over),
            (3, 1, (1, 10))
        );
        // Only the third step has two before it: cell 1's 229 − 2·231 + 230.
        let sawtooth = watch.sawtooth.unwrap();
        assert_eq!((sawtooth.cell, sawtooth.step), (1, 12));
        assert!((sawtooth.value - 0.75).abs() < 1e-9);
        let (top_heavy, layer) = watch.top_heavy.unwrap();
        assert_eq!((top_heavy.cell, top_heavy.step, layer), (0, 10, 0));
        assert!((top_heavy.value - 5.0).abs() < 1e-9);
    }
}
