//! the in-loop settle detector the case file can ask for.
//!
//! an engine march answers "has the flow settled?" with a statistical
//! question about one observable's recent history, and this module owns
//! both halves of that answer:
//!
//! - the OBSERVABLE: the mass flow through the sonic station, the place
//!   where the flux mach crosses one. it is read from the replicated
//!   full state alone, in the same column-pooled form the offline
//!   chamber records use (`cases/chamber-throat/chamber_fields.py`), so
//!   every rank holding identical state computes identical samples. no
//!   collective feeds it and no rank-local fragment does: the verdict is
//!   a pure function of the replicated state, which is what lets every
//!   rank reach the same stop step under the induction contract.
//!
//! - the JUDGE: the bracket's stationarity rule
//!   (`cases/engine-wall-bracket/stationarity.py`), ported as the RULE
//!   and not its threshold values. a window qualifies when it carries
//!   at least the minimum sample count, when the drift's bias on the
//!   window's mean does not exceed the noise around that mean, and -
//!   when the case supplies a slope tolerance - when the fitted slope
//!   does not stand further than that tolerance from flat. the effective
//!   sample count goes through Bartlett's independence test and the
//!   slope's standard error through the lag-one autocorrelation widening,
//!   exactly as the offline judge does.
//!
//! WHY THE THRESHOLDS LIVE IN THE CASE FILE
//!
//! the bracket's own tolerances were tuned for that campaign; carrying
//! them in as built-in constants would invent acceptance criteria no
//! case asked for. the case supplies `settle_window`, the warm-up
//! exclusion and the optional slope tolerance; the two structural legs
//! (minimum sample count, drift bias against noise) carry no constants
//! of their own beyond the judge's minimum window, without which a
//! handful of noisy points cannot carry a variance or a trend at all.
//!
//! the chamber pressure is deliberately NOT the observable: the offline
//! verdict over the committed records (`cases/settle-verdict/REPORT.md`)
//! rejects it on every window it tried, the sonic mass flow included.
//!
//! # bit neutrality
//!
//! nothing here runs unless the case names the settle keys. the watch
//! is inert while `settle_enabled` is false or `settle_window` is zero,
//! so a march that does not ask for it pays no sample, no judgement and
//! no output, and its bytes are the bytes it always were.

use crate::combustion_march::CombustionState;
use crate::cutcell_axi_geom::AxiCutGeom;
use crate::grid2d::Grid2d;
use crate::state2d::ConservedState2d;
use crate::thermo::{sound_speed, ThermoModel};

/// the smallest window the judge will rule on. one sample cannot carry
/// a variance and two cannot carry a trend, so a shorter window cannot
/// be judged at all; the number is structural, not tuned.
pub const MIN_WINDOW: usize = 6;

/// what the case file asked for, read once from `[time]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SettleSpec {
    /// whether the case runs the detector at all.
    pub enabled: bool,
    /// steps excluded from the verdict before judging starts, the
    /// analogue of the bracket's warm-up.
    pub warmup_steps: u64,
    /// the window length in samples; zero disables the detector.
    pub window: u64,
    /// how many standard errors the fitted slope may stand from zero
    /// before the window counts as trending; `None` looks at the
    /// window only.
    pub slope_tolerance: Option<f64>,
    /// whether a qualified window may end the march.
    pub decision: bool,
}

impl SettleSpec {
    /// the spec a case's `[time]` section carries.
    pub fn from_time(time: &nufor_config::TimeControl) -> Self {
        Self {
            enabled: time.settle_enabled,
            warmup_steps: time.settle_warmup_steps,
            window: time.settle_window,
            slope_tolerance: time.settle_slope_tolerance,
            decision: time.settle_decision,
        }
    }

    /// whether the detector does any work for this case.
    pub fn active(&self) -> bool {
        self.enabled && self.window > 0
    }
}

/// one window's stationarity reading, in the shape the offline judge
/// reports it.
#[derive(Debug, Clone, PartialEq)]
pub struct StationarityReading {
    /// the sample count of the window judged.
    pub n: usize,
    /// the window's mean.
    pub mean: f64,
    /// the scatter about the fit, in the observable's own units.
    pub sigma: f64,
    /// the scatter over the judging scale.
    pub noise_fraction: f64,
    /// the fitted slope over the judging scale.
    pub drift_fraction: f64,
    /// the slope against the scatter.
    pub drift_to_noise: f64,
    /// the slope in standard errors from flat.
    pub slope_sigma: f64,
    /// the residual series' effective sample count.
    pub effective_n: f64,
    /// the mean's standard error at the effective count.
    pub standard_error: f64,
    /// the drift's bias on the window's mean, over the scale.
    pub drift_bias_fraction: f64,
    /// whether the window qualifies.
    pub qualifies: bool,
    /// why it does not, empty when it does.
    pub reason: String,
}

/// the least squares fit of a series against its own index: the slope,
/// the intercept and the residuals about the fit.
fn ols_fit(values: &[f64]) -> (f64, f64, Vec<f64>) {
    let n = values.len();
    let mean_x = (n.saturating_sub(1)) as f64 / 2.0;
    let mean_y: f64 = values.iter().sum::<f64>() / n as f64;
    let sxx: f64 = (0..n).map(|i| (i as f64 - mean_x).powi(2)).sum();
    let sxy: f64 = (0..n)
        .map(|i| (i as f64 - mean_x) * (values[i] - mean_y))
        .sum();
    let slope = sxy / sxx;
    let intercept = mean_y - slope * mean_x;
    let residuals: Vec<f64> = (0..n)
        .map(|i| values[i] - (intercept + slope * i as f64))
        .collect();
    (slope, intercept, residuals)
}

/// the effective sample count of a correlated residual series: Bartlett's
/// independence test against what chance alone would give. the apparent
/// count divided by the accumulated correlation factor; a series of
/// independent samples gives a factor near one, a smoothly drifting
/// series a large one.
pub fn bartlett_neffective(residuals: &[f64]) -> f64 {
    let n = residuals.len();
    if n < 3 {
        return n as f64;
    }
    let mean: f64 = residuals.iter().sum::<f64>() / n as f64;
    let var: f64 = residuals.iter().map(|r| (r - mean).powi(2)).sum::<f64>() / (n - 1) as f64;
    if var <= 0.0 {
        return n as f64;
    }
    let mut factor = 0.0f64;
    for lag in 1..n {
        let cov: f64 = (0..n - lag)
            .map(|i| residuals[i] * residuals[i + lag])
            .sum::<f64>()
            / (n - lag) as f64;
        let rho = cov / var;
        if rho <= 0.0 {
            break;
        }
        factor += (1.0 - lag as f64 / n as f64) * rho;
        if factor > n as f64 {
            factor = n as f64;
            break;
        }
    }
    let factor = factor.max(1.0);
    n as f64 / factor
}

/// the lag-one autocorrelation of a residual series, about its own mean.
fn lag_one_autocorrelation(residuals: &[f64]) -> f64 {
    let count = residuals.len();
    if count < 3 {
        return 0.0;
    }
    let mean: f64 = residuals.iter().sum::<f64>() / count as f64;
    let centred: Vec<f64> = residuals.iter().map(|r| r - mean).collect();
    let denominator: f64 = centred.iter().map(|c| c * c).sum();
    if denominator <= 0.0 {
        return 0.0;
    }
    let numerator: f64 = centred
        .iter()
        .zip(centred.iter().skip(1))
        .map(|(a, b)| a * b)
        .sum();
    numerator / denominator
}

/// the slope's standard error, widened for lag-one correlation: for a
/// first-order autoregressive error the ordinary least squares slope
/// variance inflates by `(1 + rho) / (1 - rho)`. an uncorrelated series
/// leaves the error untouched.
fn autocorrelated_slope_standard_error(residuals: &[f64], raw: f64) -> f64 {
    let rho = lag_one_autocorrelation(residuals);
    if rho >= 0.999 {
        return f64::INFINITY;
    }
    let factor = (1.0 + rho) / (1.0 - rho);
    raw * factor.sqrt()
}

/// judge whether a window of a series has settled: the drift against the
/// noise and the slope's own significance, the bracket's rule with the
/// tolerances the case supplies.
///
/// `slope_tolerance` is the number of standard errors the slope may sit
/// from zero before the window counts as trending; `None` omits that
/// leg and judges the window's drift against its noise alone.
pub fn judge_stationarity(values: &[f64], slope_tolerance: Option<f64>) -> StationarityReading {
    let n = values.len();
    let blank = StationarityReading {
        n,
        mean: f64::NAN,
        sigma: f64::NAN,
        noise_fraction: f64::NAN,
        drift_fraction: f64::NAN,
        drift_to_noise: f64::NAN,
        slope_sigma: f64::NAN,
        effective_n: f64::NAN,
        standard_error: f64::NAN,
        drift_bias_fraction: f64::NAN,
        qualifies: false,
        reason: format!("only {n} samples, below the {MIN_WINDOW} needed"),
    };
    if n < MIN_WINDOW {
        return blank;
    }

    let (slope, _intercept, residuals) = ols_fit(values);
    let mean: f64 = values.iter().sum::<f64>() / n as f64;
    let resid_var: f64 = residuals.iter().map(|r| r * r).sum::<f64>() / (n - 2) as f64;
    let sigma = resid_var.max(0.0).sqrt();

    let effective_n = bartlett_neffective(&residuals);
    let standard_error = sigma / effective_n.sqrt();

    let sx_sum: f64 = (0..n)
        .map(|i| (i as f64 - (n - 1) as f64 / 2.0).powi(2))
        .sum();
    let slope_se_raw = if sx_sum > 0.0 {
        sigma / sx_sum.sqrt()
    } else {
        f64::INFINITY
    };
    let slope_se = autocorrelated_slope_standard_error(&residuals, slope_se_raw);

    // a series with no scatter has no slope uncertainty either: a flat
    // series must read as flat rather than infinitely steep, so a
    // vanished denominator only means infinity when the slope is nonzero.
    let slope_abs = slope.abs();
    let slope_sigma = if slope_se > 0.0 {
        slope_abs / slope_se
    } else if slope_abs <= 0.0 {
        0.0
    } else {
        f64::INFINITY
    };

    // the scale the fractions are measured against: the series' own mean,
    // which suits a level like the sonic mass flow. a mean of zero would
    // divide by nothing, so the unit scale takes its place.
    let scale = if mean.abs() > 0.0 { mean.abs() } else { 1.0 };
    let noise_fraction = sigma / scale;
    let drift_fraction = slope / scale;
    let drift_to_noise = if sigma > 0.0 {
        slope.abs() / sigma
    } else {
        0.0
    };
    // the drift's bias on the window's mean: the level at the window's
    // centre sits half the accumulated drift off the mean.
    let drift_bias_fraction = slope.abs() * (n as f64 / 2.0) / scale;

    let mut reasons: Vec<String> = Vec::new();
    if drift_bias_fraction > noise_fraction {
        reasons.push(format!(
            "the drift biases the mean by {:.3}%, more than the {:.3}% noise around it",
            drift_bias_fraction * 100.0,
            noise_fraction * 100.0
        ));
    }
    if let Some(tol) = slope_tolerance {
        if slope_sigma > tol {
            reasons.push(format!(
                "the trend stands {:.1} standard errors from flat (tolerance {:.1})",
                slope_sigma, tol
            ));
        }
    }

    StationarityReading {
        n,
        mean,
        sigma,
        noise_fraction,
        drift_fraction,
        drift_to_noise,
        slope_sigma,
        effective_n,
        standard_error,
        drift_bias_fraction,
        qualifies: reasons.is_empty(),
        reason: reasons.join("; "),
    }
}

/// the march-side state of the detector: the warm-up exclusion, the
/// window buffer, the latched verdict and the latest reading for the
/// report. inert while the spec is inactive.
#[derive(Debug, Clone)]
pub struct SettleWatch {
    spec: SettleSpec,
    /// the recent samples, oldest first, trimmed to the window. the
    /// window is a handful of samples at most, so the trim is a plain
    /// front-remove rather than a ring buffer.
    samples: Vec<f64>,
    /// whether a qualified window with the residual screen passed has
    /// been seen. latched: a qualified window does not un-qualify.
    fired: bool,
    /// the step the latch first tripped on.
    fire_step: Option<usize>,
    /// the latest reading, for the run's summary line.
    last: Option<StationarityReading>,
}

impl SettleWatch {
    /// a watch for the case's spec.
    pub fn new(spec: SettleSpec) -> Self {
        Self {
            spec,
            samples: Vec::new(),
            fired: false,
            fire_step: None,
            last: None,
        }
    }

    /// whether the detector does any work for this case.
    pub fn active(&self) -> bool {
        self.spec.active()
    }

    /// the warm-up exclusion the case set.
    pub fn warmup_steps(&self) -> u64 {
        self.spec.warmup_steps
    }

    /// whether a qualified window may end the march.
    pub fn decides(&self) -> bool {
        self.spec.decision
    }

    /// the step the latch tripped on, when it tripped.
    pub fn fire_step(&self) -> Option<usize> {
        self.fire_step
    }

    /// take one post-step sample. samples at or before the warm-up are
    /// excluded; non-finite samples (a state the closure cannot read)
    /// are skipped rather than poisoning the window. the verdict latches
    /// only when the window qualifies AND the residual screen passed.
    pub fn observe(&mut self, step: usize, sample: Option<f64>, residual_ok: bool) {
        if !self.active() {
            return;
        }
        // the warm-up exclusion: nothing at or before step W enters the
        // window, the analogue of the bracket's warm-up.
        if (step as u64) <= self.spec.warmup_steps {
            return;
        }
        let Some(value) = sample.filter(|v| v.is_finite()) else {
            return;
        };
        self.samples.push(value);
        while self.samples.len() > self.spec.window as usize {
            self.samples.remove(0);
        }
        if self.samples.len() == self.spec.window as usize {
            let reading = judge_stationarity(&self.samples, self.spec.slope_tolerance);
            self.last = Some(reading.clone());
            if reading.qualifies && residual_ok && !self.fired {
                self.fired = true;
                self.fire_step = Some(step);
            }
        }
    }

    /// whether the march should stop for the settle verdict.
    pub fn should_break(&self) -> bool {
        self.spec.decision && self.fired
    }

    /// the summary line the run reports, empty when the detector is off.
    pub fn summary(&self) -> String {
        if !self.spec.active() {
            return String::new();
        }
        let tol = match self.spec.slope_tolerance {
            Some(t) => format!("{t:.1} sigma"),
            None => "window only".to_owned(),
        };
        if self.fired {
            let verdict = if self.spec.decision {
                "qualified window, march stopped"
            } else {
                "qualified window (report only)"
            };
            return format!(
                "\nsettle: {verdict} at step {} (window {}, warmup {}, tolerance {})",
                self.fire_step.unwrap_or(0),
                self.spec.window,
                self.spec.warmup_steps,
                tol
            );
        }
        let why = match &self.last {
            Some(r) if !r.reason.is_empty() => r.reason.clone(),
            Some(_) => "the window has not filled since the warm-up".to_owned(),
            None => format!(
                "no sample yet (window {}, warmup {})",
                self.spec.window, self.spec.warmup_steps
            ),
        };
        format!(
            "\nsettle: not qualified (window {}, warmup {}, tolerance {}): {why}",
            self.spec.window, self.spec.warmup_steps, tol
        )
    }
}

/// the mass flow through the sonic station: the place where the flux
/// mach - the mass-flux-weighted mean mach of a column - crosses one,
/// interpolated between the two straddling columns. the mixed mach
/// cannot mark the crossing: a cell that mixes streams swings it by
/// tenths between neighbouring columns, and the crossing lands on a
/// different column on every grid.
///
/// the column pooling mirrors the offline chamber records: each fluid
/// cell contributes its annular area times its axial mass flux, the
/// annulus swept about the axis from the radial faces. on the cut lane
/// the cell's open volume fraction replaces the solid mask; on the
/// staircase lanes a cell whose centre lies inside the body (the same
/// convention the solid mask uses) contributes nothing.
///
/// returns `None` when the flow never crosses mach one over the sampled
/// span, when the column pooling carries no positive mass flux to weigh,
/// or when the closure cannot read a cell: a missing observable is a
/// missing sample, never a guess.
pub fn sonic_station_mass_flow(
    g: &Grid2d,
    st: &ConservedState2d,
    model: ThermoModel,
    comb: Option<&CombustionState>,
    cut: Option<&AxiCutGeom>,
    solid: Option<&[bool]>,
) -> Option<f64> {
    let nx = g.nx;
    let ny = g.ny;
    if nx < 2 || st.rho.len() != nx * ny {
        return None;
    }
    let Ok((u, v, et)) = crate::state2d::cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e) else {
        return None;
    };
    // the sound speed field: the chemistry closure reads the per-cell
    // composition, everything else routes through the case's model.
    let a: Vec<f64> = match comb {
        Some(cs) => {
            let lane = cs.lane;
            let mut y_buf = Vec::with_capacity(cs.n_species());
            (0..nx * ny)
                .map(|k| {
                    // the same internal-energy floor the combustion
                    // snapshot writer applies before reading the closure.
                    let e_int = (et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k])).max(1.0);
                    cs.cell_into(k, &mut y_buf);
                    lane.sound_speed_at(st.rho[k], e_int, &y_buf)
                })
                .collect()
        }
        None => sound_speed(model, &st.rho, &et, &u, &v).ok()?,
    };
    if a.iter().any(|x| !x.is_finite() || *x <= 0.0) {
        return None;
    }

    // the per-column pooling: flux weight, weighted mach numerator and
    // signed mass flow, each over the column's fluid cells.
    let mut flux_weight = vec![0.0f64; nx];
    let mut flux_num = vec![0.0f64; nx];
    let mut col_mdot = vec![0.0f64; nx];
    for i in 0..nx {
        for j in 0..ny {
            let k = j * nx + i;
            let fluid = match (cut, solid) {
                (Some(cut_geom), _) => cut_geom.vol[k] > 0.0,
                (None, Some(mask)) => !mask[k],
                (None, None) => true,
            };
            if !fluid {
                continue;
            }
            let rm = g.faces_y[j];
            let rp = g.faces_y[j + 1];
            let annulus = std::f64::consts::PI * (rp * rp - rm * rm);
            let area = match cut {
                Some(cut_geom) => annulus * cut_geom.vol[k],
                None => annulus,
            };
            let mach = (u[k] * u[k] + v[k] * v[k]).sqrt() / a[k].max(1.0e-12);
            let mach = mach.max(1.0e-9);
            let w = st.rho[k] * u[k] * area;
            flux_weight[i] += w;
            flux_num[i] += w * mach;
            col_mdot[i] += w;
        }
    }

    // the flux mach per column: the mass flux's own mach, zero when the
    // column carries no positive flux to weigh.
    let flux_mach: Vec<f64> = (0..nx)
        .map(|i| {
            if flux_weight[i] > 0.0 {
                flux_num[i] / flux_weight[i]
            } else {
                0.0
            }
        })
        .collect();

    // the first crossing over the whole sampled span, searched left to
    // right: the converging section accelerates through mach one, and
    // on a coarse grid the stream can pass it slightly ahead of the
    // geometric throat. the crossing is reported where it happens.
    for col in 1..nx {
        let left = flux_mach[col - 1];
        let right = flux_mach[col];
        if left < 1.0 && right >= 1.0 {
            let frac = (1.0 - left) / (right - left).max(1.0e-12);
            return Some(col_mdot[col - 1] + frac * (col_mdot[col] - col_mdot[col - 1]));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::combustion_march::CombustionState;

    /// assert two readings agree to the ported arithmetic's rounding.
    /// the bound pins rule-level fidelity: a misported term differs by
    /// orders of magnitude, rounding noise differs below it.
    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1.0e-9 * b.abs().max(1.0), "{a} vs {b}");
    }

    // the golden vectors below were generated by running the offline
    // judge itself (cases/engine-wall-bracket/stationarity.py and
    // significance.py) over the same inputs; they pin the port.

    #[test]
    fn a_flat_window_qualifies() {
        let r = judge_stationarity(&[2.5; 8], None);
        assert!(r.qualifies, "{}", r.reason);
        close(r.mean, 2.5);
        close(r.sigma, 0.0);
        close(r.slope_sigma, 0.0);
        close(r.effective_n, 8.0);
        close(r.standard_error, 0.0);
        close(r.drift_bias_fraction, 0.0);
        close(r.noise_fraction, 0.0);
    }

    #[test]
    fn a_clean_ramp_is_rejected() {
        let vals: Vec<f64> = (0..8).map(|i| i as f64).collect();
        let r = judge_stationarity(&vals, None);
        assert!(!r.qualifies);
        close(r.drift_fraction, 0.2857142857142857);
        close(r.drift_bias_fraction, 1.1428571428571428);
        assert!(r.slope_sigma.is_infinite());
    }

    #[test]
    fn a_bounded_sawtooth_qualifies_like_the_offline_judge() {
        let vals: Vec<f64> = (0..8)
            .map(|i| 1.0 + 0.001 * (((i * 37) % 11) as f64 - 5.0))
            .collect();
        let r = judge_stationarity(&vals, None);
        assert!(r.qualifies, "{}", r.reason);
        close(r.mean, 0.999375);
        close(r.sigma, 0.003286878675669579);
        close(r.effective_n, 8.0);
        close(r.slope_sigma, 1.398346130550807);
        close(r.drift_bias_fraction, 0.001858304297328668);
        close(r.noise_fraction, 0.0032889342595818173);
    }

    #[test]
    fn a_drifting_noisy_window_is_rejected_like_the_offline_judge() {
        let vals: Vec<f64> = (0..8)
            .map(|i| 1.0 + 0.002 * i as f64 + 0.001 * (((i * 37) % 11) as f64 - 5.0))
            .collect();
        let r = judge_stationarity(&vals, None);
        assert!(!r.qualifies);
        close(r.slope_sigma, 7.421991000615953);
        close(r.drift_bias_fraction, 0.009794701634224664);
        close(r.noise_fraction, 0.003266057558732618);
        close(r.mean, 1.006375);
        close(r.sigma, 0.0032868786756695386);
    }

    #[test]
    fn the_slope_tolerance_leg_binds_when_the_case_sets_it() {
        // the sawtooth reads 1.4 sigma from flat: a tolerance below that
        // rejects a window the drift-vs-noise leg alone would pass.
        let vals: Vec<f64> = (0..8)
            .map(|i| 1.0 + 0.001 * (((i * 37) % 11) as f64 - 5.0))
            .collect();
        assert!(!judge_stationarity(&vals, Some(1.0)).qualifies);
        assert!(judge_stationarity(&vals, Some(2.0)).qualifies);
    }

    #[test]
    fn a_short_window_cannot_be_judged() {
        let r = judge_stationarity(&[1.0; 5], None);
        assert!(!r.qualifies);
        assert!(r.reason.contains("below"));
    }

    #[test]
    fn the_bartlett_count_matches_the_offline_values() {
        close(bartlett_neffective(&[1.0, -1.0, 1.0, -1.0, 1.0, -1.0]), 6.0);
        close(bartlett_neffective(&[1.0, 0.9, 0.8, 0.7, 0.6, 0.5]), 1.0);
        close(bartlett_neffective(&[0.0; 6]), 6.0);
        close(bartlett_neffective(&[1.0, 2.0]), 2.0);
    }

    #[test]
    fn the_autocorrelation_widening_matches_the_offline_values() {
        let alt = [1.0, -1.0, 1.0, -1.0, 1.0, -1.0];
        close(lag_one_autocorrelation(&alt), -0.8333333333333334);
        close(
            autocorrelated_slope_standard_error(&alt, 0.25),
            0.0753778361444409,
        );
        let corr = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5];
        close(lag_one_autocorrelation(&corr), 0.5000000000000001);
        close(
            autocorrelated_slope_standard_error(&corr, 0.25),
            0.4330127018922194,
        );
        let zero = [0.0; 6];
        close(lag_one_autocorrelation(&zero), 0.0);
        close(autocorrelated_slope_standard_error(&zero, 0.25), 0.25);
    }

    #[test]
    fn the_warm_up_excludes_the_early_steps() {
        // the window must clear MIN_WINDOW to be judgable at all; six
        // keeps this test about the exclusion, not the floor.
        let spec = SettleSpec {
            enabled: true,
            warmup_steps: 2,
            window: 6,
            slope_tolerance: None,
            decision: true,
        };
        let mut w = SettleWatch::new(spec);
        // steps 1 and 2 fall inside the warm-up and are dropped; the six
        // finite samples that land afterward fill the window at step 8.
        for step in 1..=2 {
            w.observe(step, Some(2.0), true);
            assert!(!w.should_break(), "warm-up step {step} judged");
        }
        for step in 3..=7 {
            w.observe(step, Some(2.0), true);
            assert!(!w.should_break(), "short window at step {step} judged");
        }
        w.observe(8, Some(2.0), true);
        assert!(w.should_break());
        assert_eq!(w.fire_step(), Some(8));
    }

    #[test]
    fn the_residual_screen_gates_the_latch() {
        let spec = SettleSpec {
            enabled: true,
            warmup_steps: 0,
            window: 6,
            slope_tolerance: None,
            decision: true,
        };
        let mut w = SettleWatch::new(spec);
        for step in 1..=6 {
            w.observe(step, Some(1.0), false);
        }
        // qualified but the residual screen failed: no stop.
        assert!(!w.should_break());
        assert_eq!(w.fire_step(), None);
    }

    #[test]
    fn decision_false_reports_but_never_stops() {
        let spec = SettleSpec {
            enabled: true,
            warmup_steps: 0,
            window: 6,
            slope_tolerance: None,
            decision: false,
        };
        let mut w = SettleWatch::new(spec);
        for step in 1..=6 {
            w.observe(step, Some(1.0), true);
        }
        assert!(!w.should_break());
        assert!(w.summary().contains("not qualified") || w.summary().contains("qualified"));
    }

    #[test]
    fn an_inactive_watch_is_inert() {
        let spec = SettleSpec {
            enabled: false,
            warmup_steps: 0,
            window: 0,
            slope_tolerance: None,
            decision: true,
        };
        let mut w = SettleWatch::new(spec);
        w.observe(1, Some(1.0), true);
        assert!(!w.active());
        assert!(!w.should_break());
        assert!(w.summary().is_empty());
        // an enabled case with a zero window is equally inert.
        let spec2 = SettleSpec {
            enabled: true,
            warmup_steps: 0,
            window: 0,
            slope_tolerance: None,
            decision: true,
        };
        let mut w2 = SettleWatch::new(spec2);
        w2.observe(1, Some(1.0), true);
        assert!(!w2.active());
        assert!(w2.summary().is_empty());
    }

    #[test]
    fn non_finite_samples_are_skipped() {
        let spec = SettleSpec {
            enabled: true,
            warmup_steps: 0,
            window: 6,
            slope_tolerance: None,
            decision: true,
        };
        let mut w = SettleWatch::new(spec);
        for step in 1..=6 {
            let sample = if step == 3 { Some(f64::NAN) } else { Some(2.0) };
            w.observe(step, sample, true);
        }
        // five finite samples: the window never fills, no verdict.
        assert!(!w.should_break());
        assert!(w.last.is_none());
    }

    #[test]
    fn the_sonic_station_reads_a_designed_crossing() {
        // a four-by-two duct, no body: every column shares its area, so
        // the column pools reduce to rho * u * A and the flux mach of a
        // column is its uniform mach. the design crosses one between the
        // second and third columns.
        let g = crate::grid2d::grid2d(4, 2, 0.0, 0.4, 0.0, 0.2).expect("the grid");
        let gamma = 1.4f64;
        let rho = 1.0f64;
        // a chosen so that sqrt(gamma p / rho) = 1: p = 1 / gamma.
        let p = 1.0 / gamma;
        let machs = [0.5f64, 0.9, 1.2, 0.6];
        let n = g.nx * g.ny;
        let mut st = ConservedState2d {
            rho: vec![rho; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        for (i, m) in machs.iter().enumerate() {
            let u = m; // a = 1 by construction
            let et = p / ((gamma - 1.0) * rho) + 0.5 * u * u;
            for j in 0..g.ny {
                let k = j * g.nx + i;
                st.mx[k] = rho * u;
                st.e[k] = rho * et;
            }
        }
        let got =
            sonic_station_mass_flow(&g, &st, ThermoModel::Perfect { gamma }, None, None, None)
                .expect("the crossing");
        // the area every column carries: the annuli over the two rows.
        let area = std::f64::consts::PI * ((0.1f64 * 0.1 - 0.0) + (0.2f64 * 0.2 - 0.1f64 * 0.1));
        // frac = (1 - 0.9) / (1.2 - 0.9) = 1/3 between the columns'
        // mass flows rho * m * area.
        let expect = area * (0.9 + (1.0 / 3.0) * (1.2 - 0.9));
        close(got, expect);
    }

    #[test]
    fn a_subsonic_span_has_no_sonic_station() {
        let g = crate::grid2d::grid2d(4, 2, 0.0, 0.4, 0.0, 0.2).expect("the grid");
        let gamma = 1.4f64;
        let rho = 1.0f64;
        let p = 1.0 / gamma;
        let n = g.nx * g.ny;
        let st = ConservedState2d {
            rho: vec![rho; n],
            mx: vec![0.3 * rho; n],
            my: vec![0.0; n],
            e: vec![rho * (p / ((gamma - 1.0) * rho) + 0.5 * 0.09); n],
        };
        assert!(
            sonic_station_mass_flow(&g, &st, ThermoModel::Perfect { gamma }, None, None, None)
                .is_none()
        );
    }

    #[test]
    fn the_combustion_lane_reads_its_own_closure() {
        // the same designed crossing, now carried by the chemistry lane:
        // the sound speed comes from the closure, not the ideal-gas form,
        // so the observable must still find a crossing and report a
        // finite mass flow. the stoichiometric premix fills every cell.
        let g = crate::grid2d::grid2d(4, 2, 0.0, 0.4, 0.0, 0.2).expect("the grid");
        let n = g.nx * g.ny;
        let cs = CombustionState::stoich_h2o2(n);
        let rho = 1.0f64;
        let mut st = ConservedState2d {
            rho: vec![rho; n],
            mx: vec![0.0; n],
            my: vec![0.0; n],
            e: vec![0.0; n],
        };
        // accelerate the columns until the closure's own sound speeds put
        // a mach-one crossing inside the duct: seed each column at a
        // velocity a fair fraction of the closure sound speed.
        let mut y_buf = Vec::new();
        cs.cell_into(0, &mut y_buf);
        let a0 = cs.lane.sound_speed_at(rho, 2.0e6, &y_buf);
        assert!(a0.is_finite() && a0 > 0.0);
        for (i, frac) in [0.5f64, 0.9, 1.3, 0.6].iter().enumerate() {
            let u = frac * a0;
            for j in 0..g.ny {
                let k = j * g.nx + i;
                st.mx[k] = rho * u;
                st.e[k] = rho * 2.0e6 + 0.5 * rho * u * u;
            }
        }
        let got = sonic_station_mass_flow(
            &g,
            &st,
            ThermoModel::Perfect { gamma: 1.4 },
            Some(&cs),
            None,
            None,
        );
        assert!(got.is_some(), "the lane closure must read a crossing");
    }
}
