//! the residual-target termination a case file asks for.
//!
//! the case schema accepts `time.residual_target` on its own as a
//! termination criterion, and the format docs promise an early stop
//! once the residual drops below it. the 1d solver has honoured that
//! since it shipped; the 2d and 3d lanes had only ever stopped on the
//! stop time and the step cap.
//!
//! the residual itself is the largest absolute change the step made to
//! the conserved field, per field, in the same units the 1d solver
//! uses: the 1d march reports the biggest change one step made to any
//! cell's density, momentum or energy, and a case declares convergence
//! by setting a target below that number.
//!
//! the trackers here hold the residual of the last step, the requested
//! consecutive-step window, and whether that window met the target.

use crate::state2d::ConservedState2d;
use crate::state3d::ConservedState3d;

/// tracks the residual a march measures and decides when the case's
/// `time.residual_target` has been met.
#[derive(Debug, Clone)]
pub struct Convergence {
    /// the target the case set, when it set one.
    target: Option<f64>,
    /// how many consecutive steps must meet the target.
    required_streak: usize,
    /// the current run of steps at or below the target.
    streak: usize,
    /// the residual of the last step.
    pub last_residual: f64,
    /// whether the requested consecutive-step streak met the target.
    pub converged: bool,
}

impl Convergence {
    /// a tracker that accepts the first step at or below the target.
    pub fn new(target: Option<f64>) -> Self {
        Self::with_streak(target, 1)
    }

    /// a tracker for the case's target and consecutive-step window.
    pub fn with_streak(target: Option<f64>, required_streak: usize) -> Self {
        Self {
            target,
            required_streak: required_streak.max(1),
            streak: 0,
            last_residual: f64::INFINITY,
            converged: false,
        }
    }

    /// whether the case asked for a residual at all.
    ///
    /// a march that gets a false here never has to measure one, so it
    /// pays nothing for the feature.
    pub fn wanted(&self) -> bool {
        self.target.is_some()
    }

    /// whether the march should take another step.
    ///
    /// the stop time and the step cap end the march when they are
    /// reached, and the residual target ends it early. a limit the
    /// case did not set does not apply: a `final_time` of zero leaves
    /// the stop time open, so a case can run on the residual alone.
    pub fn keep_going(&self, t: f64, t_end: Option<f64>, steps: usize, max_steps: usize) -> bool {
        if steps >= max_steps {
            return false;
        }
        if let Some(end) = t_end {
            if t >= end {
                return false;
            }
        }
        match self.target {
            Some(_) => !self.converged,
            None => true,
        }
    }

    /// record the residual a step produced, and report whether the
    /// requested consecutive-step streak met the target.
    pub fn record(&mut self, residual: f64) -> bool {
        self.last_residual = residual;
        if self
            .target
            .is_some_and(|target| residual.is_finite() && residual <= target)
        {
            self.streak = self.streak.saturating_add(1);
        } else {
            self.streak = 0;
        }
        self.converged = self.target.is_some() && self.streak >= self.required_streak;
        self.converged
    }
}

/// watches a 2d march for the case's residual target.
///
/// the tracker keeps the field the last step started from, so the
/// residual is the change that step made. it only keeps a copy when
/// the case asked for a residual, so a march that does not use the
/// feature pays nothing for it.
#[derive(Debug, Clone)]
pub struct Convergence2d {
    /// the target, the last residual and the convergence verdict.
    conv: Convergence,
    /// the field the last step started from.
    before: Option<ConservedState2d>,
}

impl Convergence2d {
    /// a watcher for the case's target.
    pub fn new(target: Option<f64>) -> Self {
        Self::with_streak(target, 1)
    }

    /// a watcher for the case's target and consecutive-step window.
    pub fn with_streak(target: Option<f64>, required_streak: usize) -> Self {
        Self {
            conv: Convergence::with_streak(target, required_streak),
            before: None,
        }
    }

    /// whether the case asked for a residual.
    pub fn wanted(&self) -> bool {
        self.conv.wanted()
    }

    /// whether the march should take another step.
    pub fn keep_going(&self, t: f64, t_end: Option<f64>, steps: usize, max_steps: usize) -> bool {
        self.conv.keep_going(t, t_end, steps, max_steps)
    }

    /// keep the field the step is about to start from.
    ///
    /// the copy reuses the planes the previous snapshot allocated when
    /// the grid size matches, so a long march copies into the same
    /// resident buffers instead of allocating four fresh vectors and
    /// faulting their pages in every chunk. the first snapshot, or a
    /// change of grid size, allocates. the values copied are the same
    /// bytes `state.clone()` would have stored, so the residual the
    /// step measures against is unchanged.
    pub fn snapshot(&mut self, state: &ConservedState2d) {
        if !self.conv.wanted() {
            return;
        }
        let fits = match &self.before {
            Some(b) => {
                b.rho.len() == state.rho.len()
                    && b.mx.len() == state.mx.len()
                    && b.my.len() == state.my.len()
                    && b.e.len() == state.e.len()
            }
            None => false,
        };
        if fits {
            if let Some(b) = self.before.as_mut() {
                b.rho.copy_from_slice(&state.rho);
                b.mx.copy_from_slice(&state.mx);
                b.my.copy_from_slice(&state.my);
                b.e.copy_from_slice(&state.e);
            }
        } else {
            self.before = Some(state.clone());
        }
    }

    /// measure the change the step made, and report whether it met the
    /// target.
    pub fn measure(&mut self, state: &ConservedState2d) -> bool {
        if !self.conv.wanted() {
            return false;
        }
        let residual = match &self.before {
            Some(before) => crate::state2d::state_change2d(before, state),
            None => f64::INFINITY,
        };
        self.conv.record(residual)
    }

    /// the residual of the last step.
    pub fn last_residual(&self) -> f64 {
        self.conv.last_residual
    }

    /// whether the last step met the target.
    pub fn converged(&self) -> bool {
        self.conv.converged
    }
}

/// watches a 3d march for the case's residual target.
#[derive(Debug, Clone)]
pub struct Convergence3d {
    /// the target, the last residual and the convergence verdict.
    conv: Convergence,
    /// the field the last step started from.
    before: Option<ConservedState3d>,
}

impl Convergence3d {
    /// a watcher for the case's target.
    pub fn new(target: Option<f64>) -> Self {
        Self::with_streak(target, 1)
    }

    /// a watcher for the case's target and consecutive-step window.
    pub fn with_streak(target: Option<f64>, required_streak: usize) -> Self {
        Self {
            conv: Convergence::with_streak(target, required_streak),
            before: None,
        }
    }

    /// whether the case asked for a residual.
    pub fn wanted(&self) -> bool {
        self.conv.wanted()
    }

    /// whether the march should take another step.
    pub fn keep_going(&self, t: f64, t_end: Option<f64>, steps: usize, max_steps: usize) -> bool {
        self.conv.keep_going(t, t_end, steps, max_steps)
    }

    /// keep the field the step is about to start from.
    pub fn snapshot(&mut self, state: &ConservedState3d) {
        if self.conv.wanted() {
            self.before = Some(state.clone());
        }
    }

    /// measure the change the step made, and report whether it met the
    /// target.
    pub fn measure(&mut self, state: &ConservedState3d) -> bool {
        if !self.conv.wanted() {
            return false;
        }
        let residual = match &self.before {
            Some(before) => crate::state3d::state_change3d(before, state),
            None => f64::INFINITY,
        };
        self.conv.record(residual)
    }

    /// the residual of the last step.
    pub fn last_residual(&self) -> f64 {
        self.conv.last_residual
    }

    /// whether the last step met the target.
    pub fn converged(&self) -> bool {
        self.conv.converged
    }
}
