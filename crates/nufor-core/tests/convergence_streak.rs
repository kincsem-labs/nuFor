//! residual convergence must survive a transient dip below the target.

use nufor_core::convergence::Convergence;
use nufor_core::{euler_solve, Boundary, ConservedState, EulerConfig};

#[test]
fn a_residual_dip_does_not_satisfy_a_multi_step_streak() {
    let mut conv = Convergence::with_streak(Some(10.0), 3);

    assert!(!conv.record(9.0));
    assert!(conv.keep_going(0.0, None, 1, 100));
    assert!(!conv.record(11.0));
    assert!(!conv.record(9.0));
    assert!(!conv.record(8.0));
    assert!(conv.record(7.0));
    assert!(!conv.keep_going(0.0, None, 5, 100));
}

#[test]
fn a_nonfinite_residual_never_converges() {
    let mut conv = Convergence::with_streak(Some(10.0), 2);
    assert!(!conv.record(f64::NAN));
    assert!(conv.keep_going(0.0, None, 1, 100));
    assert!(!conv.record(f64::INFINITY));
    assert!(conv.keep_going(0.0, None, 2, 100));
    assert!(!conv.record(9.0));
    assert!(conv.record(9.0));
    assert!(!conv.keep_going(0.0, None, 4, 100));
}

#[test]
fn a_uniform_1d_field_takes_the_requested_streak() {
    let mut state = ConservedState {
        rho: vec![1.0; 16],
        m: vec![1.0; 16],
        e: vec![2.5; 16],
    };
    let cfg = EulerConfig {
        gamma: 1.4,
        cfl: 0.4,
        dx: 0.1,
        left: Boundary::Transmissive,
        right: Boundary::Transmissive,
        max_steps: 100,
        t_end: 0.0,
        tol: 1.0,
        residual_streak: 3,
    };
    let result = euler_solve(&mut state, &cfg).expect("a uniform state is physical");
    assert!(result.converged);
    assert_eq!(result.steps, 3);
    assert_eq!(result.residual, 0.0);
}

#[test]
fn an_omitted_streak_keeps_the_single_step_stop() {
    let mut conv = Convergence::new(Some(10.0));

    assert!(conv.record(10.0));
    assert!(!conv.keep_going(0.0, None, 1, 100));
}
