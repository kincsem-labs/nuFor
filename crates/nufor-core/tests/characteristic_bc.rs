//! the characteristic boundary's acoustic behaviour.
//!
//! the test drives a manufactured right-going acoustic pulse into a
//! subsonic stream and measures how much of it comes back after bouncing
//! off the east face. the comparison that matters is against the
//! pressure-pinned subsonic outflow, because that is the boundary the
//! characteristic condition replaces. the transmissive boundary is
//! reported as a second reference: it is a weak reflector, so it is not a
//! useful yardstick for "the boundary now reflects less".
//!
//! the geometry is a channel with a uniform stream along +x, slip walls
//! above and below, and the east face carrying the boundary under test. the
//! pulse is a gaussian pressure bump uniform in y, so the wave travels
//! straight down the channel and the slip walls do not contaminate the
//! measurement.
//!
//! the pulse is a pure right-going acoustic wave: the pressure and
//! velocity perturbations obey dp = rho0 c0 du, so the incoming acoustic
//! invariant p - rho c u is unchanged by the incident wave. a correct
//! characteristic outflow must leave that invariant alone at the face,
//! which is what "no reflected wave" means here.
//!
//! the timings below follow from the wave speeds. the pulse centre starts
//! at x = 0.5 m and the probe sits at x = 1.0 m. the incident wave moves
//! at u0 + c = 380 m/s and the reflected wave at c - u0 = 300 m/s.
//!
//!   incident at the probe:  (1.0 - 0.5) / 380 = 1.3 ms
//!   reflection at the face: (2.0 - 0.5) / 380 = 3.9 ms
//!   reflected at the probe: 3.9 ms + (2.0 - 1.0) / 300 = 7.3 ms
//!
//! the march stops at 11 ms. the wave that reflects off the west boundary
//! does not reach the probe again until 13 ms, so the reflected window is
//! clean.

use nufor_core::{
    advance2d_rk2, grid2d, prim_to_cons2d, Bc2d, Boundaries2d, ConservedState2d, Grid2d,
};

const GAMMA: f64 = 1.4;
const RHO: f64 = 1.225;
const P0: f64 = 101_325.0;
/// the stream speed, low enough that the normal Mach number stays well
/// below one at the face.
const U0: f64 = 40.0;
/// the sound speed of the freestream.
const C0: f64 = 340.32;

const NX: usize = 160;
const NY: usize = 8;
const X0: f64 = 0.0;
const X1: f64 = 2.0;
const Y0: f64 = 0.0;
const Y1: f64 = 0.1;

/// the probe cell sits at x = 1.0 m.
const PROBE_I: usize = 80;
const PROBE_J: usize = NY / 2;

/// the amplitude of the pressure bump, as a fraction of the freestream
/// pressure. small enough that the response stays linear.
const DP0: f64 = 0.02 * P0;

/// the pulse centre and width in metres.
const PULSE_X: f64 = 0.5;
const PULSE_W: f64 = 0.05;

/// the march stops here, in seconds.
const T_END: f64 = 0.011;
/// the window that holds the incident wave at the probe.
const T_INCIDENT: (f64, f64) = (0.0008, 0.0028);
/// the window that holds the wave reflected off the east face.
const T_REFLECTED: (f64, f64) = (0.0070, 0.0090);

/// the initial state: the uniform stream plus a right-going acoustic pulse.
fn pulsed() -> (ConservedState2d, Grid2d) {
    let g = grid2d(NX, NY, X0, X1, Y0, Y1).unwrap();
    let mut rho = vec![0.0; NX * NY];
    let mut u = vec![0.0; NX * NY];
    let mut v = vec![0.0; NX * NY];
    let mut et = vec![0.0; NX * NY];
    for j in 0..NY {
        for i in 0..NX {
            let k = j * NX + i;
            let x = X0 + (i as f64 + 0.5) * (X1 - X0) / NX as f64;
            let z = (x - PULSE_X) / PULSE_W;
            let dp = DP0 * (-(z * z)).exp();
            let p = P0 + dp;
            // the density perturbation is isentropic, so the disturbance is
            // an acoustic wave and not a shock.
            rho[k] = RHO * (p / P0).powf(1.0 / GAMMA);
            // dp = rho0 c0 du makes the wave travel in +x only.
            u[k] = U0 + dp / (RHO * C0);
            v[k] = 0.0;
            et[k] = p / (rho[k] * (GAMMA - 1.0)) + 0.5 * (u[k] * u[k]);
        }
    }
    let (mx, my, e) = prim_to_cons2d(&rho, &u, &v, &et).unwrap();
    (ConservedState2d { rho, mx, my, e }, g)
}

/// the pressure of the probe cell.
fn probe_pressure(st: &ConservedState2d) -> f64 {
    let k = PROBE_J * NX + PROBE_I;
    let rho = st.rho[k];
    let u = st.mx[k] / rho;
    let v = st.my[k] / rho;
    let et = st.e[k] / rho - 0.5 * (u * u + v * v);
    rho * (GAMMA - 1.0) * et
}

/// marches the case and returns the probe's pressure history.
fn probe_history(east: Bc2d) -> Vec<(f64, f64)> {
    let (mut st, g) = pulsed();
    let bc = Boundaries2d {
        west: Bc2d::Transmissive,
        east,
        south: Bc2d::SlipWall,
        north: Bc2d::SlipWall,
    };
    let mut history = Vec::new();
    let mut t = 0.0;
    while t < T_END {
        let (dt, _) = advance2d_rk2(&mut st, &g, GAMMA, 0.5, true, &bc).unwrap();
        t += dt;
        history.push((t, probe_pressure(&st)));
    }
    history
}

/// the peak pressure deviation from the freestream inside a time window.
fn peak_in(history: &[(f64, f64)], window: (f64, f64)) -> f64 {
    history
        .iter()
        .filter(|(t, _)| *t >= window.0 && *t <= window.1)
        .map(|(_, p)| (p - P0).abs())
        .fold(0.0, f64::max)
}

/// the root-mean-square pressure deviation inside a time window.
fn rms_in(history: &[(f64, f64)], window: (f64, f64)) -> f64 {
    let vals: Vec<f64> = history
        .iter()
        .filter(|(t, _)| *t >= window.0 && *t <= window.1)
        .map(|(_, p)| (p - P0) / P0)
        .collect();
    if vals.is_empty() {
        return 0.0;
    }
    (vals.iter().map(|v| v * v).sum::<f64>() / vals.len() as f64).sqrt()
}

/// the measured reflection of one east boundary.
struct Reflection {
    incident_peak: f64,
    reflected_peak: f64,
    reflected_rms: f64,
}

fn measure(east: Bc2d) -> Reflection {
    let h = probe_history(east);
    let incident_peak = peak_in(&h, T_INCIDENT);
    let reflected_peak = peak_in(&h, T_REFLECTED);
    let reflected_rms = rms_in(&h, T_REFLECTED);
    Reflection {
        incident_peak,
        reflected_peak,
        reflected_rms,
    }
}

/// the characteristic outflow must reflect far less than the
/// pressure-pinned outflow it replaces.
#[test]
fn characteristic_outflow_reflects_far_less_than_pinned_pressure() {
    let pinned = measure(Bc2d::SubsonicOutflow { p_back: P0 });
    let transmissive = measure(Bc2d::Transmissive);
    let characteristic = measure(Bc2d::CharacteristicOutflow {
        p_back: P0,
        sigma: 0.25,
    });

    let rel = |m: &Reflection| m.reflected_peak / m.incident_peak;
    eprintln!(
        "pinned:      incident {:.4e}, reflected peak {:.4e}, rms {:.4e}, ratio {:.4}",
        pinned.incident_peak,
        pinned.reflected_peak,
        pinned.reflected_rms,
        rel(&pinned)
    );
    eprintln!(
        "transmissive: incident {:.4e}, reflected peak {:.4e}, rms {:.4e}, ratio {:.4}",
        transmissive.incident_peak,
        transmissive.reflected_peak,
        transmissive.reflected_rms,
        rel(&transmissive)
    );
    eprintln!(
        "characteristic: incident {:.4e}, reflected peak {:.4e}, rms {:.4e}, ratio {:.4}",
        characteristic.incident_peak,
        characteristic.reflected_peak,
        characteristic.reflected_rms,
        rel(&characteristic)
    );

    assert!(
        pinned.reflected_peak > 0.2 * pinned.incident_peak,
        "the pinned-pressure run must show a reflected wave to compare against: {:.4e} against {:.4e}",
        pinned.reflected_peak,
        pinned.incident_peak
    );
    assert!(
        characteristic.reflected_peak <= 0.20 * pinned.reflected_peak,
        "the characteristic boundary must cut the reflected peak by at least 80% against the pinned-pressure boundary: {:.4e} against {:.4e}",
        characteristic.reflected_peak,
        pinned.reflected_peak
    );
}

/// a uniform stream with a matching back pressure must leave the ghost
/// untouched. any change here is a spurious source.
#[test]
fn characteristic_outflow_leaves_a_matched_uniform_stream_alone() {
    let base = nufor_core::Prim2d {
        rho: RHO,
        u: U0,
        v: 0.0,
        p: P0,
    };
    // the east face's outward normal is +x.
    let ghost = nufor_core::characteristic_ghost_for_test(base, 1, 1.0, P0, 0.25, 1.0, 1e6);
    eprintln!("base {base:?}\nghost {ghost:?}");
    assert!(
        (ghost.rho - base.rho).abs() < 1e-9
            && (ghost.u - base.u).abs() < 1e-9
            && (ghost.v - base.v).abs() < 1e-9
            && (ghost.p - base.p).abs() < 1e-6,
        "a matched uniform stream must produce no ghost correction: {ghost:?}"
    );
}
