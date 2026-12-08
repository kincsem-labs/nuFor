//! the characteristic inflow's acoustic behaviour.
//!
//! the test drives a left-going acoustic pulse into a subsonic stream and
//! measures how much of it comes back after bouncing off the west face. the
//! comparison that matters is against the reservoir inflow, because that is
//! the boundary the characteristic condition replaces: the reservoir ghost
//! pins both the pressure and the speed at the face, so an acoustic wave
//! arriving there reflects.
//!
//! the geometry is a channel with a uniform stream along +x, slip walls
//! above and below, and the west face carrying the boundary under test. the
//! pulse is a gaussian pressure bump uniform in y, so the wave travels
//! straight down the channel and the slip walls do not contaminate the
//! measurement.
//!
//! the pulse is a pure left-going acoustic wave: the pressure and velocity
//! perturbations obey dp = -rho0 c0 du, so the incoming acoustic invariant
//! `p - rho c u_n` is unchanged by the incident wave. a correct
//! characteristic inflow must leave that invariant alone at the face.
//!
//! the timings below follow from the wave speeds. the pulse centre starts
//! at x = 1.5 m and the probe sits at x = 0.5125 m. the incident wave moves
//! at u0 - c = -300.32 m/s and the reflected wave at u0 + c = 380.32 m/s.
//!
//!   incident at the probe:  (1.5 - 0.5125) / 300.32 = 3.29 ms
//!   reflection at the face: 1.5 / 300.32             = 4.99 ms
//!   reflected at the probe: 4.99 + 0.5125 / 380.32   = 6.34 ms
//!
//! the probe sits close to the west face on purpose. the boundary's own
//! startup transient leaves the face at 0.5125 / 380.32 = 1.35 ms, so it
//! has passed the probe well before the incident pulse arrives.
//!
//! the march stops at 11 ms. the wave that reflects off the east boundary
//! does not reach the probe again until 12.9 ms, so the reflected window is
//! clean.

use nufor_core::{
    advance2d_rk2, grid2d, prim_to_cons2d, Bc2d, Boundaries2d, ConservedState2d, Grid2d, Prim2d,
};

const GAMMA: f64 = 1.4;
/// the gas constant the reservoir state is built from.
const R: f64 = 287.0;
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

/// the probe cell sits at x = 0.5125 m.
const PROBE_I: usize = 40;
const PROBE_J: usize = NY / 2;

/// the amplitude of the pressure bump, as a fraction of the freestream
/// pressure. small enough that the response stays linear.
const DP0: f64 = 0.02 * P0;

/// the pulse centre and width in metres.
const PULSE_X: f64 = 1.5;
const PULSE_W: f64 = 0.05;

/// the march stops here, in seconds.
const T_END: f64 = 0.011;
/// the window that holds the incident wave at the probe.
const T_INCIDENT: (f64, f64) = (0.0030, 0.0038);
/// the window that holds the wave reflected off the west face.
const T_REFLECTED: (f64, f64) = (0.0060, 0.0070);

/// the reservoir's stagnation state, the total state of the freestream.
///
/// the reservoir inflow and the characteristic inflow both read it, so the
/// two boundaries start from the same physics and the comparison is about
/// the acoustic treatment alone.
fn reservoir_state() -> (f64, f64) {
    let cp = GAMMA * R / (GAMMA - 1.0);
    let t = P0 / (RHO * R);
    let tt = t + U0 * U0 / (2.0 * cp);
    let pt = P0 + 0.5 * RHO * U0 * U0;
    (pt, tt)
}

/// the initial state: the uniform stream plus a left-going acoustic pulse.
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
            // dp = -rho0 c0 du makes the wave travel in -x only.
            u[k] = U0 - dp / (RHO * C0);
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
fn probe_history(west: Bc2d) -> Vec<(f64, f64)> {
    let (mut st, g) = pulsed();
    let bc = Boundaries2d {
        west,
        east: Bc2d::Transmissive,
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

/// the measured reflection of one west boundary.
struct Reflection {
    incident_peak: f64,
    reflected_peak: f64,
}

fn measure(west: Bc2d) -> Reflection {
    let h = probe_history(west);
    Reflection {
        incident_peak: peak_in(&h, T_INCIDENT),
        reflected_peak: peak_in(&h, T_REFLECTED),
    }
}

/// the characteristic inflow must reflect far less than the reservoir
/// inflow it replaces.
#[test]
fn characteristic_inflow_reflects_far_less_than_reservoir_inflow() {
    let (pt, tt) = reservoir_state();
    let reservoir = measure(Bc2d::ReservoirInflow {
        pt,
        tt,
        gamma: GAMMA,
        gas_const: R,
    });
    let characteristic = measure(Bc2d::CharacteristicInflow {
        p_reservoir: pt,
        t_reservoir: tt,
        gas_const: R,
        sigma: 0.25,
    });

    let rel = |m: &Reflection| m.reflected_peak / m.incident_peak;
    eprintln!(
        "reservoir:    incident {:.4e}, reflected peak {:.4e}, ratio {:.4}",
        reservoir.incident_peak,
        reservoir.reflected_peak,
        rel(&reservoir)
    );
    eprintln!(
        "characteristic: incident {:.4e}, reflected peak {:.4e}, ratio {:.4}",
        characteristic.incident_peak,
        characteristic.reflected_peak,
        rel(&characteristic)
    );

    assert!(
        reservoir.reflected_peak > 0.2 * reservoir.incident_peak,
        "the reservoir run must show a reflected wave to compare against: {:.4e} against {:.4e}",
        reservoir.reflected_peak,
        reservoir.incident_peak
    );
    assert!(
        characteristic.reflected_peak <= 0.5 * reservoir.reflected_peak,
        "the characteristic inflow must cut the reflected peak by at least half against the reservoir inflow: {:.4e} against {:.4e}",
        characteristic.reflected_peak,
        reservoir.reflected_peak
    );
}

/// the ghost must satisfy the characteristic decomposition's contract.
///
/// in the outward-normal frame the incoming acoustic family is
/// `u_n - c` with amplitude `dp - rho c du_n`, and the outgoing family is
/// `u_n + c` with amplitude `dp + rho c du_n`.
///
/// the outgoing family must be extrapolated, so its amplitude across the
/// jump is zero. the incoming family must carry the target's increment, so
/// the boundary imposes the reservoir's acoustic state instead of
/// reflecting the incident wave back.
#[test]
fn characteristic_inflow_ghost_extrapolates_the_outgoing_family() {
    let (pt, tt) = reservoir_state();
    let interior = Prim2d {
        rho: RHO,
        u: U0,
        v: 0.0,
        p: P0,
    };
    // the west face: the outward normal is -x, so the frame's normal
    // velocity is -u and the normal sign is -1.
    let ghost = nufor_core::characteristic_inflow_ghost_for_test(
        interior,
        nufor_core::InflowFace {
            normal_var: 1,
            normal_sign: -1.0,
            p_reservoir: pt,
            t_reservoir: tt,
            gas_const: R,
            sigma: 0.25,
        },
        X1 - X0,
        // a large pseudo-time step drives the relaxation to its target.
        1.0e6,
    );

    let c = (GAMMA * P0 / RHO).sqrt();
    let dp = ghost.p - interior.p;
    let du_n = -(ghost.u - interior.u);
    let outgoing = dp + RHO * c * du_n;
    eprintln!("interior {interior:?}\nghost {ghost:?}\noutgoing amplitude {outgoing:.4e}");

    assert!(
        outgoing.abs() < 1.0e-6 * P0,
        "the outgoing acoustic family must be extrapolated across the jump: amplitude {outgoing:.4e}"
    );
}
