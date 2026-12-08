//! characteristic boundary conditions for the 2d perfect-gas lane.
//!
//! the formulation follows the linearized-euler characteristic decomposition
//! of the euler equations as Giles presents it (his 1990 AIAA paper and the
//! oxford report behind it) and the locally one-dimensional inviscid (lodi)
//! relations of Poinsot and Lele. the incoming acoustic wave is relaxed
//! toward a target pressure with the Rudy-Strikwerda coefficient, which keeps
//! the mean pressure near the target without making the boundary reflect.
//!
//! the sign convention is the outward-normal frame. at every face the
//! outward normal points out of the domain, the normal velocity is the
//! velocity component along that normal, and the incoming acoustic
//! characteristic is always
//!
//! ```text
//!  C_minus = p - rho * c * u_n
//! ```
//!
//! which travels at the normal-frame speed `u_n - c`. at the east face
//! `u_n = u`; at the west face `u_n = -u`. the wave travels into the domain
//! when that speed is negative, which is the incoming wave at the west
//! inflow and the outgoing wave at the east outflow.
//!
//! the ghost carries the incoming characteristic directly, because the
//! solver evaluates an hllc flux between the interior and the ghost rather
//! than from an averaged face state. with the frozen interior coefficients
//! `rho_i` and `c_i`, the jump from the interior to the ghost decomposes as
//!
//! ```text
//!  a_minus   = dp - rho_i c_i du_n   (the incoming acoustic amplitude)
//!  a_plus    = dp + rho_i c_i du_n   (the outgoing acoustic amplitude)
//!  a_entropy = dp - c_i^2 drho       (the contact amplitude)
//!  a_shear   = du_t                  (the shear amplitude)
//! ```
//!
//! so requiring `a_minus` to carry the target increment and the outgoing
//! family to be extrapolated gives the ghost increments
//!
//! ```text
//!  dp      = Delta C_minus / 2
//!  du_n    = -Delta C_minus / (2 rho_i c_i)
//!  drho    = Delta C_minus / (2 c_i^2)
//!  du_t    = 0
//! ```
//!
//! at an inflow the contact and shear families are the incoming ones, so
//! they carry the reservoir's state instead of being extrapolated.
//!
//! references:
//! - Giles, "Nonreflecting Boundary Conditions for Euler Equation Calculations",
//!   AIAA Journal 28(12), 1990. <https://people.maths.ox.ac.uk/gilesm/files/aiaa90.pdf>
//! - Giles, "Non-Reflecting Boundary Conditions for the Euler Equations",
//!   oxford report. <https://people.maths.ox.ac.uk/gilesm/files/bcs.pdf>
//! - Poinsot and Lele, "Boundary Conditions for Direct Simulations of
//!   Compressible Viscous Flows", J. Comput. Phys. 89, 1992.
//!   <https://www.sciencedirect.com/science/article/pii/0021999192900462>
//! - Lodato, Domingo and Vervisch, "Characteristic Outflows with Optimal
//!   Transverse Terms", AIAA paper 2011-31.
//!   <https://web.stanford.edu/group/ctr/ResBriefs/2011/31_lodato.pdf>
//! - the Rudy-Strikwerda pressure relaxation as collected in
//!   "Comparison of nonreflecting outlet boundary conditions for turbomachinery
//!   applications". <https://www.cerfacs.fr/~cfdbib/repository/TR_CFD_10_2.pdf>

use crate::solver2d::Prim2d;
use std::sync::atomic::{AtomicU64, Ordering};

/// the ratio of specific heats. the perfect-gas lanes all run at 1.4; the
/// value enters the characteristic decomposition only through the sound
/// speed, which the caller supplies.
const GAMMA: f64 = 1.4;

/// how many faces were treated by the characteristic condition.
static APPLIED: AtomicU64 = AtomicU64::new(0);
/// how many faces fell back because the normal flow was sonic or supersonic.
static SUPERSONIC: AtomicU64 = AtomicU64::new(0);
/// how many faces fell back because the flow reversed through the face.
static REVERSED: AtomicU64 = AtomicU64::new(0);
/// how many faces fell back because the characteristic ghost was inadmissible.
static INADMISSIBLE: AtomicU64 = AtomicU64::new(0);

/// what the characteristic boundary did, counted over the run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct BoundaryDiagnostics {
    /// faces where the condition was applied.
    pub applied: u64,
    /// faces where the normal flow was sonic or supersonic and the ghost
    /// was a plain extrapolation.
    pub supersonic: u64,
    /// faces where the flow reversed through the face and the ghost was a
    /// plain extrapolation.
    pub reversed: u64,
    /// faces where the characteristic ghost was inadmissible and the ghost
    /// was a plain extrapolation.
    pub inadmissible: u64,
}

/// the counters accumulated since the last call, resetting them.
pub fn take_diagnostics() -> BoundaryDiagnostics {
    BoundaryDiagnostics {
        applied: APPLIED.swap(0, Ordering::Relaxed),
        supersonic: SUPERSONIC.swap(0, Ordering::Relaxed),
        reversed: REVERSED.swap(0, Ordering::Relaxed),
        inadmissible: INADMISSIBLE.swap(0, Ordering::Relaxed),
    }
}

/// the speed of sound of a perfect gas state.
pub fn sound_speed(rho: f64, p: f64) -> f64 {
    ((GAMMA * p) / rho.max(1e-12)).max(1e-12).sqrt()
}

/// the acoustic relaxation rate of a characteristic face.
///
/// the Rudy-Strikwerda coefficient is
///
/// ```text
///  K = sigma * c * (1 - M_n^2) / L_ref
/// ```
///
/// with `L_ref` the normal length over which the boundary influence is
/// allowed to relax and `sigma` a dimensionless under-relaxation factor. the
/// larger `K` is the more the face reflects; `K = 0` is perfectly
/// non-reflecting but cannot hold the mean pressure.
///
/// `sigma` is dimensionless and `L_ref` is a length, so `K` has units of
/// 1/s.
pub fn acoustic_relaxation_rate(sigma: f64, c: f64, normal_mach: f64, l_ref: f64) -> f64 {
    if !(sigma > 0.0 && l_ref > 0.0) {
        return 0.0;
    }
    let one_minus_m_sq = (1.0 - normal_mach * normal_mach).max(0.0);
    sigma * c * one_minus_m_sq / l_ref
}

/// the incoming acoustic characteristic of a state in the face frame.
///
/// `C_minus = p - rho * c * u_n` travels at the normal-frame speed
/// `u_n - c`. it is the wave that enters the domain when that speed is
/// negative.
fn incoming_acoustic(p: f64, rho: f64, c: f64, normal: f64) -> f64 {
    p - rho * c * normal
}

/// the fraction of the incoming acoustic correction applied on one step.
///
/// the Rudy-Strikwerda relaxation is a source on the incoming acoustic
/// characteristic, so the face's incoming invariant approaches its target
/// exponentially at rate `K`. over a pseudo-time step `dt` the applied
/// fraction is
///
/// ```text
///  alpha = 1 - exp(-K * dt)
/// ```
///
/// this is a deviation from the sourced law, which is an additive source
/// `-K (p - p_target)` on the boundary residual rather than an exponential
/// approach on the ghost. the deviation is recorded in the showcase audit.
fn relaxation_fraction(sigma: f64, c: f64, normal_mach: f64, l_ref: f64, dt: f64) -> f64 {
    let rate = acoustic_relaxation_rate(sigma, c, normal_mach, l_ref);
    if rate > 0.0 && dt > 0.0 {
        (1.0 - (-rate * dt).exp()).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// the ghost state for a subsonic characteristic outflow.
///
/// the face has one incoming characteristic, the upstream-running acoustic
/// wave. the other three are outgoing and are left to the interior march, so
/// the ghost is built by taking the interior state and correcting only the
/// incoming acoustic pair through the characteristic relations.
///
/// the incoming acoustic wave is set by the Poinsot-Lele lodi relation for
/// the pressure, with the Rudy-Strikwerda relaxation added:
///
/// ```text
///  L1 = K * (p_face - p_target)
/// ```
///
/// the ghost's pressure and density follow from the two acoustic invariants
/// `C_minus` and `C_plus`:
///
/// ```text
///  C_minus = p - rho * c * u_n
///  C_plus  = p + rho * c * u_n
/// ```
///
/// with the outgoing `C_plus` taken from the interior and the incoming
/// `C_minus` set by the target. the transverse velocity is copied from the
/// interior, because the shear wave leaves the domain.
///
/// the relaxation is applied to the ghost increment as
///
/// ```text
///  alpha = 1 - exp(-K * dt)
/// ```
///
/// so the face moves toward its steady target over the march rather than
/// jumping to it on the first step.
///
/// `normal_var` selects the velocity component normal to the face: 1 for a
/// vertical face, 2 for a horizontal one.
pub fn outflow_ghost(
    interior: Prim2d,
    normal_var: usize,
    normal_sign: f64,
    p_back: f64,
    sigma: f64,
    l_ref: f64,
    dt: f64,
) -> Prim2d {
    let (rho, u, v, p) = (interior.rho, interior.u, interior.v, interior.p);
    if !(rho.is_finite() && p.is_finite() && rho > 0.0 && p > 0.0) {
        return interior;
    }
    let c = sound_speed(rho, p);
    // the outward normal points out of the domain, so the frame's normal
    // velocity carries that face's sign.
    let frame_normal = normal_sign * if normal_var == 1 { u } else { v };
    let mach = frame_normal / c;

    // a supersonic face has every characteristic outgoing; the ghost is a
    // plain extrapolation and the boundary does nothing. this is the same
    // rule the Giles steady-state condition is built on.
    if mach.abs() >= 1.0 {
        SUPERSONIC.fetch_add(1, Ordering::Relaxed);
        return interior;
    }

    // backflow: the flow locally enters the domain through a face
    // configured as outflow, so the outflow topology does not hold there.
    if frame_normal <= 0.0 {
        REVERSED.fetch_add(1, Ordering::Relaxed);
        return interior;
    }

    // the target state. the normal and tangential velocities are taken from
    // the interior, the pressure is the configured back pressure, and the
    // density follows an isentropic pressure ratio from the interior.
    let p_target = p_back;
    if !(p_target.is_finite() && p_target > 0.0) {
        INADMISSIBLE.fetch_add(1, Ordering::Relaxed);
        return interior;
    }
    let ratio = (p_target / p).clamp(1e-9, 1e9);
    let rho_target = rho * ratio.powf(1.0 / GAMMA);
    if !(rho_target.is_finite() && rho_target > 0.0) {
        INADMISSIBLE.fetch_add(1, Ordering::Relaxed);
        return interior;
    }
    let c_target = sound_speed(rho_target, p_target);
    let c_minus_target = incoming_acoustic(p_target, rho_target, c_target, frame_normal);
    let c_minus_interior = incoming_acoustic(p, rho, c, frame_normal);
    let delta_c_minus = c_minus_target - c_minus_interior;

    // the ghost carries the incoming characteristic directly. the solver
    // evaluates an hllc flux between the interior and the ghost, so the
    // face state's incoming invariant is the ghost's own, not the average
    // of the two. the jump's outgoing family is extrapolated and the
    // incoming family carries delta_c_minus, which fixes the increments:
    //
    //     dp     = delta_c_minus / 2
    //     du_n   = -delta_c_minus / (2 rho c)
    //     drho   = delta_c_minus / (2 c^2)
    //
    // the contact and shear families are outgoing here, so they are
    // extrapolated and carry no increment.
    let scale = relaxation_fraction(sigma, c, mach, l_ref, dt);
    let target = ghost_from_increments(
        interior,
        normal_var,
        normal_sign,
        delta_c_minus,
        0.0,
        0.0,
        scale,
    );
    if !admissible(target) {
        INADMISSIBLE.fetch_add(1, Ordering::Relaxed);
        return interior;
    }
    APPLIED.fetch_add(1, Ordering::Relaxed);
    target
}

/// the boundary data a characteristic inflow face carries.
#[derive(Clone, Copy, Debug)]
pub struct InflowFace {
    /// the velocity component normal to the face: 1 for a vertical face,
    /// 2 for a horizontal one.
    pub normal_var: usize,
    /// the outward normal's sign along that component: -1 for the west and
    /// south faces, +1 for the east and north faces.
    pub normal_sign: f64,
    /// the reservoir pressure.
    pub p_reservoir: f64,
    /// the reservoir temperature.
    pub t_reservoir: f64,
    /// the gas constant.
    pub gas_const: f64,
    /// the Rudy-Strikwerda under-relaxation factor.
    pub sigma: f64,
}

/// the ghost state for a subsonic characteristic inflow.
///
/// at a subsonic inflow face three characteristic families travel into the
/// domain: the acoustic family `u_n - c`, the entropy family and the shear
/// family. the outgoing family is the other acoustic one, `u_n + c`, which
/// is extrapolated from the interior, so a wave leaving through the face
/// leaves without being reflected.
///
/// the entropy and shear families are set from the reservoir, because they
/// carry the mass and the tangential momentum the boundary must supply. the
/// incoming acoustic family is set to the target's value, so the acoustic
/// wave entering the domain is imposed rather than reflected.
///
/// the reservoir is expanded isentropically to the local interior pressure,
/// which gives the target density, temperature and speed. the target's
/// incoming characteristic is `C_minus = p - rho c u_n` in the outward
/// frame, which at the west face reads `p + rho c u`.
///
/// `normal_var` selects the velocity component normal to the face: 1 for a
/// vertical face, 2 for a horizontal one. `normal_sign` is the outward
/// normal's sign along that component: -1 for the west and south faces, +1
/// for the east and north faces.
pub fn inflow_ghost(interior: Prim2d, face: &InflowFace, l_ref: f64, dt: f64) -> Prim2d {
    let InflowFace {
        normal_var,
        normal_sign,
        p_reservoir,
        t_reservoir,
        gas_const,
        sigma,
    } = *face;
    let (rho, u, v, p) = (interior.rho, interior.u, interior.v, interior.p);
    if !(rho.is_finite() && p.is_finite() && rho > 0.0 && p > 0.0) {
        return interior;
    }
    let c = sound_speed(rho, p);
    // the outward normal points out of the domain, so the frame's normal
    // velocity carries that face's sign.
    let frame_normal = normal_sign * if normal_var == 1 { u } else { v };
    let frame_tangential = if normal_var == 1 { v } else { u };
    let mach = frame_normal / c;

    if mach.abs() >= 1.0 {
        SUPERSONIC.fetch_add(1, Ordering::Relaxed);
        return interior;
    }

    // the flow must enter the domain through an inflow face. in the
    // outward-normal frame the normal velocity is negative when the flow
    // enters, so a positive frame normal means the flow is leaving
    // through a face configured as an inflow.
    if frame_normal >= 0.0 {
        REVERSED.fetch_add(1, Ordering::Relaxed);
        return interior;
    }

    // the target is the reservoir expanded isentropically to the local
    // interior pressure.
    let p_target = p;
    let cp = GAMMA * gas_const / (GAMMA - 1.0);
    let pr = (p_target / p_reservoir).clamp(1e-9, 1.0);
    let t_target = t_reservoir * pr.powf((GAMMA - 1.0) / GAMMA);
    let rho_target = p_target / (gas_const * t_target.max(1.0));
    if !(rho_target.is_finite() && rho_target > 0.0) {
        INADMISSIBLE.fetch_add(1, Ordering::Relaxed);
        return interior;
    }
    let c_target = sound_speed(rho_target, p_target);
    // the reservoir speed from its total enthalpy, along the interior
    // flow direction.
    let speed = (2.0 * cp * (t_reservoir - t_target)).max(0.0).sqrt();
    let interior_speed = (frame_normal * frame_normal + frame_tangential * frame_tangential).sqrt();
    let normal_target = if interior_speed > 1e-12 {
        speed * frame_normal / interior_speed
    } else {
        speed
    };

    // the incoming acoustic family is `C_minus = p - rho c u_n` in the
    // outward frame at every face, including this one.
    let c_minus_target = incoming_acoustic(p_target, rho_target, c_target, normal_target);
    let c_minus_interior = incoming_acoustic(p, rho, c, frame_normal);
    let delta_c_minus = c_minus_target - c_minus_interior;

    // the contact family is incoming at an inflow, so it carries the
    // reservoir's state. its characteristic variable is `w = dp - c^2 drho`.
    let w_entropy_target = p_target - c * c * rho_target;
    let w_entropy_interior = p - c * c * rho;
    let delta_w_entropy = w_entropy_target - w_entropy_interior;

    // the reservoir carries no tangential momentum.
    let delta_u_t = -frame_tangential;

    let scale = relaxation_fraction(sigma, c, mach, l_ref, dt);
    let target = ghost_from_increments(
        interior,
        normal_var,
        normal_sign,
        delta_c_minus,
        delta_w_entropy,
        delta_u_t,
        scale,
    );
    if !admissible(target) {
        INADMISSIBLE.fetch_add(1, Ordering::Relaxed);
        return interior;
    }
    APPLIED.fetch_add(1, Ordering::Relaxed);
    target
}

/// builds the ghost from the characteristic increments.
///
/// the jump from the interior cell to the ghost cell decomposes into the
/// four linearized-euler families:
///
/// ```text
///  a_minus  = dp - rho c du_n     (the acoustic family `u_n - c`)
///  a_plus   = dp + rho c du_n     (the acoustic family `u_n + c`)
///  a_entropy = dp - c^2 drho      (the contact family)
///  a_shear  = du_t                (the shear family)
/// ```
///
/// the outgoing family is extrapolated, so its amplitude across the jump is
/// zero. the incoming acoustic family carries `delta_c_minus`, so adding
/// the two gives `2 dp = delta_c_minus`. the contact and shear families
/// carry the increments the boundary imposes, and they are not scaled by
/// the relaxation, because the Rudy-Strikwerda source acts on the incoming
/// acoustic characteristic alone.
///
/// `scale` is the relaxation fraction applied to the incoming acoustic
/// increment.
fn ghost_from_increments(
    interior: Prim2d,
    normal_var: usize,
    normal_sign: f64,
    delta_c_minus: f64,
    delta_w_entropy: f64,
    delta_u_t: f64,
    scale: f64,
) -> Prim2d {
    let (rho, u, v, p) = (interior.rho, interior.u, interior.v, interior.p);
    let c = sound_speed(rho, p);
    let dp = scale * delta_c_minus / 2.0;
    let du_n = -scale * delta_c_minus / (2.0 * rho * c);
    let drho = (dp - delta_w_entropy) / (c * c);
    let mut out = interior;
    out.rho = rho + drho;
    out.p = p + dp;
    if normal_var == 1 {
        out.u = u + normal_sign * du_n;
        out.v = v + delta_u_t;
    } else {
        out.v = v + normal_sign * du_n;
        out.u = u + delta_u_t;
    }
    out
}

/// whether a ghost state is admissible: finite, positive density and
/// pressure.
fn admissible(state: Prim2d) -> bool {
    state.rho.is_finite()
        && state.p.is_finite()
        && state.u.is_finite()
        && state.v.is_finite()
        && state.rho > 0.0
        && state.p > 0.0
}
