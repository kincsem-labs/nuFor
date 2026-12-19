//! diagnostic probe for the near-wall odd-even (checkerboard) mode in the
//! sa flat-plate march: reproduces the accepted plate setup (clustered
//! wall-normal grid, blasius profile inflow, coupled heun sa step) and
//! measures the alternating residual of the inner-scaled velocity column
//! plus the turbulence fields that feed it, at checkpoint cadence.
//!
//! usage:
//!   sa_uplus_probe <nx> <ny> <first_cell> <growth> <t_end> <threads> \
//!       <outdir> [march|bench N|perturb]
//!
//! modes:
//!   march    (default) march to t_end, dumping station profiles + scores
//!   bench N  run N steps and print the step rate
//!   perturb  march to t_end, inject a coherent even-odd u perturbation in
//!            the log band, then keep marching and track whether the mode
//!            grows (the discrete operator sustains it) or decays (the
//!            march had left a transient remnant behind). tracks for
//!            UP_TRACK timescales beyond t_end (default 1.5).
//!
//! env knobs (ablation switches, all default to the study configuration):
//!   UP_MUSCL=0        first-order reconstruction (no muscl, no limiter)
//!   UP_MUFAC=S        scale the working viscosity mu by S (S<1 pushes the
//!                     march to higher Re on the identical grid; default 1.0
//!                     is bit-identical to the canonical study setup, and
//!                     the checkpoint header records the factor so a stale
//!                     ckpt from another factor starts fresh instead of
//!                     resuming under the wrong fluid)
//!   UP_FIRSTCELL=S    scale first_cell by S
//!   UP_GROWTH=G       override the growth ratio
//!   UP_NT0=1          seed nu_tilde at zero: laminar control through the
//!                     identical coupled march (eddy viscosity and sa source
//!                     vanish identically when nu_tilde is zero)
//!   UP_PFILT=even_odd production-shear sampler ablation arm: filters the
//!                     velocity samples feeding the sa production shear
//!                     (binomial wall-normal step) against the diagnosed
//!                     near-wall u+ checkerboard; unset keeps bare centered
//!                     sampling (the historical numerics)
//!
//! resumes from <outdir>/ckpt.bin when present (magic UPPRKPT1, geometry
//! and clustering recorded in the header; a mismatched header starts fresh).
//! output: <outdir>/probe.jsonl (one json object per checkpoint) and
//! PROBE-lines on stdout for tail-driven monitoring.

use std::io::Write;
use std::path::Path;
use std::sync::Arc;

use nufor_core::{
    advance2d_sa_rk2_par, cons_to_prim2d, eddy_viscosity, prim_to_cons2d, source, stretched_grid2d,
    wall_distance2d, Bc2d, BlasiusProfile, Boundaries2d, Clustering, ConservedState2d,
    InflowProfile, SaParams, StepConfig, TurbState, C_W1,
};

const GAMMA: f64 = 1.4;
const U_INF: f64 = 0.2;
const MU_BASE: f64 = 4.8e-7;
/// UP_MUFAC scales the working viscosity; 1.0 (the default) is the
/// canonical study fluid and multiplies out bit-exactly.
fn mu() -> f64 {
    MU_BASE * env_f("UP_MUFAC", 1.0)
}
const RHO: f64 = 1.0;
const P_INF: f64 = 1.0;
const Y_TOP: f64 = 0.35;
/// stations along the plate, in x, where profiles are banked (the grid
/// convergence study sampled these three).
const STATIONS: [f64; 3] = [0.24, 0.60, 1.08];
/// the log band scored for the canonical metric (inner-scaled window).
const SCORE_YPLUS: (f64, f64) = (30.0, 300.0);

struct ProbeCfg {
    nx: usize,
    ny: usize,
    first_cell: f64,
    growth: f64,
    t_end: f64,
    threads: usize,
}

fn env_f(key: &str, default: f64) -> f64 {
    std::env::var(key)
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(default)
}

/// UP_PFILT selects the production-shear sampler for both arms of an
/// ablation pair: "even_odd" enables the binomial filter, anything else
/// (the default) keeps the historical bare centered sampling.
fn env_production_filter() -> nufor_core::ProductionFilter {
    match std::env::var("UP_PFILT").as_deref() {
        Ok("even_odd") => nufor_core::ProductionFilter::EvenOdd,
        _ => nufor_core::ProductionFilter::Off,
    }
}

fn make_grid(cfg: &ProbeCfg) -> nufor_core::Grid2d {
    stretched_grid2d(
        cfg.nx,
        0.0,
        1.2,
        cfg.ny,
        0.0,
        Y_TOP,
        Clustering {
            first_cell: cfg.first_cell,
            growth: cfg.growth,
        },
    )
    .unwrap()
}

fn make_bc() -> Boundaries2d {
    let nu = mu() / RHO;
    let p = BlasiusProfile::new(U_INF, nu, -0.2)
        .unwrap()
        .anchored_at(0.0)
        .unwrap();
    Boundaries2d {
        west: Bc2d::ProfileInflow {
            profile: Arc::new(InflowProfile::Blasius(p)),
            rho: RHO,
            p: P_INF,
        },
        east: Bc2d::SupersonicOutflow,
        south: Bc2d::NoSlipWall,
        north: Bc2d::SupersonicOutflow,
    }
}

fn make_initial(g: &nufor_core::Grid2d) -> (ConservedState2d, TurbState) {
    let n = g.nx * g.ny;
    let nu = mu() / RHO;
    let et = vec![P_INF / (GAMMA - 1.0) + 0.5 * U_INF * U_INF; n];
    let (mx, my, e) = prim_to_cons2d(&vec![RHO; n], &vec![U_INF; n], &vec![0.0; n], &et).unwrap();
    let st = ConservedState2d {
        rho: vec![RHO; n],
        mx,
        my,
        e,
    };
    let bc = make_bc();
    // UP_NT0=1 seeds nu_tilde at exactly zero: the sa source then vanishes
    // identically (production scales with nu_tilde, destruction too), the
    // eddy viscosity reads zero, and the coupled march reduces to the
    // laminar mean flow on the identical code path. the control arm for the
    // checkerboard: if the mode appears here it does not need turbulence.
    let nt_seed = if env_f("UP_NT0", 0.0) > 0.5 {
        0.0
    } else {
        3.0 * nu
    };
    let turb = TurbState {
        nu_tilde: vec![nt_seed; n],
        d: wall_distance2d(g, &bc, Y_TOP),
        params: SaParams {
            mu: mu(),
            pr: 0.72,
            pr_t: 0.9,
            nu_tilde_inf: 3.0 * nu,
            production_filter: env_production_filter(),
        },
    };
    (st, turb)
}

/// the discrete wall shear derivative the solver's cf reporting uses:
/// quadratic-consistent two-point derivative at the wall plane.
fn wall_du(g: &nufor_core::Grid2d, u: &[f64], i: usize) -> f64 {
    let (y0, y1) = (g.centers_y[i], g.centers_y[g.nx + i]);
    let y_wall = g.ymin;
    let (u0, u1) = (u[i], u[g.nx + i]);
    let w0 = (y_wall - y1) / ((y0 - y_wall) * (y0 - y1));
    let w1 = (y_wall - y0) / ((y1 - y_wall) * (y1 - y0));
    u0 * w0 + u1 * w1
}

/// signed odd-even mode strength of a column over rows [j0, j1):
/// (mean odd minus mean even) and the same over twice the pair mean, so
/// the relative form matches the percent convention the grid study used.
fn mode_strength(col: &[f64], j0: usize, j1: usize) -> (f64, f64, f64) {
    let mut so = 0.0;
    let mut no = 0usize;
    let mut se = 0.0;
    let mut ne = 0usize;
    for (j, &v) in col.iter().enumerate().take(j1).skip(j0) {
        if j % 2 == 0 {
            se += v;
            ne += 1;
        } else {
            so += v;
            no += 1;
        }
    }
    if no == 0 || ne == 0 {
        return (0.0, 0.0, 0.0);
    }
    let (mo, me) = (so / no as f64, se / ne as f64);
    let mean = 0.5 * (mo + me);
    (
        mo - me,
        mean,
        if mean > 0.0 { (mo - me) / mean } else { 0.0 },
    )
}

/// fraction of adjacent pairs in [j0,j1) whose difference flips sign
/// against the previous nonzero difference: ~1 for a perfect alternating
/// mode, ~0.5 for a smooth profile.
fn alternation_fraction(col: &[f64], j0: usize, j1: usize) -> f64 {
    let mut flips = 0;
    let mut total = 0;
    let mut prev: Option<f64> = None;
    for j in j0 + 1..j1 {
        let dd = col[j] - col[j - 1];
        if let Some(p) = prev {
            if (dd > 0.0 && p < 0.0) || (dd < 0.0 && p > 0.0) {
                flips += 1;
            }
            total += 1;
        }
        if dd != 0.0 {
            prev = Some(dd);
        }
    }
    if total == 0 {
        0.5
    } else {
        flips as f64 / total as f64
    }
}

/// per-column statistics: the canonical detrended alternating-residual
/// score over the full column and over the log band, the signed odd-even
/// mode strength, and the sign-alternation fraction. `signed_field` picks
/// the normalization for fields that cross zero (production, destruction):
/// the absolute mean replaces the plain mean there.
#[derive(Default, Clone)]
struct ColStats {
    values: Vec<f64>,
    score_full: f64,
    score_band: f64,
    mode_signed: f64,
    mode_rel: f64,
    alternation: f64,
    mean: f64,
}

fn col_stats(values: &[f64], band: Option<(usize, usize)>, signed_field: bool) -> ColStats {
    let score_full = if signed_field {
        centered_score(values)
    } else {
        nufor_core::uplus_metric::alternating_amplitude(values)
    };
    let (jb0, jb1) = band.unwrap_or((0, values.len()));
    let score_band = if jb1 > jb0 + 2 {
        if signed_field {
            centered_score(&values[jb0..jb1])
        } else {
            nufor_core::uplus_metric::alternating_amplitude(&values[jb0..jb1])
        }
    } else {
        score_full
    };
    let (diff, mean, rel) = mode_strength(values, jb0, jb1.max(jb0 + 2));
    ColStats {
        values: values.to_vec(),
        score_full,
        score_band,
        mode_signed: diff,
        mode_rel: rel,
        alternation: alternation_fraction(values, jb0, jb1.max(jb0 + 2)),
        mean,
    }
}

/// second-difference rms relative to twice the absolute mean: the metric's
/// shape for fields that legitimately cross zero.
fn centered_score(col: &[f64]) -> f64 {
    let n = col.len();
    if n < 3 {
        return 0.0;
    }
    let absmean = col.iter().map(|x| x.abs()).sum::<f64>() / n as f64;
    let mut amp = 0.0;
    let mut cnt = 0usize;
    for j in 1..n - 1 {
        amp += (col[j] - 0.5 * (col[j - 1] + col[j + 1])).abs();
        cnt += 1;
    }
    if absmean <= 0.0 || cnt == 0 {
        0.0
    } else {
        amp / cnt as f64 / (2.0 * absmean)
    }
}

fn station_index(g: &nufor_core::Grid2d, x: f64) -> usize {
    let mut best = 0usize;
    let mut bd = f64::MAX;
    for (i, &cx) in g.centers_x.iter().enumerate() {
        let d = (cx - x).abs();
        if d < bd {
            bd = d;
            best = i;
        }
    }
    best
}

#[derive(Default)]
struct StationDump {
    cf: f64,
    u_star: f64,
    u_col: ColStats,
    nt_col: ColStats,
    mut_col: ColStats,
    prod_col: ColStats,
    destr_col: ColStats,
    u_raw: Vec<f64>,
}

fn station_profile(
    g: &nufor_core::Grid2d,
    st: &ConservedState2d,
    turb: &TurbState,
    i: usize,
    u_star_mid: f64,
) -> StationDump {
    let (u, v, _et) = cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).unwrap();
    let du = wall_du(g, &u, i);
    let cf = 2.0 * mu() * du / (RHO * U_INF * U_INF);
    let u_star = (mu() * du / RHO).max(1e-30).sqrt();
    let nu = mu() / RHO;
    // band rows from the mid-domain u_star so the window is grid-wide
    // consistent (the canonical score itself is scale-invariant).
    let mut jb0 = 0usize;
    let mut jb1 = g.ny;
    let (lo, hi) = SCORE_YPLUS;
    let mut lo_set = false;
    for j in 0..g.ny {
        let yp = g.centers_y[j * g.nx + i] * u_star_mid / nu;
        if !lo_set && yp >= lo {
            jb0 = j;
            lo_set = true;
        }
        if yp <= hi {
            jb1 = j + 1;
        }
    }
    let band = if jb1 > jb0 + 2 {
        Some((jb0, jb1))
    } else {
        None
    };

    let mut cols_u = vec![0.0; g.ny];
    let mut cols_nt = vec![0.0; g.ny];
    let mut cols_mut = vec![0.0; g.ny];
    let mut cols_prod = vec![0.0; g.ny];
    let mut cols_destr = vec![0.0; g.ny];
    for j in 0..g.ny {
        let c = j * g.nx + i;
        let rho = st.rho[c];
        let nt = turb.nu_tilde[c];
        let d = turb.d[c];
        // vorticity with the same stencil family the sa source uses:
        // centered in x (uniform axis), three-point lagrange in y on true
        // positions (the grid is stretched in y). the x term is tiny on the
        // plate but computed rather than dropped so the reported production
        // matches what the transport sees.
        let ip = if i + 1 < g.nx { i + 1 } else { i };
        let im = if i == 0 { 0 } else { i - 1 };
        let dx_eff = g.centers_x[j * g.nx + ip] - g.centers_x[j * g.nx + im];
        let dvdx = if dx_eff > 0.0 {
            (v[j * g.nx + ip] - v[j * g.nx + im]) / dx_eff
        } else {
            0.0
        };
        // three-point lagrange in y at true positions, with the wall-side
        // neighbor reflected across the domain face exactly like the sa
        // transport's stencil (turb2d::vorticity), so a degenerate
        // duplicate position can never divide by zero.
        let jm = if j >= 1 { j - 1 } else { j };
        let jd = if j + 1 < g.ny { j + 1 } else { j };
        let yc = g.centers_y[j * g.nx + i];
        let yl = if j >= 1 {
            g.centers_y[jm * g.nx + i]
        } else {
            2.0 * g.faces_y[0] - g.centers_y[g.nx + i]
        };
        let yu = if j + 1 < g.ny {
            g.centers_y[jd * g.nx + i]
        } else {
            2.0 * g.faces_y[g.ny] - g.centers_y[(g.ny - 1) * g.nx + i]
        };
        let ul = u[jm * g.nx + i];
        let uc = u[j * g.nx + i];
        let uu = u[jd * g.nx + i];
        let w_l = (yc - yu) / ((yl - yc) * (yl - yu));
        let w_c = (2.0 * yc - yl - yu) / ((yc - yl) * (yc - yu));
        let w_u = (yc - yl) / ((yu - yl) * (yu - yc));
        let dudy = ul * w_l + uc * w_c + uu * w_u;
        let s_local = (dvdx - dudy).abs();
        let src = source(nt, s_local, d, nu, 0.0, rho);
        let r = nufor_core::r_func(nt, nufor_core::stilde(nt, s_local, d, nu), d);
        let destr = C_W1 * nufor_core::fw(r) * nt * nt / (d * d).max(1e-24);
        cols_u[j] = u[c];
        cols_nt[j] = nt;
        cols_mut[j] = eddy_viscosity(rho, nt, nu) / mu();
        cols_prod[j] = src + destr; // production alone
        cols_destr[j] = -destr;
    }
    let uplus: Vec<f64> = cols_u.iter().map(|&x| x / u_star).collect();
    StationDump {
        cf,
        u_star,
        u_col: col_stats(&uplus, band, false),
        nt_col: col_stats(&cols_nt, band, false),
        mut_col: col_stats(&cols_mut, band, false),
        prod_col: col_stats(&cols_prod, band, true),
        destr_col: col_stats(&cols_destr, band, true),
        u_raw: cols_u,
    }
}

/// mid-band mean cf against the schlichting power law over the sampled
/// stations: the integrated-force sanity quantity.
fn band_cf(dumps: &[(usize, StationDump)], g: &nufor_core::Grid2d) -> f64 {
    let mut sum = 0.0;
    let mut n = 0usize;
    for &(i, ref d) in dumps {
        let re_x = RHO * U_INF * g.centers_x[i] / mu();
        let corr = 0.0592 * re_x.powf(-0.2);
        sum += d.cf / corr;
        n += 1;
    }
    if n == 0 {
        0.0
    } else {
        sum / n as f64
    }
}

fn ckpt_path(outdir: &str) -> String {
    format!("{outdir}/ckpt.bin")
}

fn save_ckpt(
    outdir: &str,
    cfg: &ProbeCfg,
    t: f64,
    steps: u64,
    st: &ConservedState2d,
    turb: &TurbState,
) {
    let n = cfg.nx * cfg.ny;
    let mut buf: Vec<u8> = Vec::with_capacity(40 * n + 128);
    buf.extend_from_slice(b"UPPRKPT1");
    buf.extend_from_slice(&(cfg.nx as u64).to_le_bytes());
    buf.extend_from_slice(&(cfg.ny as u64).to_le_bytes());
    buf.extend_from_slice(&steps.to_le_bytes());
    buf.extend_from_slice(&t.to_le_bytes());
    buf.extend_from_slice(&cfg.first_cell.to_le_bytes());
    buf.extend_from_slice(&cfg.growth.to_le_bytes());
    // the working viscosity rides in the header: a checkpoint taken under
    // one UP_MUFAC must never resume under another.
    buf.extend_from_slice(&mu().to_le_bytes());
    for arr in [&st.rho, &st.mx, &st.my, &st.e, &turb.nu_tilde] {
        for x in arr {
            buf.extend_from_slice(&x.to_le_bytes());
        }
    }
    std::fs::write(ckpt_path(outdir), buf).expect("write ckpt");
}

fn load_ckpt(
    outdir: &str,
    cfg: &ProbeCfg,
    g: &nufor_core::Grid2d,
) -> Option<(f64, u64, ConservedState2d, TurbState)> {
    let buf = std::fs::read(Path::new(&ckpt_path(outdir))).ok()?;
    let n = cfg.nx * cfg.ny;
    // header carries the working viscosity since UP_MUFAC landed; older
    // 56-byte-header checkpoints fall out on the length check below.
    if buf.len() < 64 + 40 * n || &buf[0..8] != b"UPPRKPT1" {
        return None;
    }
    let nx = u64::from_le_bytes(buf[8..16].try_into().unwrap()) as usize;
    let ny = u64::from_le_bytes(buf[16..24].try_into().unwrap()) as usize;
    let fc = f64::from_le_bytes(buf[40..48].try_into().unwrap());
    let gr = f64::from_le_bytes(buf[48..56].try_into().unwrap());
    let mu_ckpt = f64::from_le_bytes(buf[56..64].try_into().unwrap());
    if nx != cfg.nx
        || ny != cfg.ny
        || (fc - cfg.first_cell).abs() > 1e-15
        || (gr - cfg.growth).abs() > 1e-12
        || (mu_ckpt - mu()).abs() > 1e-18
    {
        eprintln!("PROBE ckpt geometry/clustering/mu mismatch ({nx}x{ny} fc={fc} gr={gr} mu={mu_ckpt:.3e} vs {}x{} fc={} gr={} mu={:.3e}), starting fresh", cfg.nx, cfg.ny, cfg.first_cell, cfg.growth, mu());
        return None;
    }
    let steps = u64::from_le_bytes(buf[24..32].try_into().unwrap());
    let t = f64::from_le_bytes(buf[32..40].try_into().unwrap());
    let mut off = 64usize;
    let mut take = |count: usize| -> Vec<f64> {
        let mut v = Vec::with_capacity(count);
        for _ in 0..count {
            v.push(f64::from_le_bytes(buf[off..off + 8].try_into().unwrap()));
            off += 8;
        }
        v
    };
    let rho = take(n);
    let mx = take(n);
    let my = take(n);
    let e = take(n);
    let nt = take(n);
    let st = ConservedState2d { rho, mx, my, e };
    let bc = make_bc();
    let turb = TurbState {
        nu_tilde: nt,
        d: wall_distance2d(g, &bc, Y_TOP),
        params: SaParams {
            mu: mu(),
            pr: 0.72,
            pr_t: 0.9,
            nu_tilde_inf: 3.0 * mu() / RHO,
            production_filter: env_production_filter(),
        },
    };
    Some((t, steps, st, turb))
}

fn arr_json(v: &[f64]) -> String {
    let parts: Vec<String> = v.iter().map(|x| format!("{x:.6e}")).collect();
    format!("[{}]", parts.join(","))
}

fn col_json(c: &ColStats) -> String {
    format!(
        "{{\"score_full\":{:.6e},\"score_band\":{:.6e},\"mode_signed\":{:.6e},\"mode_rel\":{:.6e},\"alternation\":{:.4},\"mean\":{:.6e},\"values\":{}}}",
        c.score_full, c.score_band, c.mode_signed, c.mode_rel, c.alternation, c.mean,
        arr_json(&c.values)
    )
}

fn append_line(outdir: &str, line: &str) {
    let path = format!("{outdir}/probe.jsonl");
    let mut f = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&path)
        .unwrap();
    writeln!(f, "{line}").unwrap();
}

fn dump(
    outdir: &str,
    tag: &str,
    t: f64,
    rate: f64,
    g: &nufor_core::Grid2d,
    st: &ConservedState2d,
    turb: &TurbState,
) {
    let idx: Vec<usize> = STATIONS.iter().map(|&x| station_index(g, x)).collect();
    // mid-domain u_star sets the band window consistently across dumps.
    let (u_all, _, _) = cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).unwrap();
    let du_mid = wall_du(g, &u_all, g.nx / 2);
    let u_star_mid = (mu() * du_mid / RHO).max(1e-30).sqrt();
    let dumps: Vec<(usize, StationDump)> = idx
        .iter()
        .map(|&i| (i, station_profile(g, st, turb, i, u_star_mid)))
        .collect();
    let ratio = band_cf(&dumps, g);
    let mut line = format!(
        "{{\"tag\":\"{tag}\",\"t\":{t:.6},\"rate\":{rate:.6e},\"cf_ratio_mid\":{ratio:.6},\"u_star_mid\":{u_star_mid:.6e},\"stations\":["
    );
    for (k, (i, d)) in dumps.iter().enumerate() {
        if k > 0 {
            line.push(',');
        }
        line.push_str(&format!(
            "{{\"i\":{i},\"x\":{:.6},\"cf\":{:.6e},\"u_star\":{:.6e},\"u\":{},\"nu_tilde\":{},\"mu_t_ratio\":{},\"prod\":{},\"destr\":{},\"u_raw\":{}}}",
            g.centers_x[*i], d.cf, d.u_star,
            col_json(&d.u_col), col_json(&d.nt_col), col_json(&d.mut_col),
            col_json(&d.prod_col), col_json(&d.destr_col), arr_json(&d.u_raw)
        ));
    }
    line.push_str("]}");
    append_line(outdir, &line);
    // per-row grid metadata once per dump (parity analysis maps rows to it).
    let mut meta = format!("{{\"tag\":\"{tag}\",\"t\":{t:.6},\"rows\":[");
    for j in 0..g.ny {
        if j > 0 {
            meta.push(',');
        }
        let c = j * g.nx + g.nx / 2;
        meta.push_str(&format!(
            "{{\"j\":{j},\"y\":{:.6e},\"dy\":{:.6e},\"yp\":{:.4},\"d_wall\":{:.6e},\"dy_over_nu_star\":{:.4}}}",
            g.centers_y[c], g.dys[j],
            g.centers_y[c] * u_star_mid / (mu() / RHO),
            turb.d[c],
            // cell height in viscous lengths: dy / (nu/u*)
            g.dys[j] * u_star_mid / (mu() / RHO)
        ));
    }
    meta.push_str("]}");
    append_line(outdir, &meta);
    let summary: Vec<String> = dumps
        .iter()
        .map(|(i, d)| {
            format!(
                "x={:.2} cf={:.4e} u+score full={:.4} band={:.4} mode_rel={:+.3} alt={:.2} | nt band={:.4} alt={:.2} | mu_t band={:.4} alt={:.2}",
                g.centers_x[*i], d.cf, d.u_col.score_full, d.u_col.score_band,
                d.u_col.mode_rel, d.u_col.alternation,
                d.nt_col.score_band, d.nt_col.alternation,
                d.mut_col.score_band, d.mut_col.alternation
            )
        })
        .collect();
    println!(
        "PROBE {tag} t={t:.4} rate={rate:.3e} cf_mid_ratio={ratio:.4} | {}",
        summary.join(" | ")
    );
}

fn inject_perturbation(
    g: &nufor_core::Grid2d,
    st: &mut ConservedState2d,
    u_star: f64,
    eps: f64,
) -> usize {
    let nu = mu() / RHO;
    let (lo, hi) = SCORE_YPLUS;
    let mut touched = 0usize;
    for j in 0..g.ny {
        let c = j * g.nx + g.nx / 2;
        let yp = g.centers_y[c] * u_star / nu;
        if yp >= lo && yp <= hi {
            let s = if j % 2 == 0 { 1.0 } else { -1.0 };
            for i in 0..g.nx {
                let k = j * g.nx + i;
                st.mx[k] += eps * U_INF * st.rho[k] * s;
            }
            touched += 1;
        }
    }
    touched
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 8 {
        eprintln!(
            "usage: sa_uplus_probe <nx> <ny> <first_cell> <growth> <t_end> <threads> <outdir> [march|bench N|perturb]"
        );
        std::process::exit(2);
    }
    let first_cell = env_f("UP_FIRSTCELL", 1.0) * args[3].parse::<f64>().unwrap();
    let growth = env_f("UP_GROWTH", args[4].parse::<f64>().unwrap());
    let cfg = ProbeCfg {
        nx: args[1].parse().unwrap(),
        ny: args[2].parse().unwrap(),
        first_cell,
        growth,
        t_end: args[5].parse().unwrap(),
        threads: args[6].parse().unwrap(),
    };
    let outdir = args[7].clone();
    std::fs::create_dir_all(&outdir).unwrap();
    let mode = args.get(8).map(|s| s.as_str()).unwrap_or("march");
    let muscl = env_f("UP_MUSCL", 1.0) > 0.5;
    println!(
        "PROBE cfg {}x{} first_cell={:.3e} growth={:.3} t_end={} threads={} muscl={} mode={mode}",
        cfg.nx, cfg.ny, cfg.first_cell, cfg.growth, cfg.t_end, cfg.threads, muscl
    );

    let g = make_grid(&cfg);
    let bc = make_bc();
    let cfg_step = StepConfig {
        gamma: GAMMA,
        cfl: 0.3,
        muscl,
        nthreads: cfg.threads,
    };

    if mode == "bench" {
        let nsteps: u64 = args.get(9).unwrap().parse().unwrap();
        let (mut st, mut turb) = make_initial(&g);
        let t0 = std::time::Instant::now();
        for _ in 0..nsteps {
            advance2d_sa_rk2_par(&mut st, &mut turb, &g, &bc, cfg_step).unwrap();
        }
        let el = t0.elapsed().as_secs_f64();
        println!(
            "BENCH steps={nsteps} secs={el:.2} rate={:.1} steps/s",
            nsteps as f64 / el
        );
        return;
    }

    let perturb = mode == "perturb";
    let track_len = env_f("UP_TRACK", 1.5);
    let (t, steps, st, turb) = match load_ckpt(&outdir, &cfg, &g) {
        Some((t, steps, st, turb)) => {
            println!("PROBE resumed t={t:.4} steps={steps}");
            (t, steps, st, turb)
        }
        None => {
            let (st, turb) = make_initial(&g);
            (0.0, 0u64, st, turb)
        }
    };
    let mut st = st;
    let mut turb = turb;
    let mut t = t;
    let mut steps = steps;
    let mut prev_mx = st.mx.clone();
    let mut dt_acc = 0.0f64;

    let ckpt_every = 0.25f64;
    let dump_every = if perturb { 0.25 } else { 0.5 };
    let mut next_dump = (t / dump_every).floor() * dump_every + dump_every;
    let mut next_ckpt = t + ckpt_every;
    let mut injected = false;
    // an INJECT_NOW marker in the output dir injects the perturbation on
    // the first step after resume, letting controlled ablation pairs start
    // from a shared converged checkpoint at any t.
    let inject_now = Path::new(&format!("{outdir}/INJECT_NOW")).exists();
    let inject_at = if inject_now { t } else { cfg.t_end };
    let target = if perturb {
        inject_at + track_len
    } else {
        cfg.t_end
    };
    while t < target {
        let dt = advance2d_sa_rk2_par(&mut st, &mut turb, &g, &bc, cfg_step).unwrap();
        t += dt;
        steps += 1;
        dt_acc += dt;
        if perturb && !injected && t >= inject_at {
            let (u, _, _) = cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).unwrap();
            let du = wall_du(&g, &u, g.nx / 2);
            let u_star = (mu() * du / RHO).max(1e-30).sqrt();
            let rows = inject_perturbation(&g, &mut st, u_star, 0.02);
            println!("PROBE perturb injected t={t:.4} rows={rows} eps=0.02 u_star={u_star:.4e}");
            injected = true;
        }
        if t >= next_ckpt {
            save_ckpt(&outdir, &cfg, t, steps, &st, &turb);
            next_ckpt = t + ckpt_every;
        }
        if t >= next_dump {
            // global relative momentum rate: how close to steady the field
            // is, the discriminator between sustained mode and stale remnant.
            let dm: f64 = st
                .mx
                .iter()
                .zip(prev_mx.iter())
                .map(|(a, b)| (a - b).abs())
                .sum();
            let mabs: f64 = st.mx.iter().map(|x| x.abs()).sum();
            let rate = if dt_acc > 0.0 && mabs > 0.0 {
                dm / (dt_acc * mabs)
            } else {
                0.0
            };
            dump(
                &outdir,
                if perturb { "perturb-track" } else { "march" },
                t,
                rate,
                &g,
                &st,
                &turb,
            );
            prev_mx = st.mx.clone();
            dt_acc = 0.0;
            next_dump += dump_every;
        }
        if steps % 50000 == 0 {
            println!("PROBE alive t={t:.4} steps={steps} dt={dt:.3e}");
        }
    }
    dump(&outdir, "final", t, 0.0, &g, &st, &turb);
    save_ckpt(&outdir, &cfg, t, steps, &st, &turb);
    println!("PROBE done t={t:.4} steps={steps}");
}
