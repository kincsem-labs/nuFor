//! command-line driver for nuFor: build, run, restart, serve, and export a 1D Euler case.
//!
//! `serve` hosts a minimal web ui skeleton: one page plus the snapshot as json,
//! ready for a real front end to be designed against the same data api.

use std::path::{Path, PathBuf};
use std::time::Instant;

use nufor_config::{
    load_case_config, BoundaryKind, CaseConfig, Equations, InflowProfileSpec, InitialCondition,
    Mesh, OutputFormat, Reconstruction, Turbulence,
};
use nufor_core::ffi_mpi::{
    march_comb_2d_mpi, march_euler2d_mpi, march_park5_2d_mpi_body, march_perfect2d_mpi,
    march_perfect_rans2d_mpi, march_perfect_viscous2d_mpi, march_rans2d_mpi, march_viscous2d_mpi,
    mpi_bcast_state, mpi_launched, mpi_rank, mpi_shutdown,
};
use nufor_core::{
    advance2d_axi_lts, advance2d_axi_rk2, advance2d_model_rk2, advance2d_model_visc_rk2,
    advance2d_sa_lts, advance2d_sa_model_rk2, advance3d_rk2, advance_ugrid, advance_ugrid_recon,
    apply_solid_combustion, apply_solid_fn, apply_solid_ref, body_cache, cons_to_prim2d,
    eos_pressure2d, euler_solve, face_flow_area, grid1d, grid2d, grid3d, prim_to_cons,
    prim_to_cons2d, prim_to_cons3d, read_restart, read_restart2d, read_restart2d_species,
    render_png, wall_distance2d, write_csv, write_h5, write_restart, write_restart2d,
    write_restart2d_aux, write_restart2d_species, write_vtk, write_vtk2d_combustion,
    write_vtk2d_model, write_vtk2d_park5, write_vtk3d, Bc2d, Boundaries2d, Boundary, Bounds3d,
    ConservedState, ConservedState2d, ConservedState3d, Error, EulerConfig, Grid1d, Grid2d, Grid3d,
    OutputState, Restart2dMeta, SaParams, SolidPolygon, SolidShape, SphereCone, SphereConeSdf,
    Sponge, SpongeSide, SpongeTarget, TurbState, Ugrid,
};
use nufor_core::{model_from_config, park2t, ThermoModel};

mod bench_threads;
mod casework;
mod dispatch;
mod ignite;
mod mesh_io;
mod progress;
mod quasi1d;
mod spray_wiring;
mod stlcut;
mod termination;
mod watch;

const VERSION: &str = env!("CARGO_PKG_VERSION");
const GAMMA: f64 = 1.4;

/// how often the wall duty series takes a sample, in steps.
///
/// the duty costs a walk over the wall's stencil, so it cannot be
/// taken every step. fifty steps puts a usable stationarity window
/// on a run of a few thousand steps without crowding the solver.
const WALL_DUTY_STRIDE: usize = 50;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let prog = args.first().map(String::as_str).unwrap_or("nufor");
    if args.len() < 2 {
        usage(prog);
        return;
    }
    let code = match args[1].as_str() {
        "version" | "--version" => version(),
        "init" => init(&args),
        "mesh" => mesh(&args),
        "mesh-check" => mesh_check(&args),
        "run" => run(&args),
        "ignite" => ignite::ignite(&args),
        "inspect" => inspect(&args),
        "export" => export(&args),
        "history" => history(&args),
        "benchmark" => benchmark(&args),
        "bench-threads" => bench_threads::bench_threads(&args),
        "watch" => watch::watch(&args),
        "stl-cut" => stl_cut(&args),
        "help" | "-h" | "--help" => {
            usage(prog);
            0
        }
        other => {
            eprintln!("unknown command: {other}");
            usage(prog);
            2
        }
    };
    std::process::exit(code);
}

fn usage(prog: &str) {
    println!(
        "nufor {VERSION} - 1D ideal-gas Euler solver (Fortran kernels, Rust runtime)\n\
         \nusage: {prog} <command> [args]\n\
         \ncommands:\n\
         \x20 init      [case.toml]       write a case to run (default case.toml)\n\
         \x20 mesh      N xmin xmax        show a computed grid\n\
         \x20 mesh-check file.msh         run the mesh quality diagnostics\n\
         \x20 run       <case.toml> | N t [sod|lax] [rst]\n\
         \x20                        run a case file, or a shock tube to time t\n\
         \x20 ignite   <case.toml>       march a zero-dimensional ignition case\n\
         \x20 inspect   file.rst           show a restart's header and min/max density\n\
         \x20 export    in.rst out.vtk|h5  write a vtk or hdf5 snapshot\n\
         \x20 history   N [file.csv]       run sod to t=0.2 and write a csv snapshot\n\
         \x20 benchmark N steps            time a fixed run\n\
         \x20 bench-threads [opts]         time the planar lanes at 1..8 threads\n\
         \x20 watch    <case.toml> [port]  live case viewer (default 8061)\n\
         \x20 version                     print the version"
    );
}

fn version() -> i32 {
    println!("nufor {VERSION} (1D ideal-gas Euler, Fortran + Rust)");
    0
}

fn usize_arg(s: &str, what: &str) -> Result<usize, i32> {
    s.parse().map_err(|_| {
        eprintln!("bad {what}: {s}");
        2
    })
}

fn f64_arg(s: &str, what: &str) -> Result<f64, i32> {
    s.parse().map_err(|_| {
        eprintln!("bad {what}: {s}");
        2
    })
}

fn euler_error(e: Error) -> i32 {
    eprintln!("solver error: {e}");
    1
}

/// a uniform grid over [0,1] with its cell width, the ui's default domain.
fn unit_grid(n: usize) -> Result<(Vec<f64>, f64), Error> {
    let g = grid1d(n, 0.0, 1.0)?;
    Ok((g.centers, g.dx))
}

fn shock_state(kind: &str, n: usize) -> Result<ConservedState, Error> {
    let (centers, _) = unit_grid(n)?;
    let (l, r) = match kind {
        "lax" => ((0.445f64, 0.698, 3.528), (0.5, 0.0, 0.571)),
        _ => ((1.0, 0.0, 1.0), (0.125, 0.0, 0.1)),
    };
    let mut state = ConservedState {
        rho: vec![0.0; n],
        m: vec![0.0; n],
        e: vec![0.0; n],
    };
    for (i, &x) in centers.iter().enumerate() {
        let (r, u, p) = if x < 0.5 { l } else { r };
        let et = p / ((GAMMA - 1.0) * r) + 0.5 * u * u;
        state.rho[i] = r;
        let (mi, ei) = prim_to_cons(&[r], &[u], &[et])?;
        state.m[i] = mi[0];
        state.e[i] = ei[0];
    }
    Ok(state)
}

/// a cfl-stable step budget that guarantees reaching time t on any mesh.
fn step_budget(t: f64, n: usize) -> usize {
    (16.0 * t * n as f64).ceil() as usize + 300
}

fn config(t: f64, n: usize) -> EulerConfig {
    EulerConfig {
        gamma: GAMMA,
        cfl: 0.5,
        dx: 1.0 / n as f64,
        left: Boundary::Transmissive,
        right: Boundary::Transmissive,
        max_steps: step_budget(t, n),
        t_end: t,
        tol: 0.0,
        residual_streak: 1,
    }
}

fn mesh(args: &[String]) -> i32 {
    if args.len() < 5 {
        eprintln!("mesh needs: N xmin xmax");
        return 2;
    }
    let n = match usize_arg(&args[2], "cell count") {
        Ok(v) => v,
        Err(c) => return c,
    };
    let xmin = match f64_arg(&args[3], "xmin") {
        Ok(v) => v,
        Err(c) => return c,
    };
    let xmax = match f64_arg(&args[4], "xmax") {
        Ok(v) => v,
        Err(c) => return c,
    };
    match grid1d(n, xmin, xmax) {
        Ok(g) => {
            println!("cells: {n}\ndx: {}\nxmin: {xmin}\nxmax: {xmax}", g.dx);
            println!(
                "first face: {}\nlast face: {}\ncenters[0]: {}",
                g.faces[0], g.faces[n], g.centers[0]
            );
            0
        }
        Err(e) => euler_error(e),
    }
}

fn run(args: &[String]) -> i32 {
    if args.len() < 3 {
        eprintln!("run needs a case file or: <N> <t> [sod|lax] [rst]");
        return 2;
    }
    // sweep "--flag value" pairs the case runners can act on.
    let mut max_steps_override: Option<usize> = None;
    let mut positional: Vec<&str> = Vec::new();
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--max-steps" => {
                if let Some(v) = args.get(i + 1).and_then(|s| s.parse().ok()) {
                    max_steps_override = Some(v);
                }
                i += 2;
            }
            _ => {
                positional.push(&args[i]);
                i += 1;
            }
        }
    }
    if let Some(p) = positional.first() {
        if Path::new(p).exists() && p.ends_with(".toml") {
            return run_case_with_overrides(p, max_steps_override);
        }
    }
    let mut rest: Vec<String> = vec![args[0].clone(), args[1].clone()];
    for p in positional {
        rest.push(p.to_string());
    }
    run_shock_tube(&rest)
}

fn run_shock_tube(args: &[String]) -> i32 {
    if args.len() < 4 {
        eprintln!("run needs: N t [sod|lax] [restart.rst]");
        return 2;
    }
    let n = match usize_arg(&args[2], "cell count") {
        Ok(v) => v,
        Err(c) => return c,
    };
    let t = match f64_arg(&args[3], "time") {
        Ok(v) => v,
        Err(c) => return c,
    };
    let kind = args.get(4).map(String::as_str).unwrap_or("sod");
    let mut state = match shock_state(kind, n) {
        Ok(s) => s,
        Err(e) => return euler_error(e),
    };
    let cfg = config(t, n);
    match euler_solve(&mut state, &cfg) {
        Ok(r) => {
            println!(
                "steps: {}\ntime: {:.4}\nresidual: {:.3e}",
                r.steps, r.time, r.residual
            );
        }
        Err(e) => return euler_error(e),
    }
    if let Some(rst) = args.get(5) {
        if write_restart(Path::new(rst), &state, GAMMA, t, 0).is_err() {
            eprintln!("could not write restart");
            return 1;
        }
    }
    0
}

fn inspect(args: &[String]) -> i32 {
    let file = match args.get(2) {
        Some(f) => f,
        None => {
            eprintln!("inspect needs a restart file");
            return 2;
        }
    };
    match read_restart(Path::new(file)) {
        Ok(r) => {
            let min = r.state.rho.iter().cloned().fold(f64::INFINITY, f64::min);
            let max = r
                .state
                .rho
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max);
            println!(
                "version: {}\ncells: {}\ngamma: {}\ntime: {:.4}\nstep: {}\nrho min/max: {:.4} / {:.4}",
                r.version,
                r.state.rho.len(),
                r.gamma,
                r.time,
                r.step,
                min,
                max
            );
            0
        }
        Err(e) => euler_error(e),
    }
}

/// load a mesh, run the quality diagnostics, and print the summary table.
fn mesh_check(args: &[String]) -> i32 {
    let file = match args.get(2) {
        Some(f) => f,
        None => {
            eprintln!("mesh-check needs a gmsh .msh file");
            return 2;
        }
    };
    let m = match mesh_io::load_gmsh(file) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("{e}");
            return 1;
        }
    };
    let ug = match m.ugrid() {
        Ok(u) => u,
        Err(e) => {
            eprintln!("{e}");
            return 1;
        }
    };
    let d = ug.diagnostics();
    print_mesh_stats(&d);
    // boundary group census: how many faces each physical group claimed.
    let mut groups = std::collections::BTreeMap::new();
    let mut untagged = 0usize;
    for f in 0..ug.face_left.len() {
        if ug.face_right[f] >= 0 {
            continue;
        }
        if ug.face_group[f] == 0 {
            untagged += 1;
        } else {
            *groups.entry(ug.face_group[f]).or_insert(0usize) += 1;
        }
    }
    if !groups.is_empty() || untagged > 0 {
        let gstr = groups
            .iter()
            .map(|(g, n)| format!("group {g}: {n}"))
            .collect::<Vec<_>>()
            .join(", ");
        println!("boundary faces: {untagged} untagged, {gstr}");
    }
    if d.valid {
        println!("verdict: valid mesh");
        0
    } else {
        println!("verdict: mesh has problems; fix before solving");
        1
    }
}

/// print the mesh quality table for a diagnostics summary.
fn print_mesh_stats(d: &nufor_core::MeshDiagnostics) {
    println!(
        "cells: {}\nfaces: {} ({} interior, {} boundary)\narea min/mean/max: {:.4} / {:.4} / {:.4}\narea stretch (max/min): {:.2}\nnegative cells: {}\nlargest closure residual: {:.2e}\nopen cells: {}\nflipped interior faces: {}",
        d.n_cells,
        d.n_faces,
        d.n_interior,
        d.n_boundary,
        d.area_min,
        d.area_mean,
        d.area_max,
        d.stretch,
        d.negative,
        d.closure_max,
        d.open_cells,
        d.flipped_faces,
    );
}

fn export(args: &[String]) -> i32 {
    let (inp, outp) = match (args.get(2), args.get(3)) {
        (Some(i), Some(o)) => (i, o),
        _ => {
            eprintln!("export needs: <in file> <out file>");
            return 2;
        }
    };
    let r = match read_restart(Path::new(inp)) {
        Ok(r) => r,
        Err(e) => return euler_error(e),
    };
    let n = r.state.rho.len();
    let centers = match unit_grid(n) {
        Ok((c, _)) => c,
        Err(e) => return euler_error(e),
    };
    let st = OutputState {
        centers: &centers,
        rho: &r.state.rho,
        m: &r.state.m,
        e: &r.state.e,
        gamma: r.gamma,
    };
    let res = if outp.ends_with(".h5") {
        write_h5(Path::new(outp), &st, r.time)
    } else {
        write_vtk(Path::new(outp), &st)
    };
    match res {
        Ok(_) => {
            println!("wrote {outp}");
            0
        }
        Err(e) => euler_error(e),
    }
}

fn history(args: &[String]) -> i32 {
    let n = match args.get(2).map(|s| usize_arg(s, "cell count")) {
        Some(Ok(v)) => v,
        _ => {
            eprintln!("history needs: N");
            return 2;
        }
    };
    let mut state = match shock_state("sod", n) {
        Ok(s) => s,
        Err(e) => return euler_error(e),
    };
    if let Err(e) = euler_solve(&mut state, &config(0.2, n)) {
        return euler_error(e);
    }
    let centers = match unit_grid(n) {
        Ok((c, _)) => c,
        Err(e) => return euler_error(e),
    };
    let st = OutputState {
        centers: &centers,
        rho: &state.rho,
        m: &state.m,
        e: &state.e,
        gamma: GAMMA,
    };
    let path = args.get(3).map(String::as_str).unwrap_or("history.csv");
    match write_csv(Path::new(path), &st) {
        Ok(_) => {
            println!("wrote {path}");
            0
        }
        Err(e) => euler_error(e),
    }
}

fn benchmark(args: &[String]) -> i32 {
    let n = match args.get(2).map(|s| usize_arg(s, "cell count")) {
        Some(Ok(v)) => v,
        _ => {
            eprintln!("benchmark needs: N");
            return 2;
        }
    };
    let steps = match args.get(3).map(|s| usize_arg(s, "steps")) {
        Some(Ok(v)) => v,
        _ => 100,
    };
    let mut state = match shock_state("sod", n) {
        Ok(s) => s,
        Err(e) => return euler_error(e),
    };
    let cfg = EulerConfig {
        gamma: GAMMA,
        cfl: 0.5,
        dx: 1.0 / n as f64,
        left: Boundary::Transmissive,
        right: Boundary::Transmissive,
        max_steps: steps,
        t_end: f64::INFINITY,
        tol: 0.0,
        residual_streak: 1,
    };
    let start = Instant::now();
    if let Err(e) = euler_solve(&mut state, &cfg) {
        return euler_error(e);
    }
    let dt = start.elapsed();
    println!(
        "ran {steps} steps on {n} cells in {:.3}s ({:.1} us/step/cell)",
        dt.as_secs_f64(),
        dt.as_secs_f64() * 1e6 / (steps as f64 * n as f64)
    );
    0
}

/// stl-cut: slice an stl body at a plane and print the case file's
/// polygon verts block, so an exported CAD shape drives the same
/// immersed-body runs. usage: stl-cut <file.stl> [z=<plane>] [scale=<s>]
/// [dx=<x>] [dy=<y>] [aoa=<deg>] — scale/translate/rotate then emit.
fn stl_cut(args: &[String]) -> i32 {
    let Some(path) = args.get(2) else {
        eprintln!("stl-cut needs an stl file");
        return 2;
    };
    let mut z0 = 0.0f64;
    let mut scale = 1.0f64;
    let (mut dx, mut dy) = (f64::NAN, f64::NAN);
    let mut aoa = 0.0f64;
    for a in args.iter().skip(3) {
        let Some((k, v)) = a.split_once('=') else {
            eprintln!("stl-cut: bad option {a:?} (expected k=v)");
            return 2;
        };
        let Ok(v) = v.parse::<f64>() else {
            eprintln!("stl-cut: bad value in {a:?}");
            return 2;
        };
        match k {
            "z" => z0 = v,
            "scale" => scale = v,
            "dx" => dx = v,
            "dy" => dy = v,
            "aoa" => aoa = v.to_radians(),
            _ => {
                eprintln!("stl-cut: unknown option {k:?}");
                return 2;
            }
        }
    }
    let tris = match stlcut::load_stl(path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("stl-cut: {e}");
            return 2;
        }
    };
    // a plane exactly on a vertex ring (the common export case at
    // z=0) yields degenerate crossings; nudge the plane and take the
    // best-behaved slice.
    let mut pts = None;
    for cand in [z0, z0 + 1e-7, z0 - 1e-7, z0 + 1e-5, z0 - 1e-5] {
        match stlcut::slice_at(&tris, cand) {
            Ok(p) if p.len() >= 4 => {
                pts = Some(p);
                break;
            }
            _ => continue,
        }
    }
    let mut pts = match pts {
        Some(p) => p,
        None => {
            eprintln!("stl-cut: the plane z={z0} does not cut a usable loop");
            return 2;
        }
    };
    // transform: scale about the slice's centroid, rotate by the
    // angle of attack about the centroid, then translate so the
    // rotated shape's nose (leftmost point) lands at (dx, dy).
    let (mut cx, mut cy) = (0.0f64, 0.0f64);
    for p in &pts {
        cx += p.0;
        cy += p.1;
    }
    cx /= pts.len() as f64;
    cy /= pts.len() as f64;
    let (ca, sa) = (aoa.cos(), aoa.sin());
    for p in pts.iter_mut() {
        let (x, y) = ((p.0 - cx) * scale, (p.1 - cy) * scale);
        // positive aoa pitches the nose up relative to the +x flow
        *p = (cx + x * ca + y * sa, cy - x * sa + y * ca);
    }
    // placement applies only when explicitly given: absent dx/dy
    // keep the slice's own coordinates so the shape stays where the
    // CAD put it.
    if dx.is_finite() || dy.is_finite() {
        let nose = pts
            .iter()
            .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap())
            .copied()
            .unwrap_or((0.0, 0.0));
        let (px, py) = (dx, if dy.is_finite() { dy } else { nose.1 });
        for p in pts.iter_mut() {
            *p = (p.0 - nose.0 + px, p.1 - nose.1 + py);
        }
    }
    println!("verts = [");
    for (x, y) in &pts {
        println!("  [{x:.4}, {y:.4}],");
    }
    println!("]");
    println!(
        "# stl-cut: {} points, z={z0}, scale={scale}, aoa={} deg",
        pts.len(),
        aoa.to_degrees()
    );
    0
}

fn init(args: &[String]) -> i32 {
    let path = args.get(2).map(String::as_str).unwrap_or("case.toml");
    let template = r#"# nuFor case definition. Schema in docs/formats/case-toml.md.
schema_version = 1

[metadata]
name = "my-case"
description = "a nuFor case"
case_revision = 1

[physics]
equations = "euler_1d"
gamma = 1.4
gas_constant = 287.0

[mesh]
nx = 200
x0 = 0.0
x1 = 1.0
source = "uniform"

[initial_condition]
type = "two_state"
left = { rho = 1.0, u = 0.0, p = 1.0 }
right = { rho = 0.125, u = 0.0, p = 0.1 }

[boundaries]
left = "wall"
right = "wall"

[numerics]
flux = "hll"
reconstruction = "first_order"
cfl = 0.5

[time]
final_time = 0.2
max_steps = 10000
residual_target = 1.0e-10

[output]
interval_steps = 100
formats = ["csv", "vtk"]
fields = ["rho", "u", "p"]
"#;
    if std::fs::write(path, template).is_err() {
        eprintln!("init: could not write {path}");
        return 1;
    }
    println!("init: wrote {path} (edit it, then run with `nufor run {path}`)");
    0
}

/// build a 1d grid from a case's mesh section, uniform or loaded from a file.
pub fn build_1d_mesh(mesh: &Mesh) -> Result<Grid1d, String> {
    match mesh.source.as_str() {
        "file" => {
            let path = mesh
                .path
                .as_deref()
                .ok_or_else(|| "mesh source = file needs a `path`".to_string())?;
            let centers = read_centers(path)?;
            if centers.len() < 2 {
                return Err("mesh file needs at least two cell centers".into());
            }
            let mut dx: Option<f64> = None;
            for w in centers.windows(2) {
                let d = w[1] - w[0];
                if d <= 0.0 {
                    return Err("mesh coordinates must be strictly increasing".into());
                }
                if let Some(e) = dx {
                    if (e - d).abs() > 1e-12 * e.abs().max(1.0) {
                        return Err(
                            "mesh is not uniform; this solver assumes equal cell spacing".into(),
                        );
                    }
                } else {
                    dx = Some(d);
                }
            }
            let d = dx.unwrap();
            let n = centers.len();
            grid1d(n, centers[0] - d / 2.0, centers[n - 1] + d / 2.0).map_err(|e| e.to_string())
        }
        _ => grid1d(mesh.nx as usize, mesh.x0, mesh.x1).map_err(|e| e.to_string()),
    }
}

/// read one cell-center coordinate per line from a mesh file.
fn read_centers(path: &str) -> Result<Vec<f64>, String> {
    std::fs::read_to_string(path)
        .map_err(|e| format!("could not read mesh file {path}: {e}"))?
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            l.parse::<f64>()
                .map_err(|e| format!("bad coordinate in {path}: {l} ({e})"))
        })
        .collect()
}

/// read a tabulated inflow profile: one `y u v` row per line, `#` comments.
fn load_inflow_table(path: &str) -> Result<nufor_core::InflowProfile, String> {
    let text =
        std::fs::read_to_string(path).map_err(|e| format!("could not read profile {path}: {e}"))?;
    let (mut ys, mut us, mut vs) = (Vec::new(), Vec::new(), Vec::new());
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<f64> = line
            .split_whitespace()
            .map(|c| {
                c.parse::<f64>()
                    .map_err(|e| format!("bad value in {path} line {}: {c} ({e})", n + 1))
            })
            .collect::<Result<_, _>>()?;
        if cols.len() < 2 || cols.len() > 3 {
            return Err(format!(
                "profile row in {path} line {} needs 2 or 3 columns (y u [v]), got {}",
                n + 1,
                cols.len()
            ));
        }
        ys.push(cols[0]);
        us.push(cols[1]);
        vs.push(*cols.get(2).unwrap_or(&0.0));
    }
    if ys.len() < 2 {
        return Err(format!("profile {path} needs at least two rows"));
    }
    if ys.windows(2).any(|w| w[1] <= w[0]) {
        return Err(format!(
            "profile {path} y column must be strictly increasing"
        ));
    }
    Ok(nufor_core::InflowProfile::Table { ys, us, vs })
}

/// build_2d_mesh with a case-file directory: a relative mesh path
/// resolves against the case's own directory first (so `nufor run
/// cases/x/case.toml` works from anywhere), falling back to the raw
/// path for absolute paths and repo-root-invoked runs.
fn build_2d_mesh_in(mesh: &Mesh, case_dir: Option<&std::path::Path>) -> Result<Grid2d, String> {
    if mesh.source == "file" {
        let path = mesh
            .path
            .as_deref()
            .ok_or_else(|| "mesh source = file needs a `path`".to_string())?;
        let m = match case_dir {
            Some(dir) => {
                let joined = dir.join(path);
                match mesh_io::load_rectilinear(joined.to_str().unwrap_or(path)) {
                    Ok(m) => m,
                    Err(_) => mesh_io::load_rectilinear(path)?,
                }
            }
            None => mesh_io::load_rectilinear(path)?,
        };
        mesh_io::rect_to_grid2d(&m)
    } else if mesh.source == "clustered" {
        let ny = mesh.ny.unwrap_or(mesh.nx) as usize;
        let (y0, y1) = (mesh.y0.unwrap_or(mesh.x0), mesh.y1.unwrap_or(mesh.x1));
        let h0 = mesh
            .first_cell
            .ok_or_else(|| "clustered mesh needs `first_cell`".to_string())?;
        let cl = nufor_core::Clustering {
            first_cell: h0,
            growth: mesh.growth.unwrap_or(1.15),
        };
        let mode = mesh.cluster.as_deref().unwrap_or("wall");
        match mode {
            "wall" => {
                nufor_core::stretched_grid2d(mesh.nx as usize, mesh.x0, mesh.x1, ny, y0, y1, cl)
                    .map_err(|e| e.to_string())
            }
            "channel" => {
                nufor_core::channel_grid2d(mesh.nx as usize, mesh.x0, mesh.x1, ny, y0, y1, cl)
                    .map_err(|e| e.to_string())
            }
            "midplane" => {
                nufor_core::midplane_grid2d(mesh.nx as usize, mesh.x0, mesh.x1, ny, y0, y1, cl)
                    .map_err(|e| e.to_string())
            }
            "top" => {
                // cluster toward the top by mirroring a bottom-clustered axis
                // about the domain center (no reversal: mirroring the face
                // list about ymid automatically reverses its order).
                let g = nufor_core::stretched_grid2d(
                    mesh.nx as usize,
                    mesh.x0,
                    mesh.x1,
                    ny,
                    y0,
                    y1,
                    cl,
                )
                .map_err(|e| e.to_string())?;
                let ymid = 0.5 * (y0 + y1);
                let fy: Vec<f64> = g.faces_y.iter().map(|y| 2.0 * ymid - y).collect();
                nufor_core::rectilinear_grid2d(&g.faces_x, &fy).map_err(|e| e.to_string())
            }
            _ => Err(format!(
                "unknown cluster mode `{mode}` (wall, channel, midplane, top)"
            )),
        }
    } else {
        let ny = mesh.ny.unwrap_or(mesh.nx) as usize;
        let (y0, y1) = (mesh.y0.unwrap_or(mesh.x0), mesh.y1.unwrap_or(mesh.x1));
        grid2d(mesh.nx as usize, ny, mesh.x0, mesh.x1, y0, y1).map_err(|e| e.to_string())
    }
}

/// build a 3d grid from a case's mesh section: uniform, or imported from a file.
fn build_3d_mesh(mesh: &Mesh) -> Result<Grid3d, String> {
    if mesh.source == "file" {
        let path = mesh
            .path
            .as_deref()
            .ok_or_else(|| "mesh source = file needs a `path`".to_string())?;
        let m = mesh_io::load_rectilinear(path)?;
        mesh_io::rect_to_grid3d(&m)
    } else {
        let (ny, nz) = (
            mesh.ny.unwrap_or(mesh.nx) as usize,
            mesh.nz.unwrap_or(mesh.nx) as usize,
        );
        let (y0, y1) = (mesh.y0.unwrap_or(mesh.x0), mesh.y1.unwrap_or(mesh.x1));
        let (z0, z1) = (mesh.z0.unwrap_or(mesh.x0), mesh.z1.unwrap_or(mesh.x1));
        let b = Bounds3d {
            xmin: mesh.x0,
            xmax: mesh.x1,
            ymin: y0,
            ymax: y1,
            zmin: z0,
            zmax: z1,
        };
        grid3d(mesh.nx as usize, ny, nz, &b).map_err(|e| e.to_string())
    }
}

/// build a conserved 1d state from a case's initial_condition.
pub fn ic_from_case(ic: &InitialCondition, n: usize, gamma: f64) -> Result<ConservedState, String> {
    let fill = |rho0: f64, u0: f64, p0: f64| -> ConservedState {
        let rho = vec![rho0; n];
        let u = vec![u0; n];
        let et: Vec<f64> = (0..n)
            .map(|i| p0 / ((gamma - 1.0) * rho0) + 0.5 * u[i] * u[i])
            .collect();
        let (m, e) = prim_to_cons(&rho, &u, &et).expect("valid initial condition");
        ConservedState { rho, m, e }
    };
    match ic {
        InitialCondition::Uniform { rho, u, p, .. } => Ok(fill(*rho, *u, *p)),
        InitialCondition::Quasi1d { .. } => {
            Err("the quasi1d initial condition is 2d only".to_owned())
        }
        InitialCondition::TwoState { left, right } => {
            let mut st = fill(right.rho, right.u, right.p);
            let mid = n / 2;
            for i in 0..mid {
                let r0 = left.rho;
                let u0 = left.u;
                let p0 = left.p;
                st.rho[i] = r0;
                st.m[i] = r0 * u0;
                st.e[i] = p0 / ((gamma - 1.0) * r0) + 0.5 * r0 * u0 * u0;
            }
            Ok(st)
        }
        InitialCondition::Blast { .. } => Err("blast is a 2d/3d initial condition".into()),
    }
}

pub fn bc1d(kind: BoundaryKind) -> Boundary {
    match kind {
        BoundaryKind::Wall => Boundary::Reflective,
        _ => Boundary::Transmissive,
    }
}

fn run_case_with_overrides(path: &str, max_steps: Option<usize>) -> i32 {
    if let Some(ms) = max_steps {
        set_adhoc_max_steps(ms);
    }
    run_case(path)
}

fn set_adhoc_max_steps(v: usize) {
    ADHOC_MAX_STEPS.with(|c| c.set(Some(v)));
}

thread_local! {
    static ADHOC_MAX_STEPS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// set on worker ranks that stand down early under mpirun (the axi
/// engine lane, the o-grid guard, the planar combustion fallback) before
/// they leave the runner: the report belongs to the writer, so these
/// ranks must not race rank 0 onto the same html path.
static ENGINE_WORKER_EXIT: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);

fn get_adhoc_max_steps() -> Option<usize> {
    ADHOC_MAX_STEPS.with(|c| c.get())
}

fn run_case(path: &str) -> i32 {
    let cfg = match load_case_config(Path::new(path)) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("case error: {e}");
            return 2;
        }
    };
    // the live viewer boots with the run: a background thread serves
    // the case console and the march prints its link up front.
    // under mpirun only rank 0 boots the viewer — every rank would
    // otherwise race the same 8062+ port sweep.
    if mpi_rank().unwrap_or(0) == 0 {
        if let Some(port) = watch::spawn_for_run(path) {
            println!("viewer: http://127.0.0.1:{port}/  (live case console)");
        }
    }
    let rc = match cfg.physics.equations {
        Equations::Euler1d => run_case_1d(&cfg, path),
        Equations::Euler2d => run_case_2d(&cfg, path),
        Equations::Euler3d => run_case_3d(&cfg, path),
        Equations::EulerAxi => {
            if cfg.mesh.source == "sphere-cone-o-grid" {
                run_case_axi_curv(&cfg, path)
            } else {
                run_case_axi(&cfg, path)
            }
        }
        Equations::Rans2dSa => run_case_2d_sa(&cfg, path),
    };
    // a finished run leaves a standalone report next to the case: one
    // html file with everything inlined, openable offline or printable
    // to pdf for submission.
    if rc == 0 && !ENGINE_WORKER_EXIT.load(std::sync::atomic::Ordering::Acquire) {
        if let Some(w) = watch::Watch::new(path) {
            let report = w.dir.join(format!("{}-report.html", cfg.metadata.name));
            match watch::write_report(&w, &report) {
                Ok(()) => {
                    println!("report: {}", report.display());
                    println!("viewer closed with the run; reopen: nufor watch {}", path);
                }
                Err(e) => eprintln!("report write error: {e}"),
            }
        }
    }
    rc
}

/// a body's signed distance and surface normal as shared closures.
pub type CaseBodyFns = (
    std::sync::Arc<dyn Fn(f64, f64) -> f64>,
    std::sync::Arc<dyn Fn(f64, f64) -> (f64, f64)>,
);

/// the transport and wall numbers the shared wall-flux estimator needs.
fn wall_flux_setup(
    cfg: &CaseConfig,
    model: ThermoModel,
    cat_wall: nufor_core::catalytic::CatalyticWall,
) -> nufor_core::wall_flux::WallFluxSetup {
    nufor_core::wall_flux::WallFluxSetup {
        model,
        mu0: cfg.physics.mu.unwrap_or(0.0),
        t0_ref: 273.15,
        s_param: 110.4,
        pr: cfg.physics.pr,
        wall_temperature: cfg.physics.wall_temperature.unwrap_or(0.0),
        catalytic: cat_wall,
    }
}

/// the catalytic wall treatment the case asks for.
fn catalytic_wall_choice(cfg: &CaseConfig) -> Result<nufor_core::catalytic::CatalyticWall, String> {
    use nufor_core::catalytic::CatalyticWall;
    match cfg.physics.catalytic_wall.as_deref() {
        None | Some("none") => Ok(CatalyticWall::NonCatalytic),
        Some("full") | Some("fully") | Some("fully_catalytic") => Ok(CatalyticWall::FullyCatalytic),
        Some("partial") => {
            let eta = cfg.physics.catalytic_efficiency.ok_or_else(|| {
                "catalytic_wall = \"partial\" needs physics.catalytic_efficiency".to_string()
            })?;
            if !eta.is_finite() || !(0.0..=1.0).contains(&eta) {
                return Err(format!("catalytic_efficiency {eta} is outside [0, 1]"));
            }
            Ok(CatalyticWall::Partial { efficiency: eta })
        }
        Some(other) => Err(format!(
            "unknown catalytic_wall '{other}' (use none, partial or full)"
        )),
    }
}

/// the wall's treatment options, read from the case's physics section.
///
/// the regenerative coolant and the blowing-in film are separate
/// physics: the first stays inside the wall's passages and moves only
/// energy, the second crosses into the gas and moves mass, energy and
/// species with it.
fn wall_options(cfg: &nufor_config::CaseConfig) -> nufor_core::combustion_viscous_axi::AxiWallOpts {
    let mut composition = [0.0f64; nufor_core::combustion_thermo::NS];
    composition.copy_from_slice(&nufor_core::film_cooling::coolant_composition(
        cfg.physics
            .wall_film_injection_composition
            .as_deref()
            .unwrap_or("h2"),
    ));
    nufor_core::combustion_viscous_axi::AxiWallOpts {
        temperature: cfg.physics.wall_temperature.unwrap_or(0.0),
        emissivity: cfg.physics.wall_emissivity.unwrap_or(0.0),
        film_coefficient: cfg.physics.wall_film_coefficient.unwrap_or(0.0),
        coolant_mass_flux: cfg.physics.wall_coolant_mass_flux.unwrap_or(0.0),
        coolant_capacity: cfg.physics.wall_coolant_capacity.unwrap_or(0.0),
        regenerative_coolant_temperature: cfg.physics.wall_coolant_temperature.unwrap_or(0.0),
        film_injection_mass_flux: cfg.physics.wall_film_injection_mass_flux.unwrap_or(0.0),
        film_injection_temperature: cfg.physics.wall_film_injection_temperature.unwrap_or(0.0),
        film_injection_composition: composition,
        liner_thickness: cfg.physics.wall_liner_thickness.unwrap_or(0.0),
        liner_conductivity: cfg.physics.wall_liner_conductivity.unwrap_or(0.0),
        max_energy_fraction_per_step: 0.25,
    }
}

/// the case body section as (dist, normal) closures the mask machinery
/// already takes. absent body: None.
pub fn case_body_fns(body: &Option<nufor_config::BodySection>) -> Option<CaseBodyFns> {
    match body {
        None => None,
        Some(nufor_config::BodySection::SphereCone {
            rn,
            delta_deg,
            rb,
            xc,
        }) => {
            let sc = SphereCone {
                rn: *rn,
                delta: delta_deg.to_radians(),
                rb: *rb,
                xc: *xc,
            };
            let sdf = std::sync::Arc::new(SphereConeSdf { sc });
            let d = sdf.clone();
            let n = sdf.clone();
            Some((
                std::sync::Arc::new(move |x, y| d.dist(x, y)),
                std::sync::Arc::new(move |x, y| n.normal(x, y)),
            ))
        }
        Some(nufor_config::BodySection::Sphere { r, cx, cy }) => {
            let (cx, cy, r) = (*cx, *cy, *r);
            Some((
                std::sync::Arc::new(move |x, y| {
                    let (dx, dy) = (x - cx, y - cy);
                    (dx * dx + dy * dy).sqrt() - r
                }),
                std::sync::Arc::new(move |x, y| {
                    let (dx, dy) = (x - cx, y - cy);
                    let l = (dx * dx + dy * dy).sqrt().max(1e-30);
                    (dx / l, dy / l)
                }),
            ))
        }
        Some(nufor_config::BodySection::Polygon { verts }) => {
            let poly = std::sync::Arc::new(SolidPolygon::new(verts.clone()));
            let d = poly.clone();
            let n = poly.clone();
            Some((
                std::sync::Arc::new(move |x, y| d.signed_distance(x, y)),
                std::sync::Arc::new(move |x, y| n.normal(x, y)),
            ))
        }
    }
}

/// the body's surface load: the pressure integrated along its boundary.
///
/// the boundary comes from the case's own body, so the load covers the
/// whole wetted perimeter. the pressure at each surface point is read from
/// the first fluid cell off the wall, so the body's solid fill never
/// leaks into its own coefficient.
///
/// returns (fx, fy, the number of surface samples) or None when the case
/// has no body to integrate over.
fn body_surface_load(cfg: &CaseConfig, g: &Grid2d, p_field: &[f64]) -> Option<(f64, f64, usize)> {
    let verts = body_boundary_polygon(&cfg.body)?;
    let solid = nufor_core::solid_mask(g, case_body_fns(&cfg.body)?.0.as_ref());
    let pressure = nufor_core::body_force::nearest_fluid_pressure(g, p_field, solid.as_slice());
    let revolved = cfg.physics.equations == nufor_config::Equations::EulerAxi;
    let force = if revolved {
        nufor_core::body_force::revolved_surface_force(g, &verts, &pressure)
    } else {
        nufor_core::body_force::planar_surface_force(g, &verts, &pressure)
    };
    // the sample count is the number of surface patches the integral walked,
    // which the boundary length and the cell size fix. the walked surface is
    // the part of the boundary inside the grid, so a body that hangs off the
    // edge reports the surface the march actually resolved.
    let samples = (force.surface / g.dx.min(g.dy).max(1e-30)).ceil().max(0.0) as usize;
    Some((force.fx, force.fy, samples))
}

/// the closed boundary polygon a body's surface force integrates over.
///
/// a polygon body uses its own vertices. a sphere and a sphere-cone are
/// analytic surfaces, so their meridian is sampled into a polygon that
/// traces the same closed outline.
fn body_boundary_polygon(body: &Option<nufor_config::BodySection>) -> Option<Vec<(f64, f64)>> {
    match body {
        None => None,
        Some(nufor_config::BodySection::Polygon { verts }) => {
            Some(SolidPolygon::new(verts.clone()).verts)
        }
        Some(nufor_config::BodySection::Sphere { r, cx, cy }) => {
            // the full circle, sampled at the cell spacing.
            let steps = 256usize;
            Some(
                (0..steps)
                    .map(|i| {
                        let th = 2.0 * std::f64::consts::PI * (i as f64) / (steps as f64);
                        (cx + r * th.cos(), cy + r * th.sin())
                    })
                    .collect(),
            )
        }
        Some(nufor_config::BodySection::SphereCone {
            rn,
            delta_deg,
            rb,
            xc,
        }) => {
            let sc = SphereCone {
                rn: *rn,
                delta: delta_deg.to_radians(),
                rb: *rb,
                xc: *xc,
            };
            // the base station follows from the shape's own geometry.
            let x_base = sc.x_base();
            Some(sc.body_polygon(x_base, 96))
        }
    }
}

/// the reference dimensions a 2d aerodynamic coefficient is normalized
/// by: the reference area and the reference length.
///
/// the convention follows the lane, because the force integral and the
/// reference area must agree dimensionally:
/// - a planar section carries its force per unit depth, so the reference
///   area is the reference length times one unit of depth.
/// - a body of revolution carries its force revolved about the axis, so
///   the reference area is the frontal area pi * (l_ref / 2)^2.
///
/// the case's own `physics.reference` wins when it sets a length, so a
/// case can state the reference its comparison uses. otherwise the
/// geometry supplies it: the chord for a polygon, the diameter for a
/// sphere, and the base diameter for a sphere-cone.
pub fn case_reference_dimensions(cfg: &CaseConfig) -> Option<(f64, f64)> {
    let revolved = cfg.physics.equations == nufor_config::Equations::EulerAxi;
    let from_geometry = match &cfg.body {
        Some(nufor_config::BodySection::Polygon { verts }) => {
            let poly = SolidPolygon::new(verts.clone());
            let (chord, _area) = poly.reference_dimensions();
            (chord, chord)
        }
        Some(nufor_config::BodySection::Sphere { r, .. }) => (2.0 * r, 2.0 * r),
        Some(nufor_config::BodySection::SphereCone { rb, .. }) => (2.0 * rb, 2.0 * rb),
        None => return None,
    };
    // a case-declared reference length overrides the geometric chord.
    let l_ref = cfg
        .physics
        .reference
        .as_ref()
        .map(|r| r.l)
        .filter(|l| *l > 0.0)
        .unwrap_or(from_geometry.1);
    if l_ref <= 0.0 {
        return None;
    }
    // the reference area has to match the force integral's own convention:
    // a planar section's force is per unit depth, so its area is the
    // reference length times one unit of depth; a revolved body's force
    // already carries the circumference, so its area is the frontal area.
    let a_ref = if revolved {
        std::f64::consts::PI * (l_ref / 2.0) * (l_ref / 2.0)
    } else {
        l_ref
    };
    Some((a_ref, l_ref))
}

/// boundary kinds to solver bcs, for the euler-family runners. a
/// supersonic_inflow side reads its state from boundaries.inflow_state,
/// falling back to the uniform freestream.
pub fn case_side_bc_euler(
    k: BoundaryKind,
    inflow: Option<(f64, f64, f64, f64, Option<f64>)>,
    gas_const: f64,
    gamma: f64,
    p_back: Option<f64>,
    relaxation: f64,
) -> Bc2d {
    match k {
        BoundaryKind::Wall => Bc2d::NoSlipWall,
        BoundaryKind::SlipWall => Bc2d::SlipWall,
        BoundaryKind::SupersonicOutflow => Bc2d::SupersonicOutflow,
        BoundaryKind::SupersonicInflow | BoundaryKind::Inflow => match inflow {
            Some((rho, u, v, p, t)) => Bc2d::SupersonicInflow { rho, u, v, p, t },
            None => Bc2d::Transmissive,
        },
        // the reservoir inflow reads its stagnation state from
        // inflow_state: pt = the state's p, tt from rho/p through the
        // case gas constant.
        BoundaryKind::ReservoirInflow => match inflow {
            Some((rho, _u, _v, p, _t)) if rho > 0.0 && p > 0.0 => Bc2d::ReservoirInflow {
                pt: p,
                tt: p / (rho * gas_const),
                gas_const,
                gamma,
            },
            _ => Bc2d::Transmissive,
        },
        BoundaryKind::SubsonicOutflow => match p_back {
            Some(p) if p > 0.0 => Bc2d::SubsonicOutflow { p_back: p },
            _ => Bc2d::Transmissive,
        },
        // the characteristic outflow takes its target pressure from the
        // same back pressure the subsonic outflow uses.
        BoundaryKind::CharacteristicOutflow => match p_back {
            Some(p) if p > 0.0 => Bc2d::CharacteristicOutflow {
                p_back: p,
                sigma: relaxation,
            },
            _ => Bc2d::Transmissive,
        },
        // the characteristic inflow expands a reservoir to the local
        // pressure, so it reads the same stagnation state the reservoir
        // inflow reads.
        BoundaryKind::CharacteristicInflow => match inflow {
            Some((rho, _u, _v, p, _t)) if rho > 0.0 && p > 0.0 => Bc2d::CharacteristicInflow {
                p_reservoir: p,
                t_reservoir: p / (rho * gas_const),
                gas_const,
                sigma: relaxation,
            },
            _ => Bc2d::Transmissive,
        },
        BoundaryKind::ProfileInflow | BoundaryKind::Periodic | BoundaryKind::Outflow => {
            Bc2d::Transmissive
        }
    }
}

/// mean thermodynamic pressure over the west (column-0) face cells of an
/// axisymmetric 2d state; the chamber-side pressure the feed tank senses.
/// for the combustion lane the pressure comes from the closure on the
/// composition, mirroring the ghost's own evaluation.
fn inlet_column_mean_pressure(
    st: &nufor_core::ConservedState2d,
    g: &nufor_core::Grid2d,
    comb: Option<&nufor_core::combustion_march::CombustionState>,
) -> f64 {
    let mut acc = 0.0f64;
    for j in 0..g.ny {
        let k = j * g.nx;
        let p = match comb {
            Some(c) => {
                let y = c.cell(k);
                let u = st.mx[k] / st.rho[k];
                let e_int = st.e[k] / st.rho[k] - 0.5 * u * u;
                c.lane.pressure_at(st.rho[k], e_int, &y)
            }
            None => {
                let e_int = st.e[k] - 0.5 * (st.mx[k].powi(2) + st.my[k].powi(2)) / st.rho[k];
                nufor_core::eqair_pressure(&[st.rho[k]], &[e_int]).unwrap()[0]
            }
        };
        acc += p;
    }
    acc / g.ny as f64
}

/// the inflow state a supersonic_inflow side carries: the explicit
/// boundaries.inflow_state when present, else the uniform freestream.
pub fn case_inflow_state(cfg: &CaseConfig) -> Option<(f64, f64, f64, f64, Option<f64>)> {
    match &cfg.boundaries.inflow_state {
        Some(s) => Some((s.rho, s.u, s.v, s.p, s.t)),
        None => Some(freestream(cfg)),
    }
}

/// the uniform freestream state the inflow sides use, taken from the
/// initial condition.
fn freestream(cfg: &CaseConfig) -> (f64, f64, f64, f64, Option<f64>) {
    match &cfg.initial_condition {
        InitialCondition::Uniform { rho, u, p, t } => (*rho, *u, 0.0, *p, *t),
        InitialCondition::TwoState { left, .. } => (left.rho, left.u, 0.0, left.p, left.t),
        InitialCondition::Blast { ambient, .. } => {
            (ambient.rho, ambient.u, 0.0, ambient.p, ambient.t)
        }
        // a quasi-1d case's reservoir state fronts the field; the
        // inflow sides carry their own ghost states.
        InitialCondition::Quasi1d { p0, t0 } => {
            let r = cfg.physics.gas_constant;
            (p0 / (r * t0), 0.0, 0.0, *p0, Some(*t0))
        }
    }
}

/// the Rudy-Strikwerda relaxation factor a characteristic boundary uses when
/// the case does not name one. the published value for the pressure
/// relaxation is 0.25.
pub const DEFAULT_CHARACTERISTIC_RELAXATION: f64 = 0.25;

/// the full Boundaries2d for a case, the same mapping the runners use.
pub fn case_boundaries(cfg: &CaseConfig) -> Boundaries2d {
    let pb = cfg.boundaries.outflow_state.as_ref().map(|s| s.p);
    let (rc, gm) = (cfg.physics.gas_constant, cfg.physics.gamma);
    let relaxation = cfg
        .boundaries
        .outflow_state
        .as_ref()
        .and_then(|s| s.relaxation)
        .unwrap_or(DEFAULT_CHARACTERISTIC_RELAXATION);
    Boundaries2d {
        west: case_side_bc_euler(
            cfg.boundaries.left,
            case_inflow_state(cfg),
            rc,
            gm,
            pb,
            relaxation,
        ),
        east: case_side_bc_euler(cfg.boundaries.right, None, rc, gm, pb, relaxation),
        south: case_side_bc_euler(
            cfg.boundaries
                .bottom
                .unwrap_or(nufor_config::BoundaryKind::Outflow),
            None,
            rc,
            gm,
            pb,
            relaxation,
        ),
        north: case_side_bc_euler(
            cfg.boundaries
                .top
                .unwrap_or(nufor_config::BoundaryKind::Outflow),
            None,
            rc,
            gm,
            pb,
            relaxation,
        ),
    }
}

/// the axisymmetric euler run: planar fluxes with the annular update,
/// optional immersed body via the solid mask, slip-wall south boundary
/// as the symmetry axis.
/// the injection composition a combustion case asks for: the mass
/// fractions by species name, normalized to one. omitted means the
/// stoichiometric unburned h2/o2 fill.
fn combustion_fill(
    cfg: &CaseConfig,
    lane: nufor_core::chem_lane::ChemLane,
) -> Result<Vec<f64>, String> {
    let mut y = lane.zero_fill();
    match &cfg.physics.injection {
        None => {
            // no injection block: the stoichiometric unburned hydrogen
            // premix, which only the hydrogen mechanism has.
            if lane != nufor_core::chem_lane::ChemLane::Li2004 {
                return Err(format!(
                    "the {} mechanism needs an injection composition",
                    lane.name()
                ));
            }
            y = lane.li2004_stoich_premix();
        }
        Some(map) => {
            for (name, frac) in map {
                let idx = lane
                    .species_index(name)
                    .ok_or_else(|| format!("unknown species {name:?} in the injection block"))?;
                y[idx] = *frac;
            }
            let sum: f64 = y.iter().sum();
            if sum <= 0.0 {
                return Err("the injection composition sums to zero".into());
            }
            for v in y.iter_mut() {
                *v /= sum;
            }
        }
    }
    Ok(y)
}

/// the mechanism a run's model carries; the hydrogen set when the
/// model carries none.
fn combustion_lane(model: ThermoModel) -> nufor_core::chem_lane::ChemLane {
    match model {
        ThermoModel::Combustion { lane, .. } => lane,
        _ => nufor_core::chem_lane::ChemLane::Li2004,
    }
}

fn run_case_axi(cfg: &CaseConfig, path: &str) -> i32 {
    let g = match build_2d_mesh_in(&cfg.mesh, Some(&case_dir(path))) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let gamma = cfg.physics.gamma;
    // restart support mirrors the planar runner: a [time] restart_in
    // seeds the march (mesh dims must match), a restart_out saves the
    // final state for chaining.
    let mut restart_step = 0u64;
    let mut restart_time = 0.0f64;
    let model = model_from_config(cfg);
    let mut st = match &cfg.time.restart_in {
        Some(rpath) => match read_restart2d(Path::new(rpath)) {
            Ok(rd) => {
                if rd.nx != g.nx || rd.ny != g.ny {
                    eprintln!(
                        "restart mesh mismatch: case {}x{} vs file {}x{}",
                        g.nx, g.ny, rd.nx, rd.ny
                    );
                    return 2;
                }
                restart_step = rd.step;
                restart_time = rd.time;
                rd.state
            }
            Err(e) => {
                eprintln!("restart read error: {e}");
                return 2;
            }
        },
        None => match ic2d_from_case_model(&cfg.initial_condition, &g, gamma, model, cfg) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("initial condition error: {e}");
                return 2;
            }
        },
    };
    let body = case_body_fns(&cfg.body);
    // the per-step solid restore for the combustion lane: the case's
    // fill state, hoisted out of the loop.
    let mut solid_fill_cache: Option<Vec<f64>> = None;
    let solid_rho_p: (f64, f64) = match &cfg.initial_condition {
        nufor_config::InitialCondition::Uniform { rho, u: _, p, .. } => (*rho, *p),
        nufor_config::InitialCondition::Quasi1d { p0, t0 } => {
            (p0 / (cfg.physics.gas_constant * t0), *p0)
        }
        _ => (1.0, 1.0e5),
    };
    if let Some((dist, normal)) = &body {
        if matches!(model, ThermoModel::Combustion { .. }) {
            // the combustion closure reads the scalar inert reference
            // as unburned gas at an absurd temperature; fill the solid
            // with the case's own fill state instead.
            let lane = combustion_lane(model);
            let fill = combustion_fill(cfg, lane).unwrap_or_else(|e| {
                eprintln!("injection composition error: {e}");
                lane.zero_fill()
            });
            // the solid cells take the case's own fill state at rest:
            // the uniform case's (rho, p), or the quasi-1d case's
            // chamber stagnation state.
            let (rho_f, u_f, p_f) = match &cfg.initial_condition {
                nufor_config::InitialCondition::Uniform { rho, u, p, .. } => (*rho, *u, *p),
                nufor_config::InitialCondition::Quasi1d { p0, t0 } => {
                    (p0 / (cfg.physics.gas_constant * t0), 0.0, *p0)
                }
                _ => (1.0, 0.0, 1.0e5),
            };
            if std::env::var("NUFOR_TRACE_SOLID").is_ok() {
                eprintln!("trace: apply_solid_combustion rho_f {rho_f} p_f {p_f}");
            }
            nufor_core::apply_solid_combustion(
                &mut st,
                &g,
                dist.as_ref(),
                normal.as_ref(),
                rho_f,
                u_f,
                p_f,
                lane,
                &fill,
            );
        } else {
            apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
        }
    }
    // the combustion lane carries its own nine-species state beside
    // the flow state: the fill composition, then the march.
    let mut combustion_state = if matches!(model, ThermoModel::Combustion { .. }) {
        let lane = combustion_lane(model);
        let fill = match combustion_fill(cfg, lane) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("injection composition error: {e}");
                return 2;
            }
        };
        Some(nufor_core::combustion_march::CombustionState::uniform(
            lane,
            g.nx * g.ny,
            &fill,
        ))
    } else {
        None
    };
    let combustion_react = match cfg.physics.chemistry.as_deref() {
        Some("on") | Some("equilibrium") => true,
        Some("off") | Some("frozen") | None => false,
        other => {
            eprintln!("unknown chemistry setting {other:?}");
            return 2;
        }
    };
    // the Lagrangian spray leg, when the case declares a [physics.spray]
    // block. the leg is serial state the gas march does not know about, so
    // it rides only the single-rank path (the guard below keeps mpirun off
    // the spray lane). the off mode carries no parcels: the march is then
    // bitwise identical to a case with no spray block at all.
    let mut spray_leg = match &cfg.physics.spray {
        None => None,
        Some(spec) => {
            if !matches!(model, ThermoModel::Combustion { .. }) {
                eprintln!("physics.spray needs eos = \"combustion\" (the validator rejects it; this is the belt-and-suspenders)");
                return 2;
            }
            let lane = combustion_lane(model);
            match spray_wiring::SprayLeg::new(spec, &g, lane) {
                Ok(leg) => Some(leg),
                Err(e) => {
                    eprintln!("spray setup error: {e}");
                    return 2;
                }
            }
        }
    };
    let mut bc = case_boundaries(cfg);
    // the optional feed tank driving the reservoir-inflow face, if declared.
    let mut tank_slot: Option<nufor_core::feed_system::TankFeed> = None;
    // the harmonic drive on the reservoir-inflow face, if declared: the
    // config's modulation spec, and the reservoir's base stagnation state
    // (pt, rho_t) it rides on. both stay None when the case declares no
    // modulation, so the march is the unforced one and never touches the
    // reservoir's stagnation state.
    let mut drive_modulation: Option<nufor_config::ReservoirModulation> = None;
    let mut drive_base: Option<(f64, f64)> = None;
    // the axisymmetric defaults: the south side is the symmetry axis
    // (slip wall) and the north side vents unless the case says more.
    if cfg.boundaries.bottom.is_none() {
        bc.south = Bc2d::SlipWall;
    }
    if cfg.boundaries.top.is_none() {
        bc.north = Bc2d::SupersonicOutflow;
    }
    // the combustion lane's chamber inflow: a real-gas reservoir that
    // expands to the local face pressure, so the chamber holds its
    // pressure while the throat chokes. the perfect-gas reservoir
    // ghost cannot answer a real-gas closure.
    if matches!(model, ThermoModel::Combustion { .. }) {
        if let Some((rho, _u, _v, p, _t)) = case_inflow_state(cfg) {
            let lane = combustion_lane(model);
            let fill = match combustion_fill(cfg, lane) {
                Ok(f) => f,
                Err(e) => {
                    eprintln!("injection composition error: {e}");
                    return 2;
                }
            };
            let tt = p / (rho * lane.mix_gas_constant(&fill));
            // a declared tank_feed couples the reservoir to a lumped tank
            // blowdown: the injected stagnation pressure is the tank's
            // evolving pressure, stepped once per march step against the
            // chamber-side pressure. absent tank_feedback keeps the
            // historic constant reservoir.
            let tank_spec = cfg.physics.tank_feed.clone();
            tank_slot = tank_spec.and_then(|spec| {
                let area = cfg.boundaries.injector_area?;
                Some(nufor_core::feed_system::TankFeed {
                    volume: spec.volume,
                    rho: spec.rho0,
                    t: spec.t0,
                    polytrope: spec.polytrope,
                    injector_area: area,
                    r_gas: spec.r_gas,
                    gamma: spec.gamma.unwrap_or(cfg.physics.gamma),
                })
            });
            let real_gas = Bc2d::ReservoirInflowRealGas {
                pt: p,
                tt,
                rho_t: rho,
                fill,
                n_species: lane.n_species(),
                injector_area: cfg.boundaries.injector_area,
            };
            if cfg.boundaries.left == nufor_config::BoundaryKind::ReservoirInflow {
                // the harmonic drive rides on this face: record the spec
                // and the base stagnation state (pt, rho_t) the march
                // modulates. tt and the composition stay fixed, so the
                // density follows the pressure at fixed temperature, the
                // relation the reservoir state itself obeys.
                drive_modulation = cfg.boundaries.modulation;
                drive_base = Some((p, rho));
                bc.west = real_gas;
            }
        }
    }
    let cfl = cfg.numerics.cfl;
    let max_steps = if let Some(ms) = get_adhoc_max_steps() {
        ms
    } else if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    // the cut-cell geometry is STATIC: the grid and the body's signed
    // distance function do not change over the march, so the dissection
    // is built once and reused. rebuilding it every step re-measured
    // 110 by 40 cells against 16 by 16 sub-lattices ten thousand times,
    // which cost more than the solve itself.
    let cut_geom = if cfg.physics.wall_representation.as_deref() == Some("cut") {
        let cb = match case_body_fns(&cfg.body) {
            Some(cb) => cb,
            None => {
                eprintln!("wall_representation = \"cut\" needs a body in the case");
                return 2;
            }
        };
        // the axisymmetric geometry: the volume fractions and the face
        // openings are measured in the annulus, so the conservation law
        // and the geometry agree.
        Some(nufor_core::cutcell_axi_geom::AxiCutGeom::from_sdf(
            cb.0.as_ref() as &dyn Fn(f64, f64) -> f64,
            &g,
        ))
    } else {
        None
    };

    // the engine-cycle class (combustion eos + cut wall representation)
    // rides the windowed split-merge lane in nufor_core::cutcell_combustion_mpi
    // under mpirun: every rank holds the full state, the bounded-reach
    // stages run on a halo-widened column window through the same shared
    // kernel functions the serial march calls, and the pooling walk runs
    // on the merged full state where its unbounded reach needs no halo --
    // nothing communicates inside the walk. the remaining axisymmetric
    // classes keep the loud rank-0 fallback: one announcing writer, no
    // duplicated march, restart bytes rank-invariant by construction.
    // the spray leg is serial single-writer state: the parcels, their
    // accounting and the deposit are one rank's work. the replicated
    // all-rank cut march is therefore refused for a spray case --
    // every rank would race the same serial carrier -- and the case
    // falls to the loud rank-0 fallback below, the one serial writer
    // the guard already leaves standing. a spray case without mpirun
    // (the composed gates' shape) never reaches this branch.
    let spray_serial = cfg.physics.spray.is_some();
    let engine_mpi = mpi_launched()
        && !spray_serial
        && matches!(model, ThermoModel::Combustion { .. })
        && combustion_lane(model) == nufor_core::chem_lane::ChemLane::Li2004;
    if engine_mpi {
        if !(cfg.physics.wall_representation.as_deref() == Some("cut")) {
            // the staircase lanes ride the generic axi kernels, which the
            // planar lanes' decompositions cannot serve.
            if mpi_rank().unwrap_or(0) != 0 {
                mpi_shutdown();
                return 0;
            }
            eprintln!(
                "no mpi lane serves this axisymmetric class yet; \
                 falling back to the serial rank-0 march"
            );
        }
    } else if mpi_launched() {
        if mpi_rank().unwrap_or(0) != 0 {
            if spray_serial {
                // the report belongs to the serial writer: this rank must
                // not race rank 0 onto the same html path (the same guard
                // the engine lane carries).
                ENGINE_WORKER_EXIT.store(true, std::sync::atomic::Ordering::Release);
            }
            mpi_shutdown();
            return 0;
        }
        if spray_serial {
            eprintln!(
                "the spray leg is single-writer serial state; the replicated \
                 all-rank march is refused -- falling back to the serial \
                 rank-0 march"
            );
        } else {
            eprintln!(
                "no mpi lane serves the axisymmetric class yet; \
                 falling back to the serial rank-0 march"
            );
        }
    }
    // the writers gate: the engine lane lets every rank march (they hold
    // identical replicated state); the output stays rank 0's. the
    // fallback path keeps single-rank semantics as before.
    let root_only = engine_mpi && cfg.physics.wall_representation.as_deref() == Some("cut");
    let is_root = !root_only || mpi_rank().unwrap_or(0) == 0;

    let t0 = Instant::now();
    let mut t = restart_time;
    let mut steps = 0usize;
    let mut ok = true;
    let mut feed_prev_t = restart_time;
    let mut feed_draw_total = 0.0f64;
    // the tank trajectory, sampled once per march step, so the coupling can
    // be gated on the record rather than on a single printed endpoint.
    // each row carries the time, the tank pressure, the tank density and
    // the chamber pressure the tank discharged against.
    let mut feed_trajectory: Vec<FeedTankSample> = Vec::new();
    if let Some(tank) = tank_slot.as_ref() {
        feed_trajectory.push(FeedTankSample {
            time: restart_time,
            p_tank: tank.pressure(),
            rho_tank: tank.rho,
            p_down: f64::NAN,
            drawn: 0.0,
        });
    }
    // under mpirun only rank 0 keeps the progress file: every rank would
    // otherwise fight over the same stream while marching identical state.
    let mut prog = if is_root {
        progress::Progress::new(path, "2d-axi")
    } else {
        None
    };
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target.
    let mut term = termination::Termination2d::from_case(cfg, max_steps);
    // the in-loop settle detector, off unless the case's [time] section
    // names it. the verdict reads the replicated full state alone -- no
    // collective feeds it and no rank-local fragment does -- so every
    // rank holds identical samples and reaches the same stop step under
    // the induction contract.
    let settle_spec = nufor_core::settle::SettleSpec::from_time(&cfg.time);
    let mut settle_watch = nufor_core::settle::SettleWatch::new(settle_spec);
    // the wall mask for a staircase lane's settle sample: built once,
    // like the cut geometry above. on the cut lane the geometry's own
    // volume fractions answer the same question per cell, so the mask
    // is built only where the sampler will actually consult it.
    let settle_solid = if settle_watch.active() && cut_geom.is_none() {
        body.as_ref()
            .map(|b| nufor_core::solid_mask(&g, b.0.as_ref() as &dyn Fn(f64, f64) -> f64))
    } else {
        None
    };
    loop {
        if !term.keep_going(t, steps) || settle_watch.should_break() {
            break;
        }
        // the harmonic drive: rewrite the reservoir's stagnation state for
        // this step's ghost build, which reads pt and rho_t fresh from the
        // boundary every step. the factor is exactly 1.0 off the drive
        // window and at zero amplitude, and the write is skipped then, so
        // the unforced march never touches the reservoir and stays
        // bit-identical to the run with no modulation at all. the drive
        // and the tank feed cannot combine (the validator rejects the
        // pairing), so this and the tank step below never fight over pt.
        if let (Some(modu), Some((pt_base, rho_base))) = (drive_modulation, drive_base) {
            let factor = nufor_core::feed_system::reservoir_modulation_factor(
                modu.amplitude,
                modu.frequency_hz,
                modu.start_time,
                modu.stop_time,
                t,
            );
            if let Bc2d::ReservoirInflowRealGas { pt, rho_t, .. } = &mut bc.west {
                if factor != 1.0 {
                    // the drive is on: modulate the stagnation state. the
                    // temperature and the composition stay fixed, so the
                    // density follows the pressure at fixed temperature.
                    *pt = pt_base * factor;
                    *rho_t = rho_base * factor;
                } else if *pt != pt_base || *rho_t != rho_base {
                    // the drive is off (or has crossed zero) but the
                    // reservoir still holds the last modulated value: put
                    // the base state back, so the drive-off phase marches
                    // the unforced reservoir. at zero amplitude the factor
                    // is always 1.0 and the reservoir was never written,
                    // so this branch never fires and the march is untouched.
                    *pt = pt_base;
                    *rho_t = rho_base;
                }
            }
        }
        term.snapshot(&st);
        // the viscosity scale is computed BEFORE the mutable borrows: it
        // needs the state and the composition, and the march needs both
        // mutably.
        let vis_scale_pre = match (&st, &combustion_state) {
            (_, Some(spec)) => nufor_core::cutcell_viscous::viscosity_scale(
                &st,
                spec,
                cfg.physics.mu.unwrap_or(0.0),
            ),
            _ => 1.0,
        };
        let stepped_axi = if let Some(sp) = combustion_state.as_mut() {
            // the CUT-CELL lane. the staircase quantises the throat's
            // area to whole radial rows and the marched gas pays for it
            // with a lost total pressure, so the wall can instead be
            // resolved by real apertures: each cell cut against the
            // body's exact signed distance function.
            //
            // the cut-cell lane and the viscous lane do not combine
            // yet: the viscous wall stencil wants the staircase's
            // crossed faces, and the cut-cell lane brings its own
            // immersed-boundary flux. a case that asks for both says
            // so, and the run refuses rather than pretending.
            let mu_case = cfg.physics.mu.unwrap_or(0.0);
            let cut_wall = cfg.physics.wall_representation.as_deref() == Some("cut");
            if cut_wall {
                let cut = cut_geom.as_ref().expect("the cut geometry was built above");
                // the windowed engine lane under mpirun; the serial
                // kernel otherwise. both call the SAME shared stage
                // functions (closures, increments, srd, guard, scaffold,
                // transport), so a byte difference between np=1 and np>=2
                // would be a wiring error, not a scheme drift.
                let stepped_cut = if engine_mpi {
                    nufor_core::cutcell_combustion_mpi::engine_cut_step_merged_rk2(
                        &mut st,
                        sp,
                        &g,
                        cut,
                        cfl,
                        // the cut lane honours the case's reconstruction order
                        // like every other lane: a case that asks for
                        // first_order gets the first-order update.
                        cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl,
                        &bc,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                        cfg.physics.wall_temperature.unwrap_or(0.0),
                        cfg.physics.wall_emissivity.unwrap_or(0.0),
                        cfg.physics.wall_film_coefficient.unwrap_or(0.0),
                        // the case's viscosity is an ABSOLUTE value, while
                        // the closure's is the molecule's. the scale is the
                        // ratio, so the cut-cell lane transports the gas
                        // with the viscosity the case asked for and the
                        // molecular diffusivities in proportion.
                        vis_scale_pre,
                        combustion_react,
                    )
                } else {
                    nufor_core::cutcell_combustion::advance2d_combustion_axi_cut_rk2(
                        &mut st,
                        sp,
                        &g,
                        cut,
                        cfl,
                        // the cut lane honours the case's reconstruction order
                        // like every other lane: a case that asks for
                        // first_order gets the first-order update.
                        cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl,
                        &bc,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                        cfg.physics.wall_temperature.unwrap_or(0.0),
                        cfg.physics.wall_emissivity.unwrap_or(0.0),
                        cfg.physics.wall_film_coefficient.unwrap_or(0.0),
                        // the case's viscosity is an ABSOLUTE value, while
                        // the closure's is the molecule's. the scale is the
                        // ratio, so the cut-cell lane transports the gas
                        // with the viscosity the case asked for and the
                        // molecular diffusivities in proportion.
                        vis_scale_pre,
                        combustion_react,
                    )
                };
                stepped_cut
            } else if mu_case > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                nufor_core::combustion_viscous_axi::advance2d_combustion_axi_visc_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    nufor_core::combustion_viscous_axi::AxiWallOpts {
                        temperature: tw,
                        emissivity: cfg.physics.wall_emissivity.unwrap_or(0.0),
                        film_coefficient: cfg.physics.wall_film_coefficient.unwrap_or(0.0),
                        ..wall_options(cfg)
                    },
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    combustion_react,
                )
            } else {
                nufor_core::combustion_march::advance2d_combustion_axi_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    combustion_react,
                )
            }
        } else if cfg.numerics.local_time_stepping {
            advance2d_axi_lts(
                &mut st,
                &g,
                model,
                cfl,
                true,
                &bc,
                cfg.numerics.threads,
                body.as_ref()
                    .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
            )
        } else {
            advance2d_axi_rk2(
                &mut st,
                &g,
                model,
                cfl,
                true,
                &bc,
                cfg.numerics.threads,
                body.as_ref()
                    .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
            )
        };
        let dt_step = match stepped_axi {
            Ok((dt, _)) => dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        };
        t += dt_step;
        // the operator-split spray leg: the gas step has run, so the
        // parcels read the post-step gas state and the vapor they
        // compose onto the gas burns in the next step's chemistry
        // substep. the drag channel composes here too: every parcel
        // with relative velocity pushes the gas through the per-cell
        // momentum rates, and the off leg's zero parcels leave every
        // slot bitwise untouched (the no-spray baseline).
        if let (Some(leg), Some(sp)) = (spray_leg.as_mut(), combustion_state.as_mut()) {
            if let Err(e) = leg.step(&mut st, sp, &g, dt_step, combustion_lane(model)) {
                eprintln!("spray leg error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        // feed-tank coupling: sample the chamber-side pressure averaged over
        // the west (inflow) column, step the tank against it for the elapsed
        // dt, and rewrite the reservoir ghost's stagnation state for the
        // next step. off when the case declares no tank_feed.
        if let Some(tank) = tank_slot.as_mut() {
            let p_face = inlet_column_mean_pressure(&st, &g, combustion_state.as_ref());
            match tank.step(p_face, t - feed_prev_t) {
                Ok(step) => {
                    feed_prev_t = t;
                    if let Bc2d::ReservoirInflowRealGas { pt, rho_t, tt, .. } = &mut bc.west {
                        // mirror the tank state into the reservoir ghost:
                        // pt = rho_t * R_mix * tt holds by construction.
                        *pt = tank.pressure();
                        *tt = tank.t;
                        *rho_t = tank.rho;
                    }
                    feed_draw_total += step.dm;
                    feed_trajectory.push(FeedTankSample {
                        time: t,
                        p_tank: tank.pressure(),
                        rho_tank: tank.rho,
                        p_down: p_face,
                        drawn: feed_draw_total,
                    });
                }
                Err(err) => {
                    // a failed tank step is a failed run: swallowing it here
                    // left the reservoir pumping mass no reservoir could supply.
                    eprintln!("tank feed step failed at t {:e}: {}", t, err);
                    ok = false;
                    break;
                }
            }
        }
        // the cut-cell lane resolves the wall itself through real
        // apertures: a cell whose centre sits in the body can still be
        // mostly fluid, and stamping the stagnant fill onto those puts
        // a high-pressure plug inside the throat jet, so the generic
        // solid restore only runs for the staircase lanes.
        let wall_stomp = if cfg.physics.wall_representation.as_deref() == Some("cut") {
            None
        } else {
            body.as_ref()
        };
        if let Some((dist, normal)) = wall_stomp {
            if matches!(model, ThermoModel::Combustion { .. }) {
                // the combustion closure reads the perfect-gas inert
                // reference as burned gas at an absurd temperature; the
                // solid cells keep the case's own fill state instead.
                if std::env::var("NUFOR_TRACE_SOLID").is_ok() {
                    eprintln!("trace: per-step solid restore (combustion fill)");
                }
                let lane = combustion_lane(model);
                let fill = solid_fill_cache.get_or_insert_with(|| {
                    combustion_fill(cfg, lane).unwrap_or_else(|_| lane.zero_fill())
                });
                apply_solid_combustion(
                    &mut st,
                    &g,
                    dist.as_ref(),
                    normal.as_ref(),
                    solid_rho_p.0,
                    0.0,
                    solid_rho_p.1,
                    lane,
                    fill,
                );
            } else {
                apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
            }
        }
        // the residual is the change the step made to the conserved
        // field, measured against the field the step started from and
        // after the wall restore, so it covers everything the step wrote.
        term.measure(&st);
        steps += 1;
        // the settle sample rides the post-step replicated state: one
        // observable, the sonic station's mass flow, judged against the
        // window the case set. the residual screen gates the latch when
        // the case also asked for a residual. inert unless active.
        if settle_watch.active() {
            let sample = nufor_core::settle::sonic_station_mass_flow(
                &g,
                &st,
                model,
                combustion_state.as_ref(),
                cut_geom.as_ref(),
                settle_solid.as_ref().map(|arc| arc.as_slice()),
            );
            settle_watch.observe(steps, sample, !term.wanted() || term.converged());
        }
        if let Some(p) = prog.as_mut() {
            let dt_last = match stepped_axi {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            // the readout comes from the lane's own closure: the
            // perfect-gas form misreads the combustion and equilibrium
            // air lanes. the field scan is the expensive part, so it
            // rides the kept-sample cadence.
            let extra = if steps % 50 == 1 {
                progress_readout(
                    cfg,
                    &g,
                    &st,
                    &body,
                    model,
                    None,
                    combustion_state.as_ref(),
                    false,
                    term.residual(),
                    None,
                )
            } else {
                progress::SampleExtra::default()
            };
            p.tick(steps as u64, t, dt_last, &st, extra);
        }
        if is_root && steps % 200 == 0 {
            println!(
                "step {steps} t={t:.4} wall={:.1}s",
                t0.elapsed().as_secs_f64()
            );
        }
        // the wall duty is the bracket's discriminating observable. it
        // costs a wall stencil walk, so it rides the kept sample's
        // fifty step cadence rather than every step, and it does NOT
        // wait for the vtk interval: the interval is an output choice,
        // and the duty's cadence belongs to the measurement, not to the
        // output volume.
        if is_root && steps % WALL_DUTY_STRIDE == 0 {
            if let Some(sample) = wall_duty_sample(cfg, &st, &g, combustion_state.as_ref()) {
                write_wall_duty_row(&case_dir(path), steps, t, &sample);
            }
        }
        // interval snapshots: a long march should not lose everything
        // when a late step goes bad; the interval vtk keeps the last
        // checkpoint on disk (same name as the final write).
        let iv = cfg.output.interval_steps as usize;
        if is_root && iv > 0 && steps % iv == 0 {
            let rc = write_case_vtk2d_model(
                path,
                &cfg.metadata.name,
                &g,
                &st,
                model,
                None,
                combustion_state.as_ref(),
            );
            if rc != 0 {
                eprintln!("interval output failed at step {steps}");
            }
            if cfg.output.keep_interval_fields {
                keep_numbered_snapshot(path, &cfg.metadata.name, steps, t);
            }
            // the run-log ride-along is the expensive half of the
            // interval write (it walks the field again); keep it on
            // the 200-step cadence even when the vtk writes faster.
            if steps % 200 == 0 {
                write_run_log_2d(
                    cfg,
                    path,
                    &g,
                    &st,
                    model,
                    None,
                    combustion_state.as_ref(),
                    steps,
                    t,
                    t0.elapsed().as_secs_f64(),
                );
                let dst = case_dir(path).join("run-log-last.txt");
                let _ = std::fs::rename(case_dir(path).join("run-log.txt"), dst);
            }
        }
    }
    // the engine lane marches on every rank from identical replicated
    // state; the answer belongs to rank 0. the other ranks leave without
    // touching a file -- that guard is what stops the pre-fix behaviour
    // where every rank duplicated the serial march and raced on the
    // outputs. their session still finalizes, or mpirun exits nonzero.
    if engine_mpi && !is_root {
        ENGINE_WORKER_EXIT.store(true, std::sync::atomic::Ordering::Release);
        mpi_shutdown();
        if ok {
            return 0;
        }
        return 1;
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        // the residual lines ride the summary only when the case asked
        // for a residual, so an ordinary run's output stays as it was.
        let residual_lines = if term.wanted() {
            format!(
                "\nfinal residual: {:.3e}\nconverged: {}",
                term.residual(),
                term.converged()
            )
        } else {
            String::new()
        };
        // the engine lane's marker names the coverage it actually gave:
        // under mpirun the cut wall rides the windowed split-merge lane,
        // otherwise the class runs the serial kernel (single rank or the
        // loud fallback above). a claim of the marker without the lane
        // would be lying about coverage, exactly as the planar gate
        // polices in reverse.
        let lane_marker = if engine_mpi {
            "axisymmetric-mpi-cut"
        } else {
            "axisymmetric"
        };
        // the settle verdict rides the summary only when the case named
        // the detector, so an ordinary run's output stays as it was.
        let settle_lines = settle_watch.summary();
        println!(
            "case {} ({})\nthink: {lane_marker}, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s{}{}{}",
            cfg.metadata.name,
            path,
            g.nx,
            g.ny,
            steps,
            t,
            t0.elapsed().as_secs_f64(),
            residual_lines,
            tank_slot
                .as_ref()
                .map(|tk| format!(
                    "\ntank: p_t {:.3e} pa, drew {:.6e} kg over the run",
                    tk.pressure(),
                    feed_draw_total
                ))
                .unwrap_or_default(),
            settle_lines
        );
        let rc = write_case_vtk2d_model(
            path,
            &cfg.metadata.name,
            &g,
            &st,
            model,
            None,
            combustion_state.as_ref(),
        );
        if rc == 0 {
            write_run_log_2d(
                cfg,
                path,
                &g,
                &st,
                model,
                None,
                combustion_state.as_ref(),
                steps,
                t,
                t0.elapsed().as_secs_f64(),
            );
            if !feed_trajectory.is_empty() {
                write_feed_tank_csv(path, &feed_trajectory);
            }
        }
        // the spray leg's receipt: the burn-out accounting and the
        // chamber's response, the gate's evidence. the one serial writer
        // writes it (rank 0 under mpirun; the only rank present when the
        // case runs without it). the off mode's zero-parcel receipt is
        // the no-spray baseline the bitwise gate reads.
        if let (Some(leg), Some(sp)) = (spray_leg.as_ref(), combustion_state.as_ref()) {
            if let Err(e) =
                leg.write_receipt(path, &g, &st, sp, steps, t, cfl, combustion_lane(model))
            {
                eprintln!("spray receipt error: {e}");
            }
        }
        if let Some(rpath) = &cfg.time.restart_out {
            if let Err(e) = write_restart2d(
                Path::new(rpath),
                &st,
                Restart2dMeta {
                    nx: g.nx,
                    ny: g.ny,
                    mesh_faces: Some(g.faces_x.clone()),
                    mesh_faces_y: Some(g.faces_y.clone()),
                    gamma,
                    time: t,
                    step: restart_step + steps as u64,
                },
            ) {
                eprintln!("restart write error: {e}");
            }
        }
        // under mpirun rank 0 still holds an open mpi session on this
        // path: the non-root ranks finalized at the dispatch guard above,
        // so rank 0 has to finalize too or mpirun reports abnormal
        // termination and exits nonzero even though the work succeeded.
        mpi_shutdown();
        rc
    } else {
        if let Some(p) = prog.as_mut() {
            p.finish(false, steps as u64, t);
        }
        mpi_shutdown();
        1
    }
}

/// march a uniform-IC unstructured case to its final time and report.
fn march_msh_uniform(
    cfg: &CaseConfig,
    path: &str,
    ug: Ugrid,
    st: &mut ConservedState2d,
    gamma: f64,
    model: ThermoModel,
) -> i32 {
    let cfl = cfg.numerics.cfl;
    let max_steps = if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    let nc = ug.cell_area.len();
    let t0 = Instant::now();
    let (mut t, mut steps) = (0.0, 0usize);
    let mut ok = true;
    let mut prog = progress::Progress::new(path, "2d-msh");
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target.
    let mut term = termination::Termination2d::from_case(cfg, max_steps);
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(st);
        let stepped = match cfg.numerics.reconstruction {
            Reconstruction::Muscl => advance_ugrid_recon(st, &ug, gamma, cfl, model, true),
            Reconstruction::FirstOrder => advance_ugrid_recon(st, &ug, gamma, cfl, model, false),
        };
        let dt_last = match stepped {
            Ok((dt, _)) => dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        };
        t += dt_last;
        term.measure(st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            p.tick(
                steps as u64,
                t,
                dt_last,
                st,
                progress::SampleExtra::default(),
            );
        }
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        if let Some(rpath) = &cfg.time.restart_out {
            // the structured restart format requires nx*ny dims, which
            // an unstructured cell count cannot honor; dump the raw
            // state (n, then rho/mx/my/e) for offline inspection.
            let mut out = Vec::with_capacity(8 + 4 * nc * 8);
            out.extend_from_slice(&(nc as u64).to_le_bytes());
            for a in [&st.rho, &st.mx, &st.my, &st.e] {
                for v in a {
                    out.extend_from_slice(&v.to_le_bytes());
                }
            }
            if let Err(e) = std::fs::write(rpath, &out) {
                eprintln!("state dump failed: {e}");
            } else {
                println!("state dump: {rpath}");
            }
        }
        // the residual lines ride the summary only when the case asked
        // for a residual.
        let residual_lines = if term.wanted() {
            format!(
                "\nfinal residual: {:.3e}\nconverged: {}",
                term.residual(),
                term.converged()
            )
        } else {
            String::new()
        };
        println!(
            "case {} ({})\nmesh: {} cells ({} faces)\nsteps: {}\ntime: {:.5}\nwall: {:.3}s{}",
            cfg.metadata.name,
            path,
            nc,
            ug.face_left.len(),
            steps,
            t,
            t0.elapsed().as_secs_f64(),
            residual_lines
        );
        0
    } else {
        if let Some(p) = prog.as_mut() {
            p.finish(false, steps as u64, t);
        }
        1
    }
}

/// the body-fitted (curvilinear) axisymmetric runner: the sphere-cone
/// O-grid with the wall IN the mesh. selected by
/// [mesh] source = "sphere-cone-o-grid".
fn run_case_axi_curv(cfg: &CaseConfig, path: &str) -> i32 {
    use nufor_core::curvilinear::{advance2d_axi_curv, CurvGrid, Freestream};

    // the o-grid lane now has an mpi decomposition: under mpirun every
    // rank advances its owned column slab of the replicated state
    // through the merged curvilinear step (nufor_core::curvilinear_mpi),
    // and rank 0 alone writes the field and the report. a plain launch
    // (no mpirun) runs the untouched serial kernel. the merge moves
    // bytes, never arithmetic, so the np field is byte-identical to the
    // serial march (validated against cases/curv-axi-twin).
    let mpi_ogrid = mpi_launched();
    let is_root = mpi_rank().unwrap_or(0) == 0;

    let sc = match &cfg.body {
        Some(nufor_config::BodySection::SphereCone {
            rn,
            delta_deg,
            rb,
            xc,
        }) => SphereCone {
            rn: *rn,
            delta: delta_deg.to_radians(),
            rb: *rb,
            xc: *xc,
        },
        _ => {
            eprintln!("o-grid runner needs [body] sphere_cone geometry");
            return 2;
        }
    };
    let ny = match cfg.mesh.ny {
        Some(v) => v as usize,
        None => {
            eprintln!("o-grid runner needs [mesh] ny (the wall-normal cell count)");
            return 2;
        }
    };
    let g = CurvGrid::over_sphere_cone(&sc, cfg.mesh.nx as usize, ny, 6.0, 2.0);
    let model = model_from_config(cfg);
    let (rho0, u0, p0) = match &cfg.initial_condition {
        nufor_config::InitialCondition::Uniform { rho, u, p, .. } => (*rho, *u, *p),
        _ => {
            eprintln!("o-grid runner needs a uniform initial condition");
            return 2;
        }
    };
    let e_int = match nufor_core::eqair_energy(&[rho0], &[p0]) {
        Ok(v) => v[0],
        Err(e) => {
            eprintln!("initial condition error: {e}");
            return 2;
        }
    };
    let et = e_int + 0.5 * u0 * u0;
    let n = g.nx * g.ny;
    let mut st = ConservedState2d {
        rho: vec![rho0; n],
        mx: vec![rho0 * u0; n],
        my: vec![0.0; n],
        e: vec![rho0 * et; n],
    };
    let fs = Freestream {
        rho: rho0,
        u: u0,
        p: p0,
    };
    let cfl = cfg.numerics.cfl;
    let max_steps = if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    let t0 = Instant::now();
    let mut t = 0.0;
    let mut steps = 0usize;
    let mut ok = true;
    // the progress file belongs to the writer: under mpirun only rank 0
    // opens it (the windowed-cut lane's convention). on the serial path
    // is_root is true, so the serial behavior is unchanged.
    let mut prog = if is_root {
        progress::Progress::new(path, "2d-ogrid")
    } else {
        None
    };
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target. every rank holds the same merged
    // state after each step, so the stop decision is the same on every
    // rank and the loop ends everywhere together.
    let mut term = termination::Termination2d::from_case(cfg, max_steps);
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        // one explicit step. the mpi lane advances this rank's owned
        // columns of the replicated state and the gather/bcast merge
        // hands every rank the same full state back; the serial launch
        // runs the untouched kernel. the runner reads dt only — the
        // termination residual is measured from the field snapshot.
        let dt_last = if mpi_ogrid {
            match nufor_core::curvilinear_mpi::curv_step_merged(&mut st, &g, model, cfl, fs) {
                Ok(dt) => dt,
                Err(e) => {
                    eprintln!("solver error at step {steps}: {e}");
                    ok = false;
                    break;
                }
            }
        } else {
            match advance2d_axi_curv(&mut st, &g, model, cfl, fs) {
                Ok((dt, _)) => dt,
                Err(e) => {
                    eprintln!("solver error at step {steps}: {e}");
                    ok = false;
                    break;
                }
            }
        };
        t += dt_last;
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            p.tick(
                steps as u64,
                t,
                dt_last,
                &st,
                progress::SampleExtra::default(),
            );
        }
        if is_root && steps % 200 == 0 {
            println!(
                "step {steps} t={t:.4} wall={:.1}s",
                t0.elapsed().as_secs_f64()
            );
        }
    }
    // the merged answer belongs to the writer: the non-root ranks have
    // marched their slabs and hold the merged state, but the field, the
    // summary and the report are rank 0's. the flag keeps the outer
    // report block off this rank's exit path (the engine lane's idiom).
    if mpi_ogrid && !is_root {
        ENGINE_WORKER_EXIT.store(true, std::sync::atomic::Ordering::Release);
        mpi_shutdown();
        if ok {
            return 0;
        }
        return 1;
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        // the residual lines ride the summary only when the case asked
        // for a residual.
        let residual_lines = if term.wanted() {
            format!(
                "\nfinal residual: {:.3e}\nconverged: {}",
                term.residual(),
                term.converged()
            )
        } else {
            String::new()
        };
        // the lane marker: under mpirun the summary says so, the way the
        // windowed-cut lane's "[mpi cut]" marker lets its gate prove the
        // mpi branch ran instead of a silent serial fallback.
        let lane = if mpi_ogrid { " [mpi o-grid]" } else { "" };
        println!(
            "case {} ({}){lane}\nthink: axisymmetric o-grid, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s{}",
            cfg.metadata.name,
            path,
            g.nx,
            g.ny,
            steps,
            t,
            t0.elapsed().as_secs_f64(),
            residual_lines
        );
        let dir = case_dir(path);
        let dst = dir.join(format!("{}.vtk", cfg.metadata.name));
        let rc = match nufor_core::write_vtk_curv(&dst, &g, &mut st, model) {
            Ok(()) => {
                println!("wrote: {}", dst.display());
                0
            }
            Err(e) => {
                eprintln!("vtk write error: {e}");
                1
            }
        };
        // under mpirun rank 0 holds an open mpi session from the guard
        // above: finalize here or mpirun reports abnormal termination
        // even though the work succeeded. no-op on the serial path.
        mpi_shutdown();
        rc
    } else {
        if let Some(p) = prog.as_mut() {
            p.finish(false, steps as u64, t);
        }
        mpi_shutdown();
        1
    }
}

fn run_case_1d(cfg: &CaseConfig, path: &str) -> i32 {
    let g = match build_1d_mesh(&cfg.mesh) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let mut state = match ic_from_case(&cfg.initial_condition, g.centers.len(), cfg.physics.gamma) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("initial condition error: {e}");
            return 2;
        }
    };
    let max_steps = if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    let ecfg = EulerConfig {
        gamma: cfg.physics.gamma,
        cfl: cfg.numerics.cfl,
        dx: g.dx,
        left: bc1d(cfg.boundaries.left),
        right: bc1d(cfg.boundaries.right),
        max_steps,
        t_end: cfg.time.final_time,
        tol: cfg.time.residual_target.unwrap_or(0.0),
        residual_streak: cfg.time.residual_streak,
    };
    let t0 = Instant::now();
    let mut prog = progress::Progress::new(path, "1d");
    match euler_solve(&mut state, &ecfg) {
        Ok(r) => {
            if let Some(p) = prog.as_mut() {
                p.finish_1d(true, &r.log, r.converged, r.residual);
            }
            println!(
                "case {} ({})\nsteps: {}\ntime: {:.4}\nfinal residual: {:.3e}\nconverged: {}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                r.steps,
                r.time,
                r.residual,
                r.converged,
                t0.elapsed().as_secs_f64()
            );
            write_case_outputs(
                path,
                &cfg.metadata.name,
                &g,
                &state,
                &cfg.output.formats,
                cfg.physics.gamma,
            )
        }
        Err(e) => {
            if let Some(p) = prog.as_mut() {
                p.finish_1d(false, &[], false, 0.0);
            }
            euler_error(e)
        }
    }
}

fn write_case_outputs(
    case_path: &str,
    name: &str,
    g: &Grid1d,
    st: &ConservedState,
    formats: &[OutputFormat],
    gamma: f64,
) -> i32 {
    let out = OutputState {
        centers: &g.centers,
        rho: &st.rho,
        m: &st.m,
        e: &st.e,
        gamma,
    };
    let dir = match Path::new(case_path).parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => PathBuf::from("."),
    };
    let mut ok = true;
    for f in formats {
        let ext = match f {
            OutputFormat::Csv => "csv",
            OutputFormat::Vtk => "vtk",
            OutputFormat::Hdf5 => "h5",
        };
        let dst = dir.join(format!("{name}.{ext}"));
        let res = match f {
            OutputFormat::Csv => write_csv(&dst, &out),
            OutputFormat::Vtk => write_vtk(&dst, &out),
            OutputFormat::Hdf5 => write_h5(&dst, &out, 0.0),
        };
        match res {
            Ok(()) => println!("wrote: {}", dst.display()),
            Err(e) => {
                ok = false;
                eprintln!("output error ({ext}): {e}");
            }
        }
    }
    if ok {
        0
    } else {
        1
    }
}

#[allow(clippy::too_many_arguments)]
/// solve a 2d case: blast or uniform IC on a uniform or imported rectilinear mesh.
/// the cae readout the heartbeat samples on its emit cadence: surface
/// force coefficients integrated over the body band, the peak wall
/// heat flux when the case is viscous, and a density-change residual
/// as the march's convergence measure. everything optional so a plain
/// shock tube case pays nothing.
fn progress_readout(
    cfg: &CaseConfig,
    g: &Grid2d,
    st: &nufor_core::ConservedState2d,
    body: &Option<CaseBodyFns>,
    model: ThermoModel,
    species: Option<&nufor_core::species::SpeciesState>,
    combustion: Option<&nufor_core::combustion_march::CombustionState>,
    viscous: bool,
    residual: f64,
    planar_cut: Option<&nufor_core::cutcell_planar_geom::PlanarCutGeom>,
) -> progress::SampleExtra {
    let n = st.rho.len();
    // cell pressure through the run's own closure
    let u: Vec<f64> = (0..n).map(|k| st.mx[k] / st.rho[k].max(1e-12)).collect();
    let v: Vec<f64> = (0..n).map(|k| st.my[k] / st.rho[k].max(1e-12)).collect();
    let e_int: Vec<f64> = (0..n)
        .map(|k| st.e[k] / st.rho[k].max(1e-12) - 0.5 * (u[k] * u[k] + v[k] * v[k]))
        .collect();
    let p: Vec<f64> = match (species, combustion) {
        (_, Some(sp)) => (0..n)
            .map(|k| {
                let mut y = [0.0f64; nufor_core::combustion_thermo::NS];
                #[allow(clippy::needless_range_loop)]
                for s in 0..nufor_core::combustion_thermo::NS {
                    y[s] = sp.y[s][k];
                }
                nufor_core::combustion_closure::pressure_at(st.rho[k], e_int[k], &y)
            })
            .collect(),
        (Some(sp), None) => {
            // the closure is a batch kernel owned by the fortran core.
            // if the fortran side rejects the batch the lane falls back
            // to the reference implementation rather than losing the
            // field altogether.
            match nufor_core::species_fortran::closure(&st.rho, &e_int, &sp.y) {
                Ok(fields) => fields.p,
                Err(_) => (0..n)
                    .map(|k| {
                        let mut y = [0.0f64; 5];
                        for (ys, ysrc) in y.iter_mut().zip(sp.y.iter()) {
                            *ys = ysrc[k];
                        }
                        nufor_core::species_closure::pressure_at(st.rho[k], e_int[k], &y)
                    })
                    .collect(),
            }
        }
        (None, None) => nufor_core::thermo_pressure(model, &st.rho, &e_int, &u, &v)
            .unwrap_or_else(|_| vec![0.0; n]),
    };
    // the residual the viewer shows is the solver's own convergence
    // metric: the largest absolute change the step made to any cell's
    // conserved variables. it is the same number `time.residual_target`
    // is measured against, so the viewer and the stop criterion agree.
    //
    // it used to be a freestream-deviation proxy, max|rho - rho_initial|
    // over the fluid cells, which is a different quantity: it cannot
    // reach a small target on a case with a body, because the
    // stagnation compression alone is a few percent of the freestream
    // density.
    // peak temperature through the same closure the field render uses
    let t_max: Option<f64> = match (species, combustion) {
        (_, Some(sp)) => (0..n)
            .map(|k| {
                let mut y = [0.0f64; nufor_core::combustion_thermo::NS];
                #[allow(clippy::needless_range_loop)]
                for s in 0..nufor_core::combustion_thermo::NS {
                    y[s] = sp.y[s][k];
                }
                nufor_core::combustion_closure::temperature_at(e_int[k], &y)
            })
            .fold(None::<f64>, |a, t| {
                Some(match a {
                    Some(m) if m >= t => m,
                    _ => t,
                })
            }),
        (_, None) => nufor_core::thermo_temperature(model, &st.rho, &p)
            .ok()
            .and_then(|ts| {
                ts.iter().cloned().fold(None::<f64>, |a, t| {
                    Some(match a {
                        Some(m) if m >= t => m,
                        _ => t,
                    })
                })
            }),
    };
    // the peak pressure through the run's own closure, so the tick's
    // readout agrees with the march (the perfect-gas form misreads the
    // eqair and combustion lanes).
    let p_peak = p.iter().copied().filter(|v| *v > 0.0).fold(None, |a, v| {
        Some(match a {
            Some(m) if m >= v => m,
            _ => v,
        })
    });
    let mut extra = progress::SampleExtra {
        residual,
        t_max,
        p_peak,
        ..Default::default()
    };
    let Some((dist, _normal)) = body else {
        return extra;
    };
    // freestream dynamic pressure for the coefficients
    let (rho_fs, u_fs) = match &cfg.initial_condition {
        nufor_config::InitialCondition::Uniform { rho, u, .. } => (*rho, *u),
        nufor_config::InitialCondition::TwoState { left, .. } => (left.rho, left.u),
        nufor_config::InitialCondition::Blast { ambient, .. } => (ambient.rho, ambient.u),
        // a chamber case has no freestream dynamic pressure to
        // normalize against; force coefficients off there.
        nufor_config::InitialCondition::Quasi1d { .. } => return extra,
    };
    let q_inf = 0.5 * rho_fs * u_fs * u_fs;
    if q_inf <= 0.0 {
        return extra;
    }
    // the wall heat flux comes from the shared estimator below, so the
    // heartbeat and the run log report the same flux the march applies.
    let mut q_max = 0.0f64;
    // the surface load comes from the body's own boundary, not from a band
    // of cells beside it: the band-cell proxy's area scaled with the grid,
    // so the same flow reported different coefficients on every mesh, and
    // its load missed part of the wetted perimeter.
    // the cut lane owns its own force integral: the wall is an exact
    // embedded boundary, so the pressure comes from the cut cell that
    // holds each wall segment rather than from a band of cells beside a
    // staircase.
    let load = match planar_cut {
        Some(cut) => {
            let mu_cut = cfg.physics.mu.unwrap_or(0.0);
            match nufor_core::cutcell_planar_force::planar_cut_surface_force(
                g,
                cut,
                &p,
                if mu_cut > 0.0 { Some(st) } else { None },
                mu_cut,
            ) {
                Ok(force) => {
                    let samples =
                        (force.surface / g.dx.min(g.dy).max(1e-30)).ceil().max(0.0) as usize;
                    Some((force.fx, force.fy, samples))
                }
                Err(e) => {
                    eprintln!("cut-lane surface force error: {e}");
                    None
                }
            }
        }
        None => body_surface_load(cfg, g, &p),
    };
    let (fx, fy, hits) = load.unwrap_or((0.0, 0.0, 0usize));
    // the shared wall-flux estimator: the march's own stencil and
    // transport, so the heartbeat and the run log carry the same flux.
    if viscous && cfg.physics.wall_temperature.unwrap_or(0.0) > 0.0 {
        let mask = nufor_core::solid_mask(g, dist.as_ref());
        let cat = catalytic_wall_choice(cfg)
            .unwrap_or(nufor_core::catalytic::CatalyticWall::NonCatalytic);
        if let Ok(rep) = nufor_core::wall_flux::wall_flux(
            st,
            g,
            &wall_flux_setup(cfg, model, cat),
            species,
            mask.as_slice(),
        ) {
            q_max = rep.peak_w_m2;
        }
    }
    if hits > 0 {
        // the coefficient is normalized by the body's own reference area,
        // not by a band-cell count: the band-cell proxy scales with the
        // grid resolution, so the same flow reported different
        // coefficients on every mesh.
        if let Some((a_ref, _l_ref)) = case_reference_dimensions(cfg) {
            extra.cd = Some(fx / (q_inf * a_ref));
            extra.cl = Some(fy / (q_inf * a_ref));
        }
        extra.q_max = if q_max > 0.0 { Some(q_max) } else { None };
    }
    extra
}

fn run_case_2d(cfg: &CaseConfig, path: &str) -> i32 {
    let mesh = &cfg.mesh;
    // a gmsh .msh file drives the unstructured 2d solver instead.
    if let (Some(mp), true) = (
        mesh.path.as_deref(),
        mesh.path.as_deref().unwrap_or("").ends_with(".msh"),
    ) {
        return run_case_2d_msh(cfg, path, mp);
    }
    let g = match build_2d_mesh_in(mesh, Some(&case_dir(path))) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let gamma = cfg.physics.gamma;
    let model = model_from_config(cfg);
    // a [time] restart_in seeds the march from a prior run's state; the
    // mesh dims must match the case file's.
    let mut restart_step = 0u64;
    let mut restart_time = 0.0f64;
    let mut restart_aux: Option<Vec<f64>> = None;
    // a park5 restart carries the composition planes beside the flow state;
    // the species layout is a distinct magic, so read it first and fall back
    // to the conserved-only reader.
    let mut restart_species: Option<Vec<Vec<f64>>> = None;
    let mut st = match &cfg.time.restart_in {
        Some(rpath) => {
            let rd = match read_restart2d_species(Path::new(rpath))
                .or_else(|_| read_restart2d(Path::new(rpath)))
            {
                Ok(rd) => rd,
                Err(e) => {
                    eprintln!("restart read error: {e}");
                    return 2;
                }
            };
            if rd.nx != g.nx || rd.ny != g.ny {
                eprintln!(
                    "restart mesh {}x{} does not match case {}x{}",
                    rd.nx, rd.ny, g.nx, g.ny
                );
                return 2;
            }
            // the cell count alone does not identify the mesh. two graded
            // grids can share a shape and differ in their face coordinates,
            // and reading one onto the other would apply the field to the
            // wrong physical locations with no error. a restart written
            // without a mesh block is accepted, since older files carry no
            // identity to check.
            if !nufor_core::mesh_matches(&g, rd.mesh_faces.as_deref(), rd.mesh_faces_y.as_deref()) {
                eprintln!(
                    "restart mesh coordinates do not match the case mesh; \
                     refusing to apply the state to a different grid"
                );
                return 2;
            }
            restart_step = rd.step;
            restart_time = rd.time;
            restart_aux = rd.aux.filter(|a| a.len() == g.nx * g.ny);
            restart_species = rd
                .species
                .filter(|pls| pls.len() == 5 && pls.iter().all(|pl| pl.len() == g.nx * g.ny));
            rd.state
        }
        None => match ic2d_from_case_model(&cfg.initial_condition, &g, gamma, model, cfg) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("initial condition error: {e}");
                return 2;
            }
        },
    };
    let body = case_body_fns(&cfg.body);
    // the planar cut-cell lane resolves the wall as an exact embedded
    // boundary instead of a staircase. the geometry is static, so the
    // dissection is built once and reused.
    let planar_cut = if cfg.physics.wall_representation.as_deref() == Some("cut") {
        let Some(verts) = body_boundary_polygon(&cfg.body) else {
            eprintln!("wall_representation = \"cut\" needs a body in the case");
            return 2;
        };
        Some(
            nufor_core::cutcell_planar_geom::PlanarCutGeom::from_polygon(
                &verts, g.nx, g.ny, &g.faces_x, &g.faces_y,
            ),
        )
    } else {
        None
    };
    // the viscous lane owns its wall: the solid fill takes the freestream
    // reference (the eqair closure reads the scalar inert reference as a
    // cold dense slug) and the slip band projection stays off so the
    // no-slip wall fluxes do the braking.
    let visc_no_slip = cfg.physics.mu.is_some_and(|m| m > 0.0);
    // every body lane fills its solid cells with the freestream: the
    // inert default (rho 1, p 1 Pa) sits next to a 101 kPa flow, and the
    // muscl slope at the body-adjacent cells reads that neighbour, so the
    // solid state has to be the clean freestream on every closure.
    let fs_ref = match &cfg.initial_condition {
        nufor_config::InitialCondition::Uniform { rho, u, p, .. } => Some((*rho, *p, *u)),
        _ => None,
    };
    // the damping sponge the case asked for: relax the outer band toward
    // the freestream each step so acoustic energy dies before it reaches
    // the reflecting boundaries. strength and depth come from the case;
    // strength is in 1/second, full strength at the boundary, quadratic
    // ramp to zero at the inner edge.
    let sponge = cfg.sponge.as_ref().map(|sp| {
        let sides = sp.edges.as_ref().map(|edges| {
            edges
                .iter()
                .map(|e| match e {
                    nufor_config::SpongeEdge::Left => SpongeSide::Left,
                    nufor_config::SpongeEdge::Right => SpongeSide::Right,
                    nufor_config::SpongeEdge::Top => SpongeSide::Top,
                    nufor_config::SpongeEdge::Bottom => SpongeSide::Bottom,
                })
                .collect::<Vec<_>>()
        });
        let (rho_inf, u_inf, p_inf) = match &cfg.initial_condition {
            nufor_config::InitialCondition::Uniform { rho, u, p, .. } => (*rho, *u, *p),
            _ => (1.225, 0.0, 101_325.0),
        };
        (
            match sp.depth_m {
                Some(d) => Sponge::with_depth_m(sp.depth_cells, d, sp.absorption, sides),
                None => Sponge::new(sp.depth_cells, sp.absorption, sides),
            },
            SpongeTarget {
                rho: rho_inf,
                u: u_inf,
                v: 0.0,
                p: p_inf,
                gamma,
            },
        )
    });
    // the band projection and the wall flux must agree on the wall: a
    // viscous lane applies a no-slip wall flux and the band projection
    // must not also bounce the normal component off the same cells.
    // NUFOR_BAND=slip restores the old bounce for the ablation.
    let band_no_slip = visc_no_slip && std::env::var("NUFOR_BAND").as_deref() != Ok("slip");
    // the cut lane seals the wall with real apertures instead, so the
    // centre-solid partly-fluid cells must keep the seeded state.
    let init_stomp = if cfg.physics.wall_representation.as_deref() == Some("cut") {
        None
    } else {
        body.as_ref()
    };
    if let Some((dist, normal)) = init_stomp {
        if matches!(model, ThermoModel::Combustion { .. }) {
            // the combustion closure reads the scalar inert reference
            // (rho 1, e 2.5) as unburned gas at an absurd temperature;
            // fill the solid with the case's own fill state instead.
            match &cfg.initial_condition {
                nufor_config::InitialCondition::Uniform { rho, u, p, .. } => {
                    let lane = combustion_lane(model);
                    let fill = combustion_fill(cfg, lane).unwrap_or_else(|e| {
                        eprintln!("injection composition error: {e}");
                        lane.zero_fill()
                    });
                    apply_solid_combustion(
                        &mut st,
                        &g,
                        dist.as_ref(),
                        normal.as_ref(),
                        *rho,
                        *u,
                        *p,
                        lane,
                        &fill,
                    );
                }
                _ => apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma),
            }
        } else if let Some((rho_fs, p_fs, _u_fs)) = fs_ref {
            apply_solid_ref(
                &mut st,
                &g,
                dist.as_ref(),
                normal.as_ref(),
                gamma,
                Some((rho_fs, p_fs)),
                band_no_slip,
            );
        } else {
            apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
        }
    }
    let bc = case_boundaries(cfg);
    // park5 cases carry the composition beside the flow state: pure
    // nitrogen for the dissociation gates, standard air otherwise.
    let mut park5_species = if matches!(model, ThermoModel::Park5 { .. }) {
        let built = match restart_species.take() {
            Some(pls) => nufor_core::species::SpeciesState::from_planes(pls),
            None => {
                let y0 = park5_start_composition(cfg);
                if cfg.physics.gas.as_str() == "n2" {
                    nufor_core::species::SpeciesState::uniform(g.nx * g.ny, &y0)
                } else {
                    Ok(nufor_core::species::SpeciesState::air(g.nx * g.ny))
                }
            }
        };
        Some(match built {
            Ok(s) => s,
            Err(e) => {
                eprintln!("park5 initial composition error: {e}");
                return 2;
            }
        })
    } else {
        None
    };
    // the combustion lane carries its own 9-species state: the
    // stoichiometric unburned fill (a chamber case reseeds through
    // the inflow boundary). chemistry off freezes the composition.
    let mut combustion_state = if matches!(model, ThermoModel::Combustion { .. }) {
        let lane = combustion_lane(model);
        let fill = match combustion_fill(cfg, lane) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("injection composition error: {e}");
                return 2;
            }
        };
        Some(nufor_core::combustion_march::CombustionState::uniform(
            lane,
            g.nx * g.ny,
            &fill,
        ))
    } else {
        None
    };
    let combustion_react = match cfg.physics.chemistry.as_deref() {
        Some("off") => false,
        Some("on") | None => true,
        Some(other) => {
            eprintln!("unknown chemistry '{other}' (use on or off)");
            return 2;
        }
    };
    let cfl = cfg.numerics.cfl;
    let t_end = cfg.time.final_time;
    let max_steps = if let Some(ms) = get_adhoc_max_steps() {
        ms
    } else if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    // optional spalart-allmaras coupling over the closure-aware march: a
    // [physics.turbulence] block switches the viscous advance from laminar
    // (mu_t = 0) to the coupled sa transport. the wall distance is built
    // once from the boundary sides.
    let mut turb: Option<TurbState> = match (&cfg.physics.turbulence, cfg.physics.mu) {
        (Some(turb_cfg), Some(mu0)) if mu0 > 0.0 => {
            let n = g.nx * g.ny;
            let d = wall_distance2d(&g, &bc, (g.xmax - g.xmin).max(g.ymax - g.ymin));
            // a restart carrying an aux plane recovers the developed
            // nu_tilde under mpi as well; older files reseed uniformly.
            let nu_seed = restart_aux
                .take()
                .unwrap_or_else(|| vec![turb_cfg.nu_tilde_inf; n]);
            Some(TurbState {
                nu_tilde: nu_seed,
                d,
                params: SaParams {
                    mu: mu0,
                    pr: cfg.physics.pr,
                    nu_tilde_inf: turb_cfg.nu_tilde_inf,
                    pr_t: turb_cfg.pr_t,
                    production_filter: sa_production_filter(turb_cfg),
                },
            })
        }
        _ => None,
    };
    // the production-shear filter lives in the rust sa kernels. the mpi
    // rans lane marches in the fortran core, whose transport slab samples
    // the production shear itself, so the filter cannot reach it: refuse
    // loudly rather than silently dropping the requested numerics.
    if mpi_launched() {
        if let Some(tb) = &turb {
            if tb.params.production_filter != nufor_core::ProductionFilter::Off {
                eprintln!(
                    "sa_production_filter serves the serial rust sa lane only; \
                     the mpi rans lane (fortran core) does not carry it yet. \
                     unset the key or rerun without mpirun."
                );
                mpi_shutdown();
                return 2;
            }
        }
    }
    // mpi path: under mpirun (or NFOR_MPI=1) the eqair euler march runs in
    // the fortran core across ranks. laminar viscous eqair cases route
    // through the fortran viscous step (two-stage heun euler + viscous per
    // call); turbulence stays serial until its port. body cases march in
    // single-step chunks so rank 0 can re-project the band cells between
    // steps and broadcast the refreshed state; body-free cases march in
    // one call. eqair visc_body cases now ride the fortran viscous kernel
    // under mpirun (the gate at nfor_mpi_step_visc was removed) so the
    // no-slip band is wall-treated at every rank count.
    let visc_lam = cfg.physics.mu.is_some_and(|m| m > 0.0) && turb.is_none();
    let rans_sa = turb.is_some() && cfg.physics.mu.is_some_and(|m| m > 0.0);
    // the five-species park5 lane under mpirun: the fortran core advances the
    // conserved four and the composition planes on an x-slab decomposition
    // and gathers the final full-domain state to rank 0 for output. an
    // annular channel (positive innermost face radius) takes the r-weighted
    // update with the p/rc source; viscous and masked-body cases ride the
    // body-aware kernel on planar grids, while annular+viscous and
    // annular+body stay refused on the serial rust lane.
    // the mpi combustion lane serves the li2004 9-species mechanism only;
    // gri30 stays on the serial rust lane and must refuse loudly here.
    // the lane's fortran core (nuforcombmpi.f90) is annular-only: its
    // conservative update r-weights the radial flux by the face radii and
    // carries a p/rc source. a planar grid's faces_y are y-coordinates, so
    // the innermost face radius collapses toward zero and that source runs
    // away -- measured on cases/ramjet-duct (euler_2d, y0 = 0), the np=1
    // march blows peak pressure to 5.87e8 Pa (~26000x the 22.4 kPa seed,
    // direct field readout in cases/mpi-hardening/receipts) and clamps
    // negative density (the GRIP guard) at the inflow, at every rank
    // count. there is no planar mpi combustion kernel, so a planar case is
    // not claimed by this lane: it falls through to the serial rank-0 march
    // below, the #56 one-writer idiom.
    let comb_mpi = mpi_launched() && matches!(model, ThermoModel::Combustion { .. });
    let comb_annular = g.faces_y.first().is_some_and(|r| *r > 0.0);
    if comb_mpi && !comb_annular {
        // the #56 one-writer idiom: rank 0 announces the fallback and
        // marches; the non-root ranks stand down here, before they can
        // race rank 0 onto the report html, and flag the exit so the
        // outer report block stays the writer's alone.
        if mpi_rank().unwrap_or(0) != 0 {
            ENGINE_WORKER_EXIT.store(true, std::sync::atomic::Ordering::Release);
            mpi_shutdown();
            return 0;
        }
        eprintln!(
            "no mpi lane serves planar combustion (the li2004 core is annular-only); \
             falling back to the serial rank-0 march"
        );
    }
    if comb_mpi && comb_annular {
        let mech = cfg.physics.mechanism_name();
        if mech != "li2004-h2" {
            eprintln!(
                "mpi combustion lane supports li2004-h2 only; mechanism {mech:?} stays serial (rerun without mpirun)"
            );
            mpi_shutdown();
            return 2;
        }
        if cfg.physics.mu.is_some_and(|m| m > 0.0) {
            eprintln!("mpi combustion lane is inviscid only; set mu=0 for mpirun");
            mpi_shutdown();
            return 2;
        }
        if body.is_some() {
            eprintln!("mpi combustion lane is body-free only; the solid band stays serial");
            mpi_shutdown();
            return 2;
        }
        let lane = combustion_lane(model);
        let Some(cb) = combustion_state.as_ref() else {
            eprintln!("combustion mpi lane missing the species state");
            mpi_shutdown();
            return 2;
        };
        let fill = cb.fill.clone();
        let t0p = Instant::now();
        let aim = (t_end - restart_time).max(0.0);
        match march_comb_2d_mpi(
            &st,
            &cb.y,
            &g,
            &bc,
            cfl,
            aim,
            max_steps,
            &fill,
            combustion_react,
        ) {
            Ok(r) => {
                if let (Some(gst), Some(gp)) = (r.state, r.planes) {
                    st = gst;
                    combustion_state = Some({
                        let ns = gp.len().min(lane.n_species());
                        let flat: Vec<f64> = (0..ns).map(|s| gp[s][0]).collect();
                        let mut cbs = nufor_core::combustion_march::CombustionState::uniform(
                            lane,
                            g.nx * g.ny,
                            &flat,
                        );
                        cbs.y = gp;
                        cbs
                    });
                }
                let wall = t0p.elapsed().as_secs_f64();
                let steps = r.steps;
                let t = restart_time + r.time;
                if mpi_rank().unwrap_or(0) != 0 {
                    mpi_shutdown();
                    return 0;
                }
                println!(
                    "case {} ({}) [mpi comb li2004]\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                    cfg.metadata.name, path, g.nx, g.ny, steps, t, wall
                );
                let rc = write_case_vtk2d_model(
                    path,
                    &cfg.metadata.name,
                    &g,
                    &st,
                    model,
                    None,
                    combustion_state.as_ref(),
                );
                if rc == 0 {
                    write_run_log_2d(
                        cfg,
                        path,
                        &g,
                        &st,
                        model,
                        None,
                        combustion_state.as_ref(),
                        steps,
                        t,
                        wall,
                    );
                }
                if let Some(rpath) = &cfg.time.restart_out {
                    if let Err(e) = write_restart2d(
                        Path::new(rpath),
                        &st,
                        Restart2dMeta {
                            nx: g.nx,
                            ny: g.ny,
                            mesh_faces: Some(g.faces_x.clone()),
                            mesh_faces_y: Some(g.faces_y.clone()),
                            gamma,
                            time: t,
                            step: restart_step + steps as u64,
                        },
                    ) {
                        eprintln!("restart write error: {e}");
                    }
                }
                mpi_shutdown();
                return 0;
            }
            Err(e) => {
                eprintln!("mpi comb march error: {e}");
                mpi_shutdown();
                return 2;
            }
        }
    }
    let park5_visc = cfg.physics.mu.is_some_and(|m| m > 0.0);
    let park5_annular = g.faces_y.first().is_some_and(|r| *r > 0.0);
    // the park5 body mask (global, row-major, nonzero = solid) and the body
    // wall temperature; an empty body yields an all-zero mask, which the
    // kernel reads as the plain body-free path.
    let park5_solid: Vec<i32> = match &body {
        Some((dist, _)) => {
            let band = 1.5 * g.dx.min(g.dy);
            body_cache(&g, dist.as_ref(), band)
                .mask
                .iter()
                .map(|&b| i32::from(b))
                .collect()
        }
        None => vec![],
    };
    let park5_tw = cfg.physics.wall_temperature.unwrap_or(0.0);
    if mpi_launched()
        && matches!(model, ThermoModel::Park5 { .. })
        // the body layer is planar only: an annular channel with a masked
        // body stays on the serial rust lane (kernel refuses it, err=3).
        && !(park5_annular && park5_solid.iter().any(|&s| s != 0))
        // the shared viscous kernel is planar-metric only, so the annular
        // + mu > 0 combination stays on the serial rust lane.
        && !(park5_visc && park5_annular)
    {
        let sp = match park5_species.as_ref() {
            Some(sp) => sp,
            None => {
                eprintln!("park5 mpi lane missing the species state");
                mpi_shutdown();
                return 2;
            }
        };
        let y_fill = park5_start_composition(cfg);
        let t0p = Instant::now();
        let aim = (t_end - restart_time).max(0.0);
        // an annulus (strictly positive innermost face radius) selects the
        // r-weighted lane; a flat channel keeps geom=0 and the planar path.
        // mu > 0 opts into the laminar viscous pass on top of either; the
        // body mask + wall temperature ride alongside when a body is set.
        let geom = i32::from(park5_annular);
        let visc = i32::from(park5_visc);
        match march_park5_2d_mpi_body(
            &st,
            &sp.y,
            &g,
            &bc,
            cfl,
            aim,
            max_steps,
            &y_fill,
            geom,
            visc,
            &park5_solid,
            park5_tw,
        ) {
            Ok(r) => {
                if let (Some(gst), Some(gp)) = (r.state, r.planes) {
                    st = gst;
                    park5_species = Some(nufor_core::species::SpeciesState { y: gp });
                }
                let wall = t0p.elapsed().as_secs_f64();
                let steps = r.steps;
                let t = restart_time + r.time;
                if mpi_rank().unwrap_or(0) != 0 {
                    mpi_shutdown();
                    return 0;
                }
                println!(
                    "case {} ({}) [mpi park5]\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                    cfg.metadata.name, path, g.nx, g.ny, steps, t, wall
                );
                let rc = write_case_vtk2d_model(
                    path,
                    &cfg.metadata.name,
                    &g,
                    &st,
                    model,
                    park5_species.as_ref(),
                    None,
                );
                if rc == 0 {
                    write_run_log_2d(
                        cfg,
                        path,
                        &g,
                        &st,
                        model,
                        park5_species.as_ref(),
                        combustion_state.as_ref(),
                        steps,
                        t,
                        wall,
                    );
                }
                // the mpi park5 lane writes the composition planes beside the
                // flow state so the resumed run keeps its evolved chemistry.
                if let Some(rpath) = &cfg.time.restart_out {
                    let meta = Restart2dMeta {
                        nx: g.nx,
                        ny: g.ny,
                        mesh_faces: Some(g.faces_x.clone()),
                        mesh_faces_y: Some(g.faces_y.clone()),
                        gamma,
                        time: t,
                        step: restart_step + steps as u64,
                    };
                    if let Some(sp) = park5_species.as_ref() {
                        if let Err(e) = write_restart2d_species(Path::new(rpath), &st, meta, &sp.y)
                        {
                            eprintln!("restart write error: {e}");
                        }
                    }
                }
                mpi_shutdown();
                return rc;
            }
            Err(e) => {
                eprintln!("park5 mpi solver error: {e}");
                mpi_shutdown();
                return 1;
            }
        }
    }
    // the mpi cut-cell branch: the embedded-boundary lane cannot ride the
    // staircase-masked fortran kernel — its face apertures and wall fluxes
    // ARE the scheme — so it marches the windowed slab decomposition in
    // rust. every rank holds the full replicated state, evaluates the
    // serial cut kernels on its owned column window widened by the stencil
    // halo, and the collector gathers the owned columns back into the full
    // state on rank 0 before broadcasting it for the next step. the merge
    // moves bytes, never arithmetic, so every rank count reproduces the
    // serial cut march bit for bit.
    let windowed_cut = if mpi_launched() {
        planar_cut.as_ref()
    } else {
        None
    };
    if let Some(cut) = windowed_cut {
        match model {
            ThermoModel::Perfect { .. } | ThermoModel::EqAir { .. } => {}
            _ => {
                eprintln!("the mpi cut-cell lane serves perfect gas and equilibrium air only");
                mpi_shutdown();
                return 1;
            }
        }
        // the cut lane and the sa turbulence lane do not combine, exactly
        // as on the serial path.
        if turb.is_some() {
            eprintln!("the planar cut-cell lane does not serve sa turbulence");
            mpi_shutdown();
            return 1;
        }
        // the two-temperature vibrational substep rides the serial march's
        // shared loop tail; the windowed lane keeps its scope to the euler
        // operator and says so rather than marching half the scheme.
        if matches!(cfg.physics.eos, nufor_config::Eos::Park2t) {
            eprintln!("the mpi cut-cell lane does not serve the park two-temperature eos yet");
            mpi_shutdown();
            return 1;
        }
        // the viscous cut term is NOT windowable yet. the interior viscous
        // momentum stencil walks each row to its two nearest fluid cells
        // and skips solid runs of unbounded length, so its nodes can land
        // right at the far window edge, where the transmissive ghost taints
        // them: no finite halo contains that coupling in general. measured
        // on the seam-straddling diamond case (64x32, mu=1.716e-5, 25
        // steps): np=1 bit-exact with serial, np>=2 worst relative drift
        // 3.1e-11 in x-momentum. until the stencil gains a bounded form or
        // the window grows a mid-step exchange, a viscous cut case rides
        // the serial rank-0 march below instead of drifting quietly.
        let viscous_cut_unwindowable = cfg.physics.mu.is_some_and(|m| m > 0.0);
        if viscous_cut_unwindowable && mpi_rank().unwrap_or(0) == 0 {
            eprintln!(
                "the windowed mpi cut lane serves the inviscid form only (viscous \
                 stencil reach is unbounded across solid runs); falling back to the \
                 serial rank-0 march"
            );
        }
        if !viscous_cut_unwindowable {
            let is_root = mpi_rank().unwrap_or(0) == 0;
            let mu_cut = cfg.physics.mu.unwrap_or(0.0);
            let muscl = cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl;
            let t0m = Instant::now();
            let mut t = restart_time;
            let mut steps = 0usize;
            let mut ok = true;
            let mut prog = if is_root {
                progress::Progress::new(path, "2d-mpi-cut")
            } else {
                None
            };
            let mut term = termination::Termination2d::from_case(cfg, max_steps);
            loop {
                if !term.keep_going(t, steps) {
                    break;
                }
                term.snapshot(&st);
                let dt = nufor_core::cutcell_planar_mpi::cut_step_merged(
                    &mut st,
                    &g,
                    cut,
                    model,
                    &bc,
                    cfl,
                    muscl,
                    cfg.numerics.threads,
                    mu_cut,
                );
                #[allow(unused_assignments)]
                let mut dt_chunk = 0.0f64;
                match dt {
                    Ok(dt) => {
                        t += dt;
                        dt_chunk = dt;
                    }
                    Err(e) => {
                        eprintln!("cut solver error at step {steps}: {e}");
                        ok = false;
                        break;
                    }
                }
                // the cut lane owns the wall itself: the staircase's solid
                // fill would overwrite the very cells the cut step advanced.
                // the sponge sees the full replicated state, so it answers
                // identically on every rank; the park2t substep is refused
                // above, so it cannot reach here.
                if let Some((sp, target)) = &sponge {
                    sp.relax(&mut st, &g, target, dt_chunk);
                }
                term.measure(&st);
                steps += 1;
                if let Some(p) = prog.as_mut() {
                    p.tick(
                        steps as u64,
                        t,
                        dt_chunk,
                        &st,
                        progress::SampleExtra::default(),
                    );
                }
            }
            if !ok {
                if let Some(p) = prog.as_mut() {
                    p.finish(false, steps as u64, t);
                }
                mpi_shutdown();
                return 1;
            }
            let wall = t0m.elapsed().as_secs_f64();
            if !is_root {
                mpi_shutdown();
                return 0;
            }
            if let Some(p) = prog.as_mut() {
                p.finish(true, steps as u64, t);
            }
            let residual_lines = if term.wanted() {
                format!(
                    "\nfinal residual: {:.3e}\nconverged: {}",
                    term.residual(),
                    term.converged()
                )
            } else {
                String::new()
            };
            println!(
                "case {} ({}) [mpi cut]\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s{}",
                cfg.metadata.name, path, g.nx, g.ny, steps, t, wall, residual_lines
            );
            let rc = write_case_vtk2d_model(path, &cfg.metadata.name, &g, &st, model, None, None);
            if rc == 0 {
                write_run_log_2d(
                    cfg,
                    path,
                    &g,
                    &st,
                    model,
                    park5_species.as_ref(),
                    combustion_state.as_ref(),
                    steps,
                    t,
                    wall,
                );
            }
            if let Some(rpath) = &cfg.time.restart_out {
                let meta = Restart2dMeta {
                    nx: g.nx,
                    ny: g.ny,
                    mesh_faces: Some(g.faces_x.clone()),
                    mesh_faces_y: Some(g.faces_y.clone()),
                    gamma,
                    time: t,
                    step: restart_step + steps as u64,
                };
                if let Err(e) = write_restart2d(Path::new(rpath), &st, meta) {
                    eprintln!("restart write error: {e}");
                }
            }
            mpi_shutdown();
            return rc;
        }
    }
    // the mpi planar branch: the fortran core marches the euler lane over
    // the rank slabs. the eqair lane uses the eqair kernel; the plain
    // perfect-gas lane uses its own kernel (nuforpg2d), never the eqair
    // one. the perfect-gas laminar viscous lane has its own port too;
    // the perfect-gas sa lane stays on the serial rust march until its
    // fortran port lands. cut cases never ride this branch: the embedded
    // boundary IS the scheme there, so an unwindowed cut form falls to
    // the serial rank-0 march instead of marching a staircase body under
    // an mpi label.
    let mpi_euler_lane = matches!(model, ThermoModel::EqAir { .. })
        || (matches!(model, ThermoModel::Perfect { .. })
            && (cfg.physics.mu.map_or(true, |m| m == 0.0) || visc_lam || rans_sa));
    // cut cases are excluded: their body is the exact embedded boundary,
    // and the fortran kernel here masks a staircase. an inviscid cut case
    // took the windowed rust lane above; a form it does not serve yet
    // falls to the serial rank-0 march below rather than marching a
    // staircase under an mpi label.
    //
    // viscous / turbulent park2t is refused here rather than marched on the
    // generic perfect-gas lane: that lane has no Landau-Teller substep, so
    // it would drop the vibrational relaxation the serial park2t march runs
    // every step — a silent physics divergence. a viscous two-temperature
    // kernel does not exist yet; refusing loudly beats marching half the
    // scheme under an mpi label (the cut lane's park2t refusal, above, is
    // the same contract).
    if mpi_launched()
        && matches!(cfg.physics.eos, nufor_config::Eos::Park2t)
        && cfg.physics.mu.is_some_and(|m| m > 0.0)
    {
        eprintln!(
            "the mpi lane does not serve viscous / turbulent park2t yet; \
             set mu=0 for the inviscid two-temperature lane, or run serial"
        );
        mpi_shutdown();
        return 1;
    }
    if mpi_launched()
        && mpi_euler_lane
        && planar_cut.is_none()
        // the two-temperature eos carries a live vibrational field the
        // perfect-gas kernel drops, and it has its own mpi lane below;
        // inviscid park2t must reach it, so the generic perfect lane skips
        // it. viscous / turbulent park2t stays here until a viscous
        // two-temperature kernel exists.
        && !(matches!(cfg.physics.eos, nufor_config::Eos::Park2t)
            && cfg.physics.mu.map_or(true, |m| m == 0.0))
        && (cfg.physics.mu.map_or(true, |m| m == 0.0) || visc_lam || rans_sa)
    {
        let is_root = mpi_rank().unwrap_or(0) == 0;
        let mut solid_mask = vec![false; g.nx * g.ny];
        if let Some((dist, _)) = &body {
            let band = 1.5 * g.dx.min(g.dy);
            solid_mask = body_cache(&g, dist.as_ref(), band).mask.clone();
        }
        let t0m = Instant::now();
        let mut t = restart_time;
        let mut steps = 0usize;
        let mut ok = true;
        // rank 0 owns the progress heartbeat for the chunked march.
        let mut prog = if is_root {
            progress::Progress::new(path, "2d-mpi")
        } else {
            None
        };
        // the viscous lane: same chunked loop, the fortran viscous heun
        // step per call. the mu/pr/wall params mirror the serial
        // advance2d_model_visc_rk2 call site.
        let mu0 = cfg.physics.mu.filter(|m| *m > 0.0);
        let pr = cfg.physics.pr;
        let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
        // the stop conditions the case asked for: the stop time, the step
        // cap, and the residual target. every rank holds the same full
        // state after the broadcast, so the residual and the stop
        // decision are the same on every rank.
        let mut term = termination::Termination2d::from_case(cfg, max_steps);
        loop {
            if !term.keep_going(t, steps) {
                break;
            }
            term.snapshot(&st);
            let pr_t = turb.as_ref().map_or(0.9, |tb| tb.params.pr_t);
            let r = match (&mu0, &turb) {
                (Some(m), Some(tb)) => match model {
                    // the perfect-gas lane has its own coupled sa kernel;
                    // the eqair lane uses the eqair one.
                    ThermoModel::Perfect { .. } => march_perfect_rans2d_mpi(
                        &st,
                        tb,
                        &g,
                        model,
                        &bc,
                        cfl,
                        1,
                        &solid_mask,
                        *m,
                        pr,
                        pr_t,
                        tw,
                    ),
                    _ => march_rans2d_mpi(
                        &st,
                        tb,
                        &g,
                        model,
                        &bc,
                        cfl,
                        1,
                        &solid_mask,
                        *m,
                        pr,
                        pr_t,
                        tw,
                    ),
                },
                (Some(m), None) => {
                    // the perfect-gas viscous lane has its own fortran
                    // kernel; the eqair lane uses the eqair one.
                    let r = match model {
                        ThermoModel::Perfect { .. } => march_perfect_viscous2d_mpi(
                            &st,
                            &g,
                            model,
                            &bc,
                            cfl,
                            f64::INFINITY,
                            1,
                            &solid_mask,
                            *m,
                            pr,
                            tw,
                        ),
                        _ => march_viscous2d_mpi(
                            &st,
                            &g,
                            model,
                            &bc,
                            cfl,
                            f64::INFINITY,
                            1,
                            &solid_mask,
                            *m,
                            pr,
                            tw,
                        ),
                    };
                    r.map(|r| (r, None))
                }
                (None, _) => {
                    // the perfect-gas lane runs its own fortran kernel
                    // (nuforpg2d); the eqair lane runs the eqair one.
                    let r = match model {
                        ThermoModel::Perfect { .. } => march_perfect2d_mpi(
                            &st,
                            &g,
                            model,
                            &bc,
                            cfl,
                            f64::INFINITY,
                            1,
                            &solid_mask,
                        ),
                        _ => march_euler2d_mpi(
                            &st,
                            &g,
                            model,
                            &bc,
                            cfl,
                            f64::INFINITY,
                            1,
                            &solid_mask,
                        ),
                    };
                    r.map(|r| (r, None))
                }
            };
            if let Some(nt) = r.as_ref().ok().and_then(|(_, nt)| nt.clone()) {
                // keep the local turb field in lockstep with the gathered
                // fortran transport output
                if let Some(tb) = turb.as_mut() {
                    tb.nu_tilde = nt;
                }
            }
            #[allow(unused_assignments)]
            let mut dt_chunk = 0.0f64;
            match r {
                Ok((mr, _)) => {
                    if let Some(gathered) = mr.state {
                        st = gathered;
                    }
                    // one step per call: the march's internal clock starts
                    // at zero each call, so accumulate the step's dt here.
                    t += mr.dt_last;
                    dt_chunk = mr.dt_last;
                    if is_root {
                        eprintln!(
                            "chunk {steps}: t={t:.6e} dt_last={:.6e} rho_min={:.6} rho_max={:.6}",
                            mr.dt_last,
                            st.rho.iter().cloned().fold(f64::INFINITY, f64::min),
                            st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
                        );
                    }
                }
                Err(e) => {
                    eprintln!("solver error at step {steps}: {e}");
                    ok = false;
                    break;
                }
            }
            if let Some((dist, normal)) = &body {
                // the solid fill has to match the serial lane's: the eqair
                // closure reads the scalar inert reference as a cold dense
                // slug, so a solid cell holding that reference is a rho=1
                // blob inside a rho=0.01 flow and the band stencil reads
                // it. the serial lane fills the solid with the freestream
                // for the same reason.
                if let Some((rho_fs, p_fs, _u_fs)) = fs_ref {
                    apply_solid_ref(
                        &mut st,
                        &g,
                        dist.as_ref(),
                        normal.as_ref(),
                        gamma,
                        Some((rho_fs, p_fs)),
                        band_no_slip,
                    );
                } else {
                    apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
                }
            }
            // refresh every rank's full state from rank 0 so the next chunk
            // carves identical slabs (and band projection lands everywhere)
            let _ = mpi_bcast_state(&mut st);
            // the residual is the change the step made to the conserved
            // field. every rank now holds the same full state, so the
            // residual and the stop decision are the same on every rank.
            term.measure(&st);
            steps += 1;
            if let Some(p) = prog.as_mut() {
                p.tick(
                    steps as u64,
                    t,
                    dt_chunk,
                    &st,
                    progress::SampleExtra::default(),
                );
            }
        }
        if !ok {
            if let Some(p) = prog.as_mut() {
                p.finish(false, steps as u64, t);
            }
            mpi_shutdown();
            return 1;
        }
        let wall = t0m.elapsed().as_secs_f64();
        if !is_root {
            mpi_shutdown();
            return 0;
        }
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        // the residual lines ride the summary only when the case asked
        // for a residual.
        let residual_lines = if term.wanted() {
            format!(
                "\nfinal residual: {:.3e}\nconverged: {}",
                term.residual(),
                term.converged()
            )
        } else {
            String::new()
        };
        println!(
            "case {} ({}) [mpi]\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s{}",
            cfg.metadata.name, path, g.nx, g.ny, steps, t, wall, residual_lines
        );
        eprintln!(
            "dbg: rank0 state rho [{:.6},{:.6}] e [{:.6e},{:.6e}] steps={steps} t={t:.6e}",
            st.rho.iter().cloned().fold(f64::INFINITY, f64::min),
            st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
            st.e.iter().cloned().fold(f64::INFINITY, f64::min),
            st.e.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        );
        let rc = write_case_vtk2d_model(path, &cfg.metadata.name, &g, &st, model, None, None);
        if rc == 0 {
            write_run_log_2d(
                cfg,
                path,
                &g,
                &st,
                model,
                park5_species.as_ref(),
                combustion_state.as_ref(),
                steps,
                t,
                wall,
            );
        }
        if let Some(rpath) = &cfg.time.restart_out {
            // the rans lane appends the nu_tilde aux plane so a restarted
            // mpi run resumes the developed turbulence field, not the seed.
            // a park5 lane writes the composition planes beside it.
            let meta = Restart2dMeta {
                nx: g.nx,
                ny: g.ny,
                mesh_faces: Some(g.faces_x.clone()),
                mesh_faces_y: Some(g.faces_y.clone()),
                gamma,
                time: t,
                step: restart_step + steps as u64,
            };
            let wr = match (&turb, park5_species.as_ref()) {
                (_, Some(sp)) => write_restart2d_species(Path::new(rpath), &st, meta, &sp.y),
                (Some(tb), None) => write_restart2d_aux(Path::new(rpath), &st, meta, &tb.nu_tilde),
                (None, None) => write_restart2d(Path::new(rpath), &st, meta),
            };
            if let Err(e) = wr {
                eprintln!("restart write error: {e}");
            }
        }
        mpi_shutdown();
        return rc;
    }

    // the mpi-native park2t lane: perfect-gas heun march through the fortran
    // core plus the landau-teller substep on the post-march state, driven by
    // nufor_core::ffi_mpi::march_pg2t2d_mpi.
    if mpi_launched() && matches!(cfg.physics.eos, nufor_config::Eos::Park2t) {
        // the pg2t kernel is inviscid (scalar cell widths, no viscous term);
        // routing keeps viscous park2t on the generic lane above, so this
        // guard is belt-and-suspenders: a viscous case landing here would
        // silently drop the viscous flux, which is worse than refusing.
        if cfg.physics.mu.is_some_and(|m| m > 0.0) {
            eprintln!("mpi park2t lane is inviscid only; set mu=0 for mpirun");
            mpi_shutdown();
            return 2;
        }
        let is_root = mpi_rank().unwrap_or(0) == 0;
        let model_perfect = ThermoModel::Perfect { gamma };
        let mut solid_mask = vec![false; g.nx * g.ny];
        if let Some((dist, _)) = &body {
            let band = 1.5 * g.dx.min(g.dy);
            solid_mask = body_cache(&g, dist.as_ref(), band).mask.clone();
        }
        let ev_seed = park2t::e_vib_of_t_v(match cfg.initial_condition {
            nufor_config::InitialCondition::Uniform { rho, p, .. } => {
                p / (rho * cfg.physics.gas_constant)
            }
            _ => 220.0,
        });
        let ev0 = vec![ev_seed; g.nx * g.ny];
        let t0p = Instant::now();
        let aim = (t_end - restart_time).max(0.0);
        match nufor_core::ffi_mpi::march_pg2t2d_mpi(
            &st,
            &ev0,
            &g,
            model_perfect,
            &bc,
            cfl,
            aim,
            max_steps,
            &solid_mask,
        ) {
            Ok((mr, _ev_out)) => {
                if let Some(gathered) = mr.state {
                    st = gathered;
                }
                let wall = t0p.elapsed().as_secs_f64();
                let t = restart_time + mr.time;
                if !is_root {
                    mpi_shutdown();
                    return 0;
                }
                println!(
                    "case {} ({}) [mpi park2t]\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                    cfg.metadata.name, path, g.nx, g.ny, mr.steps, t, wall
                );
                let rc = write_case_vtk2d_model(
                    path,
                    &cfg.metadata.name,
                    &g,
                    &st,
                    model_perfect,
                    None,
                    None,
                );
                if rc == 0 {
                    write_run_log_2d(
                        cfg,
                        path,
                        &g,
                        &st,
                        model_perfect,
                        None,
                        None,
                        mr.steps,
                        t,
                        wall,
                    );
                }
                if let Some(rpath) = &cfg.time.restart_out {
                    let meta = Restart2dMeta {
                        nx: g.nx,
                        ny: g.ny,
                        mesh_faces: Some(g.faces_x.clone()),
                        mesh_faces_y: Some(g.faces_y.clone()),
                        gamma,
                        time: t,
                        step: restart_step + mr.steps as u64,
                    };
                    if let Err(e) = write_restart2d(Path::new(rpath), &st, meta) {
                        eprintln!("restart write error: {e}");
                    }
                }
                mpi_shutdown();
                return rc;
            }
            Err(e) => {
                eprintln!("park2t mpi solver error: {e}");
                mpi_shutdown();
                return 1;
            }
        }
    }

    // under mpirun but NOT routed through the mpi branch (viscous,
    // non-eqair closure, or turbulence): only rank 0 marches and
    // writes. non-root ranks would just duplicate the serial run and
    // clobber the output files.
    if mpi_launched() && mpi_rank().unwrap_or(0) != 0 {
        mpi_shutdown();
        return 0;
    }

    // the park two-temperature field: vibrational energy per cell, J/kg,
    // seeded at the freestream equilibrium value for the initial
    // translational temperature. the lane advances with the euler march
    // (perfect-gas fluxes) plus the landau-teller substep per step.
    let park_lane = matches!(cfg.physics.eos, nufor_config::Eos::Park2t);
    let mut park = park2t::Park2tState::from_uniform(&g, 0.0);
    let mut park_solid = vec![false; g.nx * g.ny];
    if park_lane {
        // seed the vibrational pool at the initial translational
        // temperature: freestream equilibrium (casseau: vibrational
        // modes excited at 220 K already).
        let t_seed = match cfg.initial_condition {
            nufor_config::InitialCondition::Uniform { rho, p, .. } => {
                p / (rho * cfg.physics.gas_constant)
            }
            _ => 220.0,
        };
        park = park2t::Park2tState::from_uniform(&g, park2t::e_vib_of_t_v(t_seed));
        if let Some((dist, _)) = &body {
            let band = 1.5 * g.dx.min(g.dy);
            park_solid = body_cache(&g, dist.as_ref(), band).mask.clone();
        }
    }

    let t0 = Instant::now();
    let mut t = restart_time;
    let mut steps = 0usize;
    let mut ok = true;
    let mut prog = progress::Progress::new(path, "2d");
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target. the target was the one the 2d lanes
    // ignored, so a case that set it ran to its cap and said nothing
    // about the convergence it never checked.
    let mut term = termination::Termination2d::from_case(cfg, max_steps);
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        // the pre-step state: the residual is the change the step made,
        // so it has to be measured against the field the step started
        // from.
        term.snapshot(&st);
        let stepped = if let Some(sp) = combustion_state.as_mut() {
            let mu_case = cfg.physics.mu.unwrap_or(0.0);
            if mu_case > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                nufor_core::combustion_viscous::advance2d_combustion_visc_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    tw,
                    cfg.numerics.threads,
                    combustion_react,
                )
            } else {
                nufor_core::combustion_march::advance2d_combustion_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    combustion_react,
                )
            }
        } else if let Some(sp) = park5_species.as_mut() {
            // the park5 lane first: a park5 case with mu > 0 routes to
            // the species viscous march, and the generic mu branch below
            // must never see a park5 model (it rejects it).
            let mu_case = cfg.physics.mu.unwrap_or(0.0);
            if mu_case > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                let cat = match catalytic_wall_choice(cfg) {
                    Ok(cat) => cat,
                    Err(msg) => {
                        eprintln!("{msg}");
                        ok = false;
                        break;
                    }
                };
                nufor_core::species_march::advance2d_park5_visc_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    tw,
                    cat,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                )
            } else {
                nufor_core::species_march::advance2d_park5_rk2(
                    &mut st,
                    sp,
                    &g,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                )
            }
        } else if let Some(cut) = planar_cut.as_ref() {
            // the planar cut-cell lane. the wall is an exact embedded
            // boundary, so the open faces carry the real fluid apertures
            // and the no-slip wall's traction enters the cut cells'
            // momentum update directly.
            //
            // the cut lane and the sa turbulence lane do not combine yet:
            // the sa closure needs the staircase's crossed faces, and the
            // cut lane brings its own immersed boundary. a case that asks
            // for both says so, and the run refuses rather than
            // pretending.
            if turb.is_some() {
                eprintln!("the planar cut-cell lane does not serve sa turbulence");
                ok = false;
                break;
            }
            let mu_cut = cfg.physics.mu.unwrap_or(0.0);
            // the cut lane always takes the two-stage heun form with the
            // per-cell increments, regardless of the case's local time
            // stepping flag.
            //
            // a cut cell's update is divided by its own fluid area, so
            // the increment has to fit inside the cell's volume
            // fraction. a single global increment cannot serve a mesh
            // whose cells hold different fractions of fluid, and the
            // one-stage per-cell form diverges on the showcase's graded
            // mesh even with the volume bound. the heun form is the cut
            // lane's production path.
            nufor_core::cutcell_planar_march::advance2d_planar_cut_heun(
                &mut st,
                &g,
                cut,
                model,
                cfl,
                cfg.numerics.reconstruction == nufor_config::Reconstruction::Muscl,
                &bc,
                cfg.numerics.threads,
                mu_cut,
            )
        } else if let Some(mu0) = cfg.physics.mu {
            if mu0 > 0.0 {
                let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
                if let Some(tb) = turb.as_mut() {
                    advance2d_sa_model_rk2(
                        &mut st,
                        tb,
                        &g,
                        model,
                        cfl,
                        true,
                        &bc,
                        mu0,
                        273.15,
                        110.4,
                        tw,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    )
                    .map(|dt| (dt, 0.0))
                } else if cfg.numerics.local_time_stepping {
                    // steady-state acceleration: per-cell increments, so
                    // only the converged state is meaningful.
                    nufor_core::advance2d_model_visc_lts_heun(
                        &mut st,
                        &g,
                        model,
                        cfl,
                        true,
                        &bc,
                        mu0,
                        273.15,
                        110.4,
                        cfg.physics.pr,
                        tw,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    )
                    .map(|(dt, _)| (dt, 0.0))
                } else {
                    // sutherland reference: air at 273.15 K with S = 110.4 K.
                    advance2d_model_visc_rk2(
                        &mut st,
                        &g,
                        model,
                        cfl,
                        true,
                        &bc,
                        mu0,
                        273.15,
                        110.4,
                        cfg.physics.pr,
                        tw,
                        cfg.numerics.threads,
                        body.as_ref()
                            .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                    )
                    .map(|(dt, _)| (dt, 0.0))
                }
            } else {
                advance2d_model_rk2(
                    &mut st,
                    &g,
                    model,
                    cfl,
                    true,
                    &bc,
                    cfg.numerics.threads,
                    body.as_ref()
                        .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
                )
            }
        } else {
            advance2d_model_rk2(
                &mut st,
                &g,
                model,
                cfl,
                true,
                &bc,
                cfg.numerics.threads,
                body.as_ref()
                    .map(|b| b.0.as_ref() as &dyn Fn(f64, f64) -> f64),
            )
        };
        match stepped {
            Ok((dt, _)) => t += dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        // the cut lane owns the wall itself: its cut cells hold live
        // fluid, so the staircase's per-step solid fill would overwrite
        // the very cells the cut step just advanced.
        if let Some((dist, normal)) = &body {
            if planar_cut.is_none() {
                if let Some((rho_fs, p_fs, _u_fs)) = fs_ref {
                    apply_solid_ref(
                        &mut st,
                        &g,
                        dist.as_ref(),
                        normal.as_ref(),
                        gamma,
                        Some((rho_fs, p_fs)),
                        band_no_slip,
                    );
                } else {
                    apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
                }
            }
        }
        if let Some((sp, target)) = &sponge {
            let dt_last = match stepped {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            sp.relax(&mut st, &g, target, dt_last);
        }
        if park_lane {
            let dt_last = match stepped {
                Ok((dt, _)) => dt,
                Err(_) => break,
            };
            park2t::park2t_substep(&mut st, &mut park, &g, gamma, dt_last, &park_solid, false)
                .map_err(|e| eprintln!("park2t substep error: {e}"))
                .ok();
        }
        // the residual is the change the step made to the conserved
        // field, measured against the field the step started from. it
        // is measured after the solid fill and the park2t substep, so
        // it covers everything the step wrote rather than the
        // inviscid stage alone.
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            let dt_last = match stepped {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            // the cae readout rides the emit cadence only: on the steps
            // the heartbeat actually samples, integrate the surface
            // forces and the peak wall heat flux. off steps pay a
            // branch and nothing else. the cadence emits at step 1
            // then every 50th (1, 51, 101, ...), so the same gate
            // keeps the readout aligned with a kept sample.
            if steps % 50 == 1 {
                // the cadence sample: full extrema scan plus the cae
                // readout, then the heavy tick.
                let extra = progress_readout(
                    cfg,
                    &g,
                    &st,
                    &body,
                    model,
                    park5_species.as_ref(),
                    combustion_state.as_ref(),
                    visc_no_slip,
                    term.residual(),
                    planar_cut.as_ref(),
                );
                p.tick(steps as u64, t, dt_last, &st, extra);
            } else {
                // every other step: refresh the header the progress
                // box reads, without walking the field.
                p.step_tick(steps as u64, t, dt_last);
            }
        }
        if steps % 200 == 0 {
            eprintln!(
                "step {steps} t={t:.4} wall={:.1}s",
                t0.elapsed().as_secs_f64()
            );
        }
        // the wall duty is the bracket's discriminating observable. it
        // costs a wall stencil walk, so it rides the kept sample's
        // fifty step cadence rather than every step, and it does NOT
        // wait for the vtk interval: the interval is an output choice,
        // and the duty's cadence belongs to the measurement, not to the
        // output volume.
        if steps % WALL_DUTY_STRIDE == 0 {
            if let Some(sample) = wall_duty_sample(cfg, &st, &g, combustion_state.as_ref()) {
                write_wall_duty_row(&case_dir(path), steps, t, &sample);
            }
        }
        // interval snapshots: a long march should not lose everything
        // when a late step goes bad; the interval vtk keeps the last
        // checkpoint on disk (same name as the final write).
        let iv = cfg.output.interval_steps as usize;
        if iv > 0 && steps % iv == 0 {
            let rc = write_case_vtk2d_model(
                path,
                &cfg.metadata.name,
                &g,
                &st,
                model,
                park5_species.as_ref(),
                combustion_state.as_ref(),
            );
            if rc != 0 {
                eprintln!("interval output failed at step {steps}");
            }
            if cfg.output.keep_interval_fields {
                keep_numbered_snapshot(path, &cfg.metadata.name, steps, t);
            }
            // the run-log ride-along is the expensive half of the
            // interval write (it walks the field again); keep it on
            // the 200-step cadence even when the vtk writes faster.
            if steps % 200 == 0 {
                write_run_log_2d(
                    cfg,
                    path,
                    &g,
                    &st,
                    model,
                    park5_species.as_ref(),
                    combustion_state.as_ref(),
                    steps,
                    t,
                    t0.elapsed().as_secs_f64(),
                );
                let dst = case_dir(path).join("run-log-last.txt");
                let _ = std::fs::rename(case_dir(path).join("run-log.txt"), dst);
            }
            // the checkpoint rides the interval cadence: a march that runs
            // for hours must be resumable after a kill, not only after a
            // clean finish. the final write below stays as the last word.
            if let Some(rpath) = &cfg.time.restart_out {
                let meta = Restart2dMeta {
                    nx: g.nx,
                    ny: g.ny,
                    mesh_faces: Some(g.faces_x.clone()),
                    mesh_faces_y: Some(g.faces_y.clone()),
                    gamma,
                    time: t,
                    step: restart_step + steps as u64,
                };
                let wr = match (&turb, park5_species.as_ref()) {
                    (_, Some(sp)) => write_restart2d_species(Path::new(rpath), &st, meta, &sp.y),
                    (Some(tb), None) => {
                        write_restart2d_aux(Path::new(rpath), &st, meta, &tb.nu_tilde)
                    }
                    (None, None) => write_restart2d(Path::new(rpath), &st, meta),
                };
                if let Err(e) = wr {
                    eprintln!("interval restart write error at step {steps}: {e}");
                }
            }
        }
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        let wall = t0.elapsed().as_secs_f64();
        // the characteristic boundary's own tally rides the summary, so a
        // run states whether the face was active or silently fell back.
        let bcd = nufor_core::take_diagnostics();
        if bcd.applied + bcd.supersonic + bcd.reversed + bcd.inadmissible > 0 {
            println!(
                "bc diagnostics: applied {}, supersonic {}, reversed {}, inadmissible {}",
                bcd.applied, bcd.supersonic, bcd.reversed, bcd.inadmissible
            );
        }
        // the residual and the convergence verdict ride the summary
        // when the case asked for them: a case that sets a residual
        // target wants to know whether the march met it.
        if term.wanted() {
            println!(
                "case {} ({})\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nfinal residual: {:.3e}\nconverged: {}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                g.nx,
                g.ny,
                steps,
                t,
                term.residual(),
                term.converged(),
                wall
            );
        } else {
            println!(
                "case {} ({})\nthink: 2d, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                cfg.metadata.name, path, g.nx, g.ny, steps, t, wall
            );
        }
        let rc = write_case_vtk2d_model(
            path,
            &cfg.metadata.name,
            &g,
            &st,
            model,
            park5_species.as_ref(),
            combustion_state.as_ref(),
        );
        if rc == 0 && park_lane {
            // the vibrational temperature field: the two-temperature
            // readout (t_v per cell from the stored vibrational energy).
            let tv: Vec<f64> = park.e_v.iter().map(|e| park2t::t_vib_of_e_v(*e)).collect();
            match write_scalar_vtk2d(
                &case_dir(path).join(format!("{}-tv.vtk", cfg.metadata.name)),
                &cfg.metadata.name,
                &g,
                &tv,
                "t_vib",
            ) {
                Ok(()) => println!("wrote: t_vib field appended"),
                Err(e) => eprintln!("t_vib write error: {e}"),
            }
        }
        if rc == 0 {
            write_run_log_2d(
                cfg,
                path,
                &g,
                &st,
                model,
                park5_species.as_ref(),
                combustion_state.as_ref(),
                steps,
                t,
                wall,
            );
        }
        if let Some(rpath) = &cfg.time.restart_out {
            // a turbulence-carrying lane appends the nu_tilde aux plane so
            // the resumed run picks the developed field back up.
            // a park5 lane writes the composition planes beside the flow
            // state so the resumed run keeps its evolved chemistry.
            let meta = Restart2dMeta {
                nx: g.nx,
                ny: g.ny,
                mesh_faces: Some(g.faces_x.clone()),
                mesh_faces_y: Some(g.faces_y.clone()),
                gamma,
                time: t,
                step: restart_step + steps as u64,
            };
            let wr = match (&turb, park5_species.as_ref()) {
                (_, Some(sp)) => write_restart2d_species(Path::new(rpath), &st, meta, &sp.y),
                (Some(tb), None) => write_restart2d_aux(Path::new(rpath), &st, meta, &tb.nu_tilde),
                (None, None) => write_restart2d(Path::new(rpath), &st, meta),
            };
            if let Err(e) = wr {
                eprintln!("restart write error: {e}");
            }
        }
        // under mpirun rank 0 still holds an open mpi session on this
        // path: the non-root ranks finalized above, so rank 0 has to
        // finalize too or mpirun reports abnormal termination and exits
        // nonzero even though every rank's work succeeded.
        mpi_shutdown();
        rc
    } else {
        if let Some(p) = prog.as_mut() {
            p.finish(false, steps as u64, t);
        }
        mpi_shutdown();
        1
    }
}

/// the axisymmetric combustion lane's wall accounting, measured.
///
/// this is the engine wall bracket's discriminating observable: the
/// duty leaving the gas separates the bracket's legs, while the bulk
/// gas barely moves. an ADIABATIC wall leaves no duty by definition,
/// and the core's report agrees with the solver by charging it
/// nothing, but it still reports the wall's footprint and the
/// temperature the gas saw there, so the adiabatic leg stays
/// comparable with the cooled ones.
fn axi_wall_diagnostics(
    cfg: &CaseConfig,
    st: &ConservedState2d,
    g: &nufor_core::Grid2d,
    combustion: Option<&nufor_core::combustion_march::CombustionState>,
) -> Option<nufor_core::combustion_viscous_axi::WallDiagnostics> {
    let visc = cfg.physics.mu.map(|m| m > 0.0).unwrap_or(false);
    if !visc || cfg.physics.equations != Equations::EulerAxi {
        return None;
    }
    let cb = case_body_fns(&cfg.body)?;
    let spec = combustion?;
    let diag = nufor_core::combustion_viscous_axi::wall_diagnostics(
        st,
        spec,
        g,
        12,
        Some(cb.0.as_ref() as &dyn Fn(f64, f64) -> f64),
        wall_options(cfg),
    )
    .ok()?;
    Some(diag)
}

/// one row of the wall duty series.
#[derive(Clone, Copy, Debug, Default)]
struct WallDutySample {
    /// the total power leaving the gas, W.
    heat_watts: f64,
    /// the conductive share, W.
    conductive_watts: f64,
    /// the radiative share, W.
    radiative_watts: f64,
    /// the film's share, W.
    film_watts: f64,
    /// the wall's mean surface temperature the gas saw, K.
    surface_temperature_k: f64,
    /// the perimeter the surface temperature was averaged over, m.
    surface_perimeter_metres: f64,
    /// the wall area the blown-in film crossed, m².
    film_injection_area_square_metres: f64,
    /// the blown-in film's mass flow into the chamber, kg/s.
    film_injection_mass_flow_kg_per_second: f64,
}

/// the wall duty at this moment, or NONE when the case has no wall.
///
/// the duty is the bracket's discriminating observable, so it is
/// recorded as its own time series: the run log's text summary only
/// holds the last interval's value, and a run that ends before its
/// final summary leaves no duty behind at all.
fn wall_duty_sample(
    cfg: &CaseConfig,
    st: &ConservedState2d,
    g: &nufor_core::Grid2d,
    combustion: Option<&nufor_core::combustion_march::CombustionState>,
) -> Option<WallDutySample> {
    let visc = cfg.physics.mu.map(|m| m > 0.0).unwrap_or(false);
    if !visc || cfg.physics.equations != Equations::EulerAxi {
        return None;
    }
    cfg.physics.chemistry.as_ref()?;
    // every leg is measured the same way. an adiabatic wall draws no
    // duty, so its duties read zero, but its footprint and the
    // temperature the gas saw there are still real quantities and
    // they keep the series comparable across the bracket's legs.
    let diag = axi_wall_diagnostics(cfg, st, g, combustion)?;
    Some(WallDutySample {
        heat_watts: diag.heat_watts,
        conductive_watts: diag.conductive_watts,
        radiative_watts: diag.radiative_watts,
        film_watts: diag.film_watts,
        surface_temperature_k: diag.surface_temperature_k,
        surface_perimeter_metres: diag.surface_perimeter_metres,
        film_injection_area_square_metres: diag.film_injection_area_square_metres,
        film_injection_mass_flow_kg_per_second: diag.film_injection_mass_flow_kg_per_second,
    })
}

/// append one row to the wall duty series beside the case.
fn write_wall_duty_row(dir: &std::path::Path, steps: usize, t: f64, s: &WallDutySample) {
    use std::io::Write;
    let path = dir.join("wall-duty.csv");
    if !path.exists() {
        let _ = std::fs::write(
            &path,
            "case,steps,time,heat_mw,conduction_mw,radiation_mw,film_mw,surface_t_k,perimeter_m,film_area_m2,film_mass_flow_kg_s\n",
        );
    }
    let row = format!(
        "{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.2},{:.6},{:.9},{:.9}\n",
        "axisym-combustion",
        steps,
        t,
        s.heat_watts / 1e6,
        s.conductive_watts / 1e6,
        s.radiative_watts / 1e6,
        s.film_watts / 1e6,
        s.surface_temperature_k,
        s.surface_perimeter_metres,
        s.film_injection_area_square_metres,
        s.film_injection_mass_flow_kg_per_second
    );
    if let Ok(mut fh) = std::fs::OpenOptions::new().append(true).open(&path) {
        let _ = fh.write_all(row.as_bytes());
    }
}

/// one row of the feed-tank record: the reservoir state after a march step,
/// the chamber pressure it discharged against and the mass drawn so far.
struct FeedTankSample {
    time: f64,
    p_tank: f64,
    rho_tank: f64,
    p_down: f64,
    drawn: f64,
}

/// `feed-tank.csv` with the reservoir trajectory: one row per march step,
/// carrying the time, the tank pressure, the tank density and the chamber
/// pressure the tank discharged against, so the blowdown can be gated
/// against an independent replay of the law.
fn write_feed_tank_csv(path: &str, trajectory: &[FeedTankSample]) {
    let dir = std::path::Path::new(path)
        .parent()
        .map(|d| d.to_path_buf())
        .unwrap_or_else(|| std::path::PathBuf::from("."));
    let csv_path = dir.join("feed-tank.csv");
    let mut txt = String::from("time_s,p_tank_pa,rho_tank_kg_m3,p_down_pa,drawn_total_kg\n");
    for row in trajectory {
        txt.push_str(&format!(
            "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}\n",
            row.time, row.p_tank, row.rho_tank, row.p_down, row.drawn
        ));
    }
    let _ = std::fs::write(csv_path, txt);
}

/// `run-log.txt` with the freestream and field extrema, and
/// `run-log.csv` with one row per run for the report tables.
#[allow(clippy::too_many_arguments)]
fn write_run_log_2d(
    cfg: &CaseConfig,
    path: &str,
    g: &nufor_core::Grid2d,
    st: &ConservedState2d,
    model: nufor_core::ThermoModel,
    species: Option<&nufor_core::species::SpeciesState>,
    combustion: Option<&nufor_core::combustion_march::CombustionState>,
    steps: usize,
    t: f64,
    wall: f64,
) {
    let n = g.nx * g.ny;
    let (rho, mx, my, e) = (&st.rho, &st.mx, &st.my, &st.e);
    let (u, v, et) = match nufor_core::cons_to_prim2d(rho, mx, my, e) {
        Ok(x) => x,
        Err(_) => return,
    };
    let mut e_int = vec![0.0; n];
    for k in 0..n {
        e_int[k] = et[k] - 0.5 * (u[k] * u[k] + v[k] * v[k]);
    }
    // park5 computes p and T through the species closure per cell;
    // the other models keep the shared table paths.
    let (p, temp) = if let Some(sp) = combustion {
        let mut pp = vec![0.0f64; n];
        let mut tt = vec![0.0f64; n];
        for k in 0..n {
            let mut y = [0.0f64; nufor_core::combustion_thermo::NS];
            #[allow(clippy::needless_range_loop)]
            for s in 0..nufor_core::combustion_thermo::NS {
                y[s] = sp.y[s][k];
            }
            pp[k] = nufor_core::combustion_closure::pressure_at(rho[k], e_int[k], &y);
            tt[k] = nufor_core::combustion_closure::temperature_at(e_int[k], &y);
        }
        (pp, tt)
    } else if let Some(sp) = species {
        // the closure is a batch kernel owned by the fortran core.
        // if the fortran side rejects the batch the lane falls back to
        // the reference implementation rather than losing the fields.
        match nufor_core::species_fortran::closure(rho, &e_int, sp.y.as_slice()) {
            Ok(fields) => (fields.p, fields.t),
            Err(_) => {
                let mut pp = vec![0.0f64; n];
                let mut tt = vec![0.0f64; n];
                for k in 0..n {
                    let mut y = [0.0f64; 5];
                    for (ys, ysrc) in y.iter_mut().zip(sp.y.iter()) {
                        *ys = ysrc[k];
                    }
                    pp[k] = nufor_core::species_closure::pressure_at(rho[k], e_int[k], &y);
                    tt[k] = nufor_core::species_closure::temperature_at(e_int[k], &y);
                }
                (pp, tt)
            }
        }
    } else {
        let p = match nufor_core::thermo_pressure(model, rho, &e_int, &u, &v) {
            Ok(x) => x,
            Err(_) => return,
        };
        let temp = nufor_core::thermo_temperature(model, rho, &p).unwrap_or_default();
        (p, temp)
    };
    // flow cells exclude the body's solid cells. the exclusion is
    // geometric: the inert fill value (rho 1) used to identify them, but
    // a body lane that fills with the freestream makes that value
    // indistinguishable from a real flow cell.
    let solid = case_body_fns(&cfg.body).map(|(dist, _)| nufor_core::solid_mask(g, dist.as_ref()));
    let flow: Vec<usize> = (0..n)
        .filter(|&k| !solid.as_ref().is_some_and(|m| m[k]))
        .collect();
    if flow.is_empty() {
        return;
    }
    // a diverged march carries non-finite pressure, so the peak search
    // ignores those cells and the ordering stays total.
    let i_pk = flow
        .iter()
        .copied()
        .filter(|&k| p[k].is_finite())
        .max_by(|&a, &b| p[a].partial_cmp(&p[b]).unwrap_or(std::cmp::Ordering::Equal));
    let Some(i_pk) = i_pk else {
        eprintln!("run-log: every flow cell holds a non-finite pressure; the march diverged");
        return;
    };
    let (rho_ref, p_ref, u_ref) = match &cfg.initial_condition {
        nufor_config::InitialCondition::Uniform { rho, u, p, .. } => (*rho, *p, *u),
        nufor_config::InitialCondition::TwoState { left, .. } => (left.rho, left.p, left.u),
        nufor_config::InitialCondition::Blast { ambient, .. } => {
            (ambient.rho, ambient.p, ambient.u)
        }
        // the chamber's stagnation state is the reference a
        // quasi-1d case normalizes against.
        nufor_config::InitialCondition::Quasi1d { p0, t0 } => {
            (p0 / (cfg.physics.gas_constant * t0), *p0, 0.0)
        }
    };
    let rho_ratio = flow.iter().map(|&k| rho[k]).fold(0.0f64, f64::max) / rho_ref.max(1e-30);
    let p_pk = p[i_pk];
    let t_pk = *temp.get(i_pk).unwrap_or(&0.0);
    let t_max = flow
        .iter()
        .map(|&k| temp.get(k).copied().unwrap_or(0.0))
        .fold(0.0f64, f64::max);
    let (ii, jj) = (i_pk % g.nx, i_pk / g.nx);
    let x_pk = g.centers_x[ii];
    let y_pk = g.centers_y[jj * g.nx];
    let dir = std::path::Path::new(path)
        .parent()
        .map(|d| d.to_path_buf())
        .unwrap_or_else(|| std::path::PathBuf::from("."));
    let txt_path = dir.join("run-log.txt");
    let csv_path = dir.join("run-log.csv");
    let visc = cfg.physics.mu.map(|m| m > 0.0).unwrap_or(false);
    let tw = cfg.physics.wall_temperature.unwrap_or(0.0);
    let cat_wall = match catalytic_wall_choice(cfg) {
        Ok(cat) => cat,
        Err(msg) => {
            eprintln!("{msg}");
            nufor_core::catalytic::CatalyticWall::NonCatalytic
        }
    };
    // wall heat flux report along body-mask faces: q from the same
    // one-sided quadratic the march's conductor applies, scaled by the
    // same per-cell viscosity the march uses. only emitted for viscous
    // runs with a finite wall temperature.
    // the axisymmetric combustion lane's OWN wall accounting: the
    // conductive power leaving the gas at every wall face, summed and
    // bucketed along the axis. the engine's wall bracket needs a
    // measured duty, not a qualitative claim that a colder wall cooled
    // the gas, and the bracket compares the duty between an adiabatic
    // wall and a cooled one.
    let mut axi_wall_s = String::new();
    let wall_diag = axi_wall_diagnostics(cfg, st, g, combustion);
    if let Some(diag) = wall_diag.as_ref() {
        // the wall's nature follows its own temperature: an adiabatic
        // wall states none and draws nothing, so it is named as such
        // rather than as a wall at absolute zero.
        let kind = if tw > 0.0 {
            format!("a {tw:.0} K wall")
        } else {
            String::from("an adiabatic wall")
        };
        axi_wall_s.push_str(&format!(
            "wall duty: {:.4} MW leaving the gas into {kind}\n\
(conduction {:.4} MW, radiation {:.4} MW, film {:.4} MW)\n",
            diag.heat_watts / 1e6,
            diag.conductive_watts / 1e6,
            diag.radiative_watts / 1e6,
            diag.film_watts / 1e6,
        ));
        // the surface temperature is what the gas saw, which
        // differs from the stated one when the wall carries a
        // liner or a coolant of its own.
        axi_wall_s.push_str(&format!(
            "wall surface: {:.1} K, averaged over the wall's {:?} m of perimeter\n",
            diag.surface_temperature_k, diag.surface_perimeter_metres
        ));
        axi_wall_s.push_str("wall duty by station (MW):\n");
        for b in &diag.buckets {
            if b.perimeter_metres <= 0.0 {
                continue;
            }
            axi_wall_s.push_str(&format!(
                "  x {:7.4}..{:7.4}  {:9.5}  perimeter {:6.4} m\n",
                b.x0,
                b.x1,
                b.heat_watts / 1e6,
                b.perimeter_metres
            ));
        }
        axi_wall_s.push('\n');
    }

    let mut qwall_s = String::new();
    if visc && tw > 0.0 {
        let cb = case_body_fns(&cfg.body);
        if let Some((dist, _normal)) = cb {
            // the shared estimator: the march's own wall stencil and
            // transport, so the run log and the heartbeat report the same
            // flux from one implementation.
            let mask = nufor_core::solid_mask(g, dist.as_ref());
            let q_rows: Vec<(f64, f64, f64)> = nufor_core::wall_flux::wall_flux(
                st,
                g,
                &wall_flux_setup(cfg, model, cat_wall),
                species,
                mask.as_slice(),
            )
            .map(|rep| rep.faces.iter().map(|f| (f.x, f.y, f.q_w_m2)).collect())
            .unwrap_or_else(|_| Vec::new());

            if !q_rows.is_empty() {
                let mut cleaned: Vec<(f64, f64, f64)> = q_rows
                    .iter()
                    .filter(|r| r.2.is_finite() && r.2 > 0.0)
                    .cloned()
                    .collect();
                cleaned.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                let mut imax = 0usize;
                for (i, (_, _, q)) in cleaned.iter().enumerate() {
                    if *q > cleaned[imax].2 {
                        imax = i;
                    }
                }
                let (qx, qy, qp) = cleaned[imax];
                qwall_s.push_str(&format!(
                    "peak wall heat flux {:.4} MW/m^2 at surface point ({:.3}, {:.3})\n",
                    qp / 1e6,
                    qx,
                    qy
                ));
                qwall_s.push_str("wall heat flux by surface point (MW/m^2):\n");
                let step = cleaned.len() / 24 + 1;
                let mut idx: Vec<usize> = (0..cleaned.len()).step_by(step).collect();
                if !idx.contains(&imax) {
                    idx.push(imax);
                    idx.sort_unstable();
                }
                let s_lp: Vec<String> = idx
                    .iter()
                    .map(|&i| {
                        format!(
                            "  {:.3}  {:.3}  {:.4}",
                            cleaned[i].0,
                            cleaned[i].1,
                            cleaned[i].2 / 1e6
                        )
                    })
                    .collect();
                qwall_s.push_str(&s_lp.join("\n"));
                qwall_s.push('\n');
                use std::io::Write as _;
                if let Ok(mut fh) = std::fs::OpenOptions::new().append(true).open(&csv_path) {
                    let _ = fh.write_fmt(format_args!(
                        "{},{},qw_peak_mwm2,{:.6},x,{:.3},y,{:.3}\n",
                        cfg.metadata.name,
                        steps,
                        qp / 1e6,
                        qx,
                        qy
                    ));
                }
            }
        }
    }

    let txt = format!(
        "case {}  ({})\n\
         time {:.6} s in {} steps, wall {:.1} s\n\
         grid {}x{}, viscous {}, eos {:?}\n\
         freestream rho {:.5e} p {:.1} u {:.1}\n\
         max density ratio {:.2}\n\
         peak pressure {:.1} Pa at (x={:.3}, y={:.3}), T there {:.0} K\n\
         max temperature {:.0} K\n\
         wall temperature {:.0} K (0 = adiabatic)\n",
        cfg.metadata.name,
        path,
        t,
        steps,
        wall,
        g.nx,
        g.ny,
        visc,
        model,
        rho_ref,
        p_ref,
        u_ref,
        rho_ratio,
        p_pk,
        x_pk,
        y_pk,
        t_pk,
        t_max,
        tw
    );
    // noneq indicator: park two-temperature surface probe. for each
    // flow cell adjacent to the body, report the n2 vibrational
    // relaxation time at the local p/t and the residence time
    // x_len/u_ref so the log carries a noneq-equilibrium discriminator.
    let noneq_line = {
        let cb = case_body_fns(&cfg.body);
        let mut taus: Vec<f64> = Vec::new();
        if let Some((dist, _)) = cb {
            for k in flow.iter().copied() {
                let i = k % g.nx;
                let j = k / g.nx;
                let x = 0.5 * (g.faces_x[i] + g.faces_x[i + 1]);
                let y = 0.5 * (g.faces_y[j] + g.faces_y[j + 1]);
                let d = dist(x, y);
                if d < 1.5 * g.dx && d > 0.0 {
                    let t_loc = temp[k].max(200.0);
                    let p_loc = p[k].max(1.0);
                    let tau = nufor_core::park::tau_v_millikan_white(
                        nufor_core::park::THETA_V[0],
                        t_loc,
                        28.0,
                        p_loc,
                    );
                    taus.push(tau);
                }
            }
        }
        if taus.is_empty() {
            String::new()
        } else {
            let tau_min = taus.iter().copied().fold(f64::INFINITY, f64::min);
            let tau_max = taus.iter().copied().fold(0.0f64, f64::max);
            let x_len = (g.faces_x[g.nx] - g.faces_x[0]).abs();
            let dyn_t = x_len / u_ref.max(1.0);
            format!(
                "\nnoneq indicator (park 2T over body-adjacent probes):\n  n2 tau_vib range {:.2e} .. {:.2e} s\n  residence time x_len/u {:.2e} s\n  tau_vib/tau_flight range {:.2e} .. {:.2e}\n",
                tau_min,
                tau_max,
                dyn_t,
                tau_min / dyn_t.max(1e-12),
                tau_max / dyn_t.max(1e-12)
            )
        }
    };
    // continuum-validity probe: bird's gradient-length local
    // knudsen over the flow cells, with the 0.05 breakdown threshold.
    // the molecular viscosity is sutherland at the local temperature
    // when the case gives a reference mu, else the perfect-gas N2 law.
    let continuum_line = {
        let gas_const = cfg.physics.gas_constant;
        let l_ref = cfg
            .physics
            .reference
            .as_ref()
            .map(|r| r.l)
            .filter(|l| *l > 0.0)
            .unwrap_or_else(|| (g.faces_x[g.nx] - g.faces_x[0]).abs());
        let mu_ref = cfg.physics.mu.filter(|m| *m > 0.0);
        let mu_cell: Vec<f64> = if let Some(mu0) = mu_ref {
            temp.iter()
                .map(|&t| nufor_core::sutherland_mu(mu0, t.max(1.0), 273.15, 110.4))
                .collect()
        } else {
            temp.iter()
                .map(|&t| nufor_core::fay_riddell::mu_n2(t.max(1.0)))
                .collect()
        };
        let mut solid = vec![false; g.nx * g.ny];
        if let Some((dist, _)) = case_body_fns(&cfg.body) {
            solid = nufor_core::solid_mask(g, dist.as_ref()).to_vec();
        }
        let pr = nufor_core::continuum_probe::continuum_probe(
            g,
            rho,
            &temp,
            &mu_cell,
            gas_const,
            &solid,
            rho_ref,
            temp.first().copied().unwrap_or(220.0),
            mu_cell.first().copied().unwrap_or(1.7e-5),
            l_ref,
        );
        let (wi, wj) = (pr.worst_cell % g.nx, pr.worst_cell / g.nx);
        let (wx, wy) = (g.centers_x[wi], g.centers_y[wj * g.nx]);
        format!(
            "\ncontinuum probe (bird gradient-length knudsen):\n  kn_inf (lambda_inf/l_ref) {:.3e}\n  max kn_gll(rho) {:.3e} at ({:.3}, {:.3})\n  max kn_gll(t) {:.3e}\n  cells above breakdown threshold {:.1} pct\n",
            pr.kn_inf,
            pr.kn_rho_max,
            wx,
            wy,
            pr.kn_t_max,
            100.0 * pr.frac_breakdown
        )
    };
    let mut txt = txt;
    if !noneq_line.is_empty() {
        txt.push_str(&noneq_line);
    }
    txt.push_str(&continuum_line);
    if !axi_wall_s.is_empty() {
        txt.push_str(&axi_wall_s);
    }
    if !qwall_s.is_empty() {
        txt.push('\n');
        txt.push_str(&qwall_s);
    }
    // force integration: pressure over the masked band cells gives the
    // surface-normal load. per cell: dF = p * n * ds with ds the cell face
    // width; the 2d chord extends to 3d via the capsule's circular section
    // (x-y plane slice revolved: integrate p * n * chord(y) where chord
    // comes from the polygon width at that x). coefficients use A_ref and
    // L_ref from metadata; moment about the case CG (x_cg, y_cg=0,
    // z_cg) approximated by the 2d x-y section arm.
    let force_line = {
        // the load comes from the body's own boundary, so the integral
        // covers the whole wetted perimeter and does not scale with the
        // grid the way the old band-cell proxy did.
        match body_surface_load(cfg, g, &p) {
            Some((fx, fy, n_samples)) if n_samples > 0 => {
                let q_inf = 0.5 * rho_ref * u_ref * u_ref;
                // the reference area and length come from the case's own
                // body geometry and follow the lane's convention: a planar
                // section normalizes by the reference length times one unit
                // of depth, a body of revolution by its frontal area.
                match case_reference_dimensions(cfg) {
                    Some((a_ref, l_ref)) => {
                        let (cd, cl) = (fx / (q_inf * a_ref), fy / (q_inf * a_ref));
                        format!(
                            "\naero coefficients (pressure only):\n  C_D {:.4}\n  C_L {:.4}\n  L/D {:.4}\n  (surface samples {}, q_inf {:.1} Pa, A_ref {a_ref}, L_ref {l_ref})\n",
                            cd, cl, if cd.abs() > 1e-9 { cl / cd } else { 0.0 }, n_samples, q_inf
                        )
                    }
                    None => String::new(),
                }
            }
            _ => String::new(),
        }
    };
    if !force_line.is_empty() {
        txt.push('\n');
        txt.push_str(&force_line);
    }
    let _ = std::fs::write(&txt_path, txt);
    // the eos column carries the mechanism's name, not the model's debug
    // form: a debug form can contain a comma and would break the csv.
    let eos_label = match &model {
        ThermoModel::Combustion { .. } => cfg.physics.mechanism_name().to_string(),
        other => format!("{other:?}"),
    };
    let eos_label = eos_label.replace(',', ";");
    let row = format!(
        "{},{},{:.6},{},{:.1},{},{},{},{:.5e},{:.3e},{:.0},{:.0}\n",
        cfg.metadata.name, steps, t, g.nx, wall, visc, tw, eos_label, rho_ratio, p_pk, t_pk, t_max
    );
    if !csv_path.exists() {
        let _ = std::fs::write(
            &csv_path,
            "case,steps,time,nx,wall_s,viscous,tw,eos,rho_ratio,p_peak_pa,t_at_peak_k,t_max_k\n",
        );
    }
    use std::io::Write;
    if let Ok(mut fh) = std::fs::OpenOptions::new().append(true).open(&csv_path) {
        let _ = fh.write_all(row.as_bytes());
    }
    println!("wrote: {}", txt_path.display());
}

/// map the case's production-shear sampler choice onto the solver's enum.
/// "off" is the default and reproduces every historical march bit for bit.
fn sa_production_filter(turb_cfg: &Turbulence) -> nufor_core::ProductionFilter {
    match turb_cfg.sa_production_filter {
        nufor_config::SaProductionFilter::Off => nufor_core::ProductionFilter::Off,
        nufor_config::SaProductionFilter::EvenOdd => nufor_core::ProductionFilter::EvenOdd,
    }
}

/// solve a 2d rans case with the spalart-allmaras model: viscous mean flow
/// coupled to the transported nu_tilde, advancing both per heun stage.
fn run_case_2d_sa(cfg: &CaseConfig, path: &str) -> i32 {
    let model = nufor_core::model_from_config(cfg);
    // the fortran mpi rans lane covers the eqair closure, body-free or
    // bodied. run_case_2d builds the turb state and solid mask from the
    // case config and routes it through march_rans2d_mpi under mpirun;
    // the body band is wall-treated at every rank count via solid_mask.
    if mpi_launched()
        && (matches!(model, ThermoModel::EqAir { .. })
            || matches!(model, ThermoModel::Perfect { .. }))
    {
        return run_case_2d(cfg, path);
    }
    let g = match build_2d_mesh_in(&cfg.mesh, Some(&case_dir(path))) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let gamma = cfg.physics.gamma;
    // restart support: a [time] restart_in seeds the march (mesh dims must
    // match) and recovers the SA aux plane when the file carries one; the
    // turbine-free lanes fall back to seeding nu_tilde from nu_tilde_inf.
    let mut restart_step = 0u64;
    let mut restart_time = 0.0f64;
    let mut restart_aux: Option<Vec<f64>> = None;
    let mut st = match &cfg.time.restart_in {
        Some(rpath) => match read_restart2d(Path::new(rpath)) {
            Ok(rd) if rd.nx == g.nx && rd.ny == g.ny => {
                restart_step = rd.step;
                restart_time = rd.time;
                restart_aux = rd.aux.filter(|a| a.len() == g.nx * g.ny);
                rd.state
            }
            Ok(_) => {
                eprintln!("restart mesh mismatch against the case grid");
                return 2;
            }
            Err(e) => {
                eprintln!("restart read error: {e}");
                return 2;
            }
        },
        None => match ic2d_from_case_model(&cfg.initial_condition, &g, gamma, model, cfg) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("initial condition error: {e}");
                return 2;
            }
        },
    };
    let mu = cfg.physics.mu.expect("validated: physics.mu present");
    let turb_cfg = cfg
        .physics
        .turbulence
        .expect("validated: physics.turbulence present");
    let n = g.nx * g.ny;
    // the immersed body: the solid cells carry the inert reference and
    // the march sees the body's signed distance as its wall closure.
    // without this the serial lane marched straight through the body
    // while the mpi lane sealed it, and the two disagreed.
    let body = case_body_fns(&cfg.body);
    // the body lane fills its solid cells with the freestream and the wall
    // treatment follows the lane's viscosity, the same way the euler and
    // viscous lanes do. the mpi sa lane fills the same way, so the two
    // lanes hold the same state inside the body.
    let visc_no_slip = cfg.physics.mu.is_some_and(|m| m > 0.0);
    let band_no_slip = visc_no_slip && std::env::var("NUFOR_BAND").as_deref() != Ok("slip");
    let fs_ref = match &cfg.initial_condition {
        nufor_config::InitialCondition::Uniform { rho, u, p, .. } => Some((*rho, *p, *u)),
        _ => None,
    };
    if let Some((dist, normal)) = &body {
        if let Some((rho_fs, p_fs, _u_fs)) = fs_ref {
            apply_solid_ref(
                &mut st,
                &g,
                dist.as_ref(),
                normal.as_ref(),
                gamma,
                Some((rho_fs, p_fs)),
                band_no_slip,
            );
        } else {
            apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
        }
    }
    // the profile inflow, built once and shared by any profile side.
    let profile: Option<nufor_core::InflowProfile> = match &cfg.boundaries.inflow_profile {
        Some(InflowProfileSpec::Blasius { leading_edge }) => {
            let rho_inf = match &cfg.initial_condition {
                InitialCondition::Uniform { rho, .. } => *rho,
                InitialCondition::TwoState { left, .. } => left.rho,
                InitialCondition::Blast { ambient, .. } => ambient.rho,
                InitialCondition::Quasi1d { p0, t0 } => p0 / (cfg.physics.gas_constant * t0),
            };
            let u_inf = match &cfg.initial_condition {
                InitialCondition::Uniform { u, .. } => *u,
                InitialCondition::TwoState { left, .. } => left.u,
                InitialCondition::Blast { .. } => 0.0,
                InitialCondition::Quasi1d { .. } => 0.0,
            };
            match nufor_core::BlasiusProfile::new(u_inf, mu / rho_inf.max(1e-12), *leading_edge) {
                Ok(b) => {
                    // the inflow plane sits at the west face: anchor the
                    // layer's evaluation station there. anchoring at the
                    // leading edge itself is singular and rejected.
                    match b.anchored_at(g.xmin) {
                        Ok(a) => Some(nufor_core::InflowProfile::Blasius(a)),
                        Err(e) => {
                            eprintln!("inflow profile error: {e}");
                            return 2;
                        }
                    }
                }
                Err(e) => {
                    eprintln!("inflow profile error: {e}");
                    return 2;
                }
            }
        }
        Some(InflowProfileSpec::Table { path }) => match load_inflow_table(path) {
            Ok(t) => Some(t),
            Err(e) => {
                eprintln!("inflow profile error: {e}");
                return 2;
            }
        },
        None => None,
    };
    // boundary sides: wall maps to no-slip (the sa wall condition), inflow to
    // the fixed freestream, everything else transmissive.
    let side_bc = |k: BoundaryKind| match k {
        BoundaryKind::Wall | BoundaryKind::SlipWall => Bc2d::NoSlipWall,
        BoundaryKind::SupersonicOutflow => Bc2d::Transmissive,
        BoundaryKind::SupersonicInflow | BoundaryKind::Inflow => Bc2d::SupersonicInflow {
            rho: match &cfg.initial_condition {
                InitialCondition::Uniform { rho, .. } => *rho,
                InitialCondition::TwoState { left, .. } => left.rho,
                InitialCondition::Blast { ambient, .. } => ambient.rho,
                InitialCondition::Quasi1d { p0, t0 } => p0 / (cfg.physics.gas_constant * t0),
            },
            u: match &cfg.initial_condition {
                InitialCondition::Uniform { u, .. } => *u,
                InitialCondition::TwoState { left, .. } => left.u,
                InitialCondition::Blast { .. } => 0.0,
                InitialCondition::Quasi1d { .. } => 0.0,
            },
            v: 0.0,
            p: match &cfg.initial_condition {
                InitialCondition::Uniform { p, .. } => *p,
                InitialCondition::TwoState { left, .. } => left.p,
                InitialCondition::Blast { ambient, .. } => ambient.p,
                InitialCondition::Quasi1d { p0, .. } => *p0,
            },
            t: match &cfg.initial_condition {
                InitialCondition::Uniform { t, .. } => *t,
                InitialCondition::TwoState { left, .. } => left.t,
                InitialCondition::Blast { ambient, .. } => ambient.t,
                InitialCondition::Quasi1d { t0, .. } => Some(*t0),
            },
        },
        // the reservoir inflow and subsonic back-pressure outflow are
        // euler-lane bcs; the sa lane treats them as transmissive until
        // its own nozzle story exists.
        BoundaryKind::ReservoirInflow | BoundaryKind::SubsonicOutflow => Bc2d::Transmissive,
        // the characteristic boundaries are euler-lane bcs; the sa lane
        // treats them as transmissive until its own nozzle story exists.
        BoundaryKind::CharacteristicOutflow | BoundaryKind::CharacteristicInflow => {
            Bc2d::Transmissive
        }
        BoundaryKind::ProfileInflow => match &profile {
            Some(p) => Bc2d::ProfileInflow {
                profile: std::sync::Arc::new(p.clone()),
                rho: match &cfg.initial_condition {
                    InitialCondition::Uniform { rho, .. } => *rho,
                    InitialCondition::TwoState { left, .. } => left.rho,
                    InitialCondition::Blast { ambient, .. } => ambient.rho,
                    InitialCondition::Quasi1d { p0, t0 } => p0 / (cfg.physics.gas_constant * t0),
                },
                p: match &cfg.initial_condition {
                    InitialCondition::Uniform { p, .. } => *p,
                    InitialCondition::TwoState { left, .. } => left.p,
                    InitialCondition::Blast { ambient, .. } => ambient.p,
                    InitialCondition::Quasi1d { p0, .. } => *p0,
                },
            },
            None => Bc2d::Transmissive,
        },
        BoundaryKind::Outflow | BoundaryKind::Periodic => Bc2d::Transmissive,
    };
    let bc = Boundaries2d {
        west: side_bc(cfg.boundaries.left),
        east: side_bc(cfg.boundaries.right),
        south: side_bc(cfg.boundaries.bottom.unwrap_or(BoundaryKind::Outflow)),
        north: side_bc(cfg.boundaries.top.unwrap_or(BoundaryKind::Outflow)),
    };
    let d = wall_distance2d(&g, &bc, (g.xmax - g.xmin).max(g.ymax - g.ymin));
    // a restart carrying an aux plane recovers the developed nu_tilde;
    // without one the field reseeds from nu_tilde_inf like a fresh run.
    let mut turb = TurbState {
        nu_tilde: restart_aux
            .take()
            .unwrap_or_else(|| vec![turb_cfg.nu_tilde_inf; n]),
        d,
        params: SaParams {
            mu,
            pr: cfg.physics.pr,
            nu_tilde_inf: turb_cfg.nu_tilde_inf,
            pr_t: turb_cfg.pr_t,
            production_filter: sa_production_filter(&turb_cfg),
        },
    };
    // same honesty contract as run_case_2d: the fortran mpi rans lane does
    // not carry the production-shear filter yet, so refuse loudly instead
    // of marching unfiltered numerics under the requested flag.
    if mpi_launched() && turb.params.production_filter != nufor_core::ProductionFilter::Off {
        eprintln!(
            "sa_production_filter serves the serial rust sa lane only; \
             the mpi rans lane (fortran core) does not carry it yet. \
             unset the key or rerun without mpirun."
        );
        mpi_shutdown();
        return 2;
    }
    let cfl = cfg.numerics.cfl;
    let max_steps = if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    let t0 = Instant::now();
    let mut t = restart_time;
    let mut steps = 0usize;
    let mut ok = true;
    let mut prog = progress::Progress::new(path, "2d-sa");
    // local time stepping trades time accuracy for convergence speed: the
    // wall-clock budget goes to sweeps toward the steady state.
    let lts = cfg.numerics.local_time_stepping;
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target.
    let mut term = termination::Termination2d::from_case(cfg, max_steps);
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        let stepped = if lts {
            match advance2d_sa_lts(&mut st, &mut turb, &g, gamma, cfl, true, &bc) {
                Ok(dt) => {
                    t += dt;
                    true
                }
                Err(e) => {
                    eprintln!("solver error: {e}");
                    ok = false;
                    break;
                }
            }
        } else {
            // the closure-aware sa driver: per-cell sutherland viscosity and
            // the case's eos for pressure/temperature, threaded on
            // cfg.numerics.threads. matches the fortran mpi rans lane.
            match nufor_core::advance2d_sa_model_rk2(
                &mut st,
                &mut turb,
                &g,
                model,
                cfl,
                true,
                &bc,
                mu,
                273.15,
                110.4,
                cfg.physics.wall_temperature.unwrap_or(0.0),
                cfg.numerics.threads.max(1),
                body.as_ref()
                    .map(|(dist, _)| &**dist as &dyn Fn(f64, f64) -> f64),
            ) {
                Ok(dt) => {
                    t += dt;
                    true
                }
                Err(e) => {
                    eprintln!("solver error: {e}");
                    ok = false;
                    break;
                }
            }
        };
        if !stepped {
            break;
        }
        // the residual is measured after the band projection, so it
        // covers everything the step wrote.
        term.measure(&st);
        steps += 1;
        // the band projection runs after every step, so the solid cells and
        // the first fluid row carry the wall closure into the next step.
        // the mpi lane re-projects between its single-step chunks, and the
        // serial lane has to do the same or the two drift apart.
        // the band projection runs after every step, so the solid cells and
        // the first fluid row carry the wall closure into the next step.
        // the mpi lane re-projects between its single-step chunks, and the
        // serial lane has to do the same or the two drift apart. the fill
        // has to match the mpi lane's too: a serial lane that filled with
        // the inert reference and an mpi lane that filled with the
        // freestream held different states inside the same body.
        if let Some((dist, normal)) = &body {
            if let Some((rho_fs, p_fs, _u_fs)) = fs_ref {
                apply_solid_ref(
                    &mut st,
                    &g,
                    dist.as_ref(),
                    normal.as_ref(),
                    gamma,
                    Some((rho_fs, p_fs)),
                    band_no_slip,
                );
            } else {
                apply_solid_fn(&mut st, &g, dist.as_ref(), normal.as_ref(), gamma);
            }
        }
        if let Some(p) = prog.as_mut() {
            p.tick(steps as u64, t, 0.0, &st, progress::SampleExtra::default());
        }
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        if term.wanted() {
            println!(
                "case {} ({})\nthink: rans 2d sa, {}x{}\nsteps: {}\ntime: {:.4}\nfinal residual: {:.3e}\nconverged: {}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                g.nx,
                g.ny,
                steps,
                t,
                term.residual(),
                term.converged(),
                t0.elapsed().as_secs_f64()
            );
        } else {
            println!(
                "case {} ({})\nthink: rans 2d sa, {}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                g.nx,
                g.ny,
                steps,
                t,
                t0.elapsed().as_secs_f64()
            );
        }
        // report skin friction along the solid walls: tau_w = mu du/dy at the
        // first cell off the wall, cf = 2 tau_w / (rho_inf u_inf^2).
        let report_cf = |label: &str, wall_low: bool| {
            let (u, v, et) =
                cons_to_prim2d(&st.rho, &st.mx, &st.my, &st.e).expect("final state readable");
            let p = eos_pressure2d(gamma, &st.rho, &et, &u, &v).expect("final pressure readable");
            let _ = (v, p);
            let j_wall = if wall_low { 0 } else { g.ny - 1 };
            let j_in = if wall_low { 1 } else { g.ny - 2 };
            let rho_inf = match &cfg.initial_condition {
                InitialCondition::Uniform { rho, .. } => *rho,
                InitialCondition::TwoState { left, .. } => left.rho,
                InitialCondition::Blast { ambient, .. } => ambient.rho,
                InitialCondition::Quasi1d { p0, t0 } => p0 / (cfg.physics.gas_constant * t0),
            };
            let u_inf = match &cfg.initial_condition {
                InitialCondition::Uniform { u, .. } => *u,
                InitialCondition::TwoState { left, .. } => left.u,
                InitialCondition::Blast { .. } => 0.0,
                InitialCondition::Quasi1d { .. } => 0.0,
            };
            if u_inf <= 0.0 || rho_inf <= 0.0 {
                return;
            }
            println!("cf profile ({label}): x, cf");
            for i in 0..g.nx {
                // the same quadratic-consistent wall derivative the solver
                // uses, evaluated at the true wall geometry so the report is
                // right on a clustered mesh (on uniform spacing it reduces
                // to (9 u0 - u1)/(3 dy)).
                let (y0, y1) = (g.centers_y[j_wall * g.nx + i], g.centers_y[j_in * g.nx + i]);
                let y_wall = if wall_low { g.ymin } else { g.ymax };
                let (u0, u1) = (u[j_wall * g.nx + i], u[j_in * g.nx + i]);
                let w0 = (y_wall - y1) / ((y0 - y_wall) * (y0 - y1));
                let w1 = (y_wall - y0) / ((y1 - y_wall) * (y1 - y0));
                let du = u0 * w0 + u1 * w1;
                let tau = mu * du;
                let cf = 2.0 * tau / (rho_inf * u_inf * u_inf);
                println!("  {:.4} {:.6e}", g.centers_x[j_wall * g.nx + i], cf);
            }
        };
        if matches!(bc.south, Bc2d::NoSlipWall) {
            report_cf("bottom", true);
        }
        if matches!(bc.north, Bc2d::NoSlipWall) {
            report_cf("top", false);
        }
        if let Some(rpath) = &cfg.time.restart_out {
            if let Err(e) = write_restart2d_aux(
                Path::new(rpath),
                &st,
                Restart2dMeta {
                    nx: g.nx,
                    ny: g.ny,
                    mesh_faces: Some(g.faces_x.clone()),
                    mesh_faces_y: Some(g.faces_y.clone()),
                    gamma,
                    time: t,
                    step: restart_step + steps as u64,
                },
                &turb.nu_tilde,
            ) {
                eprintln!("restart write error: {e}");
            }
        }
        write_case_vtk2d_model(path, &cfg.metadata.name, &g, &st, model, None, None)
    } else {
        1
    }
}

/// solve a 2d case on an imported gmsh (.msh) unstructured mesh: build the
/// cell-centered grid, drop a blast IC, and advance with the face-based solver.
fn run_case_2d_msh(cfg: &CaseConfig, path: &str, msh_path: &str) -> i32 {
    let model = model_from_config(cfg);
    let m = match mesh_io::load_gmsh(msh_path) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let mut ug: Ugrid = match m.ugrid() {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let nc = ug.cell_area.len();
    let gamma = cfg.physics.gamma;
    // a uniform IC seeds every cell with the freestream state and
    // matches the inflow boundary to it; the blast IC keeps its demo
    // path below.
    if let nufor_config::InitialCondition::Uniform { rho, u, p, .. } = &cfg.initial_condition {
        ug.freestream = [*rho, *u, 0.0, *p];
        // total specific energy = internal + kinetic; prim_to_cons2d
        // stores e = rho * et verbatim.
        let et_i = p / (rho * (gamma - 1.0));
        let et = vec![et_i + 0.5 * u * u; nc];
        let (mx, my, e) = prim_to_cons2d(&vec![*rho; nc], &vec![*u; nc], &vec![0.0; nc], &et)
            .map_err(|e| e.to_string())
            .unwrap();
        let mut st = ConservedState2d {
            rho: vec![*rho; nc],
            mx,
            my,
            e,
        };
        return march_msh_uniform(cfg, path, ug, &mut st, gamma, model);
    }
    // blast IC: over-pressured disc in ambient air, centered on the node bbox.
    let (mut rho, mut p) = (vec![1.0; nc], vec![1.0; nc]);
    let (cx, cy, r0) = match &cfg.initial_condition {
        InitialCondition::Blast {
            radius, ambient, ..
        } => {
            let (mut xmin, mut xmax, mut ymin, mut ymax) = (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            );
            for n in &m.nodes {
                xmin = xmin.min(n.0);
                xmax = xmax.max(n.0);
                ymin = ymin.min(n.1);
                ymax = ymax.max(n.1);
            }
            rho = vec![ambient.rho; nc];
            p = vec![ambient.p; nc];
            (0.5 * (xmin + xmax), 0.5 * (ymin + ymax), *radius)
        }
        _ => {
            // no blast radius for uniform; center on bbox with a default radius.
            let (mut xmin, mut xmax, mut ymin, mut ymax) = (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            );
            for n in &m.nodes {
                xmin = xmin.min(n.0);
                xmax = xmax.max(n.0);
                ymin = ymin.min(n.1);
                ymax = ymax.max(n.1);
            }
            (0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.15)
        }
    };
    // cell centers are the ugrid centroids; compute them from faces (mean of
    // face midpoints weighted by nothing; use the vertex centroid from the mesh).
    // simplest: reconstruct centers from m.nodes per cell.
    let mut centers_x = vec![0.0; nc];
    let mut centers_y = vec![0.0; nc];
    for (c, cell) in m.cells.iter().enumerate() {
        let (mut sx, mut sy) = (0.0f64, 0.0f64);
        for &v in cell {
            sx += m.nodes[v].0;
            sy += m.nodes[v].1;
        }
        centers_x[c] = sx / cell.len() as f64;
        centers_y[c] = sy / cell.len() as f64;
    }
    for c in 0..nc {
        let dx = centers_x[c] - cx;
        let dy = centers_y[c] - cy;
        if dx * dx + dy * dy < r0 * r0 {
            p[c] = 10.0;
        }
    }
    let (u, v) = (vec![0.0; nc], vec![0.0; nc]);
    let et: Vec<f64> = p
        .iter()
        .zip(&rho)
        .map(|(pp, r)| pp / (r * (gamma - 1.0)))
        .collect();
    let (mx, my, e) = prim_to_cons2d(&rho, &u, &v, &et)
        .map_err(|e| e.to_string())
        .unwrap();
    let mut st = ConservedState2d { rho, mx, my, e };
    let cfl = cfg.numerics.cfl;
    let max_steps = if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    let t0 = Instant::now();
    let (mut t, mut steps) = (0.0, 0usize);
    let mut ok = true;
    let mut prog = progress::Progress::new(path, "2d-msh");
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target.
    let mut term = termination::Termination2d::from_case(cfg, max_steps);
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        let stepped_msh = match cfg.numerics.reconstruction {
            Reconstruction::Muscl => advance_ugrid_recon(&mut st, &ug, gamma, cfl, model, true),
            Reconstruction::FirstOrder => advance_ugrid(&mut st, &ug, gamma, cfl, model),
        };
        match stepped_msh {
            Ok((dt, _)) => t += dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            let dt_last = match stepped_msh {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            p.tick(
                steps as u64,
                t,
                dt_last,
                &st,
                progress::SampleExtra::default(),
            );
        }
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        if term.wanted() {
            println!(
                "case {} ({})\nmesh: {} cells ({} faces)\nsteps: {}\ntime: {:.4}\nfinal residual: {:.3e}\nconverged: {}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                nc,
                ug.face_left.len(),
                steps,
                t,
                term.residual(),
                term.converged(),
                t0.elapsed().as_secs_f64()
            );
        } else {
            println!(
                "case {} ({})\nmesh: {} cells ({} faces)\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                nc,
                ug.face_left.len(),
                steps,
                t,
                t0.elapsed().as_secs_f64()
            );
        }
        0
    } else {
        if let Some(p) = prog.as_mut() {
            p.finish(false, steps as u64, t);
        }
        1
    }
}

/// solve a 3d case: blast IC on a uniform or imported rectilinear mesh.
fn run_case_3d(cfg: &CaseConfig, path: &str) -> i32 {
    let mesh = &cfg.mesh;
    let g = match build_3d_mesh(mesh) {
        Ok(g) => g,
        Err(e) => {
            eprintln!("mesh error: {e}");
            return 2;
        }
    };
    let gamma = cfg.physics.gamma;
    let mut st = match ic3d_from_case(&cfg.initial_condition, &g, gamma) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("initial condition error: {e}");
            return 2;
        }
    };
    let cfl = cfg.numerics.cfl;
    let max_steps = if cfg.time.max_steps > 0 {
        cfg.time.max_steps as usize
    } else {
        1_000_000
    };
    let t0 = Instant::now();
    let mut t = 0.0;
    let mut steps = 0usize;
    let mut ok = true;
    let mut prog = progress::Progress::new(path, "3d");
    // the stop conditions the case asked for: the stop time, the step
    // cap, and the residual target.
    let mut term = termination::Termination3d::from_case(cfg, max_steps);
    loop {
        if !term.keep_going(t, steps) {
            break;
        }
        term.snapshot(&st);
        let stepped_3d = advance3d_rk2(&mut st, &g, gamma, cfl, true);
        match stepped_3d {
            Ok((dt, _)) => t += dt,
            Err(e) => {
                eprintln!("solver error at step {steps}: {e}");
                ok = false;
                break;
            }
        }
        term.measure(&st);
        steps += 1;
        if let Some(p) = prog.as_mut() {
            let dt_last = match stepped_3d {
                Ok((dt, _)) => dt,
                Err(_) => 0.0,
            };
            p.tick_3d(
                steps as u64,
                t,
                dt_last,
                &st,
                progress::SampleExtra::default(),
            );
        }
    }
    if ok {
        if let Some(p) = prog.as_mut() {
            p.finish(true, steps as u64, t);
        }
        if term.wanted() {
            println!(
                "case {} ({})\nthink: 3d blast, {}x{}x{}\nsteps: {}\ntime: {:.4}\nfinal residual: {:.3e}\nconverged: {}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                g.nx,
                g.ny,
                g.nz,
                steps,
                t,
                term.residual(),
                term.converged(),
                t0.elapsed().as_secs_f64()
            );
        } else {
            println!(
                "case {} ({})\nthink: 3d blast, {}x{}x{}\nsteps: {}\ntime: {:.4}\nwall: {:.3}s",
                cfg.metadata.name,
                path,
                g.nx,
                g.ny,
                g.nz,
                steps,
                t,
                t0.elapsed().as_secs_f64()
            );
        }
        write_case_vtk3d(path, &cfg.metadata.name, &g, &st, gamma)
    } else {
        if let Some(p) = prog.as_mut() {
            p.finish(false, steps as u64, t);
        }
        1
    }
}

/// the composition a park5 case starts in: pure nitrogen for the
/// dissociation gates, standard air otherwise.
fn park5_start_composition(cfg: &CaseConfig) -> [f64; 5] {
    match cfg.physics.gas.as_str() {
        "n2" => [1.0, 0.0, 0.0, 0.0, 0.0],
        _ => [0.767, 0.233, 0.0, 0.0, 0.0],
    }
}

/// 2d initial condition: uniform field or an over-pressured fireball.
/// the uniform IC under either closure: perfect gas inverts p directly,
/// equilibrium air bisects the fits for e.
fn ic_uniform_energy(
    rho: f64,
    p: f64,
    t_fill: Option<f64>,
    model: ThermoModel,
    cfg: &CaseConfig,
) -> Result<f64, String> {
    match model {
        ThermoModel::Perfect { gamma } => Ok(p / ((gamma - 1.0) * rho)),
        ThermoModel::EqAir { .. } => nufor_core::eqair_energy(&[rho], &[p])
            .map(|v| v[0])
            .map_err(|e| e.to_string()),
        ThermoModel::Park5 { .. } => {
            // the seed carries the composition the march will evolve: a
            // nitrogen case seeded with air's energy reads below the
            // formation floor and the temperature clamps.
            // the closure is a batch kernel owned by the fortran core.
            // the seed reads its temperature and internal energy from
            // there, so the initial state and the marched state use the
            // same thermodynamics.
            let y = park5_start_composition(cfg);
            let planes: Vec<Vec<f64>> = (0..5).map(|s| vec![y[s]]).collect();
            match nufor_core::species_fortran::seed_energy(&[rho], &[p], &planes) {
                Ok((_, e)) => Ok(e[0]),
                Err(_) => {
                    let t = p / (rho * nufor_core::species_closure::mix_gas_constant(&y));
                    Ok(nufor_core::species_closure::internal_energy_at(t, &y))
                }
            }
        }
        ThermoModel::Combustion { .. } => {
            // uniform combustion ICs start as the injection
            // composition's energy, not the stoich premix's: a
            // chamber case fills with the burned gas.
            let lane = combustion_lane(model);
            let fill = combustion_fill(cfg, lane)?;
            // a stated temperature wins over the one the mixture's own
            // gas constant implies: a premix below its ignition limit
            // stays cold however long the march runs.
            Ok(match t_fill {
                Some(t) => lane.internal_energy_at(t, &fill),
                None => {
                    let t = p / (rho * lane.mix_gas_constant(&fill));
                    lane.internal_energy_at(t, &fill)
                }
            })
        }
    }
}

fn ic2d_from_case_model(
    ic: &InitialCondition,
    g: &Grid2d,
    gamma: f64,
    model: ThermoModel,
    cfg: &CaseConfig,
) -> Result<ConservedState2d, String> {
    match ic {
        InitialCondition::Uniform { rho, u, p, t } => {
            let e_int = ic_uniform_energy(*rho, *p, *t, model, cfg)?;
            let n = g.nx * g.ny;
            let et = e_int + 0.5 * u * u;
            let rhost = vec![*rho; n];
            let ud = vec![*u; n];
            let vd = vec![0.0; n];
            let (mx, my, e) =
                prim_to_cons2d(&rhost, &ud, &vd, &vec![et; n]).map_err(|e| e.to_string())?;
            Ok(ConservedState2d {
                rho: rhost,
                mx,
                my,
                e,
            })
        }
        InitialCondition::Quasi1d { p0, t0 } => {
            // the contour comes from the case's own polygon: the gas
            // side of the wall. each column takes its station's
            // isentropic state.
            let verts = match &cfg.body {
                Some(nufor_config::BodySection::Polygon { verts }) => verts.clone(),
                _ => return Err("the quasi1d initial condition needs a polygon body".to_owned()),
            };
            let gas_const = cfg.physics.gas_constant;
            let contour = quasi1d::contour_from_polygon(&verts, 4 * g.nx);
            // the solve uses the lane's own frozen gamma at the
            // stagnation state, not the shaping constant: the isentropic
            // p*/p0 depends on it and the shaping value is 6 percent
            // off the mixture's.
            let gamma_eff = match model {
                ThermoModel::Combustion {
                    gamma_shaping,
                    lane,
                } => {
                    let y_case = combustion_fill(cfg, lane)?;
                    let rmix = lane.mix_gas_constant(&y_case);
                    let cp = lane.mix_cp_mass(&y_case, *t0);
                    if cp > rmix {
                        (cp / (cp - rmix)).max(1.01)
                    } else {
                        gamma_shaping
                    }
                }
                _ => gamma,
            };
            // which areas the seed walks. the axisymmetric lane can walk
            // the mesh's own annular areas, which are the capacity the
            // discretised flow really has; the contour's smooth area is
            // the geometry the case actually draws. the choice is the
            // case's, because the two give materially different throats:
            // the mesh areas quantise the throat radius to whole radial
            // rows, and a seed built on a quantised throat hands the
            // marching flow an inception state that already owes the
            // area error.
            let seed_on_mesh = cfg.physics.quasi1d_seed_areas.as_deref() == Some("mesh")
                || (cfg.physics.quasi1d_seed_areas.is_none()
                    && cfg.physics.equations == Equations::EulerAxi);
            let stations = if seed_on_mesh {
                let mask = case_body_fns(&cfg.body).map(|b| {
                    let band = 1.5 * g.dx.min(g.dy);
                    body_cache(g, b.0.as_ref() as &dyn Fn(f64, f64) -> f64, band)
                        .mask
                        .clone()
                });
                let xs: Vec<f64> = (0..g.nx).map(|i| g.centers_x[i]).collect();
                let areas: Vec<f64> = (0..g.nx)
                    .map(|i| face_flow_area(g, mask.as_deref(), i))
                    .collect();
                quasi1d::quasi1d_solve_areas(&xs, &areas, gamma_eff, *p0, *t0, gas_const)
            } else {
                quasi1d::quasi1d_solve(&contour, gamma_eff, *p0, *t0, gas_const)
            };
            if stations.is_empty() {
                return Err("the quasi1d contour came out empty".to_owned());
            }
            let n = g.nx * g.ny;
            let mut rho = vec![0.0f64; n];
            let mut u = vec![0.0f64; n];
            let mut v = vec![0.0f64; n];
            let mut e = vec![0.0f64; n];
            for j in 0..g.ny {
                for i in 0..g.nx {
                    let k = j * g.nx + i;
                    let x = g.centers_x[k];
                    let r = quasi1d::contour_radius(&contour, x);
                    let y = g.centers_y[k];
                    // the station's own state, and the solid stays out.
                    let st_i = stations
                        .iter()
                        .enumerate()
                        .min_by(|a, b| {
                            (a.1.x - x)
                                .abs()
                                .partial_cmp(&(b.1.x - x).abs())
                                .unwrap_or(std::cmp::Ordering::Equal)
                        })
                        .map(|(_, s)| *s)
                        .unwrap_or(stations[0]);
                    if y > r {
                        // inside the wall: the station's state with no
                        // motion, which the solid mask overrides anyway.
                        rho[k] = st_i.rho;
                        u[k] = 0.0;
                        let e_int = ic_uniform_energy(st_i.rho, st_i.p, None, model, cfg)?;
                        e[k] = e_int;
                        continue;
                    }
                    rho[k] = st_i.rho;
                    u[k] = st_i.u;
                    // the streamlines of a converging duct converge
                    // inward: continuity for the axisymmetric tube
                    // demands v_r = u * (r/R) * dR/dx. a seed with
                    // v = 0 violates continuity by the factor R', and
                    // the march spends its first steps correcting that
                    // into a violent radial transient.
                    let slope = quasi1d::contour_slope(&contour, x);
                    v[k] = st_i.u * (y / r.max(1e-12)) * slope;
                    let e_int = ic_uniform_energy(st_i.rho, st_i.p, None, model, cfg)?;
                    e[k] = e_int + 0.5 * (st_i.u * st_i.u + v[k] * v[k]);
                }
            }
            let (mx, my, ee) = prim_to_cons2d(&rho, &u, &v, &e).map_err(|er| er.to_string())?;
            Ok(ConservedState2d { rho, mx, my, e: ee })
        }
        _ => ic2d_from_case(ic, g, gamma),
    }
}

fn ic2d_from_case(
    ic: &InitialCondition,
    g: &Grid2d,
    gamma: f64,
) -> Result<ConservedState2d, String> {
    let (n, cx, cy) = (
        g.nx * g.ny,
        0.5 * (g.xmin + g.xmax),
        0.5 * (g.ymin + g.ymax),
    );
    match ic {
        InitialCondition::Uniform { rho, u, p, .. } => fill2d(*rho, *u, 0.0, *p, n, gamma),
        InitialCondition::Quasi1d { .. } => {
            Err("the quasi1d initial condition needs the model-aware path".to_owned())
        }
        InitialCondition::Blast {
            radius,
            ambient,
            fireball,
        } => {
            let mut rhost = vec![ambient.rho; n];
            let mut ud = vec![ambient.u; n];
            let mut vd = vec![0.0; n];
            let mut pd = vec![ambient.p; n];
            for j in 0..g.ny {
                for i in 0..g.nx {
                    let k = j * g.nx + i;
                    let dx = g.centers_x[k] - cx;
                    let dy = g.centers_y[k] - cy;
                    if dx * dx + dy * dy < radius * radius {
                        rhost[k] = fireball.rho;
                        ud[k] = fireball.u;
                        vd[k] = 0.0;
                        pd[k] = fireball.p;
                    }
                }
            }
            state2d(&rhost, &ud, &vd, &pd, gamma)
        }
        InitialCondition::TwoState { .. } => Err("two_state is a 1d shock-tube IC".into()),
    }
}

/// 3d initial condition: uniform field or an over-pressured fireball.
fn ic3d_from_case(
    ic: &InitialCondition,
    g: &Grid3d,
    gamma: f64,
) -> Result<ConservedState3d, String> {
    let n = g.nx * g.ny * g.nz;
    let (cx, cy, cz) = (
        0.5 * (g.xmin + g.xmax),
        0.5 * (g.ymin + g.ymax),
        0.5 * (g.zmin + g.zmax),
    );
    match ic {
        InitialCondition::Uniform { rho, u, p, .. } => fill3d(*rho, *u, 0.0, 0.0, *p, n, gamma),
        InitialCondition::Quasi1d { .. } => {
            Err("the quasi1d initial condition is 2d only".to_owned())
        }
        InitialCondition::Blast {
            radius,
            ambient,
            fireball,
        } => {
            let mut rhost = vec![ambient.rho; n];
            let mut ud = vec![ambient.u; n];
            let vd = vec![0.0; n];
            let wd = vec![0.0; n];
            let mut pd = vec![ambient.p; n];
            for k in 0..n {
                let dx = g.centers_x[k] - cx;
                let dy = g.centers_y[k] - cy;
                let dz = g.centers_z[k] - cz;
                if dx * dx + dy * dy + dz * dz < radius * radius {
                    rhost[k] = fireball.rho;
                    ud[k] = fireball.u;
                    pd[k] = fireball.p;
                }
            }
            state3d(&rhost, &ud, &vd, &wd, &pd, gamma)
        }
        InitialCondition::TwoState { .. } => Err("two_state is a 1d shock-tube IC".into()),
    }
}

fn fill2d(
    rho0: f64,
    u0: f64,
    v0: f64,
    p0: f64,
    n: usize,
    gamma: f64,
) -> Result<ConservedState2d, String> {
    let (rho, u, v) = (vec![rho0; n], vec![u0; n], vec![v0; n]);
    let et: Vec<f64> = (0..n)
        .map(|k| p0 / ((gamma - 1.0) * rho0) + 0.5 * (u[k] * u[k] + v[k] * v[k]))
        .collect();
    let (mx, my, e) = prim_to_cons2d(&rho, &u, &v, &et).map_err(|e| e.to_string())?;
    Ok(ConservedState2d { rho, mx, my, e })
}

fn state2d(
    rho: &[f64],
    u: &[f64],
    v: &[f64],
    p: &[f64],
    gamma: f64,
) -> Result<ConservedState2d, String> {
    let et: Vec<f64> = (0..rho.len())
        .map(|k| p[k] / ((gamma - 1.0) * rho[k]) + 0.5 * (u[k] * u[k] + v[k] * v[k]))
        .collect();
    let (mx, my, e) = prim_to_cons2d(rho, u, v, &et).map_err(|e| e.to_string())?;
    Ok(ConservedState2d {
        rho: rho.to_vec(),
        mx,
        my,
        e,
    })
}

fn fill3d(
    rho0: f64,
    u0: f64,
    v0: f64,
    w0: f64,
    p0: f64,
    n: usize,
    gamma: f64,
) -> Result<ConservedState3d, String> {
    let (rho, u, v, w) = (vec![rho0; n], vec![u0; n], vec![v0; n], vec![w0; n]);
    let et: Vec<f64> = (0..n)
        .map(|k| p0 / ((gamma - 1.0) * rho0) + 0.5 * (u[k] * u[k] + v[k] * v[k] + w[k] * w[k]))
        .collect();
    let (mx, my, mz, e) = prim_to_cons3d(&rho, &u, &v, &w, &et).map_err(|e| e.to_string())?;
    Ok(ConservedState3d { rho, mx, my, mz, e })
}

fn state3d(
    rho: &[f64],
    u: &[f64],
    v: &[f64],
    w: &[f64],
    p: &[f64],
    gamma: f64,
) -> Result<ConservedState3d, String> {
    let et: Vec<f64> = (0..rho.len())
        .map(|k| p[k] / ((gamma - 1.0) * rho[k]) + 0.5 * (u[k] * u[k] + v[k] * v[k] + w[k] * w[k]))
        .collect();
    let (mx, my, mz, e) = prim_to_cons3d(rho, u, v, w, &et).map_err(|e| e.to_string())?;
    Ok(ConservedState3d {
        rho: rho.to_vec(),
        mx,
        my,
        mz,
        e,
    })
}

/// the snapshot writer dispatches on the case's closure so an eqair
/// run's file carries eqair pressure and mach.
fn write_case_vtk2d_model(
    path: &str,
    name: &str,
    g: &Grid2d,
    st: &ConservedState2d,
    model: ThermoModel,
    species: Option<&nufor_core::species::SpeciesState>,
    combustion: Option<&nufor_core::combustion_march::CombustionState>,
) -> i32 {
    let dir = case_dir(path);
    let dst = dir.join(format!("{name}.vtk"));
    if let (Some(sp), true) = (combustion, matches!(model, ThermoModel::Combustion { .. })) {
        return match write_vtk2d_combustion(&dst, g, st, sp) {
            Ok(()) => {
                println!("wrote: {}", dst.display());
                0
            }
            Err(e) => {
                eprintln!("output error: {e}");
                1
            }
        };
    }
    if let (Some(sp), true) = (species, matches!(model, ThermoModel::Park5 { .. })) {
        return match write_vtk2d_park5(&dst, g, st, sp) {
            Ok(()) => {
                println!("wrote: {}", dst.display());
                0
            }
            Err(e) => {
                eprintln!("output error: {e}");
                1
            }
        };
    }
    match write_vtk2d_model(&dst, g, st, model) {
        Ok(()) => {
            println!("wrote: {}", dst.display());
            if g.nx == g.ny {
                let lo = min_of(&st.rho);
                let hi = max_of(&st.rho);
                let png = dir.join(format!("{name}.png"));
                match render_png(&st.rho, g.nx, lo, hi) {
                    Ok(bytes) => {
                        let _ = std::fs::write(&png, bytes);
                        println!("wrote: {}", png.display());
                    }
                    Err(e) => eprintln!("png render error: {e}"),
                }
            }
            0
        }
        Err(e) => {
            eprintln!("output error: {e}");
            1
        }
    }
}

/// keep a numbered copy of the snapshot the interval writer just wrote.
///
/// the march overwrites `<name>.vtk` every interval, so a study that needs
/// the field history has to rescue each snapshot before the next write.
/// the watcher that used to do this raced the march: it named each copy
/// from the progress file's step, which lags the march and repeats, so
/// copies collided and some intervals vanished. the march knows its own
/// step, so it names them here.
fn keep_numbered_snapshot(path: &str, name: &str, step: usize, t: f64) {
    let src = case_dir(path).join(format!("{name}.vtk"));
    let file = format!("vtk-{step:06}.vtk");
    let dst = case_dir(path).join(&file);
    match std::fs::copy(&src, &dst) {
        Ok(_) => {
            record_snapshot_index(path, step, t, &file);
            println!("kept: {}", dst.display());
        }
        Err(e) => eprintln!("numbered snapshot failed at step {step}: {e}"),
    }
}

/// records the exact step and time of every numbered snapshot.
///
/// the analysis scripts sort the snapshot files by name and read the step
/// back out of the file name, so the name has to be truthful. an outside
/// watcher cannot promise that: the progress file lags the march, and a
/// copied field would carry a step it never reached. the march writes the
/// index instead, so the mapping between a field and its time never rests
/// on a polled timestamp.
fn record_snapshot_index(path: &str, step: usize, t: f64, file: &str) {
    let dir = case_dir(path);
    let index = dir.join("snapshots.csv");
    let fresh = !index.exists();
    let mut text = String::new();
    if fresh {
        text.push_str("step,t,vtk\n");
    } else if let Ok(old) = std::fs::read_to_string(&index) {
        text.push_str(&old);
    }
    if !text.ends_with('\n') {
        text.push('\n');
    }
    text.push_str(&format!("{step},{t:.9e},{file}\n"));
    if let Err(e) = std::fs::write(&index, text) {
        eprintln!("snapshot index failed at step {step}: {e}");
    }
}

fn write_case_vtk3d(path: &str, name: &str, g: &Grid3d, st: &ConservedState3d, gamma: f64) -> i32 {
    let dir = case_dir(path);
    let dst = dir.join(format!("{name}.vtk"));
    match write_vtk3d(&dst, g, st, gamma) {
        Ok(()) => {
            println!("wrote: {}", dst.display());
            0
        }
        Err(e) => {
            eprintln!("output error: {e}");
            1
        }
    }
}

fn case_dir(path: &str) -> PathBuf {
    match Path::new(path).parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => PathBuf::from("."),
    }
}

/// write one scalar field as a standalone structured-points vtk
/// (the two-temperature readout: t_vib per cell).
fn write_scalar_vtk2d(
    path: &Path,
    name: &str,
    g: &Grid2d,
    f: &[f64],
    label: &str,
) -> std::io::Result<()> {
    let n = g.nx * g.ny;
    let mut s = String::with_capacity(n * 24);
    s.push_str("# vtk DataFile Version 3.0\n");
    s.push_str(&format!("{name} {label} snapshot\n"));
    s.push_str("ASCII\nDATASET STRUCTURED_POINTS\n");
    s.push_str(&format!(
        "DIMENSIONS {} {} 1\nORIGIN {} {} 0\nSPACING {} {} 1\n",
        g.nx, g.ny, g.xmin, g.ymin, g.dx, g.dy
    ));
    s.push_str(&format!("POINT_DATA {n}\n"));
    s.push_str(&format!("SCALARS {label} double 1\nLOOKUP_TABLE default\n"));
    for v in f {
        s.push_str(&format!("{v:.6}\n"));
    }
    std::fs::write(path, s)
}

fn min_of(v: &[f64]) -> f64 {
    v.iter().cloned().fold(f64::INFINITY, f64::min)
}
fn max_of(v: &[f64]) -> f64 {
    v.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
}

#[cfg(test)]
mod combustion_report_tests {
    use super::*;
    use nufor_core::combustion_march::CombustionState;

    /// an axisymmetric duct with a wall parallel to the flow: the
    /// march must keep the wall cells as scaffolding and must not brake
    /// the axial flow. a slip wall reflects the normal velocity and
    /// keeps the tangential one, so a duct carrying axial flow keeps
    /// its momentum.
    #[test]
    fn axi_wall_keeps_the_axial_flow() {
        let (nx, ny) = (40, 16);
        let g = nufor_core::grid2d(nx, ny, 0.0, 0.04, 0.0, 0.02).unwrap();
        let n = nx * ny;
        let rho = 1.0f64;
        let gamma = 1.4f64;
        let u = 100.0f64;
        // the wall: a plate along the top of the duct at y = 0.015, so
        // the flow runs along it instead of into it.
        let dist = |_x: f64, y: f64| 0.015 - y;
        let mut st = nufor_core::ConservedState2d {
            rho: vec![rho; n],
            mx: vec![rho * u; n],
            my: vec![0.0; n],
            e: vec![rho * (1.0 / (gamma - 1.0) + 0.5 * u * u); n],
        };
        // the solid cells take the case's fill state at rest, the way
        // the solid fill writes them.
        let cache0 = nufor_core::body_cache(&g, &dist, 1.5 * g.dx.min(g.dy));
        for &k in &cache0.solid_cells {
            st.mx[k] = 0.0;
        }
        let bc = nufor_core::Boundaries2d {
            west: nufor_core::Bc2d::Transmissive,
            east: nufor_core::Bc2d::Transmissive,
            south: nufor_core::Bc2d::SlipWall,
            north: nufor_core::Bc2d::SlipWall,
        };
        for _ in 0..20 {
            nufor_core::advance2d_axi_rk2(
                &mut st,
                &g,
                nufor_core::ThermoModel::Perfect { gamma },
                0.3,
                false,
                &bc,
                1,
                Some(&dist),
            )
            .unwrap();
        }
        // the solid cells keep their entry state. the mask is the
        // lane's own: a cell within half a cell of the surface counts
        // as solid.
        let cache = nufor_core::body_cache(&g, &dist, 1.5 * g.dx.min(g.dy));
        for &k in &cache.solid_cells {
            assert!(
                (st.rho[k] - rho).abs() < 1e-12,
                "the solid cell {k} changed its density to {}",
                st.rho[k]
            );
            assert_eq!(st.mx[k], 0.0, "the solid cell {k} carries momentum");
        }
        assert!(!cache.solid_cells.is_empty(), "the case has solid cells");
        // the fluid cells keep their axial speed: a slip wall does not
        // brake the flow.
        let fluid: Vec<f64> = (0..n)
            .filter(|k| !cache.solid_cells.contains(k))
            .map(|k| st.mx[k] / st.rho[k])
            .collect();
        let mean = fluid.iter().sum::<f64>() / fluid.len() as f64;
        assert!(
            (mean - u).abs() < 0.02 * u,
            "the axial flow must survive the wall: {mean} against {u}"
        );
    }

    /// a wall face across the flow: the mirror reflects the normal
    /// velocity component and keeps the tangential one. a wall that
    /// also flips the tangential component is a brake, and a nozzle
    /// wall that brakes the axial flow loses the momentum the whole
    /// duct depends on.
    #[test]
    fn axi_wall_keeps_the_tangential_velocity() {
        let (nx, ny) = (40, 16);
        let g = nufor_core::grid2d(nx, ny, 0.0, 0.04, 0.0, 0.02).unwrap();
        let n = nx * ny;
        let rho = 1.0f64;
        let gamma = 1.4f64;
        let u = 100.0f64;
        let v = 30.0f64;
        // the wall: a vertical plate at x = 0.02. the flow runs into
        // it, so the face's normal is the axial direction and the
        // radial velocity is the tangential one.
        let dist = |x: f64, _y: f64| x - 0.02;
        let mut st = nufor_core::ConservedState2d {
            rho: vec![rho; n],
            mx: vec![rho * u; n],
            my: vec![rho * v; n],
            e: vec![rho * (1.0 / (gamma - 1.0) + 0.5 * (u * u + v * v)); n],
        };
        let cache0 = nufor_core::body_cache(&g, &dist, 1.5 * g.dx.min(g.dy));
        for &k in &cache0.solid_cells {
            st.mx[k] = 0.0;
            st.my[k] = 0.0;
        }
        let bc = nufor_core::Boundaries2d {
            west: nufor_core::Bc2d::Transmissive,
            east: nufor_core::Bc2d::Transmissive,
            south: nufor_core::Bc2d::SlipWall,
            north: nufor_core::Bc2d::SlipWall,
        };
        for _ in 0..10 {
            nufor_core::advance2d_axi_rk2(
                &mut st,
                &g,
                nufor_core::ThermoModel::Perfect { gamma },
                0.3,
                false,
                &bc,
                1,
                Some(&dist),
            )
            .unwrap();
        }
        // the radial velocity survives the wall: a slip wall keeps the
        // tangential component. the reference is the same march without
        // the wall, so the comparison isolates what the wall does.
        let mut free = nufor_core::ConservedState2d {
            rho: vec![rho; n],
            mx: vec![rho * u; n],
            my: vec![rho * v; n],
            e: vec![rho * (1.0 / (gamma - 1.0) + 0.5 * (u * u + v * v)); n],
        };
        for _ in 0..10 {
            nufor_core::advance2d_axi_rk2(
                &mut free,
                &g,
                nufor_core::ThermoModel::Perfect { gamma },
                0.3,
                false,
                &bc,
                1,
                None,
            )
            .unwrap();
        }
        let walled: Vec<f64> = (0..n)
            .filter(|k| !cache0.solid_cells.contains(k))
            .map(|k| st.my[k] / st.rho[k])
            .collect();
        let open: Vec<f64> = (0..n).map(|k| free.my[k] / free.rho[k]).collect();
        let wm = walled.iter().sum::<f64>() / walled.len() as f64;
        let om = open.iter().sum::<f64>() / open.len() as f64;
        assert!(
            (wm - om).abs() < 0.01 * v,
            "the wall must not brake the tangential velocity: {wm} with the wall against {om} without"
        );
    }

    /// the viewer's render path on a combustion vtk: the species lanes
    /// cannot recompute pressure or temperature from (rho, e) alone, so
    /// the renderer reads them from the file. this is the path that
    /// panicked on the chamber case (an empty temperature field feeding
    /// the cell loop).
    #[test]
    fn combustion_vtk_renders_every_field() {
        let g = grid2d(12, 8, 0.0, 0.08, 0.0, 0.08).unwrap();
        let n = g.nx * g.ny;
        let rho = 3.6116f64;
        let p = 7.0e6;
        let sp = CombustionState::stoich_h2o2(n);
        let e_int = nufor_core::combustion_march::h2o2_ic_energy(rho, p);
        let (mx, my, e) =
            prim_to_cons2d(&vec![rho; n], &vec![0.0; n], &vec![0.0; n], &vec![e_int; n]).unwrap();
        let st = ConservedState2d {
            rho: vec![rho; n],
            mx,
            my,
            e,
        };
        let dir = std::env::temp_dir().join("nufor-combustion-render");
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let vtk = dir.join("chamber.vtk");
        nufor_core::write_vtk2d_combustion(&vtk, &g, &st, &sp).unwrap();
        // the read-back must carry the closure's own pressure and
        // temperature, not recompute them through the perfect-gas form.
        let fields = casework::case_vtk_read(
            &vtk,
            ThermoModel::Combustion {
                gamma_shaping: 1.2,
                lane: nufor_core::chem_lane::ChemLane::Li2004,
            },
        );
        let fields = fields.expect("the combustion vtk reads back");
        let fp = fields
            .pressure
            .as_ref()
            .expect("pressure in the vtk")
            .clone();
        let ft = fields
            .temperature
            .as_ref()
            .expect("temperature in the vtk")
            .clone();
        assert_eq!(fp.len(), n, "the pressure field is per cell");
        assert_eq!(ft.len(), n, "the temperature field is per cell");
        assert!(
            fp.iter().all(|x| (x - p).abs() / p < 1e-3),
            "the vtk pressure round-trips the fill state"
        );
        // every named field must render without panicking.
        let body = None;
        let model = ThermoModel::Combustion {
            gamma_shaping: 1.2,
            lane: nufor_core::chem_lane::ChemLane::Li2004,
        };
        for name in ["rho", "p", "t", "mach", "schlieren"] {
            let (png, _, _) = casework::render_with_body_ranged(&g, &fields, name, &body, model);
            assert!(!png.is_empty(), "the {name} render produced no png");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
