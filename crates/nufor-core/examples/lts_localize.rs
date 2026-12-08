//! localize where the local-time-stepping march loses the field.
//!
//! reproduces the showcase's march conditions on the graded mesh: the
//! characteristic boundaries, the sponge, the per-step solid fill and the
//! band projection. the mode argument selects the time-stepping scheme so
//! the two can be compared on identical conditions.

use nufor_core::{
    advance2d_model_rk2, advance2d_model_visc_lts, advance2d_model_visc_rk2, rectilinear_grid2d,
    Bc2d, Boundaries2d, Sponge, SpongeSide, SpongeTarget, ThermoModel,
};

fn read_faces(path: &str) -> (Vec<f64>, Vec<f64>) {
    let text = std::fs::read_to_string(path).expect("mesh file");
    let mut groups: Vec<Vec<f64>> = Vec::new();
    let mut cur: Vec<f64> = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() {
            if !cur.is_empty() {
                groups.push(std::mem::take(&mut cur));
            }
            continue;
        }
        if t.starts_with('#') {
            continue;
        }
        cur.push(t.parse::<f64>().expect("coordinate"));
    }
    if !cur.is_empty() {
        groups.push(cur);
    }
    assert_eq!(groups.len(), 2, "expected two axes");
    (groups[0].clone(), groups[1].clone())
}

fn main() {
    // usage: lts_localize <mesh.coords> <body.coords|-> <mode> [steps] [cfl]
    //
    // the mesh is two coordinate groups separated by a blank line, the body
    // is one "x,y" pair per line, and "-" runs without a body.
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: lts_localize <mesh.coords> <body.coords|-> <mode> [steps] [cfl]");
        eprintln!("modes: lts|global, with the nobody, noband, slipband, shift,");
        eprintln!("euler, visc and dumpwall modifiers.");
        std::process::exit(2);
    }
    let mesh = args[1].clone();
    let body_path = args[2].clone();
    // mode: "lts" | "global" | "lts-nobody" | "global-nobody"
    let mode = args[3].clone();
    let steps: usize = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(300);
    let cfl: f64 = args.get(5).map(|s| s.parse().unwrap()).unwrap_or(0.4);
    // extra switches for the ablation: "noband" drops the band projection,
    // "slipband" makes the projection mirror instead of absorb.
    let no_band = mode.contains("noband");
    let slip_band = mode.contains("slipband");
    // "shift" moves the body's nose forward by one fine cell so the nose tip
    // lands in a cell whose centre is inside the body.
    let shift = if mode.contains("shift") { 1.0e-4 } else { 0.0 };
    let with_body = body_path != "-";
    let lts = mode.starts_with("lts");
    // the showcase cases run euler_2d, so the production path is the
    // inviscid advance. the viscous lane is the ablation.
    let euler = mode.contains("euler");

    let (fx, fy) = read_faces(&mesh);
    let g = rectilinear_grid2d(&fx, &fy).expect("grid");
    let n = g.nx * g.ny;
    println!(
        "grid {}x{} = {} cells, dx range {:.6e}..{:.6e}, dy range {:.6e}..{:.6e}, mode {mode}",
        g.nx,
        g.ny,
        n,
        g.dxs.iter().cloned().fold(f64::INFINITY, f64::min),
        g.dxs.iter().cloned().fold(0.0, f64::max),
        g.dys.iter().cloned().fold(f64::INFINITY, f64::min),
        g.dys.iter().cloned().fold(0.0, f64::max)
    );

    let rho0 = 1.225;
    let u0 = 85.07349763586777;
    let p0 = 101325.0;
    let gamma = 1.4;
    let mut st = nufor_core::ConservedState2d {
        rho: vec![rho0; n],
        mx: vec![rho0 * u0; n],
        my: vec![0.0; n],
        e: vec![p0 / (gamma - 1.0) + 0.5 * rho0 * u0 * u0; n],
    };

    // the body polygon, read from the file the caller named.
    let base_verts = if with_body && !mode.starts_with("residloc") {
        read_body(&body_path)
    } else {
        Vec::new()
    };
    let poly = nufor_core::SolidPolygon::new(
        base_verts
            .into_iter()
            .map(|(x, y)| (x + shift, y))
            .collect(),
    );
    let wall: Option<&dyn Fn(f64, f64) -> f64> = if with_body {
        Some(&|x: f64, y: f64| poly.signed_distance(x, y))
    } else {
        None
    };

    // the showcase's characteristic boundaries.
    let bc = Boundaries2d {
        west: Bc2d::CharacteristicInflow {
            p_reservoir: 105827.66746939768,
            t_reservoir: 291.8056246888999,
            gas_const: 287.0,
            sigma: 0.25,
        },
        east: Bc2d::CharacteristicOutflow {
            p_back: 101325.0,
            sigma: 0.25,
        },
        south: Bc2d::SlipWall,
        north: Bc2d::SlipWall,
    };

    // the sponge, exactly as the case configures it.
    // the graded case asks for a cell-count band with a 0.5 m physical cap,
    // which on a graded axis is what actually bounds it.
    let sponge = Sponge::with_depth_m(
        80,
        0.5,
        2.0,
        Some(vec![SpongeSide::Top, SpongeSide::Bottom]),
    );
    let sponge_target = SpongeTarget {
        rho: rho0,
        u: u0,
        v: 0.0,
        p: p0,
        gamma,
    };

    if mode.starts_with("residloc") {
        // load the restart the caller named in the body slot, take one
        // global step, and report where the per-step change is largest.
        let rd = nufor_core::read_restart2d(std::path::Path::new(&body_path)).expect("restart");
        println!(
            "restart {} cells {}x{} step {} t {:.6e}",
            body_path, rd.nx, rd.ny, rd.step, rd.time
        );
        let g = nufor_core::rectilinear_grid2d(&fx, &fy).expect("grid");
        let mut st = rd.state;
        let before = st.clone();
        advance2d_model_visc_rk2(
            &mut st,
            &g,
            ThermoModel::Perfect { gamma: 1.4 },
            0.4,
            true,
            &bc,
            1.716e-5,
            273.15,
            110.4,
            0.72,
            0.0,
            4,
            wall,
        )
        .expect("step");
        // per-cell change, ranked.
        let mut worst: Vec<(f64, usize, usize)> = (0..st.rho.len())
            .map(|k| {
                let d = (st.rho[k] - before.rho[k])
                    .abs()
                    .max((st.mx[k] - before.mx[k]).abs())
                    .max((st.my[k] - before.my[k]).abs())
                    .max((st.e[k] - before.e[k]).abs());
                (d, k % g.nx, k / g.nx)
            })
            .collect();
        worst.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        println!("total residual {:.6e}", worst[0].0);
        for (d, i, j) in worst.iter().take(12) {
            let k = j * g.nx + i;
            println!(
                "  d={:.6e} i={} j={} x={:.6e} y={:.6e} rho={:.6e} u={:.4e} v={:.4e}",
                d,
                i,
                j,
                g.centers_x[k],
                g.centers_y[k],
                st.rho[k],
                st.mx[k] / st.rho[k],
                st.my[k] / st.rho[k]
            );
        }
        // the residual split by field, and the share of the worst cells that
        // sit in the wake (behind the trailing edge, x > 0.09).
        let mut per_field = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for k in 0..st.rho.len() {
            per_field.0 = per_field.0.max((st.rho[k] - before.rho[k]).abs());
            per_field.1 = per_field.1.max((st.mx[k] - before.mx[k]).abs());
            per_field.2 = per_field.2.max((st.my[k] - before.my[k]).abs());
            per_field.3 = per_field.3.max((st.e[k] - before.e[k]).abs());
        }
        println!(
            "max change per field: rho {:.6e} mx {:.6e} my {:.6e} e {:.6e}",
            per_field.0, per_field.1, per_field.2, per_field.3
        );
        return;
    }

    if mode.contains("dumpwall") {
        let cache = nufor_core::body_cache(
            &g,
            &|x: f64, y: f64| poly.signed_distance(x, y),
            1.5 * g.dx.min(g.dy),
        );
        for j in 292..306 {
            let mut row = String::new();
            for i in 138..150 {
                let k = j * g.nx + i;
                let s = if cache.mask[k] {
                    'S'
                } else if cache.wall_faces_x[j * (g.nx + 1) + i]
                    || cache.wall_faces_x[j * (g.nx + 1) + i + 1]
                    || cache.wall_faces_y[i * (g.ny + 1) + j]
                    || cache.wall_faces_y[i * (g.ny + 1) + j + 1]
                {
                    'W'
                } else {
                    '.'
                };
                row.push(s);
            }
            println!("j={j} |{row}|  (i=138..149)");
        }
        println!("x faces 138..149 marked wall at each j:");
        for j in 292..306 {
            let mut row = String::new();
            for f in 138..150 {
                row.push(if cache.wall_faces_x[j * (g.nx + 1) + f] {
                    'W'
                } else {
                    '.'
                });
            }
            println!("j={j} |{row}|");
        }
        println!("y faces 138..149 marked wall at each i:");
        for i in 138..150 {
            let mut row = String::new();
            for f in 292..306 {
                row.push(if cache.wall_faces_y[i * (g.ny + 1) + f] {
                    'W'
                } else {
                    '.'
                });
            }
            println!("i={i} |{row}|  (f=292..305)");
        }
        return;
    }

    // the cli seeds the solid cells before the first step, so the first
    // flux sees the rest state inside the body rather than the moving
    // freestream.
    if with_body {
        nufor_core::apply_solid_ref(
            &mut st,
            &g,
            &|x: f64, y: f64| poly.signed_distance(x, y),
            &|x: f64, y: f64| {
                use nufor_core::SolidShape;
                poly.normal(x, y)
            },
            gamma,
            Some((rho0, p0)),
            !slip_band,
        );
    }

    if mode.contains("dumpdts") {
        // the per-cell increments the local scheme would use, with the
        // same state the first step sees.
        let mu_cells: Vec<f64> = vec![1.716e-5; n];
        let kappa_cells: Vec<f64> = vec![1.4 / (0.4 * 0.72); n];
        let dts = nufor_core::model_local_dts(
            &st,
            &g,
            ThermoModel::Perfect { gamma },
            cfl,
            &mu_cells,
            &kappa_cells,
            wall,
        )
        .expect("dts");
        let mut sorted = dts.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        println!(
            "dt min {:.6e} p1 {:.6e} median {:.6e} max {:.6e}",
            sorted[0],
            sorted[n / 100],
            sorted[n / 2],
            sorted[n - 1]
        );
        // the ratio of the largest to the smallest, and where they live.
        let (imin, imax) = (
            dts.iter()
                .enumerate()
                .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
                .unwrap()
                .0,
            dts.iter()
                .enumerate()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
                .unwrap()
                .0,
        );
        println!(
            "min at cell {imin} i={} j={} x={:.4e} y={:.4e}",
            imin % g.nx,
            imin / g.nx,
            g.centers_x[imin],
            g.centers_y[imin]
        );
        println!(
            "max at cell {imax} i={} j={} x={:.4e} y={:.4e}",
            imax % g.nx,
            imax / g.nx,
            g.centers_x[imax],
            g.centers_y[imax]
        );
        // the fluid cells next to the body, and their dt against their
        // neighbours' dt.
        let mut near: Vec<(usize, f64)> = Vec::new();
        for (k, dt) in dts.iter().enumerate().take(n) {
            let d = poly.signed_distance(g.centers_x[k], g.centers_y[k]);
            if d > 0.0 && d < 3.0 * g.dx.min(g.dy) {
                near.push((k, *dt));
            }
        }
        near.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        println!("{} fluid cells within 3 cells of the wall", near.len());
        for (k, dt) in near.iter().take(5).chain(near.iter().rev().take(5)) {
            println!(
                "  cell {k} i={} j={} dt={:.6e} dist={:.4e}",
                k % g.nx,
                k / g.nx,
                dt,
                poly.signed_distance(g.centers_x[*k], g.centers_y[*k])
            );
        }
        // the components of the increment for the cells at the extremes.
        for k in [imin, imax] {
            let rho = st.rho[k];
            let mx = st.mx[k];
            let my = st.my[k];
            let e = st.e[k];
            let u = mx / rho;
            let v = my / rho;
            let et = e / rho;
            let e_int = et - 0.5 * (u * u + v * v);
            let p = (gamma - 1.0) * rho * e_int;
            let a = (gamma * p / rho).sqrt();
            let h = g.dxs[k % g.nx].min(g.dys[k / g.nx]);
            let s = u.abs().max(v.abs()) + a;
            let dt_ac = cfl * h / s.max(1e-9);
            let nu = (1.716e-5 / rho) * (1.0 + 1.4 / (0.4 * 0.72));
            let dt_dif = 0.25 * h * h / nu;
            println!(
                "cell {k}: rho={rho:.6e} u={u:.6e} v={v:.6e} p={p:.6e} a={a:.6e} s={s:.6e} dt_ac={dt_ac:.6e} dt_dif={dt_dif:.6e} solid={} final_dt={:.6e}",
                poly.signed_distance(g.centers_x[k], g.centers_y[k]) <= 0.0,
                dts[k]
            );
        }
        return;
    }

    // the wall temperature: the showcase case runs adiabatic (0), and the
    // 273.15 K wall is the ablation that drives the thermal gradient.
    let tw = if mode.contains("wall273") {
        273.15
    } else {
        0.0
    };

    let mut worst = (rho0, 0usize);
    for step in 1..=steps {
        let (dt, resid) = if euler {
            if lts {
                // the euler lane has no local-time-stepping variant in the
                // cli, so the global euler advance is the only path.
                advance2d_model_rk2(
                    &mut st,
                    &g,
                    ThermoModel::Perfect { gamma },
                    cfl,
                    true,
                    &bc,
                    1,
                    wall,
                )
                .expect("euler step")
            } else {
                advance2d_model_rk2(
                    &mut st,
                    &g,
                    ThermoModel::Perfect { gamma },
                    cfl,
                    true,
                    &bc,
                    1,
                    wall,
                )
                .expect("euler step")
            }
        } else if mode.starts_with("ltsmin") {
            // ablation: clamp every cell's increment to the field's
            // smallest, which turns the local scheme into the global one
            // while keeping the same viscous operator and body handling.
            let mu_cells: Vec<f64> = vec![1.716e-5; n];
            let kappa_cells: Vec<f64> = vec![1.4 / (0.4 * 0.72); n];
            let dts = nufor_core::model_local_dts(
                &st,
                &g,
                ThermoModel::Perfect { gamma },
                cfl,
                &mu_cells,
                &kappa_cells,
                wall,
            )
            .expect("dts");
            let dt_min = dts.iter().cloned().fold(f64::INFINITY, f64::min);
            let clamped: Vec<f64> = vec![dt_min; n];
            nufor_core::advance2d_model_capped_dts_for_test(
                &mut st,
                &g,
                ThermoModel::Perfect { gamma },
                cfl,
                true,
                &bc,
                &clamped,
                4,
                wall,
            )
            .expect("ltsmin")
        } else if mode.starts_with("ltsheun") {
            // the two-stage local scheme: heun with per-cell increments.
            nufor_core::advance2d_model_visc_lts_heun(
                &mut st,
                &g,
                ThermoModel::Perfect { gamma },
                cfl,
                true,
                &bc,
                1.716e-5,
                273.15,
                110.4,
                0.72,
                tw,
                4,
                wall,
            )
            .expect("ltsheun step")
        } else if lts {
            advance2d_model_visc_lts(
                &mut st,
                &g,
                ThermoModel::Perfect { gamma },
                cfl,
                true,
                &bc,
                1.716e-5,
                273.15,
                110.4,
                0.72,
                tw,
                4,
                wall,
            )
            .expect("lts step")
        } else {
            advance2d_model_visc_rk2(
                &mut st,
                &g,
                ThermoModel::Perfect { gamma },
                cfl,
                true,
                &bc,
                1.716e-5,
                273.15,
                110.4,
                0.72,
                tw,
                4,
                wall,
            )
            .expect("global step")
        };
        if with_body && !no_band {
            nufor_core::apply_solid_ref(
                &mut st,
                &g,
                &|x: f64, y: f64| poly.signed_distance(x, y),
                &|x: f64, y: f64| {
                    use nufor_core::SolidShape;
                    poly.normal(x, y)
                },
                gamma,
                Some((rho0, p0)),
                !slip_band,
            );
        }
        if !mode.contains("nosp") {
            sponge.relax(&mut st, &g, &sponge_target, dt);
        }
        let rmax = st.rho.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let rmin = st.rho.iter().cloned().fold(f64::INFINITY, f64::min);
        let arg = st
            .rho
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .map(|(k, _)| k)
            .unwrap_or(0);
        if rmax > worst.0 {
            worst = (rmax, arg);
        }
        if step % 10 == 0 || step <= 3 {
            println!(
                "step {:4} dt {:.4e} resid {:.4e} rho {:.6}..{:.6} ratio {:.4}",
                step,
                dt,
                resid,
                rmin,
                rmax,
                rmax / rho0
            );
        }
        if rmax > 1.8 * rho0 || rmin < 0.5 * rho0 || !rmax.is_finite() {
            let (i, j) = (worst.1 % g.nx, worst.1 / g.nx);
            println!(
                "BROKE at step {}: rho {:.6}..{:.6}; worst cell {} (i={} j={}) \
                 x={:.6e} y={:.6e} dx={:.6e} dy={:.6e}",
                step,
                rmin,
                rmax,
                worst.1,
                i,
                j,
                g.centers_x[worst.1],
                g.centers_y[worst.1],
                g.dxs[i],
                g.dys[j]
            );
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&a, &b| st.rho[b].partial_cmp(&st.rho[a]).unwrap());
            println!("worst 8 cells:");
            for &k in order.iter().take(8) {
                let (i, j) = (k % g.nx, k / g.nx);
                println!(
                    "  cell {k} i={i} j={j} rho={:.6} x={:.6e} y={:.6e} dx={:.6e} dy={:.6e}",
                    st.rho[k], g.centers_x[k], g.centers_y[k], g.dxs[i], g.dys[j]
                );
            }
            return;
        }
    }
    println!("no break in {steps} steps");
}

/// read a body polygon, one "x,y" pair per line, `#` comments allowed.
fn read_body(path: &str) -> Vec<(f64, f64)> {
    let text = std::fs::read_to_string(path).expect("body polygon");
    let mut verts = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        // a vertex may sit alone on its line or inside a bracketed list.
        let inner = t
            .trim_start_matches('[')
            .trim_end_matches(']')
            .trim_end_matches(',');
        let inner = inner.trim_start_matches('[').trim_end_matches(']');
        let mut it = inner.split(',');
        if let (Some(a), Some(b)) = (it.next(), it.next()) {
            let a = a.trim();
            let b = b.trim();
            if a.is_empty() || b.is_empty() {
                continue;
            }
            verts.push((a.parse().expect("x"), b.parse().expect("y")));
        }
    }
    assert!(!verts.is_empty(), "{path}: no vertices");
    verts
}
