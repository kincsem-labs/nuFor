//! cli-level parity for the in-loop settle detector on the engine-cycle
//! (axisymmetric combustion cut-cell) class.
//!
//! the detector watches one observable, the sonic station's mass flow,
//! judged against the window the case file names. its verdict must be a
//! pure function of the replicated full state: no collective feeds it
//! and no rank-local fragment does, so every rank holds identical
//! samples and reaches the same stop step under the induction contract
//! (cutcell_combustion_mpi.rs). this gate serves that contract on the
//! committed chamber-throat geometry (110x40, h2o2 li2004, mu=6e-5,
//! the #25 fixture) with the detector ON:
//!
//! - notice-free execution at np=2..4 with the windowed lane's marker,
//! - an identical reported stop step at every rank count,
//! - restart bytes BITWISE equal to the serial march's.
//!
//! the march here is capped short (the committed gate's own budget), so
//! the window mostly reports rather than fires; what the comparison
//! pins is the plumbing: the settle keys ride the case file through the
//! mpi lane without moving a single marched byte, and whatever verdict
//! the replicated state earns, every rank count earns the same one.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_nufor")
}

/// the openmpi runtime directory, when the loader cannot find it on its
/// own. distro packaging splits the mpicc runtime out of the default
/// search path.
fn mpi_lib_dir() -> Option<&'static str> {
    [
        "/usr/lib64/openmpi/lib",
        "/usr/lib/x86_64-linux-gnu/openmpi/lib",
        "/usr/lib/openmpi/lib",
    ]
    .into_iter()
    .find(|dir| {
        Path::new(dir).join("libmpi_mpifh.so.40").exists()
            || Path::new(dir).join("libmpi_mpifh.so").exists()
    })
}

/// the mpirun launcher, when mpi is installed on this machine.
fn mpirun() -> Option<&'static str> {
    [
        "/usr/lib64/openmpi/bin/mpirun",
        "/usr/bin/mpirun",
        "/usr/local/bin/mpirun",
    ]
    .into_iter()
    .find(|p| Path::new(p).exists())
}

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nufor_settle_parity_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn with_mpi_env(cmd: &mut Command) {
    if let Some(dir) = mpi_lib_dir() {
        let existing = std::env::var("LD_LIBRARY_PATH").unwrap_or_default();
        let joined = if existing.is_empty() {
            dir.to_string()
        } else {
            format!("{dir}:{existing}")
        };
        cmd.env("LD_LIBRARY_PATH", joined);
    }
}

/// the restart layout: the "NUF2" magic, then u64 cell count, nx, ny,
/// gamma, time and step, then the conserved planes as little-endian f64.
const RESTART_HEADER: usize = 52;

/// the engine-cycle case with the settle detector turned on: the
/// committed chamber-throat geometry and march, plus the [time] settle
/// keys. the warm-up excludes the first two steps, the window is six
/// samples, and the slope tolerance is the bracket's default of two
/// standard errors. the step cap ends the march as before; the far-off
/// final time keeps the stop decision on the cap (or the detector's
/// verdict) alone.
fn engine_settle_case() -> String {
    let mut s = String::new();
    s.push_str("schema_version = 1\n\n");
    s.push_str("[metadata]\nname = \"engine-settle-parity\"\n\n");
    s.push_str(
        "[physics]\nequations = \"euler_axi\"\ngamma = 1.2\ngas_constant = 527.2\n\
         wall_representation = \"cut\"\nmu = 6.0e-5\neos = \"combustion\"\ngas = \"h2o2\"\n\
         chemistry = \"on\"\n\nwall_temperature = 400.0\nwall_emissivity = 0.9\n",
    );
    s.push_str(
        "[physics.injection]\nH2 = 0.01583304\nO2 = 0.07194470\nH2O = 0.77605355\n\
         OH = 0.11605824\nH = 0.00232724\nO = 0.01719592\nHO2 = 0.00049223\n\
         H2O2 = 0.00009298\n\n",
    );
    s.push_str(
        "[mesh]\nnx = 110\nny = 40\nx0 = 0.0\nx1 = 0.165\ny0 = 0.0\ny1 = 0.1\n\
         source = \"uniform\"\n\n",
    );
    s.push_str("[initial_condition]\ntype = \"quasi1d\"\np0 = 7.0e6\nt0 = 3676.53\n\n");
    s.push_str(
        "[boundaries]\nleft = \"reservoir_inflow\"\nright = \"subsonic_outflow\"\n\
         bottom = \"slip_wall\"\ntop = \"slip_wall\"\ninjector_area = 7.014600e-04\n\n\
         [boundaries.outflow_state]\np = 542900.0\n\n\
         [boundaries.inflow_state]\nrho = 6.191099\nu = 0.0\nv = 0.0\np = 12000000.0\n\n",
    );
    s.push_str(
        "[numerics]\nflux = \"hllc\"\nreconstruction = \"muscl\"\ncfl = 0.3\nthreads = 4\n\n",
    );
    // the settle keys ride the [time] section like any other; the cap
    // and the far-off final time keep the schedule comparison honest.
    s.push_str(
        "[time]\nfinal_time = 1.0e30\nmax_steps = 12\nrestart_out = \"restart.nuf2\"\n\
         settle_enabled = true\nsettle_warmup_steps = 2\nsettle_window = 6\n\
         settle_slope_tolerance = 2.0\nsettle_decision = true\n\n",
    );
    s.push_str("[output]\ninterval_steps = 1000\nformats = [\"vtk\"]\nfields = [\"rho\"]\n\n");
    s.push_str(CHAMBER_BODY);
    s
}
const CHAMBER_BODY: &str = "\
[body]
type = \"polygon\"
verts = [[0.000750, 0.099995], [0.002250, 0.099956], [0.003750, 0.099878], [0.005250, 0.099760], [0.006750, 0.099604], [0.008250, 0.099409], [0.009750, 0.099175], [0.011250, 0.098903], [0.012750, 0.098593], [0.014250, 0.098245], [0.015750, 0.097860], [0.017250, 0.097437], [0.018750, 0.096978], [0.020250, 0.096483], [0.021750, 0.095952], [0.023250, 0.095385], [0.024750, 0.094785], [0.026250, 0.094150], [0.027750, 0.093482], [0.029250, 0.092781], [0.030750, 0.092047], [0.032250, 0.091283], [0.033750, 0.090488], [0.035250, 0.089663], [0.036750, 0.088810], [0.038250, 0.087928], [0.039750, 0.087019], [0.041250, 0.086083], [0.042750, 0.085122], [0.044250, 0.084137], [0.045750, 0.083128], [0.047250, 0.082096], [0.048750, 0.081043], [0.050250, 0.079970], [0.051750, 0.078877], [0.053250, 0.077766], [0.054750, 0.076637], [0.056250, 0.075493], [0.057750, 0.074333], [0.059250, 0.073160], [0.060750, 0.071973], [0.062250, 0.070776], [0.063750, 0.069568], [0.065250, 0.068351], [0.066750, 0.067126], [0.068250, 0.065894], [0.069750, 0.064656], [0.071250, 0.063415], [0.072750, 0.062170], [0.074250, 0.060924], [0.075750, 0.059676], [0.077250, 0.058430], [0.078750, 0.057185], [0.080250, 0.055944], [0.081750, 0.054706], [0.083250, 0.053474], [0.084750, 0.052249], [0.086250, 0.051032], [0.087750, 0.049824], [0.089250, 0.048627], [0.090750, 0.047440], [0.092250, 0.046267], [0.093750, 0.045107], [0.095250, 0.043963], [0.096750, 0.042834], [0.098250, 0.041723], [0.099750, 0.040630], [0.101250, 0.039557], [0.102750, 0.038504], [0.104250, 0.037472], [0.105750, 0.036463], [0.107250, 0.035478], [0.108750, 0.034517], [0.110250, 0.033581], [0.111750, 0.032672], [0.113250, 0.031790], [0.114750, 0.030937], [0.116250, 0.030112], [0.117750, 0.029317], [0.119250, 0.028553], [0.120750, 0.027819], [0.122250, 0.027118], [0.123750, 0.026450], [0.125250, 0.025815], [0.126750, 0.025215], [0.128250, 0.024648], [0.129750, 0.024117], [0.131250, 0.023622], [0.132750, 0.023163], [0.134250, 0.022740], [0.135750, 0.022355], [0.137250, 0.022007], [0.138750, 0.021697], [0.140250, 0.021425], [0.141750, 0.021191], [0.143250, 0.020996], [0.144750, 0.020840], [0.146250, 0.020722], [0.147750, 0.020644], [0.149250, 0.020605], [0.150750, 0.021259], [0.152250, 0.022561], [0.153750, 0.023815], [0.155250, 0.024989], [0.156750, 0.026055], [0.158250, 0.026987], [0.159750, 0.027762], [0.161250, 0.028361], [0.162750, 0.028768], [0.164250, 0.028974], [0.165000, 0.100000], [0.000000, 0.100000]]
";
struct Run {
    stdout: String,
    stderr: String,
    restart: Vec<u8>,
}

/// run the case once, serial or under mpirun, and read the restart bytes.
fn run_once(dir: &Path, np: Option<usize>) -> Run {
    let mut cmd = if let Some(np) = np {
        let launcher = mpirun().expect("mpirun not found");
        let mut c = Command::new(launcher);
        c.args(["--allow-run-as-root", "--oversubscribe"])
            .args(["-np", &np.to_string()]);
        c.arg(bin()).arg("run");
        c
    } else {
        let mut c = Command::new(bin());
        c.arg("run");
        c
    };
    cmd.current_dir(dir).arg("case.toml");
    with_mpi_env(&mut cmd);
    let out: Output = cmd.output().unwrap();
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "np={np:?} run failed with {:?}\n{stdout}\n{stderr}",
        out.status.code()
    );
    let restart = std::fs::read(dir.join("restart.nuf2")).expect("restart read");
    Run {
        stdout,
        stderr,
        restart,
    }
}

/// the density plane of a restart file, for the liveness check.
fn density_plane(bytes: &[u8]) -> Option<Vec<f64>> {
    if bytes.len() < RESTART_HEADER || &bytes[0..4] != b"NUF2" {
        return None;
    }
    let n = u64::from_le_bytes(bytes[4..12].try_into().ok()?) as usize;
    if bytes.len() < RESTART_HEADER + n * 8 {
        return None;
    }
    let mut plane = Vec::with_capacity(n);
    for i in 0..n {
        let s = RESTART_HEADER + i * 8;
        plane.push(f64::from_le_bytes(bytes[s..s + 8].try_into().ok()?));
    }
    Some(plane)
}

/// compare two restarts and report the first place they differ.
fn assert_same(a: &[u8], b: &[u8], np: usize) {
    if a == b {
        return;
    }
    let first = a
        .iter()
        .zip(b.iter())
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()));
    let va = f64::from_le_bytes(a[first..first + 8].try_into().unwrap());
    let vb = f64::from_le_bytes(b[first..first + 8].try_into().unwrap());
    panic!(
        "serial and np={np} disagree: first differing byte at offset {first}, \
         values {va:e} vs {vb:e}. the settle detector moved marched bytes with \
         the rank split.",
    );
}

/// the step count the run's summary reports.
fn reported_steps(stdout: &str) -> Option<usize> {
    stdout
        .lines()
        .find_map(|l| l.strip_prefix("steps: "))
        .and_then(|v| v.trim().parse().ok())
}

/// the detector's verdict line the run's summary reports.
fn settle_line(stdout: &str) -> Option<String> {
    stdout
        .lines()
        .find(|l| l.starts_with("settle:"))
        .map(|l| l.to_string())
}

#[test]
fn engine_settle_on_reports_one_verdict_and_reproduces_the_serial_bytes() {
    let case = engine_settle_case();
    let dir = tmpdir("settle");
    std::fs::write(dir.join("case.toml"), &case).unwrap();

    let serial = run_once(&dir, None);
    // liveness: the serial reference must have marched, or an unchanged
    // field would pass the parity below trivially.
    let rho = density_plane(&serial.restart).expect("restart layout");
    let seed = rho[0];
    let moved = rho.iter().filter(|v| (**v - seed).abs() > 1.0e-9).count();
    assert!(moved > 0, "the serial reference did not march");

    // the detector ran and said something exactly once: the summary's
    // verdict line, qualified or not.
    assert_eq!(
        serial.stdout.matches("settle:").count(),
        1,
        "the serial run must report the settle verdict exactly once (stdout:\n{})",
        serial.stdout
    );
    let settle_summary = settle_line(&serial.stdout).expect("settle verdict line");
    let steps = reported_steps(&serial.stdout).expect("reported step count");
    assert!(steps <= 12, "the march exceeded its cap: {steps}");

    for np in 2..=4usize {
        let r = run_once(&dir, Some(np));
        let log = format!("{}{}", r.stdout, r.stderr);
        let notices = log
            .matches("falling back to the serial rank-0 march")
            .count();
        assert_eq!(
            notices, 0,
            "np={np}: the served engine class fell back anyway; the windowed \
             lane must carry it notice-free (stdout: {}\nstderr: {})",
            r.stdout, r.stderr
        );
        assert!(
            r.stdout.contains("axisymmetric-mpi-cut"),
            "np={np} ran without the windowed lane's marker; the run must \
             claim the coverage it gave (stdout: {})",
            r.stdout
        );
        // one verdict line per run, from rank 0 alone, carrying the same
        // verdict the serial march earned: the replicated state judges
        // identically at every rank count.
        assert_eq!(
            r.stdout.matches("settle:").count(),
            1,
            "np={np}: the settle verdict must be reported exactly once (stdout:\n{})",
            r.stdout
        );
        assert_eq!(
            settle_line(&r.stdout).as_deref(),
            Some(settle_summary.as_str()),
            "np={np}: the verdict differs from the serial one; the detector \
             must be a pure function of the replicated state"
        );
        // the stop step is identical at every rank count.
        let np_steps = reported_steps(&r.stdout).expect("reported step count");
        assert_eq!(
            np_steps, steps,
            "np={np} stopped at a different step than the serial march"
        );
        assert_same(&serial.restart, &r.restart, np);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
