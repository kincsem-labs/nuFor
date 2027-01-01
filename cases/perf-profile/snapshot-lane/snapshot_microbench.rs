// isolated micro-benchmark for the Convergence2d::snapshot per-chunk copy.
//
// it measures the two storage strategies at the real np=8 body-case plane
// size (320*176 = 56320 cells, four f64 planes) over the 547 chunks of the
// body march:
//
//   clone   - the pre-change behavior: `self.before = Some(state.clone())`
//             per chunk, which allocates four fresh vectors and faults their
//             pages in, then drops the previous four.
//   persist - the changed behavior: copy the same bytes into the planes the
//             previous snapshot already allocated (copy_from_slice), so the
//             buffers stay resident across chunks.
//
// it reports wall time and minor page faults (/proc/self/stat field 10). the
// page-fault count is the point: the clone's cost is dominated by first-touch
// faulting of the freshly allocated planes (kernel side), which the
// task-clock:u profiling harness does not sample. the persistent copy keeps
// the same memcpy but pays no allocation and no first-touch faults.
//
// build and run (standalone, not part of the workspace):
//   rustc -O snapshot_microbench.rs -o snapshot_microbench && ./snapshot_microbench
//
// measured on the 4-core box, three runs (receipt microbench-output.txt):
//   clone   : 0.23-0.32 s, 112303 minor page faults
//   persist : 0.03 s,      0 minor page faults

use std::time::Instant;

const N: usize = 56320; // 320 * 176, the body-case cell count
const ITERS: usize = 547; // chunks in the body march

fn minflt() -> u64 {
    // /proc/self/stat field 10 = minor faults
    let s = std::fs::read_to_string("/proc/self/stat").unwrap();
    let f: Vec<&str> = s.split_whitespace().collect();
    f[9].parse().unwrap()
}

#[derive(Clone)]
struct St {
    rho: Vec<f64>,
    mx: Vec<f64>,
    my: Vec<f64>,
    e: Vec<f64>,
}

fn make() -> St {
    St {
        rho: vec![0.01; N],
        mx: vec![0.1; N],
        my: vec![0.0; N],
        e: vec![1e5; N],
    }
}

fn main() {
    let src = make();

    // (a) clone into a fresh Option every chunk (the pre-change behavior).
    // warm the allocator and touch the pages once, then time the loop.
    let mut sink = Some(src.clone());
    let f0 = minflt();
    let t0 = Instant::now();
    for _ in 0..ITERS {
        sink = Some(src.clone()); // drop the old four, allocate four fresh
    }
    let dt_clone = t0.elapsed().as_secs_f64();
    let f1 = minflt();
    std::hint::black_box(sink.as_ref().unwrap());

    // (b) persistent buffer, copy_from_slice (the changed behavior).
    let mut buf = make();
    let f2 = minflt();
    let t1 = Instant::now();
    for _ in 0..ITERS {
        buf.rho.copy_from_slice(&src.rho);
        buf.mx.copy_from_slice(&src.mx);
        buf.my.copy_from_slice(&src.my);
        buf.e.copy_from_slice(&src.e);
    }
    let dt_copy = t1.elapsed().as_secs_f64();
    let f3 = minflt();
    std::hint::black_box(&buf);

    println!("clone   : {:.4}s  minflt={}", dt_clone, f1 - f0);
    println!("persist : {:.4}s  minflt={}", dt_copy, f3 - f2);
    println!(
        "delta   : clone-persist = {:.4}s, minflt delta = {}",
        dt_clone - dt_copy,
        (f1 - f0) as i64 - (f3 - f2) as i64
    );
}