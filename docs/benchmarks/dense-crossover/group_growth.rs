// Unbounded grouped evolution with different join shapes.
#[allow(dead_code)]
#[path = "rejoin_capacity.rs"]
mod rejoin;
#[allow(dead_code)]
#[path = "tensor_order.rs"]
mod tensor;
#[allow(dead_code)]
mod random {
    include!("real_runs.rs");
    pub use controls::make;
}
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};
fn prep(c: &mut Circuit, q: u32) {
    c.steps.push(vec![Operation::new(
        if q % 3 == 1 { Gate::Rx } else { Gate::Ry },
        vec![q],
        vec![0.32 + q as f32 * 0.061],
    )]);
}
fn cx(c: &mut Circuit, a: u32, b: u32) {
    c.steps
        .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
}
fn chain(c: &mut Circuit, start: u32, w: u32) {
    for q in start..start + w {
        prep(c, q);
        if q > start {
            cx(c, q - 1, q)
        }
    }
}
fn fixture(n: u32, f: &str) -> Circuit {
    let mut c = Circuit::new(n as usize);
    match f {
        "independent" => {
            c = Circuit::new(2 * n as usize);
            chain(&mut c, 0, n);
            chain(&mut c, n, n);
        }
        "return" => {
            chain(&mut c, 0, n - 1);
            for _ in 0..8 {
                cx(&mut c, 0, n - 1);
            }
        }
        "chain" => chain(&mut c, 0, n),
        "pairs" => {
            for q in (0..n).step_by(2) {
                chain(&mut c, q, 2);
                if q > 0 {
                    cx(&mut c, q - 1, q);
                }
            }
        }
        "triple" => {
            chain(&mut c, 0, 2);
            for q in (2..n).step_by(2) {
                prep(&mut c, q);
                prep(&mut c, q + 1);
                c.steps.push(vec![Operation::new(
                    Gate::CCNOT,
                    vec![q, q + 1, q - 1],
                    vec![],
                )]);
            }
        }
        "balanced" => {
            chain(&mut c, 0, n / 2);
            chain(&mut c, n / 2, n - n / 2);
            cx(&mut c, 0, n - 1)
        }
        "split" => return rejoin::fixture(n, "zero", 8),
        "three" => return rejoin::fixture(n, "three", 8),
        "offset" => return tensor::fixture(n, 1),
        "real" | "mixed" => return random::make(n, 311, f),
        _ => panic!("unknown case"),
    }
    c
}
fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[1].parse().unwrap();
    let c = fixture(n, &args[2]);
    let start = Instant::now();
    let s = c.run_grouped_prefix(c.steps.len()).unwrap();
    let ms = start.elapsed().as_secs_f64() * 1000.;
    let mut r = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: getrusage initializes the output on success.
    let rss = unsafe {
        assert_eq!(libc::getrusage(libc::RUSAGE_SELF, r.as_mut_ptr()), 0);
        r.assume_init().ru_maxrss as f64
    };
    println!(
        "{},{},{}",
        ms,
        rss / if cfg!(target_os = "macos") {
            1048576.
        } else {
            1024.
        },
        s.largest_group_size()
    );
    if let Some(path) = args.get(3) {
        let mut out = BufWriter::new(File::create(path).unwrap());
        for i in 0..1u128 << n {
            let z = s.amplitude(i).unwrap();
            out.write_all(&z.re.to_le_bytes()).unwrap();
            out.write_all(&z.im.to_le_bytes()).unwrap();
        }
        if args[2] == "independent" {
            // Sweep the second group and a diagonal across both groups.
            for i in 0..1u128 << n {
                for idx in [i << n, (i << n) | i] {
                    let z = s.amplitude(idx).unwrap();
                    out.write_all(&z.re.to_le_bytes()).unwrap();
                    out.write_all(&z.im.to_le_bytes()).unwrap();
                }
            }
        }
        for seed in [42, 159, 1027] {
            writeln!(out, "{:?}", s.sample_wide(256, seed)).unwrap();
        }
    }
}
