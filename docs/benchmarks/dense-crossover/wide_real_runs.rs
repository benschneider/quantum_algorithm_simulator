#[allow(dead_code)]
mod cases {
    include!("real_runs.rs");
    pub use controls::make;
}
use quantsim_core::types::{Gate, Operation};
use std::{
    env,
    fs::File,
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};
fn rss() -> f64 {
    let mut info = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: initialized by getrusage on successful return.
    let bytes = unsafe {
        assert_eq!(libc::getrusage(libc::RUSAGE_SELF, info.as_mut_ptr()), 0);
        info.assume_init().ru_maxrss as f64
    };
    bytes
        / if cfg!(target_os = "macos") {
            1048576.
        } else {
            1024.
        }
}
fn main() {
    let args: Vec<_> = env::args().collect();
    let n: u32 = args[1].parse().unwrap();
    let family = &args[2];
    let seed = args[3].parse().unwrap();
    let count: usize = args[4].parse().unwrap();
    let mut circuit = cases::make(n, seed, family);
    if let Some(k) = family.strip_prefix("tail") {
        circuit
            .steps
            .truncate((2 * n - 1) as usize + k.parse::<usize>().unwrap());
    }
    if family == "negative" {
        let i = (2 * n + 75) as usize;
        circuit.steps[i] = vec![Operation::new(Gate::Ry, vec![n - 1], vec![-4.25])];
    }
    let mut last = None;
    let mut times = Vec::new();
    for i in 0..=count {
        drop(last.take());
        let start = Instant::now();
        last = Some(black_box(
            circuit.run_grouped_prefix(circuit.steps.len()).unwrap(),
        ));
        let t = start.elapsed().as_secs_f64() * 1000.;
        if i > 0 || count == 0 {
            times.push(t)
        }
    }
    let state = last.unwrap();
    println!(
        "{},{},{}",
        times.iter().sum::<f64>() / times.len() as f64,
        rss(),
        state.largest_group_size()
    );
    if let Some(file) = args.get(5) {
        let mut out = BufWriter::new(File::create(file).unwrap());
        for i in 0..1u128 << n {
            let z = state.amplitude(i).unwrap();
            out.write_all(&z.re.to_le_bytes()).unwrap();
            out.write_all(&z.im.to_le_bytes()).unwrap();
        }
        for seed in [42, 159, 1027] {
            writeln!(out, "{:?}", state.sample_wide(256, seed)).unwrap();
        }
    }
}
