//! Fixed and uneven batches through the public automatic prefix solver.
#[allow(dead_code)]
mod cases {
    include!("real_runs.rs");
    pub use controls::make;
}
include!("batch_usage.rs");
use quantsim_core::{
    circuit::{evaluate_batch, Circuit},
    core::compact::CompactState,
    types::{Gate, Operation},
};
use std::{hint::black_box, io::Write, num::NonZeroUsize, time::Instant};
fn jobs(name: &str) -> Vec<Circuit> {
    let seeds = [53, 197, 311, 997, 13, 61, 73, 109];
    let mut specs = match name {
        "mixed16" => vec![(16, "mixed"); 8],
        "mixed18" => vec![(18, "mixed"); 8],
        "matrix18" => vec![(18, "matrix"); 8],
        "real18" => vec![(18, "real"); 8],
        "uneven" | "reverse" => vec![
            (18, "matrix"),
            (8, "product"),
            (17, "mixed"),
            (9, "bell"),
            (16, "real"),
            (18, "mixed"),
            (13, "matrix"),
            (15, "real"),
        ],
        _ => panic!(),
    };
    let mut circuits: Vec<_> = specs
        .drain(..)
        .zip(seeds)
        .map(|((n, f), seed)| match f {
            "bell" => {
                let mut c = Circuit::new(n as usize);
                c.steps = vec![
                    vec![Operation::new(Gate::H, vec![0], vec![])],
                    vec![Operation::new(Gate::CX, vec![0, 1], vec![])],
                ];
                c
            }
            "product" => {
                let mut c = Circuit::new(n as usize);
                c.steps = vec![vec![Operation::new(Gate::Ry, vec![1], vec![0.42])]];
                c
            }
            _ => cases::make(n, seed, f),
        })
        .collect();
    if name == "reverse" {
        circuits.reverse();
    }
    circuits
}

fn read(c: &Circuit, full: bool) -> Vec<u8> {
    let (method, state) = c.run_compact_prefix_with_method(c.steps.len()).unwrap();
    let mut out = Vec::new();
    let len = 1u128 << c.num_qubits;
    let count = if full { len } else { 32 };
    macro_rules! emit {
        ($route:literal,$amp:expr,$s:expr) => {{
            writeln!(&mut out, "{} {:?} {}", c.num_qubits, method, $route).unwrap();
            for i in 0..count {
                let z = ($amp)(if full { i } else { i * (len - 1) / 31 }).unwrap();
                out.extend_from_slice(&z.re.to_le_bytes());
                out.extend_from_slice(&z.im.to_le_bytes());
            }
            for seed in if full {
                &[42, 159, 1027][..]
            } else {
                &[42][..]
            } {
                writeln!(
                    &mut out,
                    "{:?}",
                    $s.sample_wide(if full { 256 } else { 32 }, *seed)
                )
                .unwrap();
            }
        }};
    }
    match &state {
        CompactState::Stabilizer(s) => {
            let v = s.amplitude_view();
            emit!("Stabilizer", |i| v.amplitude(i), s);
        }
        CompactState::Product(s) => emit!("Product", |i| s.amplitude(i), s),
        CompactState::Grouped(s) => emit!("Grouped", |i| s.amplitude(i), s),
        CompactState::PairedSite(s) => {
            emit!("PairedSite", |i: u128| s.amplitude_wide(&i.into()), s)
        }
        CompactState::CliffordDiagonal(s) => {
            emit!("CliffordDiagonal", |i: u128| s.amplitude_wide(&i.into()), s)
        }
    }
    out
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let cs = jobs(&args[1]);
    let jobs: Vec<_> = cs.iter().collect();
    let policy = &args[2];
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(if policy == "serial" { 1 } else { 8 })
        .build()
        .unwrap();
    let count: usize = args[3].parse().unwrap();
    let run = |full| {
        pool.install(|| {
            if policy == "serial" || policy == "direct" {
                jobs.iter().map(|c| read(c, full)).collect::<Vec<_>>()
            } else if policy == "wave4" {
                use rayon::prelude::*;
                jobs.chunks(4)
                    .flat_map(|v| v.par_iter().map(|c| read(c, full)).collect::<Vec<_>>())
                    .collect()
            } else {
                evaluate_batch(
                    &jobs,
                    NonZeroUsize::new(policy.parse().unwrap()).unwrap(),
                    |_, c| read(c, full),
                )
            }
        })
    };
    let outputs = run(false);
    let routes = outputs
        .iter()
        .map(|r| std::str::from_utf8(r.split(|&x| x == b'\n').next().unwrap()).unwrap())
        .collect::<Vec<_>>()
        .join("|");
    let cpu = cpu_time();
    let start = Instant::now();
    for _ in 0..count {
        black_box(run(false));
    }
    let ms = start.elapsed().as_secs_f64() * 1000. / count.max(1) as f64;
    println!(
        "{ms},{},{},{}",
        rss(),
        (cpu_time() - cpu) * 1000. / count.max(1) as f64,
        routes
    );
    if let Some(file) = args.get(4) {
        let mut out = std::fs::File::create(file).unwrap();
        for result in outputs.into_iter().chain(run(true)) {
            out.write_all(&(result.len() as u64).to_le_bytes()).unwrap();
            out.write_all(&result).unwrap();
        }
    }
}
