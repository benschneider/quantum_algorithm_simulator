#[allow(dead_code)]
mod cases {
    include!("real_runs.rs");
    pub use controls::make;
}
use quantsim_core::circuit::Circuit;
use rayon::prelude::*;
use std::sync::{mpsc, Arc};
use std::{
    env,
    fs::File,
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};

include!("batch_usage.rs");

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: u32 = args[1].parse().unwrap();
    let family = &args[2];
    let (lanes, threads) = match args[3].as_str() {
        "serial" => (1, 1),
        "1x8" => (1, 8),
        "2x4" => (2, 4),
        "4x2" => (4, 2),
        "2x1" => (2, 1),
        "4x1" => (4, 1),
        "8x1" => (8, 1),
        "shared" => (0, 8),
        _ => panic!("unknown policy"),
    };
    let count: usize = args[4].parse().unwrap();
    let pools: Vec<_> = (0..lanes.max(1))
        .map(|_| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
        })
        .collect();
    let jobs =
        Arc::new([53, 197, 311, 997, 13, 61, 73, 109].map(|seed| cases::make(n, seed, family)));
    let run = |c: &Circuit| c.run_grouped_prefix(c.steps.len()).unwrap();
    let batch = || {
        if lanes == 0 {
            pools[0].install(|| jobs.par_iter().map(run).collect::<Vec<_>>())
        } else {
            let (tx, rx) = mpsc::channel();
            for (i, pool) in pools.iter().enumerate() {
                let jobs = Arc::clone(&jobs);
                let tx = tx.clone();
                pool.spawn(move || {
                    for idx in (i..jobs.len()).step_by(lanes) {
                        tx.send((idx, run(&jobs[idx]))).unwrap();
                    }
                });
            }
            drop(tx);
            let mut v: Vec<_> = rx.into_iter().collect();
            assert_eq!(v.len(), jobs.len());
            v.sort_unstable_by_key(|(i, _)| *i);
            v.into_iter().map(|(_, s)| s).collect()
        }
    };
    let mut time = 0.;
    let mut cpu = 0.;
    let mut states = batch();
    for _ in 0..count {
        drop(states);
        let cpu_start = cpu_time();
        let start = Instant::now();
        states = black_box(batch());
        time += start.elapsed().as_secs_f64();
        cpu += cpu_time() - cpu_start;
    }
    let scale = 1000. / count.max(1) as f64;
    println!("{},{},{}", time * scale, rss(), cpu * scale);
    if let Some(file) = args.get(5) {
        let mut out = BufWriter::new(File::create(file).unwrap());
        for state in states {
            for i in 0..1u128 << n {
                let z = state.amplitude(i).unwrap();
                out.write_all(&z.re.to_le_bytes()).unwrap();
                out.write_all(&z.im.to_le_bytes()).unwrap();
            }
            for seed in [42, 159, 1027] {
                writeln!(out, "{:?}", state.sample_wide(256, seed)).unwrap();
            }
        }
        out.flush().unwrap();
    }
}
