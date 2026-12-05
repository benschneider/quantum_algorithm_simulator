//! Replay independent frames through the same bounded queue with or without layout reuse.
include!("../dense-crossover/batch_usage.rs");
use quantsim_core::{
    circuit::{evaluate_batch, Circuit},
    ry_preparation::RyPreparation,
    types::Param,
    BasisIndex,
};
use std::{hint::black_box, num::NonZeroUsize, time::Instant};
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let path = &args[1];
    let width: usize = args[2].parse().unwrap();
    let cap: NonZeroUsize = args[3].parse().unwrap();
    let reuse = args[4] == "reuse";
    let full = args[5] == "full";
    let count: usize = args[6].parse().unwrap();
    let size = 1 << width;
    let angles: Vec<f64> = std::fs::read(path)
        .unwrap()
        .chunks_exact(8)
        .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
        .collect();
    assert_eq!(angles.len() % (size - 1), 0);
    let frames: Vec<_> = angles.chunks_exact(size - 1).collect();
    let addresses: Vec<_> = (0..size).map(BasisIndex::from).collect();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .unwrap();
    let empty = Circuit::new(1);
    let jobs = vec![&empty; frames.len()];
    let batch = |export: bool| {
        pool.install(|| {
            let read = |_: usize, c: &Circuit| {
                let mut out = Vec::new();
                if full {
                    let result = c.amplitudes_prefix(c.steps.len(), &addresses).unwrap();
                    if export {
                        for z in result.amplitudes() {
                            out.extend_from_slice(&z.re.to_le_bytes());
                            out.extend_from_slice(&z.im.to_le_bytes());
                        }
                    }
                    black_box(result);
                } else if export {
                    for op in c.steps.iter().flatten() {
                        if let [Param::Scalar(a)] = &op.params[..] {
                            out.extend_from_slice(&a.to_le_bytes());
                        }
                    }
                } else {
                    black_box(c);
                }
                out
            };
            if reuse {
                RyPreparation::evaluate_batch(&frames, cap, read)
            } else {
                evaluate_batch(&jobs, cap, |i, _| {
                    RyPreparation::new(frames[i]).map(|p| read(i, p.circuit()))
                })
            }
        })
    };
    let run = || {
        assert!(batch(false).into_iter().all(|v| v.is_ok()));
    };
    let count = count.max(1);
    run();
    let cpu = cpu_time();
    let start = Instant::now();
    for _ in 0..count {
        run();
    }
    let ms = start.elapsed().as_secs_f64() * 1000. / count as f64;
    println!(
        "{ms},{},{}",
        rss(),
        (cpu_time() - cpu) * 1000. / count as f64
    );
    if let Some(path) = args.get(7) {
        use std::io::Write;
        let mut out = std::fs::File::create(path).unwrap();
        for result in batch(true) {
            out.write_all(&result.unwrap()).unwrap();
        }
    }
}
