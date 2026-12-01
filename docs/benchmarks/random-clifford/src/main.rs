use quantsim_core::{
    circuit::{Circuit, RunOptions},
    core::compact::CompactState,
    types::{Gate, Operation},
};
use std::{env, fs, time::Instant};
fn main() {
    let args: Vec<_> = env::args().collect();
    let n: usize = args[3].parse().unwrap();
    let mut c = Circuit::new(n);
    let mut layer = vec![];
    for line in fs::read_to_string(&args[2]).unwrap().lines() {
        let mut parts = line.split_whitespace();
        let op = parts.next().unwrap();
        if op == "TICK" {
            c.steps.push(std::mem::take(&mut layer));
            continue;
        }
        let (id, k) = match op {
            "H" => (Gate::H, 1),
            "S" => (Gate::SqrtZ, 1),
            "CX" => (Gate::CX, 2),
            _ => unreachable!(),
        };
        let wires: Vec<u32> = parts.map(|s| s.parse().unwrap()).collect();
        layer.extend(
            wires
                .chunks_exact(k)
                .map(|qs| Operation::new(id.clone(), qs.to_vec(), vec![])),
        );
    }
    let probes: Vec<_> = (0..8).map(|i| i * (n - 1) / 7).collect();
    let t = Instant::now();
    let z: Vec<f64> = if args[1] == "qs-auto" {
        let CompactState::Stabilizer(s) = c.run_compact_prefix(c.steps.len()).unwrap() else {
            panic!("expected tableau")
        };
        probes
            .iter()
            .map(|&q| 1. - 2. * f64::from(s.probability_one(q).unwrap()))
            .collect()
    } else {
        let r = c.run(&RunOptions {
            shots: None,
            rng_seed: None,
            snapshot_state_per_step: false,
        });
        assert!(r.diagnostics.is_empty());
        probes
            .iter()
            .map(|q| {
                r.final_probabilities
                    .iter()
                    .enumerate()
                    .map(|(i, p)| {
                        if i >> q & 1 == 0 {
                            *p as f64
                        } else {
                            -(*p as f64)
                        }
                    })
                    .sum()
            })
            .collect()
    };
    println!("{} {:?}", t.elapsed().as_secs_f64(), z);
}
