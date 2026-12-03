//! Sample a prepared grouped state repeatedly and export ordered shots outside the timer.
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use std::{env, fs, io::Write, time::Instant};

#[cfg(feature = "meter")]
#[path = "../gate-dominance/src/heap.rs"]
mod heap;
#[cfg(feature = "meter")]
fn memory_budget() -> usize {
    5_000_000_000
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let batches: usize = args[2].parse().unwrap();
    let verify_wide = args.get(4).is_some_and(|s| s == "verify-wide");
    let mut circuit = Circuit::new(22);
    for line in fs::read_to_string(&args[1]).unwrap().lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let step: usize = fields[0].parse().unwrap();
        if circuit.steps.len() == step {
            circuit.steps.push(Vec::new());
        }
        let q = fields[2].parse().unwrap();
        let op = match fields[1] {
            "RX" | "RY" => Operation::new(
                if fields[1] == "RX" {
                    Gate::Rx
                } else {
                    Gate::Ry
                },
                vec![q],
                vec![fields[3].parse().unwrap()],
            ),
            "CX" => Operation::new(Gate::CX, vec![q, fields[3].parse().unwrap()], vec![]),
            _ => panic!("unexpected fixture gate"),
        };
        circuit.steps[step].push(op);
    }
    assert_eq!(circuit.steps.len(), 16);
    let start = Instant::now();
    let CompactState::Grouped(state) = circuit.run_compact_prefix(16).unwrap() else {
        panic!("expected grouped selection")
    };
    let evolution_ns = start.elapsed().as_nanos();
    let mut evidence = Vec::with_capacity(256 * batches * 16);
    let mut times = Vec::with_capacity(batches);
    #[cfg(feature = "meter")]
    let before_sampling = heap::start();
    for i in 0..batches {
        let seed = 42 + i as u64;
        let start = Instant::now();
        let shots = state.sample(256, seed);
        times.push(start.elapsed().as_nanos());
        assert_eq!(shots.len(), 256);
        if verify_wide {
            assert_eq!(
                state.sample_wide(256, seed),
                shots
                    .iter()
                    .copied()
                    .map(BasisIndex::from)
                    .collect::<Vec<_>>()
            );
        }
        for shot in shots {
            evidence.extend_from_slice(&shot.to_le_bytes());
        }
    }
    #[cfg(feature = "meter")]
    let memory = {
        let peak = heap::peak();
        (
            heap::start() as i64 - before_sampling as i64,
            peak - before_sampling,
        )
    };
    #[cfg(not(feature = "meter"))]
    let memory = (0, 0);
    fs::File::create(&args[3])
        .unwrap()
        .write_all(&evidence)
        .unwrap();
    println!("{evolution_ns} {} {}", memory.0, memory.1);
    for ns in times {
        println!("{ns}");
    }
}
