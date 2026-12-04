//! Guarded public sampling, preserving the complete ordered physical bit strings.
#[allow(dead_code)]
#[path = "../../mixed-boundary/fixture.rs"]
mod fixture;
#[allow(dead_code)]
#[path = "../../gate-dominance/src/heap.rs"]
mod heap;

use quantsim_core::core::compact::CompactState;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{env, fs, time::Instant};

fn memory_budget() -> usize {
    256 * 1024 * 1024
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[1].parse().unwrap();
    let circuit = fixture::circuit(n, &args[2]);
    let seed: u64 = args[3].parse().unwrap();
    let start = Instant::now();
    let state = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
    let mut physical = Vec::new();
    let (route, shots) = match state {
        CompactState::Grouped(s) => {
            physical.extend_from_slice(s.group_wires(0).unwrap());
            ("Grouped", s.sample_wide(128, seed))
        }
        CompactState::CliffordDiagonal(s) => ("CliffordDiagonal", s.sample_wide(128, seed)),
        CompactState::Stabilizer(s) => ("Stabilizer", s.sample_wide(128, seed)),
        CompactState::Product(s) => ("Product", s.sample_wide(128, seed)),
        CompactState::PairedSite(s) => ("PairedSite", s.sample_wide(128, seed)),
    };
    let elapsed = start.elapsed().as_secs_f64() * 1000.;
    let mut rng = StdRng::seed_from_u64(seed);
    // Reproduce the native draws, independent of the reference probabilities.
    let mut local_rng = StdRng::seed_from_u64(seed ^ 0xf436_9ce5_cc31_b2a9);
    let records: Vec<_> = shots
        .iter()
        .map(|s| format!("{s} {} {}", rng.gen::<f64>(), local_rng.gen::<f64>()))
        .collect();
    fs::write(&args[4], format!("{physical:?}\n{}", records.join("\n"))).unwrap();
    println!("{route},{elapsed}");
}
