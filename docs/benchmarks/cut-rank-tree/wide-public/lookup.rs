//! Time the public API after reconstructing an authored gate list and wide addresses.
#[allow(dead_code)]
#[path = "../../mixed-boundary/fixture.rs"]
mod fixture;
#[allow(dead_code)]
#[path = "../../gate-dominance/src/heap.rs"]
mod heap;

use quantsim_core::BasisIndex;
use std::{env, fs, time::Instant};

fn memory_budget() -> usize {
    256 * 1024 * 1024
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let circuit = fixture::circuit(args[1].parse().unwrap(), &args[2]);
    let addresses: Vec<BasisIndex> = fs::read_to_string(&args[3])
        .unwrap()
        .lines()
        .map(|line| line.parse().unwrap())
        .collect();
    let start = Instant::now();
    let batch = circuit
        .amplitudes_prefix(circuit.steps.len(), &addresses)
        .unwrap();
    let elapsed = start.elapsed().as_secs_f64() * 1000.;
    let bytes: Vec<_> = batch
        .amplitudes()
        .iter()
        .flat_map(|z| [z.re, z.im])
        .flat_map(f64::to_le_bytes)
        .collect();
    fs::write(&args[4], bytes).unwrap();
    println!("{:?},{elapsed:.6}", batch.method());
}
