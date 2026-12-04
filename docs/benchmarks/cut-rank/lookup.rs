//! Public Quantsim comparison on the graph-phase benchmark's authored gates.
#[path = "../mixed-boundary/fixture.rs"]
mod fixture;

// Use the same live-heap and prospective RSS guard as the gate-dominance sweep.
// The comparison builds both revisions with this flag on macOS.
#[cfg(bounded)]
#[path = "../gate-dominance/src/heap.rs"]
#[allow(dead_code)]
mod heap;

#[cfg(bounded)]
fn memory_budget() -> usize {
    256 * 1024 * 1024
}

use std::{env, fs, time::Instant};

fn main() {
    let args: Vec<_> = env::args().collect();
    #[cfg(bounded)]
    if args.get(1).map(String::as_str) == Some("--heap-cap") {
        println!("{}", memory_budget());
        return;
    }
    let circuit = fixture::circuit(args[1].parse().unwrap(), &args[2]);
    let addresses: Vec<_> = fixture::indices(circuit.num_qubits, &args[3])
        .into_iter()
        .map(Into::into)
        .collect();
    let start = Instant::now();
    let batch = circuit
        .amplitudes_prefix(circuit.steps.len(), &addresses)
        .unwrap();
    let ms = start.elapsed().as_secs_f64() * 1e3;
    let bytes: Vec<_> = batch
        .amplitudes()
        .iter()
        .flat_map(|z| [z.re, z.im])
        .flat_map(f64::to_le_bytes)
        .collect();
    fs::write(&args[4], bytes).unwrap();
    println!("{:?},{ms:.6}", batch.method());
}
