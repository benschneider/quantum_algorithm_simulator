//! Public amplitude lookup for the exact phase-counting benchmark.
use quantsim_core::{
    circuit::{Circuit, CircuitData},
    BasisIndex,
};
use std::{env, fs::File, time::Instant};

fn main() {
    let mut args = env::args().skip(1);
    let data: CircuitData =
        serde_json::from_reader(File::open(args.next().expect("circuit JSON")).unwrap()).unwrap();
    let words: Vec<u128> =
        serde_json::from_reader(File::open(args.next().expect("addresses JSON")).unwrap()).unwrap();
    let mut circuit = Circuit::new(data.num_qubits);
    circuit.update_from_data(data).unwrap();
    let addresses: Vec<BasisIndex> = words.into_iter().map(Into::into).collect();
    let start = Instant::now();
    let batch = circuit
        .amplitudes_prefix(circuit.steps.len(), &addresses)
        .unwrap();
    let seconds = start.elapsed().as_secs_f64();
    let amplitudes: Vec<_> = batch.amplitudes().iter().map(|v| [v.re, v.im]).collect();
    println!(
        "{}",
        serde_json::json!({
            "method": format!("{:?}", batch.method()), "seconds": seconds, "amplitudes": amplitudes
        })
    );
}
