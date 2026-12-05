//! Exercise the native amplitude-only API, then sample the same authored circuit.
mod fixture;

use quantsim_core::core::compact::CompactState;
use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

fn main() {
    let args: Vec<_> = env::args().collect();
    if args[1] == "threads" {
        println!("{}", rayon::current_num_threads());
        return;
    }
    let n = args[1].parse().unwrap();
    let circuit = fixture::circuit(n, &args[2]);
    let indices = fixture::indices(n, &args[3]);
    let start = Instant::now();
    let readout = circuit
        .prepare_amplitude_prefix(circuit.steps.len())
        .unwrap();
    let prefix = readout.source_depth();
    let values: Vec<_> = indices
        .into_iter()
        .map(|i| readout.amplitude(i).unwrap())
        .collect();
    let elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
    let mut output = BufWriter::new(File::create(&args[4]).unwrap());
    for z in values {
        output.write_all(&z.re.to_le_bytes()).unwrap();
        output.write_all(&z.im.to_le_bytes()).unwrap();
    }
    output.flush().unwrap();

    if let Some(shot_file) = args.get(5) {
        // The benchmark fixtures use the grouped sampler in the original full circuit.
        drop(readout);
        let CompactState::Grouped(state) = circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("the full authored circuit changed its sampling route");
        };
        let mut shots = BufWriter::new(File::create(shot_file).unwrap());
        for seed in [42, 159, 1027] {
            for address in state.sample(256, seed) {
                shots.write_all(&address.to_le_bytes()).unwrap();
            }
        }
        shots.flush().unwrap();
    }
    println!("{elapsed_ms:.6},{prefix}");
}
