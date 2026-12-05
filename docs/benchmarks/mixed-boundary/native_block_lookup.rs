//! Exercise the public batch API and optionally sample the same authored circuit.
mod fixture;

use quantsim_core::{core::compact::CompactState, BasisIndex};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let args: Vec<_> = env::args().collect();
    if args[1] == "threads" {
        println!("{}", rayon::current_num_threads());
        return;
    }
    let n = args[1].parse().unwrap();
    let circuit = fixture::circuit(n, &args[2]);
    let indices: Vec<BasisIndex> = fixture::indices(n, &args[3])
        .into_iter()
        .map(BasisIndex::from)
        .collect();
    let start = Instant::now();
    let batch = circuit
        .amplitudes_prefix(circuit.steps.len(), &indices)
        .unwrap();
    let elapsed = start.elapsed().as_secs_f64() * 1e3;
    let mut out = BufWriter::new(File::create(&args[4]).unwrap());
    for z in batch.amplitudes() {
        out.write_all(&z.re.to_le_bytes()).unwrap();
        out.write_all(&z.im.to_le_bytes()).unwrap();
    }
    out.flush().unwrap();
    println!("{:?},{elapsed:.6}", batch.method());

    if let Some(path) = args.get(5) {
        // The reference is the grouped sampler's sequence on the complete authored fixture.
        let CompactState::Grouped(state) = circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("authored circuit changed its sampling route");
        };
        let mut shots = BufWriter::new(File::create(path).unwrap());
        for seed in [42, 159, 1027] {
            for address in state.sample(256, seed) {
                shots.write_all(&address.to_le_bytes()).unwrap();
            }
        }
        shots.flush().unwrap();
    }
}
