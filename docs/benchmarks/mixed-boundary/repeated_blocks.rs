//! Query batches in one process, rebuilding the circuit from each input frame.
mod fixture;
use quantsim_core::{core::compact::CompactState, BasisIndex};
use std::{
    env,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

fn main() {
    let args: Vec<_> = env::args().collect();
    let folder = Path::new(&args[1]);
    let manifest = fs::read_to_string(folder.join("manifest")).unwrap();
    let mut out = BufWriter::new(File::create(folder.join("output")).unwrap());
    let shots = args.get(2).is_some_and(|arg| arg == "shots");
    for line in manifest.lines() {
        let mut fields = line.split_whitespace();
        let g = folder.join(fields.next().unwrap());
        let q = folder.join(fields.next().unwrap());
        let circuit = fixture::circuit(22, g.to_str().unwrap());
        let indices: Vec<_> = fixture::indices(22, q.to_str().unwrap())
            .into_iter()
            .map(BasisIndex::from)
            .collect();
        let start = Instant::now();
        let batch = circuit
            .amplitudes_prefix(circuit.steps.len(), &indices)
            .unwrap();
        let elapsed = start.elapsed().as_secs_f64() * 1000.;
        println!("{:?},{elapsed:.6}", batch.method());
        for z in batch.amplitudes() {
            out.write_all(&z.re.to_le_bytes()).unwrap();
            out.write_all(&z.im.to_le_bytes()).unwrap();
        }
        if shots {
            let CompactState::Grouped(state) =
                circuit.run_compact_prefix(circuit.steps.len()).unwrap()
            else {
                panic!("sampling route changed")
            };
            for seed in [42, 159, 1027] {
                for a in state.sample(256, seed) {
                    out.write_all(&a.to_le_bytes()).unwrap();
                }
            }
        }
    }
}
