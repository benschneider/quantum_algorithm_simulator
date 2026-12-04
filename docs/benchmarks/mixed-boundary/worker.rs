mod fixture;
use quantsim_core::core::compact::CompactState;
use std::{
    env, fs,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let args: Vec<String> = env::args().collect();
    let n: usize = args[1].parse().unwrap();
    let circuit = fixture::circuit(n, &args[2]);
    let indices = fixture::indices(n, &args[3]);
    let start = Instant::now();
    let state = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
    let evolved = start.elapsed();
    let query = Instant::now();
    let (route, amplitudes): (_, Vec<_>) = match &state {
        CompactState::CliffordDiagonal(s) => (
            "CliffordDiagonal",
            indices
                .iter()
                .map(|&i| s.amplitude_wide(&i.into()).unwrap())
                .collect(),
        ),
        CompactState::Grouped(s) => (
            "Grouped",
            indices.iter().map(|&i| s.amplitude(i).unwrap()).collect(),
        ),
        CompactState::Stabilizer(s) => {
            let view = s.amplitude_view();
            (
                "Stabilizer",
                indices
                    .iter()
                    .map(|&i| view.amplitude(i).unwrap())
                    .collect(),
            )
        }
        CompactState::PairedSite(s) => (
            "PairedSite",
            indices
                .iter()
                .map(|&i| s.amplitude_wide(&i.into()).unwrap())
                .collect(),
        ),
        CompactState::Product(s) => (
            "Product",
            indices.iter().map(|&i| s.amplitude(i).unwrap()).collect(),
        ),
    };
    let readout = query.elapsed();
    let mut file = BufWriter::new(fs::File::create(&args[4]).unwrap());
    for z in amplitudes {
        file.write_all(&z.re.to_le_bytes()).unwrap();
        file.write_all(&z.im.to_le_bytes()).unwrap();
    }
    println!(
        "{route},{:.6},{:.6}",
        evolved.as_secs_f64() * 1000.,
        readout.as_secs_f64() * 1000.
    );
}
