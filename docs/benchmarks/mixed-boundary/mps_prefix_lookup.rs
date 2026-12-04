//! Matched public batch, prepared readout, and independent post-lookup shot trace.
mod fixture;
use quantsim_core::{
    core::compact::{CompactMethod, CompactState},
    BasisIndex,
};
use std::{
    env, fs,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[1].parse().unwrap();
    let c = fixture::circuit(n, &args[2]);
    let indices: Vec<BasisIndex> = fs::read_to_string(&args[3])
        .unwrap()
        .lines()
        .map(|line| line.parse().unwrap())
        .collect();
    let depth = c.steps.len();
    let start = Instant::now();
    let (prep_ms, values) = if args[5] == "public" {
        let batch = c.amplitudes_prefix(depth, &indices).unwrap();
        assert_eq!(format!("{:?}", batch.method()), "Compact");
        (0., batch.amplitudes().to_vec())
    } else {
        let view = c.prepare_amplitude_prefix(depth).unwrap();
        let prep = start.elapsed().as_secs_f64() * 1e3;
        let values = {
            // Build the same worker against the pre-batch library for comparison.
            #[cfg(shared_mps)]
            {
                view.amplitudes_wide(&indices).unwrap()
            }
            #[cfg(not(shared_mps))]
            {
                indices
                    .iter()
                    .map(|i| view.amplitude_wide(i).unwrap())
                    .collect::<Vec<_>>()
            }
        };
        (prep, values)
    };
    let total_ms = start.elapsed().as_secs_f64() * 1e3;
    let mut out = BufWriter::new(fs::File::create(&args[4]).unwrap());
    for z in values {
        out.write_all(&z.re.to_le_bytes()).unwrap();
        out.write_all(&z.im.to_le_bytes()).unwrap();
    }
    out.flush().unwrap();
    if let Some(path) = args.get(6) {
        let remap = c.terminal_basis_remap(depth).unwrap();
        assert_eq!(
            c.plan_compact_prefix(remap.source_depth())
                .unwrap()
                .method(),
            CompactMethod::PairedSite
        );
        let CompactState::PairedSite(s) = c.run_compact_prefix(depth).unwrap() else {
            panic!("expected MPS")
        };
        let mut shots = BufWriter::new(fs::File::create(path).unwrap());
        for seed in [42, 159, 1027] {
            for index in s.sample_wide(256, seed) {
                writeln!(shots, "{index:x}").unwrap();
            }
        }
        eprintln!("max_bond={}", s.max_bond());
    }
    println!("{prep_ms:.6},{:.6},{total_ms:.6}", total_ms - prep_ms);
}
