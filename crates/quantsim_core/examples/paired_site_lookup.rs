//! Time public paired-site lookup on prepared addresses. An optional output path
//! records amplitudes and ordered shots for comparison across builds.
#[allow(dead_code)]
#[path = "audit_benchmark/reference.rs"]
mod reference;
#[allow(dead_code)]
#[path = "audit_benchmark/workloads.rs"]
mod workloads;

use quantsim_core::{core::compact::CompactState, BasisIndex};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{
    fs::File,
    hint::black_box,
    io::{BufWriter, Write},
    time::Instant,
};

fn addresses(qubits: usize, supported: bool) -> Vec<BasisIndex> {
    let mut rng = StdRng::seed_from_u64(53);
    (0..4096)
        .map(|_| {
            let mut address = BasisIndex::ZERO;
            for q in 0..qubits / 2 {
                let a = rng.gen::<bool>();
                let b = if supported { a } else { rng.gen() };
                address.set_bit(q as u64, a);
                address.set_bit((q + qubits / 2) as u64, b);
            }
            address
        })
        .collect()
}

fn main() -> std::io::Result<()> {
    let mut output = std::env::args_os()
        .nth(1)
        .map(File::create)
        .transpose()?
        .map(BufWriter::new);
    println!("qubits,addresses,batch_ns");
    for n in [64, 512] {
        let workload = workloads::build("non_clifford", n, "forward");
        let CompactState::PairedSite(state) = workload
            .circuit
            .run_compact_prefix(workload.forward_depth)
            .unwrap()
        else {
            panic!("expected automatic paired-site MPS at {n} qubits")
        };
        for (label, supported) in [("random", false), ("supported", true)] {
            let queries = addresses(n, supported);
            let lookup = || {
                for q in &queries {
                    black_box(state.amplitude_wide(black_box(q)).unwrap());
                }
            };
            lookup();
            let start = Instant::now();
            lookup();
            println!("{n},{label},{}", start.elapsed().as_nanos());
            if let Some(out) = &mut output {
                for q in &queries {
                    let actual = state.amplitude_wide(q).unwrap();
                    let expected = reference::analytical("non_clifford", &workload, q);
                    if expected.norm() == 0.0 {
                        assert_eq!(actual, expected);
                    } else {
                        assert!((actual - expected).norm() / expected.norm() < 1e-12);
                    }
                    writeln!(out, "{n} {q:x} {:e} {:e}", actual.re, actual.im)?;
                }
            }
        }
        if let Some(out) = &mut output {
            for shot in state.sample_wide(4096, 53) {
                writeln!(out, "{n} shot {shot:x}")?;
            }
        }
    }
    if let Some(out) = output {
        out.into_inner()?.sync_all()?;
    }
    Ok(())
}
