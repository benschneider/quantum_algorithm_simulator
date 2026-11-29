//! Release benchmark for interaction-derived ordering on the non-Clifford audit circuit.
#[path = "audit_benchmark/heap.rs"]
mod heap;
#[allow(dead_code)]
#[path = "audit_benchmark/reference.rs"]
mod reference;
#[allow(dead_code)]
#[path = "audit_benchmark/workloads.rs"]
mod workloads;

use num_complex::Complex64;
use quantsim_core::core::compact::CompactState;
use quantsim_core::BasisIndex;
use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
use std::time::Instant;

fn permute(index: u32, labels: &[usize]) -> u32 {
    labels
        .iter()
        .enumerate()
        .fold(0, |output, (i, q)| output | (((index >> i) & 1) << q))
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 3, "expected mps|grouped original|shuffled");
    let workload = workloads::build("non_clifford", 24, "forward");
    let mut circuit = workload.circuit.clone();
    let mut labels: Vec<_> = (0..24).collect();
    match args[2].as_str() {
        "original" => {}
        "shuffled" => labels.shuffle(&mut StdRng::seed_from_u64(53)),
        _ => panic!("unknown ordering"),
    }
    for layer in &mut circuit.steps {
        for op in layer.iter_mut() {
            for q in &mut op.qubits {
                *q = labels[*q as usize] as u32;
            }
        }
        // Canonical schedule for disjoint gates; the pairing scan cannot rely
        // on the operation list still carrying the original chain order.
        layer.sort_by_key(|op| op.qubits[0]);
    }
    let probes = reference::probes(24, &workload.target);
    let logical: Vec<_> = probes
        .iter()
        .map(|p| permute(u32::try_from(p).unwrap(), &labels))
        .collect();
    let baseline = heap::start();
    let start = Instant::now();
    let (rank, retained, amplitude): (_, _, Box<dyn Fn(u32) -> Complex64>) = match args[1].as_str()
    {
        "mps" => {
            let CompactState::PairedSite(state) =
                circuit.run_compact_prefix(circuit.steps.len()).unwrap()
            else {
                panic!("auto dispatch missed paired-site MPS")
            };
            let retained = state.retained_bytes();
            let rank = state.max_bond();
            let amplitude = move |index: u32| state.amplitude_wide(&index.into()).unwrap();
            (Some(rank), retained, Box::new(amplitude))
        }
        "grouped" => {
            let state = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
            assert_eq!(state.largest_group_size(), 24);
            let amplitude = move |index: u32| state.amplitude(index.into()).unwrap();
            (
                None,
                (1usize << 24) * size_of::<Complex64>(),
                Box::new(amplitude),
            )
        }
        _ => panic!("unknown engine"),
    };
    let values: Vec<_> = logical.iter().copied().map(&amplitude).collect();
    let elapsed = start.elapsed();
    let peak = heap::peak() - baseline;
    let mut error = 0.0_f64;
    for (basis, actual) in probes.iter().zip(values) {
        error =
            error.max((actual - reference::analytical("non_clifford", &workload, basis)).norm());
    }
    for x in 0..4096u32 {
        let supported = x | (x << 12);
        for basis in [supported, supported ^ (1 << (x % 24))] {
            let expected =
                reference::analytical("non_clifford", &workload, &BasisIndex::from(basis));
            let difference = (amplitude(permute(basis, &labels)) - expected).norm();
            assert!(difference.is_finite());
            error = error.max(difference);
        }
    }
    assert!(error < 2e-7);
    if let Some(rank) = rank {
        assert_eq!(rank, 2);
        assert!(retained <= 2816);
    }
    println!(
        "{}",
        serde_json::json!({"engine":args[1],"layout":args[2],"runtime_ns":elapsed.as_nanos() as u64,"peak_heap_above_baseline_bytes":peak,"retained_entries_bytes":retained,"max_bond":rank,"max_abs_error":error,"timed_addresses":logical.len()})
    );
}
