//! Release probe of the bounded block route. Start a fresh process for each row.
use super::try_batch;
use crate::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::time::Instant;

pub(super) fn ring(n: usize) -> Circuit {
    let mut circuit = Circuit::new(n);
    for round in 0..4 {
        circuit.steps.push(
            (0..n)
                .map(|wire| {
                    let gate = if (wire + round) % 2 == 0 {
                        Gate::Rx
                    } else {
                        Gate::Ry
                    };
                    let angle = (5 + (13 * wire + 7 * round) % 29) as f32 / 17.0;
                    Operation::new(gate, vec![wire as u32], vec![angle])
                })
                .collect(),
        );
        circuit.steps.push(
            (0..n / 2)
                .map(|pair| {
                    let first = (2 * pair + round % 2) % n;
                    let wires = vec![first as u32, ((first + 1) % n) as u32];
                    if (round + pair) % 3 == 0 {
                        Operation::new(Gate::CX, wires, vec![])
                    } else {
                        Operation::new(Gate::CZPow, wires, vec![0.34])
                    }
                })
                .collect(),
        );
    }
    circuit
}

#[test]
#[ignore = "release benchmark; set QUANTSIM_QUERY_CASE and QUANTSIM_QUERY_WIRES"]
fn bounded_output_queries() {
    let case = std::env::var("QUANTSIM_QUERY_CASE").unwrap();
    let (circuit, depth) = if case == "ring" {
        (ring(18), 8)
    } else {
        let depth = case.strip_prefix("sycamore").unwrap().parse().unwrap();
        (
            crate::circuits::load_template("sycamore_sampling_53").unwrap(),
            depth,
        )
    };
    let wires: Vec<usize> = std::env::var("QUANTSIM_QUERY_WIRES")
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert!(wires.len() <= 8 && wires.iter().all(|&q| q < circuit.num_qubits));
    let mask = wires.iter().fold(0u128, |m, &q| m | (1 << q));
    assert_eq!(mask.count_ones() as usize, wires.len());
    let base = 0x12adfb4480db3 & ((1u128 << circuit.num_qubits) - 1) & !mask;
    let words: Vec<_> = (0..1usize << wires.len())
        .map(|row| {
            wires.iter().enumerate().fold(base, |word, (i, &q)| {
                word | (((row >> (wires.len() - 1 - i)) & 1) as u128) << q
            })
        })
        .collect();

    let mut times = Vec::new();
    let mut outputs = None;
    for rep in 0..3 {
        let start = Instant::now();
        let result = try_batch(&circuit, depth, &words);
        times.push(start.elapsed().as_secs_f64());
        if rep == 0 {
            outputs = result;
        } else {
            assert_eq!(outputs, result);
        }
    }
    let amplitudes = outputs.map(|v| v.iter().map(|z| [z.re, z.im]).collect::<Vec<_>>());
    eprintln!(
        "QUERY_RESULT {}",
        serde_json::json!({
            "case":case,"wires":wires,"seconds":times,"amplitudes":amplitudes
        })
    );
}
