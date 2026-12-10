//! Release probe of the bounded block route. Start a fresh process for each row.
use super::try_batch;
use crate::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::time::Instant;

/// Compare early projection and the incumbent on the same public single-address lookup.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn project_first(
    circuit: &Circuit,
    depth: usize,
    leaves: Vec<super::Leaf>,
    address: u128,
    budget: f64,
    rule: &std::ffi::OsStr,
) -> Option<Vec<super::Complex64>> {
    use super::{contract_batch, network, plan, sliced, Complex64};
    let addresses = [address];
    let setup = plan::estimated_order_ns(leaves.len());
    let reserve = rule == "reserve";
    // Two preprocessing passes and the original twelve orders, priced at
    // the larger network size before folding any fixed output tensors.
    let comparable = budget <= 20e9 && 14.0 * setup <= 0.04 * budget;
    if rule == "charged" || rule == "shared" || rule == "memo" {
        // Leave room for the ordinary twelve trials even after both setup
        // passes and four projected orders. All charges use pre-fold sizes.
        if !comparable || 18.0 * setup > 0.04 * budget {
            return contract_batch(circuit, depth, leaves, &addresses, budget);
        }
        let boundary =
            network::peel(circuit, depth, &addresses).filter(|b| b.leaves.len() < leaves.len());
        let (candidate, output, factor) = boundary.map_or_else(
            || (leaves.clone(), address, Complex64::ONE),
            |b| (b.leaves, b.addresses[0], b.factors[0]),
        );
        let reserve = (rule != "charged").then_some(12.0 * setup);
        return match sliced::probe_fixed(candidate, output, budget, setup, reserve, rule == "memo")
        {
            Ok(mut values) => {
                values[0] *= factor;
                Some(values)
            }
            Err(spent) => {
                let allowed_work = if reserve.is_some() {
                    budget
                } else {
                    budget - spent
                };
                super::contract_after(circuit, depth, leaves, &addresses, allowed_work, spent)
            }
        };
    }
    let trial = if reserve { 0.25 * budget } else { budget };
    if rule != "1" && (!comparable || (reserve && 3.0 * setup > 0.04 * trial)) {
        return contract_batch(circuit, depth, leaves, &addresses, budget);
    }
    assert!(reserve || rule == "budgeted" || rule == "1");
    if setup >= 0.04 * trial.min(20e9) {
        return None;
    }
    let boundary =
        network::peel(circuit, depth, &addresses).filter(|b| b.leaves.len() < leaves.len());
    let evaluate = |leaves, output, factor| {
        let mut values = sliced::try_projected_order(leaves, output, trial, setup)?;
        values[0] *= factor;
        Some(values)
    };
    if !reserve {
        let (leaves, output, factor) = boundary.map_or((leaves, address, Complex64::ONE), |b| {
            (b.leaves, b.addresses[0], b.factors[0])
        });
        return evaluate(leaves, output, factor);
    }
    let (candidate, output, factor) = boundary.map_or_else(
        || (leaves.clone(), address, Complex64::ONE),
        |b| (b.leaves, b.addresses[0], b.factors[0]),
    );
    evaluate(candidate, output, factor)
        .or_else(|| contract_batch(circuit, depth, leaves, &addresses, budget - trial))
}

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
