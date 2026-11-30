//! Matched native evolution of repetition-encoded, non-Clifford circuits.
#[allow(dead_code)]
#[path = "qdd_probe/diagram.rs"]
mod diagram;
#[path = "sycamore_mps/memory.rs"]
mod memory;
#[path = "qdd_depth/mps.rs"]
mod mps;
#[path = "qdd_depth/verify.rs"]
mod verify;

#[path = "qdd_depth/cross_check.rs"]
mod cross_check;
#[path = "qdd_depth/crossing.rs"]
mod crossing;

use diagram::Diagram;
use memory::BackendHeap;
use num_complex::Complex64 as C;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::{
    f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4},
    hint::black_box,
    time::Instant,
};

fn local_layer(gate: Gate, pairs: usize) -> Vec<Operation> {
    let params = if gate == Gate::ZPow {
        vec![0.25]
    } else {
        vec![]
    };
    (0..pairs)
        .map(|i| Operation::new(gate.clone(), vec![(2 * i) as u32], params.clone()))
        .collect()
}

fn circuit(wires: usize, rounds: usize, family: &str) -> Circuit {
    if family == "cross-blocks" {
        return crossing::blocks(wires, rounds);
    }
    if matches!(family, "crossing" | "keep-pairs") {
        return crossing::circuit(wires, rounds, family == "keep-pairs");
    }
    assert!(wires >= 2 && wires <= 64 && wires % 2 == 0 && rounds > 0);
    let pairs = wires / 2;
    let span = match family {
        "chain" => pairs,
        "blocks8" => 4,
        "blocks16" => 8,
        "pairs" => 1,
        _ => panic!("expected chain, blocks8, blocks16 or pairs"),
    };
    let encode: Vec<_> = (0..pairs)
        .map(|i| Operation::new(Gate::CX, vec![(2 * i) as u32, (2 * i + 1) as u32], vec![]))
        .collect();
    let bridges: Vec<_> = (1..pairs)
        .filter(|i| i % span != 0)
        .map(|i| Operation::new(Gate::CZ, vec![(2 * i - 1) as u32, (2 * i) as u32], vec![]))
        .collect();
    let mut c = Circuit::new(wires);
    c.steps.push(local_layer(Gate::H, pairs));
    for r in 0..rounds {
        // Decode the pairs before the next non-Clifford mixing layer.
        if r > 0 {
            c.steps.push(encode.clone());
        }
        c.steps.push(local_layer(Gate::ZPow, pairs));
        c.steps.push(local_layer(Gate::H, pairs));
        c.steps.push(encode.clone());
        if !bridges.is_empty() {
            c.steps.push(bridges.clone());
        }
    }
    c
}

fn qdd(c: &Circuit) -> Diagram {
    let mut d = Diagram::zero(c.num_qubits);
    let h = C::from(FRAC_1_SQRT_2);
    for op in c.steps.iter().flatten() {
        let a = op.qubits[0] as usize;
        match op.id {
            Gate::H => d.apply_one(a, [[h, h], [h, -h]]),
            Gate::ZPow => d.apply_one(
                a,
                [[C::ONE, C::ZERO], [C::ZERO, C::from_polar(1., FRAC_PI_4)]],
            ),
            Gate::CX => d.apply_controlled(
                a,
                op.qubits[1] as usize,
                [[C::ZERO, C::ONE], [C::ONE, C::ZERO]],
            ),
            Gate::CZPow => {
                let phase = C::from_polar(1., FRAC_PI_4);
                d.apply_controlled(
                    a,
                    op.qubits[1] as usize,
                    [[C::ONE, C::ZERO], [C::ZERO, phase]],
                );
            }
            Gate::SWAP => {
                let b = op.qubits[1] as usize;
                for (control, target) in [(a, b), (b, a), (a, b)] {
                    d.apply_controlled(control, target, [[C::ZERO, C::ONE], [C::ONE, C::ZERO]]);
                }
            }
            Gate::CZ => d.apply_controlled(
                a,
                op.qubits[1] as usize,
                [[C::ONE, C::ZERO], [C::ZERO, -C::ONE]],
            ),
            _ => unreachable!(),
        }
    }
    d
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    assert!(
        args.len() == 4,
        "usage: qdd_depth ENGINE FAMILY WIRES ROUNDS"
    );
    let c = circuit(args[2].parse().unwrap(), args[3].parse().unwrap(), &args[1]);
    let gates: usize = c.steps.iter().map(Vec::len).sum();
    let mut heap = BackendHeap::default();
    let start = Instant::now();
    let (elapsed, structure) = match args[0].as_str() {
        "qdd" => {
            let s = heap.measure(|| qdd(&c));
            (start.elapsed(), black_box(&s).node_count())
        }
        "mps" => {
            let s = heap.measure(|| mps::evolve(&c));
            (
                start.elapsed(),
                black_box(&s).bonds().into_iter().max().unwrap_or(1),
            )
        }
        "grouped" => {
            let s = heap.measure(|| c.run_grouped_prefix(c.steps.len()).unwrap());
            (start.elapsed(), black_box(&s).largest_group_size())
        }
        "check" => {
            let q = qdd(&c);
            let m = mps::evolve(&c);
            let g = c.run_grouped_prefix(c.steps.len()).unwrap();
            let result = if matches!(args[1].as_str(), "crossing" | "keep-pairs" | "cross-blocks") {
                cross_check::run(&c, &q, &m, &g)
            } else {
                verify::verify(&c, &q, &m, &g)
            };
            println!("{result}");
            return;
        }
        _ => panic!("expected qdd, mps, grouped or check"),
    };
    println!(
        "{gates},{},{},{},{structure}",
        elapsed.as_nanos(),
        heap.peak,
        heap.live
    );
}
