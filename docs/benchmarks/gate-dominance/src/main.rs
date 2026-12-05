mod heap;

fn memory_budget() -> usize {
    250_000_000
}

use num_complex::Complex64;
use quantsim_core::{
    circuit::{Circuit, RunOptions},
    core::compact::CompactState,
    types::{Gate, Operation, QubitPrep},
};
use rand::{seq::SliceRandom, Rng, SeedableRng};
use std::{env, time::Instant};
use strum::IntoEnumIterator;

fn push(c: &mut Circuit, gate: Gate, wires: &[u32], params: Vec<f32>) {
    c.steps
        .push(vec![Operation::new(gate, wires.to_vec(), params)]);
}

fn equivalent(c: &mut Circuit, gate: &Gate, q: &[u32]) {
    use Gate::*;
    let a = q[0];
    let mut one = |gate| push(c, gate, &[a], vec![]);
    match gate {
        SqrtX | XPow => {
            for g in [H, SqrtZ, H] {
                one(g);
            }
        }
        SqrtY | YPow => {
            for g in [SqrtZ, SqrtZ, SqrtZ, H, SqrtZ, H, SqrtZ] {
                one(g);
            }
        }
        ZPow => one(SqrtZ),
        Custom => one(H),
        CX => {
            push(c, H, &q[1..], vec![]);
            push(c, CZ, q, vec![]);
            push(c, H, &q[1..], vec![]);
        }
        CZPow => push(c, CZ, q, vec![]),
        CZ => {
            push(c, H, &q[1..], vec![]);
            push(c, CX, q, vec![]);
            push(c, H, &q[1..], vec![]);
        }
        CCNOT => {
            push(c, H, &q[2..], vec![]);
            push(c, CCZ, q, vec![]);
            push(c, H, &q[2..], vec![]);
        }
        SYC => {
            push(c, MOVE, q, vec![]);
            push(c, CRz, q, vec![-std::f32::consts::FRAC_PI_6]);
        }
        CXPow => push(c, CX, q, vec![]),
        CY | CYPow => {
            for _ in 0..3 {
                push(c, SqrtZ, &q[1..], vec![]);
            }
            push(c, CX, q, vec![]);
            push(c, SqrtZ, &q[1..], vec![]);
        }
        SWAP | MOVE => {
            push(c, CX, q, vec![]);
            push(c, CX, &[q[1], q[0]], vec![]);
            push(c, CX, q, vec![]);
            if *gate == MOVE {
                push(c, CZ, q, vec![]);
                for &wire in q {
                    for _ in 0..3 {
                        push(c, SqrtZ, &[wire], vec![]);
                    }
                }
            }
        }
        CCZPow => push(c, CCZ, q, vec![]),
        _ => unreachable!(),
    }
}

fn circuit(gate: Gate, mode: &str, n: usize, block: usize, seed: u64, expanded: bool) -> Circuit {
    let mut c = Circuit::new(n);
    let meta = c.registry.get_meta(&gate).unwrap();
    let arity = if gate == Gate::Custom {
        1
    } else {
        meta.arity.as_usize()
    };
    let param = meta.is_parametric;
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    for prep in &mut c.initial_preps {
        *prep = Some(if rng.gen_bool(0.5) {
            QubitPrep::Plus
        } else {
            QubitPrep::Minus
        });
    }
    for offset in (0..n).step_by(block) {
        let mut order: Vec<u32> = (offset as u32..(offset + block) as u32).collect();
        order.shuffle(&mut rng);
        for i in 0..block {
            // Three dominant operations for each CZ on a seeded spanning tree.
            // Draw three distinct wires and one angle regardless of gate arity.
            for _ in 0..3 {
                let triple: Vec<_> = order.choose_multiple(&mut rng, 3).copied().collect();
                let angle = rng.gen_range(0.2..0.8) * if rng.gen_bool(0.5) { 1.0 } else { -1.0 };
                let q = &triple[..arity];
                if expanded {
                    equivalent(&mut c, &gate, q);
                    continue;
                }
                let params = if !param {
                    vec![]
                } else if mode == "alias" {
                    vec![if arity == 1 { 0.5 } else { 1.0 }]
                } else {
                    vec![angle]
                };
                let mut op = Operation::new(gate.clone(), q.to_vec(), params);
                if gate == Gate::Custom {
                    op.matrix = c.registry.eval(&Gate::H, &[], q).map(Box::new);
                    op.name = Some("Custom H".into());
                }
                c.steps.push(vec![op]);
            }
            let parent = if i == 0 { 1 } else { rng.gen_range(0..i) };
            push(&mut c, Gate::CZ, &[order[parent], order[i]], vec![]);
        }
    }
    c
}

fn dense(c: &Circuit) -> Vec<Complex64> {
    let result = c.run(&RunOptions::default());
    assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
    result
        .final_state_vector
        .unwrap()
        .into_iter()
        .map(|z| Complex64::new(z.re.into(), z.im.into()))
        .collect()
}

fn error(a: &[Complex64], b: &[Complex64]) -> f64 {
    let inner: Complex64 = a.iter().zip(b).map(|(&x, &y)| x.conj() * y).sum();
    assert_eq!(a.len(), b.len());
    assert!(inner.norm() > 0.0 && inner.norm().is_finite());
    let phase = inner / inner.norm();
    let max_error = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| (phase * x - y).norm())
        .fold(0.0, f64::max);
    assert!(max_error < 2e-6, "phase-aligned maximum error {max_error}");
    max_error
}

fn main() {
    let args: Vec<_> = env::args().collect();
    if args[1] == "list" {
        for gate in Gate::iter() {
            println!("{gate}");
        }
        return;
    }
    let gate = Gate::iter().find(|g| g.to_string() == args[1]).unwrap();
    let mode = &args[2];
    let n = args[3].parse().unwrap();
    let block = args[4].parse().unwrap();
    let seed = args[5].parse().unwrap();
    let expanded = args[6] == "expanded";
    let c = circuit(gate.clone(), mode, n, block, seed, expanded);
    let baseline = heap::start();
    let start = Instant::now();
    let state = c.run_compact_prefix(c.steps.len());
    let ns = start.elapsed().as_nanos();
    let peak = heap::peak() - baseline;
    let retained = heap::start() - baseline;
    let mut state_error = None;
    let mut expansion_error = None;
    let route = match state {
        Ok(ref s) => match s {
            CompactState::Stabilizer(_) => "tableau",
            CompactState::CliffordDiagonal(_) => "clifford-diagonal",
            CompactState::Grouped(_) => "grouped",
            CompactState::PairedSite(_) => "mps",
            CompactState::Product(_) => "product",
        },
        Err(ref e) if gate == Gate::Custom && e.message.contains("explicit matrix") => {
            "unsupported"
        }
        Err(e) => panic!("{}", e.message),
    };
    if n == 10 {
        let reference = dense(&c);
        if let Ok(s) = state {
            let view = if let CompactState::Stabilizer(t) = &s {
                Some(t.amplitude_view())
            } else {
                None
            };
            let v: Vec<_> = (0..1u128 << n)
                .map(|i| {
                    match &s {
                        CompactState::Stabilizer(_) => view.as_ref().unwrap().amplitude(i),
                        CompactState::Product(p) => p.amplitude(i),
                        CompactState::CliffordDiagonal(s) => s.amplitude(i),
                        CompactState::Grouped(g) => g.amplitude(i),
                        CompactState::PairedSite(m) => m.amplitude_wide(&i.into()),
                    }
                    .unwrap()
                })
                .collect();
            state_error = Some(error(&reference, &v));
        }
        if expanded || gate == Gate::Custom {
            expansion_error = Some(error(
                &reference,
                &dense(&circuit(gate, mode, n, block, seed, !expanded)),
            ));
        }
    }
    println!(
        "{},{route},{ns},{retained},{peak},{},{}",
        c.steps.len(),
        state_error.map(|x| x.to_string()).unwrap_or_default(),
        expansion_error.map(|x| x.to_string()).unwrap_or_default()
    );
}
