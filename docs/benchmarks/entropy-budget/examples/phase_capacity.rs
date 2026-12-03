//! Extend the entropy suite's four-phase graph with one terminal H.
#[path = "../../gate-dominance/src/heap.rs"]
mod heap;
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use std::{fs::File, io::Read, time::Instant};

fn memory_budget() -> usize {
    5_000_000_000
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n: usize = args[1].parse().unwrap();
    assert!(n >= 32);
    // Wire j adds its sign then two bits for each pair (i,j), i < j.
    // All smaller circuits use the same induced subgraph for a given mask.
    let mut mask = vec![0; (n * n).div_ceil(8)];
    File::open(&args[2]).unwrap().read_exact(&mut mask).unwrap();
    let bit = |i: usize| (mask[i / 8] >> (i % 8)) & 1;
    let weight = |i: usize, j: usize| {
        let k = j * j + 1 + 2 * i;
        bit(k) + 2 * bit(k + 1)
    };
    println!("building");
    let mut c = Circuit::new(n);
    c.steps.push(
        (0..n)
            .map(|i| Operation::new(Gate::H, vec![i as u32], vec![]))
            .collect(),
    );
    c.steps.push(
        (0..n)
            .filter(|&i| bit(i * i) != 0)
            .map(|i| Operation::new(Gate::Z, vec![i as u32], vec![]))
            .collect(),
    );
    for i in 0..n {
        for j in i + 1..n {
            let w = weight(i, j);
            if w == 0 {
                continue;
            }
            let gate = || {
                Operation::new(
                    Gate::CZPow,
                    vec![i as u32, j as u32],
                    vec![if w == 3 { -0.5 } else { 0.5 }],
                )
            };
            c.steps.push(vec![gate()]);
            if w == 2 {
                c.steps.push(vec![gate()]);
            }
        }
    }
    c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
    let gates = c.steps.iter().map(Vec::len).sum::<usize>();
    let input_heap = heap::start();
    println!("evolving,{gates},{input_heap}");
    let start = Instant::now();
    let CompactState::Grouped(g) = c.run_compact_prefix(c.steps.len()).unwrap() else {
        panic!("expected phase graph")
    };
    let evolution_ns = start.elapsed().as_nanos();
    let peak_live = heap::peak();
    assert_eq!((g.largest_group_size(), g.stored_amplitudes()), (n, 0));
    // Phase-sensitive complex checks while the amplitude can be scaled normally.
    if n <= 2000 {
        for p in 0..8usize {
            let on = |q: usize| ((q + 1) * (p + 3)) % 11 < 5;
            let mut addr = BasisIndex::default();
            let mut turns = 0u8;
            for i in 0..n {
                addr.set_bit(i as u64, on(i));
                if i > 0 && on(i) {
                    turns = turns.wrapping_add(2 * bit(i * i));
                    for j in i + 1..n {
                        if on(j) {
                            turns = turns.wrapping_add(weight(i, j));
                        }
                    }
                }
            }
            let hub = (1..n)
                .filter(|&i| on(i))
                .fold(2 * bit(0) + 2 * u8::from(on(0)), |w, i| {
                    w.wrapping_add(weight(0, i))
                });
            let unit = |w: u8| {
                [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I][usize::from(w % 4)]
            };
            let expected =
                (unit(turns) + unit(turns.wrapping_add(hub))) * std::f64::consts::FRAC_1_SQRT_2;
            let actual = g.amplitude_wide(&addr).unwrap() * 2f64.powf(n as f64 / 2.);
            assert!((actual - expected).norm() < 1e-10);
        }
    }
    // Exterior wires are fair. Conditioned on them, even hub phases force the
    // H output, so interference remains verifiable beyond amplitude underflow.
    let shots = g.sample_wide(256, 42);
    let mut deterministic = 0;
    for shot in &shots {
        let phase = (1..n)
            .filter(|&j| shot.bit(j as u64))
            .fold(2 * bit(0), |w, j| w.wrapping_add(weight(0, j)))
            % 4;
        if phase % 2 == 0 {
            assert_eq!(shot.bit(0), phase == 2);
            deterministic += 1;
        }
    }
    assert!(deterministic > 0);
    println!("done,{evolution_ns},{peak_live},{deterministic}");
}
