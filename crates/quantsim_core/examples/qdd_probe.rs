//! Native decision-diagram experiment; see docs/benchmarks for measurements.
//! run CASE SIZE {dense|qdd}, trace CASE SIZE, or check CASE SIZE.
#[path = "sycamore_mps/dense.rs"]
mod dense;
#[path = "qdd_probe/diagram.rs"]
mod diagram;
#[path = "sycamore_mps/memory.rs"]
mod memory;
#[path = "sycamore_mps/patch.rs"]
mod patch;
#[cfg(test)]
#[path = "qdd_probe/w_state.rs"]
mod w_state;

use dense::{ideal_matrix, DenseOracle};
use diagram::Diagram;
use memory::BackendHeap;
use num_complex::Complex64 as C;
use quantsim_core::{
    types::{Gate, Operation},
    BasisIndex,
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{
    f64::consts::{FRAC_PI_4, FRAC_PI_6},
    hint::black_box,
    time::Instant,
};

fn circuit(name: &str, size: usize) -> (usize, Vec<Operation>) {
    if matches!(name, "sycamore" | "sycamore-columns") {
        let circuit = patch::circuit(size).unwrap();
        let mut ops: Vec<_> = circuit.steps.into_iter().flatten().collect();
        if name == "sycamore-columns" {
            for op in &mut ops {
                for q in &mut op.qubits {
                    *q = 2 * (*q % 8) + *q / 8;
                }
            }
        }
        return (patch::WIRES, ops);
    }
    assert!(size > 0 && size <= 128);
    let mut ops = Vec::new();
    let mut push = |gate, wires: &[usize]| {
        ops.push(Operation::new(
            gate,
            wires.iter().map(|&q| q as u32).collect(),
            vec![],
        ))
    };
    match name {
        "ghz" => {
            push(Gate::H, &[0]);
            for i in 1..size {
                push(Gate::CX, &[0, i]);
            }
        }
        "bell-adjacent" | "bell-split" => {
            assert_eq!(size % 2, 0);
            for i in 0..size / 2 {
                let (a, b) = if name == "bell-split" {
                    (i, i + size / 2)
                } else {
                    (2 * i, 2 * i + 1)
                };
                push(Gate::H, &[a]);
                push(Gate::CX, &[a, b]);
            }
        }
        "cluster-t" | "cluster-cross-t" => {
            for i in 0..size {
                push(Gate::H, &[i]);
            }
            for i in 1..size {
                push(Gate::CZ, &[i - 1, i]);
            }
            if name == "cluster-cross-t" {
                assert!(size >= 16 && size % 2 == 0);
                for i in 0..8 {
                    push(Gate::CZ, &[i, i + size / 2]);
                }
            }
            ops.push(Operation::new(Gate::ZPow, vec![0], vec![0.25]));
        }
        _ => panic!("unknown circuit"),
    }
    (size, ops)
}

const X: [[C; 2]; 2] = [[C::ZERO, C::ONE], [C::ONE, C::ZERO]];
fn diag(value: C) -> [[C; 2]; 2] {
    [[C::ONE, C::ZERO], [C::ZERO, value]]
}

fn apply_qdd(dd: &mut Diagram, op: &Operation) {
    let a = op.qubits[0] as usize;
    match op.id {
        Gate::H | Gate::SqrtX | Gate::SqrtY => {
            let m = ideal_matrix(&op.id);
            dd.apply_one(a, [[m[(0, 0)], m[(0, 1)]], [m[(1, 0)], m[(1, 1)]]]);
        }
        Gate::ZPow => dd.apply_one(a, diag(C::from_polar(1.0, FRAC_PI_4))),
        Gate::CX => dd.apply_controlled(a, op.qubits[1] as usize, X),
        Gate::CZ => dd.apply_controlled(a, op.qubits[1] as usize, diag(-C::ONE)),
        Gate::SYC => {
            let b = op.qubits[1] as usize;
            // Native patch SYC swaps 01 and 10 with -i, and phases 11 by exp(-i*pi/6).
            for (c, t) in [(a, b), (b, a), (a, b)] {
                dd.apply_controlled(c, t, X);
            }
            dd.apply_one(a, diag(-C::I));
            dd.apply_one(b, diag(-C::I));
            dd.apply_controlled(a, b, diag(C::from_polar(1.0, 5.0 * FRAC_PI_6)));
        }
        _ => unreachable!(),
    }
}

// Preserve the independent double-precision patch oracle for all native patch gates.
fn apply_dense(state: &mut DenseOracle, op: &Operation) {
    let a = 1usize << op.qubits[0];
    match op.id {
        Gate::CX => {
            let b = 1usize << op.qubits[1];
            for i in 0..state.amplitudes.len() {
                if i & a != 0 && i & b == 0 {
                    state.amplitudes.swap(i, i | b);
                }
            }
        }
        Gate::CZ => {
            let mask = a | (1usize << op.qubits[1]);
            for (i, v) in state.amplitudes.iter_mut().enumerate() {
                if i & mask == mask {
                    *v = -*v;
                }
            }
        }
        Gate::ZPow => {
            let phase = C::from_polar(1.0, FRAC_PI_4);
            for (i, v) in state.amplitudes.iter_mut().enumerate() {
                if i & a != 0 {
                    *v *= phase;
                }
            }
        }
        _ => state.apply(op),
    }
}

fn dense_shots(state: &DenseOracle, n: usize) -> Vec<BasisIndex> {
    // Binary heap of prefix masses, built independently from dense amplitudes.
    let leaves = state.amplitudes.len();
    let mut mass = vec![0.0; 2 * leaves];
    for (p, a) in mass[leaves..].iter_mut().zip(&state.amplitudes) {
        *p = a.norm_sqr();
    }
    for i in (1..leaves).rev() {
        mass[i] = mass[2 * i] + mass[2 * i + 1];
    }
    let mut rng = StdRng::seed_from_u64(53);
    (0..64)
        .map(|_| {
            let mut i = 1;
            for _ in 0..n {
                i = 2 * i + usize::from(rng.gen::<f64>() < mass[2 * i + 1] / mass[i]);
            }
            (i - leaves).into()
        })
        .collect()
}

fn verify(name: &str, n: usize, ops: &[Operation]) {
    let mut dd = Diagram::zero(n);
    for op in ops {
        apply_qdd(&mut dd, op);
    }
    let shots = dd.sample_wide(64, 53);
    assert_eq!(shots, dd.sample_wide(64, 53));
    assert!(dd.amplitude_wide(&(BasisIndex::from(1u8) << n)).is_none());
    assert!(dd.probability_one(n).is_none());
    if n > 16 && matches!(name, "bell-adjacent" | "bell-split") {
        let pairs: Vec<_> = (0..n / 2)
            .map(|i| {
                if name == "bell-split" {
                    (i, i + n / 2)
                } else {
                    (2 * i, 2 * i + 1)
                }
            })
            .collect();
        let mut rng = StdRng::seed_from_u64(53);
        let mag = 2f64.powf(-(n as f64) / 4.);
        let mut max_relative = 0.0_f64;
        for shot in &shots {
            let mut expected = BasisIndex::default();
            for wire in (0..n).rev() {
                let draw = rng.gen::<f64>();
                let bit = match pairs.iter().find(|(a, _)| *a == wire) {
                    Some((_, b)) => expected.bit(*b as u64),
                    None => draw < 0.5,
                };
                expected.set_bit(wire as u64, bit);
            }
            assert_eq!(shot, &expected);
            let amp = dd.amplitude_wide(shot).unwrap();
            max_relative = max_relative.max((amp / mag - C::ONE).norm());
            assert_eq!(
                dd.amplitude_wide(&(shot ^ BasisIndex::from(1u8))),
                Some(C::ZERO)
            );
        }
        let max_p = (0..n)
            .map(|q| (dd.probability_one(q).unwrap() - 0.5).abs())
            .fold(0.0, f64::max);
        assert!(max_relative < 1e-10 && max_p < 1e-10);
        println!("128,,,{max_relative:e},{max_p:e},64");
        return;
    }
    if n > 16 {
        assert!(matches!(name, "cluster-t" | "cluster-cross-t"));
        let mut rng = StdRng::seed_from_u64(713);
        let mut max_relative = 0.0_f64;
        let mag = 2f64.powf(-(n as f64) / 2.0);
        let mask = u128::MAX >> (128 - n);
        for bits in [0, mask]
            .into_iter()
            .chain((0..128).map(|_| rng.gen::<u128>() & mask))
        {
            let chain = (bits & (bits >> 1)).count_ones();
            let crossing = if name == "cluster-cross-t" {
                (bits & (bits >> (n / 2)) & 0xff).count_ones()
            } else {
                0
            };
            let sign = if (chain + crossing) % 2 == 0 {
                1.0
            } else {
                -1.0
            };
            let phase = if bits & 1 == 0 {
                C::ONE
            } else {
                C::from_polar(1.0, FRAC_PI_4)
            };
            let got = dd.amplitude_wide(&bits.into()).unwrap();
            max_relative = max_relative.max((got / mag - sign * phase).norm());
        }
        let max_p = (0..n)
            .map(|i| (dd.probability_one(i).unwrap() - 0.5).abs())
            .fold(0.0, f64::max);
        let mut sampler = StdRng::seed_from_u64(53);
        for shot in shots {
            let mut expected = BasisIndex::default();
            for q in (0..n).rev() {
                expected.set_bit(q as u64, sampler.gen::<f64>() < 0.5);
            }
            assert_eq!(shot, expected);
        }
        assert!(max_p < 1e-10 && max_relative < 1e-10);
        println!("130,,,{max_relative:e},{max_p:e},64");
        return;
    }
    let mut dense = DenseOracle::new(n);
    for op in ops {
        apply_dense(&mut dense, op);
    }
    assert_eq!(shots, dense_shots(&dense, n));
    let (mut inner, mut norm, mut dense_norm) = (C::ZERO, 0.0, 0.0);
    let mut max_err = 0.0_f64;
    let mut probabilities = vec![0.0; n];
    for (i, &a) in dense.amplitudes.iter().enumerate() {
        let b = dd.amplitude_wide(&i.into()).unwrap();
        inner += a.conj() * b;
        norm += b.norm_sqr();
        dense_norm += a.norm_sqr();
        max_err = max_err.max((a - b).norm());
        for (q, p) in probabilities.iter_mut().enumerate() {
            if i & (1usize << q) != 0 {
                *p += a.norm_sqr();
            }
        }
    }
    let fidelity = inner.norm_sqr() / (norm * dense_norm);
    let max_p = (0..n)
        .map(|q| (dd.probability_one(q).unwrap() - probabilities[q]).abs())
        .fold(0.0, f64::max);
    assert!(
        (1.0 - fidelity).abs() < 1e-9
            && (1.0 - norm).abs() < 1e-9
            && max_err < 1e-9
            && max_p < 1e-9
    );
    println!(
        "{},{fidelity:.16},{max_err:e},,{max_p:e},64",
        dense.amplitudes.len()
    );
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let (n, ops) = circuit(&args[2], args[3].parse().unwrap());
    match args[1].as_str() {
        "check" => verify(&args[2], n, &ops),
        "trace" => {
            let mut dd = Diagram::zero(n);
            println!("0,{},{}", dd.node_count(), dd.allocated_nodes());
            for (i, op) in ops.iter().enumerate() {
                apply_qdd(&mut dd, op);
                println!("{},{},{}", i + 1, dd.node_count(), dd.allocated_nodes());
            }
        }
        "run" => {
            let mut heap = BackendHeap::default();
            let elapsed = if args[4] == "qdd" {
                let t = Instant::now();
                let state = heap.measure(|| {
                    let mut s = Diagram::zero(n);
                    for op in &ops {
                        apply_qdd(&mut s, op);
                    }
                    s
                });
                let ns = t.elapsed().as_nanos();
                black_box(&state);
                ns
            } else {
                assert_eq!(args[4], "dense");
                let t = Instant::now();
                let state = heap.measure(|| {
                    // Wide timing controls use the same dense kernels as the 16-wire oracle.
                    assert!(n <= 24, "dense timing control is limited to 24 wires");
                    let mut s = DenseOracle {
                        amplitudes: vec![C::ZERO; 1 << n],
                    };
                    s.amplitudes[0] = C::ONE;
                    for op in &ops {
                        apply_dense(&mut s, op);
                    }
                    s
                });
                let ns = t.elapsed().as_nanos();
                black_box(&state);
                ns
            };
            println!("{elapsed},{},{}", heap.live, heap.peak);
        }
        _ => panic!("expected run, trace or check"),
    }
}
