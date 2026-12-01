//! Native worker for random-local-wide.py. Input rows are H-or-Ry, Rz, edge phase.
use nalgebra::DMatrix;
use num_complex::Complex64 as C;
use quantsim_core::{
    circuit::{Circuit, RunOptions},
    core::{
        compact::CompactState,
        paired_site::{ColumnMps, LocalExpectationPlan, LocalPauliTerm, Pauli},
    },
    types::{Gate, Operation},
};
use std::{env, fs, time::Instant};
fn leg(q: usize) -> usize {
    q % 2 ^ (q / 2 % 2)
}
fn main() {
    let args: Vec<_> = env::args().collect();
    let text = fs::read_to_string(&args[2]).unwrap();
    let rows: Vec<[f32; 3]> = text
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    let n = rows.len();
    let qs = [0, n / 2, n - 1];
    let terms: Vec<_> = qs
        .iter()
        .map(|&q| LocalPauliTerm::One(q, Pauli::X))
        .collect();
    let mut circuit = Circuit::new(n);
    for layer in 0..3 {
        for (q, &[theta, phi, edge]) in rows.iter().enumerate() {
            let (gate, targets, params) = match layer {
                0 if theta == 0. => (Gate::H, vec![q as u32], vec![]),
                0 => (Gate::Ry, vec![q as u32], vec![theta]),
                1 => (Gate::Rz, vec![q as u32], vec![phi]),
                _ if q + 1 < n => (Gate::CRz, vec![q as u32, q as u32 + 1], vec![edge]),
                _ => continue,
            };
            circuit
                .steps
                .push(vec![Operation::new(gate, targets, params)]);
        }
    }
    let t = Instant::now();
    let (values, bond) = match args[1].as_str() {
        "auto" => {
            let CompactState::PairedSite(m) =
                circuit.run_compact_prefix(circuit.steps.len()).unwrap()
            else {
                panic!("unexpected automatic route")
            };
            (
                m.local_expectations(&m.local_expectation_plan(&terms).unwrap())
                    .unwrap(),
                m.max_bond(),
            )
        }
        "dense" => {
            let result = circuit.run(&RunOptions {
                shots: None,
                rng_seed: None,
                snapshot_state_per_step: false,
            });
            assert!(result.diagnostics.is_empty());
            let state = result.final_state_vector.unwrap();
            let x = qs
                .iter()
                .map(|q| {
                    let mask = 1 << q;
                    state
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| i & mask == 0)
                        .map(|(i, a)| {
                            let b = state[i | mask];
                            2. * (f64::from(a.re) * f64::from(b.re)
                                + f64::from(a.im) * f64::from(b.im))
                        })
                        .sum()
                })
                .collect();
            (x, 0)
        }
        "mps" => {
            let mut m = ColumnMps::new(n / 2);
            for (q, &[theta, _, _]) in rows.iter().enumerate() {
                let (s, c) = (f64::from(theta) / 2.).sin_cos();
                let arr = if theta == 0. {
                    let h = std::f64::consts::FRAC_1_SQRT_2;
                    [h, h, h, -h]
                } else {
                    [c, -s, s, c]
                };
                m.apply_one(
                    q / 2,
                    leg(q),
                    &DMatrix::from_row_slice(2, 2, &arr.map(C::from)),
                );
            }
            for (q, &[_, phi, _]) in rows.iter().enumerate() {
                let p = C::from_polar(1., f64::from(phi) / 2.);
                m.apply_one(
                    q / 2,
                    leg(q),
                    &DMatrix::from_diagonal(&nalgebra::DVector::from_vec(vec![p.conj(), p])),
                );
            }
            for (q, &[_, _, edge]) in rows[..n - 1].iter().enumerate() {
                let mut g = DMatrix::identity(4, 4);
                g[(3, 3)] = C::from_polar(1., f64::from(edge));
                if q % 2 == 0 {
                    m.apply_rung(q / 2, &g)
                } else {
                    m.apply_leg(q / 2, leg(q), &g).unwrap()
                }
            }
            let layout: Vec<_> = (0..n / 2)
                .map(|i| [2 * i + i % 2, 2 * i + 1 - i % 2])
                .collect();
            (
                LocalExpectationPlan::new(&layout, &terms)
                    .unwrap()
                    .evaluate(&m)
                    .unwrap(),
                m.bonds().into_iter().max().unwrap(),
            )
        }
        m => panic!("unknown {m}"),
    };
    println!(
        "{} {} {} {} {}",
        t.elapsed().as_secs_f64(),
        bond,
        values[0],
        values[1],
        values[2]
    );
}
