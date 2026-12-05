use super::{rotation_factors, LocalPauliTerm, Pauli, LAYERS, X_COEFFICIENT};
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};

const BATCHES: usize = 8;
const SHOTS: u32 = 256;

fn circuit(n: usize, theta: f64) -> Circuit {
    let mut circuit = Circuit::new(n);
    for layer in 0..LAYERS {
        let mut ry = Vec::with_capacity(n);
        let mut rz = Vec::with_capacity(n);
        for q in 0..n {
            let (s, c, phase) = rotation_factors(q, layer, theta);
            ry.push(Operation::new(
                Gate::Ry,
                vec![q as u32],
                vec![(2.0 * s.atan2(c)) as f32],
            ));
            rz.push(Operation::new(
                Gate::Rz,
                vec![q as u32],
                vec![phase.arg() as f32],
            ));
        }
        circuit.steps.extend([ry, rz]);
        for start in 0..2 {
            circuit.steps.push(
                (start..n - 1)
                    .step_by(2)
                    .map(|q| Operation::new(Gate::CZ, vec![q as u32, q as u32 + 1], vec![]))
                    .collect(),
            );
        }
    }
    circuit
}

// Each shot estimates the sum of all mutually commuting terms in its basis.
fn value(n: usize, x: bool, word: u128) -> f64 {
    if x {
        X_COEFFICIENT * (n as f64 - 2.0 * f64::from(word.count_ones()))
    } else {
        let bonds = (1u128 << (n - 1)) - 1;
        2.0 * f64::from(((word ^ (word >> 1)) & bonds).count_ones()) - (n - 1) as f64
    }
}

fn estimate(n: usize, x: bool, mut sample: impl FnMut(u64) -> Vec<u128>) -> (f64, f64) {
    let mut sum = 0.0;
    let mut squares = 0.0;
    for batch in 0..BATCHES {
        let seed = 42 + 117 * (2 * batch as u64 + u64::from(x));
        for word in sample(seed) {
            let v = value(n, x, word);
            sum += v;
            squares += v * v;
        }
    }
    let count = (BATCHES as u32 * SHOTS) as f64;
    (
        sum / count,
        (squares - sum * sum / count) / ((count - 1.0) * count),
    )
}

fn measure(state: CompactState, n: usize, x: bool) -> (&'static str, f64, f64, f64) {
    match state {
        CompactState::Grouped(s) => {
            assert!(n <= 8, "enumeration is only for the small reference");
            let exact = (0..1u128 << n)
                .map(|w| value(n, x, w) * s.amplitude(w).unwrap().norm_sqr())
                .sum();
            let (mean, variance) = estimate(n, x, |seed| s.sample(SHOTS, seed));
            ("grouped", exact, mean, variance)
        }
        CompactState::PairedSite(s) => {
            let (terms, coefficient): (Vec<_>, _) = if x {
                (
                    (0..n).map(|q| LocalPauliTerm::One(q, Pauli::Z)).collect(),
                    X_COEFFICIENT,
                )
            } else {
                (
                    (0..n - 1)
                        .map(|q| LocalPauliTerm::Two(q, Pauli::Z, q + 1, Pauli::Z))
                        .collect(),
                    -1.0,
                )
            };
            let exact = coefficient
                * s.local_expectations(&s.local_expectation_plan(&terms).unwrap())
                    .unwrap()
                    .iter()
                    .sum::<f64>();
            let sampler = s.prepare_sampler();
            let (mean, variance) = estimate(n, x, |seed| {
                sampler
                    .sample_wide(SHOTS, seed)
                    .iter()
                    .map(|v| u128::try_from(v).unwrap())
                    .collect()
            });
            ("paired-site", exact, mean, variance)
        }
        _ => panic!("unexpected Ising circuit backend"),
    }
}

pub(super) fn run() {
    println!("qubits,theta,batches_per_basis,shots_per_batch,z_backend,x_backend,exact_energy,max_exact_basis_error,sampled_energy,standard_error,error_in_standard_errors");
    for n in [8, 64] {
        let (layout, terms) = super::layout_and_terms(n);
        let plan = super::LocalExpectationPlan::new(&layout, &terms).unwrap();
        for theta in [0.37, 0.91, 1.40] {
            let expected = plan.evaluate(&super::prepare(n, theta)).unwrap();
            let mut ref_x = 0.0;
            let mut ref_z = 0.0;
            for (term, exp) in terms.iter().zip(expected) {
                match term {
                    LocalPauliTerm::One(..) => ref_x += X_COEFFICIENT * exp,
                    LocalPauliTerm::Two(..) => ref_z -= exp,
                }
            }
            let exact = ref_x + ref_z;
            let mut circuit = circuit(n, theta);
            let z = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
            let (z_backend, z_exact, z_mean, z_var) = measure(z, n, false);
            circuit.steps.push(
                (0..n)
                    .map(|q| Operation::new(Gate::H, vec![q as u32], vec![]))
                    .collect(),
            );
            let x = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
            let (x_backend, x_exact, x_mean, x_var) = measure(x, n, true);
            let max_basis_error = (x_exact - ref_x).abs().max((z_exact - ref_z).abs());
            assert!(max_basis_error < 1e-5);
            let sampled = z_mean + x_mean;
            let se = (z_var + x_var).sqrt();
            let error = (sampled - exact) / se;
            println!("{n},{theta},{BATCHES},{SHOTS},{z_backend},{x_backend},{exact:.10},{max_basis_error:.3e},{sampled:.10},{se:.10},{error:.5}");
            assert!(error.abs() <= 6.0);
        }
    }
}
