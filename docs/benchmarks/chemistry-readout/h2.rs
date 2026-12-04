//! Optimize the one-angle, two-determinant H2 singlet with one reusable Pauli plan.
use nalgebra::DMatrix;
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::paired_site::{ColumnMps, LocalExpectationPlan, LocalPauliTerm, Pauli},
    types::{Gate, Operation},
    BasisIndex,
};
use std::{
    env,
    f64::consts::{FRAC_PI_2, PI},
    fs,
};

type Matrix = DMatrix<Complex64>;

fn observables(plan: &LocalExpectationPlan, theta: f64) -> Vec<f64> {
    let mut state = ColumnMps::new(1);
    let real = |n, values: &[f64]| DMatrix::from_row_slice(n, n, values).map(Complex64::from);
    state.apply_one(0, 0, &real(2, &[0., 1., 1., 0.]));
    let (s, c) = (theta / 2.).sin_cos();
    state.apply_one(0, 1, &real(2, &[c, -s, s, c]));
    // apply_rung uses |wire 0,wire 1> order. Flip 0 when 1 is occupied.
    let cx = Matrix::from_fn(4, 4, |out, input| {
        Complex64::from(f64::from(out == (input ^ ((input & 1) << 1))))
    });
    state.apply_rung(0, &cx);
    let mut terms = vec![1.];
    terms.extend(plan.evaluate(&state).unwrap());
    terms
}

fn energy(terms: &[f64], weights: &[f64]) -> f64 {
    terms.iter().zip(weights).map(|(mean, w)| mean * w).sum()
}

fn main() {
    let path = env::args().nth(1).expect("Hamiltonian coefficient CSV");
    let table = fs::read_to_string(path).unwrap();
    use LocalPauliTerm::{One, Two};
    use Pauli::{X, Y, Z};
    let plan = LocalExpectationPlan::new(
        &[[0, 1]],
        &[
            One(0, Z),
            One(1, Z),
            Two(0, Z, 1, Z),
            Two(0, X, 1, X),
            Two(0, Y, 1, Y),
        ],
    )
    .unwrap();
    // A single Ry makes E(theta) = a + b cos(theta) + c sin(theta).
    // These three reusable circuit evaluations determine the minimum per geometry.
    let basis = [0., PI, FRAC_PI_2].map(|theta| observables(&plan, theta));
    let addresses: Vec<BasisIndex> = (0..4u8).map(Into::into).collect();
    for line in table.lines().skip(1) {
        let values: Vec<f64> = line.split(',').map(|v| v.parse().unwrap()).collect();
        assert_eq!(values.len(), 7);
        let weights = &values[1..];
        let [e0, epi, ehalf] = basis.each_ref().map(|terms| energy(terms, weights));
        let cosine = (e0 - epi) / 2.;
        let sine = ehalf - (e0 + epi) / 2.;
        let theta = (-sine).atan2(-cosine);
        let terms = observables(&plan, theta);
        let e = energy(&terms, weights);

        // Separately submit the gates to circuit-level dispatch, preserving its f32 angles.
        let mut circuit = Circuit::new(2);
        circuit.steps = vec![
            vec![
                Operation::new(Gate::X, vec![0], vec![]),
                Operation::new(Gate::Ry, vec![1], vec![theta as f32]),
            ],
            vec![Operation::new(Gate::CX, vec![1, 0], vec![])],
        ];
        let batch = circuit
            .amplitudes_prefix(circuit.steps.len(), &addresses)
            .unwrap();
        print!(
            "{:.2},{theta:.16},{e0:.16},{e:.17e},{:?}",
            values[0],
            batch.method()
        );
        for term in &terms {
            print!(",{term:.16}");
        }
        for z in batch.amplitudes() {
            print!(",{:.17e},{:.17e}", z.re, z.im);
        }
        println!();
    }
}
