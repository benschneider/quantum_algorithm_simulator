//! Determinant encoding for a real CI matrix invariant under exchanging spin registers.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

use super::{Method, Preparation};

/// The caller supplies the normalized, signed determinant vector.
pub(super) fn candidate(values: &[f64]) -> Option<Preparation> {
    let dim = values.len().isqrt();
    if dim < 2 || dim * dim != values.len() {
        return None;
    }
    // Align the off-diagonal block so the split needs only the upper index bits.
    let off_diagonal = dim.next_power_of_two();
    let size = (off_diagonal + dim * (dim - 1) / 2).next_power_of_two();
    if size > values.len().next_power_of_two() / 2 {
        return None;
    }
    let mut weights = vec![0.; size];
    let mut addresses = vec![0; values.len()];
    let mut pair = off_diagonal;
    let mut projection_error_sq = 0.;
    for a in 0..dim {
        weights[a] = values[a * dim + a];
        addresses[a * dim + a] = a;
        for b in (a + 1)..dim {
            let forward = a * dim + b;
            let reverse = b * dim + a;
            let delta = values[forward] - values[reverse];
            projection_error_sq += 0.5 * delta * delta;
            // Signed amplitude of the normalized symmetric pair basis state.
            weights[pair] = (values[forward] + values[reverse]) * FRAC_1_SQRT_2;
            addresses[forward] = pair;
            addresses[reverse] = pair + size;
            pair += 1;
        }
    }
    // Absorb roundoff in eigenvectors of the same normalized spin state.
    if projection_error_sq > 1e-18 {
        return None;
    }

    let diagonal_support = weights[..dim].iter().any(|&weight| weight != 0.);
    let exchange_support = weights[off_diagonal..].iter().any(|&weight| weight != 0.);
    let pairs = super::compiler::compile(weights, "pair");
    let flag = pairs.num_qubits as u32;
    let mut circuit = Circuit::new(pairs.num_qubits + 1);
    circuit.steps = pairs.steps;
    circuit.sections = pairs.sections;
    let start = circuit.steps.len() + 1;
    if exchange_support {
        if diagonal_support {
            controlled_split(&mut circuit, flag, off_diagonal, size);
        } else {
            circuit.steps.push(vec![Operation::new(
                Gate::Ry,
                vec![flag],
                vec![FRAC_PI_2 as f32],
            )]);
        }
        super::section(&mut circuit, start, "Split exchanged spin pairs".into(),
            format!("Use q{flag} to share each off-diagonal coefficient equally between the two spin orderings."));
    }
    Some(Preparation {
        circuit,
        addresses,
        method: Method::SpinExchange,
    })
}

fn controlled_split(circuit: &mut Circuit, flag: u32, off_diagonal: usize, size: usize) {
    let first_control = off_diagonal.ilog2();
    let count = size / off_diagonal;

    // The flag angle is zero for the all-zero upper controls and pi/2 elsewhere.
    // Its Walsh coefficients are pi/2*(1-1/count) at zero, -pi/(2*count)
    // everywhere else. A cyclic Gray walk applies this exact multiplexed Ry.
    let nonzero_angle = -FRAC_PI_2 / count as f64;
    for j in 0..count {
        let angle = if j == 0 {
            FRAC_PI_2 + nonzero_angle
        } else {
            nonzero_angle
        };
        circuit.steps.push(vec![Operation::new(
            Gate::Ry,
            vec![flag],
            vec![angle as f32],
        )]);
        let k = (j + 1) % count;
        let changed = (j ^ (j >> 1)) ^ (k ^ (k >> 1));
        let control = first_control + changed.trailing_zeros();
        circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![control, flag], vec![])]);
    }
}
