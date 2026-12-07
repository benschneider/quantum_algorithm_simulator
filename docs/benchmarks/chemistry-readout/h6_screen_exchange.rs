//! Benchmark encoding for a real CI matrix invariant under exchanging spin registers.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

/// Returns a preparation and the address of each determinant in its original order.
pub fn candidate(values: &[f64]) -> Result<(Circuit, Vec<usize>), String> {
    let dim = values.len().isqrt();
    if dim < 2 || dim * dim != values.len() || !values.iter().all(|x| x.is_finite()) {
        return Err("Spin exchange requires a finite, square CI matrix.".into());
    }
    let norm: f64 = values.iter().map(|x| x * x).sum();
    if (norm - 1.).abs() > 1e-8 {
        return Err("Spin-exchange symmetry check requires a normalized CI vector.".into());
    }

    // Align the off-diagonal block so the split needs only the upper index bits.
    // For H6 this leaves 12 unused addresses between the 20 diagonal pairs
    // and the 190 off-diagonal pairs, within the same eight index wires.
    let off_diagonal = dim.next_power_of_two();
    let size = (off_diagonal + dim * (dim - 1) / 2).next_power_of_two();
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
    if projection_error_sq.sqrt() > 1e-9 {
        return Err("CI state exceeds the 1e-9 L2 spin-exchange symmetry tolerance.".into());
    }

    let pairs = super::compiler::compile(&weights, true);
    let flag = pairs.num_qubits as u32;
    let mut circuit = Circuit::new(pairs.num_qubits + 1);
    circuit.steps = pairs.steps;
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
    Ok((circuit, addresses))
}
