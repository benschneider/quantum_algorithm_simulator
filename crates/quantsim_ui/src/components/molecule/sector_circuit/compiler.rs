//! Synthesize conditional rotations on occupied prefixes of a real state.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};

/// Prepare signed real amplitudes at the given power-of-two register addresses.
/// Magnitudes can be unnormalized. Only exactly empty subtrees are unconstrained.
pub(in crate::components::molecule) fn compile(mut norms: Vec<f64>, noun: &str) -> Circuit {
    norms.resize(norms.len().next_power_of_two(), 0.);
    let mut branch = vec![None; norms.len() - 1];
    let mut width = norms.len();
    while width > 1 {
        let parents = width / 2;
        for node in 0..parents {
            let left = norms[2 * node];
            let right = norms[2 * node + 1];
            if left != 0. || right != 0. {
                branch[parents - 1 + node] = Some(2. * right.atan2(left));
            }
            norms[node] = left.hypot(right);
        }
        width = parents;
    }
    let qubits = norms.len().ilog2();
    let mut circuit = Circuit::new(qubits as usize);
    let max_parents = norms.len() / 2;
    let mut coefficients = vec![0.; max_parents];
    let mut evaluated = vec![0.; max_parents];
    let mut scratch = vec![None; max_parents];
    for layer in 0..qubits {
        let count = 1 << layer;
        let target = qubits - layer - 1;
        let coeff = &mut coefficients[..count];
        interpolate(
            &branch[count - 1..2 * count - 1],
            coeff,
            &mut evaluated[..count],
            &mut scratch,
        );
        let start = circuit.steps.len() + 1;
        let mut parity = 0;
        for i in 0..count {
            let mask = i ^ (i >> 1);
            if coeff[mask] == 0. {
                continue;
            }
            // X Ry(a) X = Ry(-a). The selected control parity supplies the
            // Walsh character's sign at every occupied parent address.
            change_parity(&mut circuit, target, parity ^ mask);
            parity = mask;
            circuit.steps.push(vec![Operation::new(
                Gate::Ry,
                vec![target],
                vec![coeff[mask] as f32],
            )]);
        }
        change_parity(&mut circuit, target, parity);
        if circuit.steps.len() >= start {
            super::section(&mut circuit, start, format!("Prepare {noun} bit q{target}"),
                format!("Set the signed amplitude weights for {noun} bit q{target}, conditioned on the higher bits."));
        }
    }
    circuit
}

fn change_parity(circuit: &mut Circuit, target: u32, mut difference: usize) {
    while difference != 0 {
        let bit = difference.trailing_zeros();
        circuit.steps.push(vec![Operation::new(
            Gate::CX,
            vec![target + 1 + bit, target],
            vec![],
        )]);
        difference &= difference - 1;
    }
}

/// Return Walsh coefficients and their full evaluations, filling unspecified
/// rows so the expansion has at most as many terms as constrained rows.
fn interpolate(
    samples: &[Option<f64>],
    coefficients: &mut [f64],
    evaluated: &mut [f64],
    scratch: &mut [Option<f64>],
) {
    if samples.len() == 1 {
        let value = samples[0].unwrap_or(0.);
        coefficients[0] = value;
        evaluated[0] = value;
        return;
    }
    if samples.iter().all(Option::is_none) {
        coefficients.fill(0.);
        evaluated.fill(0.);
        return;
    }
    let half = samples.len() / 2;
    let (lo, hi) = samples.split_at(half);
    let (even, odd) = coefficients.split_at_mut(half);
    let (even_values, odd_values) = evaluated.split_at_mut(half);
    let (child_samples, nested_scratch) = scratch.split_at_mut(half);
    // lo = even + odd, hi = even - odd. Only a fully specified pair
    // constrains the odd term. Every nonempty pair constrains the even term.
    for i in 0..half {
        child_samples[i] = lo[i].zip(hi[i]).map(|(a, b)| 0.5 * (a - b));
    }
    interpolate(child_samples, odd, odd_values, nested_scratch);
    for i in 0..half {
        child_samples[i] = match (lo[i], hi[i]) {
            (Some(a), Some(b)) => Some(0.5 * (a + b)),
            (Some(a), None) => Some(a - odd_values[i]),
            (None, Some(b)) => Some(b + odd_values[i]),
            (None, None) => None,
        };
    }
    interpolate(child_samples, even, even_values, nested_scratch);
    for i in 0..half {
        let sum = even_values[i];
        let difference = odd_values[i];
        even_values[i] = sum + difference;
        odd_values[i] = sum - difference;
    }
}
