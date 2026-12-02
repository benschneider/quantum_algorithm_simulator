//! Sequential Born sampling from an open MPS in right-canonical form.
use super::ColumnMps;
use crate::BasisIndex;
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};

pub(super) fn sample_chain(
    state: &ColumnMps,
    sites: &[[usize; 2]],
    num_qubits: usize,
    shots: u32,
    seed: u64,
) -> Vec<BasisIndex> {
    if shots == 0 {
        return Vec::new();
    }
    // An isometric suffix gives each candidate prefix probability as its
    // squared vector norm. One QR sweep serves every shot in this call.
    let mut state = state.clone();
    state.move_center(0);
    let mut rng = StdRng::seed_from_u64(seed);
    let mut prefix = Vec::new();
    let mut candidates = Vec::new();
    (0..shots)
        .map(|_| {
            let mut index = BasisIndex::ZERO;
            prefix.clear();
            prefix.push(Complex64::ONE);
            for (tensor, wires) in state.tensors().iter().zip(sites) {
                let right_dim = tensor.ncols();
                let left_dim = prefix.len();
                candidates.resize(4 * right_dim, Complex64::ZERO);
                let mut weights = [0.; 4];
                for (digit, candidate) in candidates.chunks_exact_mut(right_dim).enumerate() {
                    for (right, value) in candidate.iter_mut().enumerate() {
                        let column = tensor.column(right);
                        let coefficients =
                            &column.as_slice()[digit * left_dim..(digit + 1) * left_dim];
                        *value = prefix.iter().zip(coefficients).map(|(p, a)| p * a).sum();
                        weights[digit] += value.norm_sqr();
                    }
                }
                let total: f64 = weights.iter().sum();
                let mut draw = rng.gen::<f64>() * total;
                let digit = weights
                    .iter()
                    .position(|&weight| {
                        if draw < weight {
                            true
                        } else {
                            draw -= weight;
                            false
                        }
                    })
                    .unwrap_or_else(|| weights.iter().rposition(|&w| w > 0.).unwrap());

                for (leg, &wire) in wires.iter().enumerate() {
                    if wire < num_qubits && digit & (1 << leg) != 0 {
                        index.set_bit(wire as u64, true);
                    }
                }
                // Normalize after every site, including very wide registers
                // whose full basis probabilities could underflow.
                let norm = weights[digit].sqrt();
                prefix.clear();
                prefix.extend(
                    candidates[digit * right_dim..(digit + 1) * right_dim]
                        .iter()
                        .map(|v| v / norm),
                );
            }
            index
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::DMatrix;

    #[test]
    fn nonuniform_conditional_shots_respect_wire_mapping_and_seed() {
        // Amplitudes 1/2 and i*sqrt(3)/2 on correlated outcomes.
        let mut first = DMatrix::zeros(4, 2);
        first[(0, 0)] = Complex64::from(0.5);
        first[(1, 1)] = Complex64::I * (3f64.sqrt() / 2.);
        let mut last = DMatrix::zeros(8, 1);
        last[(0, 0)] = Complex64::ONE;
        last[(2 * 2 + 1, 0)] = Complex64::ONE;
        let state = ColumnMps::from_tensors(vec![first, last]).unwrap();
        let sites = [[3, 1], [2, 0]];
        assert!(sample_chain(&state, &sites, 4, 0, 53).is_empty());
        let samples = sample_chain(&state, &sites, 4, 4096, 53);
        assert_eq!(sample_chain(&state, &sites, 4, 16, 53), samples[..16]);
        let both = BasisIndex::from(9u32);
        assert!(samples.iter().all(|s| s == &BasisIndex::ZERO || s == &both));
        let frequency = samples.iter().filter(|s| **s == both).count() as f64 / 4096.;
        assert!((frequency - 0.75).abs() < 0.03, "{frequency}");
    }
}
