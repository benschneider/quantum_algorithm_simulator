//! Sequential Born sampling from an open MPS in right-canonical form.
use crate::BasisIndex;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};

pub(super) fn sample_chain(
    canonical_prefix: &[DMatrix<Complex64>],
    suffix: &[DMatrix<Complex64>],
    sites: &[[usize; 2]],
    num_qubits: usize,
    shots: u32,
    seed: u64,
) -> Vec<BasisIndex> {
    if shots == 0 {
        return Vec::new();
    }
    // A right-isometric suffix gives each prefix probability as its squared norm.
    let mut rng = StdRng::seed_from_u64(seed);
    let mut prefix = Vec::new();
    let mut candidates = Vec::new();
    (0..shots)
        .map(|_| {
            let mut index = BasisIndex::ZERO;
            prefix.clear();
            prefix.push(Complex64::ONE);
            for (tensor, wires) in canonical_prefix.iter().chain(suffix).zip(sites) {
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
    use super::super::ColumnMps;
    use super::*;

    #[test]
    fn prepared_prefix_reuses_the_unchanged_suffix_and_restarts_each_seed() {
        use super::super::{BasisReadout, PairedSiteState};

        let mut left = DMatrix::zeros(4, 2);
        left[(0, 0)] = Complex64::from(0.5);
        left[(3, 1)] = Complex64::I * (3f64.sqrt() / 2.);
        let mut middle = DMatrix::zeros(8, 2);
        middle[(0, 0)] = Complex64::ONE;
        middle[(7, 1)] = Complex64::ONE;
        let mut right = DMatrix::zeros(8, 1);
        right[(0, 0)] = Complex64::ONE;
        right[(7, 0)] = Complex64::ONE;
        let source = ColumnMps::from_tensors(vec![left, middle, right]).unwrap();
        for center in 0..3 {
            let mut chain = source.clone();
            chain.move_center(center);
            let mut reference = chain.clone();
            reference.move_center(0);
            let state = PairedSiteState {
                state: chain,
                sites: vec![[5, 0], [4, 1], [2, 3]],
                basis_readout: BasisReadout::General,
                num_qubits: 6,
            };
            let sampler = state.prepare_sampler();
            let length = if center == 0 { 0 } else { center + 1 };
            assert_eq!(sampler.prefix.as_slice(), &reference.tensors()[..length]);
            assert_eq!(
                &state.state.tensors()[length..],
                &reference.tensors()[length..]
            );
            for (shots, seed) in [(0, 42), (97, 42), (33, 919), (97, 42)] {
                assert_eq!(
                    sampler.sample_wide(shots, seed),
                    sample_chain(&[], reference.tensors(), &state.sites, 6, shots, seed)
                );
            }
        }
    }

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
        let prefix = state.sampling_prefix();
        let suffix = &state.tensors()[prefix.len()..];
        assert!(sample_chain(&prefix, suffix, &sites, 4, 0, 53).is_empty());
        let samples = sample_chain(&prefix, suffix, &sites, 4, 4096, 53);
        assert_eq!(
            sample_chain(&prefix, suffix, &sites, 4, 16, 53),
            samples[..16]
        );
        let both = BasisIndex::from(9u32);
        assert!(samples.iter().all(|s| s == &BasisIndex::ZERO || s == &both));
        let frequency = samples.iter().filter(|s| **s == both).count() as f64 / 4096.;
        assert!((frequency - 0.75).abs() < 0.03, "{frequency}");
    }
}
