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
                candidates.resize(right_dim, [Complex64::ZERO; 4]);
                let weights = contract_site(tensor, &prefix, &mut candidates);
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
                prefix.extend(candidates.iter().map(|values| values[digit] / norm));
            }
            index
        })
        .collect()
}

// Columns contain one contiguous left-bond slice for each of the four outcomes.
// Accumulate them together in the original left-bond order using one prefix load.
fn contract_site(
    tensor: &DMatrix<Complex64>,
    prefix: &[Complex64],
    candidates: &mut [[Complex64; 4]],
) -> [f64; 4] {
    let mut weights = [0.; 4];
    for (candidate, column) in candidates.iter_mut().zip(tensor.column_iter()) {
        let mut values = [Complex64::ZERO; 4];
        let mut chunks = column.as_slice().chunks_exact(prefix.len());
        let [a, b, c, d] = std::array::from_fn(|_| chunks.next().unwrap());
        for (i, &p) in prefix.iter().enumerate() {
            values[0] += p * a[i];
            values[1] += p * b[i];
            values[2] += p * c[i];
            values[3] += p * d[i];
        }
        *candidate = values;
        for (weight, value) in weights.iter_mut().zip(values) {
            *weight += value.norm_sqr();
        }
    }
    weights
}

#[cfg(test)]
mod tests {
    use super::super::ColumnMps;
    use super::*;

    #[test]
    fn joint_contraction_matches_each_scalar_candidate_and_weight() {
        let mut rng = StdRng::seed_from_u64(207);
        let mut complex = || Complex64::new(rng.gen_range(-1.0..1.0), rng.gen_range(-1.0..1.0));
        for (left, right) in [(1, 4), (4, 9), (13, 5), (16, 16), (7, 1)] {
            let prefix: Vec<_> = (0..left).map(|_| complex()).collect();
            let tensor = DMatrix::from_fn(4 * left, right, |_, _| complex());
            let mut candidates = vec![[Complex64::ZERO; 4]; right];
            let weights = contract_site(&tensor, &prefix, &mut candidates);
            for digit in 0..4 {
                let mut weight = 0.0;
                for r in 0..right {
                    let value: Complex64 = (0..left)
                        .map(|l| prefix[l] * tensor[(digit * left + l, r)])
                        .sum();
                    assert_eq!(candidates[r][digit].re.to_bits(), value.re.to_bits());
                    assert_eq!(candidates[r][digit].im.to_bits(), value.im.to_bits());
                    weight += value.norm_sqr();
                }
                assert_eq!(weights[digit].to_bits(), weight.to_bits());
            }
        }
    }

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
