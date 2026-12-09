//! Sample a pure MPS across an arbitrary bipartition, keeping the complement coherent.
use super::{BasisIndex, Complex64, DMatrix, PairedSiteState};
use rand::{rngs::StdRng, Rng, SeedableRng};

/// Monte Carlo estimate of the reduced-state purity Tr(ρ²).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PurityEstimate {
    pub purity: f64,
    /// Sample standard deviation of the pair scores divided by sqrt(pairs).
    /// This can be zero if a finite sample misses rare outcomes.
    pub standard_error: f64,
    /// Number of independent pairs evaluated. Zero for the exact trivial cut.
    pub pairs: u32,
}

impl PurityEstimate {
    /// One-sided 95% upper confidence limit from the Chernoff bound for
    /// independent scores in [0, 1]. This remains informative when all sampled
    /// scores are zero. For a preselected cut and bond rank k, the maximum
    /// achievable squared overlap across that cut is at most
    /// `min(1, sqrt(k * upper_purity_95()))` at the same confidence.
    pub fn upper_purity_95(&self) -> f64 {
        let mean = self.purity;
        if self.pairs == 0 || mean >= 1. {
            return 1.;
        }
        let threshold = 20_f64.ln() / f64::from(self.pairs);
        if mean == 0. {
            return -(-threshold).exp_m1();
        }
        // Invert D(mean || upper) = -ln(0.05) / pairs. Bernoulli KL is
        // monotone to the right of the observed mean. Return the upper bracket.
        let (mut low, mut high) = (mean, 1.);
        for _ in 0..64 {
            let u = low + (high - low) / 2.;
            if u == low || u == high {
                break;
            }
            let kl = mean * (mean.ln() - u.ln()) + (1. - mean) * ((-mean).ln_1p() - (-u).ln_1p());
            if kl < threshold {
                low = u;
            } else {
                high = u;
            }
        }
        high
    }
}

impl PairedSiteState {
    /// Estimate the purity of any subset of logical wires of this pure MPS.
    ///
    /// Given two independent Born outcomes on the selected wires, coherently
    /// sum over the remaining wires and return their conditional states' squared
    /// overlap. Its expectation equals the purity of either side of the cut.
    /// At least two pairs are required for a standard error. Each pair takes
    /// O(sites × bond³) work and O(bond²) contraction scratch in addition to
    /// a prepared sampler. Empty and full subsets have purity one.
    pub fn estimate_subsystem_purity(
        &self,
        wires: &[usize],
        pairs: u32,
        seed: u64,
    ) -> Result<PurityEstimate, &'static str> {
        if pairs < 2 {
            return Err("purity estimation requires at least two pairs");
        }
        let mut selected = vec![false; self.num_qubits];
        for &wire in wires {
            let bit = selected.get_mut(wire).ok_or("purity wire out of range")?;
            if std::mem::replace(bit, true) {
                return Err("duplicate purity wire");
            }
        }
        if wires.is_empty() || wires.len() == self.num_qubits {
            return Ok(PurityEstimate {
                purity: 1.,
                standard_error: 0.,
                pairs: 0,
            });
        }
        let masks: Vec<_> = self
            .sites
            .iter()
            .map(|&[a, b]| {
                usize::from(selected.get(a) == Some(&true))
                    | (usize::from(selected.get(b) == Some(&true)) << 1)
            })
            .collect();
        let sampler = self.prepare_sampler();
        let mut rng = StdRng::seed_from_u64(seed);
        let (mut mean, mut m2, mut n) = (0., 0., 0u32);
        while n < pairs {
            let count = (pairs - n).min(64);
            let draws = sampler.sample_wide(2 * count, rng.gen());
            for [a, b] in draws.as_chunks::<2>().0 {
                let value = self.conditional_overlap(&masks, a, b)?;
                n += 1;
                let delta = value - mean;
                mean += delta / f64::from(n);
                m2 += delta * (value - mean);
            }
        }
        Ok(PurityEstimate {
            purity: mean,
            standard_error: (m2 / f64::from(n - 1) / f64::from(n)).sqrt(),
            pairs,
        })
    }

    fn conditional_overlap(
        &self,
        masks: &[usize],
        a: &BasisIndex,
        b: &BasisIndex,
    ) -> Result<f64, &'static str> {
        let mut aa = DMatrix::identity(1, 1);
        let mut bb = aa.clone();
        let mut ab = aa.clone();
        for ((tensor, wires), &mask) in self.state.tensors().iter().zip(&self.sites).zip(masks) {
            let label = |x: &BasisIndex| {
                (usize::from(x.bit(wires[0] as u64)) | (usize::from(x.bit(wires[1] as u64)) << 1))
                    & mask
            };
            let (x, y) = (label(a), label(b));
            aa = transfer(tensor, &aa, mask, x, x);
            bb = transfer(tensor, &bb, mask, y, y);
            ab = transfer(tensor, &ab, mask, x, y);
            // These positive scales cancel from the final normalized overlap.
            // Applying them at each site also handles strings with Born mass < f64::MIN_POSITIVE.
            let (p, q) = (aa.trace().re, bb.trace().re);
            if !(p > 0. && q > 0. && p.is_finite() && q.is_finite()) {
                return Err("invalid Born-conditioned MPS norm");
            }
            aa.unscale_mut(p);
            bb.unscale_mut(q);
            ab.unscale_mut(p.sqrt() * q.sqrt());
        }
        let value = ab[(0, 0)].norm_sqr();
        if !value.is_finite() || value > 1. + 1e-9 {
            return Err("invalid normalized conditional overlap");
        }
        Ok(value.min(1.))
    }
}

// Contract the same unmeasured bits on both copies and fix measured bits independently.
fn transfer(
    tensor: &DMatrix<Complex64>,
    env: &DMatrix<Complex64>,
    mask: usize,
    x: usize,
    y: usize,
) -> DMatrix<Complex64> {
    let left = tensor.nrows() / 4;
    let mut out = DMatrix::zeros(tensor.ncols(), tensor.ncols());
    for free in (0..4).filter(|d| d & mask == 0) {
        let bra = tensor.rows((x | free) * left, left);
        let ket = tensor.rows((y | free) * left, left);
        out += bra.adjoint() * (env * ket);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::paired_site::{BasisReadout, ColumnMps};

    fn state(
        tensors: Vec<DMatrix<Complex64>>,
        sites: Vec<[usize; 2]>,
        num_qubits: usize,
    ) -> PairedSiteState {
        PairedSiteState {
            state: ColumnMps::from_tensors(tensors).unwrap(),
            basis_readout: BasisReadout::General,
            sites,
            num_qubits,
        }
    }

    #[test]
    fn confidence_bound_covers_rare_unseen_contributions() {
        let estimate = |purity, pairs| PurityEstimate {
            purity,
            standard_error: 0.,
            pairs,
        };
        let upper = estimate(0., 1000).upper_purity_95();
        assert!(((1. - upper).powi(1000) - 0.05).abs() < 1e-13);
        assert!((32. * upper).sqrt() < 1.);
        assert_eq!(estimate(1., 10).upper_purity_95(), 1.);
        assert_eq!(estimate(1., 0).upper_purity_95(), 1.);
        let upper = estimate(0.5, 20).upper_purity_95();
        // For mean 1/2, exp(-n D(1/2 || u)) = (4u(1-u))^(n/2).
        assert!(upper > 0.5 && ((4. * upper * (1. - upper)).powi(10) - 0.05).abs() < 1e-13);
    }

    #[test]
    fn separated_bell_legs_and_invalid_requests() {
        let bell = DMatrix::from_column_slice(
            4,
            1,
            &[0.5_f64.sqrt(), 0., 0., 0.5_f64.sqrt()].map(Complex64::from),
        );
        let s = state(vec![bell.clone(), bell], vec![[3, 1], [2, 0]], 4);
        let both = s.estimate_subsystem_purity(&[1, 3], 256, 21).unwrap();
        assert!((both.purity - 1.).abs() < 1e-12 && both.standard_error < 1e-12);
        let across = s.estimate_subsystem_purity(&[0, 1], 2048, 21).unwrap();
        assert_eq!(
            across,
            s.estimate_subsystem_purity(&[1, 0], 2048, 21).unwrap()
        );
        assert_eq!(across.pairs, 2048);
        assert!((across.purity - 0.25).abs() < 5. * across.standard_error);
        for cut in [&[][..], &[0, 1, 2, 3]] {
            let result = s.estimate_subsystem_purity(cut, 2, 0).unwrap();
            assert_eq!(
                (result.purity, result.standard_error, result.pairs),
                (1., 0., 0)
            );
        }
        assert!(s.estimate_subsystem_purity(&[4], 2, 0).is_err());
        assert!(s.estimate_subsystem_purity(&[1, 1], 2, 0).is_err());
        assert!(s.estimate_subsystem_purity(&[1], 1, 0).is_err());
    }

    #[test]
    fn public_planner_bell_sampler_respects_a_permuted_cut() {
        use crate::{
            circuit::Circuit,
            core::compact::CompactState,
            types::{Gate, Operation},
        };
        let mut circuit = Circuit::new(6);
        for [a, b] in [[4, 1], [0, 5], [3, 2]] {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![a], vec![])]);
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
        }
        for pair in [[4, 0], [0, 3]] {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CZPow, pair.to_vec(), vec![0.25])]);
        }
        let CompactState::PairedSite(state) =
            circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("expected paired-site state");
        };
        assert!(matches!(state.basis_readout, BasisReadout::BellPairs));
        // Choosing one bit per Bell pair leaves orthogonal complement labels
        // even after the diagonal bridges. Each of their eight masses is 1/8.
        let estimate = state
            .estimate_subsystem_purity(&[0, 1, 2], 4096, 172)
            .unwrap();
        assert!((estimate.purity - 0.125).abs() < 5. * estimate.standard_error);
    }

    #[test]
    fn complex_noncontiguous_odd_cut_matches_dense_partial_trace() {
        let mut rng = StdRng::seed_from_u64(115);
        let mut tensor = |left: usize, right: usize| {
            DMatrix::from_fn(4 * left, right, |_, _| {
                Complex64::new(rng.gen_range(-1.0..1.), rng.gen_range(-1.0..1.))
            })
        };
        let mut tensors = vec![tensor(1, 3), tensor(3, 3), tensor(3, 1)];
        // q5 is the padded second leg.
        tensors[2].rows_mut(6, 6).fill(Complex64::ZERO);
        let s = state(tensors, vec![[2, 0], [4, 1], [3, 5]], 5);
        let mut matrix = DMatrix::zeros(4, 8);
        for i in 0..32u8 {
            let a = ((i & 1) | ((i >> 2) & 2)) as usize;
            let b = (((i >> 1) & 3) | ((i >> 2) & 4)) as usize;
            matrix[(a, b)] = s.amplitude_wide(&i.into()).unwrap();
        }
        matrix.unscale_mut(matrix.norm());
        let rho = &matrix * matrix.adjoint();
        let expected = rho.norm_squared();
        let mut weighted = 0.;
        for a in 0..4u8 {
            for b in 0..4u8 {
                let address = |label: u8| BasisIndex::from((label & 1) | ((label & 2) << 2));
                let value = s
                    .conditional_overlap(&[2, 0, 1], &address(a), &address(b))
                    .unwrap();
                weighted +=
                    value * rho[(a as usize, a as usize)].re * rho[(b as usize, b as usize)].re;
            }
        }
        assert!((weighted - expected).abs() < 1e-12);
        let estimate = s.estimate_subsystem_purity(&[3, 0], 512, 19).unwrap();
        assert!((estimate.purity - expected).abs() < 5. * estimate.standard_error);
    }

    #[test]
    fn rare_labels_on_a_wide_product_have_unit_overlap() {
        // Conditioning on one plus-state wire per site gives mass 2^-1100.
        let n = 1100;
        let tensor = DMatrix::from_element(4, 1, Complex64::from(0.5));
        let s = state(
            vec![tensor; n],
            (0..n).map(|i| [2 * i, 2 * i + 1]).collect(),
            2 * n,
        );
        let wires: Vec<_> = (0..2 * n).step_by(2).collect();
        let result = s.estimate_subsystem_purity(&wires, 2, 2).unwrap();
        assert!((result.purity - 1.).abs() < 1e-12);
    }
}
