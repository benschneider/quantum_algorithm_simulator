//! Physical basis support and one-wire marginals of a terminal Hadamard layer.
use super::{add_signature, Layer};
use crate::core::circuit::phase::{unit_phase, QuadraticPhase};
use num_complex::Complex64;

/// All other terminal Hadamards commute with measuring this target. Its
/// Z marginal after H therefore depends only on its own pre-H X expectation.
pub(super) fn marginals(form: &QuadraticPhase, targets: &[u32]) -> Vec<(f32, bool)> {
    targets
        .iter()
        .map(|&q| {
            let linear = form
                .linear()
                .iter()
                .find(|&&(v, _)| v == q)
                .map_or(0, |&(_, w)| w);
            let mut mean = unit_phase(linear);
            let mut varies = linear & 3 != 0;
            for &(a, b, w) in form.pairs() {
                if a == q || b == q {
                    mean *= (Complex64::ONE + unit_phase((2 * w) as u8)) * 0.5;
                    varies = true;
                }
            }
            (((1.0 - mean.re) * 0.5) as f32, varies)
        })
        .collect()
}

impl Layer {
    pub(in crate::core::grouped) fn probability_one(&self, local: usize) -> f32 {
        self.targets
            .iter()
            .position(|&q| q as usize == local)
            .map_or(0.5, |t| self.target_marginals[t].0)
    }

    /// The factor has a fixed physical wire map throughout its lifetime.
    pub(in crate::core::grouped) fn support(&self, wires: &[u32]) -> &(Vec<u32>, Option<u32>) {
        self.support_cache.get_or_init(|| {
            let varying = wires
                .iter()
                .enumerate()
                .filter_map(|(local, &wire)| {
                    let target = self.targets.iter().position(|&q| q as usize == local);
                    target
                        .is_none_or(|t| self.target_marginals[t].1)
                        .then_some(wire)
                })
                .min();
            (self.minimum(wires), varying)
        })
    }

    /// Only the incident quarter turns influence whether a conditional
    /// amplitude vanishes. Each exterior input adds one of 4^k signatures.
    fn minimum(&self, wires: &[u32]) -> Vec<u32> {
        if self.weights(0)[0] != 0 {
            return Vec::new();
        }
        let count = 1usize << (2 * self.targets.len());
        let mut exterior: Vec<_> = self
            .exterior
            .iter()
            .map(|&(q, s)| (wires[q as usize], s))
            .collect();
        exterior.sort_unstable_by_key(|&(q, _)| q);
        let mut reachable = vec![0u8];
        let mut predecessor = vec![None; count];
        for (wire, delta) in exterior {
            let old_count = reachable.len();
            // This bit is more significant than every earlier exterior bit.
            // A first witness is therefore minimal and never needs replacement.
            for i in 0..old_count {
                let old = reachable[i];
                let new = add_signature(old, delta);
                if new != 0 && predecessor[new as usize].is_none() {
                    predecessor[new as usize] = Some((old, wire));
                    reachable.push(new);
                }
            }
            if reachable.len() == count {
                break;
            }
        }

        // For fixed exterior bits, try target words in physical address order.
        let mut target_bits: Vec<_> = self
            .targets
            .iter()
            .enumerate()
            .map(|(t, &q)| (wires[q as usize], t))
            .collect();
        target_bits.sort_unstable();
        let mut words: Vec<_> = (0..1usize << target_bits.len()).collect();
        words.sort_unstable_by_key(|word| {
            target_bits
                .iter()
                .enumerate()
                .fold(0usize, |rank, (i, &(_, t))| rank | (((word >> t) & 1) << i))
        });
        reachable
            .into_iter()
            .map(|sig| {
                let weights = self.weights(sig);
                let word = *words
                    .iter()
                    .find(|&&w| weights[w] != 0)
                    .expect("unitary transform has occupied output");
                let mut address: Vec<_> = target_bits
                    .iter()
                    .filter_map(|&(q, t)| (word & (1 << t) != 0).then_some(q))
                    .collect();
                let mut current = sig;
                while let Some((prev, q)) = predecessor[current as usize] {
                    address.push(q);
                    current = prev;
                }
                address.sort_unstable_by(|a, b| b.cmp(a));
                address
            })
            .min()
            .expect("zero exterior assignment is reachable")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn support_marginals_and_reference_match_explicit_h_sums() {
        // Local and physical bit significance intentionally run in different orders.
        let wires = [2, 5, 1, 4, 0, 3];
        let n = wires.len();
        let mut generator = 119u64;
        let mut draw = || {
            generator = generator.wrapping_mul(6364136223846793005).wrapping_add(1);
            (generator >> 62) as u8
        };
        for k in 2..=4 {
            let targets = [4, 1, 3, 0][..k].to_vec();
            for trial in 0..40 {
                let linear: Vec<_> = (0..n)
                    .map(|_| if trial == 0 { 4 } else { 2 * draw() })
                    .collect();
                let mut pairs = Vec::new();
                for a in 0..n as u32 {
                    for b in a + 1..n as u32 {
                        let turn = draw() as i8;
                        if trial != 0 && turn != 0 && draw() < 2 {
                            pairs.push((a, b, turn));
                        }
                    }
                }
                let form = QuadraticPhase::new(linear.clone(), pairs.clone());
                let layer = Layer::new(&form, targets.clone());
                let mut occupied = Vec::new();
                let mut mass = [0u32; 6];
                for address in 0..1u32 << n {
                    let bit = |q: u32| (address >> wires[q as usize]) & 1;
                    let mut sum = Complex64::ZERO;
                    for input in 0..1u32 << k {
                        let input_bit = |q| {
                            targets
                                .iter()
                                .position(|&t| t == q)
                                .map_or_else(|| bit(q), |t| (input >> t) & 1)
                        };
                        let mut phase: u32 = linear
                            .iter()
                            .enumerate()
                            .map(|(q, &w)| input_bit(q as u32) * u32::from(w / 2))
                            .sum();
                        for &(a, b, w) in &pairs {
                            phase += input_bit(a) * input_bit(b) * w as u32;
                        }
                        for &t in &targets {
                            phase += 2 * input_bit(t) * bit(t);
                        }
                        sum += [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I]
                            [(phase & 3) as usize];
                    }
                    if sum != Complex64::ZERO {
                        occupied.push((address, sum));
                        for (local, m) in mass.iter_mut().enumerate() {
                            *m += bit(local as u32) * sum.norm_sqr() as u32;
                        }
                    }
                }

                let (minimum, varying) = layer.support(&wires);
                let first = minimum.iter().fold(0u32, |x, q| x | (1 << q));
                let (expected_first, value) = occupied[0];
                assert_eq!(first, expected_first);
                let varying_mask = occupied
                    .iter()
                    .fold(0u32, |m, &(address, _)| m | (expected_first ^ address));
                assert_eq!(
                    *varying,
                    (varying_mask != 0).then(|| varying_mask.trailing_zeros())
                );
                let bit = |q: u32| (first >> wires[q as usize]) & 1 != 0;
                let base = form.exponent(|q| !targets.contains(&q) && bit(q));
                assert!((layer.unit_phase(base, bit) - value / value.norm()).norm() < 1e-15);
                for (local, m) in mass.iter().enumerate() {
                    assert_eq!(
                        layer.probability_one(local),
                        *m as f32 / (1u32 << (n + k)) as f32
                    );
                }
            }
        }
    }
}
