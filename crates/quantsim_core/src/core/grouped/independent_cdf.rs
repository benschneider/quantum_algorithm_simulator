//! Factor-local, ordered probability diagrams for independent terminal Hadamards.
use super::independent_sum::{Branch, RoundedCdf, SumDag};
use crate::core::circuit::phase::QuadraticPhase;
use rand::{rngs::StdRng, Rng};
use std::collections::HashMap;

// For one fixed exterior assignment, 2 P(output | exterior) is 0, 1 or 2.
struct TargetWeight {
    output: u64,
    odd: u64,
    twos: u64,
    sign: u8,
}

impl TargetWeight {
    fn scope(&self) -> u64 {
        self.output | self.odd | self.twos
    }

    fn phase(&self, address: u64) -> u8 {
        (self.sign
            + 2 * u8::from(address & self.output != 0)
            + (address & self.odd).count_ones() as u8
            + 2 * (address & self.twos).count_ones() as u8)
            & 3
    }
}

fn packed_index(address: u64, mut mask: u64) -> usize {
    let mut index = 0;
    let mut rank = 1;
    while mask != 0 {
        let bit = mask & mask.wrapping_neg();
        if address & bit != 0 {
            index |= rank;
        }
        rank <<= 1;
        mask ^= bit;
    }
    index
}

fn diagram(width: usize, factors: &[TargetWeight], budget: &mut usize) -> Option<SumDag> {
    let mut ending: Vec<Vec<&TargetWeight>> = (0..width).map(|_| Vec::new()).collect();
    for factor in factors {
        ending[factor.scope().trailing_zeros() as usize].push(factor);
    }
    let zero = Branch { node: 0, shift: 0 };
    let one = Branch { node: 1, shift: 0 };
    let mut previous = vec![one];
    let mut previous_scope = 0;
    let mut nodes = Vec::new();
    for (q, newly_fixed) in ending.iter().enumerate() {
        let bit = 1u64 << q;
        // Bits above q influence the low-address subtree only if a factor
        // crosses the cut. Keep exactly those bits in the table.
        let scope = newly_fixed
            .iter()
            .fold(previous_scope, |m, f| m | f.scope())
            & !(2 * bit - 1);
        let size = 1usize.checked_shl(scope.count_ones())?;
        *budget = budget.checked_sub(size)?;
        let mut next = Vec::with_capacity(size);
        let mut intern = HashMap::new();
        let mut high = 0u64;
        for _ in 0..size {
            let branches = [high, high | bit].map(|address| {
                let mut branch = previous[packed_index(address, previous_scope)];
                if branch.node != 0 {
                    for factor in newly_fixed {
                        match factor.phase(address) {
                            0 => branch.shift += 1,
                            2 => return zero,
                            _ => {}
                        }
                    }
                }
                branch
            });
            // Lift the common power of two onto the incoming edge. Equivalent
            // subtrees then share a node even if they have different scales.
            let shift = branches
                .iter()
                .filter(|b| b.node != 0)
                .map(|b| b.shift)
                .min();
            let branch = if let Some(shift) = shift {
                let children = branches.map(|mut b| {
                    if b.node != 0 {
                        b.shift -= shift;
                    }
                    b
                });
                let node = *intern.entry(children).or_insert_with(|| {
                    nodes.push(children);
                    nodes.len() + 1 // 0 is zero, 1 is the unit leaf.
                });
                Branch { node, shift }
            } else {
                zero
            };
            next.push(branch);
            // Next assignment in packed-index order, leaving other bits clear.
            high = high.wrapping_sub(scope) & scope;
        }
        previous = next;
        previous_scope = scope;
    }
    Some(SumDag {
        nodes,
        root: previous[0],
    })
}

fn target_weights(form: &QuadraticPhase, targets: &[u32]) -> Option<Vec<TargetWeight>> {
    let target_mask = targets.iter().fold(0, |m, &q| m | (1u64 << q));
    targets
        .iter()
        .map(|&q| {
            let mut weight = TargetWeight {
                output: 1u64 << q,
                sign: form
                    .linear()
                    .iter()
                    .find(|&&(wire, _)| wire == q)
                    .map_or(0, |&(_, phase)| phase / 2),
                odd: 0,
                twos: 0,
            };
            for &(a, b, turn) in form.pairs() {
                let other = if a == q {
                    b
                } else if b == q {
                    a
                } else {
                    continue;
                };
                let bit = 1u64 << other;
                if target_mask & bit != 0 {
                    return None;
                }
                if turn & 1 != 0 {
                    weight.odd |= bit;
                }
                if turn & 2 != 0 {
                    weight.twos |= bit;
                }
            }
            Some(weight)
        })
        .collect()
}

#[derive(Clone, Debug)]
pub(super) struct IndependentCdf {
    cdf: RoundedCdf,
    final_component: f64,
}

impl IndependentCdf {
    pub(super) fn new(
        form: &QuadraticPhase,
        width: usize,
        targets: &[u32],
        mut component: f64,
    ) -> Option<Self> {
        if width > f64::MANTISSA_DIGITS as usize || !component.is_finite() || component <= 0.0 {
            return None;
        }
        let factors = target_weights(form, targets)?;
        // Bound work across all H prefixes; a poor address ordering can
        // expose many controls across a single cut even in a tree.
        let mut budget = 1 << 16;
        for k in 1..=factors.len() {
            let dag = diagram(width, &factors[..k], &mut budget)?;
            // The dense H kernel first multiplies by its f32 registry
            // coefficient. Quarter phases guarantee equal component magnitudes
            // up to powers of two, including after division by the common norm.
            component *= f64::from(std::f32::consts::FRAC_1_SQRT_2);
            let multiplier = (1u64 << k) as f64;
            let raw = RoundedCdf::new(dag, component * component * multiplier)?;
            component /= raw.total().sqrt();
            if k == factors.len() {
                let cdf = RoundedCdf::new(raw.into_dag(), component * component * multiplier)?;
                return Some(Self {
                    cdf,
                    final_component: component,
                });
            }
        }
        None
    }

    pub(super) fn final_component(&self) -> f64 {
        self.final_component
    }

    pub(super) fn sample(&self, rng: &mut StdRng) -> u64 {
        self.cdf.index(rng.gen::<f64>())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diagram_weights_match_every_dense_hadamard_amplitude_mass() {
        let form = QuadraticPhase::new(
            vec![0, 4, 4, 0, 0, 4, 0, 0],
            vec![
                (0, 3, 1),
                (2, 3, -1),
                (4, 3, 2),
                (0, 1, -1),
                (2, 1, 1),
                (2, 5, 3),
                (4, 5, 1),
                (0, 4, -1),
            ],
        );
        let targets = [5, 1, 3, 7];
        let factors = target_weights(&form, &targets).unwrap();
        for k in 1..=targets.len() {
            let mut budget = 1 << 16;
            let dag = diagram(8, &factors[..k], &mut budget).unwrap();
            let target_mask = targets[..k].iter().fold(0, |mask, &q| mask | (1 << q));
            for out in 0..256u64 {
                let (mut re, mut im) = (0i64, 0i64);
                for input in 0..256u64 {
                    if (input ^ out) & !target_mask != 0 {
                        continue;
                    }
                    let sign = (input & out & target_mask).count_ones() % 2;
                    let phase = form.exponent(|q| input >> q & 1 != 0) + 4 * sign as u8;
                    match phase & 7 {
                        0 => re += 1,
                        2 => im += 1,
                        4 => re -= 1,
                        6 => im -= 1,
                        _ => unreachable!(),
                    }
                }
                let mut branch = dag.root;
                let mut exponent = branch.shift;
                for q in (0..8).rev() {
                    if branch.node == 0 {
                        break;
                    }
                    branch = dag.nodes[branch.node - 2][(out >> q & 1) as usize];
                    exponent += branch.shift;
                }
                let weight = match branch.node {
                    0 => 0,
                    1 => 1 << exponent,
                    _ => unreachable!(),
                };
                assert_eq!(
                    weight << k,
                    (re * re + im * im) as u64,
                    "prefix {k}, address {out}"
                );
            }
        }
    }

    #[test]
    fn poor_address_order_declines_before_expanding() {
        let form = QuadraticPhase::new(vec![0; 53], (1..53).map(|q| (0, q, 1)).collect());
        let factors = target_weights(&form, &[0]).unwrap();
        assert!(diagram(53, &factors, &mut (1 << 16)).is_none());
    }

    #[test]
    fn shared_cycles_fit_at_last_single_draw_width() {
        let mut pairs: Vec<_> = (1..53)
            .map(|q| (q - 1, q, if q % 3 == 1 { -1 } else { 1 }))
            .collect();
        pairs.extend([(1, 18, 1), (18, 35, 1)]);
        let form = QuadraticPhase::new(vec![0; 53], pairs);
        let targets: Vec<_> = (1..53).step_by(2).collect();
        let cdf = IndependentCdf::new(&form, 53, &targets, 2f64.powf(-26.5)).unwrap();
        assert!(cdf.final_component().is_finite());
    }
}
