//! Predict the local address order of the ordinary grouped solver on uniform
//! real sign states. This describes grouped execution, not stabilizer sampling.
use super::Op;
use std::collections::BTreeSet;

#[derive(Default)]
struct Signs {
    // Algebraic normal form: each mask is a square-free monomial over GF(2).
    monomials: BTreeSet<u64>,
}

impl Signs {
    fn toggle(&mut self, mask: u64) {
        if !self.monomials.remove(&mask) {
            self.monomials.insert(mask);
        }
    }

    fn apply_cx(&mut self, c: u64, t: u64) {
        // Substitute x_t + x_c for x_t. A repeated variable is idempotent.
        let extra: Vec<_> = self
            .monomials
            .iter()
            .filter(|&&m| m & t != 0)
            .map(|&m| (m ^ t) | c)
            .collect();
        for m in extra {
            self.toggle(m);
        }
    }

    fn coupled(&self) -> u64 {
        // The ratio of the two rows of wire q is constant exactly when
        // the Boolean derivative w.r.t. q is constant.
        self.monomials
            .iter()
            .filter(|m| m.count_ones() > 1)
            .fold(0, |all, m| all | m)
    }
}

struct Factors {
    // Creation order is the grouped solver's tie breaker for joins.
    groups: Vec<Vec<u32>>,
    // A numerical split in grouped clears the gate-history certificate, even
    // for an exactly separable |+> or |->. A CX on that target must run.
    certified: u64,
}

impl Factors {
    fn update(&mut self, operands: u64, coupled: u64) {
        let slots: Vec<usize> = self
            .groups
            .iter()
            .enumerate()
            .filter(|(_, group)| group.iter().any(|&q| operands & (1 << q) != 0))
            .map(|(slot, _)| slot)
            .collect();
        let slot = if slots.len() == 1 {
            slots[0]
        } else {
            let mut wires = Vec::new();
            for &slot in slots.iter().rev() {
                let source = self.groups.remove(slot);
                for &q in &source {
                    self.certified &= !(1 << q);
                }
                wires.extend(source);
            }
            self.groups.push(wires);
            self.groups.len() - 1
        };
        // split_singletons visits wires in local bit order. The remainder
        // keeps the group's old creation order; each detached wire is newest.
        let mut bit = 0;
        while self.groups[slot].len() > 1 && bit < self.groups[slot].len() {
            if coupled & (1 << self.groups[slot][bit]) == 0 {
                let q = self.groups[slot].remove(bit);
                self.groups.push(vec![q]);
            } else {
                bit += 1;
            }
        }
    }
}

fn factor_order(n: usize, ops: &[Op]) -> Option<Vec<Vec<u32>>> {
    // At 22 wires all group and temporary split buffers fit even the smaller
    // grouped retry budget. Above it an allocation limit can suppress a split.
    if n > 22 {
        return None;
    }
    bounded_factor_order(n, ops)
}

// The caller must establish that the grouped retry budget permits all splits.
pub(super) fn bounded_factor_order(n: usize, ops: &[Op]) -> Option<Vec<Vec<u32>>> {
    if !(1..=63).contains(&n) || ops.len() < 2 * n {
        return None;
    }
    let all = (1u64 << n) - 1;
    for layer in [&ops[..n], &ops[ops.len() - n..]] {
        let mut seen = 0;
        for &op in layer {
            let Op::H(q) = op else {
                return None;
            };
            if q >= n {
                return None;
            }
            seen |= 1 << q;
        }
        if seen != all {
            return None;
        }
    }
    let mut signs = Signs::default();
    let mut factors = Factors {
        groups: (0..n as u32).map(|q| vec![q]).collect(),
        certified: all,
    };
    for &op in &ops[n..ops.len() - n] {
        let operands = match op {
            Op::Z(q) if q < n => {
                signs.toggle(1 << q);
                continue;
            }
            Op::Cz(a, b) if a < n && b < n && a != b => {
                let mask = (1 << a) | (1 << b);
                signs.toggle(mask);
                mask
            }
            Op::Ccz(a, b, c) if a < n && b < n && c < n && a != b && a != c && b != c => {
                let mask = (1 << a) | (1 << b) | (1 << c);
                signs.toggle(mask);
                mask
            }
            Op::Cx(c, t) if c < n && t < n && c != t => {
                let target = 1 << t;
                signs.apply_cx(1 << c, target);
                if factors.certified & target != 0 {
                    continue;
                }
                (1 << c) | target
            }
            _ => return None,
        };
        factors.update(operands, signs.coupled());
    }
    // Final one-wire Hs do not trigger a grouped split.
    Some(factors.groups)
}

/// Reproduce ordinary grouped sampling. The index supplies signed Walsh
/// coefficients with a common power-of-two denominator. Each factor is
/// independent, so its local CDF is the marginal of their squared weights.
pub fn sample(
    n: usize,
    ops: &[Op],
    support: &[(u64, i64)],
    shots: usize,
    seed: u64,
) -> Result<Option<Vec<u64>>, String> {
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::collections::BTreeMap;

    let Some(groups) = factor_order(n, ops) else {
        return Ok(None);
    };
    if let [wires] = groups.as_slice() {
        return super::automatic::ordered_draws(wires, support, shots, seed).map(Some);
    }
    let mut rng = StdRng::seed_from_u64(seed);
    let mut outcomes = vec![0; shots];
    for group in groups {
        let mask = group.iter().fold(0u64, |mask, &q| mask | (1 << q));
        // Several global addresses can represent the same local outcome.
        // Store only occupied outcomes; a wide factor may have low rank.
        let mut weights = BTreeMap::<u64, (u64, i64)>::new();
        for &(address, coeff) in support {
            let local = group
                .iter()
                .enumerate()
                .fold(0u64, |a, (i, &q)| a | (((address >> q) & 1) << i));
            weights.entry(local).or_insert((address & mask, 0)).1 += coeff * coeff;
        }
        let mut total = 0;
        let cdf: Vec<_> = weights
            .into_values()
            .map(|(physical, weight)| {
                total += weight;
                (physical, total)
            })
            .collect();
        if total == 0 {
            return Err("empty probability distribution".into());
        }
        for out in &mut outcomes {
            // Deterministic factors still consume one draw for every shot.
            let draw = rng.gen::<f64>() * total as f64;
            let i = cdf.partition_point(|&(_, end)| end as f64 <= draw);
            *out |= cdf[i].0;
        }
    }
    Ok(Some(outcomes))
}

#[cfg(test)]
mod tests {
    use super::super::automatic;
    use super::*;
    use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};

    fn compare_with_grouped(n: usize, ops: &[Op]) {
        let circuit = automatic::author(n, ops);
        let state = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        for group in factor_order(n, ops).unwrap() {
            for &q in &group {
                assert_eq!(state.group_wires(q as usize).unwrap(), group, "{ops:?}");
            }
        }
        let index = super::super::kernel::compile(n, ops, 16).unwrap();
        let expected: Vec<_> = state.sample(32, 17).into_iter().map(|s| s as u64).collect();
        assert_eq!(
            sample(n, ops, index.support(), 32, 17).unwrap().unwrap(),
            expected,
            "{ops:?}"
        );
    }

    #[test]
    fn mixed_sign_orders_match_grouped_on_seeded_circuits() {
        let mut rng = StdRng::seed_from_u64(4421193);
        for n in 3..=8 {
            let mut wires: Vec<_> = (0..n).collect();
            for _ in 0..300 {
                let mut ops: Vec<_> = (0..n).map(Op::H).collect();
                for _ in 0..25 {
                    wires.shuffle(&mut rng);
                    let (a, b, c) = (wires[0], wires[1], wires[2]);
                    ops.push(match rng.gen_range(0..4) {
                        0 => Op::Z(a),
                        1 => Op::Cz(a, b),
                        2 => Op::Ccz(a, b, c),
                        _ => Op::Cx(a, b),
                    });
                }
                ops.extend((0..n).map(Op::H));
                compare_with_grouped(n, &ops);
            }
        }
    }

    #[test]
    fn samples_disconnected_groups_and_deterministic_spectators_in_creation_order() {
        let n = 9;
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        ops.extend([
            Op::Ccz(8, 1, 0),
            Op::Cz(4, 7),
            Op::Cz(4, 7),
            Op::Cz(4, 2),
            Op::Z(3),
        ]);
        ops.extend((0..n).map(Op::H));
        compare_with_grouped(n, &ops);
    }

    #[test]
    fn predicts_creation_order_across_cancelled_phases_and_regrouping() {
        let n = 5;
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        let middle = [
            Op::Ccz(0, 1, 2),
            Op::Ccz(0, 1, 2),
            Op::Z(1),
            Op::Cx(3, 1),
            Op::Cz(1, 3),
            Op::Ccz(0, 2, 3),
            Op::Cx(4, 3),
            Op::Cz(2, 4),
            Op::Cz(2, 4),
        ];
        for op in middle {
            ops.push(op);
            let circuit_ops: Vec<_> = ops.iter().copied().chain((0..n).map(Op::H)).collect();
            compare_with_grouped(n, &circuit_ops);
        }
    }
}
