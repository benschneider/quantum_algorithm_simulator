//! Independent interaction components have a tensor-product Walsh transform.
use super::{kernel, Op};

pub struct Component {
    /// Local bits in ascending physical wire order.
    pub wires: Vec<u32>,
    pub index: kernel::Index,
}

impl Component {
    pub fn project(&self, address: u64) -> u64 {
        self.wires
            .iter()
            .enumerate()
            .fold(0, |acc, (i, &wire)| acc | (((address >> wire) & 1) << i))
    }

    pub fn expand(&self, local: u64) -> u64 {
        self.wires
            .iter()
            .enumerate()
            .fold(0, |acc, (i, &wire)| acc | (((local >> i) & 1) << wire))
    }
}

pub struct Index {
    pub components: Vec<Component>,
    width: usize,
    rank: usize,
}

impl Index {
    pub fn entries(&self) -> usize {
        self.components
            .iter()
            .map(|c| c.index.support().len())
            .sum()
    }

    pub fn amplitude(&self, address: u64) -> f64 {
        if address >> self.width != 0 {
            return 0.0;
        }
        if let [component] = self.components.as_slice() {
            return component.index.amplitude(address);
        }
        // The component ranks sum to at most 63. Multiply signed integers
        // before converting, so several factors still need just one rounding.
        let mut numerator = 1i128;
        for component in &self.components {
            let local = component.project(address);
            let support = component.index.support();
            let Ok(pos) = support.binary_search_by_key(&local, |e| e.0) else {
                return 0.0;
            };
            numerator *= i128::from(support[pos].1);
        }
        numerator as f64 / (1u64 << self.rank) as f64
    }

    /// Clifford public readout chooses positive amplitude at the first address.
    pub fn public_sign(&self) -> f64 {
        self.components
            .iter()
            .map(|c| c.index.support()[0].1.signum())
            .product::<i64>() as f64
    }
}

fn wire_mask(op: Op, width: usize) -> Result<u64, String> {
    let bit = |q: usize| {
        if q < width {
            Ok(1u64 << q)
        } else {
            Err("wire out of range".to_owned())
        }
    };
    match op {
        Op::H(q) | Op::Z(q) => bit(q),
        Op::Cx(a, b) | Op::Cz(a, b) => Ok(bit(a)? | bit(b)?),
        Op::Ccz(a, b, c) => Ok(bit(a)? | bit(b)? | bit(c)?),
    }
}

fn local_op(op: Op, positions: &[usize]) -> Op {
    match op {
        Op::H(q) => Op::H(positions[q]),
        Op::Z(q) => Op::Z(positions[q]),
        Op::Cx(a, b) => Op::Cx(positions[a], positions[b]),
        Op::Cz(a, b) => Op::Cz(positions[a], positions[b]),
        Op::Ccz(a, b, c) => Op::Ccz(positions[a], positions[b], positions[c]),
    }
}

pub fn compile(n: usize, ops: &[Op], limit: usize) -> Result<Index, String> {
    if !(1..=63).contains(&n) || ops.len() < 2 * n {
        return Err("expected a 1..=63 wire Hadamard sandwich".into());
    }
    let all = (1u64 << n) - 1;
    for layer in [&ops[..n], &ops[ops.len() - n..]] {
        let mut seen = 0;
        for &op in layer {
            let Op::H(q) = op else {
                return Err("incomplete terminal Hadamard layer".into());
            };
            if q >= n {
                return Err("wire out of range".into());
            }
            seen |= 1u64 << q;
        }
        if seen != all {
            return Err("incomplete terminal Hadamard layer".into());
        }
    }
    let mut masks: Vec<u64> = (0..n).map(|q| 1u64 << q).collect();
    for &op in &ops[n..ops.len() - n] {
        let bits = wire_mask(op, n)?;
        let current = masks[bits.trailing_zeros() as usize];
        if current & bits == bits {
            continue;
        }
        let mut joined = current;
        let mut rest = bits & !current;
        while rest != 0 {
            let component = masks[rest.trailing_zeros() as usize];
            joined |= component;
            rest &= !component;
        }
        let mut affected = joined;
        while affected != 0 {
            masks[affected.trailing_zeros() as usize] = joined;
            affected &= affected - 1;
        }
    }

    if masks[0] == all {
        let index = kernel::compile(n, ops, limit)?;
        return Ok(Index {
            rank: index.rank,
            width: n,
            components: vec![Component {
                wires: (0..n as u32).collect(),
                index,
            }],
        });
    }
    let mut groups = Vec::new();
    let mut group_id = vec![0; n];
    let mut positions = vec![0; n];
    for q in 0..n {
        if masks[q].trailing_zeros() as usize != q {
            continue;
        }
        let mut bits = masks[q];
        let mut wires = Vec::new();
        while bits != 0 {
            let wire = bits.trailing_zeros();
            group_id[wire as usize] = groups.len();
            positions[wire as usize] = wires.len();
            wires.push(wire);
            bits &= bits - 1;
        }
        groups.push((wires, Vec::new()));
    }
    for &op in ops {
        let first = wire_mask(op, n)?.trailing_zeros() as usize;
        groups[group_id[first]].1.push(local_op(op, &positions));
    }
    let mut components = Vec::with_capacity(groups.len());
    for (wires, local_ops) in groups {
        let index = kernel::compile(wires.len(), &local_ops, limit)?;
        components.push(Component { wires, index });
    }
    let rank = components.iter().map(|c| c.index.rank).sum();
    Ok(Index {
        components,
        width: n,
        rank,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sandwich(n: usize, inner: &[Op]) -> Vec<Op> {
        (0..n)
            .map(Op::H)
            .chain(inner.iter().copied())
            .chain((0..n).rev().map(Op::H))
            .collect()
    }

    #[test]
    fn interleaved_components_preserve_signs_and_cancelled_terms() {
        let ops = sandwich(
            7,
            &[
                Op::Ccz(0, 3, 6),
                Op::Cz(1, 4),
                Op::Z(1),
                Op::Z(4),
                Op::Cx(5, 2),
                Op::Z(2),
                Op::Cz(5, 2),
                Op::Cz(2, 5),
            ],
        );
        let factored = compile(7, &ops, 3).unwrap();
        let flat = kernel::compile(7, &ops, 16).unwrap();
        assert_eq!(factored.components.len(), 3);
        for x in 0..128 {
            assert_eq!(factored.amplitude(x), flat.amplitude(x));
        }
        assert_eq!(factored.public_sign(), flat.support()[0].1.signum() as f64);
        assert_eq!(factored.public_sign(), -1.0);
        for c in &factored.components {
            for x in 0..1 << c.wires.len() {
                assert_eq!(c.project(c.expand(x)), x);
            }
        }
    }

    #[test]
    fn large_total_rank_needs_only_local_transforms() {
        let n = 21;
        let ops = sandwich(
            n,
            &(0..7)
                .map(|q| Op::Ccz(q, q + 7, q + 14))
                .collect::<Vec<_>>(),
        );
        assert!(kernel::compile(n, &ops, 16).is_err());
        let factored = compile(n, &ops, 3).unwrap();
        assert_eq!(factored.entries(), 7 * 8);
        assert_eq!(factored.amplitude(1 << 21), 0.0);
        for t in 0u64..4096 {
            let x = t.wrapping_mul(2654435761) & ((1 << n) - 1);
            let mut expected = 1.0;
            for q in 0..7 {
                let mask = (1 << q) | (1 << (q + 7)) | (1 << (q + 14));
                let weight = (x & mask).count_ones();
                expected *= match weight {
                    0 => 0.75,
                    2 => -0.25,
                    _ => 0.25,
                };
            }
            assert_eq!(factored.amplitude(x), expected);
        }
    }

    #[test]
    fn refuses_incomplete_layers_and_over_budget_components() {
        let ops = sandwich(4, &[Op::Ccz(3, 2, 1)]);
        assert!(compile(4, &ops, 2).is_err());
        let mut invalid = ops;
        invalid[0] = Op::H(1);
        assert!(compile(4, &invalid, 3).is_err());
        assert!(compile(4, &sandwich(4, &[Op::Cz(0, 4)]), 3).is_err());
    }
}
