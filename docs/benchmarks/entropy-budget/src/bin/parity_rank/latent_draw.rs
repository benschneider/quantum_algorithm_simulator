//! Born sampling in a direct sum of parity-coordinate blocks.
use super::{latent::Index, order, Op};
use rand::{rngs::StdRng, Rng, SeedableRng};

pub struct Plan {
    offset: u64,
    // In local Walsh address order, store the cumulative integer mass and
    // the physical XOR translation represented by this outcome.
    tables: Vec<Vec<(u64, u64)>>,
}

impl Plan {
    pub fn new(index: &Index) -> Self {
        let tables = index
            .blocks
            .iter()
            .map(|block| {
                let mut end = 0;
                block
                    .coefficients
                    .iter()
                    .enumerate()
                    .filter(|&(_, &a)| a != 0)
                    .map(|(t, &a)| {
                        end += (a * a) as u64;
                        (end, block.physical(t as u64))
                    })
                    .collect()
            })
            .collect();
        Self {
            offset: index.offset,
            tables,
        }
    }

    /// One draw per block per shot, iterating blocks in index order. This
    /// defines a repeatable stream even when physical wires mix many blocks.
    pub fn sample(&self, shots: usize, seed: u64) -> Vec<u64> {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut outcomes = vec![self.offset; shots];
        for table in &self.tables {
            // Parseval gives total = 4^block_rank, exactly represented here
            // for our rank cap of 16.
            let total = table.last().expect("normalized Walsh spectrum").0;
            for outcome in &mut outcomes {
                let draw = rng.gen::<f64>() * total as f64;
                *outcome ^= table[table.partition_point(|&(end, _)| end as f64 <= draw)].1;
            }
        }
        outcomes
    }
}

const MAX_JOINT_ENTRIES: usize = 4096;

/// Replay the ordinary grouped seed stream from the joint physical support
/// only when materializing it fits the experiment's entry and width caps.
/// The previous order predictor accounts for factor creation and splits.
pub fn grouped_sample(
    n: usize,
    ops: &[Op],
    index: &Index,
    shots: usize,
    seed: u64,
) -> Result<Option<Vec<u64>>, String> {
    if n > 22 || !ops.iter().any(|op| matches!(op, Op::Ccz(..))) {
        return Ok(None);
    }
    let mut entries = 1;
    for block in &index.blocks {
        let nonzero = block.coefficients.iter().filter(|&&c| c != 0).count();
        if nonzero > MAX_JOINT_ENTRIES / entries {
            return Ok(None);
        }
        assert!(nonzero > 0, "normalized Walsh spectrum");
        entries *= nonzero;
    }
    let mut joint = vec![(index.offset, 1i64)];
    for block in &index.blocks {
        let local: Vec<_> = block
            .coefficients
            .iter()
            .enumerate()
            .filter(|&(_, &a)| a != 0)
            .map(|(t, &a)| (block.physical(t as u64), a))
            .collect();
        let mut next = Vec::with_capacity(joint.len() * local.len());
        for &(x, coefficient) in &joint {
            for &(delta, a) in &local {
                // Sum of ranks <= n <= 22; even squared products fit i64.
                next.push((x ^ delta, coefficient * a));
            }
        }
        joint = next;
    }
    order::sample(n, ops, &joint, shots, seed)
}

#[cfg(test)]
mod tests {
    use super::super::{automatic, latent};
    use super::*;

    fn circuit(n: usize) -> Vec<Op> {
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        for i in (0..n).step_by(3) {
            ops.push(Op::Ccz(i, i + 1, i + 2));
        }
        for i in 1..n {
            ops.push(Op::Cx(i - 1, i));
        }
        ops.push(Op::Z(1));
        ops.extend((0..n).map(Op::H));
        ops
    }

    #[test]
    fn compact_draws_match_marginals_of_the_forward_sign_sum() {
        // Derive each physical address's mass independently from all forward
        // paths. Use only the coordinate convention from the compiled index,
        // never its Fourier coefficients, to evaluate the seed oracle.
        let n = 6;
        let ops = circuit(n);
        let index = latent::compile(n, &ops, 3).unwrap();
        let plan = Plan::new(&index);
        assert_eq!(index.blocks.len(), 2);
        let mut mass = vec![0u64; 1 << n];
        for (address, weight) in mass.iter_mut().enumerate() {
            let mut sum = 0i64;
            for mut bits in 0u64..1 << n {
                let mut parity = 0;
                for &op in &ops[n..ops.len() - n] {
                    match op {
                        Op::Ccz(a, b, c) => {
                            parity ^= ((bits >> a) & (bits >> b) & (bits >> c) & 1) as u32
                        }
                        Op::Cx(a, b) => bits ^= ((bits >> a) & 1) << b,
                        Op::Z(a) => parity ^= ((bits >> a) & 1) as u32,
                        _ => unreachable!(),
                    }
                }
                sum += if (parity ^ (bits & address as u64).count_ones()) & 1 != 0 {
                    -1
                } else {
                    1
                };
            }
            *weight = (sum * sum) as u64;
        }

        let a = &index.blocks[0];
        let b = &index.blocks[1];
        let mut marginals = [[0u64; 8]; 2];
        for i in 0..8 {
            for j in 0..8 {
                let address = index.offset ^ a.physical(i as u64) ^ b.physical(j as u64);
                let weight = mass[address as usize];
                marginals[0][i] += weight;
                marginals[1][j] += weight;
                let numerator = a.coefficients[i] * b.coefficients[j];
                assert_eq!(weight, (numerator * numerator) as u64);
            }
        }
        for seed in [0, 42, 97] {
            let shots = 257;
            let mut rng = StdRng::seed_from_u64(seed);
            let mut expected = vec![index.offset; shots];
            for (weights, block) in marginals.iter().zip(&index.blocks) {
                let total: u64 = weights.iter().sum();
                for got in &mut expected {
                    let mut draw = (rng.gen::<f64>() * total as f64) as u64;
                    let selected = weights
                        .iter()
                        .position(|&weight| {
                            if draw < weight {
                                true
                            } else {
                                draw -= weight;
                                false
                            }
                        })
                        .unwrap();
                    *got ^= block.physical(selected as u64);
                }
            }
            assert_eq!(plan.sample(shots, seed), expected);
            let auto =
                automatic::run(&automatic::author(n, &ops), &[], shots, seed, false).unwrap();
            assert_eq!(auto.backend, "grouped");
            assert_eq!(
                grouped_sample(n, &ops, &index, shots, seed)
                    .unwrap()
                    .unwrap(),
                auto.shots
            );
            assert_ne!(expected, auto.shots);
        }
        assert!(plan.sample(0, 17).is_empty());
    }

    #[test]
    fn bounded_replay_declines_before_expansion() {
        let ops = circuit(15);
        let index = latent::compile(15, &ops, 3).unwrap();
        assert!(grouped_sample(15, &ops, &index, 1, 1).unwrap().is_none());
        let plan = Plan::new(&index);
        assert_eq!(plan.tables.iter().map(Vec::len).sum::<usize>(), 40);
        assert!(plan
            .sample(256, 42)
            .iter()
            .all(|&x| index.amplitude(x) != 0.));
    }
}
