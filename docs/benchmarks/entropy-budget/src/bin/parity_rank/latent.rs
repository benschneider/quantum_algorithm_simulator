//! Exact terminal-H readout when the phase terms split in independent parity coordinates.
use super::{kernel, Op};
use std::collections::BTreeSet;

pub struct Block {
    /// Independent physical masks, in local coefficient-bit order.
    pub masks: Vec<u64>,
    /// Signed Walsh numerators in binary order, with denominator 2^masks.len().
    pub coefficients: Vec<i64>,
    field: u64,
}

impl Block {
    pub fn physical(&self, mut t: u64) -> u64 {
        let mut physical = 0;
        while t != 0 {
            physical ^= self.masks[t.trailing_zeros() as usize];
            t &= t - 1;
        }
        physical
    }
}

pub struct Index {
    pub blocks: Vec<Block>,
    pub offset: u64,
    pivots: Pivots,
    rank: usize,
}

type Pivots = [Option<(u64, u64)>; 64];

/// The insertion basis consists of the *original* independent operand masks.
/// Each echelon row records how to write its reduced mask in that basis.
fn coordinates(mask: u64, masks: &mut Vec<u64>, pivots: &mut Pivots) -> u64 {
    let mut remainder = mask;
    let mut accumulated = 0;
    while remainder != 0 {
        let pivot = remainder.ilog2() as usize;
        if let Some((row, coordinate)) = pivots[pivot] {
            remainder ^= row;
            accumulated ^= coordinate;
        } else {
            let bit = 1u64 << masks.len();
            pivots[pivot] = Some((remainder, accumulated ^ bit));
            masks.push(mask);
            return bit;
        }
    }
    accumulated
}

/// Gather selected coordinate bits in ascending order.
fn pack(mut field: u64, word: u64) -> usize {
    let mut packed = 0;
    let mut bit = 0;
    while field != 0 {
        packed |= (((word >> field.trailing_zeros()) & 1) as usize) << bit;
        field &= field - 1;
        bit += 1;
    }
    packed
}

impl Index {
    pub fn ranks(&self) -> Vec<usize> {
        self.blocks.iter().map(|block| block.masks.len()).collect()
    }

    pub fn entries(&self) -> usize {
        self.blocks
            .iter()
            .map(|block| block.coefficients.len())
            .sum()
    }

    pub fn amplitude(&self, address: u64) -> f64 {
        let mut remainder = address ^ self.offset;
        let mut coordinate = 0;
        while remainder != 0 {
            let Some((row, bits)) = self.pivots[remainder.ilog2() as usize] else {
                return 0.0;
            };
            remainder ^= row;
            coordinate ^= bits;
        }
        let mut numerator: i128 = 1;
        for block in &self.blocks {
            numerator *= i128::from(block.coefficients[pack(block.field, coordinate)]);
        }
        numerator as f64 / (1u64 << self.rank) as f64
    }
}

pub fn compile(n: usize, ops: &[Op], limit: usize) -> Result<Index, String> {
    // Equal products cancel in pairs, irrespective of gate operand order.
    // The zero third mask marks a quadratic term; an operand of the
    // invertible CX map is always nonzero.
    let mut products = BTreeSet::new();
    let offset = kernel::sign_terms(n, ops, |operands| {
        let mut product = [0; 3];
        product[..operands.len()].copy_from_slice(operands);
        product[..operands.len()].sort_unstable();
        if !products.remove(&product) {
            products.insert(product);
        }
        Ok(())
    })?;
    let mut masks = Vec::new();
    let mut pivots = [None; 64];
    let mut fields = Vec::<u64>::new();
    let mut terms = Vec::with_capacity(products.len());
    for product in products {
        let term = product.map(|mask| coordinates(mask, &mut masks, &mut pivots));
        let involved = term[0] | term[1] | term[2];
        // fields are disjoint. Any touched field joins the current product's field.
        let mut component = involved;
        fields.retain(|&field| {
            if field & involved == 0 {
                true
            } else {
                component |= field;
                false
            }
        });
        let rank = component.count_ones() as usize;
        if rank > limit.min(kernel::MAX_RANK) {
            return Err(format!(
                "parity component rank {rank} exceeds the transform limit"
            ));
        }
        fields.push(component);
        terms.push(term);
    }
    fields.sort_unstable_by_key(|field| field.trailing_zeros());
    let mut blocks = Vec::with_capacity(fields.len());
    for field in fields {
        let mut pairs = Vec::new();
        let mut triples = Vec::new();
        for term in &terms {
            if term[0] & field == 0 {
                continue;
            }
            let [a, b, c] = term.map(|mask| pack(field, mask));
            if c == 0 {
                pairs.push([a, b]);
            } else {
                triples.push([a, b, c]);
            }
        }
        let coefficients =
            kernel::walsh_coefficients(field.count_ones() as usize, &pairs, &triples);
        let block_masks = masks
            .iter()
            .enumerate()
            .filter_map(|(i, &mask)| (field & (1u64 << i) != 0).then_some(mask))
            .collect();
        blocks.push(Block {
            masks: block_masks,
            coefficients,
            field,
        });
    }
    Ok(Index {
        blocks,
        offset,
        pivots,
        rank: masks.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sandwich(n: usize, interior: &[Op]) -> Vec<Op> {
        (0..n)
            .map(Op::H)
            .chain(interior.iter().copied())
            .chain((0..n).rev().map(Op::H))
            .collect()
    }

    // Propagate each classical basis input forward, then explicitly sum the
    // final signs. No elimination, parity-coordinate basis or Walsh transform.
    fn oracle(n: usize, interior: &[Op], index: &Index) {
        let size = 1usize << n;
        let mut numerators = vec![0i64; size];
        for input in 0..size {
            let mut y = input;
            let mut phase = 0;
            for &op in interior {
                match op {
                    Op::Cx(a, b) => y ^= ((y >> a) & 1) << b,
                    Op::Z(a) => phase ^= (y >> a) & 1,
                    Op::Cz(a, b) => phase ^= (y >> a) & (y >> b) & 1,
                    Op::Ccz(a, b, c) => phase ^= (y >> a) & (y >> b) & (y >> c) & 1,
                    Op::H(_) => unreachable!(),
                }
            }
            for (address, sum) in numerators.iter_mut().enumerate() {
                let odd = phase as u32 ^ ((address & y).count_ones() & 1);
                *sum += 1 - 2 * i64::from(odd);
            }
        }
        for (i, v) in numerators.into_iter().enumerate() {
            assert_eq!(v as f64 / size as f64, index.amplitude(i as u64));
        }
        assert_eq!(index.amplitude(1 << n), 0.);
        assert_eq!(index.amplitude(1 << 63), 0.);
    }

    #[test]
    fn independent_overlapping_masks_and_shift() {
        let mut interior = vec![Op::Cx(2, 5), Op::Ccz(0, 1, 2), Op::Ccz(3, 4, 5), Op::Z(6)];
        // Carry each output bit into its neighbor. Prefix parity masks from
        // separate triples now overlap on physical wires.
        interior.extend((0..6).rev().map(|i| Op::Cx(i, i + 1)));
        let index = compile(7, &sandwich(7, &interior), 3).unwrap();
        assert_eq!(index.ranks(), vec![3, 3]);
        assert_eq!(index.entries(), 16);
        let mut used = 0;
        for b in &index.blocks {
            used |= b.masks.iter().copied().fold(0, |total, m| total | m);
        }
        let combined: usize = index
            .blocks
            .iter()
            .map(|b| {
                b.masks
                    .iter()
                    .copied()
                    .fold(0, |total, m| total | m)
                    .count_ones() as usize
            })
            .sum();
        assert!(combined > used.count_ones() as usize);
        for a in 0..8 {
            for b in 0..8 {
                let address =
                    index.offset ^ index.blocks[0].physical(a) ^ index.blocks[1].physical(b);
                let numerator = index.blocks[0].coefficients[a as usize]
                    * index.blocks[1].coefficients[b as usize];
                assert_eq!(index.amplitude(address), numerator as f64 / 64.);
            }
        }
        oracle(7, &interior, &index);
    }

    #[test]
    fn linear_dependency_across_terms_joins_blocks() {
        let interior = [
            Op::Cz(0, 1),
            Op::Cx(3, 0),
            Op::Ccz(0, 1, 2),
            Op::Ccz(3, 4, 5),
        ];
        let ops = sandwich(6, &interior);
        assert!(compile(6, &ops, 3).is_err());
        let index = compile(6, &ops, 6).unwrap();
        assert_eq!(index.ranks(), vec![6]);
        oracle(6, &interior, &index);
    }

    #[test]
    fn duplicate_terms_cancel_before_the_rank_check() {
        let interior = [
            Op::Ccz(2, 0, 1),
            Op::Z(3),
            Op::Cz(1, 3),
            Op::Ccz(1, 2, 0),
            Op::Cz(3, 1),
            Op::Cx(1, 3),
        ];
        let index = compile(4, &sandwich(4, &interior), 0).unwrap();
        assert_eq!(index.entries(), 0);
        assert!(index.blocks.is_empty());
        oracle(4, &interior, &index);
    }

    #[test]
    fn interleaved_gate_sequences_match_integer_forward_sums() {
        use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
        let mut rng = StdRng::seed_from_u64(99013);
        for n in 3..=8 {
            let mut wires: Vec<_> = (0..n).collect();
            for _ in 0..16 {
                let mut interior = Vec::new();
                for _ in 0..24 {
                    wires.shuffle(&mut rng);
                    let (a, b, c) = (wires[0], wires[1], wires[2]);
                    interior.push(match rng.gen_range(0..4) {
                        0 => Op::Ccz(a, b, c),
                        1 => Op::Cz(a, b),
                        2 => Op::Z(a),
                        _ => Op::Cx(a, b),
                    });
                }
                let index = compile(n, &sandwich(n, &interior), n).unwrap();
                oracle(n, &interior, &index);
            }
        }
    }

    #[test]
    fn full_width_uses_linear_storage_on_hidden_triples() {
        let n = 63;
        let mut interior: Vec<_> = (0..n)
            .step_by(3)
            .map(|a| Op::Ccz(a, a + 1, a + 2))
            .collect();
        interior.extend((0..n - 1).rev().map(|i| Op::Cx(i, i + 1)));
        let index = compile(n, &sandwich(n, &interior), 3).unwrap();
        assert_eq!(index.ranks(), vec![3; 21]);
        assert_eq!(index.entries(), 168);
        assert_eq!(
            index.amplitude(0),
            3i128.pow(21) as f64 / 4i128.pow(21) as f64
        );
    }
}
