//! Exact transfer across a vertex separator. An assigned vertex can be
//! forgotten as soon as its last unassigned neighbor has been visited.
use super::{Coeff, Wire};
use crate::BasisIndex;
use num_bigint::{BigInt, BigUint};
use num_traits::{One, Zero};
use std::ops::{AddAssign, SubAssign};

// Use the same 4 MiB working-set scale as the full graph-phase Walsh table.
// A query evaluates one frontier at a time. Its two rolling vectors can each
// retain the largest layer encountered, even after the boundary shrinks.
const FRONTIER_SCRATCH_BYTES: usize = 4 << 20;

// One coefficient sums at most 2^wires signed unit contributions, including
// intermediate accumulations. Use a signed width that can also hold +2^wires.
enum Precision {
    I128,
    I256,
    I512,
    Big,
}

impl Precision {
    fn for_region(wires: usize) -> Self {
        match wires {
            0..=126 => Self::I128,
            127..=254 => Self::I256,
            255..=510 => Self::I512,
            _ => Self::Big,
        }
    }
}

// Addition and subtraction are the only operations in a frontier layer.
// Store two's-complement limbs inline until contraction finishes.
#[derive(Clone, Copy)]
struct SignedWords<const N: usize>([u128; N]);

impl<const N: usize> From<u8> for SignedWords<N> {
    fn from(value: u8) -> Self {
        let mut words = [0; N];
        words[0] = u128::from(value);
        Self(words)
    }
}

impl<const N: usize> AddAssign<&Self> for SignedWords<N> {
    fn add_assign(&mut self, rhs: &Self) {
        let mut carry = false;
        for (left, right) in self.0.iter_mut().zip(rhs.0.iter()) {
            let (sum, a) = left.overflowing_add(*right);
            let (sum, b) = sum.overflowing_add(u128::from(carry));
            *left = sum;
            carry = a || b;
        }
    }
}

impl<const N: usize> SubAssign<&Self> for SignedWords<N> {
    fn sub_assign(&mut self, rhs: &Self) {
        let mut borrow = false;
        for (left, right) in self.0.iter_mut().zip(rhs.0.iter()) {
            let (diff, a) = left.overflowing_sub(*right);
            let (diff, b) = diff.overflowing_sub(u128::from(borrow));
            *left = diff;
            borrow = a || b;
        }
    }
}

impl<const N: usize> From<SignedWords<N>> for BigInt {
    fn from(value: SignedWords<N>) -> Self {
        let bytes: Vec<_> = value.0.iter().flat_map(|word| word.to_le_bytes()).collect();
        BigInt::from_signed_bytes_le(&bytes)
    }
}

fn rolling_table_fits(live: usize, wires: usize) -> bool {
    let coeff_bytes = match Precision::for_region(wires) {
        Precision::I128 => size_of::<i128>(),
        Precision::I256 => size_of::<SignedWords<2>>(),
        Precision::I512 => size_of::<SignedWords<4>>(),
        // Include heap growth and allocator rounding beside each BigInt header.
        Precision::Big => {
            size_of::<BigInt>() + 2 * (wires + 1).div_ceil(64) * size_of::<u64>() + 16
        }
    };
    let bytes_per_assignment = 2 * 2 * 4 * coeff_bytes; // buffers × parities × coefficients
    1usize
        .checked_shl(live as u32)
        .is_some_and(|n| n <= FRONTIER_SCRATCH_BYTES / bytes_per_assignment)
}

pub(super) struct Frontier {
    layers: Vec<Layer>,
    complement: bool,
}

struct Layer {
    wire: usize,
    phase: u8,
    outputs: usize,
    // The current bit's boundary slot if a future neighbor still needs it.
    one: usize,
    // Slots surviving this step and slots contributing an incoming CZ sign.
    // These two masks describe every assignment without a per-assignment plan.
    retained: usize,
    adjacent: usize,
}

fn bits(mask: &BigUint) -> impl Iterator<Item = usize> + '_ {
    mask.iter_u64_digits()
        .enumerate()
        .flat_map(|(word, mut x)| {
            std::iter::from_fn(move || {
                if x == 0 {
                    return None;
                }
                let q = word * 64 + x.trailing_zeros() as usize;
                x &= x - 1;
                Some(q)
            })
        })
}

impl Frontier {
    pub(super) fn compile(
        rows: &[BigUint],
        wires: &[Wire],
        region: &BigUint,
        queries: u64,
        budget: &mut u64,
    ) -> Option<Self> {
        let mut remaining = region.clone();
        let mut degree = vec![0usize; rows.len()];
        let width = region.count_ones() as usize;
        let mut sum = 0;
        let mut smallest = width;
        let mut largest = 0;
        for q in bits(region) {
            let d = (&rows[q] & region).count_ones() as usize;
            degree[q] = d;
            sum += d;
            smallest = smallest.min(d);
            largest = largest.max(d);
        }
        // Before the first closed neighborhood is fully visited, every
        // visited vertex is live. That cut has at least minimum degree slots.
        let graph_possible = rolling_table_fits(smallest, width);
        let complement_possible = rolling_table_fits(width - 1 - largest, width);
        if !graph_possible && !complement_possible {
            return None;
        }
        let complement = complement_possible && (!graph_possible || 2 * sum > width * (width - 1));
        if complement {
            for q in bits(region) {
                degree[q] = width - 1 - degree[q];
            }
        }
        let first = bits(region).min_by_key(|&q| degree[q])?;
        let mut candidates = BigUint::one() << first;
        let mut boundary: Vec<usize> = Vec::new();
        let mut layers = Vec::new();
        while !remaining.is_zero() {
            // Prefer a next wire that closes live slots, then a wire with
            // fewer future neighbors. The ordering is inferred from edges.
            let q = bits(&candidates).min_by_key(|&q| {
                let closing = boundary
                    .iter()
                    .filter(|&&r| degree[r] == 1 && (rows[q].bit(r as u64) ^ complement))
                    .count();
                (
                    boundary.len() - closing + usize::from(degree[q] != 0),
                    degree[q],
                )
            })?;
            let mut adjacent = 0;
            let mut kept = Vec::new();
            for (slot, &r) in boundary.iter().enumerate() {
                if rows[q].bit(r as u64) ^ complement {
                    adjacent |= 1usize << slot;
                    degree[r] -= 1;
                }
                if degree[r] != 0 {
                    kept.push(slot);
                }
            }
            let live = kept.len() + usize::from(degree[q] != 0);
            if !rolling_table_fits(live, width) {
                return None;
            }
            let inputs = 1usize << boundary.len();
            // Two assignments of q and two parity sectors. Charge wider
            // accumulators for the worst-case bit growth in the partial sum.
            let limbs = (layers.len() + 1).div_ceil(64) as u64;
            let work =
                (inputs as u64).saturating_mul(queries.saturating_mul(4 * limbs).saturating_add(1));
            *budget = budget.checked_sub(work)?;
            let one = if degree[q] != 0 { 1 << kept.len() } else { 0 };
            let retained = kept.iter().fold(0, |mask, &slot| mask | (1usize << slot));
            layers.push(Layer {
                wire: q,
                phase: wires[q].phase,
                outputs: 1 << live,
                one,
                retained,
                adjacent,
            });
            boundary = kept.iter().map(|&slot| boundary[slot]).collect();
            if one != 0 {
                boundary.push(q);
            }
            remaining.set_bit(q as u64, false);
            candidates.set_bit(q as u64, false);
            let mut neighbors = &rows[q] & &remaining;
            if complement {
                neighbors ^= &remaining;
            }
            for r in bits(&neighbors) {
                degree[r] -= 1;
            }
            candidates |= neighbors;
        }
        Some(Self { layers, complement })
    }

    pub(super) fn parity_sums(&self, address: &BasisIndex) -> [Coeff; 2] {
        match Precision::for_region(self.layers.len()) {
            Precision::I128 => self.evaluate::<i128>(address),
            Precision::I256 => self.evaluate::<SignedWords<2>>(address),
            Precision::I512 => self.evaluate::<SignedWords<4>>(address),
            Precision::Big => self.evaluate::<BigInt>(address),
        }
    }

    fn evaluate<T>(&self, address: &BasisIndex) -> [Coeff; 2]
    where
        T: Clone + From<u8> + Into<BigInt>,
        for<'a> T: AddAssign<&'a T> + SubAssign<&'a T>,
    {
        let zero: [[T; 4]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| T::from(0)));
        let mut active = vec![zero.clone()];
        active[0][0][0] = T::from(1);
        let mut next = Vec::new();
        for layer in &self.layers {
            next.clear();
            next.resize(layer.outputs, zero.clone());
            let phase = layer.phase ^ (4 * u8::from(address.bit(layer.wire as u64)));
            let mut dest = 0usize;
            for (x, src) in active.iter().enumerate() {
                let cz = (x & layer.adjacent).count_ones() % 2 != 0;
                for (p, value) in src.iter().enumerate() {
                    super::super::cut_rank::add_rotated(&mut next[dest][p], value, 0);
                    super::super::cut_rank::add_rotated(
                        &mut next[dest | layer.one][p ^ 1],
                        value,
                        // The original graph differs from its complement by
                        // every pair. A new one forms one pair per prior one.
                        phase ^ (4 * u8::from(cz ^ (self.complement && p == 1))),
                    );
                }
                // Incrementing x toggles a low prefix of bits. The surviving
                // bits in that prefix are the low bits of its packed address.
                let changed = (x ^ (x + 1)) & layer.retained;
                dest ^= (1usize << changed.count_ones()) - 1;
            }
            std::mem::swap(&mut active, &mut next);
        }
        active.pop().unwrap().map(|coeff| coeff.map(Into::into))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complement_transfer_matches_both_integer_parities_on_every_address() {
        let n = 11;
        let region = (BigUint::one() << n) - 1u8;
        let mut rows = vec![BigUint::zero(); n];
        let wires: Vec<_> = (0..n)
            .map(|q| Wire {
                phase: ((3 * q + 2) % 8) as u8,
                ..Wire::default()
            })
            .collect();
        let mut edges = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if j - i != 1 && j - i != n - 1 && (i, j) != (2, 6) {
                    rows[i].set_bit(j as u64, true);
                    rows[j].set_bit(i as u64, true);
                    edges.push((i, j));
                }
            }
        }
        let mut budget = u64::MAX;
        let plan = Frontier::compile(&rows, &wires, &region, 1 << n, &mut budget).unwrap();
        assert!(plan.complement);
        let phases: Vec<_> = (0..1usize << n)
            .map(|x| {
                let turns = wires
                    .iter()
                    .enumerate()
                    .map(|(q, w)| ((x >> q) & 1) * usize::from(w.phase))
                    .sum::<usize>();
                let pairs = edges
                    .iter()
                    .map(|&(i, j)| (x >> i) & (x >> j) & 1)
                    .sum::<usize>();
                (turns + 4 * pairs) % 8
            })
            .collect();
        for y in 0..1usize << n {
            let mut expected = [[0i32; 4]; 2];
            for (x, &phase) in phases.iter().enumerate() {
                let negative = ((phase >> 2) as u32 ^ (x & y).count_ones()) & 1;
                expected[(x.count_ones() & 1) as usize][phase & 3] += 1 - 2 * negative as i32;
            }
            assert_eq!(
                plan.parity_sums(&y.into()),
                expected.map(|c| c.map(BigInt::from))
            );
        }
    }

    #[test]
    fn rolling_table_budget_accounts_for_coefficient_precision_and_shift_overflow() {
        assert!(rolling_table_fits(14, 60));
        assert!(!rolling_table_fits(15, 60));
        assert!(rolling_table_fits(14, 126));
        assert!(!rolling_table_fits(14, 127));
        assert!(rolling_table_fits(13, 254));
        assert!(!rolling_table_fits(13, 255));
        assert!(rolling_table_fits(12, 510));
        assert!(!rolling_table_fits(12, 511));
        assert!(!rolling_table_fits(14, 2048));
        assert!(!rolling_table_fits(usize::BITS as usize, 60));
    }

    #[test]
    fn inline_coefficients_match_bigints_at_every_precision_boundary() {
        for n in [126, 127, 254, 255, 510, 511] {
            // A path keeps the boundary small while the numerator grows.
            let mut rows = vec![BigUint::zero(); n];
            for q in 1..n {
                rows[q - 1].set_bit(q as u64, true);
                rows[q].set_bit((q - 1) as u64, true);
            }
            let region = (BigUint::one() << n) - 1u8;
            let wires: Vec<_> = (0..n)
                .map(|q| Wire {
                    phase: ((5 * q + 1) % 8) as u8,
                    ..Wire::default()
                })
                .collect();
            let mut budget = u64::MAX;
            let plan = Frontier::compile(&rows, &wires, &region, 1, &mut budget).unwrap();
            let address = &region / 3u8;
            assert_eq!(
                plan.parity_sums(&address),
                plan.evaluate::<BigInt>(&address)
            );
        }
    }

    #[test]
    fn signed_words_propagate_carries_and_borrows_across_zero_and_limb_boundaries() {
        let mut value = SignedWords([u128::MAX, u128::MAX, u128::MAX, 0]);
        let one = SignedWords::from(1);
        value += &one;
        assert_eq!(BigInt::from(value), BigInt::one() << 384);
        let mut negative = SignedWords::from(0);
        negative -= &value;
        assert_eq!(BigInt::from(negative), -(BigInt::one() << 384usize));
        negative -= &one;
        negative += &value;
        assert_eq!(BigInt::from(negative), BigInt::from(-1));
        negative += &one;
        assert_eq!(BigInt::from(negative), BigInt::zero());
    }

    #[test]
    fn wide_packed_destinations_match_enumeration() {
        // A nine-regular graph on 20 vertices. Degree alone forces a
        // separator of at least nine, beyond an eight-bit destination index.
        let n = 20usize;
        let masks: Vec<u32> = (0..n)
            .map(|q| {
                (0..n)
                    .filter(|&r| {
                        let distance = q.abs_diff(r);
                        matches!(distance, 1..=4 | 10 | 16..=19)
                    })
                    .fold(0, |mask, r| mask | (1 << r))
            })
            .collect();
        let rows: Vec<_> = masks.iter().copied().map(BigUint::from).collect();
        let wires: Vec<_> = (0..n)
            .map(|q| Wire {
                phase: ((5 * q + 1) % 8) as u8,
                ..Wire::default()
            })
            .collect();
        let region = (BigUint::one() << n) - 1u8;
        let mut budget = u64::MAX;
        let frontier = Frontier::compile(&rows, &wires, &region, 1, &mut budget).unwrap();
        assert!(frontier.layers.iter().any(|l| l.outputs >= 512));
        let address = 0x6a3d5u32;
        let mut expected = [[0i32; 4]; 2];
        let mut x = 0u32;
        let mut phase = 0u8;
        // Gray-code enumeration changes exactly one bit of the original
        // quadratic phase. It never projects or forgets a variable.
        for step in 0u32..(1 << n) {
            if step != 0 {
                let q = step.trailing_zeros() as usize;
                let local = wires[q].phase;
                let cz = (x & masks[q]).count_ones() & 1;
                x ^= 1 << q;
                phase =
                    (phase + if x & (1 << q) == 0 { 8 - local } else { local } + 4 * cz as u8) & 7;
            }
            let negative = (phase >> 2) ^ ((x & address).count_ones() as u8 & 1);
            expected[(x.count_ones() % 2) as usize][(phase & 3) as usize] +=
                1 - 2 * i32::from(negative);
        }
        assert_eq!(
            frontier.parity_sums(&address.into()),
            expected.map(|v| v.map(BigInt::from))
        );
    }

    #[test]
    fn wide_cycle_preserves_large_exact_coefficients_and_symmetry_zeros() {
        // On a cycle the unrestricted sum is trace([[1,1],[1,-1]]^n).
        // Negating odd assignments gives trace([[1,1],[-1,1]]^n).
        // At multiples of eight both traces are exactly 2^(1+n/2).
        let n = 320;
        let rows: Vec<_> = (0..n)
            .map(|i| (BigUint::one() << ((i + 1) % n)) | (BigUint::one() << ((i + n - 1) % n)))
            .collect();
        let wires = vec![Wire::default(); n];
        let region = (BigUint::one() << n) - 1u8;
        let mut budget = u64::MAX;
        let plan = Frontier::compile(&rows, &wires, &region, 2, &mut budget).unwrap();
        let [even, odd] = plan.parity_sums(&BigUint::zero());
        assert_eq!(
            even,
            [BigInt::one() << (1 + n / 2), 0.into(), 0.into(), 0.into()]
        );
        assert_eq!(odd, Coeff::default());
    }
}
