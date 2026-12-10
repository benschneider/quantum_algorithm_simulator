//! Pair updates for registry matrices with one nonzero transition direction.
use super::{dense, Factor, FactorState, Operation};
use nalgebra::DMatrix;
use num_complex::{Complex32, Complex64};

#[derive(Clone, Copy)]
enum Block {
    Identity,
    Diagonal(Complex64, Complex64),
    Exchange(Complex64, Complex64),
    Full([[Complex64; 2]; 2]),
}
impl Block {
    fn new(matrix: &DMatrix<Complex32>, low: usize, high: usize) -> Self {
        let rows = [low, high].map(|r| {
            [low, high].map(|c| {
                let v = matrix[(r, c)];
                Complex64::new(v.re as f64, v.im as f64)
            })
        });
        Self::from_rows(rows)
    }

    fn from_rows(rows: [[Complex64; 2]; 2]) -> Self {
        let [[p, q], [r, s]] = rows;
        if q == Complex64::ZERO && r == Complex64::ZERO {
            if p == Complex64::ONE && s == Complex64::ONE {
                Self::Identity
            } else {
                Self::Diagonal(p, s)
            }
        } else if p == Complex64::ZERO && s == Complex64::ZERO {
            Self::Exchange(q, r)
        } else {
            Self::Full(rows)
        }
    }
    // The ordered dot product starts at +0. For finite inputs a zero
    // coefficient adds a signed zero, which cannot change that sum.
    // The two remaining products can appear in either column order
    // after mapping to factor bits. Their binary addition is commutative
    // and the leading +0 gives the same zero sign in either order.
    #[inline(always)]
    fn apply(&self, lo: &mut [Complex64], hi: &mut [Complex64], norm: f64) {
        // The portable norm pass restores positive zero for every output.
        // Native rows include it here, allowing a read-only norm.
        #[inline]
        fn first(z: Complex64) -> Complex64 {
            if cfg!(target_arch = "wasm32") {
                z
            } else {
                Complex64::ZERO + z
            }
        }
        #[cfg(target_arch = "wasm32")]
        let norm = {
            debug_assert_eq!(norm, 1.0);
            1.0
        };
        match *self {
            Self::Identity => dense::rotate_pairs(lo, hi, norm, |a, b| (first(a), first(b))),
            Self::Diagonal(p, s) => {
                dense::rotate_pairs(lo, hi, norm, |a, b| (first(p * a), first(s * b)))
            }
            Self::Exchange(q, r) => {
                dense::rotate_pairs(lo, hi, norm, |a, b| (first(q * b), first(r * a)))
            }
            Self::Full([[p, q], [r, s]]) => dense::rotate_pairs(lo, hi, norm, |a, b| {
                (first(p * a) + q * b, first(r * a) + s * b)
            }),
        }
    }
}

// Each off-diagonal nonzero must connect r with r XOR direction.
// This involution partitions the local basis into disjoint pairs.
// For diagonal matrices every direction works.
fn direction(matrix: &DMatrix<Complex32>) -> Option<usize> {
    let n = matrix.nrows();
    if matrix.ncols() != n || !matches!(n, 2 | 4 | 8) {
        return None;
    }
    if n == 2 {
        return Some(1);
    }
    let mut direction = 0;
    for c in 0..n {
        for r in 0..n {
            if r != c && matrix[(r, c)] != Complex32::ZERO {
                let delta = r ^ c;
                if direction != 0 && direction != delta {
                    return None;
                }
                direction = delta;
            }
        }
    }
    Some(direction.max(1))
}

impl Factor {
    pub(super) fn apply_matrix_pairs(
        &mut self,
        op: &Operation,
        matrix: &DMatrix<Complex32>,
        input_norm: f64,
        tiles: &mut dense::GateTiles,
    ) -> Option<f64> {
        let delta = direction(matrix)?;
        let size = matrix.nrows();
        self.apply_pair_blocks(op, size, delta, input_norm, tiles, |lo, hi| {
            Block::new(matrix, lo, hi)
        })
    }

    pub(super) fn apply_power_pairs(
        &mut self,
        op: &Operation,
        exponent: f64,
        input_norm: f64,
        tiles: &mut dense::GateTiles,
    ) -> Option<f64> {
        let matrix = crate::core::gates::pauli_power_matrix(&op.id, exponent);
        let active = Block::from_rows([0, 1].map(|r| [0, 1].map(|c| matrix[(r, c)])));
        // The smaller physical wire is the more significant matrix bit.
        let (size, target_bit) = match op.qubits.as_slice() {
            [_] => (2, 1),
            [control, target] => (4, 1 << usize::from(target < control)),
            _ => return None,
        };
        self.apply_pair_blocks(op, size, target_bit, input_norm, tiles, |low, _| {
            if size == 2 || low != 0 {
                active
            } else {
                Block::Identity
            }
        })
    }

    fn apply_pair_blocks(
        &mut self,
        op: &Operation,
        size: usize,
        delta: usize,
        input_norm: f64,
        tiles: &mut dense::GateTiles,
        block: impl Fn(usize, usize) -> Block,
    ) -> Option<f64> {
        if op.qubits.len() != size.trailing_zeros() as usize {
            return None;
        }
        if size == 2 {
            let stride = 1 << self.local_bit(op.qubits[0]);
            let pair = block(0, 1);
            let FactorState::Group(values) = &mut self.state else {
                return None;
            };
            return Some(dense::update_pairs_and_sum::<true>(
                values,
                stride,
                1,
                tiles,
                |_, lo, hi| pair.apply(lo, hi, input_norm),
            ));
        }
        let mut bits = self.matrix_bits(op);
        let mut mask = 0usize;
        for (i, &shift) in bits.iter().enumerate() {
            if delta & (1 << i) != 0 {
                mask |= 1 << shift;
            }
        }
        // Choose the highest changing factor bit. Its two halves pair
        // bijectively, with the lower changing bits giving the offset XOR.
        let top = mask.ilog2() as usize;
        let bit = bits.iter().position(|&b| b == top).unwrap();
        let stride = 1 << bits.remove(bit);
        let flip = mask ^ stride;
        let mut selector = [0usize; 2];
        let mut run = stride;
        for (dst, &shift) in selector.iter_mut().zip(&bits) {
            *dst = 1 << shift;
            run = run.min(*dst);
        }
        // Inserting the target bit maps each selector value back to
        // the registry address in the low physical half.
        let m = 1 << bit;
        let mut blocks = [block(0, delta); 4];
        for (index, slot) in blocks[..size / 2].iter_mut().enumerate().skip(1) {
            let low = (index & (m - 1)) | ((index & !(m - 1)) << 1);
            *slot = block(low, low ^ delta);
        }
        let FactorState::Group(values) = &mut self.state else {
            return None;
        };
        // Every lower changing bit participates in the selector. Thus
        // XOR permutes aligned runs without changing offsets within a run.
        // The minimum span keeps each permuted run inside the worker slice.
        let apply = |base: usize, lo: &mut [Complex64], hi: &mut [Complex64]| {
            let select = |pos: usize| {
                usize::from(pos & selector[0] != 0) | (usize::from(pos & selector[1] != 0) << 1)
            };
            if lo.len() <= run {
                blocks[select(base)].apply(lo, hi, input_norm);
            } else if flip != 0 {
                for (i, l) in lo.chunks_exact_mut(run).enumerate() {
                    let j = (i * run) ^ flip;
                    blocks[select(base + i * run)].apply(l, &mut hi[j..j + run], input_norm);
                }
            } else {
                for (i, (l, h)) in lo
                    .chunks_exact_mut(run)
                    .zip(hi.chunks_exact_mut(run))
                    .enumerate()
                {
                    blocks[select(base + i * run)].apply(l, h, input_norm);
                }
            }
        };
        Some(dense::update_pairs_and_sum::<true>(
            values,
            stride,
            (flip + 1).next_power_of_two(),
            tiles,
            apply,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::Gate;

    #[test]
    fn even_the_smallest_second_coupling_declines_pair_execution() {
        let mut matrix = DMatrix::identity(8, 8);
        assert_eq!(direction(&matrix), Some(1));
        matrix[(1, 5)] = Complex32::new(0., f32::from_bits(1));
        assert_eq!(direction(&matrix), Some(4));
        matrix[(0, 2)] = Complex32::new(f32::from_bits(1), 0.);
        assert_eq!(direction(&matrix), None);
        let mut factor = input(6);
        let before = factor.clone();
        let op = Operation::new(Gate::CCNOT, vec![3, 1, 4], vec![]);
        assert_eq!(
            factor.apply_matrix_pairs(&op, &matrix, 1.0, &mut Default::default()),
            None
        );
        same(&factor, &before);
    }

    fn input(n: u32) -> Factor {
        let mut wires: Vec<_> = (0..n).rev().collect();
        wires.rotate_left(2);
        Factor {
            order: 0,
            wires: wires.into_iter().collect(),
            state: FactorState::Group(
                (0..1usize << n)
                    .map(|i| match i % 7 {
                        0 => Complex64::new(-0., -0.),
                        1 => Complex64::new(-f64::from_bits(1), f64::from_bits(3)),
                        _ => Complex64::new(
                            ((i % 41) as f64 - 17.) * 0.013,
                            ((i % 31) as f64 - 15.) * 0.021,
                        ),
                    })
                    .collect(),
            ),
        }
    }
    fn same(a: &Factor, b: &Factor) {
        for (x, y) in a.amplitudes().iter().zip(b.amplitudes()) {
            assert_eq!(
                (x.re.to_bits(), x.im.to_bits()),
                (y.re.to_bits(), y.im.to_bits())
            );
        }
    }
    fn check(n: u32, operands: Vec<u32>, delta: usize) {
        let size = 1 << operands.len();
        let mut matrix = DMatrix::from_element(size, size, Complex32::new(-0., 0.));
        let m = 1 << delta.ilog2();
        // Distinct complex blocks selected by up to two independent bits.
        for low in (0..size).filter(|i| i & m == 0) {
            let high = low ^ delta;
            if low == 0 && size > 2 {
                matrix[(low, low)] = Complex32::ONE;
                matrix[(high, high)] = Complex32::ONE;
                continue;
            }
            matrix[(low, low)] = Complex32::new(0.125 * (low + 1) as f32, -0.);
            matrix[(low, high)] = Complex32::new(0.31, -0.73);
            matrix[(high, low)] = Complex32::new(-0.91, 0.17);
            matrix[(high, high)] = Complex32::new(0.25, 0.125 * high as f32);
        }
        let op = Operation::new(Gate::CCNOT, operands, vec![]);
        let mut x = input(n);
        let mut y = x.clone();
        y.apply_matrix_entries(&op, &matrix);
        let expected = y.amplitudes().iter().fold(0., |s, z| s + z.norm_sqr());
        let actual = x
            .apply_matrix_pairs(&op, &matrix, 1.0, &mut Default::default())
            .unwrap();
        assert_eq!(actual.to_bits(), expected.to_bits());
        same(&x, &y);
    }
    #[test]
    fn block_selection_matches_complete_rows_in_scrambled_factor_order() {
        for operands in [
            vec![3],
            vec![4, 1],
            vec![1, 4],
            vec![2, 5, 1],
            vec![1, 4, 0],
        ] {
            for delta in 1..1 << operands.len() {
                check(6, operands.clone(), delta);
            }
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn parallel_tiles_keep_the_physical_selector_bits() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        pool.install(|| {
            // Bits span both sides of the 1,024-amplitude tile boundary.
            for delta in 1..8 {
                check(18, vec![16, 3, 12], delta);
            }
        });
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn exchanges_across_the_highest_factor_bits_stay_in_bounds() {
        for threads in [2, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| check(18, vec![16, 17, 1], 7));
        }
    }

    #[test]
    fn positive_zero_restored_for_every_matrix_block_kind() {
        let z = Complex32::new;
        let tiny = f32::from_bits(1);
        let op = Operation::new(Gate::XPow, vec![3], vec![0.37]);
        for entries in [
            [z(1., -0.), z(-0., 0.), z(-0., -0.), z(1., 0.)],
            [z(-tiny, tiny), z(-0., 0.), z(0., -0.), z(-1., -0.)],
            [z(0., -0.), z(0., -1.), z(-tiny, -0.), z(-0., -0.)],
            [z(-1., -0.), z(tiny, -tiny), z(-tiny, 0.), z(0., 1.)],
        ] {
            let matrix = DMatrix::from_row_slice(2, 2, &entries);
            for n in [6, 10] {
                let mut a = input(n);
                let mut b = a.clone();
                b.apply_matrix_entries(&op, &matrix);
                let squared = b.amplitudes().iter().fold(0., |s, z| s + z.norm_sqr());
                let actual = a
                    .apply_matrix_pairs(&op, &matrix, 1., &mut Default::default())
                    .unwrap();
                assert_eq!(actual.to_bits(), squared.to_bits());
                same(&a, &b);
            }
        }
    }

    #[test]
    fn incompatible_matrix_materializes_before_full_row_update() {
        // Nonzero entries on two distinct directions force the generic
        // path on an already joined factor.
        let matrix = DMatrix::from_fn(4, 4, |r, c| {
            Complex32::new((r + c + 1) as f32 * 0.17, (r as f32 - c as f32) * 0.04)
        });
        assert_eq!(direction(&matrix), None);
        let op = Operation::new(Gate::CYPow, vec![1, 3], vec![0.37]);
        let mut a = input(6);
        let mut b = a.clone();
        let norm = 1.13;
        b.materialize_norm(norm);
        b.apply_matrix_entries(&op, &matrix);
        b.normalize_group(&op).unwrap();
        a.apply_evaluated_matrix(&op, &matrix, norm, &mut Default::default())
            .unwrap();
        same(&a, &b);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn deferred_matrix_norm_survives_relabel_and_flushes_before_observation() {
        use super::super::EvolutionScratch;
        use crate::circuit::Circuit;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        pool.install(|| {
            let mut c = Circuit::new(19);
            c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
            for q in 1..16 {
                c.steps
                    .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])]);
            }
            // An independent |-> target for phase kickback.
            c.steps
                .push(vec![Operation::new(Gate::X, vec![18], vec![])]);
            c.steps
                .push(vec![Operation::new(Gate::H, vec![18], vec![])]);
            let mut eager = c.run_grouped_prefix(c.steps.len()).unwrap();
            let mut deferred = eager.clone();
            let mut scratch = EvolutionScratch::default();
            let mut reference = EvolutionScratch::default();
            let rot = || Operation::new(Gate::XPow, vec![3], vec![0.37]);
            for (i, op) in [
                // The f32 registry coefficients produce a nonunit divisor,
                // ensuring the following relabel and no-ops must preserve it.
                Operation::new(Gate::Rx, vec![3], vec![0.37]),
                Operation::new(Gate::SWAP, vec![0, 16], vec![]),
                Operation::new(Gate::CXPow, vec![1, 2], vec![0.]),
                Operation::new(Gate::CX, vec![17, 2], vec![]),
                Operation::new(Gate::YPow, vec![16], vec![0.23]),
                Operation::new(Gate::SYC, vec![15, 16], vec![]),
                rot(),
                Operation::new(Gate::CZ, vec![15, 3], vec![]),
                rot(),
                Operation::new(Gate::CRz, vec![15, 2], vec![0.17]),
                rot(),
                Operation::new(Gate::CX, vec![1, 18], vec![]),
                rot(),
                Operation::new(Gate::CYPow, vec![16, 0], vec![0.14]),
                rot(),
                Operation::new(Gate::H, vec![17], vec![]),
                rot(),
            ]
            .into_iter()
            .enumerate()
            {
                eager.apply(&op, &c.registry, &mut reference).unwrap();
                eager.take_input_norm(&mut reference.division, None);
                deferred.apply(&op, &c.registry, &mut scratch).unwrap();
                if i < 4 {
                    assert!(scratch.division.is_some());
                }
                let mut snapshot = deferred.clone();
                let mut pending = scratch.division;
                snapshot.take_input_norm(&mut pending, None);
                assert_eq!(snapshot.wire_locations, eager.wire_locations);
                assert_eq!(snapshot.factors.len(), eager.factors.len());
                for (a, b) in snapshot.factors.iter().zip(&eager.factors) {
                    assert_eq!(a.wires, b.wires);
                    same(a, b);
                }
            }
            deferred.take_input_norm(&mut scratch.division, None);
            assert_eq!(deferred.sample(256, 53), eager.sample(256, 53));
        });
    }
}
