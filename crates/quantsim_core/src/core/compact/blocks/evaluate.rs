//! Binary tensor contraction for a batch of computational-basis addresses.
use super::{
    plan::{Cache, Merge},
    Leaf,
};
#[cfg(test)]
pub(super) mod local_sum;
#[cfg(not(target_arch = "wasm32"))]
mod queries;

use matrixmultiply::{zgemm, CGemmOption};
use nalgebra::DMatrixViewMut;
use num_complex::Complex64;
use std::borrow::Cow;
use std::collections::HashMap;
use std::rc::Rc;

const MACS_PER_TASK: usize = 64 * 1024;
#[cfg(not(target_arch = "wasm32"))]
const PACK_ENTRIES_PER_TASK: usize = 8192;

/// Fold a tensor's selected row and column axes into a matrix. Consecutive
/// groups in either order are already suitable for strided multiplication.
struct MatrixLayout {
    rows: usize,
    cols: usize,
    row_stride: usize,
    col_stride: usize,
    permutation_deltas: Vec<usize>,
}

impl MatrixLayout {
    fn new(axes: &[usize], row_axes: &[usize], col_axes: &[usize]) -> Self {
        let (rows, cols) = (1 << row_axes.len(), 1 << col_axes.len());
        let mut layout = Self {
            rows,
            cols,
            row_stride: cols,
            col_stride: 1,
            permutation_deltas: Vec::new(),
        };
        if axes.iter().eq(row_axes.iter().chain(col_axes)) {
            return layout;
        }
        if axes.iter().eq(col_axes.iter().chain(row_axes)) {
            layout.row_stride = 1;
            layout.col_stride = rows;
            return layout;
        }

        // Incrementing a packed address flips its trailing ones and the
        // next bit. Translate that change to one XOR in the source tensor.
        let mut delta = 0;
        for axis in row_axes.iter().chain(col_axes).rev() {
            let position = axes.iter().position(|x| x == axis).unwrap();
            delta ^= 1 << (axes.len() - position - 1);
            layout.permutation_deltas.push(delta);
        }
        layout
    }

    fn matrix<'a>(&self, data: &'a [Complex64], _workers: usize) -> Cow<'a, [Complex64]> {
        assert_eq!(data.len(), self.rows * self.cols);
        if self.permutation_deltas.is_empty() {
            return Cow::Borrowed(data);
        }
        #[cfg(not(target_arch = "wasm32"))]
        if data.len() >= 2 * PACK_ENTRIES_PER_TASK && _workers > 1 {
            use rayon::prelude::*;
            let mut packed = vec![Complex64::ZERO; data.len()];
            let grain = data.len().div_ceil(_workers).max(PACK_ENTRIES_PER_TASK);
            packed
                .par_chunks_mut(grain)
                .enumerate()
                .for_each(|(i, chunk)| {
                    let start = i * grain;
                    // Each delta is the XOR of all mapped bits through its
                    // position. Gray coding recovers the mapped starting index.
                    let mut flips = start ^ (start >> 1);
                    let mut source = 0;
                    while flips != 0 {
                        source ^= self.permutation_deltas[flips.trailing_zeros() as usize];
                        flips &= flips - 1;
                    }
                    chunk[0] = data[source];
                    for (next, slot) in (start + 1..).zip(&mut chunk[1..]) {
                        source ^= self.permutation_deltas[next.trailing_zeros() as usize];
                        *slot = data[source];
                    }
                });
            return Cow::Owned(packed);
        }
        let mut packed = Vec::with_capacity(data.len());
        let mut source = 0;
        packed.push(data[source]);
        for next in 1..data.len() {
            source ^= self.permutation_deltas[next.trailing_zeros() as usize];
            packed.push(data[source]);
        }
        Cow::Owned(packed)
    }
}

struct Contraction {
    left: MatrixLayout,
    right: MatrixLayout,
}

impl Contraction {
    fn new(left: &[usize], right: &[usize]) -> Self {
        let (common, free_left): (Vec<_>, Vec<_>) =
            left.iter().copied().partition(|edge| right.contains(edge));
        let free_right: Vec<_> = right
            .iter()
            .copied()
            .filter(|e| !left.contains(e))
            .collect();
        Self {
            left: MatrixLayout::new(left, &free_left, &common),
            right: MatrixLayout::new(right, &common, &free_right),
        }
    }

    fn apply(&self, a: &[Complex64], b: &[Complex64], workers: usize) -> Vec<Complex64> {
        let a = self.left.matrix(a, workers);
        let b = self.right.matrix(b, workers);
        let (m, k, n) = (self.left.rows, self.left.cols, self.right.cols);
        let (ar, ac) = (self.left.row_stride, self.left.col_stride);
        let (br, bc) = (self.right.row_stride, self.right.col_stride);

        if k == 1 {
            return a
                .iter()
                .flat_map(|x| b.iter().map(move |y| *x * *y))
                .collect();
        }
        if m == 1 && n == 1 {
            return vec![a.iter().zip(b.iter()).map(|(x, y)| *x * *y).sum()];
        }
        let mut result = vec![Complex64::ZERO; m * n];
        if (m * n) <= 256 / k {
            for row in 0..m {
                for i in 0..k {
                    let x = a[row * ar + i * ac];
                    for col in 0..n {
                        result[row * n + col] += x * b[i * br + col * bc];
                    }
                }
            }
            return result;
        }
        let output = DMatrixViewMut::from_slice(&mut result, n, m);
        // matrixmultiply's internal packing and Rayon scheduling both cost
        // work per tile. Keep at least this many complex MACs per task.
        let tasks = ((m * n).saturating_mul(k) / MACS_PER_TASK).clamp(1, workers);
        self.gemm(&a, &b, output, tasks);
        result
    }

    // The column-major view represents the transpose of our row-major output.
    // Its disjoint subviews retain the parent strides, including on column cuts.
    fn gemm(
        &self,
        a: &[Complex64],
        b: &[Complex64],
        mut output: DMatrixViewMut<'_, Complex64>,
        _tasks: usize,
    ) {
        let (n, m) = output.shape();
        #[cfg(not(target_arch = "wasm32"))]
        if _tasks > 1 && m.max(n) > 1 {
            let left_tasks = _tasks / 2;
            let right_tasks = _tasks - left_tasks;
            // Cut the larger output axis, leaving the entire contracted axis
            // to each worker. This also limits duplicate operand packing.
            if n > m {
                let mid = n / 2;
                let (x, y) = output.rows_range_pair_mut(..mid, mid..);
                rayon::join(
                    || self.gemm(a, b, x, left_tasks),
                    || self.gemm(a, &b[mid * self.right.col_stride..], y, right_tasks),
                );
            } else {
                let mid = m / 2;
                let (x, y) = output.columns_range_pair_mut(..mid, mid..);
                rayon::join(
                    || self.gemm(a, b, x, left_tasks),
                    || self.gemm(&a[mid * self.left.row_stride..], b, y, right_tasks),
                );
            }
            return;
        }
        let (cc, cr) = output.strides();
        // SAFETY: MatrixLayout supplies the operand strides. Each split
        // offsets the corresponding input by its output-axis position and
        // writes only its own disjoint output view. Complex64 is repr(C).
        unsafe {
            zgemm(
                CGemmOption::Standard,
                CGemmOption::Standard,
                m,
                self.left.cols,
                n,
                [1.0, 0.0],
                a.as_ptr().cast(),
                self.left.row_stride as isize,
                self.left.col_stride as isize,
                b.as_ptr().cast(),
                self.right.row_stride as isize,
                self.right.col_stride as isize,
                [0.0, 0.0],
                output.as_mut_ptr().cast(),
                cr as isize,
                cc as isize,
            );
        }
    }
}

enum Tensor<'a> {
    Leaf(&'a [Complex64]),
    Computed(Rc<Vec<Complex64>>),
}

impl Tensor<'_> {
    fn values(&self) -> &[Complex64] {
        match self {
            Self::Leaf(data) => data,
            Self::Computed(data) => data,
        }
    }
}

struct Evaluator<'a> {
    leaves: &'a [Leaf],
    merges: &'a [Merge],
    contractions: Vec<Contraction>,
    workers: usize,
    cache: Vec<HashMap<u128, Rc<Vec<Complex64>>>>,
    #[cfg(test)]
    computed: Vec<usize>,
}

impl<'a> Evaluator<'a> {
    fn contractions(leaves: &[Leaf], merges: &[Merge]) -> Vec<Contraction> {
        let axes = |index: usize| -> &[usize] {
            match leaves.get(index) {
                Some(leaf) => &leaf.axes,
                None => &merges[index - leaves.len()].axes,
            }
        };
        merges
            .iter()
            .map(|m| Contraction::new(axes(m.left), axes(m.right)))
            .collect()
    }
    fn new(
        leaves: &'a [Leaf],
        merges: &'a [Merge],
        contractions: Vec<Contraction>,
        workers: usize,
    ) -> Self {
        Self {
            leaves,
            merges,
            contractions,
            workers,
            cache: (0..merges.len()).map(|_| HashMap::new()).collect(),
            #[cfg(test)]
            computed: vec![0; merges.len()],
        }
    }

    fn visit(&mut self, index: usize, address: u128) -> Tensor<'a> {
        if let Some(leaf) = self.leaves.get(index) {
            return Tensor::Leaf(leaf.row(address));
        }
        let offset = index - self.leaves.len();
        let merge = &self.merges[offset];
        let key = address & merge.mask;
        if merge.cache != Cache::None {
            if let Some(value) = self.cache[offset].get(&key) {
                return Tensor::Computed(Rc::clone(value));
            }
        }
        #[cfg(test)]
        {
            self.computed[offset] += 1;
        }
        let left = self.visit(merge.left, address);
        let right = self.visit(merge.right, address);
        let result =
            Rc::new(self.contractions[offset].apply(left.values(), right.values(), self.workers));
        if merge.cache != Cache::None {
            self.cache[offset].insert(key, Rc::clone(&result));
        }
        Tensor::Computed(result)
    }

    fn visit_batch(&mut self, addresses: &[u128], mut read: impl FnMut(usize, &[Complex64])) {
        let root = self.leaves.len() + self.merges.len() - 1;
        if let Some(step) = self
            .merges
            .iter()
            .position(|m| m.cache == Cache::CurrentKey)
        {
            let mask = self.merges[step].mask;
            let mut order: Vec<_> = (0..addresses.len()).collect();
            order.sort_unstable_by_key(|&i| addresses[i] & mask);
            for group in order.chunk_by(|&a, &b| addresses[a] & mask == addresses[b] & mask) {
                self.cache[step].clear();
                for &i in group {
                    read(i, self.visit(root, addresses[i]).values());
                }
            }
        } else {
            for (i, &address) in addresses.iter().enumerate() {
                read(i, self.visit(root, address).values());
            }
        }
    }

    fn batch(&mut self, addresses: &[u128]) -> Vec<Complex64> {
        let mut values = vec![Complex64::ZERO; addresses.len()];
        self.visit_batch(addresses, |i, row| {
            debug_assert_eq!(row.len(), 1);
            values[i] = row[0];
        });
        values
    }
}

/// Contract two fixed-output leaves, preserving the evaluator's axis order.
pub(super) fn merge_scalar(left: &Leaf, right: &Leaf) -> Leaf {
    let axes = left
        .axes
        .iter()
        .filter(|e| !right.axes.contains(e))
        .chain(right.axes.iter().filter(|e| !left.axes.contains(e)))
        .copied()
        .collect();
    Leaf {
        axes,
        mask: 0,
        values: Contraction::new(&left.axes, &right.axes).apply(&left.values, &right.values, 1),
    }
}

// Process one slice group at a time under the sliced tree's workspace limit.
// Large contractions within the group still use the native worker pool.
pub(super) fn slice_batch(
    leaves: &[Leaf],
    merges: &[Merge],
    assignments: &[u128],
) -> Vec<Complex64> {
    let mut sums = vec![Complex64::ZERO; assignments.len()];
    slice_outputs(leaves, merges, assignments, |i, row| {
        debug_assert_eq!(row.len(), 1);
        sums[i] = row[0];
    });
    sums
}

/// Stream each root tensor while the budgeted cut cache remains live.
pub(super) fn slice_outputs(
    leaves: &[Leaf],
    merges: &[Merge],
    assignments: &[u128],
    read: impl FnMut(usize, &[Complex64]),
) {
    #[cfg(not(target_arch = "wasm32"))]
    let workers = rayon::current_num_threads();
    #[cfg(target_arch = "wasm32")]
    let workers = 1;
    Evaluator::new(
        leaves,
        merges,
        Evaluator::contractions(leaves, merges),
        workers,
    )
    .visit_batch(assignments, read)
}

pub(super) fn evaluate(
    leaves: &[Leaf],
    merges: &[Merge],
    addresses: &[u128],
    _tree_peak: usize,
) -> Vec<Complex64> {
    let contractions = Evaluator::contractions(leaves, merges);
    #[cfg(not(target_arch = "wasm32"))]
    let large = contractions.iter().any(|op| {
        let (m, k, n) = (op.left.rows, op.left.cols, op.right.cols);
        (m * n).saturating_mul(k) >= 2 * MACS_PER_TASK && k > 1 && (m > 1 || n > 1)
            || [&op.left, &op.right].iter().any(|p| {
                !p.permutation_deltas.is_empty() && p.rows * p.cols >= 2 * PACK_ENTRIES_PER_TASK
            })
    });
    #[cfg(not(target_arch = "wasm32"))]
    if large {
        let workers = rayon::current_num_threads();
        if workers > 1 {
            if let Some(values) = queries::batch(
                leaves,
                merges,
                &contractions,
                addresses,
                _tree_peak,
                workers,
            ) {
                return values;
            }
            // With a single query group or a tight memory budget, tile individual kernels.
            return rayon::scope(|_| {
                Evaluator::new(leaves, merges, contractions, workers).batch(addresses)
            });
        }
    }
    Evaluator::new(leaves, merges, contractions, 1).batch(addresses)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contracts_interleaved_and_transposed_axes_without_conjugation() {
        let left_axes = [3, 0, 6, 1, 7, 2];
        let right_axes = [4, 5, 8, 0, 1, 2];
        let left: Vec<_> = (0..64).map(|n| Complex64::new(n as f64, 1.0)).collect();
        let right: Vec<_> = (0..64).map(|n| Complex64::new(1.0, n as f64)).collect();
        let index =
            |axes: &[usize], bits: usize| axes.iter().fold(0, |i, &q| (i << 1) | ((bits >> q) & 1));
        let mut expected = vec![Complex64::ZERO; 64];
        for bits in 0..512 {
            expected[index(&[3, 6, 7, 4, 5, 8], bits)] +=
                left[index(&left_axes, bits)] * right[index(&right_axes, bits)];
        }
        assert_eq!(
            Contraction::new(&left_axes, &right_axes).apply(&left, &right, 1),
            expected
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn parallel_tiles_match_serial_for_strided_inputs_and_uneven_packing_chunks() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap();
        let data = |len: usize| -> Vec<_> {
            (0..len)
                .map(|i| Complex64::new((i % 43) as f64 / 27.0, (i % 31) as f64 / 19.0))
                .collect()
        };
        // The left operand requires packing a permutation of 65536 elements.
        // Three workers start their chunks at non-power-of-two positions.
        let common: Vec<_> = (0..8).collect();
        let left_outer: Vec<_> = (8..16).collect();
        let left_axes: Vec<_> = (0..8).flat_map(|i| [i, i + 8]).collect();
        let left = data(1 << 16);
        let layout = MatrixLayout::new(&left_axes, &left_outer, &common);
        assert_eq!(
            layout.matrix(&left, 1),
            pool.install(|| layout.matrix(&left, 3))
        );
        // Exercise a row cut and a column cut, including a noncontiguous
        // output subview and a transposed right operand.
        for (row_axes, col_axes) in [(6, 4), (4, 6)] {
            let left_axes: Vec<_> = (0..8 + row_axes).collect();
            let right_axes: Vec<_> = (16..16 + col_axes).chain(0..8).collect();
            let contraction = Contraction::new(&left_axes, &right_axes);
            let a = data(1 << left_axes.len());
            let b = data(1 << right_axes.len());
            let expected = contraction.apply(&a, &b, 1);
            let actual = pool.install(|| contraction.apply(&a, &b, 3));
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn projected_cache_reuses_subtree_with_duplicate_queries() {
        let leaf = |mask, vals: &[f64]| Leaf {
            axes: vec![],
            mask,
            values: vals.iter().map(|&x| Complex64::new(x, 0.0)).collect(),
        };
        let merge = |left, right, mask| Merge {
            left,
            right,
            axes: vec![],
            mask,
            cache: Cache::AllKeys,
        };
        let leaves = [
            leaf(1, &[1.0, 2.0]),
            leaf(2, &[3.0, 5.0]),
            leaf(4, &[7.0, 11.0]),
        ];
        let mut merges = [merge(0, 1, 3), merge(3, 2, 7)];
        let batch = evaluate(&leaves, &merges, &[7, 3, 7, 1, 0], 128);
        assert_eq!(
            batch.iter().map(|z| z.re).collect::<Vec<_>>(),
            [110.0, 70.0, 110.0, 42.0, 21.0]
        );
        // Alternate two different addresses sharing each projected key. Root
        // values must be emitted in query order, with one subtree build per key.
        merges[0].cache = Cache::CurrentKey;
        merges[1].cache = Cache::None;
        let mut evaluator = Evaluator::new(
            &leaves,
            &merges,
            Evaluator::contractions(&leaves, &merges),
            1,
        );
        let values = evaluator.batch(&[7, 1, 3, 5, 7, 0]);
        assert_eq!(
            values.iter().map(|z| z.re).collect::<Vec<_>>(),
            [110.0, 42.0, 70.0, 66.0, 110.0, 21.0]
        );
        assert_eq!(evaluator.computed, [3, 6]);
        assert_eq!(evaluator.cache[0].len(), 1);
    }
}
