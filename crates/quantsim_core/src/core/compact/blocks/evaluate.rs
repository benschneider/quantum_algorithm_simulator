//! Binary tensor contraction for a batch of computational-basis addresses.
use super::{
    plan::{Cache, Merge},
    Leaf,
};
#[cfg(test)]
pub(super) mod local_sum;
mod pages;
mod row_tree;
pub(super) use row_tree::RowTree;
#[cfg(not(target_arch = "wasm32"))]
mod queries;
pub(in crate::core::compact) use pages::try_pages;

#[cfg(all(target_os = "macos", feature = "accelerate-gemm"))]
mod accelerate;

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

// false denotes row-major and true a strided transpose. Both borrow the input.
fn borrowed_matrix(axes: &[usize], rows: &[usize], cols: &[usize]) -> Option<bool> {
    if axes.iter().eq(rows.iter().chain(cols)) {
        Some(false)
    } else if axes.iter().eq(cols.iter().chain(rows)) {
        Some(true)
    } else {
        None
    }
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
        if let Some(transpose) = borrowed_matrix(axes, row_axes, col_axes) {
            if transpose {
                layout.row_stride = 1;
                layout.col_stride = rows;
            }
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
        Cow::Owned(pack(data, &self.permutation_deltas, _workers))
    }
}

pub(super) fn pack(data: &[Complex64], deltas: &[usize], _workers: usize) -> Vec<Complex64> {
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
                    source ^= deltas[flips.trailing_zeros() as usize];
                    flips &= flips - 1;
                }
                chunk[0] = data[source];
                for (next, slot) in (start + 1..).zip(&mut chunk[1..]) {
                    source ^= deltas[next.trailing_zeros() as usize];
                    *slot = data[source];
                }
            });
        return packed;
    }
    let mut packed = Vec::with_capacity(data.len());
    let mut source = 0;
    // If low axes stayed in place, each permuted block is contiguous in both
    // tensors. Incrementing the block index leaves those low bits unchanged.
    let fixed = deltas
        .iter()
        .enumerate()
        .take_while(|&(bit, &delta)| delta == (2usize << bit) - 1)
        .count();
    let block = 1usize << fixed;
    if block >= 8 {
        packed.extend_from_slice(&data[..block]);
        for next in 1..data.len() / block {
            source ^= deltas[fixed + next.trailing_zeros() as usize] ^ (block - 1);
            packed.extend_from_slice(&data[source..source + block]);
        }
        return packed;
    }
    packed.push(data[source]);
    for next in 1..data.len() {
        source ^= deltas[next.trailing_zeros() as usize];
        packed.push(data[source]);
    }
    packed
}

// Measure one representative complex matrix product and one axis permutation.
// No circuit timings participate in these two coefficients.
#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) fn calibration() -> (f64, f64) {
    let workers = rayon::current_num_threads();
    let left: Vec<_> = (0..14).collect();
    let right: Vec<_> = (7..21).collect();
    let op = Contraction::new(&left, &right);
    let matrix = vec![Complex64::new(0.5, -0.25); 128 * 128];
    let tensor = vec![Complex64::new(0.5, -0.25); 1 << 17];
    let axes: Vec<_> = (0..17).collect();
    let layout = MatrixLayout::new(
        &axes,
        &axes[8..],
        &axes[..8].iter().rev().copied().collect::<Vec<_>>(),
    );
    assert!(!layout.permutation_deltas.is_empty());
    let median = |f: &mut dyn FnMut()| {
        f();
        let mut times = [0; 9];
        for t in &mut times {
            let start = std::time::Instant::now();
            f();
            *t = start.elapsed().as_nanos();
        }
        times.sort_unstable();
        times[4] as f64
    };
    let mac = median(&mut || {
        std::hint::black_box(op.apply(&matrix, &matrix, workers));
    }) / 128f64.powi(3);
    let byte = median(&mut || {
        std::hint::black_box(pack(&tensor, &layout.permutation_deltas, workers));
    }) / (16 * tensor.len()) as f64;
    (mac, byte)
}

fn matrix_axes(left: &[usize], right: &[usize]) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let (common, free_left): (Vec<_>, Vec<_>) =
        left.iter().copied().partition(|edge| right.contains(edge));
    let free_right: Vec<_> = right
        .iter()
        .copied()
        .filter(|e| !left.contains(e))
        .collect();
    // The shared index can be summed in either operand's native order.
    // Prefer borrowing the larger operand when only one can remain a view.
    if common.len() > 1
        && (right.starts_with(&free_right) || right.ends_with(&free_right))
        && borrowed_matrix(right, &common, &free_right).is_none()
        && (right.len() > left.len() || borrowed_matrix(left, &free_left, &common).is_none())
    {
        let right_order: Vec<_> = right.iter().copied().filter(|e| left.contains(e)).collect();
        return (right_order, free_left, free_right);
    }
    (common, free_left, free_right)
}

/// Extra tensor copies during this matrix product, before any cache reuse.
pub(super) fn operand_pack_bytes(left: &[usize], right: &[usize]) -> (usize, usize) {
    let (common, rows, cols) = matrix_axes(left, right);
    let entries = |axes: &[usize], m: &[usize], n: &[usize]| {
        usize::from(borrowed_matrix(axes, m, n).is_none()) << axes.len()
    };
    (
        entries(left, &rows, &common) * size_of::<Complex64>(),
        entries(right, &common, &cols) * size_of::<Complex64>(),
    )
}

// The hard-budget marginal evaluator supplies the destination and accounts for
// both packed inputs. This kernel does not request BLAS workspace.
pub(super) fn contract_bounded(
    left_axes: &[usize],
    right_axes: &[usize],
    left: &[Complex64],
    right: &[Complex64],
    result: &mut [Complex64],
) {
    let op = Contraction::new(left_axes, right_axes);
    let a = op.left.matrix(left, 1);
    let b = op.right.matrix(right, 1);
    op.multiply_serial(&a, &b, result);
}

struct Contraction {
    left: MatrixLayout,
    right: MatrixLayout,
    cache_permutation: Vec<usize>,
}

impl Contraction {
    fn new(left: &[usize], right: &[usize]) -> Self {
        let (common, free_left, free_right) = matrix_axes(left, right);
        Self {
            left: MatrixLayout::new(left, &free_left, &common),
            right: MatrixLayout::new(right, &common, &free_right),
            cache_permutation: Vec::new(),
        }
    }

    fn product<const BOUNDED: bool>(
        &self,
        left: Tensor,
        right: Tensor,
        workers: usize,
    ) -> Rc<Vec<Complex64>> {
        let value = {
            // Drop each unshared source immediately after packing it.
            let left = left.into_matrix(&self.left, workers);
            let right = right.into_matrix(&self.right, workers);
            self.multiply::<BOUNDED>(left.values(), right.values(), workers)
        };
        Rc::new(self.cache_order(value, workers))
    }

    fn cache_order(&self, value: Vec<Complex64>, workers: usize) -> Vec<Complex64> {
        if self.cache_permutation.is_empty() {
            value
        } else {
            pack(&value, &self.cache_permutation, workers)
        }
    }

    #[cfg(any(test, not(target_arch = "wasm32")))]
    fn apply(&self, a: &[Complex64], b: &[Complex64], workers: usize) -> Vec<Complex64> {
        self.apply_with::<false>(a, b, workers)
    }

    fn apply_with<const BOUNDED: bool>(
        &self,
        a: &[Complex64],
        b: &[Complex64],
        workers: usize,
    ) -> Vec<Complex64> {
        let a = self.left.matrix(a, workers);
        let b = self.right.matrix(b, workers);
        self.multiply::<BOUNDED>(&a, &b, workers)
    }

    fn multiply<const BOUNDED: bool>(
        &self,
        a: &[Complex64],
        b: &[Complex64],
        workers: usize,
    ) -> Vec<Complex64> {
        let (m, k, n) = (self.left.rows, self.left.cols, self.right.cols);

        if k == 1 && !BOUNDED {
            return a
                .iter()
                .flat_map(|x| b.iter().map(move |y| *x * *y))
                .collect();
        }
        if m == 1 && n == 1 {
            return vec![a.iter().zip(b.iter()).map(|(x, y)| *x * *y).sum()];
        }
        let mut result = vec![Complex64::ZERO; m * n];
        if BOUNDED || (m * n) <= 256 / k {
            self.multiply_serial(a, b, &mut result);
            return result;
        }
        let output = DMatrixViewMut::from_slice(&mut result, n, m);
        // matrixmultiply's internal packing and Rayon scheduling both cost
        // work per tile. Keep at least this many complex MACs per task.
        let tasks = ((m * n).saturating_mul(k) / MACS_PER_TASK).clamp(1, workers);
        #[cfg(test)]
        let timing = {
            static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
            let enabled =
                *ENABLED.get_or_init(|| std::env::var_os("QUANTSIM_GEMM_PROFILE").is_some());
            (enabled && (m * n).saturating_mul(k) >= MACS_PER_TASK).then(std::time::Instant::now)
        };
        self.gemm(a, b, output, tasks);
        #[cfg(test)]
        if let Some(timer) = timing {
            eprintln!("gemm_shape {m} {k} {n} {}", timer.elapsed().as_nanos());
        }
        result
    }

    fn multiply_serial(&self, a: &[Complex64], b: &[Complex64], result: &mut [Complex64]) {
        let (m, k, n) = (self.left.rows, self.left.cols, self.right.cols);
        let (ar, ac) = (self.left.row_stride, self.left.col_stride);
        let (br, bc) = (self.right.row_stride, self.right.col_stride);
        for row in 0..m {
            for i in 0..k {
                let x = a[row * ar + i * ac];
                for col in 0..n {
                    result[row * n + col] += x * b[i * br + col * bc];
                }
            }
        }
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
        #[cfg(all(target_os = "macos", feature = "accelerate-gemm"))]
        // Narrow tiles spend more time on BLAS setup and operand packing.
        if m.min(n).min(self.left.cols) >= 16
            && (m * n).saturating_mul(self.left.cols) >= MACS_PER_TASK
            && accelerate::multiply(self, a, b, &mut output)
        {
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
    Packed(Vec<Complex64>),
}

impl Tensor<'_> {
    fn values(&self) -> &[Complex64] {
        match self {
            Self::Leaf(data) => data,
            Self::Computed(data) => data,
            Self::Packed(data) => data,
        }
    }

    fn into_matrix(self, layout: &MatrixLayout, workers: usize) -> Self {
        if layout.permutation_deltas.is_empty() {
            self
        } else {
            Self::Packed(pack(self.values(), &layout.permutation_deltas, workers))
        }
    }
}

struct Evaluator<'a> {
    leaves: &'a [Leaf],
    merges: &'a [Merge],
    contractions: Vec<Contraction>,
    workers: usize,
    cache: Vec<HashMap<u128, Rc<Vec<Complex64>>>>,
    key_limits: Option<&'a [usize]>,
    #[cfg(test)]
    computed: Vec<usize>,
}

impl<'a> Evaluator<'a> {
    fn contractions(leaves: &[Leaf], merges: &[Merge]) -> Vec<Contraction> {
        let mut ops = Self::raw_contractions(leaves, merges);
        // Every intermediate has one consumer. Store a retained value in that
        // consumer's matrix order once, then borrow it on each cache hit.
        for (i, merge) in merges.iter().enumerate() {
            let (children, parents) = ops.split_at_mut(i);
            let op = &mut parents[0];
            for (index, layout) in [(merge.left, &mut op.left), (merge.right, &mut op.right)] {
                if let Some(child) = index.checked_sub(leaves.len()) {
                    if merges[child].cache != Cache::None {
                        children[child].cache_permutation =
                            std::mem::take(&mut layout.permutation_deltas);
                    }
                }
            }
        }
        ops
    }

    fn raw_contractions(leaves: &[Leaf], merges: &[Merge]) -> Vec<Contraction> {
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
            key_limits: None,
            cache: (0..merges.len()).map(|_| HashMap::new()).collect(),
            #[cfg(test)]
            computed: vec![0; merges.len()],
        }
    }

    fn visit<const BOUNDED: bool>(&mut self, index: usize, address: u128) -> Tensor<'a> {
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
        let left = self.visit::<BOUNDED>(merge.left, address);
        let right = self.visit::<BOUNDED>(merge.right, address);
        let result = self.contractions[offset].product::<BOUNDED>(left, right, self.workers);
        if merge.cache != Cache::None {
            if self
                .key_limits
                .is_some_and(|limits| self.cache[offset].len() >= limits[offset])
            {
                self.cache[offset].clear();
            }
            self.cache[offset].insert(key, Rc::clone(&result));
        }
        Tensor::Computed(result)
    }

    fn visit_batch<const BOUNDED: bool>(
        &mut self,
        addresses: &[u128],
        mut read: impl FnMut(usize, &[Complex64]),
    ) {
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
                    read(i, self.visit::<BOUNDED>(root, addresses[i]).values());
                }
            }
        } else {
            for (i, &address) in addresses.iter().enumerate() {
                read(i, self.visit::<BOUNDED>(root, address).values());
            }
        }
    }

    fn batch(&mut self, addresses: &[u128]) -> Vec<Complex64> {
        let mut values = vec![Complex64::ZERO; addresses.len()];
        self.visit_batch::<false>(addresses, |i, row| {
            debug_assert_eq!(row.len(), 1);
            values[i] = row[0];
        });
        values
    }
}

/// Contract two fixed-output leaves, preserving the evaluator's axis order.
pub(super) fn merge_scalar(left: &Leaf, right: &Leaf) -> Leaf {
    merge_scalar_with::<false>(left, right)
}

pub(super) fn merge_scalar_bounded(left: &Leaf, right: &Leaf) -> Leaf {
    merge_scalar_with::<true>(left, right)
}

fn merge_scalar_with<const BOUNDED: bool>(left: &Leaf, right: &Leaf) -> Leaf {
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
        values: Contraction::new(&left.axes, &right.axes).apply_with::<BOUNDED>(
            &left.values,
            &right.values,
            1,
        ),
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

#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) fn scalar_groups(
    leaves: &[Leaf],
    merges: &[Merge],
    assignments: &[u128],
    lanes: usize,
) -> Option<Vec<Complex64>> {
    let kernels = Evaluator::contractions(leaves, merges);
    queries::batch_groups(
        leaves,
        merges,
        &kernels,
        assignments,
        lanes,
        rayon::current_num_threads() / lanes,
    )
}

#[cfg(any(test, not(target_arch = "wasm32")))]
#[derive(Debug, Default, Clone, Copy)]
pub(super) struct KernelWork {
    pub(super) macs: u128,
    pub(super) packed_bytes: u128,
    pub(super) large_calls: u128,
}

#[cfg(any(test, not(target_arch = "wasm32")))]
impl KernelWork {
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn dominates(&self, prior: &Self) -> bool {
        self.macs <= prior.macs
            && self.packed_bytes <= prior.packed_bytes
            && self.large_calls <= prior.large_calls
    }

    fn count(&mut self, op: &Contraction, calls: usize) {
        let (m, k, n) = (op.left.rows, op.left.cols, op.right.cols);
        let macs = m as u128 * k as u128 * n as u128;
        self.macs += calls as u128 * macs;
        let entries = usize::from(!op.left.permutation_deltas.is_empty()) * m * k
            + usize::from(!op.right.permutation_deltas.is_empty()) * k * n
            + usize::from(!op.cache_permutation.is_empty()) * m * n;
        self.packed_bytes += entries as u128 * calls as u128 * size_of::<Complex64>() as u128;
        if macs >= MACS_PER_TASK as u128 && k > 1 && (m > 1 || n > 1) {
            self.large_calls += calls as u128;
        }
    }
}

// All assignments of the binary cuts are visited once. A retained subtree
// runs once per distinct key and its descendants inherit that visit count.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn sliced_kernel_work(leaves: &[Leaf], merges: &[Merge], cuts: &[usize]) -> KernelWork {
    let shapes: Vec<_> = leaves
        .iter()
        .map(|l| Leaf {
            axes: l
                .axes
                .iter()
                .copied()
                .filter(|e| !cuts.contains(e))
                .collect(),
            mask: 0,
            values: Vec::new(),
        })
        .collect();
    let ops = Evaluator::contractions(&shapes, merges);
    let mut calls = vec![1usize << cuts.len(); merges.len()];
    let mut work = KernelWork::default();
    for (i, m) in merges.iter().enumerate().rev() {
        if m.cache == Cache::CurrentKey {
            calls[i] = 1 << m.mask.count_ones();
        }
        work.count(&ops[i], calls[i]);
        for id in [m.left, m.right] {
            if let Some(j) = id.checked_sub(leaves.len()) {
                calls[j] = calls[i];
            }
        }
    }
    work
}

/// The bounded partitioner can retain one intermediate for the current slice key.
/// These are the actual matrix orders used later by the serial evaluator.
pub(super) struct BoundedKernels {
    ops: Vec<Contraction>,
    first: LiveTree,
}

enum TreeVisit {
    Enter(usize),
    Multiply(usize),
}

#[derive(Clone, Copy, Default)]
struct LiveTree {
    peak: usize,
    temporary: usize,
    retained: usize,
    depth: usize,
}

impl BoundedKernels {
    // Before building the layouts, bound the Vec capacities (including their
    // geometric growth), temporary axis partitions, and the bottom-up pricing pass.
    pub(super) fn preparation(leaves: &[Leaf], merges: &[Merge]) -> (usize, u64) {
        let rank = |node: usize| {
            leaves
                .get(node)
                .map_or_else(|| merges[node - leaves.len()].axes.len(), |l| l.axes.len())
        };
        let word = size_of::<usize>();
        let mut bytes = merges.len() * (size_of::<Contraction>() + size_of::<LiveTree>());
        let mut largest = 0;
        let mut work = 0u64;
        for m in merges {
            let (a, b) = (rank(m.left), rank(m.right));
            for r in [a, b] {
                bytes += r.max(4).next_power_of_two() * word + 16;
            }
            largest = largest.max(a + b);
            work += 128 + 16 * ((a + b) as u64).pow(2);
        }
        (bytes + 16 * (largest + 4) * word, work)
    }

    pub(super) fn new(leaves: &[Leaf], merges: &[Merge]) -> Self {
        let mut kernels = Self {
            ops: Evaluator::contractions(leaves, merges),
            first: LiveTree::default(),
        };
        kernels.first = kernels.tree(leaves.len(), merges, false);
        kernels
    }

    /// Input rows are already resident. The left result stays live while
    /// evaluating the right; a repacked operand drops its old owner immediately.
    /// A retained result has one allocation even when both the tree and cache
    /// own it. Price both the first slice in each key and the subsequent hits.
    fn tree(&self, leaves: usize, merges: &[Merge], hit: bool) -> LiveTree {
        let mut nodes = Vec::with_capacity(merges.len());
        let rc = (2 * size_of::<usize>() + size_of::<Vec<Complex64>>()).next_multiple_of(16);
        for (m, op) in merges.iter().zip(&self.ops) {
            let child = |n: usize| {
                n.checked_sub(leaves)
                    .map_or(LiveTree::default(), |i| nodes[i])
            };
            let (a, b) = (child(m.left), child(m.right));
            let depth = 1 + a.depth.max(b.depth);
            if hit && m.cache == Cache::CurrentKey {
                nodes.push(LiveTree {
                    depth,
                    ..Default::default()
                });
                continue;
            }
            let retained = a.retained + b.retained;
            let mut tmp = a.temporary + b.temporary;
            let mut peak = a.peak.max(a.temporary + a.retained + b.peak);
            for (old, layout) in [(a.temporary, &op.left), (b.temporary, &op.right)] {
                if !layout.permutation_deltas.is_empty() {
                    let packed = size_of::<Complex64>() * layout.rows * layout.cols;
                    peak = peak.max(retained + tmp + packed);
                    tmp = tmp - old + packed;
                }
            }
            let out = size_of::<Complex64>() * op.left.rows * op.right.cols;
            peak = peak.max(retained + tmp + out);
            if !op.cache_permutation.is_empty() {
                peak = peak.max(retained + 2 * out);
            }
            let result = out + rc;
            peak = peak.max(retained + result);
            let (temporary, retained) = if m.cache == Cache::CurrentKey {
                (0, retained + result)
            } else {
                (result, retained)
            };
            nodes.push(LiveTree {
                peak,
                temporary,
                retained,
                depth,
            });
        }
        nodes.pop().unwrap_or_default()
    }

    pub(super) fn workspace(&self, leaves: usize, merges: &[Merge]) -> Option<usize> {
        // The bounded evaluator clears its one retained value per key. If the
        // partitioner grows another cache policy, price it before admitting it.
        if merges.iter().any(|m| m.cache == Cache::AllKeys)
            || merges
                .iter()
                .filter(|m| m.cache == Cache::CurrentKey)
                .count()
                > 1
        {
            return None;
        }
        let build = self.first;
        let hit = if build.retained == 0 {
            0
        } else {
            build.retained + self.tree(leaves, merges, true).peak
        };
        let deltas: usize = self
            .ops
            .iter()
            .map(|op| {
                [
                    &op.left.permutation_deltas,
                    &op.right.permutation_deltas,
                    &op.cache_permutation,
                ]
                .into_iter()
                .filter(|v| v.capacity() != 0)
                .map(|v| v.capacity() * size_of::<usize>() + 16)
                .sum::<usize>()
            })
            .sum();
        // Entering a node leaves its pending product and right child on the
        // stack. Each right subtree can retain one evaluated left sibling.
        let traversal = (2 * build.depth + 1) * size_of::<TreeVisit>()
            + (build.depth + 1) * size_of::<Tensor>();
        let metadata = self.ops.capacity() * size_of::<Contraction>() + deltas;
        Some(metadata + build.peak.max(hit) + traversal + 8192)
    }

    pub(super) fn read(
        self,
        leaves: &[Leaf],
        merges: &[Merge],
        count: usize,
        address: impl Fn(usize) -> u128,
        mut read: impl FnMut(usize, &[Complex64]),
    ) {
        let mut pending = Vec::with_capacity(2 * self.first.depth + 1);
        let mut values = Vec::with_capacity(self.first.depth + 1);
        let root = leaves.len() + merges.len() - 1;
        let mut retained: Option<Rc<Vec<Complex64>>> = None;
        let mut evaluate = |i: usize, new_key: bool| {
            let word = address(i);
            if new_key {
                retained = None;
            }
            pending.push(TreeVisit::Enter(root));
            while let Some(node) = pending.pop() {
                match node {
                    TreeVisit::Enter(n) if n < leaves.len() => {
                        values.push(Tensor::Leaf(leaves[n].packed_row(word)));
                    }
                    TreeVisit::Enter(n) => {
                        let op = n - leaves.len();
                        let m = &merges[op];
                        if m.cache == Cache::CurrentKey {
                            if let Some(value) = &retained {
                                values.push(Tensor::Computed(Rc::clone(value)));
                                continue;
                            }
                        }
                        pending.push(TreeVisit::Multiply(op));
                        pending.push(TreeVisit::Enter(m.right));
                        pending.push(TreeVisit::Enter(m.left));
                    }
                    TreeVisit::Multiply(op) => {
                        let right = values.pop().unwrap();
                        let left = values.pop().unwrap();
                        let result = self.ops[op].product::<true>(left, right, 1);
                        if merges[op].cache == Cache::CurrentKey {
                            retained = Some(Rc::clone(&result));
                        }
                        values.push(Tensor::Computed(result));
                    }
                }
            }
            read(i, values.pop().unwrap().values());
        };
        if let Some(m) = merges.iter().find(|m| m.cache == Cache::CurrentKey) {
            let mut order: Vec<_> = (0..count).collect();
            order.sort_unstable_by_key(|&i| address(i) & m.mask);
            let mut previous = None;
            for i in order {
                let key = address(i) & m.mask;
                evaluate(i, previous != Some(key));
                previous = Some(key);
            }
        } else {
            for i in 0..count {
                evaluate(i, false);
            }
        }
    }
}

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
    let mut evaluator = Evaluator::new(
        leaves,
        merges,
        Evaluator::contractions(leaves, merges),
        workers,
    );
    #[cfg(test)]
    if std::env::var_os("QUANTSIM_SECOND_SLOT").is_some() {
        if let (Some(primary), Some(secondary)) = (
            merges.iter().position(|m| m.cache == Cache::CurrentKey),
            merges.iter().position(|m| m.cache == Cache::AllKeys),
        ) {
            let mut order: Vec<_> = (0..assignments.len()).collect();
            order.sort_unstable_by_key(|&i| assignments[i] & merges[primary].mask);
            let root = leaves.len() + merges.len() - 1;
            let mut last = None;
            let mut read = read;
            for i in order {
                let addr = assignments[i];
                for slot in [primary, secondary] {
                    if last.is_none_or(|prev| (prev ^ addr) & merges[slot].mask != 0) {
                        evaluator.cache[slot].clear();
                    }
                }
                read(i, evaluator.visit::<false>(root, addr).values());
                last = Some(addr);
            }
            return;
        }
    }
    evaluator.visit_batch::<false>(assignments, read);
    #[cfg(test)]
    if std::env::var_os("QUANTSIM_PACK_PROFILE").is_some() {
        // Count explicit tensor permutations once per actual evaluation, including
        // the producer-side permutation of a retained result. BLAS packing is internal.
        let mut work = KernelWork::default();
        for (op, &calls) in evaluator.contractions.iter().zip(&evaluator.computed) {
            work.count(op, calls);
        }
        eprintln!(
            "executed contractions: macs={} packed_bytes={} large_calls={}",
            work.macs, work.packed_bytes, work.large_calls
        );
        for (i, (merge, op)) in merges.iter().zip(&evaluator.contractions).enumerate() {
            for (index, layout) in [(merge.left, &op.left), (merge.right, &op.right)] {
                let Some(child) = index.checked_sub(leaves.len()) else {
                    continue;
                };
                if merges[child].cache != Cache::None {
                    let packed = !evaluator.contractions[child].cache_permutation.is_empty();
                    eprintln!(
                        "retained tensor: entries={} builds={} uses={} packed_on_build={packed}",
                        layout.rows * layout.cols,
                        evaluator.computed[child],
                        evaluator.computed[i]
                    );
                }
            }
        }
    }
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
    fn packing_releases_an_unshared_intermediate_and_preserves_matrix_order() {
        let values = Rc::new(
            (0..8)
                .map(|i| Complex64::new(i as f64, 0.))
                .collect::<Vec<_>>(),
        );
        let observer = Rc::downgrade(&values);
        let layout = MatrixLayout::new(&[0, 1, 2], &[0, 2], &[1]);
        let expected = layout.matrix(&values, 1).into_owned();
        let packed = Tensor::Computed(values).into_matrix(&layout, 1);
        assert!(observer.upgrade().is_none());
        assert_eq!(packed.values(), expected);
    }

    #[test]
    fn predicted_operand_copies_match_matrix_buffers() {
        let data = [Complex64::ONE; 32];
        for left in [[0, 1, 2, 3], [0, 2, 1, 3], [3, 2, 0, 1]] {
            for right in [[2, 3, 4, 5], [5, 4, 3, 2], [2, 4, 3, 5]] {
                for cut in [None, Some(0), Some(2), Some(5)] {
                    let filtered = |axes: [usize; 4]| {
                        axes.into_iter()
                            .filter(|a| Some(*a) != cut)
                            .collect::<Vec<_>>()
                    };
                    let (a, b) = (filtered(left), filtered(right));
                    let op = Contraction::new(&a, &b);
                    let owned_bytes = |layout: MatrixLayout| match layout
                        .matrix(&data[..layout.rows * layout.cols], 1)
                    {
                        Cow::Owned(buffer) => buffer.len() * size_of::<Complex64>(),
                        Cow::Borrowed(_) => 0,
                    };
                    assert_eq!(
                        operand_pack_bytes(&a, &b),
                        (owned_bytes(op.left), owned_bytes(op.right))
                    );
                }
            }
        }
    }

    #[test]
    fn packed_rows_follow_source_bits_for_each_contiguous_suffix() {
        const BITS: usize = 10;
        let values: Vec<_> = (0..1 << BITS)
            .map(|i| Complex64::new(i as f64, -(i as f64)))
            .collect();
        // Reverse the other axes. This covers single entries, short runs,
        // long runs and the identity permutation used by some sliced leaves.
        for fixed in 0..=BITS {
            let order: Vec<_> = (0..fixed).chain((fixed..BITS).rev()).collect();
            let mut mask = 0;
            let deltas: Vec<_> = order
                .iter()
                .map(|bit| {
                    mask ^= 1 << bit;
                    mask
                })
                .collect();
            let result = pack(&values, &deltas, 1);
            for (i, z) in result.iter().enumerate() {
                let source = order
                    .iter()
                    .enumerate()
                    .fold(0, |v, (j, b)| v | (((i >> j) & 1) << b));
                assert_eq!(*z, values[source]);
            }
        }
    }

    #[test]
    #[ignore = "release timing for serial tensor packing across different axis orders"]
    fn time_contiguous_tensor_runs() {
        use std::{hint::black_box, time::Instant};
        const BITS: usize = 19;
        let data: Vec<_> = (0..1 << BITS)
            .map(|i| Complex64::new(i as f64, 1.))
            .collect();
        for fixed in [0, 2, 3, 4, 6, 10] {
            let mut mask = 0;
            let deltas: Vec<_> = (0..fixed)
                .chain((fixed..BITS).rev())
                .map(|b| {
                    mask ^= 1 << b;
                    mask
                })
                .collect();
            let scalar = || {
                let mut source = 0;
                let mut out = Vec::with_capacity(data.len());
                out.push(data[0]);
                for i in 1..data.len() {
                    source ^= deltas[i.trailing_zeros() as usize];
                    out.push(data[source]);
                }
                out
            };
            assert_eq!(scalar(), pack(&data, &deltas, 1));
            for by_run in [false, true, true, false] {
                let start = Instant::now();
                for _ in 0..16 {
                    black_box(if by_run {
                        pack(black_box(&data), &deltas, 1)
                    } else {
                        scalar()
                    });
                }
                eprintln!(
                    "fixed={fixed} by_run={by_run} elapsed={:.6}",
                    start.elapsed().as_secs_f64()
                );
            }
        }
    }

    #[test]
    fn contracts_in_the_larger_operands_order_without_changing_output_axes() {
        // Two shared axes run in opposite directions. Only the smaller
        // tensor must be packed; the result is indexed by [2, 3, 4, 5].
        let small = [2, 0, 1];
        let large = [1, 0, 3, 4, 5];
        let a: Vec<_> = (0..8).map(|i| Complex64::new(i as f64 - 3., 2.)).collect();
        let b: Vec<_> = (0..32).map(|i| Complex64::new(1., i as f64 - 5.)).collect();
        let op = Contraction::new(&small, &large);
        assert!(!op.left.permutation_deltas.is_empty());
        assert!(op.right.permutation_deltas.is_empty());
        let result = op.apply(&a, &b, 1);
        for (i, z) in result.iter().enumerate() {
            let x = i / 8;
            let y = i % 8;
            let mut expected = Complex64::ZERO;
            for u in 0..2 {
                for v in 0..2 {
                    expected += a[4 * x + 2 * u + v] * b[16 * v + 8 * u + y];
                }
            }
            assert_eq!(*z, expected);
        }
    }

    #[test]
    #[ignore = "measure packed operands with conflicting contracted axes"]
    fn conflicting_matrix_axes() {
        use std::hint::black_box;
        use std::time::Instant;
        let left = [4, 0, 1, 2, 3];
        let right = (0..4).rev().chain(5..21).collect::<Vec<_>>();
        let a: Vec<_> = (0..1 << left.len())
            .map(|i| Complex64::new(i as f64 - 8., 1.))
            .collect();
        let b: Vec<_> = (0..1 << right.len())
            .map(|i| Complex64::new((i % 31) as f64 - 12., (i % 17) as f64))
            .collect();
        let optimized = Contraction::new(&left, &right);
        let legacy = Contraction {
            cache_permutation: Vec::new(),
            left: MatrixLayout::new(&left, &[4], &left[1..]),
            right: MatrixLayout::new(&right, &left[1..], &right[4..]),
        };
        assert_eq!(optimized.apply(&a, &b, 1), legacy.apply(&a, &b, 1));
        for (name, op) in [
            ("old", &legacy),
            ("new", &optimized),
            ("new", &optimized),
            ("old", &legacy),
        ] {
            let start = Instant::now();
            for _ in 0..20 {
                black_box(op.apply(&a, &b, 1));
            }
            eprintln!("{name} seconds={:.6}", start.elapsed().as_secs_f64());
        }
    }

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
        let leaf = |axes: &[usize], values| Leaf {
            axes: axes.to_vec(),
            mask: 0,
            values,
        };
        let merged = merge_scalar_bounded(&leaf(&left_axes, left), &leaf(&right_axes, right));
        assert_eq!(merged.axes, [3, 6, 7, 4, 5, 8]);
        assert_eq!(merged.values, expected);
    }

    #[test]
    fn bounded_slices_preserve_output_axes_and_assignment_indices_with_a_packed_cache() {
        let leaf = |axes: &[usize], mask: u128, shift: usize| Leaf {
            axes: axes.to_vec(),
            mask,
            values: (0..1usize << (axes.len() + mask.count_ones() as usize))
                .map(|i| {
                    Complex64::new(((i + shift) % 7) as f64 - 3., ((2 * i + shift) % 5) as f64)
                })
                .collect(),
        };
        let leaves = [
            leaf(&[3, 0, 6, 1, 7, 2], 1, 0),
            leaf(&[4, 5, 8, 0, 1, 2], 0, 1),
            leaf(&[4, 7], 2, 2),
        ];
        let merges = [
            Merge {
                left: 0,
                right: 1,
                axes: vec![3, 6, 7, 4, 5, 8],
                mask: 1,
                cache: Cache::CurrentKey,
            },
            Merge {
                left: 3,
                right: 2,
                axes: vec![3, 6, 5, 8],
                mask: 3,
                cache: Cache::None,
            },
        ];
        assert!(!Evaluator::contractions(&leaves, &merges)[0]
            .cache_permutation
            .is_empty());
        let assignments = [3, 0, 2, 1, 2];
        let mut seen = [false; 5];
        let kernels = BoundedKernels::new(&leaves, &merges);
        let build = kernels.tree(leaves.len(), &merges, false);
        assert_eq!(
            build.retained,
            (64 * 16) + (2 * size_of::<usize>() + size_of::<Vec<Complex64>>()).next_multiple_of(16)
        );
        // Building the first product repacks at least one 64-entry operand.
        assert!(build.peak >= 128 * 16);
        assert!(kernels.workspace(leaves.len(), &merges).unwrap() > build.peak);
        let packed = leaves.clone().map(|mut l| {
            l.axes = Vec::new();
            l
        });
        kernels.read(
            &packed,
            &merges,
            assignments.len(),
            |i| assignments[i],
            |i, row| {
                assert!(!seen[i]);
                seen[i] = true;
                let mut expected = [Complex64::ZERO; 16];
                for bits in 0..512usize {
                    let index =
                        |axes: &[usize]| axes.iter().fold(0, |v, &q| 2 * v + ((bits >> q) & 1));
                    let value: Complex64 = leaves
                        .iter()
                        .map(|l| l.row(assignments[i])[index(&l.axes)])
                        .product();
                    expected[index(&merges[1].axes)] += value;
                }
                assert_eq!(row, expected);
            },
        );
        assert!(seen.into_iter().all(|v| v));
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
    fn retained_interleaved_axes_are_packed_once_per_key() {
        let leaf = |axes: [usize; 2], mask: u128| Leaf {
            axes: axes.to_vec(),
            mask,
            values: (0..4 << mask.count_ones())
                .map(|x| Complex64::new(x as f64 - 1., x as f64 + 2.))
                .collect(),
        };
        let leaves = [
            leaf([0, 1], 1),
            leaf([2, 3], 0),
            leaf([1, 3], 2),
            leaf([0, 2], 4),
        ];
        let merge = |left, right, axes: &[usize], mask, cache| Merge {
            left,
            right,
            axes: axes.to_vec(),
            mask,
            cache,
        };
        let addresses = [7, 1, 0, 3, 7, 5, 2];
        for cache in [Cache::CurrentKey, Cache::AllKeys] {
            for (left, right) in [(4, 2), (2, 4)] {
                let merges = [
                    merge(0, 1, &[0, 1, 2, 3], 1, cache),
                    merge(left, right, &[0, 2], 3, Cache::None),
                    merge(5, 3, &[], 7, Cache::None),
                ];
                let raw = Evaluator::raw_contractions(&leaves, &merges);
                let expected = Evaluator::new(&leaves, &merges, raw, 1).batch(&addresses);
                let ops = Evaluator::contractions(&leaves, &merges);
                assert!(!ops[0].cache_permutation.is_empty());
                assert!(
                    ops[1].left.permutation_deltas.is_empty()
                        && ops[1].right.permutation_deltas.is_empty()
                );
                #[cfg(not(target_arch = "wasm32"))]
                assert_eq!(
                    queries::batch_groups(&leaves, &merges, &ops, &addresses, 4, 1),
                    Some(expected.clone())
                );
                let mut evaluator = Evaluator::new(&leaves, &merges, ops, 1);
                assert_eq!(evaluator.batch(&addresses), expected);
                assert_eq!(evaluator.computed, [2, addresses.len(), addresses.len()]);
            }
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
