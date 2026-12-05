//! # State Vector and Qubit Ordering Conventions
//!
//! This engine uses a state vector to represent the quantum state. The ordering
//! of the basis states in this vector follows a little-endian convention.
//!
//! ## Little-Endian State Vector Indexing
//!
//! For an `n`-qubit system, the state is a vector of 2<sup>n</sup> complex amplitudes.
//! The index of each amplitude corresponds to the integer value of a bitstring
//! `|q_{n-1}q_{n-2}...q_1q_0>`, where `q_i` is the state (`0` or `1`) of the `i`-th qubit.
//!
//! *   **Qubit 0 is the Least Significant Bit (LSB).**
//! *   **Qubit `n-1` is the Most Significant Bit (MSB).**
//!
//! ### Example: 2-Qubit System
//!
//! The state vector `[c₀, c₁, c₂, c₃]` maps to basis states as follows:
//! *   `c₀`: Amplitude for `|00⟩` (q₁=0, q₀=0)
//! *   `c₁`: Amplitude for `|01⟩` (q₁=0, q₀=1)
//! *   `c₂`: Amplitude for `|10⟩` (q₁=1, q₀=0)
//! *   `c₃`: Amplitude for `|11⟩` (q₁=1, q₀=1)
//!
//! # Engine
//!
//! This module provides the `QuantumState` struct, which represents the state
//! of a quantum system and the `Simulator` which is responsible for applying
//! operations to the state.
use super::circuit::Circuit;
use super::formatters;
use super::types::{Gate, GateMatrix, Operation};
use nalgebra::{Complex, DVector};
use nalgebra_sparse::CsrMatrix;
use rayon::prelude::*;
use smallvec::SmallVec;

const INPUT_NORM_TOLERANCE: f64 = 1e-6;
const EVOLVED_NORM_TOLERANCE: f64 = 1e-5;
#[cfg(not(target_arch = "wasm32"))]
mod two_qubit;
#[cfg(not(target_arch = "wasm32"))]
const PARALLEL_GRAIN: usize = 1 << 14;

#[cfg(not(target_arch = "wasm32"))]
fn use_parallel_kernels(amplitudes: usize) -> bool {
    amplitudes >= 4 * PARALLEL_GRAIN && rayon::current_num_threads() > 1
}

/// Represents the state of a quantum system.
#[derive(Debug, Clone)]
pub struct QuantumState {
    /// The number of qubits in the system.
    pub num_qubits: usize,
    /// The state vector of the system.
    pub state_vector: DVector<Complex<f32>>,
}

/// An iterator that produces the sequence of `other_q_state` values.
///
/// Each value represents the integer value of the basis states for the qubits
/// that a gate does *not* act upon.
pub struct OtherQubitStateIterator {
    other_mask: usize,
    next_index: Option<usize>,
}

impl OtherQubitStateIterator {
    /// Creates a new iterator for the given system and gate qubits.
    pub fn new(n_qubits: usize, gate_qubits: &[usize]) -> Self {
        let mut other_mask = 0;
        for q in 0..n_qubits {
            if !gate_qubits.contains(&q) {
                other_mask |= 1 << q;
            }
        }
        Self {
            other_mask,
            next_index: Some(0),
        }
    }
}

impl Iterator for OtherQubitStateIterator {
    type Item = usize;

    fn next(&mut self) -> Option<Self::Item> {
        let index = self.next_index?;
        // Let the carry skip the gate bits, then clear those bits again.
        self.next_index = (index != self.other_mask)
            .then(|| (index | !self.other_mask).wrapping_add(1) & self.other_mask);
        Some(index)
    }
}

impl QuantumState {
    /// Creates a new `QuantumState` in the |0...0⟩ state.
    pub fn new(num_qubits: usize) -> Self {
        Self::try_new(num_qubits).expect("dense state allocation failed")
    }

    fn dimension(num_qubits: usize) -> Result<usize, &'static str> {
        let error = "The dense state vector exceeds the addressable memory on this platform.";
        let len = 1_usize
            .checked_shl(num_qubits.try_into().map_err(|_| error)?)
            .ok_or(error)?;
        std::alloc::Layout::array::<Complex<f32>>(len).map_err(|_| error)?;
        Ok(len)
    }

    /// Initializes a dense zero state if its amplitude buffer can be allocated.
    pub fn try_new(num_qubits: usize) -> Result<Self, &'static str> {
        let dim = Self::dimension(num_qubits)?;
        let mut amplitudes = Vec::new();
        amplitudes
            .try_reserve_exact(dim)
            .map_err(|_| "Unable to allocate the dense state vector.")?;
        amplitudes.resize(dim, Complex::default());
        amplitudes[0] = Complex::new(1.0, 0.0);
        Ok(Self {
            num_qubits,
            state_vector: DVector::from_vec(amplitudes),
        })
    }

    /// Creates a new `QuantumState` from a given state vector.
    ///
    /// # Errors
    ///
    /// Returns an error if the state vector is not of the correct dimension or
    /// is not normalized.
    pub fn from_vector(
        num_qubits: usize,
        state_vector: &[Complex<f32>],
    ) -> Result<Self, &'static str> {
        Self::validate_input_vector(num_qubits, state_vector)?;
        Ok(Self {
            num_qubits,
            state_vector: DVector::from_vec(state_vector.to_vec()),
        })
    }

    /// Validates the amplitudes as in [`Self::from_vector`] and takes ownership of their storage.
    pub fn from_owned_vector(
        num_qubits: usize,
        state_vector: Vec<Complex<f32>>,
    ) -> Result<Self, &'static str> {
        Self::take_vector(num_qubits, state_vector, INPUT_NORM_TOLERANCE)
    }

    /// Takes the engine's output for readout. Repeated f32 unitary operations
    /// can accumulate a few parts per million of squared-norm drift.
    pub fn from_evolved_vector(
        num_qubits: usize,
        state_vector: Vec<Complex<f32>>,
    ) -> Result<Self, &'static str> {
        Self::take_vector(num_qubits, state_vector, EVOLVED_NORM_TOLERANCE)
    }

    fn take_vector(
        num_qubits: usize,
        state_vector: Vec<Complex<f32>>,
        norm_tolerance: f64,
    ) -> Result<Self, &'static str> {
        Self::validate_vector(num_qubits, &state_vector, norm_tolerance)?;
        Ok(Self {
            num_qubits,
            state_vector: DVector::from_vec(state_vector),
        })
    }

    pub(in crate::core) fn validate_input_vector(
        num_qubits: usize,
        state_vector: &[Complex<f32>],
    ) -> Result<(), &'static str> {
        Self::validate_vector(num_qubits, state_vector, INPUT_NORM_TOLERANCE)
    }

    fn validate_vector(
        num_qubits: usize,
        state_vector: &[Complex<f32>],
        norm_tolerance: f64,
    ) -> Result<(), &'static str> {
        let expected_dim = Self::dimension(num_qubits)?;
        if state_vector.len() != expected_dim {
            return Err("Invalid state vector dimension.");
        }

        let norm_sq: f64 = state_vector
            .par_iter()
            .map(|c| Complex::new(f64::from(c.re), f64::from(c.im)).norm_sqr())
            .sum();
        if !norm_sq.is_finite() || (norm_sq - 1.0).abs() > norm_tolerance {
            return Err("State vector is not normalized.");
        }

        Ok(())
    }

    /// Applies a quantum operation to the state.
    pub fn apply_operation(&mut self, op: &Operation, _registry: &super::gates::registry::GateRegistry) {
        // By the time an operation reaches the engine, `prepare_for_execution`
        // should have been called. This guarantees:
        // 1. `op.matrix` is `Some(GateMatrix::LittleEndian(_))`.
        // 2. `op.qubits` contains the correct qubits to act upon.

        let matrix = op.matrix.as_deref().expect("Matrix not prepared for execution");
        let mut qubits_to_apply: SmallVec<[usize; 4]> =
            op.qubits.iter().map(|&q| q as usize).collect();

        if !qubits_to_apply.is_empty() {
            match matrix {
                GateMatrix::LittleEndian(smat) => {
                    qubits_to_apply.sort_unstable();
                    self.apply_sparse_gate(smat, &qubits_to_apply, &op.id)
                }
                GateMatrix::BigEndian(_) => {
                    // This path should be unreachable if the circuit was prepared correctly.
                    panic!(
                        "Engine Error: BigEndian matrix found for gate '{}'. All matrices must be converted to LittleEndian before execution.",
                        op.name.as_deref().unwrap_or(&op.id.to_string())
                    );
                }
            }
        }
    }

    /// Applies a sparse gate matrix to a subset of qubits in the quantum state.
    ///
    /// This is the core of the state vector simulation. When a gate acts on a
    /// subset of qubits, the state vector can be decomposed into independent
    /// subspaces. Each subspace corresponds to a fixed state of the non-gate
    /// qubits. This function iterates through these subspaces, applies the
    /// gate transformation to each one, and writes it back in place.
    ///
    /// Single-qubit gates use disjoint amplitude pairs. The general case uses
    /// the gather-apply-scatter algorithm below and supports per-subspace logs.
    ///
    /// # Algorithm: Gather-Apply-Scatter
    /// 1.  **Decompose**: Identify the qubits the gate acts on (`gate_qubits`)
    ///     and those it doesn't (`other_qubits`).
    /// 2.  **Iterate**: Loop through all possible basis states of the `other_qubits`.
    ///     Each state defines a subspace.
    /// 3.  **Gather**: For each subspace, extract the relevant amplitudes from
    ///     the main state vector into a smaller `sub_vector`.
    /// 4.  **Apply**: Multiply the gate matrix `u` by the `sub_vector` to get
    ///     the transformed `new_sub_vector`.
    /// 5.  **Scatter**: Overwrite this subspace in the state vector. Every
    ///     other subspace uses a disjoint set of indices.
    ///
    /// # Arguments
    /// * `u` - The sparse matrix (`CsrMatrix`) representing the quantum gate.
    /// * `qubits` - A slice of qubit indices that the gate `u` acts on.
    fn apply_sparse_gate(&mut self, u: &CsrMatrix<Complex<f32>>, qubits: &[usize], op_id: &Gate) {
        log::debug!("Apply_sparse_gate for '{}' gate on qubits: {:?} (sorted)", op_id, qubits);
        let n_qubits = self.num_qubits;
        let n_gate_qubits = qubits.len();

        if n_gate_qubits == n_qubits {
            let next_state_vector = u * &self.state_vector;

            if log::log_enabled!(log::Level::Debug) {
                log::debug!("Transform (Full):\n{}", formatters::format_transform(u, &self.state_vector, &next_state_vector));
            }
            self.state_vector = next_state_vector;
            return;
        }

        if let [qubit] = qubits {
            if u.nrows() == 2 && u.ncols() == 2 && !log::log_enabled!(log::Level::Debug) {
                Self::apply_one_qubit_gate::<false>(self.state_vector.as_mut_slice(), u, *qubit);
                return;
            }
        }

        if let &[low, high] = qubits {
            if low < high
                && !log::log_enabled!(log::Level::Debug)
                && u.ncols() == 4
                && u.row_offsets() == [0, 1, 2, 3, 4]
            {
                // Inspect the prepared matrix: an explicit override can carry any gate ID.
                let one = Complex::new(1.0, 0.0);
                match u.col_indices() {
                    [0, 1, 2, 3] if u.values() == [one, one, one, -one] => {
                        self.apply_cz(low, high);
                        return;
                    }
                    [0, 1, 3, 2] if u.values() == [one; 4] => {
                        self.apply_cx(low, high, true);
                        return;
                    }
                    [0, 3, 2, 1] if u.values() == [one; 4] => {
                        self.apply_cx(low, high, false);
                        return;
                    }
                    _ => {}
                }
            }
        }

        let mut subspace = GateSubspace::new(self, u, qubits);
        let values = self.state_vector.as_mut_slice();
        #[cfg(not(target_arch = "wasm32"))]
        if use_parallel_kernels(values.len()) && !log::log_enabled!(log::Level::Debug) {
            // Each slab contains whole subspaces. For large custom matrices,
            // keep each worker's gather/scatter workspace small relative to its slab.
            let slab_len = PARALLEL_GRAIN
                .max(2 << qubits[n_gate_qubits - 1])
                .max(u.nrows().saturating_mul(32));
            if let &[low, high] = qubits {
                if slab_len > PARALLEL_GRAIN
                    && values.len() / slab_len < rayon::current_num_threads()
                {
                    two_qubit::apply_high_gate(values, u, low, high);
                    return;
                }
            }
            if slab_len < values.len() {
                values
                    .par_chunks_mut(slab_len)
                    .for_each_with(subspace, |work, slab| {
                        work.apply(slab, qubits);
                    });
                return;
            }
        }
        subspace.apply(values, qubits);
    }

    /// Execute a consecutive run from a validated timestep on cache-resident
    /// slabs. Within every slab both the gate order and the f32 kernels are
    /// identical to gate-at-a-time evolution.
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn apply_local_one_qubit_prefix(&mut self, operations: &[Operation]) -> usize {
        let values = self.state_vector.as_mut_slice();
        if operations.len() < 2
            || values.len() < 4 * PARALLEL_GRAIN
            || log::log_enabled!(log::Level::Debug)
        {
            return 0;
        }
        let mut gates = SmallVec::<[(&CsrMatrix<Complex<f32>>, usize); 16]>::new();
        for op in operations {
            let ([wire], Some(GateMatrix::LittleEndian(matrix))) =
                (op.qubits.as_slice(), op.matrix.as_deref())
            else {
                break;
            };
            if *wire >= PARALLEL_GRAIN.ilog2() || matrix.nrows() != 2 || matrix.ncols() != 2 {
                break;
            }
            gates.push((matrix, *wire as usize));
        }
        if gates.len() < 2 {
            return 0;
        }
        // With coefficient components <= 1, a two-term complex dot product
        // multiplies a power-of-two component bound by at most four. Starting
        // at 2, even 32 gates stay within 2^65. This lets each ordinary slab
        // check its range once while preserving per-gate f32 rounding and zeros.
        let bounded_gates = gates.len() <= 32 && gates.iter().all(|(matrix, _)| {
            matrix.values().iter().all(|z| z.re.abs() <= 1.0 && z.im.abs() <= 1.0)
        });
        let apply = |slab: &mut [Complex<f32>]| {
            if bounded_gates && slab.iter().all(|z| z.re.abs() <= 2.0 && z.im.abs() <= 2.0) {
                for &(matrix, wire) in &gates {
                    Self::apply_one_qubit_gate::<true>(slab, matrix, wire);
                }
            } else {
                for &(matrix, wire) in &gates {
                    Self::apply_one_qubit_gate::<false>(slab, matrix, wire);
                }
            }
        };
        if rayon::current_num_threads() > 1 {
            values.par_chunks_mut(PARALLEL_GRAIN).for_each(apply);
        } else {
            values.chunks_mut(PARALLEL_GRAIN).for_each(apply);
        }
        gates.len()
    }

    // Visit matching slices from the zero and one halves of each target-bit block.
    // base is the global index of the first amplitude in the zero slice.
    pub(super) fn visit_pairs<T: Send>(
        values: &mut [T],
        stride: usize,
        visit: impl Fn(usize, &mut [T], &mut [T]) + Sync,
    ) {
        Self::visit_pair_spans(values, stride, 1, visit);
    }

    // Keep aligned spans of min_span entries together when the caller
    // permutes the high slice within each span. Both sizes are powers of two.
    pub(super) fn visit_pair_spans<T: Send>(
        values: &mut [T],
        stride: usize,
        min_span: usize,
        visit: impl Fn(usize, &mut [T], &mut [T]) + Sync,
    ) {
        debug_assert!(min_span.is_power_of_two() && min_span <= stride);
        let block_len = 2 * stride;
        let blocks = |base, slab: &mut [T]| {
            for (i, block) in slab.chunks_exact_mut(block_len).enumerate() {
                let (zero, one) = block.split_at_mut(stride);
                visit(base + i * block_len, zero, one);
            }
        };
        #[cfg(not(target_arch = "wasm32"))]
        if use_parallel_kernels(values.len()) {
            if stride < PARALLEL_GRAIN {
                // Each slab contains whole target-bit blocks.
                values
                    .par_chunks_mut(PARALLEL_GRAIN)
                    .enumerate()
                    .for_each(|(i, slab)| {
                        blocks(i * PARALLEL_GRAIN, slab);
                    });
            } else {
                // The top target bit has just one block. Split both halves at
                // the same offsets so workers can still update disjoint pairs.
                values
                    .par_chunks_mut(block_len)
                    .enumerate()
                    .for_each(|(i, block)| {
                        let (zero, one) = block.split_at_mut(stride);
                        let grain = PARALLEL_GRAIN.max(min_span);
                        zero.par_chunks_mut(grain)
                            .zip(one.par_chunks_mut(grain))
                            .enumerate()
                            .for_each(|(j, (zero, one))| {
                                visit(i * block_len + j * grain, zero, one)
                            });
                    });
            }
            return;
        }
        blocks(0, values);
    }

    fn apply_controlled_pairs(
        &mut self,
        control: usize,
        target: usize,
        active: impl Fn(&mut [Complex<f32>], &mut [Complex<f32>]) + Sync,
    ) {
        // Identity rows also pass through dense_entry, preserving the sparse
        // kernel's handling of signed zeros and nonfinite inputs.
        let fixed = |zero: &mut [Complex<f32>], one: &mut [Complex<f32>]| {
            for z in zero.iter_mut().chain(one) {
                *z = Self::dense_entry::<false>(*z);
            }
        };
        let mask = 1 << control;
        Self::visit_pairs(self.state_vector.as_mut_slice(), 1 << target, |base, zero, one| {
            // All slice boundaries are power-of-two aligned. The control is
            // either constant throughout this slice, or alternates in full runs.
            if zero.len() <= mask {
                if base & mask == 0 {
                    fixed(zero, one);
                } else {
                    active(zero, one);
                }
            } else {
                for (z, o) in zero
                    .chunks_exact_mut(2 * mask)
                    .zip(one.chunks_exact_mut(2 * mask))
                {
                    let (z0, z1) = z.split_at_mut(mask);
                    let (o0, o1) = o.split_at_mut(mask);
                    fixed(z0, o0);
                    active(z1, o1);
                }
            }
        });
    }

    fn apply_cz(&mut self, low: usize, high: usize) {
        self.apply_controlled_pairs(low, high, |zero, one| {
            for z in zero {
                *z = Self::dense_entry::<false>(*z);
            }
            for z in one {
                *z = Self::dense_entry::<false>(-*z);
            }
        });
    }

    fn apply_cx(&mut self, low: usize, high: usize, control_is_high: bool) {
        let (control, target) = if control_is_high {
            (high, low)
        } else {
            (low, high)
        };
        self.apply_controlled_pairs(control, target, |zero, one| {
            for (a, b) in zero.iter_mut().zip(one) {
                (*a, *b) = (Self::dense_entry::<false>(*b), Self::dense_entry::<false>(*a));
            }
        });
    }

    // A sparse row starts at positive zero and discards a nonfinite result.
    fn dense_entry<const FINITE_OUTPUT: bool>(z: Complex<f32>) -> Complex<f32> {
        if FINITE_OUTPUT || z.is_finite() {
            Complex::new(0.0 + z.re, 0.0 + z.im)
        } else {
            Complex::default()
        }
    }

    fn apply_full_pairs<const FINITE_OUTPUT: bool>(
        values: &mut [Complex<f32>],
        stride: usize,
        transform: impl Fn(Complex<f32>, Complex<f32>) -> (Complex<f32>, Complex<f32>) + Sync,
    ) {
        Self::visit_pairs(values, stride, |_, low, high| {
            for (x, y) in low.iter_mut().zip(high) {
                let (u, v) = transform(*x, *y);
                *x = Self::dense_entry::<FINITE_OUTPUT>(u);
                *y = Self::dense_entry::<FINITE_OUTPUT>(v);
            }
        });
    }

    /// Within each block, the amplitudes in a pair differ only in the target bit.
    /// Copy both inputs before replacing either one.
    fn apply_one_qubit_gate<const FINITE_OUTPUT: bool>(
        values: &mut [Complex<f32>],
        matrix: &CsrMatrix<Complex<f32>>,
        qubit: usize,
    ) {
        let stride = 1 << qubit;
        // A full 2x2 CSR matrix stores both columns of each row in order.
        // Load its coefficients once for the whole state vector.
        if let &[a, b, c, d] = matrix.values() {
            if [a, b, c, d].iter().all(|z| z.im == 0.0) {
                Self::apply_full_pairs::<FINITE_OUTPUT>(values, stride, |x, y| {
                    (x * a.re + y * b.re, x * c.re + y * d.re)
                });
            } else if a.im == 0.0 && d.im == 0.0 && b.re == 0.0 && c.re == 0.0 {
                Self::apply_full_pairs::<FINITE_OUTPUT>(values, stride, |x, y| {
                    let ix = Complex::new(-x.im, x.re);
                    let iy = Complex::new(-y.im, y.re);
                    (x * a.re + iy * b.im, ix * c.im + y * d.re)
                });
            } else {
                Self::apply_full_pairs::<FINITE_OUTPUT>(values, stride, |x, y| (a * x + b * y, c * x + d * y));
            }
            return;
        }
        let rows = [matrix.row(0), matrix.row(1)];
        if rows[0].col_indices() == [0] && rows[1].col_indices() == [1] {
            let (a, d) = (rows[0].values()[0], rows[1].values()[0]);
            Self::apply_full_pairs::<FINITE_OUTPUT>(values, stride, |x, y| (a * x, d * y));
            return;
        }
        Self::visit_pairs(values, stride, |_, low, high| {
            for (low, high) in low.iter_mut().zip(high) {
                let input = [*low, *high];
                for (target, row) in [low, high].into_iter().zip(&rows) {
                    let mut amp = Complex::new(0.0, 0.0);
                    for (&column, &coefficient) in row.col_indices().iter().zip(row.values()) {
                        amp += coefficient * input[column];
                    }
                    // The sparse kernel drops nonfinite outputs during scattering.
                    *target = if FINITE_OUTPUT || amp.is_finite() {
                        amp
                    } else {
                        Complex::default()
                    };
                }
            }
        });
    }

    /// Applies the gate transformation to a single subspace of the state vector.
    ///
    /// This function implements the "gather-apply-scatter" method for a single
    /// fixed state of the non-gate qubits.
    ///
    /// # Arguments
    /// * `u` - The gate matrix.
    /// * `qubits` - The qubits the gate acts on.
    /// * `other_q_state` - The fixed state of the non-gate qubits, defining the subspace.
    /// * `next_state_vector` - The mutable next state vector to scatter results into.
    pub fn transform_subspace(
        &self,
        u: &CsrMatrix<Complex<f32>>,
        qubits: &[usize],
        other_q_state: usize,
        next_state_vector: &mut DVector<Complex<f32>>,
    ) {
        let mut subspace = GateSubspace::new(self, u, qubits);
        for (index, amplitude) in subspace.transform(self.state_vector.as_slice(), other_q_state) {
            if amplitude != Complex::default() {
                next_state_vector[index] += amplitude;
            }
        }
    }

    /// Extracts the local state of the gate qubits from a global state index.
    ///
    /// This is a helper function for `apply_sparse_gate`. It maps a global state
    /// index `i_global` to a local index `j_in` that corresponds to the row of
    /// the gate matrix `u`.
    ///
    /// # Arguments
    /// * `i_global` - The global index in the 2^n state vector.
    /// * `qubits` - The sorted slice of qubit indices the gate acts on.
    ///
    /// # Returns
    /// The local index `j_in` for the gate's matrix.
    pub fn _extract_local_input_state(&self, i_global: usize, qubits: &[usize]) -> usize {
        let mut j_in = 0;
        for (pos, &q) in qubits.iter().enumerate() {
            if (i_global >> q) & 1 == 1 {
                j_in |= 1 << pos;
            }
        }
        log::trace!("Extracted local index: g_idx={} -> l_idx={} for qubits={:?}", i_global, j_in, qubits);
        j_in
    }

    /// Reconstructs the global output index from the state of the non-gate qubits
    /// and the local output state.
    ///
    /// This is a helper function for `apply_sparse_gate`. It performs the
    /// "scatter" part of the operation, calculating the final destination index in
    /// the `next_state_vector`.
    ///
    /// # Arguments
    /// * `other_q_state` - The part of the global index corresponding to non-gate qubits.
    /// * `j_out` - The local output index from the gate matrix multiplication (a column index).
    /// * `qubits` - The sorted slice of qubit indices the gate acts on.
    ///
    /// # Returns
    /// The global output index in the 2^n state vector.
    pub fn _reconstruct_global_output_index(&self, other_q_state: usize, j_out: usize, qubits: &[usize]) -> usize {
        let mut gate_q_state_out = 0;
        for (pos, &q) in qubits.iter().enumerate() {
            if (j_out >> pos) & 1 == 1 {
                gate_q_state_out |= 1 << q;
            }
        }
        let g_out = other_q_state | gate_q_state_out;
        log::trace!("Reconstructed global index: other_q={} | j_out={} -> g_out={} for qubits={:?}", other_q_state, j_out, g_out, qubits);
        g_out
    }

    /// Calculates the measurement probabilities for each computational basis state.
    pub fn probabilities(&self) -> Vec<f32> {
        self.state_vector.iter().map(|c| c.norm_sqr()).collect()
    }

    pub fn get_pretty_print_state_vector(&self) -> String {
        formatters::get_pretty_print_state_vector(&self.state_vector, self.num_qubits)
    }
}

/// Reuse the local basis offsets and matrix-vector workspace for every
/// assignment of the non-gate qubits.
#[derive(Clone)]
struct GateSubspace<'a> {
    matrix: &'a CsrMatrix<Complex<f32>>,
    offsets: Vec<usize>,
    input: DVector<Complex<f32>>,
    output: DVector<Complex<f32>>,
}

impl<'a> GateSubspace<'a> {
    fn new(state: &QuantumState, matrix: &'a CsrMatrix<Complex<f32>>, qubits: &[usize]) -> Self {
        let dim = 1 << qubits.len();
        assert_eq!((matrix.nrows(), matrix.ncols()), (dim, dim));
        Self {
            matrix,
            offsets: (0..dim)
                .map(|local| state._reconstruct_global_output_index(0, local, qubits))
                .collect(),
            input: DVector::zeros(dim),
            output: DVector::zeros(dim),
        }
    }

    fn apply(&mut self, values: &mut [Complex<f32>], qubits: &[usize]) {
        let width = values.len().ilog2() as usize;
        for base in OtherQubitStateIterator::new(width, qubits) {
            for (index, amplitude) in self.transform(values, base) {
                values[index] = amplitude;
            }
        }
    }

    fn transform(
        &mut self,
        state: &[Complex<f32>],
        base: usize,
    ) -> impl Iterator<Item = (usize, Complex<f32>)> + '_ {
        for (input, &offset) in self.input.iter_mut().zip(&self.offsets) {
            *input = state[base | offset];
        }
        for (output, row) in self.output.iter_mut().zip(self.matrix.row_iter()) {
            let mut amplitude = Complex::default();
            for (&column, &coefficient) in row.col_indices().iter().zip(row.values()) {
                amplitude += coefficient * self.input[column];
            }
            *output = amplitude;
        }

        if log::log_enabled!(log::Level::Debug) {
            log::debug!("Subspace other_q_state={base}: sub_vector_in = {:?}", self.input);
            log::debug!("Subspace other_q_state={base}: sub_vector_out = {:?}", self.output);
            log::debug!(
                "Transform (Subspace for |...{base:b}>):\n{}",
                formatters::format_transform(self.matrix, &self.input, &self.output)
            );
        }
        self.output.iter().zip(&self.offsets).enumerate().map(move |(local, (&amp, &offset))| {
            let global = base | offset;
            if amp.is_finite() {
                log::debug!("  Scattering j_out={local} (local |{local:b}>) to global index {global} (|{global:b}>) with amp {amp:?}");
                (global, amp)
            } else {
                (global, Complex::default())
            }
        })
    }
}

/// The main simulator engine for running quantum circuits.
#[derive(Debug)]
pub struct Simulator {
    circuit: Circuit,
}

impl Simulator {
    /// Creates a new `Simulator` for the given circuit.
    pub fn new(circuit: Circuit) -> Self {
        Self { circuit }
    }

    /// Runs the simulation and returns the result.
    pub fn run(&mut self) -> super::circuit::RunResult {
        self.circuit.run(&super::circuit::RunOptions {
            shots: None,
            snapshot_state_per_step: false,
            rng_seed: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::types::Gate;

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn batched_rotations_preserve_exceptional_values_and_override_semantics() {
        // Four independent tiles, including two within the normal input range.
        let mut input = QuantumState::new(16);
        for (i, z) in input.state_vector.iter_mut().enumerate() {
            *z = Complex::new((i % 9) as f32 / 4.0, -((i % 5) as f32) / 2.0);
        }
        // All three wires here see only zeros and subnormals in this group.
        let tiny = f32::from_bits(128);
        input.state_vector.as_mut_slice()[..16].fill(Complex::new(-0.0, 0.0));
        input.state_vector[0] = Complex::new(tiny, -tiny);
        input.state_vector[PARALLEL_GRAIN + 7] = Complex::new(f32::NAN, 1.0);
        input.state_vector[PARALLEL_GRAIN + 11] = Complex::new(0.0, f32::NEG_INFINITY);
        // The first Hadamard overflows on two finite inputs. Subsequent gates
        // need to see the cleared row at once, so a final cleanup is insufficient.
        input.state_vector[2 * PARALLEL_GRAIN] = Complex::new(f32::MAX, 0.0);
        input.state_vector[2 * PARALLEL_GRAIN + 1] = Complex::new(f32::MAX, 0.0);

        let serial = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        for large_override in [false, true] {
            let mut circuit = Circuit::new(input.num_qubits);
            let mut middle = Operation::new(Gate::Ry, vec![1], vec![0.375]);
            if large_override {
                // Even a normal tile can now overflow in the middle of the batch.
                let values = [f32::MAX, f32::MAX, -0.5, 0.5].map(Complex::from);
                middle.matrix = Some(Box::new(GateMatrix::BigEndian(nalgebra::DMatrix::from_row_slice(
                    2, 2, &values,
                ))));
            }
            circuit.steps.push(vec![
                Operation::new(Gate::H, vec![0], vec![]),
                middle,
                Operation::new(Gate::Rx, vec![2], vec![-0.875]),
            ]);
            assert!(circuit.prepare_for_execution().is_empty());
            let operations = &circuit.steps[0];
            let mut reference = input.clone();
            serial.install(|| {
                for operation in operations {
                    reference.apply_operation(operation, &circuit.registry);
                }
            });
            let mut actual = input.clone();
            let mut pending = operations.as_slice();
            let mut batched = false;
            while !pending.is_empty() {
                let consumed = actual.apply_local_one_qubit_prefix(pending);
                if consumed == 0 {
                    actual.apply_operation(&pending[0], &circuit.registry);
                    pending = &pending[1..];
                } else {
                    batched = true;
                    pending = &pending[consumed..];
                }
            }
            assert!(large_override || batched, "expected a batch of ordinary rotations");
            for (i, (a, r)) in actual.state_vector.iter().zip(&reference.state_vector).enumerate() {
                assert_eq!(
                    (a.re.to_bits(), a.im.to_bits()),
                    (r.re.to_bits(), r.im.to_bits()),
                    "index {i}, large override {large_override}",
                );
            }
        }
    }

    #[test]
    fn dense_run_reports_unaddressable_dimensions() {
        for width in [usize::BITS as usize - 2, usize::BITS as usize] {
            let circuit = Circuit::new(width);
            let result = circuit.run(&Default::default());
            assert!(result.diagnostics[0].message.contains("addressable memory"));
            assert!(result.final_state_vector.is_none());
            assert!(QuantumState::from_vector(width, &[]).is_err());
        }
    }

    #[test]
    fn owned_state_reuses_storage_and_checks_the_input() {
        let amplitudes = vec![Complex::new(0.0, 0.0), Complex::new(0.0, 1.0)];
        let source = amplitudes.as_ptr();
        let state = QuantumState::from_owned_vector(1, amplitudes).unwrap();
        assert_eq!(state.state_vector.as_ptr(), source);
        assert_eq!(state.state_vector[1], Complex::new(0.0, 1.0));

        for invalid in [vec![], vec![Complex::default(); 2]] {
            let expected = QuantumState::from_vector(1, &invalid).unwrap_err();
            assert_eq!(QuantumState::from_owned_vector(1, invalid).unwrap_err(), expected);
        }
    }

    #[test]
    fn evolved_readout_accepts_small_norm_drift_and_preserves_amplitudes() {
        let drift = vec![Complex::new(0.999998, 0.0), Complex::default()];
        assert!(QuantumState::from_owned_vector(1, drift.clone()).is_err());
        let output = QuantumState::from_evolved_vector(1, drift.clone()).unwrap();
        assert_eq!(output.state_vector.as_slice(), drift.as_slice());
        for amplitude in [0.9, f32::NAN, f32::INFINITY] {
            let invalid = vec![Complex::new(amplitude, 0.0), Complex::default()];
            assert!(QuantumState::from_evolved_vector(1, invalid.clone()).is_err());
            assert!(QuantumState::from_vector(1, &invalid).is_err());
        }
    }

    #[test]
    fn subspace_iterator_visits_each_assignment_in_order() {
        for width in 0..=5 {
            let dimension = 1 << width;
            for gate_mask in 0..dimension {
                let gate_qubits: Vec<_> = (0..width)
                    .filter(|q| gate_mask & (1 << q) != 0)
                    .collect();
                let expected: Vec<_> = (0..dimension).filter(|i| i & gate_mask == 0).collect();
                let actual: Vec<_> = OtherQubitStateIterator::new(width, &gate_qubits).collect();
                assert_eq!(actual, expected);
            }
        }
    }

    #[test]
    fn one_qubit_pairs_match_sparse_scattering_at_every_target() {
        let mut input = QuantumState::new(4);
        for (i, amp) in input.state_vector.iter_mut().enumerate() {
            *amp = Complex::new(i as f32 / 32.0, (15 - i) as f32 / 64.0);
        }
        input.state_vector[0] = Complex::new(0.5e-6, 0.0);
        input.state_vector[1] = Complex::new(2e-6, 0.0);
        input.state_vector[2] = Complex::new(f32::NAN, 0.0);
        let scale = std::f32::consts::FRAC_1_SQRT_2;
        let real = Complex::new(scale, 0.0);
        let imag = Complex::new(0.0, scale);
        let dense = CsrMatrix::try_from_csr_data(
            2,
            2,
            vec![0, 2, 4],
            vec![0, 1, 0, 1],
            vec![real, imag, real, -imag],
        )
        .unwrap();
        let swap = CsrMatrix::try_from_csr_data(
            2,
            2,
            vec![0, 1, 2],
            vec![1, 0],
            vec![Complex::new(1.0, 0.0); 2],
        )
        .unwrap();

        let rotation = |values| {
            CsrMatrix::try_from_csr_data(2, 2, vec![0, 2, 4], vec![0, 1, 0, 1], values).unwrap()
        };
        let rx = rotation(vec![real, -imag, -imag, real]);
        let ry = rotation(vec![real, -real, real, real]);
        let diagonal = CsrMatrix::try_from_csr_data(
            2,
            2,
            vec![0, 1, 2],
            vec![0, 1],
            vec![real + imag, real - imag],
        )
        .unwrap();
        for matrix in [dense, swap, rx, ry, diagonal] {
            for q in 0..input.num_qubits {
                let mut expected = DVector::zeros(input.state_vector.len());
                for base in (0..expected.len()).filter(|i| i & (1 << q) == 0) {
                    input.transform_subspace(&matrix, &[q], base, &mut expected);
                }
                let mut actual = input.clone();
                QuantumState::apply_one_qubit_gate::<false>(actual.state_vector.as_mut_slice(), &matrix, q);
                assert_eq!(actual.state_vector, expected);
            }
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn parallel_tiles_match_serial_for_low_and_high_target_and_control_bits() {
        let mut input = QuantumState::new(17);
        for (i, value) in input.state_vector.iter_mut().enumerate() {
            *value = Complex::new(i as f32 / 8192.0 - 8.0, (i % 47) as f32 / 64.0);
        }
        input.state_vector[0] = Complex::new(-0.0, f32::from_bits(1));
        input.state_vector[1 << 15] = Complex::new(f32::INFINITY, 1.0);
        let run = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let mut state = input.clone();
                    for (low, high) in [(0, 3), (2, 16), (14, 15), (15, 16)] {
                        state.apply_cx(low, high, false);
                        state.apply_cz(low, high);
                        state.apply_cx(low, high, true);
                        QuantumState::apply_full_pairs::<false>(state.state_vector.as_mut_slice(), 1 << high, |x, y| (x * 0.25 - y, x + y * 0.25));
                    }
                    state
                })
        };
        let serial = run(1);
        let parallel = run(4);
        for (reference, actual) in serial.state_vector.iter().zip(parallel.state_vector.iter()) {
            assert_eq!(actual.re.to_bits(), reference.re.to_bits());
            assert_eq!(actual.im.to_bits(), reference.im.to_bits());
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn sparse_gate_slabs_preserve_nonadjacent_three_wire_indices() {
        // CCNOT in ascending local-bit order, with controls at bits 0 and 1.
        let matrix = CsrMatrix::try_from_csr_data(
            8,
            8,
            (0..=8).collect(),
            vec![0, 1, 2, 7, 4, 5, 6, 3],
            vec![Complex::new(1.0, 0.0); 8],
        )
        .unwrap();
        let mut input = QuantumState::new(17);
        for (i, value) in input.state_vector.iter_mut().enumerate() {
            *value = Complex::new(i as f32, (i % 31) as f32);
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        for [a, b, target] in [[0, 2, 9], [0, 7, 15], [1, 6, 16]] {
            let mut state = input.clone();
            pool.install(|| state.apply_sparse_gate(&matrix, &[a, b, target], &Gate::CCNOT));
            let controls = (1 << a) | (1 << b);
            for (i, actual) in state.state_vector.iter().enumerate() {
                let source = if i & controls == controls {
                    i ^ (1 << target)
                } else {
                    i
                };
                let expected = input.state_vector[source];
                assert_eq!(actual.re.to_bits(), expected.re.to_bits());
                assert_eq!(actual.im.to_bits(), expected.im.to_bits());
            }
        }
    }

    #[test]
    fn cx_cz_and_matrix_overrides_match_sparse_rows() {
        let mut input = QuantumState::new(5);
        for (i, z) in input.state_vector.iter_mut().enumerate() {
            *z = Complex::new(i as f32 / 32.0, -(i as f32) / 64.0);
        }
        input.state_vector[3] = Complex::new(f32::INFINITY, 1.0);
        input.state_vector[6] = Complex::new(-0.0, f32::from_bits(1));
        for columns in [[0, 1, 3, 2], [0, 3, 2, 1], [0, 1, 2, 3]] {
            for coefficient in [1.0, -1.0] {
                let mut values = vec![Complex::new(1.0, 0.0); 4];
                values[0].re = coefficient;
                if columns == [0, 1, 2, 3] {
                    values[3].re = -1.0;
                }
                let matrix = CsrMatrix::try_from_csr_data(
                    4,
                    4,
                    vec![0, 1, 2, 3, 4],
                    columns.to_vec(),
                    values,
                )
                .unwrap();
                for low in 0..4 {
                    for high in low + 1..5 {
                        let wires = [low, high];
                        let mut reference = DVector::zeros(32);
                        for base in OtherQubitStateIterator::new(5, &wires) {
                            input.transform_subspace(&matrix, &wires, base, &mut reference);
                        }
                        let mut actual = input.clone();
                        actual.apply_sparse_gate(&matrix, &wires, &Gate::CX);
                        for (a, b) in actual.state_vector.iter().zip(reference.iter()) {
                            assert_eq!(
                                (a.re.to_bits(), a.im.to_bits()),
                                (b.re.to_bits(), b.im.to_bits())
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn in_place_two_qubit_gate_matches_independent_blocks_and_clears_dropped_outputs() {
        let mut state = QuantumState::new(4);
        for (i, amp) in state.state_vector.iter_mut().enumerate() {
            *amp = Complex::new(i as f32 / 32.0, (15 - i) as f32 / 64.0);
        }
        // q0 and q2 are the gate bits. Include tiny and nonfinite values in
        // different blocks so stale outputs or scratch contamination are visible.
        state.state_vector[0] = Complex::new(0.5e-6, 0.0);
        state.state_vector[2] = Complex::new(f32::INFINITY, 0.0);
        let one = Complex::new(1.0, 0.0);
        let i = Complex::new(0.0, 1.0);
        let gate = CsrMatrix::try_from_csr_data(
            4, 4, vec![0, 1, 3, 4, 4], vec![0, 1, 3, 2], vec![one, i, one, -i],
        ).unwrap();
        let mut expected = DVector::zeros(16);
        let mut accumulated = DVector::from_element(16, one);
        for base in [0, 2, 8, 10] {
            let indices = [base, base | 1, base | 4, base | 5];
            let input = DVector::from_iterator(4, indices.map(|index| state.state_vector[index]));
            let output = &gate * input;
            for (index, &amp) in indices.iter().zip(output.iter()) {
                if amp.is_finite() {
                    expected[*index] = amp;
                }
            }
            state.transform_subspace(&gate, &[0, 2], base, &mut accumulated);
        }
        state.apply_sparse_gate(&gate, &[0, 2], &Gate::Custom);
        assert_eq!(state.state_vector, expected);
        assert_eq!(accumulated, expected.map(|amp| one + amp));
    }

    #[test]
    fn dense_gates_preserve_small_finite_amplitudes() {
        let mut circuit = Circuit::new(3);
        for magnitude in [5e-7_f32, 1e-30] {
            let tiny = Complex::new(0.0, magnitude);
            let mut input = vec![Complex::default(); 8];
            input[0] = Complex::new(1.0, 0.0);
            input[1] = tiny;
            circuit.initial_state = Some(input);
            circuit.steps = vec![
                vec![Operation::new(Gate::Z, vec![0], vec![])],
                vec![Operation::new(Gate::SWAP, vec![0, 2], vec![])],
            ];

            let first = circuit.run_prefix(1, &Default::default());
            assert!(first.diagnostics.is_empty());
            assert_eq!(first.final_state_vector.unwrap()[1], -tiny);

            let last = circuit.run(&Default::default());
            assert!(last.diagnostics.is_empty());
            let state = last.final_state_vector.unwrap();
            assert_eq!(state[1], Complex::default());
            assert_eq!(state[4], -tiny);
        }
    }

    #[test]
    fn swap_nonadjacent_qubits_transforms_each_subspace_independently() {
        let mut circuit = Circuit::new(4);
        let mut input: Vec<_> = (0..16)
            .map(|i| Complex::new(i as f32, (15 - i) as f32))
            .collect();
        let norm = input.iter().map(Complex::norm_sqr).sum::<f32>().sqrt();
        input.iter_mut().for_each(|amp| *amp /= norm);
        circuit.initial_state = Some(input.clone());
        circuit.steps.push(vec![Operation::new(Gate::SWAP, vec![0, 2], vec![])]);

        let result = circuit.run(&Default::default());
        assert!(result.diagnostics.is_empty());
        let output = result.final_state_vector.unwrap();
        for (index, amplitude) in input.iter().enumerate() {
            let swapped = (index & !0b0101) | ((index & 1) << 2) | ((index & 4) >> 2);
            assert_eq!(output[swapped], *amplitude);
        }
    }
}
