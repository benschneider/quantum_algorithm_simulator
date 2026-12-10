use nalgebra::{
    linalg::{householder, PermutationSequence, SymmetricEigen},
    ComplexField, DMatrix, DMatrixView, DMatrixViewMut, Dyn, Matrix4, Reflection, Unit, Vector4,
};
use num_complex::Complex64;
use std::mem::size_of;

// A column's physical index is top + 2 * bottom. A site's (left, physical,
// right) tensor is stored as a column-major (4 * left) × right matrix, with
// left the fastest varying index. Both unfoldings thus share the same data.
const PHYSICAL: usize = 4;

fn right_unfold(site: &DMatrix<Complex64>) -> DMatrixView<'_, Complex64> {
    DMatrixView::from_slice(
        site.as_slice(),
        site.nrows() / PHYSICAL,
        PHYSICAL * site.ncols(),
    )
}

#[derive(Debug, Clone)]
pub struct ColumnMps {
    sites: Vec<DMatrix<Complex64>>,
    center: usize,
    discarded_weight: f64,
    discarded_weights: Vec<f64>,
    cap_discarded_weights: Vec<f64>,
    cut_caps: Vec<usize>,
}

impl ColumnMps {
    pub fn new(columns: usize) -> Self {
        Self::with_bond_cap(columns, usize::MAX)
    }

    pub fn with_bond_cap(columns: usize, cap: usize) -> Self {
        assert!(columns > 0 && cap > 0);
        Self::zero(columns, vec![cap; columns - 1])
    }

    /// Import an open chain in (physical * left) by right storage, preserving
    /// its norm. A left-to-right QR sweep establishes an orthogonality center.
    pub fn from_tensors(sites: Vec<DMatrix<Complex64>>) -> Result<Self, &'static str> {
        let mut left = 1;
        for site in &sites {
            if site.nrows() % PHYSICAL != 0 || site.nrows() / PHYSICAL != left || site.ncols() == 0
            {
                return Err("incompatible MPS tensor bonds");
            }
            left = site.ncols();
        }
        if sites.is_empty() || left != 1 {
            return Err("expected a nonempty open-boundary MPS");
        }
        let columns = sites.len();
        let mut state = Self::new(columns);
        state.sites = sites;
        state.move_center(columns - 1);
        Ok(state)
    }

    /// Set one positive maximum Schmidt rank per cut, in left-to-right order.
    pub fn with_cut_caps(columns: usize, caps: &[usize]) -> Result<Self, &'static str> {
        if columns == 0 || caps.len() != columns - 1 {
            return Err("expected at least one column and one cap per cut");
        }
        if caps.contains(&0) {
            return Err("cut caps must be positive");
        }
        Ok(Self::zero(columns, caps.to_vec()))
    }

    fn zero(columns: usize, cut_caps: Vec<usize>) -> Self {
        let mut zero = DMatrix::zeros(PHYSICAL, 1);
        zero[(0, 0)] = Complex64::ONE;
        Self {
            sites: vec![zero; columns],
            center: 0,
            discarded_weight: 0.0,
            discarded_weights: vec![0.0; cut_caps.len()],
            cap_discarded_weights: vec![0.0; cut_caps.len()],
            cut_caps,
        }
    }

    /// Site tensors in (physical * left bond) by right bond storage.
    pub fn tensors(&self) -> &[DMatrix<Complex64>] {
        &self.sites
    }

    /// The tensors on either side of the center are isometries.
    pub(super) fn is_zero(&self) -> bool {
        self.sites[self.center]
            .iter()
            .all(|z| *z == Complex64::ZERO)
    }

    /// Isometric sites outside the orthogonality center preserve its squared norm.
    pub(super) fn squared_norm(&self) -> f64 {
        self.sites[self.center].norm_squared()
    }

    pub fn columns(&self) -> usize {
        self.sites.len()
    }

    pub fn bonds(&self) -> Vec<usize> {
        self.sites[..self.sites.len() - 1]
            .iter()
            .map(DMatrix::ncols)
            .collect()
    }

    /// Bytes in the retained complex tensor entries, excluding scratch.
    pub fn state_bytes(&self) -> usize {
        self.sites
            .iter()
            .map(|site| site.len() * size_of::<Complex64>())
            .sum()
    }

    pub fn discarded_weight_sum(&self) -> f64 {
        self.discarded_weight
    }

    /// Squared pre-normalization residuals accumulated at each cut, including
    /// rows removed at the QR roundoff threshold and by the Schmidt rank cap.
    pub fn discarded_weights(&self) -> &[f64] {
        &self.discarded_weights
    }

    /// Squared residuals from binding Schmidt rank caps alone, by cut.
    pub fn cap_discarded_weights(&self) -> &[f64] {
        &self.cap_discarded_weights
    }

    /// Move the orthogonality center with thin QR. Outside the center, tensors
    /// are isometric, so a local residual has the same norm as the state's residual.
    pub(super) fn move_center(&mut self, target: usize) {
        while self.center < target {
            let i = self.center;
            let (q, r) = self.sites[i].clone().qr().unpack();
            let next = &self.sites[i + 1];
            let absorbed = r * right_unfold(next);
            self.sites[i + 1] =
                absorbed.reshape_generic(Dyn(PHYSICAL * q.ncols()), Dyn(next.ncols()));
            self.sites[i] = q;
            self.center += 1;
        }
        while self.center > target {
            Self::shift_left(&mut self.sites, self.center);
            self.center -= 1;
        }
    }

    pub(super) fn center(&self) -> usize {
        self.center
    }

    /// Obtain the tensor at a new center without changing the stored chain.
    /// The Q factors left behind are isometries and need not be constructed.
    pub(super) fn tensor_at_center(&self, target: usize) -> DMatrix<Complex64> {
        let mut tensor = self.sites[self.center].clone();
        if target > self.center {
            for next in &self.sites[self.center + 1..=target] {
                let r = tensor.qr().unpack_r();
                let rows = PHYSICAL * r.nrows();
                tensor = (r * right_unfold(next)).reshape_generic(Dyn(rows), Dyn(next.ncols()));
            }
        } else {
            for prev in self.sites[target..self.center].iter().rev() {
                let r = right_unfold(&tensor).adjoint().qr().unpack_r();
                tensor = prev * r.adjoint();
            }
        }
        tensor
    }

    /// Tensors changed by moving the center to the first site. All sites
    /// after the current center already form a right-isometric suffix.
    pub(super) fn sampling_prefix(&self) -> Vec<DMatrix<Complex64>> {
        if self.center == 0 {
            return Vec::new();
        }
        let mut prefix = self.sites[..=self.center].to_vec();
        for i in (1..=self.center).rev() {
            Self::shift_left(&mut prefix, i);
        }
        prefix
    }

    fn shift_left(sites: &mut [DMatrix<Complex64>], i: usize) {
        let (q, r) = right_unfold(&sites[i]).adjoint().qr().unpack();
        sites[i - 1] = &sites[i - 1] * r.adjoint();
        sites[i] = q
            .adjoint()
            .reshape_generic(Dyn(PHYSICAL * q.ncols()), Dyn(sites[i].ncols()));
    }

    fn apply_local(site: &mut DMatrix<Complex64>, gate: Matrix4<Complex64>) {
        // A unitary on the physical index preserves either isometry.
        let left = site.nrows() / PHYSICAL;
        for r in 0..site.ncols() {
            for l in 0..left {
                let input = Vector4::from_fn(|p, _| site[(l + left * p, r)]);
                let output = gate * input;
                for p in 0..PHYSICAL {
                    site[(l + left * p, r)] = output[p];
                }
            }
        }
    }

    /// Apply a single-qubit unitary on the top (0) or bottom (1) wire.
    pub fn apply_one(&mut self, column: usize, bit: usize, gate: &DMatrix<Complex64>) {
        Self::apply_one_to(&mut self.sites[column], bit, gate);
    }

    pub(super) fn apply_one_to(
        site: &mut DMatrix<Complex64>,
        bit: usize,
        gate: &DMatrix<Complex64>,
    ) {
        assert!(bit < 2 && gate.shape() == (2, 2));
        let local = Matrix4::from_fn(|out, input| {
            if (out ^ input) & (1 << (1 - bit)) == 0 {
                gate[((out >> bit) & 1, (input >> bit) & 1)]
            } else {
                Complex64::ZERO
            }
        });
        Self::apply_local(site, local);
    }

    /// The gate on a vertical edge uses |top,bottom⟩ order.
    pub fn apply_rung(&mut self, column: usize, gate: &DMatrix<Complex64>) {
        Self::apply_rung_to(&mut self.sites[column], gate);
    }

    pub(super) fn apply_rung_to(site: &mut DMatrix<Complex64>, gate: &DMatrix<Complex64>) {
        assert_eq!(gate.shape(), (4, 4));
        let gate_index = |physical| ((physical & 1) << 1) | (physical >> 1);
        Self::apply_local(
            site,
            Matrix4::from_fn(|out, input| gate[(gate_index(out), gate_index(input))]),
        );
    }

    /// Apply the horizontal two-qubit gate in |left wire,right wire⟩ order.
    pub fn apply_leg(
        &mut self,
        column: usize,
        bit: usize,
        gate: &DMatrix<Complex64>,
    ) -> Result<(), &'static str> {
        self.apply_leg_with_limit(column, bit, gate, usize::MAX)
    }

    // A speculative caller discards the whole trial on rejection. Keep
    // this separate from cut_caps, which requests Schmidt truncation.
    pub(super) fn apply_leg_with_limit(
        &mut self,
        column: usize,
        bit: usize,
        gate: &DMatrix<Complex64>,
        rank_limit: usize,
    ) -> Result<(), &'static str> {
        self.apply_legs(column, &[(bit, gate)], rank_limit)
    }

    /// Apply both horizontal gates across a cut before a single factorization.
    /// Each gate uses |left wire,right wire⟩ order on its respective row.
    pub fn apply_leg_pair(
        &mut self,
        column: usize,
        top: &DMatrix<Complex64>,
        bottom: &DMatrix<Complex64>,
    ) -> Result<(), &'static str> {
        self.apply_legs(column, &[(0, top), (1, bottom)], usize::MAX)
    }

    /// Apply a CZ across a leg and leave the orthogonality center on the left.
    /// Projecting the left physical index into the two control sectors gives
    /// disjoint QR bases. The remaining pivoted QR sees at most twice the
    /// incoming bond rank on that side of the cut.
    pub fn apply_leg_cz_left(&mut self, column: usize, bit: usize) -> Result<(), &'static str> {
        assert!(column + 1 < self.columns() && bit < 2);
        if self.cut_caps[column] != usize::MAX {
            return Err("left CZ sweep requires an uncapped bond");
        }
        self.move_center(self.center.clamp(column, column + 1));
        let a = &self.sites[column];
        let b = right_unfold(&self.sites[column + 1]);
        let left = a.nrows() / PHYSICAL;
        let right = self.sites[column + 1].ncols();
        let sector_rank = (2 * left).min(a.ncols());
        let digit = |sector: usize, other: usize| (sector << bit) | (other << (1 - bit));
        let mut core = DMatrix::zeros(2 * sector_rank, b.ncols());
        let mut bases = Vec::with_capacity(2);
        for sector in 0..2 {
            let projected = DMatrix::from_fn(2 * left, a.ncols(), |i, j| {
                a[(digit(sector, i / left) * left + i % left, j)]
            });
            let (basis, factor) = projected.qr().unpack();
            let mut product = factor * b;
            if sector == 1 {
                for (j, mut col) in product.column_iter_mut().enumerate() {
                    if j & (1 << bit) != 0 {
                        col.neg_mut();
                    }
                }
            }
            core.rows_mut(sector * sector_rank, sector_rank)
                .copy_from(&product);
            bases.push(basis);
        }
        // The sector bases are isometric, so the core and two-site residuals
        // have the same Frobenius norm.
        let RetainedQr {
            q,
            mut r,
            permutation,
            discarded,
        } = retained_pivoted_qr(core.adjoint(), PHYSICAL * left.max(right), usize::MAX)?;
        let rank = q.ncols();
        permutation.inv_permute_columns(&mut r);
        let mut center = DMatrix::zeros(4 * left, rank);
        for (sector, basis) in bases.into_iter().enumerate() {
            let block = basis * r.columns(sector * sector_rank, sector_rank).adjoint();
            for other in 0..2 {
                center
                    .rows_mut(digit(sector, other) * left, left)
                    .copy_from(&block.rows(other * left, left));
            }
        }
        self.sites[column] = center;
        self.sites[column + 1] = q.adjoint().reshape_generic(Dyn(4 * rank), Dyn(right));
        self.center = column;
        self.discarded_weight += discarded;
        self.discarded_weights[column] += discarded;
        Ok(())
    }

    fn apply_legs(
        &mut self,
        column: usize,
        gates: &[(usize, &DMatrix<Complex64>)],
        rank_limit: usize,
    ) -> Result<(), &'static str> {
        assert!(column < self.sites.len() - 1);
        assert!(gates
            .iter()
            .all(|(bit, gate)| *bit < 2 && gate.shape() == (4, 4)));
        self.move_center(self.center.clamp(column, column + 1));
        let right = self.sites[column + 1].ncols();
        let mut pair = &self.sites[column] * right_unfold(&self.sites[column + 1]);
        for &(bit, gate) in gates {
            apply_horizontal_gate(&mut pair, bit, gate);
        }

        let dim = pair.nrows().max(pair.ncols());
        let RetainedQr {
            q,
            mut r,
            permutation,
            mut discarded,
        } = retained_pivoted_qr(pair, dim, rank_limit)?;
        let rank = q.ncols();
        let cap = self.cut_caps[column];
        let mut center = if rank > cap {
            let (basis, projected, lost) = truncate_schmidt(r.rows_mut(0, rank), cap)?;
            self.sites[column] = q * basis;
            discarded += lost;
            self.cap_discarded_weights[column] += lost;
            projected
        } else {
            self.sites[column] = q;
            r
        };
        self.discarded_weight += discarded;
        self.discarded_weights[column] += discarded;
        permutation.inv_permute_columns(&mut center);
        self.sites[column + 1] =
            center.reshape_generic(Dyn(PHYSICAL * self.sites[column].ncols()), Dyn(right));
        self.center = column + 1;
        Ok(())
    }

    /// Contract one physical basis slice per site without expanding the state.
    pub fn basis_amplitude(&self, physical: impl ExactSizeIterator<Item = usize>) -> Complex64 {
        assert_eq!(physical.len(), self.sites.len());
        let mut boundary = nalgebra::RowDVector::from_element(1, Complex64::ONE);
        // Reuse both contraction rows across sites with the same bond width.
        let mut next = nalgebra::RowDVector::zeros(0);
        for (site, digit) in self.sites.iter().zip(physical) {
            contract_basis_row(site, digit, &boundary, &mut next);
            std::mem::swap(&mut boundary, &mut next);
        }
        boundary[0]
    }

    /// Contract the MPS for comparison only. The dense simulator uses
    /// little-endian wire order, with all top wires followed by all bottom wires.
    pub fn statevector(&self) -> Vec<Complex64> {
        let mut contracted = self.sites[0].clone();
        for site in &self.sites[1..] {
            let rows = PHYSICAL * contracted.nrows();
            contracted =
                (contracted * right_unfold(site)).reshape_generic(Dyn(rows), Dyn(site.ncols()));
        }
        let columns = self.sites.len();
        let mut dense = vec![Complex64::ZERO; contracted.nrows()];
        for (packed, amplitude) in contracted.iter().enumerate() {
            let mut wire_index = 0;
            for col in 0..columns {
                let physical = packed >> (2 * col);
                wire_index |= (physical & 1) << col;
                wire_index |= ((physical >> 1) & 1) << (col + columns);
            }
            dense[wire_index] = *amplitude;
        }
        dense
    }
}

/// One left-to-right basis contraction, shared by scalar and batched lookup.
pub(super) fn contract_basis_row(
    site: &DMatrix<Complex64>,
    digit: usize,
    boundary: &nalgebra::RowDVector<Complex64>,
    next: &mut nalgebra::RowDVector<Complex64>,
) {
    assert!(digit < PHYSICAL);
    let left = site.nrows() / PHYSICAL;
    if next.len() != site.ncols() {
        next.resize_horizontally_mut(site.ncols(), Complex64::ZERO);
    }
    boundary.mul_to(&site.rows(digit * left, left), next);
}

struct RetainedQr {
    q: DMatrix<Complex64>,
    r: DMatrix<Complex64>,
    permutation: PermutationSequence<Dyn>,
    discarded: f64,
}

/// Clear column i and select the next pivot from the updated trailing block.
fn clear_column_and_find_pivot(
    packed: &mut DMatrix<Complex64>,
    i: usize,
    workers: usize,
) -> (Complex64, usize) {
    let rows = packed.nrows();
    let cols = packed.ncols() - i - 1;
    let (left, right) = packed.as_mut_slice().split_at_mut((i + 1) * rows);
    let mut axis = nalgebra::DVectorViewMut::from_slice(&mut left[i * rows + i..], rows - i);
    let (norm, nonzero) = householder::reflection_axis_mut(&mut axis);
    if !nonzero {
        return (
            norm,
            i + 1 + packed.view_range(i + 1.., i + 1..).icamax_full().1,
        );
    }
    let sign = norm.signum().conj();
    let reflector = Reflection::new(Unit::new_unchecked(axis), Complex64::ZERO);
    let reflect_block = |block: &mut [Complex64], first: usize| {
        let mut best = 0.0;
        let mut next = first;
        for (j, col) in block.chunks_exact_mut(rows).enumerate() {
            let mut active = nalgebra::DVectorViewMut::from_slice(&mut col[i..], rows - i);
            reflector.reflect_with_sign(&mut active, sign);
            // Row i belongs to R. Match icamax_full's seed and first-column tie rule.
            let tail = &col[i + 1..];
            if first == 0 && j == 0 {
                best = tail[0].norm1();
            }
            let peak = tail.iter().map(|z| z.norm1()).fold(0.0, f64::max);
            if peak > best {
                best = peak;
                next = first + j;
            }
        }
        (best, next)
    };
    #[cfg(not(target_arch = "wasm32"))]
    if workers > 1 && (rows - i) * cols >= QR_PARALLEL_AREA {
        use rayon::prelude::*;
        // Four coarse blocks bound per-reflector synchronization on these dense columns.
        let mut peaks = [(0.0, 0); 4];
        let block_cols = cols.div_ceil(workers.min(peaks.len()));
        let blocks = cols.div_ceil(block_cols);
        right
            .par_chunks_mut(rows * block_cols)
            .zip(&mut peaks[..blocks])
            .enumerate()
            .for_each(|(b, (block, peak))| *peak = reflect_block(block, b * block_cols));
        let (mut best, mut next) = peaks[0];
        for &(peak, j) in &peaks[1..blocks] {
            if peak > best {
                best = peak;
                next = j;
            }
        }
        return (norm, i + 1 + next);
    }
    let _ = (workers, cols);
    (norm, i + 1 + reflect_block(right, 0).1)
}

#[cfg(not(target_arch = "wasm32"))]
const QR_PARALLEL_AREA: usize = 12_288;

// A rank-k approximation captures at most k * ||A||_2^2 of the
// squared Frobenius norm. Bound ||A||_2^2 by ||A||_1 * ||A||_inf,
// using |re| + |im| as an upper bound on each complex modulus.
// Decline only when even the best rank-limit approximation would lose
// over half the weight. This large margin separates the test from the
// QR roundoff cutoff. Inconclusive cases still use the ordinary QR.
fn exceeds_rank_by_mass(a: &DMatrix<Complex64>, limit: usize) -> bool {
    let twice = limit.saturating_mul(2);
    if a.nrows().min(a.ncols()) <= twice {
        return false;
    }
    let mut rows = vec![0.; a.nrows()];
    let mut largest_col = 0f64;
    let mut mass = 0.;
    for col in a.as_slice().chunks_exact(a.nrows()) {
        let mut sum = 0.;
        for (z, row) in col.iter().zip(&mut rows) {
            let x = z.norm1();
            sum += x;
            *row += x;
            mass += z.norm_sqr();
        }
        largest_col = largest_col.max(sum);
    }
    let bound = largest_col * rows.into_iter().fold(0., f64::max);
    mass.is_normal() && bound.is_normal() && mass > twice as f64 * bound
}

/// Once the mass check passes, measure the trailing residual with full QR
/// and materialize only the Q columns needed for an admissible bond.
fn retained_pivoted_qr(
    packed: DMatrix<Complex64>,
    cutoff_dimension: usize,
    rank_limit: usize,
) -> Result<RetainedQr, &'static str> {
    if exceeds_rank_by_mass(&packed, rank_limit) {
        return Err("retained bond exceeds speculative limit");
    }
    #[cfg(not(target_arch = "wasm32"))]
    if packed.len() >= QR_PARALLEL_AREA {
        let workers = rayon::current_num_threads();
        if workers > 1 {
            // Enter the pool once for the whole sequence of dependent pivots.
            return rayon::scope(|_| {
                retained_qr_inner(packed, cutoff_dimension, rank_limit, workers)
            });
        }
    }
    retained_qr_inner(packed, cutoff_dimension, rank_limit, 1)
}

fn retained_qr_inner(
    mut packed: DMatrix<Complex64>,
    cutoff_dimension: usize,
    rank_limit: usize,
    workers: usize,
) -> Result<RetainedQr, &'static str> {
    let width = packed.nrows().min(packed.ncols());
    let mut perm = PermutationSequence::identity_generic(Dyn(width));
    let mut diagonal = Vec::with_capacity(width);
    // Match nalgebra's ColPivQR pivot rule and signed Householder convention.
    // Its unpack() always constructs the entire thin Q.
    if width == 0 {
        return Err("two-site state has zero numerical rank");
    }
    let mut pivot = packed.icamax_full().1;
    for i in 0..width {
        packed.swap_columns(i, pivot);
        perm.append_permutation(i, pivot);
        if i + 1 < width {
            let (norm, next) = clear_column_and_find_pivot(&mut packed, i, workers);
            diagonal.push(norm);
            pivot = next;
        } else {
            diagonal.push(householder::clear_column_unchecked(&mut packed, i, 0, None));
        }
    }
    let mut r = packed.rows(0, width).upper_triangle();
    r.set_partial_diagonal(diagonal.iter().map(|z| Complex64::from(z.norm())));
    let (rank, discarded) = roundoff_rank(&r, cutoff_dimension)?;
    if rank > rank_limit {
        return Err("retained bond exceeds speculative limit");
    }
    let mut q = DMatrix::identity(packed.nrows(), rank);
    // Reflectors starting below row rank leave the leading identity columns fixed.
    let rows = q.nrows();
    let form_q = |first: usize, data: &mut [Complex64]| {
        let cols = data.len() / rows;
        let mut block = DMatrixViewMut::from_slice(data, rows, cols);
        for i in (0..first + cols).rev() {
            let axis = Unit::new_unchecked(packed.view_range(i.., i));
            let reflector = Reflection::new(axis, Complex64::ZERO);
            reflector.reflect_with_sign(
                &mut block.view_range_mut(i.., i.saturating_sub(first)..),
                diagonal[i].signum(),
            );
        }
    };
    #[cfg(not(target_arch = "wasm32"))]
    let parallel_q = workers > 1 && rank >= 8 && rank.saturating_mul(q.len()) >= 65_536;
    #[cfg(target_arch = "wasm32")]
    let parallel_q = false;
    if parallel_q {
        #[cfg(not(target_arch = "wasm32"))]
        {
            use rayon::prelude::*;
            let cols = rank.div_ceil(workers * 4).max(2);
            q.as_mut_slice()
                .par_chunks_mut(cols * rows)
                .enumerate()
                .for_each(|(b, block)| form_q(b * cols, block));
        }
    } else {
        form_q(0, q.as_mut_slice());
    }
    if rank < width {
        r.resize_vertically_mut(rank, Complex64::ZERO);
    }
    Ok(RetainedQr {
        q,
        r,
        permutation: perm,
        discarded,
    })
}

fn roundoff_rank(r: &DMatrix<Complex64>, dim: usize) -> Result<(usize, f64), &'static str> {
    // Column pivoting puts independent directions first. Drop trailing rows
    // only when their combined norm is at the scale of roundoff.
    let cutoff = dim as f64 * f64::EPSILON * r.norm();
    let mut discarded = 0.0;
    let mut rank = r.nrows();
    while rank > 0 {
        let residual = discarded + r.row(rank - 1).norm_squared();
        if residual > cutoff * cutoff {
            break;
        }
        discarded = residual;
        rank -= 1;
    }
    if rank == 0 {
        return Err("two-site state has zero numerical rank");
    }
    Ok((rank, discarded))
}

fn apply_horizontal_gate(pair: &mut DMatrix<Complex64>, bit: usize, gate: &DMatrix<Complex64>) {
    let left = pair.nrows() / PHYSICAL;
    let right = pair.ncols() / PHYSICAL;
    let gate = Matrix4::from_fn(|i, j| gate[(i, j)]);
    // Fix both spectator bits and the two virtual indices; the four
    // remaining entries span precisely the physical gate's input space.
    for spectator_left in 0..2 {
        for spectator_right in 0..2 {
            let physical = |k: usize| {
                let a = (spectator_left << (1 - bit)) | ((k >> 1) << bit);
                let b = (spectator_right << (1 - bit)) | ((k & 1) << bit);
                (a, b)
            };
            for r in 0..right {
                for l in 0..left {
                    let index = |k| {
                        let (a, b) = physical(k);
                        (l + left * a, b + PHYSICAL * r)
                    };
                    let input = Vector4::from_fn(|k, _| pair[index(k)]);
                    let output = gate * input;
                    for k in 0..4 {
                        pair[index(k)] = output[k];
                    }
                }
            }
        }
    }
}

/// Return the leading left Schmidt subspace, its normalized coefficients, and
/// the squared norm lost when projecting the pre-normalization state.
fn truncate_schmidt(
    mut center: DMatrixViewMut<'_, Complex64>,
    cap: usize,
) -> Result<(DMatrix<Complex64>, DMatrix<Complex64>, f64), &'static str> {
    let basis = schmidt_basis(center.as_view(), cap)?;
    let mut projected = basis.ad_mul(&center);
    // Reuse the QR buffer for the actual residual. Subtracting two total
    // weights would lose precision for a nearly exact cap.
    center.gemm(-Complex64::ONE, &basis, &projected, Complex64::ONE);
    let discarded = center.norm_squared();
    let norm = projected.norm();
    if !norm.is_finite() || norm == 0.0 {
        return Err("Schmidt projection has invalid norm");
    }
    projected.unscale_mut(norm);
    Ok((basis, projected, discarded))
}

fn schmidt_basis(
    center: DMatrixView<'_, Complex64>,
    cap: usize,
) -> Result<DMatrix<Complex64>, &'static str> {
    let rank = center.nrows();
    // Accumulate only the lower triangle of R R† which the eigensolver reads.
    let mut gram = DMatrix::zeros(rank, rank);
    for column in center.column_iter() {
        gram.hegerc(Complex64::ONE, &column, &column, Complex64::ONE);
    }
    let eig = SymmetricEigen::try_new(gram, f64::EPSILON, 200 * rank)
        .ok_or("Schmidt Gram eigensolver did not converge")?;
    let mut order: Vec<_> = (0..rank).collect();
    order.sort_unstable_by(|&a, &b| eig.eigenvalues[b].total_cmp(&eig.eigenvalues[a]));
    // Squaring singular values can hide the separation between small modes.
    // Use the smaller Gram problem only when the retained subspace is well resolved.
    let gap = eig.eigenvalues[order[cap - 1]] - eig.eigenvalues[order[cap]];
    if gap > f64::EPSILON.sqrt() * eig.eigenvalues[order[0]] {
        return Ok(DMatrix::from_fn(rank, cap, |i, j| {
            eig.eigenvectors[(i, order[j])]
        }));
    }
    drop(eig);
    augmented_schmidt_basis(center, cap)
}

fn augmented_schmidt_basis(
    center: DMatrixView<'_, Complex64>,
    cap: usize,
) -> Result<DMatrix<Complex64>, &'static str> {
    let rank = center.nrows();
    // A thin QR of the adjoint drops the right isometry. For the remaining
    // square factor B, [0 B†; B 0] has eigenvalues ±σ. Its positive eigenvectors'
    // top halves span the left Schmidt directions, including for complex states.
    let adjoint = center.adjoint();
    let factor = if adjoint.nrows() > rank {
        adjoint.qr().unpack_r()
    } else {
        adjoint
    };
    let mut hermitian = DMatrix::zeros(2 * rank, 2 * rank);
    // SymmetricEigen uses only the lower triangle of a Hermitian input.
    hermitian
        .view_mut((rank, 0), (rank, rank))
        .copy_from(&factor);
    drop(factor);
    let eig = SymmetricEigen::try_new(hermitian, f64::EPSILON, 200 * rank)
        .ok_or("Schmidt eigensolver did not converge")?;
    let mut order: Vec<_> = (0..2 * rank).collect();
    order.sort_unstable_by(|&a, &b| eig.eigenvalues[b].total_cmp(&eig.eigenvalues[a]));
    let leading = DMatrix::from_fn(rank, cap, |i, j| eig.eigenvectors[(i, order[j])]);
    Ok(leading.qr().q())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cnot() -> DMatrix<Complex64> {
        let mut gate = DMatrix::identity(4, 4);
        gate.swap_rows(2, 3);
        gate
    }

    // Prepare (3|0> + 4i|1>)/5 so both the phase and the magnitudes are observable.
    fn prepare_control(state: &mut ColumnMps) {
        let a = Complex64::new(0.6, 0.0);
        let b = Complex64::new(0.0, 0.8);
        state.apply_one(0, 0, &DMatrix::from_row_slice(2, 2, &[a, b, b, a]));
    }

    fn assert_control_branches(state: &ColumnMps, excited: usize) {
        for (basis, amplitude) in state.statevector().into_iter().enumerate() {
            let expected = match basis {
                0 => Complex64::new(0.6, 0.0),
                i if i == excited => Complex64::new(0.0, 0.8),
                _ => Complex64::ZERO,
            };
            assert!(
                (amplitude - expected).norm() < 1e-12,
                "basis {basis}: {amplitude}"
            );
        }
    }

    #[test]
    fn next_pivot_uses_trailing_rows_and_keeps_the_first_tied_column() {
        let i = 1;
        for workers in [1, 4] {
            for entry in [Complex64::ZERO, Complex64::new(0.0, 2.0)] {
                let mut packed = DMatrix::zeros(128, 144);
                packed[(i, i)] = entry;
                packed[(i, 2)] = Complex64::from(100.0);
                packed[(3, 3)] = Complex64::new(3.0, -4.0);
                packed[(2, 4)] = Complex64::from(6.0);
                packed[(2, 142)] = Complex64::new(0.0, 7.0);

                let mut reference = packed.clone();
                let expected_norm = householder::clear_column_unchecked(&mut reference, i, 0, None);
                let expected_pivot = i + 1 + reference.view_range(i + 1.., i + 1..).icamax_full().1;
                assert_eq!(expected_pivot, 3);

                let (norm, pivot) = clear_column_and_find_pivot(&mut packed, i, workers);
                assert_eq!((norm, pivot), (expected_norm, expected_pivot));
                assert_eq!(packed, reference);
            }
        }
    }

    #[test]
    fn mass_bound_only_declines_well_separated_rank_overflow() {
        for rank in [32, 64, 65, 128, 129, 192] {
            let a = DMatrix::from_fn(192, 192, |i, j| {
                if j < rank && i == (j * 5) % 192 {
                    Complex64::I
                } else {
                    Complex64::ZERO
                }
            });
            assert_eq!(exceeds_rank_by_mass(&a, 64), rank > 128);
            assert!(!exceeds_rank_by_mass(&a, usize::MAX));
            let full = retained_pivoted_qr(a.clone(), 192, usize::MAX).unwrap();
            assert_eq!(full.q.ncols(), rank);
            assert_eq!(retained_pivoted_qr(a, 192, 64).is_ok(), rank <= 64);
        }
        for x in [f64::NAN, f64::INFINITY, f64::MAX, f64::from_bits(1), 0.] {
            let a = DMatrix::from_diagonal_element(9, 9, Complex64::from(x));
            assert!(!exceeds_rank_by_mass(&a, 3));
        }
    }

    #[test]
    fn retained_q_matches_full_pivoted_qr_for_complex_rectangular_inputs() {
        for (rows, cols, rank) in [
            (1, 1, 1),
            (13, 7, 3),
            (5, 12, 1),
            (6, 11, 6),
            (9, 5, 5),
            (128, 144, 32),
            (144, 128, 32),
            (160, 144, 64),
        ] {
            let matrix = DMatrix::from_fn(rows, cols, |i, j| {
                let k = j % rank;
                let x = (1 + i + k * rows) as f64;
                let z = Complex64::new((x * x).sin(), (x + k as f64).cos());
                if j >= rank {
                    z * Complex64::new(0., 2.)
                } else {
                    z
                }
            });
            let dim = rows.max(cols);
            let (full_q, full_r, perm) = matrix.clone().col_piv_qr().unpack();
            let (expected_rank, lost) = roundoff_rank(&full_r, dim).unwrap();
            assert_eq!(expected_rank, rank);
            assert!(retained_pivoted_qr(matrix.clone(), dim, rank - 1).is_err());
            let kept = retained_pivoted_qr(matrix, dim, rank).unwrap();
            assert_eq!(kept.discarded, lost);
            assert_eq!(kept.q, full_q.columns(0, rank));
            assert_eq!(kept.r, full_r.rows(0, rank));
            let mut expected = full_r.rows(0, rank).into_owned();
            perm.inv_permute_columns(&mut expected);
            let mut actual = kept.r;
            kept.permutation.inv_permute_columns(&mut actual);
            assert_eq!(actual, expected);
        }
        assert!(retained_pivoted_qr(DMatrix::zeros(3, 4), 4, usize::MAX).is_err());
    }

    #[test]
    fn basis_amplitude_reuses_rows_across_uneven_bonds() {
        let bonds = [1, 3, 2, 2, 1];
        let tensors = bonds
            .windows(2)
            .map(|pair| {
                DMatrix::from_fn(PHYSICAL * pair[0], pair[1], |i, j| {
                    Complex64::new(((i + j) as f64).sin(), ((i * j + j) as f64).cos())
                })
            })
            .collect();
        let state = ColumnMps::from_tensors(tensors).unwrap();
        for address in 0..PHYSICAL.pow(4) {
            let digits = (0..4).map(|site| (address >> (site * 2)) & 3);
            let mut expected = nalgebra::RowDVector::from_element(1, Complex64::ONE);
            for (site, digit) in state.tensors().iter().zip(digits.clone()) {
                let left = expected.len();
                expected = expected * site.rows(digit * left, left);
            }
            assert_eq!(state.basis_amplitude(digits), expected[0]);
        }
    }

    #[test]
    fn descending_factored_cz_matches_dense_signs_and_preserves_weak_modes() {
        let mut state = ColumnMps::new(3);
        for site in 0..3 {
            for bit in 0..2 {
                let angle: f64 = if site == 2 && bit == 1 { 1e-9 } else { 0.53 };
                let (s, c) = angle.sin_cos();
                let imaginary = Complex64::new(0.0, s);
                let rotation =
                    DMatrix::from_row_slice(2, 2, &[c.into(), imaginary, imaginary, c.into()]);
                state.apply_one(site, bit, &rotation);
            }
        }
        let initial = state.statevector();
        let mut expected = initial.clone();
        for &(cut, bit) in &[(1, 1), (0, 0), (0, 0), (1, 1)] {
            state.apply_leg_cz_left(cut, bit).unwrap();
            let mask = 3 << (bit * state.columns() + cut);
            for (i, value) in expected.iter_mut().enumerate() {
                if i & mask == mask {
                    *value = -*value;
                }
            }
            assert!(state
                .statevector()
                .iter()
                .zip(&expected)
                .all(|(a, b)| (a - b).norm() < 1e-14));
        }
        assert_eq!(state.bonds(), [1, 1]);
    }

    #[test]
    fn undoing_entanglement_recovers_rank_storage_and_relative_phase() {
        let mut state = ColumnMps::new(2);
        let initial_bytes = state.state_bytes();
        prepare_control(&mut state);
        let gate = cnot();
        state.apply_leg(0, 0, &gate).unwrap();
        assert_eq!(state.bonds(), [2]);
        assert_control_branches(&state, 0b0011);

        state.apply_leg(0, 0, &gate).unwrap();
        assert_eq!(state.bonds(), [1]);
        assert_eq!(state.state_bytes(), initial_bytes);
        assert_control_branches(&state, 0b0001);
    }

    #[test]
    fn rung_and_leg_controls_follow_row_major_wire_order() {
        let mut state = ColumnMps::new(4);
        prepare_control(&mut state);
        let gate = cnot();
        state.apply_rung(0, &gate); // q0 -> q4, within one column
        assert_eq!(state.bonds(), [1, 1, 1]);
        state.apply_leg(0, 1, &gate).unwrap(); // q4 -> q5
        assert_control_branches(&state, 0b0011_0001);

        state.apply_leg(1, 1, &gate).unwrap(); // q5 -> q6
        assert_control_branches(&state, 0b0111_0001);
        state.apply_leg(2, 1, &gate).unwrap(); // q6 -> q7
        assert_control_branches(&state, 0b1111_0001);
        state.apply_leg(0, 0, &gate).unwrap(); // q0 -> q1, across the first cut again
        assert_eq!(state.bonds(), [2, 2, 2]);
        assert_control_branches(&state, 0b1111_0011);
    }

    #[test]
    fn paired_legs_preserve_asymmetric_controls_and_complex_phases() {
        let mut state = ColumnMps::new(2);
        prepare_control(&mut state);
        let a = Complex64::new(0.96, 0.0);
        let b = Complex64::new(0.0, 0.28);
        state.apply_one(0, 1, &DMatrix::from_row_slice(2, 2, &[a, b, b, a]));
        let initial = state.statevector();

        let mut controlled_y = cnot();
        controlled_y[(3, 2)] = Complex64::I;
        controlled_y[(2, 3)] = -Complex64::I;
        state.apply_leg_pair(0, &cnot(), &controlled_y).unwrap();
        let mut expected = vec![Complex64::ZERO; 16];
        expected[0] = Complex64::new(0.576, 0.0);
        expected[3] = Complex64::new(0.0, 0.768);
        expected[12] = Complex64::new(-0.168, 0.0);
        expected[15] = Complex64::new(0.0, -0.224);
        for (actual, expected) in state.statevector().iter().zip(expected) {
            assert!((actual - expected).norm() < 1e-12);
        }
        state.apply_leg_pair(0, &cnot(), &controlled_y).unwrap();
        for (actual, initial) in state.statevector().iter().zip(initial) {
            assert!((actual - initial).norm() < 1e-12);
        }
    }

    #[test]
    fn paired_legs_avoid_truncating_transient_intercolumn_entanglement() {
        let s = Complex64::new(std::f64::consts::FRAC_1_SQRT_2, 0.0);
        let h = DMatrix::from_row_slice(2, 2, &[s, s, s, -s]);
        let gate = cnot();
        let mut paired = ColumnMps::with_bond_cap(2, 1);
        let mut separate = ColumnMps::with_bond_cap(2, 1);
        for state in [&mut paired, &mut separate] {
            for column in 0..2 {
                state.apply_one(column, 0, &h);
                state.apply_rung(column, &gate);
            }
        }
        // Each column holds a Bell pair. Together the two horizontal CNOTs
        // permute the four equal branches back into the same product of columns.
        let initial = paired.statevector();
        paired.apply_leg_pair(0, &gate, &gate).unwrap();
        assert_eq!(paired.bonds(), [1]);
        assert!(paired.discarded_weight_sum() < 1e-25);
        for (actual, initial) in paired.statevector().iter().zip(initial) {
            assert!((actual - initial).norm() < 1e-12);
        }
        separate.apply_leg(0, 0, &gate).unwrap();
        assert!((separate.discarded_weight_sum() - 0.5).abs() < 1e-12);
    }

    #[test]
    fn cut_caps_constrain_only_their_own_cut_and_attribute_its_loss() {
        assert!(ColumnMps::with_cut_caps(0, &[]).is_err());
        assert!(ColumnMps::with_cut_caps(1, &[]).unwrap().bonds().is_empty());
        assert!(ColumnMps::with_cut_caps(3, &[2]).is_err());
        assert!(ColumnMps::with_cut_caps(3, &[1, 0]).is_err());
        let mut state = ColumnMps::with_cut_caps(3, &[1, 2]).unwrap();
        prepare_control(&mut state);
        state.apply_leg(0, 0, &cnot()).unwrap();
        let s = Complex64::new(std::f64::consts::FRAC_1_SQRT_2, 0.0);
        state.apply_one(1, 1, &DMatrix::from_row_slice(2, 2, &[s, s, s, -s]));
        state.apply_leg(1, 1, &cnot()).unwrap();
        assert_eq!(state.bonds(), [1, 2]);
        let weights = state.discarded_weights();
        assert!((weights[0] - 0.36).abs() < 1e-12);
        assert!(weights[1] < 1e-25);
        assert_eq!(weights.iter().sum::<f64>(), state.discarded_weight_sum());
        let cap_losses = state.cap_discarded_weights();
        assert!((cap_losses[0] - 0.36).abs() < 1e-12);
        assert_eq!(cap_losses[1], 0.0);
    }

    #[test]
    fn qr_roundoff_is_attributed_to_the_cut_even_without_a_rank_cap() {
        let mut state = ColumnMps::new(2);
        let a = Complex64::ONE;
        let b = Complex64::new(0.0, 1e-16);
        state.apply_one(0, 0, &DMatrix::from_row_slice(2, 2, &[a, b, b, a]));
        state.apply_leg(0, 0, &cnot()).unwrap();
        assert_eq!(state.bonds(), [1]);
        assert!((state.discarded_weights()[0] - 1e-32).abs() < 1e-44);
        assert_eq!(state.discarded_weights()[0], state.discarded_weight_sum());
        assert_eq!(state.cap_discarded_weights(), [0.0]);
    }

    // Entangle both rows across one bond, rotating the right bottom Schmidt
    // vectors to |+> and |->. The four Schmidt weights are the products of
    // (0.6², 0.8²) and (0.96², 0.28²).
    fn prepare_four_schmidt_modes(state: &mut ColumnMps) {
        prepare_control(state);
        state.apply_leg(0, 0, &cnot()).unwrap();
        let a = Complex64::new(0.96, 0.0);
        let b = Complex64::new(0.0, 0.28);
        state.apply_one(0, 1, &DMatrix::from_row_slice(2, 2, &[a, b, b, a]));
        let s = Complex64::new(std::f64::consts::FRAC_1_SQRT_2, 0.0);
        let h = DMatrix::from_row_slice(2, 2, &[s, s, s, -s]);
        let gate = DMatrix::identity(2, 2).kronecker(&h) * cnot();
        state.apply_leg(0, 1, &gate).unwrap();
    }

    #[test]
    fn binding_cap_keeps_the_leading_complex_modes_and_normalizes() {
        let mut state = ColumnMps::with_bond_cap(2, 2);
        prepare_four_schmidt_modes(&mut state);
        assert_eq!(state.bonds(), [2]);
        assert!((state.discarded_weight_sum() - 0.28_f64.powi(2)).abs() < 1e-12);
        for (i, amplitude) in state.statevector().into_iter().enumerate() {
            // The kept bottom state is |0+>, with the original top pair intact.
            let expected = match i {
                0 | 8 => Complex64::new(0.6, 0.0),
                3 | 11 => Complex64::new(0.0, 0.8),
                _ => Complex64::ZERO,
            } * std::f64::consts::FRAC_1_SQRT_2;
            assert!((amplitude - expected).norm() < 1e-12, "basis {i}");
        }
    }

    #[test]
    fn nonbinding_cap_preserves_exact_path_and_roundoff_accounting() {
        let mut exact = ColumnMps::new(2);
        let mut capped = ColumnMps::with_bond_cap(2, 4);
        let mut profiled = ColumnMps::with_cut_caps(2, &[4]).unwrap();
        prepare_four_schmidt_modes(&mut exact);
        prepare_four_schmidt_modes(&mut capped);
        prepare_four_schmidt_modes(&mut profiled);
        assert_eq!(exact.bonds(), [4]);
        assert_eq!(capped.bonds(), exact.bonds());
        assert_eq!(capped.statevector(), exact.statevector());
        assert_eq!(capped.discarded_weight_sum(), exact.discarded_weight_sum());
        assert_eq!(profiled.statevector(), capped.statevector());
        assert_eq!(profiled.discarded_weights(), capped.discarded_weights());
    }

    #[test]
    fn weak_schmidt_modes_remain_resolvable_below_gram_precision() {
        let fourier = DMatrix::from_fn(4, 4, |i, j| {
            Complex64::from_polar(0.5, std::f64::consts::FRAC_PI_2 * (i * j) as f64)
        });
        // The 1e-10 component must survive a rank-two projection even though
        // its weight falls below the numerical precision of the density matrix.
        let mut modes = DMatrix::from_diagonal_element(4, 4, Complex64::ONE);
        modes[(1, 1)] = Complex64::new(0.0, 1e-10);
        modes[(2, 2)] = Complex64::new(2e-11, 0.0);
        modes[(3, 3)] = Complex64::new(0.0, 1e-12);
        let mut center = &fourier * &modes * &fourier;
        let (basis, projected, lost) = truncate_schmidt(center.as_view_mut(), 2).unwrap();
        modes[(2, 2)] = Complex64::ZERO;
        modes[(3, 3)] = Complex64::ZERO;
        let ideal = &fourier * modes * &fourier;
        assert!((basis * projected - ideal).norm() < 1e-14);
        assert!((lost - 4.01e-22).abs() < 1e-26);
    }
}
