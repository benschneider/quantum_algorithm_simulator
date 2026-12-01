use nalgebra::{DMatrix, OMatrix, Complex, U2, U4};
use nalgebra_sparse::CsrMatrix;
use num_traits::One;
use std::error::Error;

type ComplexF32 = Complex<f32>;

/// Generates a bit reversal permutation for converting between big-endian and little-endian qubit ordering.
/// 
/// For n qubits, reverses the bit order of indices from 0 to 2^n - 1.
pub fn bit_reverse(n_qubits: usize) -> Vec<usize> {
    let n = 1usize << n_qubits;
    let log_n = n_qubits;
    let result: Vec<usize> = (0..n).map(|i| {
        let mut rev = 0usize;
        let mut x = i;
        for _ in 0..log_n {
            rev = (rev << 1) | (x & 1);
            x >>= 1;
        }
        rev
    }).collect();
    result
}

/// Converts a dense big-endian matrix to a sparse little-endian CSR matrix.
/// 
/// Validates that the matrix dimensions are a power of 2 (valid for qubit systems).
/// Performs bit reversal on row/column indices to convert from big-endian to little-endian ordering.
pub fn to_sparse_little_endian(matrix: &DMatrix<ComplexF32>) -> Result<CsrMatrix<ComplexF32>, Box<dyn Error>> {
    let (rows, cols) = matrix.shape();
    if rows != cols {
        return Err("Matrix must be square".into());
    }
    let n = rows;
    if !n.is_power_of_two() {
        return Err(format!("Matrix dimension {} must be a power of 2 for qubit systems", n).into());
    }

    // Count in source row coordinates, scanning nalgebra's contiguous columns.
    let mut row_cursors = vec![0; n];
    for column in matrix.as_slice().chunks_exact(n) {
        for (row, &value) in column.iter().enumerate() {
            if value != ComplexF32::default() {
                row_cursors[row] += 1;
            }
        }
    }

    let reversed = bit_reverse(n.trailing_zeros() as usize);
    let mut offsets = Vec::with_capacity(n + 1);
    let mut nnz = 0;
    for &source_row in &reversed {
        offsets.push(nnz);
        let count = row_cursors[source_row];
        row_cursors[source_row] = nnz;
        nnz += count;
    }
    offsets.push(nnz);

    // Visiting output columns in order makes the entries of every CSR row sorted.
    let mut indices = vec![0; nnz];
    let mut values = vec![ComplexF32::default(); nnz];
    for (out_col, &source_col) in reversed.iter().enumerate() {
        for (source_row, &value) in matrix.column(source_col).iter().enumerate() {
            if value != ComplexF32::default() {
                let slot = &mut row_cursors[source_row];
                indices[*slot] = out_col;
                values[*slot] = value;
                *slot += 1;
            }
        }
    }
    Ok(CsrMatrix::try_from_csr_data(n, n, offsets, indices, values)?)
}

/// Builds a controlled gate matrix in big-endian ordering using the given single-qubit target gate.
/// 
/// For a control on MSB and target on next, constructs the block diagonal matrix:
/// [[I, 0], [0, U]] where U is the target gate matrix.
pub fn build_controlled_gate_big_endian(
    target_gate: &OMatrix<ComplexF32, U2, U2>,
) -> OMatrix<ComplexF32, U4, U4> {
    let mut controlled = OMatrix::<ComplexF32, U4, U4>::zeros();
    // Top-left: Identity 2x2
    controlled[(0, 0)] = ComplexF32::one();
    controlled[(1, 1)] = ComplexF32::one();
    // Bottom-right: target_gate (2x2) 
    controlled[(2, 2)] = target_gate[(0, 0)];
    controlled[(2, 3)] = target_gate[(0, 1)];
    controlled[(3, 2)] = target_gate[(1, 0)];
    controlled[(3, 3)] = target_gate[(1, 1)];
    controlled
}
/// Checks if a given matrix is unitary.
///
/// A matrix `U` is unitary if `U * U.adjoint() = I`, where `I` is the identity
/// matrix. This function returns a tuple `(bool, f32)` where the boolean is
/// true if the matrix is unitary, and the float is the Frobenius norm of the
/// deviation from identity.
pub fn is_unitary(matrix: &DMatrix<Complex<f32>>) -> (bool, f32) {
    let u_adj = matrix.adjoint();
    let product = matrix * u_adj;
    let identity = DMatrix::identity(product.nrows(), product.ncols());
    let diff = product - identity;
    let norm = diff.norm();
    (norm < 1e-6, norm)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_against_dense_permutation(matrix: &DMatrix<ComplexF32>) {
        let n = matrix.nrows();
        let reversed = bit_reverse(n.trailing_zeros() as usize);
        let little = DMatrix::from_fn(n, n, |r, c| matrix[(reversed[r], reversed[c])]);
        let expected = CsrMatrix::from(&little);
        let actual = to_sparse_little_endian(matrix).unwrap();
        assert_eq!(actual.row_offsets(), expected.row_offsets());
        assert_eq!(actual.col_indices(), expected.col_indices());
        let bits = |v: &ComplexF32| (v.re.to_bits(), v.im.to_bits());
        assert!(actual.values().iter().map(bits).eq(expected.values().iter().map(bits)));
    }

    #[test]
    fn direct_rows_match_dense_permutation_including_empty_rows_and_exact_values() {
        let mut sparse = DMatrix::zeros(8, 8);
        sparse[(1, 6)] = ComplexF32::new(-2.0, 0.25);
        sparse[(1, 2)] = ComplexF32::new(-0.0, f32::from_bits(1));
        sparse[(6, 5)] = ComplexF32::new(f32::from_bits(0x7fc0_1234), -0.0);
        sparse[(6, 2)] = ComplexF32::new(-0.0, 0.0);
        check_against_dense_permutation(&sparse);
        check_against_dense_permutation(&DMatrix::zeros(8, 8));
        check_against_dense_permutation(&DMatrix::identity(1, 1));
        check_against_dense_permutation(&DMatrix::from_fn(16, 16, |r, c| {
            ComplexF32::new(r as f32, c as f32 - 0.5)
        }));
    }

    #[test]
    fn direct_rows_reject_invalid_dimensions() {
        for (rows, cols, error) in [
            (2, 4, "Matrix must be square"),
            (0, 0, "Matrix dimension 0 must be a power of 2 for qubit systems"),
            (3, 3, "Matrix dimension 3 must be a power of 2 for qubit systems"),
        ] {
            let matrix = DMatrix::zeros(rows, cols);
            assert_eq!(to_sparse_little_endian(&matrix).unwrap_err().to_string(), error);
        }
    }
}
