//! Optional system BLAS for large complex matrix tiles on macOS.
use super::{Complex64, Contraction, DMatrixViewMut, MatrixLayout};

const ROW_MAJOR: i32 = 101;
const NO_TRANSPOSE: i32 = 111;
const TRANSPOSE: i32 = 112;

#[link(name = "Accelerate", kind = "framework")]
unsafe extern "C" {
    fn cblas_zgemm(
        order: i32,
        trans_a: i32,
        trans_b: i32,
        m: i32,
        n: i32,
        k: i32,
        alpha: *const Complex64,
        a: *const Complex64,
        lda: i32,
        b: *const Complex64,
        ldb: i32,
        beta: *const Complex64,
        c: *mut Complex64,
        ldc: i32,
    );
}

fn operand(layout: &MatrixLayout) -> (i32, usize) {
    if layout.col_stride == 1 && layout.row_stride == layout.cols {
        (NO_TRANSPOSE, layout.cols)
    } else {
        debug_assert_eq!((layout.row_stride, layout.col_stride), (1, layout.rows));
        (TRANSPOSE, layout.rows)
    }
}

// Measured footprint of the two logical operands and output per BLAS call.
// This controls the library's packing overhead without splitting dot products.
const PANEL_ENTRIES: usize = (12 << 20) / size_of::<Complex64>();

pub(super) fn multiply(
    op: &Contraction,
    a: &[Complex64],
    b: &[Complex64],
    out: &mut DMatrixViewMut<'_, Complex64>,
) -> bool {
    let limit = PANEL_ENTRIES;
    #[cfg(test)]
    let limit = {
        static LIMIT: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
        *LIMIT.get_or_init(
            || match std::env::var("QUANTSIM_BLAS_PANEL_KIB").as_deref() {
                Ok("off") => usize::MAX,
                Ok(kib) => kib.parse::<usize>().unwrap() * (1024 / size_of::<Complex64>()),
                Err(_) => limit,
            },
        )
    };
    multiply_with_limit(op, a, b, out, limit)
}

fn panel_shape(op: &Contraction, m: usize, n: usize, limit: usize) -> (usize, usize) {
    let k = op.left.cols;
    let (mut rows, mut cols) = (m, n);
    // When both original operands are larger than the output, cutting rows
    // or columns repeatedly streams a long operand for very few outputs.
    // Check the original shapes so worker partitioning keeps the same rule.
    let tile_output = k <= op.left.rows.max(op.right.cols);
    while tile_output && rows * k + cols * k + rows * cols > limit {
        if rows >= cols && rows > 1 {
            rows = rows.div_ceil(2);
        } else if cols > 1 {
            cols = cols.div_ceil(2);
        } else {
            break;
        }
    }
    (rows, cols)
}

fn multiply_with_limit(
    op: &Contraction,
    a: &[Complex64],
    b: &[Complex64],
    out: &mut DMatrixViewMut<'_, Complex64>,
    limit: usize,
) -> bool {
    let (n, m) = out.shape();
    let k = op.left.cols;
    let (ta, lda) = operand(&op.left);
    let (tb, ldb) = operand(&op.right);
    let (col_stride, ldc) = out.strides();
    if col_stride != 1 || m > i32::MAX as usize || n > i32::MAX as usize {
        return false;
    }
    let [Ok(inner), Ok(lda), Ok(ldb), Ok(ldc)] = [k, lda, ldb, ldc].map(i32::try_from) else {
        return false;
    };

    let (rows, cols) = panel_shape(op, m, n, limit);
    // Contraction::gemm calls this with nonempty dimensions. Each panel
    // covers distinct output cells and all k terms of each complex dot.
    for row in (0..m).step_by(rows) {
        for col in (0..n).step_by(cols) {
            let height = rows.min(m - row);
            let width = cols.min(n - col);
            let mut tile = out.view_mut((col, row), (width, height));
            // SAFETY: offsets use the original (possibly transposed) matrix
            // strides and the output view retains its parent's row pitch.
            // Complex64 is C-compatible; transpose does not conjugate.
            unsafe {
                cblas_zgemm(
                    ROW_MAJOR,
                    ta,
                    tb,
                    height as i32,
                    width as i32,
                    inner,
                    &Complex64::ONE,
                    a[row * op.left.row_stride..].as_ptr(),
                    lda,
                    b[col * op.right.col_stride..].as_ptr(),
                    ldb,
                    &Complex64::ZERO,
                    tile.as_mut_ptr(),
                    ldc,
                );
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn panel_size_distinguishes_large_outputs_from_long_reductions() {
        let left: Vec<_> = (0..20).collect();
        let square = Contraction::new(&left, &(10..30).collect::<Vec<_>>());
        assert_eq!(panel_shape(&square, 1024, 1024, PANEL_ENTRIES), (256, 256));
        assert_eq!(panel_shape(&square, 512, 512, PANEL_ENTRIES), (256, 256));
        let long_dot = Contraction::new(&left, &(4..24).collect::<Vec<_>>());
        assert_eq!(panel_shape(&long_dot, 16, 16, PANEL_ENTRIES), (16, 16));
    }

    #[test]
    fn transposes_and_padded_tiles_match_complex_dot_products() {
        // Non-square matrices make a wrong leading dimension observable.
        // Starting inside each operand also models a split of the parent tile.
        let (m, k, n) = (11, 7, 13);
        let values = |len| {
            (0..len)
                .map(|i: usize| Complex64::new((i % 7) as f64 - 3., (i % 11) as f64))
                .collect::<Vec<_>>()
        };
        let a = values(m * k);
        let b = values(k * n);
        for ta in [false, true] {
            for tb in [false, true] {
                let layout = |rows, cols, trans| MatrixLayout {
                    rows,
                    cols,
                    row_stride: if trans { 1 } else { cols },
                    col_stride: if trans { rows } else { 1 },
                    permutation_deltas: vec![],
                };
                let op = Contraction {
                    left: layout(m, k, ta),
                    right: layout(k, n, tb),
                    cache_permutation: vec![],
                };
                let mut storage = vec![Complex64::I; m * n];
                {
                    let mut full = DMatrixViewMut::from_slice(&mut storage, n, m);
                    let mut view = full.view_mut((3, 2), (5, 6));
                    assert!(multiply_with_limit(
                        &op,
                        &a[2 * op.left.row_stride..],
                        &b[3 * op.right.col_stride..],
                        &mut view,
                        32, // force multiple panels, including partial edge panels
                    ));
                }
                for row in 0..m {
                    for col in 0..n {
                        let expected = if (2..8).contains(&row) && (3..8).contains(&col) {
                            (0..k)
                                .map(|j| {
                                    a[row * op.left.row_stride + j * op.left.col_stride]
                                        * b[j * op.right.row_stride + col * op.right.col_stride]
                                })
                                .sum()
                        } else {
                            Complex64::I
                        };
                        assert_eq!(storage[row * n + col], expected);
                    }
                }
            }
        }
    }
}
