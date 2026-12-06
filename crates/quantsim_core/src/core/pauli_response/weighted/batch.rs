//! Reuse one coefficient table across independent parameter sets.
use super::*;

// Estimate retained f64 payload of each frame, including the packed
// matrix inputs and outputs. Aim for <=8 MiB of this payload per tile.
// Excludes allocator overhead, BLAS scratch and returned gradients.
pub(super) fn tile_size(factors: &[Factor], split: usize) -> usize {
    let mut len = 0usize;
    for half in [&factors[..split], &factors[split..]] {
        let mut p = 1;
        len = len.saturating_add(p);
        for f in half {
            p *= f.pairs; // bounded by the validated coefficient length
            len = len
                .saturating_add(f.pairs)
                .saturating_add(f.size + 1)
                .saturating_add(p);
        }
        len = len.saturating_add(p.saturating_mul(2));
    }
    ((1 << 20) / len).clamp(1, 32)
}

impl WeightedResponsePlan {
    /// Evaluate energies and full gradients in input order. Use for
    /// independently available parameter sets. Tiles reuse the same
    /// coefficient matrix. Floating-point summation order can differ
    /// from single evaluations. Returns an error for any invalid frame.
    pub fn evaluate_batch(&self, params: &[&[f64]]) -> Result<Vec<(f64, Vec<f64>)>> {
        if let Some(layout) = &self.selected {
            return layout.batch(self, params);
        }
        let mut out = Vec::with_capacity(params.len());
        // Balance the tiles so an extra frame does not incur a separate
        // full table traversal. Two- and three-column GEMM setup did not
        // pay off on the reference host.
        let mut rest = params;
        while !rest.is_empty() {
            let count = rest.len().div_ceil(self.batch_size);
            let (tile, tail) = rest.split_at(rest.len().div_ceil(count));
            rest = tail;
            if tile.len() < 4 || self.coeff.len() < 4096 {
                for p in tile {
                    out.push(self.evaluate(p)?);
                }
                continue;
            }
            let frames = tile
                .iter()
                .map(|p| self.forward(p))
                .collect::<Result<Vec<_>>>()?;
            let m = frames[0].l.last().unwrap().len();
            let n = frames[0].r.last().unwrap().len();
            let mut l = Vec::with_capacity(tile.len() * m);
            let mut r = Vec::with_capacity(tile.len() * n);
            for f in &frames {
                l.extend_from_slice(f.l.last().unwrap());
                r.extend_from_slice(f.r.last().unwrap());
            }
            let (dl, dr) = many(&self.coeff, &l, &r, m, n, tile.len());
            for (k, f) in frames.into_iter().enumerate() {
                out.push(self.reverse(
                    tile[k],
                    f,
                    dl[k * m..][..m].to_vec(),
                    dr[k * n..][..n].to_vec(),
                )?);
            }
        }
        Ok(out)
    }
}

// Interpret the row-major coefficient matrix as its column-major transpose.
// Each column of l and r contains one frame.
fn many(a: &[f64], l: &[f64], r: &[f64], m: usize, n: usize, b: usize) -> (Vec<f64>, Vec<f64>) {
    #[cfg(target_os = "macos")]
    if a.len() <= i32::MAX as usize {
        #[link(name = "Accelerate", kind = "framework")]
        unsafe extern "C" {
            fn cblas_dgemm(
                order: i32,
                ta: i32,
                tb: i32,
                m: i32,
                n: i32,
                k: i32,
                alpha: f64,
                a: *const f64,
                lda: i32,
                b: *const f64,
                ldb: i32,
                beta: f64,
                c: *mut f64,
                ldc: i32,
            );
        }
        assert!(
            m > 0
                && n > 0
                && b > 0
                && b <= 32
                && m.checked_mul(n) == Some(a.len())
                && m.checked_mul(b) == Some(l.len())
                && n.checked_mul(b) == Some(r.len())
        );
        let (mut dl, mut dr) = (vec![0.; l.len()], vec![0.; r.len()]);
        let (m, n, b) = (m as i32, n as i32, b as i32);
        // SAFETY: columns are contiguous. Shapes n*m, m*b and n*b
        // checked above, dimensions fit CBLAS int. Output allocations
        // are disjoint and the synchronous calls retain no pointers.
        unsafe {
            cblas_dgemm(
                102,
                112,
                111,
                m,
                b,
                n,
                1.,
                a.as_ptr(),
                n,
                r.as_ptr(),
                n,
                0.,
                dl.as_mut_ptr(),
                m,
            );
            cblas_dgemm(
                102,
                111,
                111,
                n,
                b,
                m,
                1.,
                a.as_ptr(),
                n,
                l.as_ptr(),
                m,
                0.,
                dr.as_mut_ptr(),
                n,
            );
        }
        return (dl, dr);
    }
    portable_many(a, l, r, m, n, b)
}
fn portable_many(
    a: &[f64],
    l: &[f64],
    r: &[f64],
    m: usize,
    n: usize,
    b: usize,
) -> (Vec<f64>, Vec<f64>) {
    use nalgebra::DMatrixView as V;
    let a = V::from_slice(a, n, m);
    let dl = a.tr_mul(&V::from_slice(r, n, b));
    let dr = a * V::from_slice(l, m, b);
    (dl.data.into(), dr.data.into())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn large_partial_product_limits_tile_size() {
        let mut f = Factor::new(vec![0], &[], &[0]).unwrap();
        f.pairs = 1 << 14;
        assert_eq!(tile_size(std::slice::from_ref(&f), 1), 15);
        f.pairs = 1 << 20;
        assert_eq!(tile_size(&[f], 1), 1);
    }

    #[test]
    fn rectangular_and_degenerate_shapes() {
        let xs = |n| (0..n).map(|i| (0.87 * i as f64).cos()).collect::<Vec<_>>();
        for (m, n, b) in [(67, 73, 7), (1, 31, 2), (13, 1, 32)] {
            let (a, l, r) = (xs(m * n), xs(m * b), xs(n * b));
            for (dl, dr) in [
                many(&a, &l, &r, m, n, b),
                portable_many(&a, &l, &r, m, n, b),
            ] {
                for i in 0..b {
                    let (mut x, mut y) = (vec![0.; m], vec![0.; n]);
                    portable(&a, &l[i * m..][..m], &r[i * n..][..n], &mut x, &mut y);
                    for (u, v) in x
                        .iter()
                        .chain(&y)
                        .zip(dl[i * m..][..m].iter().chain(&dr[i * n..][..n]))
                    {
                        assert!((u - v).abs() < 1e-12);
                    }
                }
            }
        }
    }
    #[test]
    fn dense_batch_matches_single_in_order() {
        let gs = (0..8)
            .map(|w| Gate::Rotate {
                string: vec![(w, Pauli::Y)],
                slot: w % 2,
                scale: 1.,
            })
            .collect::<Vec<_>>();
        let mat = (0..65536)
            .map(|i| (i as f64 * 0.3).cos())
            .collect::<Vec<_>>();
        let plan = WeightedResponsePlan::new(8, 2, &gs, &(0..256).collect::<Vec<_>>(), &mat, 6561)
            .unwrap();
        let frames = (0..65)
            .map(|i| [i as f64 * 0.1, (i as f64).sin()])
            .collect::<Vec<_>>();
        let mut ps = frames.iter().map(|f| f.as_slice()).collect::<Vec<_>>();
        for k in [0, 1, 2, 31, 32, 33, 65] {
            let res = plan.evaluate_batch(&ps[..k]).unwrap();
            assert_eq!(res.len(), k);
            for (p, (v, g)) in ps.iter().zip(res) {
                let (e, h) = plan.evaluate(p).unwrap();
                assert!((e - v).abs() < 1e-12);
                for (a, b) in h.iter().zip(g) {
                    assert!((a - b).abs() < 1e-12);
                }
            }
        }
        ps[33] = &[f64::NAN, 1.];
        assert!(plan.evaluate_batch(&ps).is_err());
        ps[33] = &[];
        assert!(plan.evaluate_batch(&ps).is_err());
    }
}
