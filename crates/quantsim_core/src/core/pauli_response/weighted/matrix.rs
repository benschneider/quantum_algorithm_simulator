//! Canonical unordered pairs for a real quadratic form.
use super::*;
type Entry = (u32, u32, f64);
#[derive(Clone, Copy)]
pub(super) enum Matrix<'a> {
    Dense(&'a [f64]),
    Sparse(&'a [Entry]),
}
pub(super) fn canonical(
    d: usize,
    entries: impl IntoIterator<Item = (usize, usize, f64)>,
) -> Result<Vec<Entry>> {
    let mut v = Vec::new();
    for (i, j, x) in entries {
        if i >= d || j >= d || !x.is_finite() {
            return Err("invalid sparse observable entry");
        }
        if x != 0. {
            v.push((i.max(j) as u32, i.min(j) as u32, x));
        }
    }
    // Stable order preserves the supplied summation order for each pair.
    v.sort_by_key(|&(i, j, _)| (i, j));
    v.dedup_by(|b, a| {
        if a.0 == b.0 && a.1 == b.1 {
            a.2 += b.2;
            true
        } else {
            false
        }
    });
    if v.iter().any(|x| !x.2.is_finite()) {
        return Err("nonfinite combined entry");
    }
    v.retain(|x| x.2 != 0.);
    Ok(v)
}
impl Matrix<'_> {
    // Emit nonzero merged coefficients in row order, then column order.
    pub(super) fn visit(
        self,
        d: usize,
        mut f: impl FnMut(usize, usize, f64) -> Result<()>,
    ) -> Result<()> {
        match self {
            Self::Dense(m) => {
                for i in 0..d {
                    for j in 0..=i {
                        let x = if i == j {
                            m[i * d + i]
                        } else {
                            m[i * d + j] + m[j * d + i]
                        };
                        if x != 0. {
                            if !x.is_finite() {
                                return Err("nonfinite combined entry");
                            }
                            f(i, j, x)?;
                        }
                    }
                }
            }
            Self::Sparse(entries) => {
                for &(i, j, x) in entries {
                    f(i as usize, j as usize, x)?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn both_inputs_share_the_planner_and_gradients() {
        let mut gates = (0..6)
            .map(|w| Gate::Rotate {
                string: vec![(w, Pauli::Y)],
                slot: w % 2,
                scale: 0.8,
            })
            .collect::<Vec<_>>();
        gates.extend([Gate::Cz(1, 0), Gate::Swap(4, 1), Gate::Cx(3, 2)]);
        let addr = [0, 1, 2, 3, 4, 8, 16, 32, 63];
        // First/last empty rows, duplicate and transposed contributions,
        // cancellation, diagonal, unsorted input and explicitly listed zero.
        let entries = [
            (6, 1, 4.),
            (2, 2, 2.),
            (5, 4, 7.),
            (4, 5, -7.),
            (1, 6, -1.),
            (2, 2, -0.5),
            (3, 4, 0.),
            (6, 1, 1.),
        ];
        let mut m = [0.; 81];
        for (i, j, v) in entries {
            m[i * 9 + j] += v;
        }
        for cap in [2, 1000] {
            let dense = WeightedResponsePlan::new(6, 2, &gates, &addr, &m, cap).unwrap();
            let sparse =
                WeightedResponsePlan::new_sparse(6, 2, &gates, &addr, entries, cap).unwrap();
            assert_eq!(sparse.uses_selected_addresses(), cap == 2);
            assert_eq!(dense.coeff, sparse.coeff);
            let ps = [[0., 1.], [0.3, -0.2], [2., 3.], [-0.6, 0.9], [1., 0.]];
            let ps = ps.iter().map(|a| a.as_slice()).collect::<Vec<_>>();
            assert_eq!(dense.evaluate_batch(&ps), sparse.evaluate_batch(&ps));
        }
        assert!(WeightedResponsePlan::new_sparse(6, 2, &gates, &addr, entries, 1).is_err());
    }

    #[test]
    fn sparse_validation_and_empty_input() {
        let make = |a: &[u64], v: Vec<_>| WeightedResponsePlan::new_sparse(1, 0, &[], a, v, 0);
        assert!(make(&[], vec![]).is_err());
        assert!(make(&[2], vec![]).is_err());
        assert!(make(&[0, 0], vec![]).is_err());
        for entry in [
            (0, 1, 0.),
            (1, 0, 1.),
            (usize::MAX, 0, 1.),
            (0, 0, f64::INFINITY),
            (0, 0, f64::NAN),
        ] {
            assert!(make(&[0], vec![entry]).is_err());
        }
        assert!(make(&[0], vec![(0, 0, f64::MAX); 2]).is_err());
        let p = make(&[0], vec![]).unwrap();
        assert_eq!(p.coefficients(), 0);
        assert_eq!(p.evaluate(&[]).unwrap(), (0., vec![]));
    }

    #[test]
    fn sparse_domain_square_exceeds_u32() {
        // The entire selected list is valid on a 32-bit target. Its
        // square would overflow usize there. No dense indices required.
        let addr = (0..65537u64).rev().collect::<Vec<_>>();
        let gs = [Gate::Rotate {
            string: vec![(16, Pauli::Y)],
            slot: 0,
            scale: 1.,
        }];
        let p = WeightedResponsePlan::new_sparse(17, 1, &gs, &addr, [(0, 65536, 2.)], 1).unwrap();
        let (e, g) = p.evaluate(&[0.5]).unwrap();
        assert!((e - 0.5f64.sin()).abs() < 1e-14);
        assert!((g[0] - 0.5f64.cos()).abs() < 1e-14);
    }
}
