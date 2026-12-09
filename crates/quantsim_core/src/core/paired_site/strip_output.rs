//! Thin-QR conversion of arbitrary physical strips to the public two-wire MPS.
use super::{BasisReadout, ColumnMps, Complex64, DMatrix, PairedSiteState};
use nalgebra::{DMatrixView, Dyn};

/// Conservative (conversion workspace bytes, retained tensor entries, maximum
/// paired bond) including readout canonicalization.
/// `bonds` are the interior strip ranks; both open boundary ranks are one.
pub(super) fn repack_bounds(widths: &[usize], bonds: &[usize]) -> Option<(u64, u64, usize)> {
    if widths.len() != bonds.len().checked_add(1)? || bonds.contains(&0) {
        return None;
    }
    let mut input = 0u64;
    let mut output = 0u64;
    let mut largest = 0u64;
    let mut max_bond = 1;
    let mut pending = None;
    let mut left = 1u64;
    let mut wires = 0u64;
    for (i, &width) in widths.iter().enumerate() {
        if !(1..=8).contains(&width) {
            return None;
        }
        wires = wires.checked_add(width as u64)?;
        let right = bonds.get(i).copied().unwrap_or(1) as u64;
        let size = (1u64 << width).checked_mul(left)?.checked_mul(right)?;
        input = input.checked_add(size)?;
        largest = largest.max(size);
        let mut remaining = width;
        while remaining > 0 {
            let bits = if pending.is_some() {
                1
            } else {
                remaining.min(2)
            };
            remaining -= bits;
            let split_rows = left.checked_mul(1 << bits)?;
            let split_cols = right.checked_mul(1 << remaining)?;
            let next = if remaining == 0 {
                right
            } else {
                split_rows.min(split_cols)
            };
            if let Some(first_left) = pending.take() {
                let size = 4u64.checked_mul(first_left)?.checked_mul(next)?;
                output = output.checked_add(size)?;
                max_bond = max_bond.max(next);
                largest = largest.max(size);
            } else if bits == 2 {
                let size = split_rows.checked_mul(next)?;
                output = output.checked_add(size)?;
                max_bond = max_bond.max(next);
                largest = largest.max(size);
            } else {
                pending = Some(left);
            }
            left = next;
        }
    }
    if let Some(last_left) = pending {
        let size = 4u64.checked_mul(last_left)?;
        output = output.checked_add(size)?;
        largest = largest.max(size);
    }
    // During QR of a strip its unfolding, thin Q/R and work arrays are
    // bounded by a small multiple of that strip. The readout may also own
    // a canonical copy of the paired chain. Include per-site bookkeeping.
    let workspace = input
        .checked_add(output.checked_mul(2)?)?
        .checked_add(largest.checked_mul(8)?)?
        .checked_mul(size_of::<Complex64>() as u64)?
        .checked_add(wires.checked_mul(256)?)?
        .checked_add(4096)?;
    Some((workspace, output, max_bond.try_into().ok()?))
}

/// Each strip stores the left bond fastest, followed by physical bits in
/// group order (least significant first), then the right bond.
pub(super) fn repack(
    groups: &[Vec<usize>],
    tensors: Vec<DMatrix<Complex64>>,
    num_qubits: usize,
    workspace_bytes: u64,
) -> Option<PairedSiteState> {
    if groups.len() != tensors.len()
        || groups.is_empty()
        || groups
            .iter()
            .try_fold(0usize, |n, g| n.checked_add(g.len()))?
            != num_qubits
    {
        return None;
    }
    let widths: Vec<_> = groups.iter().map(Vec::len).collect();
    let bonds: Vec<_> = tensors[..tensors.len() - 1]
        .iter()
        .map(DMatrix::ncols)
        .collect();
    if repack_bounds(&widths, &bonds)?.0 > workspace_bytes {
        return None;
    }
    let mut wires = Vec::with_capacity(num_qubits);
    let mut seen = vec![false; num_qubits];
    let mut left = 1usize;
    for (group, tensor) in groups.iter().zip(&tensors) {
        if tensor.nrows() != left.checked_mul(1usize << group.len())? || tensor.ncols() == 0 {
            return None;
        }
        for &q in group {
            if std::mem::replace(seen.get_mut(q)?, true) {
                return None;
            }
            wires.push(q);
        }
        left = tensor.ncols();
    }
    if left != 1 {
        return None;
    }
    if wires.len() % 2 == 1 {
        wires.push(num_qubits);
    }
    let sites = wires.as_chunks::<2>().0.to_vec();
    let mut paired = Vec::with_capacity(sites.len());
    let mut pending: Option<DMatrix<Complex64>> = None;
    for (mut remaining, mut tensor) in widths.into_iter().zip(tensors) {
        let mut left = tensor.nrows() >> remaining;
        let right = tensor.ncols();
        loop {
            let bits = if pending.is_some() {
                1
            } else {
                remaining.min(2)
            };
            remaining -= bits;
            let rows = (1 << bits) * left;
            let (part, rest) = if remaining == 0 {
                (tensor, None)
            } else {
                // Reshape without a permutation: the physical bits consumed
                // first are immediately above the left bond in memory.
                let split = tensor.reshape_generic(Dyn(rows), Dyn(right << remaining));
                let (q, r) = split.qr().unpack();
                let rank = q.ncols();
                (
                    q,
                    Some(r.reshape_generic(Dyn(rank << remaining), Dyn(right))),
                )
            };
            left = part.ncols();
            if let Some(first) = pending.take() {
                let outer = first.nrows() * 2;
                let second = DMatrixView::from_slice(part.as_slice(), first.ncols(), 2 * left);
                paired.push((first * second).reshape_generic(Dyn(outer), Dyn(left)));
            } else if bits == 2 {
                paired.push(part);
            } else {
                pending = Some(part);
            }
            match rest {
                Some(r) => tensor = r,
                None => break,
            }
        }
    }
    if let Some(last) = pending {
        let mut padded = DMatrix::zeros(last.nrows() * 2, 1);
        padded.rows_mut(0, last.nrows()).copy_from(&last);
        paired.push(padded);
    }
    Some(PairedSiteState {
        state: ColumnMps::from_tensors(paired).ok()?,
        sites,
        num_qubits,
        basis_readout: BasisReadout::General,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn irregular_permuted_strips_match_direct_contraction_on_every_address() {
        let groups = vec![vec![5, 1, 3], vec![0], vec![4, 2, 6]];
        let tensors: Vec<_> = [(8, 3), (6, 2), (16, 1)]
            .into_iter()
            .enumerate()
            .map(|(i, (m, n))| {
                DMatrix::from_fn(m, n, |r, c| {
                    Complex64::new(
                        ((7 * r + 17 * c + i) as f64).sin() * 0.23,
                        ((3 * r + 11 * c + 2 * i) as f64).cos() * 0.19,
                    )
                })
            })
            .collect();
        let (bytes, entries, max_bond) = repack_bounds(&[3, 1, 3], &[3, 2]).unwrap();
        assert!(repack(&groups, tensors.clone(), 7, bytes - 1).is_none());
        let s = repack(&groups, tensors.clone(), 7, bytes).unwrap();
        assert!(s.retained_bytes() as u64 <= entries * 16);
        assert!(s.max_bond() <= max_bond);
        let mut mass = Vec::new();
        for bits in 0u32..128 {
            let mut env = DMatrix::from_element(1, 1, Complex64::ONE);
            for (g, t) in groups.iter().zip(&tensors) {
                let physical = g
                    .iter()
                    .enumerate()
                    .fold(0, |v, (i, q)| v | ((((bits >> q) & 1) as usize) << i));
                let left = env.ncols();
                env = &env * t.rows(left * physical, left);
            }
            let value = s.amplitude_wide(&bits.into()).unwrap();
            assert!((value - env[(0, 0)]).norm() < 1e-13);
            mass.push(env[(0, 0)].norm_sqr());
        }
        // Independent conditional Born sampling from the exhaustive masses,
        // consuming one uniform draw per paired site in the public seed order.
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(83);
        let observed = s.sample_wide(64, 83);
        for shot in observed {
            let (mut selected, mut mask) = (0usize, 0usize);
            for &[a, b] in &s.sites {
                let mut weights = [0.0; 4];
                for (address, &p) in mass
                    .iter()
                    .enumerate()
                    .filter(|(x, _)| x & mask == selected)
                {
                    let digit = ((address >> a) & 1) | (((address >> b) & 1) << 1);
                    weights[digit] += p;
                }
                let mut draw = rng.gen::<f64>() * weights.iter().sum::<f64>();
                let digit = weights
                    .into_iter()
                    .position(|p| {
                        draw -= p;
                        draw < 0.
                    })
                    .unwrap();
                selected |= ((digit & 1) << a) | ((digit >> 1) << b);
                mask |= (1 << a) | (1 << b);
            }
            assert_eq!(shot, selected.into());
        }
    }

    #[test]
    fn across_odd_boundaries_preserves_seeded_support_and_padding() {
        let groups = vec![vec![4], vec![2, 3, 0], vec![1]];
        let physical = [1, 5, 1];
        let tensors = groups
            .iter()
            .zip(physical)
            .map(|(g, p)| {
                let mut t = DMatrix::zeros(1 << g.len(), 1);
                t[(p, 0)] = Complex64::ONE;
                t
            })
            .collect();
        let s = repack(&groups, tensors, 5, u64::MAX).unwrap();
        let expected = (1u32 << 4) | (1 << 2) | 1 | (1 << 1);
        assert_eq!(s.sites, vec![[4, 2], [3, 0], [1, 5]]);
        assert_eq!(s.sample_wide(32, 17), vec![expected.into(); 32]);
    }
}
