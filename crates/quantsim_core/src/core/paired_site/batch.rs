//! Share boundary contractions among queries selecting identical digits at either end.
use super::{chain::contract_basis_row, BasisReadout, PairedSiteState};
use crate::BasisIndex;
use nalgebra::{DMatrix, DVectorView, DVectorViewMut, RowDVector};
use num_complex::Complex64;
use std::borrow::Cow;

type Row = RowDVector<Complex64>;

impl PairedSiteState {
    pub(in crate::core) const BATCH_WINDOW: usize = 256;
    const DIRECTION_SAMPLES: usize = 32;

    pub(in crate::core) fn has_general_basis_readout(&self) -> bool {
        matches!(self.basis_readout, BasisReadout::General)
    }

    // The caller validates and inverse-maps the wire addresses before grouping.
    pub(in crate::core) fn contract_batch(
        &self,
        indices: &[BasisIndex],
        values: &mut [Complex64],
        suffix: bool,
    ) {
        debug_assert_eq!(indices.len(), values.len());
        debug_assert!(!indices.is_empty() && self.has_general_basis_readout());
        let mut order: Vec<_> = (0..indices.len()).map(|i| (i, 0u8)).collect();
        let unit = Row::from_element(1, Complex64::ONE);
        if suffix {
            self.visit::<true>(indices, &mut order, 0, unit, values);
        } else {
            self.visit::<false>(indices, &mut order, 0, unit, values);
        }
    }

    fn digit(&self, address: &BasisIndex, site: usize) -> usize {
        let [a, b] = self.sites[site];
        address.bit(a as u64) as usize + 2 * address.bit(b as u64) as usize
    }

    /// Choose once for the entire batch so repeated addresses use the same
    /// floating-point association even when they lie in different windows.
    pub(in crate::core) fn prefers_suffix<'a>(
        &self,
        count: usize,
        mut source: impl FnMut(usize) -> Option<Cow<'a, BasisIndex>>,
    ) -> bool {
        // Estimate reuse inside the same windows used for execution. Sampling
        // across windows would invent shared work for some ordered batches.
        let windows = count.div_ceil(Self::BATCH_WINDOW);
        let probes = windows.min(3);
        let mut totals = [0_u64; 2];
        for probe in 0..probes {
            let window = if probes == 1 {
                0
            } else {
                probe * (windows - 1) / (probes - 1)
            };
            let start = window * Self::BATCH_WINDOW;
            let len = (count - start).min(Self::BATCH_WINDOW);
            let size = len.min(Self::DIRECTION_SAMPLES);
            let mut sample = Vec::with_capacity(size);
            for i in 0..size {
                // Vary the offset within each stratum to avoid sampling only
                // the same low address bits on a consecutive power-of-two batch.
                let lo = i * len / size;
                let hi = (i + 1) * len / size;
                let index = start + lo + i % (hi - lo);
                // Leave error reporting to the ordered validation in batch_values.
                let Some(address) = source(index) else {
                    return false;
                };
                sample.push(address);
            }
            for (direction, total) in totals.iter_mut().enumerate() {
                *total += self.sample_cost(&sample, direction == 1) * len as u64 / size as u64;
            }
        }
        totals[1] < totals[0]
    }

    fn sample_cost(&self, sample: &[Cow<'_, BasisIndex>], reverse: bool) -> u64 {
        let mut tags = [0u8; Self::DIRECTION_SAMPLES];
        let mut groups = 1;
        let mut work = 0;
        for step in 0..self.sites.len() {
            let pos = if reverse {
                self.sites.len() - 1 - step
            } else {
                step
            };
            if groups < sample.len() {
                let mut seen = 0u128;
                for (tag, address) in tags.iter_mut().zip(sample) {
                    *tag = *tag * 4 + self.digit(address, pos) as u8;
                    seen |= 1u128 << *tag;
                }
                groups = seen.count_ones() as usize;
                if groups < sample.len() {
                    // Compress (previous group, digit) back to a small group id.
                    for tag in &mut tags[..sample.len()] {
                        *tag = (seen & ((1u128 << *tag) - 1)).count_ones() as u8;
                    }
                }
            }
            let site = &self.state.tensors()[pos];
            let macs = (site.len() / 4) as u64;
            // Native arm64 calibration: columns times a right boundary are
            // cheaper on large bonds. Other targets use arithmetic counts.
            let rate = if reverse && cfg!(target_arch = "aarch64") {
                if site.nrows() / 4 >= 16 && site.ncols() >= 16 {
                    2
                } else {
                    5
                }
            } else {
                4
            };
            work += groups as u64 * macs * rate;
        }
        work
    }

    fn visit<const REVERSE: bool>(
        &self,
        indices: &[BasisIndex],
        order: &mut [(usize, u8)],
        mut step: usize,
        mut boundary: Row,
        values: &mut [Complex64],
    ) {
        let tensors = self.state.tensors();
        let mut next = Row::zeros(0);
        while step < tensors.len() {
            let pos = if REVERSE {
                tensors.len() - step - 1
            } else {
                step
            };
            let first = self.digit(&indices[order[0].0], pos);
            if order.len() > 1
                && order[1..]
                    .iter()
                    .any(|&(i, _)| self.digit(&indices[i], pos) != first)
            {
                for (i, key) in order.iter_mut() {
                    *key = self.digit(&indices[*i], pos) as u8;
                }
                order.sort_unstable_by_key(|r| r.1);
                for group in order.chunk_by_mut(|a, b| a.1 == b.1) {
                    let mut child = Row::zeros(0);
                    contract::<REVERSE>(&tensors[pos], group[0].1.into(), &boundary, &mut child);
                    self.visit::<REVERSE>(indices, group, step + 1, child, values);
                }
                return;
            }
            contract::<REVERSE>(&tensors[pos], first, &boundary, &mut next);
            std::mem::swap(&mut boundary, &mut next);
            step += 1;
        }
        for &(i, _) in order.iter() {
            values[i] = boundary[0];
        }
    }
}

fn contract<const REVERSE: bool>(
    site: &DMatrix<Complex64>,
    digit: usize,
    boundary: &Row,
    next: &mut Row,
) {
    if !REVERSE {
        return contract_basis_row(site, digit, boundary, next);
    }
    let left = site.nrows() / 4;
    if next.len() != left {
        next.resize_horizontally_mut(left, Complex64::ZERO);
    }
    // The right boundary is a ket coefficient vector. A matrix-vector product
    // uses the original complex entries without conjugating them.
    site.rows(digit * left, left).mul_to(
        &DVectorView::from_slice(boundary.as_slice(), site.ncols()),
        &mut DVectorViewMut::from_slice(next.as_mut_slice(), left),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::paired_site::ColumnMps;

    #[test]
    fn chooses_each_shared_end_and_preserves_complex_amplitudes() {
        let bonds = [1, 2, 3, 2, 3, 2, 1];
        let columns = bonds.len() - 1;
        let sites = bonds
            .windows(2)
            .enumerate()
            .map(|(i, dims)| {
                DMatrix::from_fn(4 * dims[0], dims[1], |r, c| {
                    let x = (7 * i + 11 * r + 3 * c + 1) as f64;
                    Complex64::new(x.sin(), (x + r as f64 * c as f64).cos()) * 0.3
                })
            })
            .collect();
        let mps = PairedSiteState {
            state: ColumnMps::from_tensors(sites).unwrap(),
            sites: (0..columns).map(|i| [i, i + columns]).collect(),
            num_qubits: 2 * columns,
            basis_readout: BasisReadout::General,
        };
        let dense = mps.state.statevector();
        for suffix in [false, true] {
            // Vary the first or last two physical digits of the same complex MPS.
            let shift = if suffix { 0 } else { columns - 2 };
            let indices: Vec<_> = (0..16usize)
                .map(|i| BasisIndex::from(((i & 3) | ((i >> 2) << columns)) << shift))
                .collect();
            assert_eq!(
                mps.prefers_suffix(indices.len(), |i| Some(Cow::Borrowed(&indices[i]))),
                suffix
            );
            let mut values = vec![Complex64::ZERO; indices.len()];
            mps.contract_batch(&indices, &mut values, suffix);
            for (address, value) in indices.iter().zip(values) {
                let expected = dense[usize::try_from(address).unwrap()];
                assert!((value - expected).norm() < 1e-12 * expected.norm());
                if !suffix {
                    let scalar = mps.amplitude_wide(address).unwrap();
                    assert_eq!(
                        (value.re.to_bits(), value.im.to_bits()),
                        (scalar.re.to_bits(), scalar.im.to_bits())
                    );
                }
            }
        }
    }
}
