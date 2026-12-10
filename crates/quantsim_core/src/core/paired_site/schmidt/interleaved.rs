//! Remove isometries on either side of a physical bipartition while sweeping
//! the chain. The remaining coefficient tensor has two physical basis indices
//! and one open MPS bond. QR keeps every direction allowed by the dimensions.
use super::PairedSiteState;
use crate::core::schmidt::MAX_SCHMIDT_QUBITS;
use nalgebra::{DMatrix, Dyn};
use num_complex::Complex64;

// Match the largest coefficient matrix in the dense Inspector. Charge QR and
// matrix products in complex arithmetic units, including the final small SVD.
const MAX_ENTRIES: usize = 1 << MAX_SCHMIDT_QUBITS;
const MAX_WORK: u64 = 4 * (1 << (3 * MAX_SCHMIDT_QUBITS / 2));

#[derive(Clone, Copy)]
struct Site {
    // Mask of the two physical legs on each side. Padding belongs to neither.
    left: usize,
    right: usize,
    incoming: usize,
    outgoing: usize,
}

impl Site {
    fn expanded(self, l: usize, r: usize) -> (usize, usize) {
        (l << self.left.count_ones(), r << self.right.count_ones())
    }
}

// Return compact physical digits in increasing leg order.
fn digit(p: usize, mask: usize) -> usize {
    if mask == 2 {
        p >> 1
    } else {
        p & mask
    }
}

fn site_layout(
    state: &PairedSiteState,
    i: usize,
    reverse: bool,
    left: &impl Fn(usize) -> bool,
) -> Site {
    let mut masks = [0, 0];
    for (leg, &wire) in state.sites[i].iter().enumerate() {
        if wire < state.num_qubits {
            masks[usize::from(!left(wire))] |= 1 << leg;
        }
    }
    let tensor = &state.state.tensors()[i];
    let (a, b) = (tensor.nrows() / 4, tensor.ncols());
    let (incoming, outgoing) = if reverse { (b, a) } else { (a, b) };
    Site {
        left: masks[0],
        right: masks[1],
        incoming,
        outgoing,
    }
}

fn price(state: &PairedSiteState, reverse: bool, left: &impl Fn(usize) -> bool) -> Option<u64> {
    let (mut left_dim, mut right_dim) = (1usize, 1usize);
    let mut work = 0u64;
    for step in 0..state.sites.len() {
        let i = if reverse {
            state.sites.len() - 1 - step
        } else {
            step
        };
        let site = site_layout(state, i, reverse, left);
        (left_dim, right_dim) = site.expanded(left_dim, right_dim);
        let entries = left_dim
            .saturating_mul(right_dim)
            .saturating_mul(site.outgoing);
        if entries > MAX_ENTRIES
            || (reverse && site.incoming.saturating_mul(site.outgoing) > MAX_ENTRIES)
        {
            return None;
        }
        work += entries as u64 * site.incoming as u64;
        // Only one of the two unfoldings can be tall.
        let (big, small) = if left_dim > right_dim {
            (&mut left_dim, right_dim)
        } else {
            (&mut right_dim, left_dim)
        };
        let cols = small * site.outgoing;
        if *big > cols {
            work += 2 * entries as u64 * cols as u64;
            *big = cols;
        }
        if work > MAX_WORK {
            return None;
        }
    }
    work += 4 * left_dim.min(right_dim) as u64 * (left_dim * right_dim) as u64;
    (work <= MAX_WORK).then_some(work)
}

pub(super) fn cut_matrix(
    state: &PairedSiteState,
    left: impl Fn(usize) -> bool,
) -> Option<DMatrix<Complex64>> {
    let reverse = match (price(state, false, &left), price(state, true, &left)) {
        (None, None) => return None,
        (Some(a), Some(b)) => b < a,
        (None, Some(_)) => true,
        _ => false,
    };
    let (mut left_dim, mut right_dim) = (1, 1);
    let mut current = DMatrix::from_element(1, 1, Complex64::ONE);
    for step in 0..state.sites.len() {
        let i = if reverse {
            state.sites.len() - 1 - step
        } else {
            step
        };
        let site = site_layout(state, i, reverse, &left);
        let tensor = &state.state.tensors()[i];
        let (expanded_left, expanded_right) = site.expanded(left_dim, right_dim);
        // Place the side that will be compressed in the fastest-changing
        // index so the tall QR can borrow its matrix layout directly.
        let compress_right = expanded_right > expanded_left * site.outgoing;
        let mut next = DMatrix::zeros(expanded_left * expanded_right, site.outgoing);
        for p in 0..4 {
            if p & !(site.left | site.right) != 0 {
                continue;
            }
            let physical = tensor.rows(p * (tensor.nrows() / 4), tensor.nrows() / 4);
            let block = if reverse {
                &current * physical.transpose()
            } else {
                &current * physical
            };
            let left_offset = left_dim * digit(p, site.left);
            let right_offset = right_dim * digit(p, site.right);
            for col in 0..site.outgoing {
                for y in 0..right_dim {
                    for x in 0..left_dim {
                        let dest = if compress_right {
                            right_offset + y + expanded_right * (left_offset + x)
                        } else {
                            left_offset + x + expanded_left * (right_offset + y)
                        };
                        next[(dest, col)] = block[(x + left_dim * y, col)];
                    }
                }
            }
        }
        (left_dim, right_dim) = (expanded_left, expanded_right);
        if left_dim > right_dim * site.outgoing {
            left_dim = right_dim * site.outgoing;
            current = next
                .reshape_generic(Dyn(expanded_left), Dyn(left_dim))
                .qr()
                .unpack_r()
                .reshape_generic(Dyn(left_dim * right_dim), Dyn(site.outgoing));
        } else if compress_right {
            right_dim = left_dim * site.outgoing;
            let reduced = next
                .reshape_generic(Dyn(expanded_right), Dyn(right_dim))
                .qr()
                .unpack_r();
            current = DMatrix::from_fn(left_dim * right_dim, site.outgoing, |row, col| {
                reduced[(row / left_dim, row % left_dim + left_dim * col)]
            });
        } else {
            current = next;
        }
    }
    Some(current.reshape_generic(Dyn(left_dim), Dyn(right_dim)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::paired_site::{BasisReadout, ColumnMps};

    #[test]
    fn sweeps_from_the_end_that_fits_the_work_budget() {
        // Seven split Bell pairs adjacent to a long stretch of spectators.
        // Processing the split pairs first would carry 128 modes through each spectator.
        for reverse_layout in [false, true] {
            let pairs = 64;
            let mut sites: Vec<_> = (0..pairs).map(|q| [2 * q, 2 * q + 1]).collect();
            if reverse_layout {
                sites.reverse();
            }
            let bell = DMatrix::from_column_slice(
                4,
                1,
                &[
                    std::f64::consts::FRAC_1_SQRT_2,
                    0.,
                    0.,
                    std::f64::consts::FRAC_1_SQRT_2,
                ]
                .map(Complex64::from),
            );
            let state = PairedSiteState {
                state: ColumnMps::from_tensors(vec![bell; pairs]).unwrap(),
                num_qubits: 2 * pairs,
                sites,
                basis_readout: BasisReadout::General,
            };
            let wires = [0, 2, 4, 6, 8, 10, 12];
            let selected = |q| wires.contains(&q);
            assert!(price(&state, reverse_layout, &selected).is_none());
            assert!(price(&state, !reverse_layout, &selected).is_some());
            let readout = state.subsystem_schmidt(&wires).unwrap().unwrap();
            assert_eq!(readout.rank, 128);
            assert!((readout.entropy_bits - 7.).abs() < 1e-12);
        }
    }
}
