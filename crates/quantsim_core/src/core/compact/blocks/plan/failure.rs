//! One structurally unsuccessful search per calling thread.
//! This broader key is valid only if no order reached cost scoring.
use super::{memo::Layout, Leaf};
use std::cell::RefCell;

struct Failed {
    layout: Layout,
    batch_bits: u32,
    attempts: usize,
}

thread_local! {
    static LAST: RefCell<Option<Failed>> = const { RefCell::new(None) };
}

impl Failed {
    fn matches(&self, leaves: &[Leaf], batch_bits: u32, attempts: usize) -> bool {
        self.batch_bits == batch_bits && self.attempts >= attempts && self.layout.matches(leaves)
    }
}

pub(super) fn known(leaves: &[Leaf], batch_bits: u32, attempts: usize) -> bool {
    LAST.try_with(|slot| {
        slot.borrow()
            .as_ref()
            .is_some_and(|f| f.matches(leaves, batch_bits, attempts))
    })
    .unwrap_or(false)
}

// Only after network validation. There are at most 1024 masks, 1024
// lengths and 4096 axis occurrences, all indices fit in u16.
pub(super) fn remember(leaves: &[Leaf], batch_bits: u32, attempts: usize) {
    let failed = Failed {
        layout: Layout::new(leaves),
        batch_bits,
        attempts,
    };
    let _ = LAST.try_with(|slot| slot.replace(Some(failed)));
}

#[cfg(test)]
mod tests {
    use super::super::select;
    use super::*;
    fn leaf(mask: u128, axes: Vec<usize>) -> Leaf {
        Leaf {
            mask,
            axes,
            values: Vec::new(),
        }
    }
    #[test]
    fn only_structural_failures_are_reused_with_a_covered_attempt_budget() {
        LAST.with(|s| s.replace(None));
        // K13 has degree 12 at every vertex. Any first merge has rank 22.
        let mut leaves: Vec<_> = (0..13).map(|i| leaf(1 << i, vec![])).collect();
        let mut edge = 0;
        for i in 0..13 {
            for j in 0..i {
                leaves[i].axes.push(edge);
                leaves[j].axes.push(edge);
                edge += 1;
            }
        }
        #[cfg(not(target_arch = "wasm32"))]
        {
            use super::super::probe_projected;
            // A refused contraction incurs the setup and only the trials
            // launched. Each of these 13-leaf orders costs 13,000 units.
            for (reserve, expected) in [
                (None, 76_000.),
                (Some(195_000.), 37_000.),
                (Some(240_000.), 24_000.),
            ] {
                assert_eq!(
                    probe_projected(&leaves, 6e6, 24_000., reserve, false).err(),
                    Some(expected)
                );
            }
            assert_eq!(
                probe_projected(&leaves, 6e6, 24_000., None, true).err(),
                Some(76_000.)
            );
            assert_eq!(
                probe_projected(&leaves, 6e6, 24_000., None, true).err(),
                Some(24_000.)
            );
        }
        assert!(select(&leaves, &[1, 2, 3], 1e6).is_none());
        assert!(known(&leaves, 2, 12));
        // Reusing a structural failure is free, but an earlier projection
        // in this lookup still counts against subsequent search allowances.
        use super::super::{search_priced, Decline, Pass};
        assert!(matches!(
            search_priced(&leaves, &[1, 2, 3], 1e6, Pass::Original { spent_ns: 500. }),
            Err(Decline::NoOrder { spent_ns: 500. })
        ));
        assert!(!known(&leaves, 2, 13));
        assert!(!known(&leaves, 1, 12));
        assert!(select(&leaves, &[5, 5, 7, 8], f64::MAX).is_none());
        assert!(known(&leaves, 2, 96));
        leaves[0].values.push(num_complex::Complex64::ONE);
        assert!(known(&leaves, 2, 96));
        leaves[0].axes.swap(0, 1);
        assert!(!known(&leaves, 2, 12));
        leaves[0].axes.swap(0, 1);
        leaves[0].mask ^= 1 << 127;
        assert!(!known(&leaves, 2, 12));

        let leaves = [leaf(1, vec![0]), leaf(2, vec![0])];
        assert!(select(&leaves, &[1, 2, 3], 1.).is_none());
        assert!(!known(&leaves, 2, 12));
        assert!(select(&leaves, &[1, 2, 3], 1e6).is_some());
    }
}
