//! Numeric reuse across changes to physical output rows on a fixed network.
use super::{Cache, Complex64, Contraction, Evaluator, HashMap, Leaf, Merge, Rc};

pub(in crate::core::compact::blocks) struct RowTree {
    merges: Vec<Merge>,
    kernels: Vec<Contraction>,
    cache: Vec<HashMap<u128, Rc<Vec<Complex64>>>>,
    key_limits: Vec<usize>,
    macs_per_address: usize,
}

impl RowTree {
    pub(in crate::core::compact::blocks) const CACHE_BYTES: usize = 1 << 20;

    pub(in crate::core::compact::blocks) fn new(leaves: &[Leaf], order: &[Merge]) -> Self {
        let mut merges = order.to_vec();
        let share = Self::CACHE_BYTES / merges.len().max(1);
        let key_limits = merges
            .iter_mut()
            .map(|m| {
                // Each address contributes one row per subtree. Allow for the
                // hash entry, Rc, and Vec in addition to its complex payload.
                let bytes = (size_of::<Complex64>() << m.axes.len()) + 128;
                let limit = (share / bytes).min(1 << m.mask.count_ones().min(6));
                m.cache = if limit > 0 {
                    Cache::AllKeys
                } else {
                    Cache::None
                };
                limit
            })
            .collect();
        let kernels = Evaluator::contractions(leaves, &merges);
        let macs_per_address = kernels.iter().fold(0usize, |sum, op| {
            sum.saturating_add(
                op.left
                    .rows
                    .saturating_mul(op.left.cols)
                    .saturating_mul(op.right.cols),
            )
        });
        Self {
            cache: (0..merges.len()).map(|_| HashMap::new()).collect(),
            kernels,
            merges,
            key_limits,
            macs_per_address,
        }
    }

    pub(in crate::core::compact::blocks) fn batch(
        &mut self,
        leaves: &[Leaf],
        addresses: &[u128],
        changed: u128,
    ) -> Option<Vec<Complex64>> {
        // A later batch can contain more keys than the planning batch.
        // Bound scalar work even if every cache lookup misses.
        if self.macs_per_address.saturating_mul(addresses.len()) > 2_000_000 {
            return None;
        }
        for (merge, entries) in self.merges.iter().zip(&mut self.cache) {
            if merge.mask & changed != 0 {
                entries.clear();
            }
        }
        let mut evaluator = Evaluator {
            leaves,
            merges: &self.merges,
            workers: 1,
            contractions: std::mem::take(&mut self.kernels),
            cache: std::mem::take(&mut self.cache),
            key_limits: Some(&self.key_limits),
            #[cfg(test)]
            computed: vec![0; self.merges.len()],
        };
        let values = evaluator.batch(addresses);
        self.kernels = evaluator.contractions;
        self.cache = evaluator.cache;
        Some(values)
    }
}
