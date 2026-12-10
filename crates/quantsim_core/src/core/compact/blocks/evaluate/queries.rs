//! Evaluate independent projected address groups while sharing retained tensors.
use super::super::plan::{CACHE_BYTES, MAX_LIVE_BYTES};
use super::{Cache, Contraction, Leaf, Merge};
use num_complex::Complex64;
use rayon::prelude::*;
use std::{borrow::Cow, collections::HashMap, sync::OnceLock};

type Slot = OnceLock<Vec<Complex64>>;

struct Batch<'a> {
    leaves: &'a [Leaf],
    merges: &'a [Merge],
    contractions: &'a [Contraction],
    shared: Vec<HashMap<u128, Slot>>,
    kernel_workers: usize,
}

impl Batch<'_> {
    fn visit<'a>(&'a self, index: usize, address: u128, current: &'a Slot) -> Cow<'a, [Complex64]> {
        if let Some(leaf) = self.leaves.get(index) {
            return Cow::Borrowed(leaf.row(address));
        }
        let step = index - self.leaves.len();
        let merge = &self.merges[step];
        let compute = || {
            let left = self.visit(merge.left, address, current);
            let right = self.visit(merge.right, address, current);
            self.contractions[step].apply(&left, &right, self.kernel_workers)
        };
        // Dependencies point strictly down the tree. Initializers never park a
        // Rayon job to fork more work, so competing keys can wait safely.
        let slot = match merge.cache {
            Cache::AllKeys => &self.shared[step][&(address & merge.mask)],
            Cache::CurrentKey => current,
            Cache::None => return Cow::Owned(compute()),
        };
        Cow::Borrowed(
            slot.get_or_init(|| {
                self.contractions[step].cache_order(compute(), self.kernel_workers)
            }),
        )
    }
}

pub(super) fn batch(
    leaves: &[Leaf],
    merges: &[Merge],
    contractions: &[Contraction],
    addresses: &[u128],
    tree_peak: usize,
    workers: usize,
) -> Option<Vec<Complex64>> {
    let stream = merges.iter().find(|m| m.cache == Cache::CurrentKey);
    let stream_bytes = stream.map_or(0, |m| size_of::<Complex64>() << m.axes.len());
    // Reserve the planner's entire shared cache first, then allow one live
    // traversal and one streamed tensor per simultaneously executing lane.
    let lanes = workers.min((MAX_LIVE_BYTES - CACHE_BYTES) / (tree_peak + stream_bytes));
    batch_groups(leaves, merges, contractions, addresses, lanes, 1)
}

pub(super) fn batch_groups(
    leaves: &[Leaf],
    merges: &[Merge],
    contractions: &[Contraction],
    addresses: &[u128],
    lanes: usize,
    kernel_workers: usize,
) -> Option<Vec<Complex64>> {
    // A shared AllKeys slot may block another Rayon job. Nested parallel
    // kernels are safe only for independent groups with private caches.
    debug_assert!(kernel_workers == 1 || merges.iter().all(|m| m.cache != Cache::AllKeys));
    let stream = merges.iter().find(|m| m.cache == Cache::CurrentKey);
    if lanes < 2 || addresses.len() < 2 {
        return None;
    }
    let mut requests: Vec<_> = addresses
        .iter()
        .copied()
        .enumerate()
        .map(|(i, a)| (i, a, Complex64::ZERO))
        .collect();
    let mask = stream.map_or(u128::MAX, |m| m.mask);
    requests.sort_unstable_by_key(|&(_, a, _)| a & mask);
    let mut groups: Vec<_> = requests
        .chunk_by_mut(|a, b| a.1 & mask == b.1 & mask)
        .collect();
    if groups.len() < 2 {
        return None;
    }
    let shared = merges
        .iter()
        .map(|m| {
            let mut slots = HashMap::new();
            if m.cache == Cache::AllKeys {
                for address in addresses {
                    slots.entry(address & m.mask).or_default();
                }
            }
            slots
        })
        .collect();
    let batch = Batch {
        leaves,
        merges,
        contractions,
        shared,
        kernel_workers,
    };
    let root = leaves.len() + merges.len() - 1;
    let grain = groups.len().div_ceil(lanes);
    groups.par_chunks_mut(grain).for_each(|chunk| {
        for group in chunk {
            let current = Slot::new();
            for (_, address, result) in group.iter_mut() {
                *result = batch.visit(root, *address, &current)[0];
            }
        }
    });
    let mut result = vec![Complex64::ZERO; addresses.len()];
    for (i, _, z) in requests {
        result[i] = z;
    }
    Some(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::compact::blocks::evaluate::Evaluator;

    #[test]
    fn shared_and_streamed_keys_preserve_order_with_duplicates_and_limit_scratch() {
        let leaves: Vec<_> = [1, 2, 4, 8]
            .into_iter()
            .map(|mask| Leaf {
                axes: vec![],
                mask,
                values: vec![Complex64::I, Complex64::new(mask as f64, 1.0)],
            })
            .collect();
        let merge = |left, right, mask, cache| Merge {
            left,
            right,
            axes: vec![],
            mask,
            cache,
        };
        let merges = [
            merge(0, 1, 3, Cache::AllKeys),
            merge(2, 3, 12, Cache::CurrentKey),
            merge(4, 5, 15, Cache::None),
        ];
        let addresses = [13, 3, 4, 1, 13, 9, 5, 13, 0, 4];
        let ops = Evaluator::contractions(&leaves, &merges);
        let expected = Evaluator::new(
            &leaves,
            &merges,
            Evaluator::contractions(&leaves, &merges),
            1,
        )
        .batch(&addresses);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        assert_eq!(
            pool.install(|| batch(&leaves, &merges, &ops, &addresses, 128, 4)),
            Some(expected)
        );
        assert!(batch(&leaves, &merges, &ops, &[4, 5, 4], 128, 4).is_none());
        assert!(batch(&leaves, &merges, &ops, &addresses, MAX_LIVE_BYTES / 2, 4).is_none());
    }
}
