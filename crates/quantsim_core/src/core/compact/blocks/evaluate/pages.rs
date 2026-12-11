//! Price one complete address page and reuse its unaffected tensors on later pages.
use super::super::{network, plan, sliced, Circuit, MAX_QUERIES};
use super::Evaluator;
use num_complex::Complex64;

// Bound the number of projected keys the planner prices for each subtree.
const PAGE_BITS: u32 = 9;
const PAGE_SIZE: usize = 1 << PAGE_BITS;

pub(in crate::core::compact) fn try_pages(
    circuit: &Circuit,
    depth: usize,
    words: impl ExactSizeIterator<Item = u128> + Clone,
) -> Option<Vec<Complex64>> {
    let count = words.len();
    let groups_bytes = count
        .checked_mul(size_of::<(u128, usize)>())?
        .checked_add(PAGE_SIZE * (size_of::<u128>() + size_of::<Complex64>()))?;
    if count <= MAX_QUERIES || groups_bytes >= plan::MAX_LIVE_BYTES - plan::CACHE_BYTES {
        return None;
    }
    let origin = words.clone().next()?;
    let mut varying = 0;
    let mut inner = 0;
    let max_varying_bits = (2 * count).ilog2();
    for (i, word) in words.clone().enumerate() {
        varying |= word ^ origin;
        if varying.count_ones() > max_varying_bits {
            return None;
        }
        if i + 1 == PAGE_SIZE {
            inner = varying;
        }
    }
    // Restrict this route to a compact region of output space. Pricing
    // complete pages then overestimates work by at most a small factor for
    // workloads that cover most of that region.
    let budget = (1.15 * crate::core::grouped::estimated_factor_visits(circuit, depth))
        .min(sliced::MAX_RETRY_WORK);
    let reduced = sliced::fixed_batch(
        &network::compile(circuit, depth)?,
        &[origin, origin ^ varying],
    );
    if let Some(reduced) = reduced {
        if let Some(values) = cached(
            reduced,
            words.clone(),
            origin,
            varying,
            inner,
            budget,
            groups_bytes,
        ) {
            return Some(values);
        }
    }
    // A single tensor with open output axes can still fit after cached scalar
    // contractions exceed their work or memory allowance.
    let addresses: Vec<_> = words.collect();
    sliced::try_region(
        network::compile(circuit, depth)?,
        &addresses,
        varying,
        budget,
    )
}

fn cached(
    leaves: Vec<super::super::Leaf>,
    words: impl ExactSizeIterator<Item = u128>,
    origin: u128,
    varying: u128,
    mut inner: u128,
    budget: f64,
    groups_bytes: usize,
) -> Option<Vec<Complex64>> {
    let count = words.len();
    let region = 1usize << varying.count_ones();
    if inner.count_ones() > PAGE_BITS {
        inner = 0;
    }
    let mut rest = varying & !inner;
    while rest != 0 && inner.count_ones() < PAGE_BITS {
        inner |= rest & rest.wrapping_neg();
        rest &= rest - 1;
    }
    let pages = region >> inner.count_ones();
    let budget = budget / pages as f64;
    let mut representative = vec![origin & !inner];
    let mut bits = inner;
    while bits != 0 {
        let bit = bits & bits.wrapping_neg();
        let n = representative.len();
        for i in 0..n {
            representative.push(representative[i] | bit);
        }
        bits &= bits - 1;
    }
    let (merges, peak) = plan::search(
        &leaves,
        &representative,
        budget,
        plan::Pass::Original { spent_ns: 0. },
    )
    .ok()?;
    if peak
        .saturating_add(plan::CACHE_BYTES)
        .saturating_add(groups_bytes)
        > plan::MAX_LIVE_BYTES
    {
        return None;
    }
    #[cfg(target_arch = "wasm32")]
    let workers = 1;
    #[cfg(not(target_arch = "wasm32"))]
    let workers = rayon::current_num_threads();
    let mut evaluator = Evaluator::new(
        &leaves,
        &merges,
        Evaluator::contractions(&leaves, &merges),
        workers,
    );
    let mut requests: Vec<_> = words.zip(0..count).collect();
    requests.sort_unstable_by_key(|&(word, _)| (word & !inner, word & inner));
    let mut output = vec![Complex64::ZERO; count];
    let mut previous = origin;
    let mut page = representative;
    let mut values = Vec::with_capacity(page.len());
    for group in requests.chunk_by(|a, b| (a.0 ^ b.0) & !inner == 0) {
        let changed = (group[0].0 ^ previous) & !inner;
        for (merge, cache) in merges.iter().zip(&mut evaluator.cache) {
            if changed & merge.mask != 0 {
                cache.clear();
            }
        }
        previous = group[0].0;
        // Across outer-bit changes an unaffected cache sees at most the
        // full representative page's keys, even for disjoint partial pages.
        page.clear();
        page.extend(
            group
                .chunk_by(|a, b| a.0 == b.0)
                .map(|duplicates| duplicates[0].0),
        );
        values.resize(page.len(), Complex64::ZERO);
        evaluator.visit_batch::<false>(&page, |i, row| values[i] = row[0]);
        for (duplicates, &value) in group.chunk_by(|a, b| a.0 == b.0).zip(&values) {
            for &(_, index) in duplicates {
                output[index] = value;
            }
        }
    }
    Some(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{circuits::load_template, core::compact::AmplitudeBatchMethod, BasisIndex};
    use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};

    #[test]
    fn public_lookup_preserves_partial_pages_duplicates_and_order() {
        let c = load_template("sycamore_sampling_53").unwrap();
        let axes = [0, 1, 2, 4, 5, 6, 11, 13, 20, 22, 28, 39, 52];
        let mut words: Vec<_> = (0..5051)
            .map(|i| {
                axes.iter().enumerate().fold(1u128 << 19, |word, (j, q)| {
                    word | ((((i >> j) & 1) as u128) << q)
                })
            })
            .collect();
        words.extend_from_within(375..613);
        let reference: Vec<_> = words
            .chunks(PAGE_SIZE)
            .flat_map(|page| {
                let addresses: Vec<_> = page.iter().copied().map(BasisIndex::from).collect();
                c.amplitudes_prefix(17, &addresses)
                    .unwrap()
                    .amplitudes()
                    .to_vec()
            })
            .collect();
        let mut indices: Vec<_> = (0..words.len()).collect();
        indices.shuffle(&mut StdRng::seed_from_u64(713));
        let shuffled: Vec<_> = indices
            .iter()
            .map(|&i| BasisIndex::from(words[i]))
            .collect();
        let result = c.amplitudes_prefix(17, &shuffled).unwrap();
        assert_eq!(result.method(), AmplitudeBatchMethod::Blocks);
        assert_eq!(result.amplitudes().len(), shuffled.len());
        for (&i, value) in indices.iter().zip(result.amplitudes()) {
            assert!((value - reference[i]).norm() < 1e-20 + 1e-11 * reference[i].norm());
        }
    }

    #[test]
    fn open_region_gathers_partial_and_repeated_outputs() {
        use super::super::super::Leaf;
        let varying = (1 << 13) - 1;
        let leaves = (0..13)
            .map(|q| Leaf {
                axes: vec![],
                mask: 1 << q,
                values: vec![Complex64::ONE, Complex64::i()],
            })
            .collect();
        let words: Vec<_> = (0..5083u128)
            .map(|i| (i * 17) & varying)
            .chain([17, 17])
            .collect();
        let values = sliced::try_region(leaves, &words, varying, sliced::MAX_RETRY_WORK).unwrap();
        for (&word, value) in words.iter().zip(values) {
            assert!((value - Complex64::i().powu(word.count_ones())).norm() < 1e-12);
        }
    }

    #[test]
    fn sparse_unrelated_addresses_decline_before_contraction() {
        let c = Circuit::new(100);
        let count = MAX_QUERIES + 1;
        assert!(try_pages(&c, 0, (0..count).map(|i| 1u128 << (i % 100))).is_none());
    }
}
