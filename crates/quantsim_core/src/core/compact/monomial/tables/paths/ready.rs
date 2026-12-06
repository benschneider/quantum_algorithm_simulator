//! Search sets of introduced bits. At each introduction visit all newly
//! ready tables in source order. Minimize actual products within this family
//! subject to a peak limit. See READY.md for the peak feasibility argument.
use super::MAX_FREE;
#[derive(Default, Clone, Copy)]
struct Cut {
    visited: u32,
    before: usize,
    after: usize,
}

pub(super) fn order(masks: &[usize], count: usize, limit: usize) -> Option<(usize, Vec<usize>)> {
    if !(2..=32).contains(&masks.len())
        || !(4..=1 << MAX_FREE).contains(&count)
        || masks
            .iter()
            .any(|&m| m == 0 || m >= count || (1 << m.count_ones()) > limit)
    {
        return None;
    }
    debug_assert!(count.is_power_of_two());
    let mut cuts = vec![Cut::default(); count];
    for (bits, cut) in cuts.iter_mut().enumerate() {
        for (i, &m) in masks.iter().enumerate() {
            if m & !bits == 0 {
                cut.visited |= 1 << i;
                cut.before |= m;
            } else {
                cut.after |= m;
            }
        }
    }
    let mut best = vec![(usize::MAX, 0); count];
    best[0] = (0, 0);
    for end in 1..count {
        let mut bits = end;
        while bits != 0 {
            let start = end ^ (1 << bits.trailing_zeros());
            bits &= bits - 1;
            let mut work = best[start].0;
            if work >= best[end].0 {
                continue;
            }
            let batch = cuts[end].visited ^ cuts[start].visited;
            let mut later = [0; 32];
            let mut future = cuts[end].after;
            let mut left = batch;
            while left != 0 {
                let i = 31 - left.leading_zeros() as usize;
                left ^= 1 << i;
                future |= masks[i];
                later[i] = future;
            }
            let mut past = cuts[start].before;
            let mut left = batch;
            while left != 0 {
                let i = left.trailing_zeros() as usize;
                left &= left - 1;
                past |= masks[i];
                let products = 1 << (past & later[i]).count_ones();
                if products > limit {
                    work = usize::MAX;
                    break;
                }
                work += products;
            }
            if work < best[end].0 {
                best[end] = (work, start);
            }
        }
    }
    let mut end = count - 1;
    let work = best[end].0;
    if work == usize::MAX {
        return None;
    }
    let mut order = Vec::with_capacity(masks.len());
    while end != 0 {
        let start = best[end].1;
        let mut left = cuts[end].visited ^ cuts[start].visited;
        while left != 0 {
            let i = 31 - left.leading_zeros() as usize;
            left ^= 1 << i;
            order.push(i);
        }
        end = start;
    }
    order.reverse();
    Some((work, order))
}

#[cfg(test)]
mod tests {
    use super::*;
    // Independent oracle over subsets of TABLES. It permits any next
    // table, including ones whose variables have already been introduced.
    fn minimum_peak(masks: &[usize]) -> usize {
        let all = (1 << masks.len()) - 1;
        let mut union = vec![0usize; all + 1];
        let mut peak = vec![usize::MAX; all + 1];
        peak[0] = 0;
        for s in 1usize..=all {
            union[s] = union[s & (s - 1)] | masks[s.trailing_zeros() as usize];
        }
        for s in 0..all {
            for (i, &m) in masks.iter().enumerate() {
                if s & (1 << i) == 0 {
                    let step = 1 << (m | (union[s] & union[all ^ s])).count_ones();
                    let j = s | (1 << i);
                    peak[j] = peak[j].min(peak[s].max(step));
                }
            }
        }
        peak[all]
    }
    fn verify(masks: &[usize], peak: usize) {
        let (work, seq) = order(masks, 64, peak).unwrap();
        assert!(order(masks, 64, peak - 1).is_none());
        let mut sorted = seq.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..masks.len()).collect::<Vec<_>>());
        let mut costs = vec![1; seq.len()];
        for b in 0..6 {
            let incident = |i: &usize| masks[*i] & (1 << b) != 0;
            if let Some(lo) = seq.iter().position(incident) {
                let hi = seq.iter().rposition(incident).unwrap();
                for v in &mut costs[lo..=hi] {
                    *v *= 2;
                }
            }
        }
        assert_eq!(costs.iter().max(), Some(&peak));
        assert_eq!(costs.iter().sum::<usize>(), work);
    }
    #[test]
    fn peak_matches_all_table_orders() {
        let mut r = 19u32;
        for n in 0..512 {
            let mut masks = Vec::new();
            for _ in 0..(2 + n % 8) {
                r = r.wrapping_mul(1664525).wrapping_add(1013904223);
                let m = if n % 3 == 0 {
                    1 + (r >> 16) as usize % 63
                } else {
                    (1 << ((r >> 16) % 6)) | (1 << ((r >> 24) % 6))
                };
                masks.push(m);
            }
            verify(&masks, minimum_peak(&masks));
        }
    }
    #[test]
    fn table_bitmap_limits() {
        verify(&[3; 32], 4);
        assert!(order(&[3; 33], 64, 4).is_none());
        assert!(order(&[3], 64, 4).is_none());
        assert!(order(&[0, 3], 64, 4).is_none());
    }
}
