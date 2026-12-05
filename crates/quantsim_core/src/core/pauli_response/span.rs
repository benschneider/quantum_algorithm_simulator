//! Shorten the intervals over which binary choices affect rotation
//! factors. The three forms per rotation determine selection,
//! anticommutation and the sign from normal ordering. Gaussian row
//! operations change coordinates in the solution space, without
//! changing its affine offset or any of its assignments.
use super::{Bits, Frame};
use std::collections::BTreeMap;

pub(super) fn shorten(f: &Frame, basis: &[Bits], zx: &[Bits]) -> Vec<Bits> {
    // Place factors with the same selection functional together, in
    // order of first appearance. This is a factor order after propagation,
    // never a permutation of the physical gates.
    let mut ids = BTreeMap::new();
    let mut groups: Vec<Vec<Bits>> = vec![];
    let mut prior = Bits::unit(0);
    for (k, &anti) in f.anti.iter().enumerate() {
        let j = k + 1;
        let mut signature = Bits::default();
        for (i, b) in basis.iter().enumerate() {
            if b.has(j) {
                signature.set(i);
            }
        }
        let id = *ids.entry(signature).or_insert_with(|| {
            groups.push(vec![]);
            groups.len() - 1
        });
        groups[id].extend([Bits::unit(j), anti, zx[j].and(prior)]);
        prior.set(j);
    }
    let forms: Vec<_> = groups.into_iter().flatten().collect();
    reduce(&forms, basis)
}

pub(super) fn reduce(forms: &[Bits], basis: &[Bits]) -> Vec<Bits> {
    // Give each basis vector a distinct first nonzero coordinate in the
    // code of emitted form values. Selection forms ensure full rank.
    let mut b = basis.to_vec();
    let mut start = 0;
    for row in forms {
        if let Some(k) = (start..b.len()).find(|&i| row.dot(b[i])) {
            b.swap(k, start);
            let pivot = b[start];
            start += 1;
            for other in &mut b[start..] {
                if row.dot(*other) {
                    other.xor(pivot);
                }
            }
        }
    }
    debug_assert_eq!(start, b.len());
    // For a repeated end, the latest start can shorten all earlier
    // vectors without changing their starts. The resulting spans have
    // distinct starts and ends. Eliminate in increasing end order.
    let mut ends = vec![None; forms.len()];
    for mut v in b.into_iter().rev() {
        for (i, row) in forms.iter().enumerate().rev() {
            if row.dot(v) {
                if let Some(pivot) = ends[i] {
                    v.xor(pivot);
                } else {
                    ends[i] = Some(v);
                    break;
                }
            }
        }
    }
    let result: Vec<_> = ends.into_iter().flatten().collect();
    debug_assert_eq!(result.len(), basis.len());
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn span_count_matches_distinct_projection_counts_at_every_cut() {
        use std::collections::BTreeSet;
        let basis = [1, 63, 64, 129, 255, 511].map(Bits::unit);
        let mut rng = 311u64;
        for _ in 0..32 {
            let mut forms = basis.to_vec();
            for _ in 0..14 {
                rng ^= rng << 13;
                rng ^= rng >> 7;
                rng ^= rng << 17;
                let mut v = Bits::default();
                for (i, &b) in basis.iter().enumerate() {
                    if (rng >> i) & 1 != 0 {
                        v.xor(b);
                    }
                }
                forms.insert((rng >> 8) as usize % (forms.len() + 1), v);
            }
            let emit = |v: &Bits| {
                forms
                    .iter()
                    .enumerate()
                    .fold(0u32, |acc, (j, f)| acc | (u32::from(f.dot(*v)) << j))
            };
            let all = |b: &[Bits]| {
                let mut words = BTreeSet::from([0u32]);
                for x in b {
                    let y = emit(x);
                    words.extend(words.iter().map(|w| w ^ y).collect::<Vec<_>>());
                }
                words
            };
            let words = all(&basis);
            let short = reduce(&forms, &basis);
            assert_eq!(words, all(&short));
            for cut in 0..=forms.len() {
                let mask = (1 << cut) - 1;
                let past = words.iter().map(|w| w & mask).collect::<BTreeSet<_>>();
                let future = words.iter().map(|w| w & !mask).collect::<BTreeSet<_>>();
                let live = short
                    .iter()
                    .map(emit)
                    .filter(|w| w & mask != 0 && w & !mask != 0)
                    .count();
                assert_eq!(words.len() << live, past.len() * future.len());
                // Two prefixes are equivalent for the linear constraints
                // exactly when they admit the same set of continuations.
                let mut continuations = BTreeMap::<_, BTreeSet<_>>::new();
                for &w in &words {
                    continuations.entry(w & mask).or_default().insert(w & !mask);
                }
                let classes: BTreeSet<_> = continuations.values().collect();
                assert_eq!(classes.len(), 1 << live);
            }
        }
    }
}
