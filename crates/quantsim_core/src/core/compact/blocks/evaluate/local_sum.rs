//! Experimental one-worker evaluation with a cut summed where its endpoints meet.
use super::*;

pub(in super::super) fn contract(leaves: &[Leaf], merges: &[Merge], closed: &[u32]) -> Complex64 {
    with_cache(leaves, merges, closed, None)
}

pub(in super::super) fn with_cache(
    leaves: &[Leaf],
    merges: &[Merge],
    closed: &[u32],
    retained: Option<(usize, u32)>,
) -> Complex64 {
    let ops = Evaluator::raw_contractions(leaves, merges);
    let root = leaves.len() + merges.len() - 1;
    let cache = retained.map(|(id, mask)| {
        let axes = merges[id - leaves.len()].axes.clone();
        let mut values = Vec::with_capacity(1usize << (axes.len() + mask.count_ones() as usize));
        let mut key = 0;
        loop {
            values.extend_from_slice(&visit(leaves, merges, closed, &ops, id, key, None));
            key = key.wrapping_sub(mask) & mask;
            if key == 0 {
                break;
            }
        }
        (
            id,
            Leaf {
                axes,
                mask: mask.into(),
                values,
            },
        )
    });
    visit(leaves, merges, closed, &ops, root, 0, cache.as_ref())[0]
}

fn visit<'a>(
    leaves: &'a [Leaf],
    merges: &[Merge],
    closed: &[u32],
    ops: &[Contraction],
    id: usize,
    key: u32,
    cache: Option<&'a (usize, Leaf)>,
) -> Cow<'a, [Complex64]> {
    if let Some((cached_id, leaf)) = cache {
        if *cached_id == id {
            return Cow::Borrowed(leaf.row(key.into()));
        }
    }
    if let Some(leaf) = leaves.get(id) {
        return Cow::Borrowed(leaf.row(key.into()));
    }
    let i = id - leaves.len();
    let m = &merges[i];
    let term = |bits| {
        let a = visit(leaves, merges, closed, ops, m.left, key | bits, cache);
        let b = visit(leaves, merges, closed, ops, m.right, key | bits, cache);
        ops[i].apply(&a, &b, 1)
    };
    let mut sum = term(0);
    let mask = closed[i];
    if mask != 0 {
        let mut error = vec![Complex64::ZERO; sum.len()];
        // Enumerate the nonzero submasks in increasing assignment order.
        let mut bits = mask.wrapping_neg() & mask;
        while bits != 0 {
            for ((acc, e), v) in sum.iter_mut().zip(&mut error).zip(term(bits)) {
                let y = v - *e;
                let next = *acc + y;
                *e = (next - *acc) - y;
                *acc = next;
            }
            bits = bits.wrapping_sub(mask) & mask;
        }
    }
    Cow::Owned(sum)
}
