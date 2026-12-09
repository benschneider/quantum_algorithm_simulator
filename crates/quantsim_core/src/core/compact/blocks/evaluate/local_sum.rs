//! Experimental one-worker evaluation with a cut summed where its endpoints meet.
use super::*;

pub(in super::super) fn contract(leaves: &[Leaf], merges: &[Merge], closed: &[u32]) -> Complex64 {
    let ops = Evaluator::contractions(leaves, merges);
    let root = leaves.len() + merges.len() - 1;
    visit(leaves, merges, closed, &ops, root, 0)[0]
}

fn visit<'a>(
    leaves: &'a [Leaf],
    merges: &[Merge],
    closed: &[u32],
    ops: &[Contraction],
    id: usize,
    key: u32,
) -> Cow<'a, [Complex64]> {
    if let Some(leaf) = leaves.get(id) {
        return Cow::Borrowed(leaf.row(key.into()));
    }
    let i = id - leaves.len();
    let m = &merges[i];
    let term = |bits| {
        let a = visit(leaves, merges, closed, ops, m.left, key | bits);
        let b = visit(leaves, merges, closed, ops, m.right, key | bits);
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
