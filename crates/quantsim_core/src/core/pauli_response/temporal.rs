//! Two free columns with the same pivot correction and commutation
//! pattern can share an intermediate parity. The unit triangular basis
//! change is invertible regardless of phases or the grouping heuristic.
use super::{Bits, Frame};
use std::collections::BTreeMap;
pub(super) fn localize(f: &Frame, basis: &[Bits]) -> Option<Vec<Bits>> {
    let mut gram = f.anti.clone();
    for (i, row) in f.anti.iter().enumerate() {
        for j in row.ones().filter(|&j| j > 0) {
            gram[j - 1].set(i + 1);
        }
    }
    let mut prev = BTreeMap::new();
    let mut local = basis.to_vec();
    let mut changed = false;
    for (k, &v) in basis.iter().enumerate() {
        // Substitution only sets pivots higher than this free column.
        let j = v.ones().next().unwrap();
        let mut correction = v;
        correction.xor(Bits::unit(j));
        if let Some(i) = prev.insert((correction, gram[j - 1]), k) {
            local[i].xor(v);
            changed = true;
        }
    }
    changed.then_some(local)
}
