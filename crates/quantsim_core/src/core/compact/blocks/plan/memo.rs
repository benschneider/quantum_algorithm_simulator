//! Reuse the last deterministic search decision for each planning pass.
//! This key describes costs and topology. Numerical tensors stay call-local.
use super::{Decline, Leaf, Merge, Pass, Projections};
use std::{cell::RefCell, mem::size_of, rc::Rc};

pub(in super::super) struct Layout {
    axes: Box<[u16]>,
    masks: Box<[u128]>,
}

impl Layout {
    pub(in super::super) fn storage_bytes(leaves: &[Leaf]) -> usize {
        leaves.len() * size_of::<u128>()
            + leaves
                .iter()
                .map(|l| (l.axes.len() + 1) * size_of::<u16>())
                .sum::<usize>()
    }
    // Call only after network validation (all axes and lengths fit in u16).
    pub(in super::super) fn new(leaves: &[Leaf]) -> Self {
        Self {
            axes: leaves
                .iter()
                .flat_map(|l| {
                    std::iter::once(l.axes.len() as u16).chain(l.axes.iter().map(|&e| e as u16))
                })
                .collect(),
            masks: leaves.iter().map(|l| l.mask).collect(),
        }
    }
    pub(in super::super) fn matches(&self, leaves: &[Leaf]) -> bool {
        if self.masks.len() != leaves.len() {
            return false;
        }
        let mut axes = self.axes.iter().copied().map(usize::from);
        for (leaf, &mask) in leaves.iter().zip(&self.masks) {
            if leaf.mask != mask
                || axes.next() != Some(leaf.axes.len())
                || !leaf.axes.iter().all(|&e| axes.next() == Some(e))
            {
                return false;
            }
        }
        axes.next().is_none()
    }
}

pub(in super::super) type Decision = Result<(Rc<[Merge]>, usize, f64), Decline>;

struct Entry {
    layout: Layout,
    pass: Pass,
    budget: f64,
    count: usize,
    varying: u128,
    // Fixed bits have been cleared. A complete cube needs only its mask.
    keys: Box<[u128]>,
    decision: Decision,
}

const PER_PASS_BYTES: usize = 96 << 10;
const SLOTS: usize = 3 + cfg!(all(test, not(target_arch = "wasm32"))) as usize;
thread_local! {
    static LAST: RefCell<[Option<Entry>; SLOTS]> = const { RefCell::new([const { None }; SLOTS]) };
}

fn slot(pass: Pass) -> usize {
    match pass {
        #[cfg(all(test, not(target_arch = "wasm32")))]
        Pass::Probe { .. } => 3,
        Pass::Original { .. } => 0,
        Pass::Reduced { .. } => 1,
        Pass::Bounded { .. } | Pass::Projected { .. } => 2,
    }
}

pub(super) fn get(
    leaves: &[Leaf],
    q: &Projections,
    count: usize,
    pass: Pass,
    budget: f64,
) -> Option<Decision> {
    LAST.try_with(|cell| {
        let entries = cell.borrow();
        let e = entries[slot(pass)].as_ref()?;
        if e.pass != pass
            || e.budget != budget
            || e.count != count
            || e.varying != q.varying
            || e.keys.is_empty() != q.cube
            || !e.layout.matches(leaves)
        {
            return None;
        }
        if !q.cube
            && !e
                .keys
                .iter()
                .copied()
                .eq(q.unique.iter().map(|&v| v & q.varying))
        {
            return None;
        }
        Some(e.decision.clone())
    })
    .ok()
    .flatten()
}

pub(super) fn remember(
    leaves: &[Leaf],
    mut q: Projections,
    count: usize,
    pass: Pass,
    budget: f64,
    decision: &Decision,
) {
    let plan_bytes = if let Ok((merges, _, _)) = decision {
        merges.len() * size_of::<Merge>()
            + merges
                .iter()
                .map(|m| m.axes.capacity() * size_of::<usize>())
                .sum::<usize>()
    } else {
        0
    };
    let layout_bytes = Layout::storage_bytes(leaves);
    let key_bytes = if q.cube {
        0
    } else {
        q.unique.len() * size_of::<u128>()
    };
    if layout_bytes + key_bytes + plan_bytes > PER_PASS_BYTES {
        return;
    }
    let keys = if q.cube {
        Box::default()
    } else {
        for addr in &mut q.unique {
            *addr &= q.varying;
        }
        q.unique.into_boxed_slice()
    };
    let entry = Entry {
        layout: Layout::new(leaves),
        pass,
        budget,
        count,
        varying: q.varying,
        keys,
        decision: decision.clone(),
    };
    let _ = LAST.try_with(|cell| cell.borrow_mut()[slot(pass)] = Some(entry));
}

#[cfg(test)]
mod tests {
    use super::super::{search, Cache};
    use super::*;
    use num_complex::Complex64;

    fn leaves() -> [Leaf; 2] {
        [1, 2].map(|mask| Leaf {
            axes: vec![1, 9],
            mask,
            values: vec![Complex64::ONE; 8],
        })
    }
    fn clear() {
        LAST.with(|cell| cell.replace([const { None }; SLOTS]));
    }

    #[test]
    fn reuses_order_with_same_projection_counts_and_new_values() {
        clear();
        let mut leaves = leaves();
        let pass = Pass::ORIGINAL;
        let budget = 1e6;
        let (a, _) = search(&leaves, &[0, 1, 2, 2], budget, pass).unwrap();
        leaves[0].values.fill(Complex64::I);
        // Same unique varying patterns and batch size, changed constant bits,
        // ordering and duplicate multiplicity.
        let (b, _) = search(&leaves, &[9, 10, 8, 8], budget, pass).unwrap();
        assert!(Rc::ptr_eq(&a, &b));
        // Replacing one pattern preserves both size and varying mask.
        let (c, _) = search(&leaves, &[0, 2, 3, 3], budget, pass).unwrap();
        assert!(!Rc::ptr_eq(&b, &c));
        let (d, _) = search(&leaves, &[0, 1, 2, 3], budget, pass).unwrap();
        let high = 1u128 << 127;
        let (e, _) = search(&leaves, &[high + 2, high + 3, high + 1, high], budget, pass).unwrap();
        assert!(Rc::ptr_eq(&d, &e));
        let (f, _) = search(&leaves, &[0, 1, high, high | 1], budget, pass).unwrap();
        assert!(!Rc::ptr_eq(&e, &f));
    }

    #[test]
    fn pass_cost_count_and_topology_are_part_of_the_key() {
        clear();
        let mut leaves = leaves();
        let r = Pass::Reduced { spent_ns: 10. };
        let q = [0, 1, 2];
        let proj = Projections::new(&q);
        let hit = |l: &[Leaf]| get(l, &proj, 3, r, 1.);
        assert!(matches!(search(&leaves,&q,1.,r),Err(Decline::Cost{spent_ns}) if spent_ns==24010.));
        assert!(matches!(hit(&leaves),Some(Err(Decline::Cost{spent_ns})) if spent_ns==24010.));
        assert!(get(&leaves, &proj, 3, r, 2.).is_none());
        assert!(get(&leaves, &proj, 4, r, 1.).is_none());
        assert!(get(&leaves, &proj, 3, Pass::Reduced { spent_ns: 11. }, 1.).is_none());
        assert!(get(&leaves, &proj, 3, Pass::Bounded { spent_ns: 10. }, 1.).is_none());
        assert!(get(&leaves, &proj, 3, Pass::ORIGINAL, 1.).is_none());
        leaves[1].axes.swap(0, 1);
        assert!(hit(&leaves).is_none());
        leaves[1].axes.swap(0, 1);
        leaves[1].mask ^= 1 << 127;
        assert!(hit(&leaves).is_none());
        leaves[1].mask ^= 1 << 127;
        leaves[1].axes.push(9);
        assert!(hit(&leaves).is_none());
        leaves[1].axes.pop();
        assert!(hit(&leaves[..1]).is_none());
        assert!(hit(&leaves).is_some());
    }

    #[test]
    fn oversized_plans_are_skipped_and_records_are_thread_local() {
        clear();
        let p = Pass::ORIGINAL;
        let l = leaves();
        let q = || Projections::new(&[1, 2, 3]);
        search(&l, &[1, 2, 3], 1e6, p).unwrap();
        // Model a plan whose reserved axis capacity alone exceeds the limit.
        let merges = vec![Merge {
            left: 0,
            right: 1,
            mask: 3,
            cache: Cache::None,
            axes: Vec::with_capacity(PER_PASS_BYTES / size_of::<usize>()),
        }];
        remember(&l, q(), 3, p, 2e6, &Ok((merges.into(), 0, 1.0)));
        assert!(get(&l, &q(), 3, p, 2e6).is_none());
        assert!(get(&l, &q(), 3, p, 1e6).is_some());
        #[cfg(not(target_arch = "wasm32"))]
        std::thread::spawn(move || assert!(get(&l, &q(), 3, p, 1e6).is_none()))
            .join()
            .unwrap();
    }
}
