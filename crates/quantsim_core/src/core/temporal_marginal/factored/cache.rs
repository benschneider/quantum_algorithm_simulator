//! Choose which intermediate tensors survive between adjacent Gray-code slices.
use super::{heap_bytes, Meter};

const MAX_CUTS: usize = 12;

pub(super) struct Frame {
    pub(super) value: u64,
    pub(super) temp: u64,
    pub(super) ops: u64,
    pub(super) left: usize,
    pub(super) right: usize,
    pub(super) dep: u16,
}

pub(super) struct Policy {
    pub(super) keep: Vec<bool>,
    pub(super) reverse: Vec<bool>,
    /// Physical cut bits, in order from most frequently to least frequently flipped.
    pub(super) order: Vec<usize>,
    pub(super) peak: u64,
}

#[derive(Clone, Copy, Default)]
struct Scratch {
    peak: u64,
    held: u64,
    changes: u16,
}

struct Chooser<'a> {
    frames: &'a [Frame],
    sources: usize,
    root: usize,
    mask: u16,
    fixed: u64,
    policy: Policy,
    scratch: Vec<Scratch>,
}

impl Chooser<'_> {
    /// Every cache can be occupied at once. For the rest, only the active
    /// contraction and its unfinished ancestors' operands are live.
    fn footprint(&mut self, meter: &mut Meter) -> Option<u64> {
        let len = self.root + 1;
        let leaves = self.sources.min(len);
        meter.charge((7 * leaves + 23 * (len - leaves)) as u64)?;
        let mut cached = 0u64;
        for (i, f) in self.frames[..len].iter().enumerate() {
            let held = if self.policy.keep[i] {
                cached = cached.checked_add(f.value)?;
                0
            } else {
                f.value
            };
            let peak = if i < self.sources {
                held
            } else {
                let a = self.scratch[f.left];
                let b = self.scratch[f.right];
                let left_first = a.peak.max(a.held.checked_add(b.peak)?);
                let right_first = b.peak.max(b.held.checked_add(a.peak)?);
                self.policy.reverse[i] = right_first < left_first;
                let joining = a
                    .held
                    .checked_add(b.held)?
                    .checked_add(held)?
                    .checked_add(f.temp)?;
                left_first.min(right_first).max(joining)
            };
            self.scratch[i].held = held;
            self.scratch[i].peak = peak;
        }
        self.fixed
            .checked_add(cached)?
            .checked_add(self.scratch[self.root].peak)
    }

    /// Count one first visit. A later bit flip only reaches a node when every
    /// cached ancestor depends on the flipped bit. Put cheaper flips first.
    fn slice_work(&mut self, meter: &mut Meter) -> Option<u64> {
        let cuts = self.policy.order.len();
        meter.charge((10 * (self.root + 1) + cuts * (10 + 4 * cuts)) as u64)?;
        let mut work = 0u64;
        let mut toggles = [0u64; MAX_CUTS];
        self.scratch[self.root].changes = self.mask;
        for i in (0..=self.root).rev() {
            if i == self.sources - 1 {
                continue; // The detector is used by the final dot on every slice.
            }
            let f = &self.frames[i];
            let mut changes = self.scratch[i].changes;
            if self.policy.keep[i] {
                changes &= f.dep;
            }
            if i >= self.sources {
                self.scratch[f.left].changes = changes;
                self.scratch[f.right].changes = changes;
            }
            work = work.checked_add(f.ops)?;
            meter.charge(4 * u64::from(changes.count_ones()))?;
            while changes != 0 {
                let bit = changes.trailing_zeros() as usize;
                toggles[bit] = toggles[bit].checked_add(f.ops)?;
                changes &= changes - 1;
            }
        }
        self.policy
            .order
            .sort_unstable_by_key(|&bit| (toggles[bit], bit));
        for (position, &bit) in self.policy.order.iter().enumerate() {
            let flips = 1u64 << (cuts - 1 - position);
            work = work.checked_add(toggles[bit].checked_mul(flips)?)?;
        }
        Some(work)
    }

    fn choose(mut self, meter: &mut Meter) -> Option<Policy> {
        let mut bytes = self.footprint(meter)?;
        if bytes > meter.cap {
            return None;
        }
        let mut work = self.slice_work(meter)?;
        loop {
            meter.charge(32 * self.root.saturating_sub(self.sources) as u64)?;
            let mut winner = None;
            let (mut best_saving, mut best_growth) = (0u64, 1u64);
            for i in self.sources..self.root {
                if self.policy.keep[i] || self.frames[i].dep == self.mask {
                    continue;
                }
                self.policy.keep[i] = true;
                let next_bytes = self.footprint(meter)?;
                if next_bytes <= meter.cap {
                    let next_work = self.slice_work(meter)?;
                    let saving = work.saturating_sub(next_work);
                    let growth = next_bytes.saturating_sub(bytes).max(64);
                    let rate = u128::from(saving) * u128::from(best_growth);
                    let best_rate = u128::from(best_saving) * u128::from(growth);
                    if rate > best_rate || (rate == best_rate && saving > best_saving) {
                        (best_saving, best_growth) = (saving, growth);
                        winner = Some((i, next_work, next_bytes));
                    }
                }
                self.policy.keep[i] = false;
            }
            let Some((i, next_work, next_bytes)) = winner else {
                break;
            };
            self.policy.keep[i] = true;
            work = next_work;
            bytes = next_bytes;
        }
        // Trial policies overwrite the traversal order. Rebuild it for the winner.
        self.policy.peak = self.footprint(meter)?;
        self.slice_work(meter)?;
        meter.space(self.policy.peak)?;
        Some(self.policy)
    }
}

/// `fixed` covers the source buffers, compiled maps, frame array, cache slots
/// and stack, which are already live when selection starts.
pub(super) fn select(
    frames: &[Frame],
    sources: usize,
    cuts: usize,
    fixed: u64,
    meter: &mut Meter,
) -> Option<Policy> {
    let len = frames.len();
    if sources < 2 || cuts > MAX_CUTS || sources.checked_mul(2)?.checked_sub(1)? != len {
        return None;
    }
    let terminal = frames.last()?;
    let root = terminal.left;
    if root >= len - 1 || root == sources - 1 || terminal.right != sources - 1 {
        return None;
    }
    meter.charge(u64::try_from(len).ok()?.checked_mul(150)?)?;
    let mask = (1u16 << cuts) - 1;
    let flags = heap_bytes::<bool>(len).checked_mul(2)?;
    let policy_bytes = flags.checked_add(heap_bytes::<usize>(cuts))?;
    let fixed = fixed.checked_add(policy_bytes)?;
    meter.space(fixed.checked_add(heap_bytes::<Scratch>(len))?)?;
    let mut scratch = vec![Scratch::default(); len];
    // A cache tag represents the dependency mask of one subtree. Validate the
    // strict binary tree before using parent-to-child mask propagation.
    for (i, f) in frames.iter().enumerate() {
        if f.dep & !mask != 0 {
            return None;
        }
        if i >= sources {
            if f.left >= i || f.right >= i || f.dep != (frames[f.left].dep | frames[f.right].dep) {
                return None;
            }
            for child in [f.left, f.right] {
                if scratch[child].changes != 0 {
                    return None;
                }
                scratch[child].changes = 1;
            }
        }
    }
    Chooser {
        frames,
        sources,
        root,
        mask,
        fixed,
        policy: Policy {
            keep: vec![false; len],
            reverse: vec![false; len],
            order: (0..cuts).collect(),
            peak: 0,
        },
        scratch,
    }
    .choose(meter)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn leaf(dep: u16) -> Frame {
        Frame {
            value: 8,
            temp: 0,
            ops: 1,
            left: 0,
            right: 0,
            dep,
        }
    }

    fn join(left: usize, right: usize, dep: u16, ops: u64) -> Frame {
        Frame {
            value: 8,
            temp: 0,
            ops,
            left,
            right,
            dep,
        }
    }

    #[test]
    fn caches_independent_children_and_flips_the_cheaper_one_more_often() {
        let frames = [
            leaf(1),
            leaf(0),
            leaf(2),
            leaf(0),
            leaf(0),
            join(0, 1, 1, 1000),
            join(2, 3, 2, 100),
            join(5, 6, 3, 1),
            join(7, 4, 3, 1),
        ];
        let mut meter = Meter::new(4096, 100_000);
        let policy = select(&frames, 5, 2, 256, &mut meter).unwrap();
        assert!(policy.keep[5] && policy.keep[6]);
        assert_eq!(policy.order, [1, 0]);
        assert!(policy.peak <= meter.peak && meter.peak <= meter.cap);
        assert!(meter.used > 0);
        assert!(select(&frames, 5, 2, 256, &mut Meter::new(4096, meter.used - 1)).is_none());
        assert!(select(&frames, 5, 2, 256, &mut Meter::new(256, 100_000)).is_none());
    }

    #[test]
    fn evaluates_the_child_with_the_larger_temporary_first() {
        let mut heavy = join(0, 1, 0, 1);
        heavy.temp = 1000;
        let frames = [
            leaf(0),
            leaf(0),
            leaf(0),
            leaf(0),
            leaf(0),
            heavy,
            join(2, 3, 0, 1),
            join(6, 5, 0, 1),
            join(7, 4, 0, 1),
        ];
        let policy = select(&frames, 5, 0, 128, &mut Meter::new(4096, 100_000)).unwrap();
        assert!(policy.reverse[7]);
        assert!(policy.keep.iter().all(|&keep| !keep));
    }

    #[test]
    fn supports_a_single_source_before_the_detector_and_rejects_duplicate_children() {
        let mut frames = [leaf(0), leaf(0), join(0, 1, 0, 1)];
        let policy = select(&frames, 2, 0, 0, &mut Meter::new(4096, 100_000)).unwrap();
        assert!(policy.order.is_empty());
        frames[2].left = 1;
        assert!(select(&frames, 2, 0, 0, &mut Meter::new(4096, 100_000)).is_none());
    }
}
