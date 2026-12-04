use super::{Leaf, MAX_LEAVES, MAX_QUERIES};
use rand::{rngs::StdRng, RngCore, SeedableRng};
use std::cmp::Reverse;
use std::collections::{BTreeSet, BinaryHeap, HashMap, HashSet};

const MAX_RANK: usize = 20;
pub(super) const CACHE_BYTES: usize = 32 << 20;
pub(super) const MAX_LIVE_BYTES: usize = 64 << 20;
// A streamed entry persists while other subtrees run; both limits apply.
fn can_hold_current_key(bytes: usize, remaining_cache: usize, tree_peak: usize) -> bool {
    bytes + 128 <= remaining_cache && bytes + tree_peak <= MAX_LIVE_BYTES
}

const COMPLEX_BYTES: usize = std::mem::size_of::<num_complex::Complex64>();

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Cache {
    None,
    AllKeys,
    CurrentKey,
}

pub(super) struct Merge {
    pub left: usize,
    pub right: usize,
    pub axes: Vec<usize>,
    pub mask: u128,
    pub cache: Cache,
}

struct Tensor {
    axes: Vec<usize>,
    mask: u128,
    // Peak live tensor payload during a depth-first evaluation of this subtree.
    peak: usize,
    height: usize,
}

impl Tensor {
    fn bytes(&self) -> usize {
        COMPLEX_BYTES << self.axes.len()
    }
}

struct Projections {
    unique: Vec<u128>,
    varying: u128,
    cube: bool,
    counts: HashMap<u128, usize>,
    scratch: HashSet<u128>,
    remaining_probes: usize,
}

impl Projections {
    fn new(addresses: &[u128]) -> Self {
        let mut unique = addresses.to_vec();
        unique.sort_unstable();
        unique.dedup();
        let varying = unique.iter().fold(0, |m, &v| m | (v ^ unique[0]));
        let cube = 1usize.checked_shl(varying.count_ones()) == Some(unique.len());
        Self {
            unique,
            varying,
            cube,
            counts: HashMap::new(),
            scratch: HashSet::new(),
            remaining_probes: 4 << 20,
        }
    }

    fn keys(&mut self, mask: u128) -> usize {
        let mask = mask & self.varying;
        let upper = 1usize
            .checked_shl(mask.count_ones())
            .unwrap_or(usize::MAX)
            .min(self.unique.len());
        if self.cube || mask == 0 {
            return upper;
        }
        if let Some(&n) = self.counts.get(&mask) {
            return n;
        }
        // For large, irregular batches the conservative upper bound still
        // budgets enough cache space without an unbounded address scan.
        if self.remaining_probes < self.unique.len() {
            return upper;
        }
        self.remaining_probes -= self.unique.len();
        self.scratch.clear();
        self.scratch.extend(self.unique.iter().map(|&v| v & mask));
        let count = self.scratch.len();
        self.counts.insert(mask, count);
        count
    }
}

type Pair = Reverse<(usize, usize, u64, usize, usize)>;

#[derive(Clone, Copy)]
enum Priority {
    OutputRank,
    ShrinkInput,
    WorkPerInput,
}

fn candidate(
    i: usize,
    j: usize,
    tensors: &[Tensor],
    penalty: usize,
    batch_bits: usize,
    priority: Priority,
    rng: &mut StdRng,
) -> Pair {
    let (a, b) = (&tensors[i], &tensors[j]);
    let shared = a.axes.iter().filter(|edge| b.axes.contains(edge)).count();
    let rank = a.axes.len() + b.axes.len() - 2 * shared;
    let keys = batch_bits.min((a.mask | b.mask).count_ones() as usize);
    let largest = a.axes.len().max(b.axes.len());
    let extra = match priority {
        Priority::OutputRank => 0,
        // Prefer retiring a larger operand when multiple outputs are small.
        Priority::ShrinkInput => MAX_RANK - largest,
        // log2(MACs / larger input length) charges the extra arithmetic
        // needed beyond scanning the larger of the two tensors once.
        Priority::WorkPerInput => rank + shared - largest,
    };
    Reverse((
        2 * rank + penalty * keys + extra,
        rank + shared,
        rng.next_u64(),
        i,
        j,
    ))
}

fn order(
    leaves: &[Leaf],
    count: usize,
    seed: u64,
    priority: Priority,
    projections: &mut Projections,
) -> Option<(f64, Vec<Merge>, usize)> {
    let batch_bits = (usize::BITS - (count - 1).leading_zeros()) as usize;
    let penalty = seed as usize % 3;
    let mut rng = StdRng::seed_from_u64(seed);
    let mut tensors: Vec<_> = leaves
        .iter()
        .map(|leaf| Tensor {
            axes: leaf.axes.clone(),
            mask: leaf.mask,
            peak: COMPLEX_BYTES << leaf.axes.len(),
            height: 0,
        })
        .collect();
    let mut neighbors = vec![BTreeSet::new(); leaves.len()];
    let mut queue = BinaryHeap::new();
    let mut owners: HashMap<usize, usize> = HashMap::new();
    for (j, leaf) in leaves.iter().enumerate() {
        for edge in &leaf.axes {
            if let Some(i) = owners.remove(edge) {
                if neighbors[j].insert(i) {
                    neighbors[i].insert(j);
                    queue.push(candidate(
                        i, j, &tensors, penalty, batch_bits, priority, &mut rng,
                    ));
                }
            } else {
                owners.insert(*edge, j);
            }
        }
    }
    if !owners.is_empty() {
        return None;
    }

    let mut active = vec![true; leaves.len()];
    let mut merges = Vec::with_capacity(leaves.len() - 1);
    let mut cache_candidates = Vec::new();
    let mut keys = Vec::new();
    let mut costs = Vec::new();
    for step in 0..leaves.len() - 1 {
        let (i, j) = loop {
            if let Some(Reverse((_, _, _, i, j))) = queue.pop() {
                if active[i] && active[j] {
                    break (i, j);
                }
            } else {
                // Different connected components have contracted to scalars.
                let mut roots = (0..active.len()).filter(|&id| active[id]);
                break (roots.next()?, roots.next()?);
            }
        };
        let (a, b) = (&tensors[i], &tensors[j]);
        let axes: Vec<_> = a
            .axes
            .iter()
            .filter(|e| !b.axes.contains(e))
            .chain(b.axes.iter().filter(|e| !a.axes.contains(e)))
            .copied()
            .collect();
        let rank = axes.len();
        let height = 1 + a.height.max(b.height);
        if rank > MAX_RANK || height > 128 {
            return None;
        }
        let shared = (a.axes.len() + b.axes.len() - rank) / 2;
        let macs = (1u64 << (rank + shared)) as f64;
        let bytes = COMPLEX_BYTES << rank;
        // Account for both operands, their matrix packing, and the result.
        let peak = a
            .peak
            .max(a.bytes() + b.peak)
            .max(2 * (a.bytes() + b.bytes()) + bytes);
        if peak > MAX_LIVE_BYTES {
            return None;
        }
        let mask = a.mask | b.mask;
        let distinct = projections.keys(mask);
        keys.push(distinct);
        let elements = (a.bytes() + b.bytes() + bytes) / COMPLEX_BYTES;
        // Approximate single-worker costs. Traffic, call overhead, and
        // multiply-accumulates all matter for small densely packed blocks.
        let cost = 250.0 + 2.0 * elements as f64 + macs;
        costs.push(cost);
        // Storing tensor bytes plus a conservative per-entry bookkeeping cost.
        let cache_bytes = (bytes + 128).saturating_mul(distinct);
        if distinct < count && cache_bytes <= CACHE_BYTES {
            let saved_per_byte = (count - distinct) as f64 * cost / cache_bytes as f64;
            cache_candidates.push((saved_per_byte, step, cache_bytes));
        }
        merges.push(Merge {
            left: i,
            right: j,
            axes: axes.clone(),
            mask,
            cache: Cache::None,
        });
        let k = tensors.len();
        tensors.push(Tensor {
            axes,
            mask,
            peak,
            height,
        });
        active[i] = false;
        active[j] = false;
        active.push(true);
        let mut adjacent = std::mem::take(&mut neighbors[i]);
        adjacent.append(&mut neighbors[j]);
        adjacent.remove(&i);
        adjacent.remove(&j);
        for &other in &adjacent {
            neighbors[other].remove(&i);
            neighbors[other].remove(&j);
            neighbors[other].insert(k);
            queue.push(candidate(
                other, k, &tensors, penalty, batch_bits, priority, &mut rng,
            ));
        }
        neighbors.push(adjacent);
    }
    if !tensors.last()?.axes.is_empty() {
        return None;
    }
    cache_candidates.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then_with(|| b.1.cmp(&a.1)));
    let mut remaining = CACHE_BYTES;
    for (_, step, bytes) in cache_candidates {
        if bytes <= remaining {
            remaining -= bytes;
            merges[step].cache = Cache::AllKeys;
        }
    }
    let mut visits = vec![0; tensors.len()];
    *visits.last_mut()? = count;
    let mut score = 0.0;
    // The batch can be ordered by one subtree's projection. Price the sort
    // before considering the saved contractions. All other caches stay live.
    let sort_cost = 32.0 * (count * batch_bits) as f64;
    let mut best_saving = sort_cost;
    let mut stream = None;
    for (step, merge) in merges.iter().enumerate().rev() {
        let calls = if merge.cache == Cache::AllKeys {
            keys[step]
        } else {
            visits[leaves.len() + step]
        };
        visits[merge.left] = calls;
        visits[merge.right] = calls;
        score += calls as f64 * costs[step];
        let saving = calls.saturating_sub(keys[step]) as f64 * costs[step];
        let bytes = tensors[leaves.len() + step].bytes();
        if saving > best_saving && can_hold_current_key(bytes, remaining, tensors.last()?.peak) {
            stream = Some(step);
            best_saving = saving;
        }
    }
    if let Some(step) = stream {
        merges[step].cache = Cache::CurrentKey;
        // A streamed tensor is evaluated once per projected key. Its uncached
        // descendants also inherit that reduced visit count.
        score = sort_cost;
        for (i, m) in merges.iter().enumerate().rev() {
            let calls = if m.cache == Cache::None {
                visits[leaves.len() + i]
            } else {
                keys[i]
            };
            visits[m.left] = calls;
            visits[m.right] = calls;
            score += calls as f64 * costs[i];
        }
    }
    Some((score, merges, tensors.last()?.peak))
}

pub(super) fn select(
    leaves: &[Leaf],
    addresses: &[u128],
    budget: f64,
) -> Option<(Vec<Merge>, usize)> {
    if leaves.is_empty()
        || leaves.len() > MAX_LEAVES
        || addresses.is_empty()
        || addresses.len() > MAX_QUERIES
        || leaves.iter().any(|leaf| leaf.axes.len() > MAX_RANK)
    {
        return None;
    }
    let mut projections = Projections::new(addresses);
    let mut best = None;
    let mut cutoff = budget;
    // A candidate tree costs roughly 2 us per leaf on the reference CPU.
    // Keep the search deterministic and spend at most ~4% of the estimated
    // incumbent time on extra candidates, with an absolute ceiling.
    let ns_per_tree = 2_000.0 * leaves.len() as f64;
    let priorities = [
        Priority::OutputRank,
        Priority::ShrinkInput,
        Priority::WorkPerInput,
    ];
    for attempt in 0..96 {
        if attempt >= 12 && (attempt + 1) as f64 * ns_per_tree > 0.04 * cutoff {
            break;
        }
        let priority = priorities[attempt % priorities.len()];
        let seed = (attempt / priorities.len()) as u64;
        if let Some((score, plan, peak)) =
            order(leaves, addresses.len(), seed, priority, &mut projections)
        {
            if score < cutoff {
                cutoff = score;
                best = Some((plan, peak));
            }
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projection_counts_cover_irregular_batches_subcubes_and_duplicates() {
        let mut cube = Projections::new(&[8, 10, 12, 14, 10]);
        assert!(cube.cube);
        assert_eq!(cube.keys(8), 1);
        assert_eq!(cube.keys(2), 2);
        assert_eq!(cube.keys(6), 4);

        let mut sparse = Projections::new(&[0, 2, 5, 5]);
        assert!(!sparse.cube);
        assert_eq!(sparse.keys(5), 2);
        assert_eq!(sparse.keys(7), 3);
        sparse.remaining_probes = 0;
        assert_eq!(sparse.keys(5), 2);
        assert!(sparse.keys(3) >= 2);
    }

    #[test]
    fn current_key_reserves_cache_and_live_tensor_space() {
        let bytes = 1 << 20;
        assert!(can_hold_current_key(
            bytes,
            bytes + 128,
            MAX_LIVE_BYTES - bytes
        ));
        assert!(!can_hold_current_key(bytes, bytes + 127, 0));
        assert!(!can_hold_current_key(
            bytes,
            CACHE_BYTES,
            MAX_LIVE_BYTES - bytes + 1
        ));
    }

    #[test]
    fn disconnected_components_fold_to_one_scalar_within_budget() {
        let leaf = |axes, mask| Leaf {
            axes,
            mask,
            values: Vec::new(),
        };
        let leaves = [leaf(vec![7], 1), leaf(vec![7], 0), leaf(vec![], 2)];
        assert!(select(&leaves, &[0, 1, 2, 3], 1.0).is_none());
        let (tree, _) = select(&leaves, &[0, 1, 2, 3], f64::MAX).unwrap();
        assert_eq!(tree.len(), 2);
        assert_eq!(tree[0].cache, Cache::AllKeys);
        assert_eq!(tree[1].mask, 3);
        assert!(tree[1].axes.is_empty());
    }
}
