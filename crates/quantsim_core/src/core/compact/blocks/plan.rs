mod distinct;
mod failure;
mod memo;
mod projected;
use super::{Leaf, MAX_LEAVES, MAX_QUERIES};
pub(super) use memo::Layout as NetworkLayout;
use rand::{rngs::StdRng, RngCore, SeedableRng};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};

pub(super) const MAX_RANK: usize = 20;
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

#[derive(Clone)]
pub(super) struct Merge {
    pub left: usize,
    pub right: usize,
    pub axes: Vec<usize>,
    pub mask: u128,
    pub cache: Cache,
}

#[derive(Clone)]
struct Tensor {
    axes: smallvec::SmallVec<[u16; MAX_RANK]>,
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
    scratch: distinct::Scratch,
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
            scratch: distinct::Scratch::default(),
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
        let count = if mask == self.varying {
            self.unique.len()
        } else {
            self.scratch.count(&self.unique, mask, upper)
        };
        self.counts.insert(mask, count);
        count
    }
}

// Every live axis has exactly two endpoints. Storing their XOR gives the
// other endpoint from either tensor ID and allows constant-time relabeling.
struct Network {
    tensors: Vec<Tensor>,
    owners: Vec<u16>,
    links: Vec<(usize, usize, usize)>,
}
impl Network {
    fn new(leaves: &[Leaf]) -> Option<Self> {
        const EMPTY: u16 = u16::MAX;
        let mut owners = vec![EMPTY; 2 * MAX_LEAVES];
        let mut seen = vec![false; owners.len()];
        let mut tensors = Vec::with_capacity(leaves.len());
        let mut links: Vec<(usize, usize, usize)> = Vec::new();
        let mut end = 0;
        for (j, leaf) in leaves.iter().enumerate() {
            let start = links.len();
            let mut axes = smallvec::SmallVec::new();
            for &edge in &leaf.axes {
                let owner = owners.get_mut(edge)?;
                end = end.max(edge + 1);
                if *owner == EMPTY {
                    *owner = j as u16;
                } else {
                    let i = *owner as usize;
                    if seen[edge] || i == j {
                        return None;
                    }
                    seen[edge] = true;
                    *owner ^= j as u16;
                    if let Some(link) = links[start..].iter_mut().find(|x| x.0 == i) {
                        link.2 += 1;
                    } else {
                        // First encounters set the original RNG draw order.
                        links.push((i, j, 1));
                    }
                }
                axes.push(edge as u16);
            }
            tensors.push(Tensor {
                axes,
                mask: leaf.mask,
                peak: COMPLEX_BYTES << leaf.axes.len(),
                height: 0,
            });
        }
        owners.truncate(end);
        if owners.iter().zip(seen).any(|(&o, s)| o != EMPTY && !s) {
            return None;
        }
        Some(Self {
            owners,
            tensors,
            links,
        })
    }
}

// Priority <= 2*40 + 4*12 + 40, work exponent <= 40,
// node ID < 2*MAX_LEAVES. The tuple order is unchanged.
type Pair = Reverse<(u8, u8, u64, u16, u16)>;

#[derive(Clone, Copy)]
enum Priority {
    OutputRank,
    ShrinkInput,
    WorkPerInput,
    RelativeGrowth,
}

fn candidate(
    (i, j, shared): (usize, usize, usize),
    tensors: &[Tensor],
    penalty: usize,
    batch_bits: usize,
    priority: Priority,
    rng: &mut StdRng,
) -> Pair {
    let (a, b) = (&tensors[i], &tensors[j]);
    let rank = a.axes.len() + b.axes.len() - 2 * shared;
    let keys = batch_bits.min((a.mask | b.mask).count_ones() as usize);
    let largest = a.axes.len().max(b.axes.len());
    let extra = match priority {
        // Twice the log₂ growth relative to the larger input, offset
        // by a constant for unsigned priorities. Scale the key cost too.
        Priority::RelativeGrowth => 2 * (MAX_RANK - largest) + penalty * keys,
        Priority::OutputRank => 0,
        // Prefer retiring a larger operand when multiple outputs are small.
        Priority::ShrinkInput => MAX_RANK - largest,
        // log2(MACs / larger input length) charges the extra arithmetic
        // needed beyond scanning the larger of the two tensors once.
        Priority::WorkPerInput => rank + shared - largest,
    };
    Reverse((
        (2 * rank + penalty * keys + extra) as u8,
        (rank + shared) as u8,
        rng.next_u64(),
        i as u16,
        j as u16,
    ))
}

fn order(
    network: &Network,
    count: usize,
    seed: u64,
    priority: Priority,
    mut projection_keys: impl FnMut(u128) -> Option<usize>,
    cutoff: f64,
) -> Option<(f64, Vec<Merge>, usize)> {
    let leaves = &network.tensors;
    let batch_bits = (usize::BITS - (count - 1).leading_zeros()) as usize;
    let penalty = seed as usize % 3;
    let mut rng = StdRng::seed_from_u64(seed);
    let mut tensors = Vec::with_capacity(2 * leaves.len());
    tensors.extend_from_slice(leaves);
    let mut owners = network.owners.clone();
    let mut queue: BinaryHeap<_> = network
        .links
        .iter()
        .map(|&link| candidate(link, &tensors, penalty, batch_bits, priority, &mut rng))
        .collect();
    let mut active = vec![true; leaves.len()];
    let mut merges = Vec::with_capacity(leaves.len() - 1);
    let mut cache_candidates = Vec::new();
    let mut keys = Vec::new();
    let mut costs = Vec::new();
    let mut scalar_work = 0.;
    for step in 0..leaves.len() - 1 {
        let (i, j, rank) = loop {
            if let Some(Reverse((_, work, _, i, j))) = queue.pop() {
                let (i, j) = (i as usize, j as usize);
                if active[i] && active[j] {
                    break (
                        i,
                        j,
                        2 * work as usize - tensors[i].axes.len() - tensors[j].axes.len(),
                    );
                }
            } else {
                // Different connected components have contracted to scalars.
                let mut roots = (0..active.len()).filter(|&id| active[id]);
                break (roots.next()?, roots.next()?, 0);
            }
        };
        let (a, b) = (&tensors[i], &tensors[j]);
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
        let elements = (a.bytes() + b.bytes() + bytes) / COMPLEX_BYTES;
        // Approximate single-worker costs. Traffic, call overhead, and
        // multiply-accumulates all matter for small densely packed blocks.
        let cost = 250.0 + 2.0 * elements as f64 + macs;
        if let Some(distinct) = projection_keys(mask) {
            keys.push(distinct);
            costs.push(cost);
            let cache_bytes = (bytes + 128).saturating_mul(distinct);
            if distinct < count && cache_bytes <= CACHE_BYTES {
                let saved_per_byte = (count - distinct) as f64 * cost / cache_bytes as f64;
                cache_candidates.push((saved_per_byte, step, cache_bytes));
            }
        } else {
            // Fixed-output orders visit every merge once. Even multiplying
            // scalars costs 250 + 2*(1+1+1) + 1 in the existing cost model.
            scalar_work += cost;
            let remaining = leaves.len() - 2 - step;
            if scalar_work + 257. * remaining as f64 >= cutoff {
                return None;
            }
        }
        merges.push(Merge {
            left: i,
            right: j,
            axes: Vec::new(),
            mask,
            cache: Cache::None,
        });
        let k = tensors.len();
        let mut axes = smallvec::SmallVec::new();
        let mut adjacent = [0u16; MAX_RANK];
        for (id, partner) in [(i, j), (j, i)] {
            for &edge in &tensors[id].axes {
                let owner = &mut owners[edge as usize];
                let other = *owner ^ id as u16;
                if other != partner as u16 {
                    *owner = other ^ k as u16;
                    adjacent[axes.len()] = other;
                    axes.push(edge);
                }
            }
        }
        debug_assert_eq!(axes.len(), rank);
        tensors.push(Tensor {
            axes,
            mask,
            peak,
            height,
        });
        active[i] = false;
        active[j] = false;
        active.push(true);
        // The old ordered neighbor set assigned random tie breakers in
        // ascending ID order. Repeated endpoints count shared axes.
        adjacent[..rank].sort_unstable();
        for run in adjacent[..rank].chunk_by(|x, y| x == y) {
            queue.push(candidate(
                (run[0] as usize, k, run.len()),
                &tensors,
                penalty,
                batch_bits,
                priority,
                &mut rng,
            ));
        }
    }
    if !tensors.last()?.axes.is_empty() {
        return None;
    }
    if costs.is_empty() {
        for (m, t) in merges.iter_mut().zip(&tensors[leaves.len()..]) {
            m.axes = t.axes.iter().map(|&e| e as usize).collect();
        }
        return Some((scalar_work, merges, tensors.last()?.peak));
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
    if score < cutoff {
        for (m, t) in merges.iter_mut().zip(&tensors[leaves.len()..]) {
            m.axes = t.axes.iter().map(|&e| e as usize).collect();
        }
    }
    Some((score, merges, tensors.last()?.peak))
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Decline {
    Structure,
    NoOrder { spent_ns: f64 },
    Cost { spent_ns: f64 },
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Pass {
    #[cfg(all(test, not(target_arch = "wasm32")))]
    Probe {
        setup: f64,
        reserve: Option<f64>,
    },
    Original {
        spent_ns: f64,
    },
    Reduced {
        spent_ns: f64,
    },
    Bounded {
        spent_ns: f64,
    },
    #[cfg_attr(target_arch = "wasm32", allow(dead_code))]
    Projected {
        spent_ns: f64,
    },
}

impl Pass {
    #[cfg(test)]
    pub(super) const ORIGINAL: Self = Self::Original { spent_ns: 0. };

    fn spent(self) -> f64 {
        match self {
            #[cfg(all(test, not(target_arch = "wasm32")))]
            Self::Probe { setup, .. } => setup,
            Self::Original { spent_ns }
            | Self::Reduced { spent_ns }
            | Self::Bounded { spent_ns }
            | Self::Projected { spent_ns } => spent_ns,
        }
    }

    fn exhausted(self, attempt: usize, ns_per_tree: f64, cutoff: f64, accepted: bool) -> bool {
        let next = self.spent() + (attempt + 1) as f64 * ns_per_tree;
        match self {
            // No minimum on the final pass. Charge all preceding attempts.
            Self::Bounded { .. } | Self::Projected { .. } => next > 0.04 * cutoff,
            // Preserve the incumbent returned by the original twelve-order retry.
            Self::Reduced { .. } if attempt == 12 && accepted => true,
            _ => attempt >= 12 && next > 0.02 * cutoff,
        }
    }
}

#[cfg(test)]
pub(super) fn select(
    leaves: &[Leaf],
    addresses: &[u128],
    budget: f64,
) -> Option<(std::rc::Rc<[Merge]>, usize)> {
    search(leaves, addresses, budget, Pass::ORIGINAL).ok()
}

pub(super) fn estimated_order_ns(leaves: usize) -> f64 {
    1_000.0 * leaves as f64
}

// Price the bounded exploration separately from the contraction it may find.
#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) fn probe_projected(
    leaves: &[Leaf],
    budget: f64,
    setup: f64,
    reserved_planning: Option<f64>,
    cache: bool,
) -> Result<(std::rc::Rc<[Merge]>, usize), f64> {
    if leaves.is_empty()
        || leaves.len() > MAX_LEAVES
        || leaves.iter().any(|l| l.axes.len() > MAX_RANK)
    {
        return Err(setup);
    }
    let pass = Pass::Projected { spent_ns: setup };
    let per_tree = estimated_order_ns(leaves.len());
    let priorities = [
        Priority::OutputRank,
        Priority::ShrinkInput,
        Priority::WorkPerInput,
        Priority::RelativeGrowth,
    ];
    let limit = if let Some(reserve) = reserved_planning {
        (((0.04 * budget - reserve - setup) / per_tree) as usize).min(96)
    } else {
        priorities.len()
    };
    let cutoff = budget - setup - limit as f64 * per_tree;
    let trials = (0..limit)
        .take_while(|&i| !pass.exhausted(i, per_tree, cutoff, false))
        .count();
    if trials == 0 {
        return Err(setup);
    }
    let key = Pass::Probe {
        setup,
        reserve: reserved_planning,
    };
    let output = Projections::new(&[0]);
    if cache {
        if let Some(hit) = memo::get(leaves, &output, 1, key, budget) {
            return hit.map(|(path, peak, _)| (path, peak)).map_err(|_| setup);
        }
    }
    let network = Network::new(leaves).ok_or(setup)?;
    let spent_ns = setup + trials as f64 * per_tree;
    let decision = projected::search(&network, &priorities, trials, pass, per_tree, cutoff)
        .map(|(score, merges, peak)| (merges.into(), peak, score))
        .ok_or(Decline::Cost { spent_ns });
    if cache {
        memo::remember(leaves, output, 1, key, budget, &decision);
    }
    decision
        .map(|(path, peak, _)| (path, peak))
        .map_err(|_| spent_ns)
}

pub(super) fn search(
    leaves: &[Leaf],
    addresses: &[u128],
    budget: f64,
    pass: Pass,
) -> Result<(std::rc::Rc<[Merge]>, usize), Decline> {
    search_priced(leaves, addresses, budget, pass).map(|(merges, peak, _)| (merges, peak))
}

pub(super) fn search_priced(
    leaves: &[Leaf],
    addresses: &[u128],
    budget: f64,
    pass: Pass,
) -> memo::Decision {
    if leaves.is_empty()
        || leaves.len() > MAX_LEAVES
        || addresses.is_empty()
        || addresses.len() > MAX_QUERIES
        || leaves.iter().any(|leaf| leaf.axes.len() > MAX_RANK)
    {
        return Err(Decline::Structure);
    }
    // Before the first successful order, the budget fixes the attempt
    // count. A structural failure is independent of address projections.
    // Measured searches with the index counter take about 0.5–1 μs per
    // leaf per order on the reference host. At 1 μs, a 2% allowance
    // preserves the old 4% test at 2 μs for the first two passes.
    let ns_per_tree = estimated_order_ns(leaves.len());
    let original = matches!(pass, Pass::Original { .. });
    let bounded = matches!(pass, Pass::Bounded { .. } | Pass::Projected { .. });
    let minimum = if bounded { 0 } else { 12 };
    let attempts = (minimum..96)
        .find(|&i| pass.exhausted(i, ns_per_tree, budget, false))
        .unwrap_or(96);
    let bits = usize::BITS - (addresses.len() - 1).leading_zeros();
    if original && failure::known(leaves, bits, attempts) {
        return Err(Decline::NoOrder {
            spent_ns: pass.spent(),
        });
    }
    let mut projections = Projections::new(addresses);
    if let Some(decision) = memo::get(leaves, &projections, addresses.len(), pass, budget) {
        return decision;
    }
    let network = Network::new(leaves).ok_or(Decline::Structure)?;
    let mut completed = false;
    let mut best = None;
    let mut cutoff = budget;
    let priorities = [
        Priority::OutputRank,
        Priority::ShrinkInput,
        Priority::WorkPerInput,
        Priority::RelativeGrowth,
    ];
    let priorities = if bounded {
        &priorities[..]
    } else {
        &priorities[..3]
    };
    if matches!(pass, Pass::Projected { .. }) {
        debug_assert_eq!(addresses.len(), 1);
        if let Some((score, path, peak)) =
            projected::search(&network, priorities, attempts, pass, ns_per_tree, budget)
        {
            best = Some((path, peak));
            cutoff = score;
        }
    } else {
        for attempt in 0..attempts {
            if pass.exhausted(attempt, ns_per_tree, cutoff, best.is_some()) {
                break;
            }
            let (priority, seed) = if matches!(pass, Pass::Reduced { .. }) {
                (Priority::RelativeGrowth, attempt as u64)
            } else {
                (
                    priorities[attempt % priorities.len()],
                    (attempt / priorities.len()) as u64,
                )
            };
            if let Some((score, plan, peak)) = order(
                &network,
                addresses.len(),
                seed,
                priority,
                |mask| Some(projections.keys(mask)),
                cutoff,
            ) {
                completed = true;
                if score < cutoff {
                    cutoff = score;
                    best = Some((plan, peak));
                }
            }
        }
    }
    if !completed && original {
        failure::remember(leaves, bits, attempts);
    }
    let decision = best
        .map(|(m, peak)| (m.into(), peak, cutoff))
        .ok_or(if completed {
            // When no order beats the budget, no early break can occur.
            Decline::Cost {
                spent_ns: pass.spent() + attempts as f64 * ns_per_tree,
            }
        } else {
            Decline::NoOrder {
                spent_ns: pass.spent() + attempts as f64 * ns_per_tree,
            }
        });
    if completed || !original {
        memo::remember(
            leaves,
            projections,
            addresses.len(),
            pass,
            budget,
            &decision,
        );
    }
    decision
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pinned_search_has_no_minimum_and_charges_both_prior_searches() {
        let pass = Pass::Bounded { spent_ns: 96.0 };
        assert!(pass.exhausted(0, 5.0, 2500.0, false));
        assert!(!pass.exhausted(0, 4.0, 2500.0, false));
        assert!(pass.exhausted(1, 4.0, 2500.0, false));
        assert!(pass.exhausted(0, 4.0, 2499.0, true));
    }

    #[test]
    fn reduced_search_charges_prior_orders_and_preserves_accepted_plans() {
        let pass = Pass::Reduced { spent_ns: 80.0 };
        // The minimum of twelve orders is preserved even without spare budget.
        assert!(!pass.exhausted(11, 2.0, 100.0, false));
        assert!(pass.exhausted(12, 2.0, 100.0, false));
        // 2% of 6000 = 120, exactly enough for 20 further orders.
        assert!(!pass.exhausted(19, 2.0, 6000.0, false));
        assert!(pass.exhausted(20, 2.0, 6000.0, false));
        assert!(!Pass::ORIGINAL.exhausted(20, 2.0, 6000.0, false));
        // Both the original successful retry and a lowered cutoff stop expansion.
        assert!(pass.exhausted(12, 2.0, 6000.0, true));
        assert!(pass.exhausted(16, 2.0, 5200.0, true));
    }

    #[test]
    fn parallel_edges_and_disconnected_roots_keep_axis_order() {
        let leaf = |axes| Leaf {
            axes,
            mask: 0,
            values: vec![],
        };
        let leaves = [
            leaf(vec![0, 7, 3, 1]),
            leaf(vec![7, 0, 8]),
            leaf(vec![3, 6]),
            leaf(vec![6, 1, 8]),
            leaf(vec![]),
        ];
        let (plan, _) = select(&leaves, &[0, 1], f64::MAX).unwrap();
        let mut axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
        for m in plan.iter() {
            let (a, b) = (&axes[m.left], &axes[m.right]);
            let expected: Vec<_> = a
                .iter()
                .filter(|e| !b.contains(e))
                .chain(b.iter().filter(|e| !a.contains(e)))
                .copied()
                .collect();
            assert_eq!(m.axes, expected);
            axes.push(expected);
        }
        assert!(axes.last().unwrap().is_empty());
        for bad in [
            vec![leaf(vec![0])],
            vec![leaf(vec![0, 0])],
            vec![leaf(vec![0]), leaf(vec![0]), leaf(vec![0])],
            vec![leaf(vec![usize::MAX])],
        ] {
            assert!(Network::new(&bad).is_none());
        }
    }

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
