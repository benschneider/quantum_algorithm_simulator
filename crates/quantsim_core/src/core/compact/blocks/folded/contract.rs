//! Sum a closed binary tensor network, sharing intermediate tensors across
//! the two targets unless their values depend on the projector selector.
use super::super::{evaluate, plan::MAX_RANK, Leaf, MAX_LEAVES};
use num_complex::Complex64;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};

const ENTRY_BYTES: u64 = size_of::<Complex64>() as u64;

struct Shape {
    axes: Vec<usize>,
    varies: bool,
}

impl Shape {
    fn entries(&self) -> u64 {
        (1 + u64::from(self.varies)) << self.axes.len()
    }
}

struct Join {
    left: usize,
    right: usize,
    axes: Vec<usize>,
    varies: bool,
}

struct Order {
    joins: Vec<Join>,
    work: u64,
    bytes: u64,
}

pub(super) struct ContractionPlan {
    leaves: Vec<Leaf>,
    outputs: usize,
    order: Order,
}

impl ContractionPlan {
    pub(super) fn new(
        mut leaves: Vec<Leaf>,
        outputs: usize,
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<Self> {
        if !(1..=2).contains(&outputs) || leaves.is_empty() || leaves.len() > MAX_LEAVES {
            return None;
        }
        let mut labels = HashMap::new();
        let mut owners = Vec::new();
        let mut initial_bytes = outputs as u64 * size_of::<f64>() as u64;
        let mut initial_work = 0u64;
        for (i, leaf) in leaves.iter_mut().enumerate() {
            if leaf.mask > 1
                || leaf.axes.len() > MAX_RANK
                || leaf.values.len() != (1 + leaf.mask as usize) << leaf.axes.len()
            {
                return None;
            }
            initial_bytes =
                initial_bytes.checked_add(leaf.values.capacity() as u64 * ENTRY_BYTES)?;
            initial_work += leaf.values.len() as u64;
            for axis in &mut leaf.axes {
                let next = labels.len();
                let id = *labels.entry(*axis).or_insert(next);
                *axis = id;
                if id == owners.len() {
                    owners.push([i, usize::MAX]);
                } else if owners[id][0] == i || owners[id][1] != usize::MAX {
                    return None;
                } else {
                    owners[id][1] = i;
                }
            }
        }
        if initial_bytes > workspace_limit
            || initial_work > work_limit
            || owners.iter().any(|ends| ends[1] == usize::MAX)
        {
            return None;
        }
        let mut pairs = owners.clone();
        pairs.sort_unstable();
        // Compare more trees only while the admitted contraction has enough
        // numerical work to amortize another linear-size order search.
        let mut best: Option<Order> = None;
        let mut fit_before_pack = false;
        for attempt in 0..12 {
            if let Some(order) = order(
                &leaves,
                outputs,
                &owners,
                &pairs,
                initial_bytes,
                initial_work,
                workspace_limit,
                best.as_ref().map_or(work_limit, |o| o.work),
                attempt,
                &mut fit_before_pack,
            ) {
                if best
                    .as_ref()
                    .is_none_or(|old| (order.work, order.bytes) < (old.work, old.bytes))
                {
                    best = Some(order);
                }
            }
            if best
                .as_ref()
                .is_some_and(|o| o.work <= 512 * (attempt + 1) * leaves.len() as u64)
                || (best.is_none() && !fit_before_pack && attempt >= 3)
            {
                break;
            }
        }
        Some(Self {
            leaves,
            outputs,
            order: best?,
        })
    }

    pub(super) fn work(&self) -> u64 {
        self.order.work
    }
    pub(super) fn workspace_bytes(&self) -> u64 {
        self.order.bytes
    }

    pub(super) fn probabilities_one(&self) -> Vec<f64> {
        let n = self.leaves.len();
        let mut tensors: Vec<Option<Leaf>> = Vec::with_capacity(self.order.joins.len());
        for join in &self.order.joins {
            let get = |id: usize| {
                if id < n {
                    &self.leaves[id]
                } else {
                    tensors[id - n].as_ref().unwrap()
                }
            };
            let a = get(join.left);
            let b = get(join.right);
            let entries = 1 << join.axes.len();
            let rows = 1 + usize::from(join.varies);
            let mut values = vec![Complex64::ZERO; rows * entries];
            for (address, row) in values.chunks_exact_mut(entries).enumerate() {
                evaluate::contract_bounded(
                    &a.axes,
                    &b.axes,
                    a.row(address as u128),
                    b.row(address as u128),
                    row,
                );
            }
            for id in [join.left, join.right] {
                if id >= n {
                    tensors[id - n] = None;
                }
            }
            tensors.push(Some(Leaf {
                axes: join.axes.clone(),
                mask: u128::from(join.varies),
                values,
            }));
        }
        let root = tensors
            .last()
            .map_or(&self.leaves[0], |v| v.as_ref().unwrap());
        (0..self.outputs)
            .map(|address| root.row(address as u128)[0].re)
            .collect()
    }
}

type Pair = Reverse<(i64, u64, u64, usize, usize)>;

fn queue_pair(
    queue: &mut BinaryHeap<Pair>,
    shapes: &[Option<Shape>],
    a: usize,
    b: usize,
    shared: usize,
    attempt: u64,
) {
    let (i, j) = (a.min(b), a.max(b));
    let left = shapes[i].as_ref().unwrap();
    let right = shapes[j].as_ref().unwrap();
    let rank = left.axes.len() + right.axes.len() - 2 * shared;
    if rank > MAX_RANK {
        return;
    }
    let rows = 1 + u64::from(left.varies || right.varies);
    let entries = rows << rank;
    let macs = entries << shared;
    let score = match attempt % 6 {
        0 | 2 => entries as i64 - (left.entries() + right.entries()) as i64,
        1 => entries as i64,
        3 => macs as i64,
        4 => 4 * rank as i64 - shared as i64,
        _ => (2 * rank) as i64 - (left.axes.len().max(right.axes.len()) as i64),
    };
    // A fixed mixing function gives the retry another deterministic tie order.
    let mut tie = (i as u64 * 1024 + j as u64) ^ (attempt + 1).wrapping_mul(0x9e3779b97f4a7c15);
    tie = (tie ^ (tie >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    queue.push(Reverse((score, macs, tie ^ (tie >> 27), i, j)));
}

#[allow(clippy::too_many_arguments)]
fn order(
    leaves: &[Leaf],
    outputs: usize,
    initial_owners: &[[usize; 2]],
    pairs: &[[usize; 2]],
    mut live: u64,
    mut work: u64,
    workspace_limit: u64,
    work_limit: u64,
    attempt: u64,
    fit_before_pack: &mut bool,
) -> Option<Order> {
    let mut peak = live;
    let n = leaves.len();
    let mut shapes: Vec<_> = leaves
        .iter()
        .map(|l| {
            Some(Shape {
                axes: l.axes.clone(),
                varies: outputs == 2 && l.mask != 0,
            })
        })
        .collect();
    let mut owners = initial_owners.to_vec();
    let mut queue = BinaryHeap::new();
    for edges in pairs.chunk_by(|a, b| a == b) {
        let [i, j] = edges[0];
        queue_pair(&mut queue, &shapes, i, j, edges.len(), attempt);
    }
    let mut scalars: Vec<_> = leaves
        .iter()
        .enumerate()
        .filter_map(|(i, l)| l.axes.is_empty().then_some(i))
        .collect();
    let mut joins: Vec<Join> = Vec::with_capacity(n - 1);
    let mut live_at_join = Vec::with_capacity(n - 1);
    while joins.len() + 1 < n {
        let (i, j) = loop {
            match queue.pop() {
                Some(Reverse((_, _, _, i, j))) if shapes[i].is_some() && shapes[j].is_some() => {
                    break (i, j)
                }
                Some(_) => continue,
                None => break (scalars.pop()?, scalars.pop()?),
            }
        };
        let left = shapes[i].take()?;
        let right = shapes[j].take()?;
        let axes: Vec<_> = left
            .axes
            .iter()
            .filter(|e| !owners[**e].contains(&j))
            .chain(right.axes.iter().filter(|e| !owners[**e].contains(&i)))
            .copied()
            .collect();
        let shared = (left.axes.len() + right.axes.len() - axes.len()) / 2;
        let output = Shape {
            axes,
            varies: left.varies || right.varies,
        };
        let bytes = output.entries() * ENTRY_BYTES;
        let awaiting_pack = live.checked_add(bytes)?;
        peak = peak.max(awaiting_pack);
        // Charge destination initialization and the multiply-accumulates now.
        // Operand permutations can only increase both bounds.
        work = work
            .checked_add(output.entries() << shared)?
            .checked_add(output.entries())?;
        live_at_join.push(awaiting_pack);
        if peak > workspace_limit || work > work_limit {
            return None;
        }
        live += bytes;
        if i >= n {
            live -= left.entries() * ENTRY_BYTES;
        }
        if j >= n {
            live -= right.entries() * ENTRY_BYTES;
        }
        let id = shapes.len();
        let mut neighbors = Vec::with_capacity(output.axes.len());
        for &axis in &output.axes {
            let ends = owners.get_mut(axis)?;
            if ends[0] == i || ends[0] == j {
                neighbors.push(ends[1]);
                ends[0] = id;
            } else {
                neighbors.push(ends[0]);
                ends[1] = id;
            }
        }
        if output.axes.is_empty() {
            scalars.push(id);
        }
        joins.push(Join {
            left: i,
            right: j,
            axes: output.axes.clone(),
            varies: output.varies,
        });
        shapes.push(Some(output));
        neighbors.sort_unstable();
        for edges in neighbors.chunk_by(|a, b| a == b) {
            queue_pair(&mut queue, &shapes, id, edges[0], edges.len(), attempt);
        }
    }
    if !shapes.last()?.as_ref()?.axes.is_empty() {
        return None;
    }
    // Excluding operand permutations gives lower bounds on work and peak.
    // Only price the copies once the entire tree passes those bounds. If copying
    // blocks this tree, try other orders: different operand permutations can fit.
    *fit_before_pack = true;
    let axes = |i: usize| {
        if i < n {
            &leaves[i].axes
        } else {
            &joins[i - n].axes
        }
    };
    for (join, awaiting_pack) in joins.iter().zip(live_at_join) {
        let (a, b) = evaluate::operand_pack_bytes(axes(join.left), axes(join.right));
        let pack = (a + b) as u64;
        peak = peak.max(awaiting_pack.checked_add(pack)?);
        work = work.checked_add((pack / ENTRY_BYTES) * (1 + u64::from(join.varies)))?;
        if work > work_limit || peak > workspace_limit {
            return None;
        }
    }
    Some(Order {
        joins,
        work,
        bytes: peak,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn leaf(axes: &[usize], mask: u128, data: &[f64]) -> Leaf {
        Leaf {
            axes: axes.to_vec(),
            mask,
            values: data.iter().copied().map(Complex64::from).collect(),
        }
    }

    #[test]
    fn shared_selector_contracts_permuted_axes_and_disconnected_factors() {
        let leaves = vec![
            leaf(&[2, 0, 1], 0, &[0., 1., 2., 3., 4., 5., 6., 7.]),
            leaf(&[1, 2], 0, &[1., -1., 3., 0.5]),
            leaf(&[0], 1, &[0., 1., 1., 0.]),
            leaf(&[], 0, &[0.125]),
        ];
        let mut expected = vec![0.; 2];
        for a in 0..2 {
            for b in 0..2 {
                for c in 0..2 {
                    expected[1 - a] +=
                        0.125 * (4 * c + 2 * a + b) as f64 * [1., -1., 3., 0.5][2 * b + c];
                }
            }
        }
        let plan = ContractionPlan::new(leaves, 2, 1 << 20, 1000).unwrap();
        assert_eq!(plan.probabilities_one(), expected);
        assert_eq!(plan.probabilities_one(), expected);
    }

    #[test]
    fn deferred_operand_pack_still_counts_against_both_budgets() {
        // The two axis orders require one eight-entry permutation before
        // contracting the two tensors into a scalar.
        let inputs = || vec![leaf(&[0, 1, 2], 0, &[1.; 8]), leaf(&[2, 0, 1], 0, &[1.; 8])];
        let plan = ContractionPlan::new(inputs(), 1, 4096, 100).unwrap();
        assert_eq!(plan.probabilities_one(), [8.]);
        assert_eq!(plan.work(), 16 + 8 + 1 + 8);
        assert_eq!(plan.workspace_bytes(), 8 + ENTRY_BYTES * (16 + 1 + 8));
        assert!(ContractionPlan::new(inputs(), 1, plan.workspace_bytes() - 1, 100).is_none());
        assert!(ContractionPlan::new(inputs(), 1, 4096, plan.work() - 1).is_none());
    }

    #[test]
    fn tries_another_contraction_order_when_operand_packing_exceeds_the_limit() {
        let leaves = vec![
            leaf(&[0, 1], 0, &[1.; 4]),
            leaf(&[2, 3, 0], 0, &[1.; 8]),
            leaf(&[2, 4], 0, &[1.; 4]),
            leaf(&[4, 3, 1], 0, &[1.; 8]),
        ];
        // The first four orders all need at least 664 bytes after packing.
        let plan = ContractionPlan::new(leaves, 1, 584, 100).unwrap();
        assert!(plan.workspace_bytes() <= 584);
        assert_eq!(plan.probabilities_one(), [32.]); // Five summed binary axes.
    }

    #[test]
    fn admission_accounts_for_two_selectors_and_retained_sources() {
        let leaves = || {
            vec![
                leaf(&[0], 1, &[0.25, 0.75, 0.5, 0.5]),
                leaf(&[0], 0, &[0., 1.]),
            ]
        };
        let plan = ContractionPlan::new(leaves(), 2, 1024, 1000).unwrap();
        assert_eq!(plan.probabilities_one(), [0.75, 0.5]);
        assert!(
            ContractionPlan::new(leaves(), 2, plan.workspace_bytes() - 1, plan.work()).is_none()
        );
        assert!(
            ContractionPlan::new(leaves(), 2, plan.workspace_bytes(), plan.work() - 1).is_none()
        );
        let scalar = ContractionPlan::new(vec![leaf(&[], 1, &[0.2, 0.6])], 2, 64, 2).unwrap();
        assert_eq!(scalar.probabilities_one(), [0.2, 0.6]);
    }
}
