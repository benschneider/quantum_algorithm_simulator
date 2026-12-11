//! Reassociate contiguous subtrees of a traversal before choosing slice axes.
use super::{
    at_workspace, price, refine_cuts, trial_charge, window, Leaf, Plan, CUT_WINDOW_PASSES,
};

type Pair = (usize, usize);

#[derive(Clone, Copy, Default)]
struct Cell {
    work: f64,
    rank: u16,
    split: u16,
}

// Store the nonempty half-open intervals ending at 1, then 2, and so on.
fn cell(start: usize, end: usize) -> usize {
    end * (end - 1) / 2 + start
}

pub(super) struct Proposal {
    edge_count: usize,
    workspace: usize,
    words: usize,
    axis_limit: usize,
    pub(super) bytes: usize,
    pub(super) charge: f64,
}

impl Proposal {
    pub(super) fn new(
        leaves: &[Leaf],
        edge_count: usize,
        workspace: usize,
        budget: f64,
    ) -> Option<Self> {
        let n = leaves.len();
        if n < 4 || n > u16::MAX as usize || edge_count > u16::MAX as usize {
            return None;
        }
        // Open output axes can have large labels. Compact the labels actually
        // encountered before representing boundaries as machine words.
        let entries = leaves.iter().map(|leaf| leaf.axes.len()).sum::<usize>();
        let axis_limit = edge_count.min(entries);
        let words = axis_limit.div_ceil(64);
        let intervals = n.checked_mul(n + 1)? / 2;
        let splits = intervals as f64 * (n - 1) as f64 / 3.;
        let cells = intervals.checked_mul(size_of::<Cell>())?;
        let prefixes = (n + 1).checked_mul(words)?.checked_mul(size_of::<u64>())?;
        let powers = (2 * axis_limit + 1).checked_mul(size_of::<f64>())?;
        let stack_and_ids = (edge_count + 5 * n).checked_mul(size_of::<usize>())?;
        let bytes = cells
            .checked_add(prefixes)?
            .checked_add(powers)?
            .checked_add(stack_and_ids)?;
        // Each triple of boundaries contributes one DP comparison. The
        // quadratic trial covers cut pricing and local tree rotations; reserve
        // all possible subset-DP windows even if refinement finishes early.
        let charge = 16. * splits
            + intervals as f64 * (4. + 2. * words as f64)
            + 8. * (entries as f64 + edge_count as f64)
            + trial_charge(n)
            + CUT_WINDOW_PASSES as f64 * window::work_bound(n);
        (bytes <= workspace && charge <= 0.04 * budget).then_some(Self {
            edge_count,
            workspace,
            words,
            axis_limit,
            bytes,
            charge,
        })
    }

    fn order(&self, leaves: &[Leaf], path: &[Pair]) -> Vec<Pair> {
        let n = leaves.len();
        let mut order = Vec::with_capacity(n);
        let mut pending = vec![2 * n - 2];
        while let Some(node) = pending.pop() {
            if node < n {
                order.push(node);
            } else {
                // Visit a leaf before an assembled subtree. Two leaves follow
                // authored tensor order. Other subtrees keep their tree order.
                let (mut a, mut b) = path[node - n];
                if b < n && (a >= n || b < a) {
                    std::mem::swap(&mut a, &mut b);
                }
                pending.extend([b, a]);
            }
        }

        let mut boundary = vec![0u64; (n + 1) * self.words];
        let mut ids = vec![usize::MAX; self.edge_count];
        let mut next = 0;
        for (i, &leaf) in order.iter().enumerate() {
            let row = (i + 1) * self.words;
            boundary.copy_within(i * self.words..row, row);
            for &edge in &leaves[leaf].axes {
                let id = &mut ids[edge];
                if *id == usize::MAX {
                    *id = next;
                    next += 1;
                }
                boundary[row + *id / 64] ^= 1u64 << (*id % 64);
            }
        }
        let powers = (0..=2 * self.axis_limit)
            .map(|r| 2f64.powi(r as i32))
            .collect::<Vec<_>>();
        let mut table = vec![Cell::default(); n * (n + 1) / 2];
        for len in 1..=n {
            for start in 0..=n - len {
                let end = start + len;
                // Internal edges cancel, leaving exactly the exposed indices.
                let rank = (0..self.words)
                    .map(|word| {
                        (boundary[start * self.words + word] ^ boundary[end * self.words + word])
                            .count_ones() as usize
                    })
                    .sum::<usize>();
                let mut best = Cell {
                    rank: rank as u16,
                    split: (start + 1) as u16,
                    work: if len == 1 { 0. } else { f64::INFINITY },
                };
                // Both child costs are known. Their boundary ranks price this merge.
                for mid in start + 1..end {
                    let left = table[cell(start, mid)];
                    let right = table[cell(mid, end)];
                    let a = left.rank as usize;
                    let b = right.rank as usize;
                    let local = powers[(a + b + rank) / 2]
                        + 2. * (powers[a] + powers[b] + powers[rank])
                        + 250.;
                    let work = left.work + right.work + local;
                    if work < best.work {
                        best.work = work;
                        best.split = mid as u16;
                    }
                }
                table[cell(start, end)] = best;
            }
        }
        let mut result = Vec::with_capacity(n - 1);
        emit(0, n, &order, &table, &mut result);
        result
    }
}

fn emit(
    start: usize,
    end: usize,
    order: &[usize],
    table: &[Cell],
    result: &mut Vec<Pair>,
) -> usize {
    if end == start + 1 {
        return order[start];
    }
    let mid = table[cell(start, end)].split as usize;
    let a = emit(start, mid, order, table, result);
    let b = emit(mid, end, order, table, result);
    let root = order.len() + result.len();
    result.push((a, b));
    root
}

impl Proposal {
    pub(super) fn try_order(
        &self,
        leaves: &[Leaf],
        first: &[Pair],
        max_cuts: usize,
        planning_cap: usize,
        remaining: f64,
    ) -> Option<Plan> {
        let order = self.order(leaves, first);
        // These steps manipulate only tree shapes. Cutting a different set of
        // axes can make the refined tree substantially cheaper to execute.
        let tree = price(
            leaves,
            &order,
            self.edge_count,
            max_cuts,
            &[],
            f64::INFINITY,
            planning_cap,
        )?;
        let tree = refine_cuts(leaves, self.edge_count, tree, planning_cap);
        at_workspace(leaves, self.edge_count, tree, remaining, self.workspace)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn leaves() -> Vec<Leaf> {
        [
            vec![0, 1, 2, 3],
            vec![0, 1, 2, 3, 4],
            vec![4, 5, 6, 7, 8],
            vec![5, 6, 7, 8, 9],
            vec![9],
        ]
        .map(|axes| Leaf {
            axes,
            mask: 0,
            values: Vec::new(),
        })
        .into()
    }

    fn exhaustive(rows: &[Vec<usize>]) -> Vec<(Vec<usize>, f64)> {
        if rows.len() == 1 {
            return vec![(rows[0].clone(), 0.)];
        }
        let mut trees = Vec::new();
        for mid in 1..rows.len() {
            for (a, left) in exhaustive(&rows[..mid]) {
                for (b, right) in exhaustive(&rows[mid..]) {
                    let axes = super::super::outer(&a, &b);
                    let work = left
                        + right
                        + 250.
                        + super::super::local_work(a.len(), b.len(), axes.len());
                    trees.push((axes, work));
                }
            }
        }
        trees
    }

    #[test]
    fn interval_order_matches_every_binary_parenthesization_and_survives_axis_relabeling() {
        let mut leaves = leaves();
        let path = [(3, 4), (2, 5), (1, 6), (0, 7)];
        let proposal = Proposal::new(&leaves, 10, 1 << 20, 1e9).unwrap();
        assert!(Proposal::new(&leaves, 10, proposal.bytes - 1, 1e9).is_none());
        assert!(Proposal::new(&leaves, 10, 1 << 20, proposal.charge).is_none());
        let best = proposal.order(&leaves, &path);
        let mut scopes = leaves.iter().map(|l| l.axes.clone()).collect::<Vec<_>>();
        let exhaustive = exhaustive(&scopes);
        assert_eq!(exhaustive.len(), 14);
        let minimum = exhaustive
            .iter()
            .map(|x| x.1)
            .min_by(f64::total_cmp)
            .unwrap();
        let mut work = 0.;
        for &(a, b) in &best {
            let next = super::super::outer(&scopes[a], &scopes[b]);
            work += 250. + super::super::local_work(scopes[a].len(), scopes[b].len(), next.len());
            scopes.push(next);
        }
        assert_eq!(work, minimum);
        assert_ne!(best, path);
        for row in &mut leaves {
            for edge in &mut row.axes {
                *edge = 1000 - 11 * (*edge);
            }
        }
        let renamed = Proposal::new(&leaves, 1001, 1 << 20, 1e9).unwrap();
        assert_eq!(renamed.order(&leaves, &path), best);
    }
}
