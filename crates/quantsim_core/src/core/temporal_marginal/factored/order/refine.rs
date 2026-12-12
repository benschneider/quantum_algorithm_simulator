//! Improve the expensive parts of a binary contraction tree. With at most eight
//! boundary tensors we can compare every connected bipartition, using the
//! counts of shared legs without constructing any numerical tensor.
use super::Meter;

const WIDTH: usize = 8;
const STEPS: usize = 40;
const NONE: usize = usize::MAX;

#[derive(Clone, Copy, Default)]
struct Node {
    children: Option<(usize, usize)>,
    leaves: usize,
    work: u64,
    inserted: usize,
}

struct Tree {
    nodes: Vec<Node>,
    legs: Vec<u64>,
    words: usize,
    inputs: usize,
    next: usize,
    inserted: usize,
}

impl Tree {
    fn merge(&mut self, a: usize, b: usize, id: usize) {
        let (left, right) = if self.nodes[a].leaves > self.nodes[b].leaves
            || (self.nodes[a].leaves == self.nodes[b].leaves && a < b)
        {
            (a, b)
        } else {
            (b, a)
        };
        let mut rank = 0;
        for w in 0..self.words {
            let x = self.legs[a * self.words + w];
            let y = self.legs[b * self.words + w];
            rank += (x | y).count_ones();
            self.legs[id * self.words + w] = x ^ y;
        }
        self.nodes[id] = Node {
            children: Some((left, right)),
            leaves: self.nodes[left].leaves + self.nodes[right].leaves,
            work: volume(rank),
            inserted: self.inserted,
        };
        self.inserted += 1;
    }

    fn frontier(&self, root: usize) -> Frontier {
        let mut queue = [0; 2 * WIDTH];
        queue[0] = root;
        let (mut start, mut end) = (0, 1);
        let mut frontier = Frontier {
            leaves: [NONE; WIDTH],
            branches: [NONE; WIDTH - 1],
            len: 0,
        };
        let mut branches = 0;
        while start < end && end - start + frontier.len < WIDTH {
            let id = queue[start];
            start += 1;
            if let Some((left, right)) = self.nodes[id].children {
                queue[end] = right;
                queue[end + 1] = left;
                end += 2;
                frontier.branches[branches] = id;
                branches += 1;
            } else {
                frontier.leaves[frontier.len] = id;
                frontier.len += 1;
            }
        }
        frontier.leaves[frontier.len..frontier.len + end - start]
            .copy_from_slice(&queue[start..end]);
        frontier.len += end - start;
        frontier.leaves[..frontier.len].sort_unstable();
        frontier
    }

    fn shared(&self, a: usize, b: usize) -> u32 {
        let a = &self.legs[a * self.words..][..self.words];
        let b = &self.legs[b * self.words..][..self.words];
        a.iter().zip(b).map(|(x, y)| (x & y).count_ones()).sum()
    }

    fn improve_frontier(
        &mut self,
        root: usize,
        frontier: &Frontier,
        meter: &mut Meter,
    ) -> Option<()> {
        let inputs = &frontier.leaves[..frontier.len];
        let count = inputs.len();
        meter.charge(((count - 1) * (self.words * 6 + 36)) as u64)?;
        if count == 2 {
            // Reinsert to give the next equal-cost candidate a turn.
            self.merge(inputs[0], inputs[1], root);
            return Some(());
        }
        let end = 1 << count;
        let mut shared = [[0u32; WIDTH]; WIDTH];
        let mut rank = [0u32; 1 << WIDTH];
        meter.charge((count * count * (3 * self.words + 2) + end * (4 * count + 5)) as u64)?;
        for (i, &a) in inputs.iter().enumerate() {
            rank[1 << i] = self.shared(a, a);
            for (j, &b) in inputs[..i].iter().enumerate() {
                shared[i][j] = self.shared(a, b);
                shared[j][i] = shared[i][j];
            }
        }
        // Each internal leg appears twice. Adding a tensor to a subset removes
        // its links to the subset from both boundary counts.
        for subset in 1usize..end {
            let i = subset.trailing_zeros() as usize;
            let rest = subset & (subset - 1);
            let mut joined = 0;
            let mut bits = rest;
            while bits != 0 {
                joined += shared[i][bits.trailing_zeros() as usize];
                bits &= bits - 1;
            }
            rank[subset] = rank[1 << i] + rank[rest] - 2 * joined;
        }

        let mut cost = [u64::MAX; 1 << WIDTH];
        let mut split = [0u8; 1 << WIDTH];
        // A cardinality level has at most binomial(8, 4) = 70 subsets.
        let mut levels = [[0u8; 70]; WIDTH + 1];
        let mut sizes = [0usize; WIDTH + 1];
        for i in 0..count {
            cost[1 << i] = 0;
            levels[1][i] = 1 << i;
        }
        sizes[1] = count;
        for size in 2..=count {
            for left_size in 1..=size / 2 {
                let right_size = size - left_size;
                let (n, m) = (sizes[left_size], sizes[right_size]);
                let equal = left_size == right_size;
                let pairs = if equal {
                    n * n.saturating_sub(1) / 2
                } else {
                    n * m
                };
                meter.charge((16 * pairs + n + 4) as u64)?;
                for i in 0..n {
                    let a = levels[left_size][i] as usize;
                    let start = if equal { i + 1 } else { 0 };
                    for j in start..m {
                        let b = levels[right_size][j] as usize;
                        let both = a | b;
                        if a & b != 0 || rank[a] + rank[b] == rank[both] {
                            continue;
                        }
                        let joined_rank = (rank[a] + rank[b] + rank[both]) / 2;
                        let price = cost[a]
                            .saturating_add(cost[b])
                            .saturating_add(volume(joined_rank));
                        if price < cost[both] {
                            if cost[both] == u64::MAX {
                                levels[size][sizes[size]] = both as u8;
                                sizes[size] += 1;
                            }
                            cost[both] = price;
                            split[both] = a as u8;
                        }
                    }
                }
            }
        }
        if split[end - 1] != 0 {
            for &id in &frontier.branches[..count - 1] {
                self.nodes[id].children = None;
            }
            self.rebuild(end - 1, &split, inputs, Some(root));
        }
        Some(())
    }

    fn rebuild(
        &mut self,
        subset: usize,
        splits: &[u8],
        inputs: &[usize],
        root: Option<usize>,
    ) -> usize {
        let a = splits[subset] as usize;
        if a == 0 {
            return inputs[subset.trailing_zeros() as usize];
        }
        let left = self.rebuild(a, splits, inputs, None);
        let right = self.rebuild(subset ^ a, splits, inputs, None);
        let id = root.unwrap_or_else(|| {
            let i = self.next;
            self.next += 1;
            i
        });
        self.merge(left, right, id);
        id
    }

    fn path(&self) -> Vec<(usize, usize)> {
        let mut joins = Vec::with_capacity(self.inputs - 1);
        let mut ids = vec![NONE; self.next];
        let mut todo = Vec::with_capacity(2 * self.inputs);
        todo.push((self.inputs, false));
        while let Some((id, expanded)) = todo.pop() {
            if let Some((l, r)) = self.nodes[id].children {
                if expanded {
                    let (a, b) = (ids[l], ids[r]);
                    ids[id] = self.inputs + joins.len();
                    joins.push((a.min(b), a.max(b)));
                } else {
                    todo.push((id, true));
                    todo.push((r, false));
                    todo.push((l, false));
                }
            } else {
                ids[id] = id;
            }
        }
        joins
    }
}

fn volume(rank: u32) -> u64 {
    1u64.checked_shl(2 * rank).unwrap_or(u64::MAX)
}

struct Frontier {
    leaves: [usize; WIDTH],
    branches: [usize; WIDTH - 1],
    len: usize,
}

pub(super) fn improve(
    axes: &[Vec<usize>],
    joins: &[(usize, usize)],
    live_bytes: u64,
    meter: &mut Meter,
) -> Option<Vec<(usize, usize)>> {
    let n = axes.len();
    if n == 0 || joins.len() != n - 1 {
        return None;
    }
    if n <= 2 {
        return Some(joins.to_vec());
    }
    let labels = axes
        .iter()
        .map(Vec::len)
        .try_fold(0usize, usize::checked_add)?;
    let slots = (2 * n).checked_add(STEPS * (WIDTH - 2))?;
    // This network is closed. At most half the occurrences are distinct legs.
    let words = labels.div_ceil(2).div_ceil(64);
    let row = size_of::<Node>() + 8 * words + size_of::<usize>();
    // Includes all persistent shape data, the largest output traversal, the
    // eight-tensor DP tables, and temporary vectors alongside the caller.
    let bytes = slots
        .checked_mul(row)?
        .checked_add(128 * n + 16 * labels + 32_768)?;
    meter.space(live_bytes.checked_add(bytes as u64)?)?;
    meter.charge(
        (labels * (5 * labels.max(1).ilog2() as usize + 10) + slots * (words + 6) + 128 * n) as u64,
    )?;
    let mut labels_sorted: Vec<_> = axes.iter().flatten().copied().collect();
    labels_sorted.sort_unstable();
    labels_sorted.dedup();
    if labels_sorted.len().div_ceil(64) > words {
        return None;
    }
    let mut counts = vec![0u8; labels_sorted.len()];
    let mut tree = Tree {
        nodes: vec![Node::default(); slots],
        legs: vec![0; slots * words],
        words,
        inputs: n,
        next: 2 * n - 1,
        inserted: 0,
    };
    for (i, ax) in axes.iter().enumerate() {
        tree.nodes[i].leaves = 1;
        for x in ax {
            let bit = labels_sorted.binary_search(x).ok()?;
            let word = &mut tree.legs[i * words + bit / 64];
            let mask = 1u64 << (bit % 64);
            if *word & mask != 0 || counts[bit] == 2 {
                return None;
            }
            *word |= mask;
            counts[bit] += 1;
        }
    }
    if counts.iter().any(|&count| count != 2) {
        return None;
    }
    // Reserve n for the root, so replacing a subtree keeps its parent's
    // reference valid while new internal nodes get unique identities.
    let id = |i| if i < n { i } else { i + 1 };
    let mut consumed = vec![false; 2 * n - 2];
    for (j, &(a, b)) in joins.iter().enumerate() {
        if a >= n + j || b >= n + j || a == b || consumed[a] || consumed[b] {
            return None;
        }
        consumed[a] = true;
        consumed[b] = true;
        let parent = if j + 2 == n { n } else { id(n + j) };
        tree.merge(id(a), id(b), parent);
    }
    let mut seen = Vec::with_capacity(STEPS);
    let mut candidates = Vec::with_capacity(n - 1);
    for _ in 0..STEPS {
        meter.charge((tree.next + (n - 1) * (6 * n.ilog2() as usize + 8)) as u64)?;
        candidates.clear();
        candidates.extend((n..tree.next).filter(|&i| tree.nodes[i].children.is_some()));
        candidates.sort_unstable_by_key(|&i| {
            (
                std::cmp::Reverse(tree.nodes[i].work),
                tree.nodes[i].inserted,
            )
        });
        let mut found = false;
        for &root in &candidates {
            meter.charge((160 + 2 * WIDTH * seen.len()) as u64)?;
            let frontier = tree.frontier(root);
            if seen.contains(&frontier.leaves) {
                continue;
            }
            seen.push(frontier.leaves);
            tree.improve_frontier(root, &frontier, meter)?;
            found = true;
            break;
        }
        if !found {
            break;
        }
    }
    Some(tree.path())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn locally_exact_order_eliminates_the_two_thick_bonds_first() {
        // Four tensors on a chain. The outside bonds have dimension 4^4,
        // and the middle bond has dimension 4. Start on the expensive center.
        let axes = vec![
            vec![0, 1, 2, 3],
            vec![0, 1, 2, 3, 4],
            vec![4, 5, 6, 7, 8],
            vec![5, 6, 7, 8],
        ];
        let initial = [(1, 2), (0, 4), (3, 5)];
        let mut meter = Meter::new(256 << 10, 1_000_000);
        let result = improve(&axes, &initial, 4096, &mut meter).unwrap();
        assert!(
            result == [(0, 1), (2, 3), (4, 5)] || result == [(2, 3), (0, 1), (4, 5)],
            "{result:?}"
        );
        // The same order search includes memory already in use by its caller.
        assert!(improve(&axes, &initial, 256 << 10, &mut meter).is_none());
        assert!(improve(&axes, &initial, 0, &mut Meter::new(256 << 10, 10)).is_none());
        // Reusing a consumed input is not a valid contraction tree.
        assert!(improve(&axes, &[(1, 2), (1, 4), (3, 5)], 0, &mut meter).is_none());
    }
}
