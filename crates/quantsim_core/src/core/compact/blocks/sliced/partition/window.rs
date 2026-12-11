//! Choose a full binary order over a small region around an expensive merge.
use super::{local_work, outer};

const WIDTH: usize = 10;
const REGIONS: usize = 4;

/// Upper price for the subset-DP comparisons and setup of every tested region.
pub(super) fn work_bound(leaves: usize) -> f64 {
    if leaves < WIDTH {
        return 0.;
    }
    let subsets = 1usize << WIDTH;
    let bipartitions = (3usize.pow(WIDTH as u32) - 2 * subsets + 1) / 2;
    (REGIONS * (16 * bipartitions + 32 * subsets)) as f64
}

fn optimize_region(frontier: &[usize], axes: &[Vec<usize>]) -> (f64, Vec<usize>) {
    // The boundary of a subset loses both ends of every internal edge.
    let n = frontier.len();
    let mut shared = [[0; WIDTH]; WIDTH];
    for (i, &a) in frontier.iter().enumerate() {
        for (j, &b) in frontier[..i].iter().enumerate() {
            shared[i][j] = axes[a].iter().filter(|e| axes[b].contains(e)).count();
            shared[j][i] = shared[i][j];
        }
    }
    let max_rank: usize = frontier.iter().map(|&id| axes[id].len()).sum();
    let powers: Vec<_> = (0..=max_rank).map(|r| 2f64.powi(r as i32)).collect();
    let count = 1 << n;
    let mut rank = vec![0; count];
    let mut cost = vec![0.; count];
    let mut split = vec![0; count];
    for set in 1usize..count {
        let i = set.trailing_zeros() as usize;
        let rest = set & (set - 1);
        let mut inside = 0;
        let mut bits = rest;
        while bits != 0 {
            inside += shared[i][bits.trailing_zeros() as usize];
            bits &= bits - 1;
        }
        rank[set] = rank[rest] + axes[frontier[i]].len() - 2 * inside;
        if rest == 0 {
            continue;
        }
        cost[set] = f64::INFINITY;
        // Enumerate the child without the lowest bit. Its complement is
        // the other child, so every unordered bipartition is priced once.
        let mut a = rest;
        while a != 0 {
            let b = set ^ a;
            let multiply = powers[(rank[a] + rank[b] + rank[set]) / 2];
            let traffic = 2. * (powers[rank[a]] + powers[rank[b]] + powers[rank[set]]);
            let candidate = cost[a] + cost[b] + multiply + traffic;
            if candidate < cost[set] {
                cost[set] = candidate;
                split[set] = a;
            }
            a = (a - 1) & rest;
        }
    }
    (cost[count - 1], split)
}

fn install(
    set: usize,
    split: &[usize],
    frontier: &[usize],
    slots: &mut impl Iterator<Item = usize>,
    children: &mut [(usize, usize)],
    base: usize,
) -> usize {
    if set.is_power_of_two() {
        return frontier[set.trailing_zeros() as usize];
    }
    let a = split[set];
    let left = install(a, split, frontier, slots, children, base);
    let right = install(set ^ a, split, frontier, slots, children, base);
    let id = slots.next().unwrap();
    children[id - base] = (left, right);
    id
}

pub(super) fn refine(
    mut axes: Vec<Vec<usize>>,
    path: &[(usize, usize)],
) -> Option<Vec<(usize, usize)>> {
    if path.len() < WIDTH - 1 {
        return None;
    }
    let base = axes.len();
    let mut parent = vec![None; base + path.len()];
    let mut work = vec![0.; base];
    for (j, &(a, b)) in path.iter().enumerate() {
        let out = outer(&axes[a], &axes[b]);
        work.push(local_work(axes[a].len(), axes[b].len(), out.len()));
        axes.push(out);
        parent[a] = Some(base + j);
        parent[b] = Some(base + j);
    }
    let mut order: Vec<_> = (base..work.len()).collect();
    order.sort_unstable_by(|&a, &b| work[b].total_cmp(&work[a]).then(a.cmp(&b)));
    let mut tried = Vec::new();
    let mut best = None;
    let mut saving = 0.;
    for node in order {
        let root = parent[node].unwrap_or(node);
        if tried.contains(&root) {
            continue;
        }
        tried.push(root);
        let mut frontier = vec![root];
        let mut slots = Vec::new();
        let mut old = 0.;
        while frontier.len() < WIDTH {
            let Some((i, &v)) = frontier
                .iter()
                .enumerate()
                .filter(|&(_, &v)| v >= base)
                .max_by(|&(_, a), &(_, b)| work[*a].total_cmp(&work[*b]))
            else {
                break;
            };
            let (a, b) = path[v - base];
            old += work[v];
            slots.push(v);
            frontier[i] = a;
            frontier.push(b);
        }
        if frontier.len() >= 4 {
            let (new, split) = optimize_region(&frontier, &axes);
            if old - new > saving {
                saving = old - new;
                best = Some((frontier, slots, split));
            }
        }
        if tried.len() == REGIONS {
            break;
        }
    }
    let (frontier, mut slots, split) = best?;
    slots.sort_unstable(); // the original root has the largest ID
    let mut children = path.to_vec();
    install(
        split.len() - 1,
        &split,
        &frontier,
        &mut slots.into_iter(),
        &mut children,
        base,
    );
    Some(super::postorder(base, &children))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subset_cost_counts_shared_and_external_edges() {
        fn exhaustive(axes: &[Vec<usize>]) -> f64 {
            if axes.len() == 1 {
                return 0.;
            }
            let mut best = f64::INFINITY;
            for a in 0..axes.len() {
                for b in 0..a {
                    let out = outer(&axes[a], &axes[b]);
                    let cost = local_work(axes[a].len(), axes[b].len(), out.len());
                    let mut next = axes.to_vec();
                    next.remove(a);
                    next[b] = out;
                    best = best.min(cost + exhaustive(&next));
                }
            }
            best
        }

        let axes = vec![vec![0, 1, 6], vec![0, 1, 2, 3], vec![2, 4], vec![3, 4, 7]];
        let (cost, _) = optimize_region(&[0, 1, 2, 3], &axes);
        assert_eq!(cost, exhaustive(&axes));
    }
}
