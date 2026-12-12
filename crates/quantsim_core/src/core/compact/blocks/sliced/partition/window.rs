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
        // Only completed subsets are dependencies. Publish the winner once
        // so the hot loop can keep both values in registers.
        let mut best = f64::INFINITY;
        let mut choice = 0;
        // Enumerate the child without the lowest bit. Its complement is
        // the other child, so every unordered bipartition is priced once.
        let mut a = rest;
        while a != 0 {
            let b = set ^ a;
            let multiply = powers[(rank[a] + rank[b] + rank[set]) / 2];
            let traffic = 2. * (powers[rank[a]] + powers[rank[b]] + powers[rank[set]]);
            let candidate = cost[a] + cost[b] + multiply + traffic;
            if candidate < best {
                best = candidate;
                choice = a;
            }
            a = (a - 1) & rest;
        }
        cost[set] = best;
        split[set] = choice;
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
        // Keep two local searches, then let adjacent branches compete.
        // Reserve the last window for the whole tree if it hasn't been
        // visited yet. The final scalar merge can be cheap even when its
        // two subtrees would benefit from a different partition.
        let local = parent[node].unwrap_or(node);
        let global = work.len() - 1;
        let root = if tried.len() == REGIONS - 1 && !tried.contains(&global) {
            global
        } else if tried.len() >= REGIONS / 2 {
            parent[local].unwrap_or(local)
        } else {
            local
        };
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
    fn wider_search_escapes_a_local_minimum_on_a_ring_with_chords() {
        let n = 18;
        let axes: Vec<_> = (0..n)
            .map(|i| vec![i, (i + 1) % n, n + i, n + (i + 3) % n])
            .collect();
        // Four parent-only windows have already stalled on this order.
        let path = [
            (12, 15),
            (14, 11),
            (18, 19),
            (6, 7),
            (2, 1),
            (16, 17),
            (22, 23),
            (0, 3),
            (24, 25),
            (4, 5),
            (26, 27),
            (21, 28),
            (9, 8),
            (29, 30),
            (10, 31),
            (20, 32),
            (13, 33),
        ];
        let price = |order: &[(usize, usize)]| {
            let mut nodes = axes.clone();
            let mut total = 0.;
            for &(a, b) in order {
                let out = outer(&nodes[a], &nodes[b]);
                total += local_work(nodes[a].len(), nodes[b].len(), out.len());
                nodes.push(out);
            }
            assert!(nodes.last().unwrap().is_empty());
            total
        };
        let improved = refine(axes.clone(), &path).unwrap();
        assert_eq!(improved.len(), path.len());
        assert!(price(&improved) < price(&path));
    }

    #[test]
    fn equal_cost_splits_keep_the_first_partition() {
        // Every merge of two scalars has the same price, so every tree ties.
        let frontier: Vec<_> = (0..WIDTH).collect();
        let (cost, split) = optimize_region(&frontier, &vec![vec![]; WIDTH]);
        assert_eq!(cost, (WIDTH - 1) as f64 * local_work(0, 0, 0));
        for (set, &choice) in split.iter().enumerate().skip(1) {
            assert_eq!(choice, set & (set - 1));
        }
    }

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
