//! Split one operand of a costly product along graph-distance orderings.
use super::{postorder, price_tree, Leaf, Plan};
use std::collections::VecDeque;

type Pair = (usize, usize);

fn members(root: usize, path: &[Pair]) -> Vec<usize> {
    let n = path.len() + 1;
    let mut stack = vec![root];
    let mut found = Vec::new();
    while let Some(id) = stack.pop() {
        if id < n {
            found.push(id);
        } else {
            let (a, b) = path[id - n];
            stack.extend([a, b]);
        }
    }
    found.sort_unstable();
    found
}

fn distances(graph: &[Vec<usize>], source: usize) -> Vec<i32> {
    let far = graph.len() as i32 + 1;
    let mut dist = vec![far; graph.len()];
    let mut queue = VecDeque::from([source]);
    dist[source] = 0;
    while let Some(v) = queue.pop_front() {
        for &w in &graph[v] {
            if dist[w] == far {
                dist[w] = dist[v] + 1;
                queue.push_back(w);
            }
        }
    }
    dist
}

// With s crossing bonds, a shared legs in the first piece, and b free
// legs in the second, the two products cost 2^(s-a) + 2^(s-b) times
// the original product. Maximize the smaller saving, then the larger.
fn split(graph: &[Vec<usize>], common: &[i32], free: &[i32]) -> Option<Vec<bool>> {
    let nc = common.iter().sum::<i32>();
    let nf = free.iter().sum::<i32>();
    let d: Vec<_> = (0..graph.len())
        .map(|i| (common[i] + free[i] > 0).then(|| distances(graph, i)))
        .collect();
    let mut best = (1, 1); // Equal work in the original product.
    let mut result = None;
    let mut order: Vec<_> = (0..graph.len()).collect();
    let mut seen = vec![false; graph.len()];
    for (c, _) in common.iter().enumerate().filter(|(_, w)| **w > 0) {
        for (f, _) in free.iter().enumerate().filter(|(_, w)| **w > 0) {
            let x = d[c].as_ref().unwrap();
            let y = d[f].as_ref().unwrap();
            order.sort_unstable_by_key(|&i| (x[i] - y[i], i));
            seen.fill(false);
            let (mut cross, mut cc, mut ff) = (0, 0, 0);
            for &v in &order {
                cross += graph[v]
                    .iter()
                    .map(|&w| if seen[w] { -1 } else { 1 })
                    .sum::<i32>();
                seen[v] = true;
                cc += common[v];
                ff += free[v];
                for (reverse, a, b) in [
                    (false, cc - cross, nf - ff - cross),
                    (true, nc - cc - cross, ff - cross),
                ] {
                    let score = (a.min(b), a.max(b));
                    if score > best {
                        best = score;
                        result = Some(seen.iter().map(|&marked| marked != reverse).collect());
                    }
                }
            }
        }
    }
    result
}

// Carry both pieces through the old subtree. Consume them on either
// side of the partner at the chosen product, then resume the old order.
fn rewrite(path: &[Pair], parent: usize, child: usize, second: &[bool], order: u8) -> Vec<Pair> {
    let n = path.len() + 1;
    let mut path_out = Vec::with_capacity(path.len());
    let mut parts: Vec<_> = second
        .iter()
        .enumerate()
        .map(|(id, &later)| [(!later).then_some(id), later.then_some(id)])
        .collect();
    let mut join = |a, b| match (a, b) {
        (Some(i), Some(j)) => {
            path_out.push((i, j));
            Some(n + path_out.len() - 1)
        }
        (a, b) => a.or(b),
    };
    for (i, &(a, b)) in path.iter().enumerate() {
        let next = if i + n == parent {
            let partner = if a == child { b } else { a };
            let (x, y) = (parts[partner][0], parts[child][0]);
            let middle = if order & 1 == 0 {
                join(x, y)
            } else {
                join(y, x)
            };
            let other = parts[child][1];
            [
                if order & 2 == 0 {
                    join(middle, other)
                } else {
                    join(other, middle)
                },
                None,
            ]
        } else {
            [
                join(parts[a][0], parts[b][0]),
                join(parts[a][1], parts[b][1]),
            ]
        };
        parts.push(next);
    }
    debug_assert_eq!(path_out.len(), path.len());
    postorder(n, &path_out)
}

pub(super) fn improve(
    leaves: &[Leaf],
    original: &Plan,
    cap: usize,
    accept: impl Fn(&Plan) -> bool,
) -> Option<Plan> {
    let n = leaves.len();
    let path: Vec<_> = original.merges.iter().map(|m| (m.left, m.right)).collect();
    let axes = |v: usize| {
        if v < n {
            &leaves[v].axes
        } else {
            &original.merges[v - n].axes
        }
    };
    let rank = |v| {
        axes(v)
            .iter()
            .filter(|e| !original.cuts.contains(e))
            .count()
    };
    let mut hot: Vec<_> = (0..path.len()).collect();
    hot.sort_unstable_by_key(|&i| {
        (
            std::cmp::Reverse(rank(path[i].0) + rank(path[i].1) + rank(n + i)),
            i,
        )
    });
    let edges = leaves.iter().flat_map(|l| &l.axes).max().copied()? + 1;
    let mut owners = vec![[usize::MAX; 2]; edges];
    for (i, leaf) in leaves.iter().enumerate() {
        for &e in &leaf.axes {
            let slot = owners[e].iter_mut().find(|o| **o == usize::MAX)?;
            *slot = i;
        }
    }
    let mut best = None;
    let mut limit = original.work;
    for i in hot.into_iter().take(4) {
        let (a, b) = path[i];
        for (child, partner) in [(a, b), (b, a)] {
            if child < n {
                continue;
            }
            let nodes = members(child, &path);
            let mut local = vec![usize::MAX; n];
            for (j, &v) in nodes.iter().enumerate() {
                local[v] = j;
            }
            let mut graph = vec![Vec::new(); nodes.len()];
            let mut common = vec![0; nodes.len()];
            let mut free = common.clone();
            for (j, &v) in nodes.iter().enumerate() {
                for &e in &leaves[v].axes {
                    if original.cuts.contains(&e) {
                        continue;
                    }
                    let [x, y] = owners[e];
                    let w = if x == v { y } else { x };
                    if w == usize::MAX || w == v {
                        return None;
                    }
                    if local[w] != usize::MAX {
                        graph[j].push(local[w]);
                    } else if axes(partner).contains(&e) {
                        common[j] += 1;
                    } else {
                        free[j] += 1;
                    }
                }
            }
            if let Some(first) = split(&graph, &common, &free) {
                let mut second = vec![false; n];
                for (&v, &early) in nodes.iter().zip(&first) {
                    second[v] = !early;
                }
                for order in 0..4 {
                    let proposal = rewrite(&path, n + i, child, &second, order);
                    if let Some(plan) = price_tree::<true>(
                        leaves,
                        &proposal,
                        edges,
                        original.cuts.len(),
                        &original.cuts,
                        limit,
                        cap,
                    ) {
                        if accept(&plan) {
                            limit = plan.work;
                            best = Some(plan);
                        }
                    }
                }
            }
        }
    }
    best
}

pub(super) fn for_readout(leaves: &[Leaf], original: Plan, cap: usize, budget: f64) -> Plan {
    let charge = super::trial_charge(leaves.len()) * rayon::current_num_threads() as f64;
    if original.cuts.is_empty()
        || !original.merges.last().is_some_and(|m| m.axes.is_empty())
        || charge > 0.01 * original.work
        || charge + original.work >= budget
    {
        return original;
    }
    let work = |plan: &Plan| {
        super::super::super::evaluate::sliced_kernel_work(leaves, &plan.merges, &plan.cuts)
    };
    let prior = work(&original);
    let accept = |p: &Plan| {
        if std::env::var_os("QUANTSIM_DISTANCE_TRIAL").is_some() {
            return true;
        }
        p.work + charge < original.work && work(p).dominates(&prior)
    };
    let best = improve(leaves, &original, cap, accept);
    if std::env::var_os("QUANTSIM_SPLIT_TRACE").is_some() {
        eprintln!(
            "distance readout old={} candidate={:?}",
            original.work,
            best.as_ref().map(|p| (p.work, work(p)))
        );
    }
    best.unwrap_or(original)
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    #[test]
    fn two_pieces_keep_every_slice_and_complex_phase() {
        let leaves: Vec<_> = [
            vec![0, 1, 2, 3, 4, 5, 12],
            vec![6, 7, 8, 9, 10, 11, 12],
            vec![0, 1, 2, 3, 4, 5, 13, 14],
            vec![6, 7, 8, 9, 10, 11, 13, 14],
        ]
        .into_iter()
        .enumerate()
        .map(|(i, axes)| Leaf {
            values: (0..1usize << axes.len())
                .map(|j| {
                    Complex64::new(((i + 3 * j) % 7) as f64 - 2., ((2 * i + j) % 5) as f64 - 1.)
                })
                .collect(),
            mask: 0,
            axes,
        })
        .collect();
        let cuts = [14, 13];
        let path = [(0, 1), (4, 2), (5, 3)];
        let base =
            price_tree::<true>(&leaves, &path, 15, 2, &cuts, f64::INFINITY, 1 << 24).unwrap();
        let split = improve(&leaves, &base, base.workspace_bytes, |_| true).unwrap();
        assert_eq!(split.cuts, cuts);
        assert!(split.work < base.work && split.workspace_bytes <= base.workspace_bytes);
        assert!(improve(&leaves, &base, 1, |_| true).is_none());
        let mut packed = leaves.clone();
        for leaf in &mut packed {
            super::super::super::pack_rows(leaf, &cuts);
        }
        let parts =
            super::super::super::evaluate::slice_batch(&packed, &split.merges, &[0, 1, 2, 3]);
        let mut expected = [Complex64::ZERO; 4];
        for bits in 0..1usize << 15 {
            let value = leaves
                .iter()
                .map(|l| {
                    l.values[l
                        .axes
                        .iter()
                        .fold(0, |index, e| 2 * index + ((bits >> e) & 1))]
                })
                .product::<Complex64>();
            expected[((bits >> 14) & 1) | (((bits >> 13) & 1) << 1)] += value;
        }
        assert_eq!(parts, expected);
    }

    #[test]
    #[ignore = "price distance splits after ordinary native planning"]
    fn distance_decisions() {
        use super::super::super::tests::folded_zero_output;
        for (name, depth) in [
            ("sycamore_sampling_53", 36),
            ("sycamore_sampling_53", 40),
            ("sycamore_sampling_53", 44),
            ("butterfly_scrambler_32", 12),
        ] {
            let c = crate::circuits::load_template(name).unwrap();
            let (leaves, _) = folded_zero_output(&c, depth);
            for cap in if name == "butterfly_scrambler_32" {
                vec![16 << 10, 64 << 10, 256 << 10]
            } else {
                vec![64 << 20]
            } {
                let budget = 20e9;
                let Some((base, remaining)) = super::super::memo::search(&leaves, budget, cap)
                else {
                    continue;
                };
                let (base, remaining) =
                    super::super::relocate::for_readout(&leaves, base, cap, remaining);
                let initial = base.work;
                let now = std::time::Instant::now();
                let next = for_readout(&leaves, base, cap, remaining);
                eprintln!("decision circuit={name} step={depth} cap={cap} leaves={} cuts={} old={initial} chosen={} elapsed={:?}",leaves.len(),next.cuts.len(),next.work,now.elapsed());
            }
        }
    }
}
