//! Recursively separate a closed network, then price cuts on that same tree.
use super::{
    plan::{Cache, Merge, MAX_RANK},
    Leaf,
};
use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
use std::collections::VecDeque;
mod window;

#[derive(Clone)]
pub(super) struct Plan {
    pub cuts: Vec<usize>,
    pub merges: Vec<Merge>,
    pub peak: usize,
    pub work: f64,
}

fn cache_bytes(rank: usize) -> usize {
    (size_of::<num_complex::Complex64>() << rank) + 128
}

impl Plan {
    pub(super) fn fits(&self, budget: f64, workspace: usize) -> bool {
        let retained = self
            .merges
            .iter()
            .find(|m| m.cache == Cache::CurrentKey)
            .map_or(0, |m| cache_bytes(m.axes.len()));
        self.work < budget && self.peak + retained <= workspace
    }
}

struct Graph {
    neighbors: Vec<Vec<usize>>,
    edge_count: usize,
}

impl Graph {
    fn new(leaves: &[Leaf]) -> Self {
        let edge_count = leaves
            .iter()
            .flat_map(|l| &l.axes)
            .max()
            .map_or(0, |&e| e + 1);
        let mut owner = vec![None; edge_count];
        let mut neighbors = vec![Vec::<usize>::new(); leaves.len()];
        for (i, l) in leaves.iter().enumerate() {
            for &e in &l.axes {
                if let Some(j) = owner[e].replace(i) {
                    neighbors[i].push(j);
                    neighbors[j].push(i);
                }
            }
        }
        Self {
            neighbors,
            edge_count,
        }
    }

    fn split(&self, vertices: &[usize], rng: &mut StdRng) -> (i32, Vec<usize>, Vec<usize>) {
        let n = vertices.len();
        // Grow from a random vertex and try prefix cuts along a breadth-first traversal.
        // Score edges between children and edges leaving each child for its parent.
        let mut side = vec![2u8; self.neighbors.len()];
        for &v in vertices {
            side[v] = 0;
        }
        let total_external: i32 = vertices
            .iter()
            .map(|&v| self.neighbors[v].iter().filter(|&&w| side[w] == 2).count() as i32)
            .sum();
        let score = |cut: i32, exterior: i32, size: usize| {
            4 * cut
                + 2 * exterior.max(total_external - exterior)
                + (6 * size.abs_diff(n - size) / n) as i32
        };
        let mut start = vertices.to_vec();
        start.shuffle(rng);
        let mut traversal = Vec::with_capacity(n);
        let mut queue = VecDeque::new();
        for v in start {
            if side[v] != 0 {
                continue;
            }
            side[v] = 1;
            queue.push_back(v);
            while let Some(v) = queue.pop_front() {
                traversal.push(v);
                for &w in &self.neighbors[v] {
                    if side[w] == 0 {
                        side[w] = 1;
                        queue.push_back(w);
                    }
                }
            }
        }
        for &v in vertices {
            side[v] = 0;
        }
        let minimum = n.div_ceil(4);
        let mut cut = 0;
        let mut ext = 0;
        let mut best = (i32::MAX, 0);
        for (i, &v) in traversal.iter().enumerate() {
            for &w in &self.neighbors[v] {
                match side[w] {
                    0 => cut += 1,
                    1 => cut -= 1,
                    _ => ext += 1,
                }
            }
            side[v] = 1;
            let size = i + 1;
            if (minimum..=n - minimum).contains(&size) {
                best = best.min((score(cut, ext, size), size));
            }
        }
        let mut size = best.1;
        for (j, &v) in traversal.iter().enumerate() {
            side[v] = u8::from(j < size);
        }
        cut = 0;
        ext = 0;
        for &v in &traversal[..size] {
            for &w in &self.neighbors[v] {
                match side[w] {
                    0 => cut += 1,
                    2 => ext += 1,
                    _ => (),
                }
            }
        }
        // Allow an uphill move inside a pass, then keep its lowest-cost
        // prefix. This lets adjacent vertices move together across the cut.
        for _ in 0..3 {
            traversal.shuffle(rng);
            let mut locked = vec![false; side.len()];
            let mut moves = Vec::with_capacity(n);
            let mut accepted = (score(cut, ext, size), 0, cut, ext, size);
            for _ in 0..n {
                let next = traversal
                    .iter()
                    .filter(|&&v| !locked[v])
                    .filter_map(|&v| {
                        let from = side[v];
                        let adding = from == 0;
                        let nsize = if adding { size + 1 } else { size - 1 };
                        if !(minimum..=n - minimum).contains(&nsize) {
                            return None;
                        }
                        let mut nc = cut;
                        let mut ne = ext;
                        for &w in &self.neighbors[v] {
                            if side[w] == 2 {
                                ne += if adding { 1 } else { -1 };
                            } else {
                                nc += if side[w] == from { 1 } else { -1 };
                            }
                        }
                        Some((score(nc, ne, nsize), v, nc, ne, nsize))
                    })
                    .min_by_key(|x| x.0);
                let Some((val, v, nc, ne, ns)) = next else {
                    break;
                };
                locked[v] = true;
                side[v] ^= 1;
                moves.push(v);
                cut = nc;
                ext = ne;
                size = ns;
                if val < accepted.0 {
                    accepted = (val, moves.len(), cut, ext, size);
                }
            }
            for &v in &moves[accepted.1..] {
                side[v] ^= 1;
            }
            (_, _, cut, ext, size) = accepted;
            if accepted.1 == 0 {
                break;
            }
        }
        let (left, right) = traversal.into_iter().partition(|&v| side[v] == 1);
        (score(cut, ext, size), left, right)
    }

    fn tree(&self, vertices: &[usize], path: &mut Vec<(usize, usize)>, rng: &mut StdRng) -> usize {
        if let [v] = vertices {
            return *v;
        }
        let (_, left, right) = (0..if vertices.len() >= 12 { 4 } else { 1 })
            .map(|_| self.split(vertices, rng))
            .min_by_key(|x| x.0)
            .unwrap();
        let a = self.tree(&left, path, rng);
        let b = self.tree(&right, path, rng);
        let id = self.neighbors.len() + path.len();
        path.push((a, b));
        id
    }
}

fn outer(a: &[usize], b: &[usize]) -> Vec<usize> {
    a.iter()
        .filter(|e| !b.contains(e))
        .chain(b.iter().filter(|e| !a.contains(e)))
        .copied()
        .collect()
}

fn local_work(a: usize, b: usize, out: usize) -> f64 {
    2f64.powi(((a + b + out) / 2) as i32)
        + 2. * (2f64.powi(a as i32) + 2f64.powi(b as i32) + 2f64.powi(out as i32))
}

// Reassociate three adjacent subtrees. Their common exterior is invariant,
// so only the two local contractions need to be repriced.
fn refine(mut axes: Vec<Vec<usize>>, path: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let base = axes.len();
    let mut children = path.to_vec();
    for &(a, b) in path {
        axes.push(outer(&axes[a], &axes[b]));
    }
    for _ in 0..4 {
        let mut changed = false;
        for parent in (0..children.len()).rev() {
            let (left, right) = children[parent];
            let result = axes[base + parent].len();
            for (node, sibling) in [(left, right), (right, left)] {
                if node < base {
                    continue;
                }
                let (a, b) = children[node - base];
                let cost = |x, y, z, m| local_work(x, y, m) + local_work(m, z, result);
                let mut best = cost(
                    axes[a].len(),
                    axes[b].len(),
                    axes[sibling].len(),
                    axes[node].len(),
                );
                let mut choice = None;
                for (x, z) in [(a, b), (b, a)] {
                    let xy = outer(&axes[x], &axes[sibling]);
                    let cand = cost(axes[x].len(), axes[sibling].len(), axes[z].len(), xy.len());
                    if cand < best {
                        best = cand;
                        choice = Some((x, z, xy));
                    }
                }
                if let Some((x, z, xy)) = choice {
                    axes[node] = xy;
                    children[node - base] = (x, sibling);
                    children[parent] = (node, z);
                    changed = true;
                    break;
                }
            }
        }
        if !changed {
            break;
        }
    }
    postorder(base, &children)
}

fn postorder(base: usize, children: &[(usize, usize)]) -> Vec<(usize, usize)> {
    fn emit(
        id: usize,
        base: usize,
        children: &[(usize, usize)],
        out: &mut Vec<(usize, usize)>,
    ) -> usize {
        if id < base {
            return id;
        }
        let (a, b) = children[id - base];
        let a = emit(a, base, children, out);
        let b = emit(b, base, children, out);
        out.push((a, b));
        base + out.len() - 1
    }
    let mut out = Vec::with_capacity(children.len());
    emit(base + children.len() - 1, base, children, &mut out);
    out
}

// Retain one subtree while visiting all assignments that agree on its cuts.
// Choosing by subtree work also counts contractions below the retained result.
fn choose_reuse(leaves: &[Leaf], plan: &mut Plan, workspace: usize) {
    let slices = 1usize << plan.cuts.len();
    let mut nodes: Vec<_> = leaves
        .iter()
        .map(|l| {
            let mut mask = 0u128;
            for (bit, edge) in plan.cuts.iter().enumerate() {
                if l.axes.contains(edge) {
                    mask |= 1 << bit;
                }
            }
            (mask, l.axes.len() - mask.count_ones() as usize, 0.0)
        })
        .collect();
    let mut best = None;
    let mut saving = 0.0;
    for (i, m) in plan.merges.iter_mut().enumerate() {
        let (ma, a, wa) = nodes[m.left];
        let (mb, b, wb) = nodes[m.right];
        m.mask = ma | mb;
        let rank = m.axes.len();
        let work = wa + wb + local_work(a, b, rank) + 250.;
        nodes.push((m.mask, rank, work));
        let keys = 1usize << m.mask.count_ones();
        let saved = (slices - keys) as f64 * work;
        if saved > saving && cache_bytes(rank) <= workspace.saturating_sub(plan.peak) {
            best = Some(i);
            saving = saved;
        }
    }
    if let Some(i) = best {
        plan.work -= saving;
        plan.merges[i].cache = Cache::CurrentKey;
    }
}

fn price(
    leaves: &[Leaf],
    path: &[(usize, usize)],
    edge_count: usize,
    max_cuts: usize,
    initial_cuts: &[usize],
    budget: f64,
    workspace: usize,
) -> Option<Plan> {
    let mut cuts = initial_cuts.to_vec();
    let mut removed = vec![false; edge_count];
    for &edge in &cuts {
        removed[edge] = true;
    }
    // Estimate in floating point so a rejected tree never allocates exponential storage.
    loop {
        let mut axes: Vec<Vec<usize>> = leaves
            .iter()
            .map(|l| l.axes.iter().copied().filter(|&e| !removed[e]).collect())
            .collect();
        let bytes = |rank| 16. * 2f64.powi(rank as i32);
        let mut peak: Vec<_> = axes.iter().map(|v| bytes(v.len())).collect();
        let mut work = 0.;
        let mut fits = true;
        for &(a, b) in path {
            let (la, lb) = (&axes[a], &axes[b]);
            let out = outer(la, lb);
            let shared = (la.len() + lb.len() - out.len()) / 2;
            let (ba, bb, bo) = (bytes(la.len()), bytes(lb.len()), bytes(out.len()));
            let local = 2. * (ba + bb) + bo;
            let p = peak[a].max(ba + peak[b]).max(local);
            if p > workspace as f64 || out.len() > MAX_RANK {
                fits = false;
            }
            work += 250. + (ba + bb + bo) / 8. + 2f64.powi((out.len() + shared) as i32);
            axes.push(out);
            peak.push(p);
        }
        let work = work * (1usize << cuts.len()) as f64;
        // The uncut cost is a lower bound. Slicing can halve a local
        // contraction's size per bit, but creates at least two different
        // inputs wherever that bit is used. Once sliced, independent-slice
        // work can exceed the cutoff even when reuse makes the tree viable.
        if cuts.is_empty() && work >= budget {
            return None;
        }
        if fits && peak.last().is_some_and(|&p| p <= workspace as f64) {
            let merges = path
                .iter()
                .zip(axes.into_iter().skip(leaves.len()))
                .map(|(&(left, right), axes)| Merge {
                    left,
                    right,
                    axes,
                    mask: 0,
                    cache: Cache::None,
                })
                .collect();
            let mut plan = Plan {
                work,
                cuts,
                merges,
                peak: *peak.last()? as usize,
            };
            if !plan.cuts.is_empty() {
                choose_reuse(leaves, &mut plan, workspace);
            }
            return (plan.work < budget).then_some(plan);
        }
        if cuts.len() == max_cuts {
            return None;
        }
        // A right subtree executes while its left sibling is still live.
        // Charge that reserve to descendants to identify the actual crowded merge.
        let mut votes = vec![0.; edge_count];
        let mut allowance = vec![workspace as f64; axes.len()];
        for (j, &(a, b)) in path.iter().enumerate().rev() {
            let i = leaves.len() + j;
            let (ba, bb, bo) = (
                bytes(axes[a].len()),
                bytes(axes[b].len()),
                bytes(axes[i].len()),
            );
            allowance[a] = allowance[i];
            allowance[b] = allowance[i] - ba;
            if 2. * (ba + bb) + bo > allowance[i] || axes[i].len() > MAX_RANK {
                for (id, weight) in [(a, ba), (b, bb), (i, bo)] {
                    for &e in &axes[id] {
                        votes[e] += weight;
                    }
                }
            }
            if ba + peak[b] > allowance[i] {
                for &e in &axes[a] {
                    votes[e] += ba;
                }
            }
        }
        let (edge, vote) = votes.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1))?;
        if *vote == 0. {
            return None;
        }
        removed[edge] = true;
        cuts.push(edge);
    }
}

pub(super) fn search(leaves: &[Leaf], budget: f64, workspace: usize) -> Option<Plan> {
    search_with_cut_limit(leaves, budget, workspace, 8)
}

pub(super) fn search_with_cut_limit(
    leaves: &[Leaf],
    mut budget: f64,
    workspace: usize,
    max_cuts: usize,
) -> Option<Plan> {
    // Reserve a fraction of the estimated fallback cost for the partition search.
    // Vertex-move refinement checks O(n²) candidates per trial. Cap the
    // number of trials on larger networks before building any orders.
    let trial_charge = 250.0 * (leaves.len() as f64).powi(2);
    let trials = ((0.04 * budget / trial_charge) as usize).min(48);
    if trials == 0 || leaves.is_empty() {
        return None;
    }
    budget -= trials as f64 * trial_charge;
    let graph = Graph::new(leaves);
    let vertices = (0..leaves.len()).collect::<Vec<_>>();
    let mut rng = StdRng::seed_from_u64(42);
    let mut best = None;
    let full_axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
    for _ in 0..trials {
        let mut path = Vec::with_capacity(leaves.len() - 1);
        graph.tree(&vertices, &mut path, &mut rng);
        let path = refine(full_axes.clone(), &path);
        if let Some(p) = price(
            leaves,
            &path,
            graph.edge_count,
            max_cuts,
            &[],
            budget,
            workspace,
        ) {
            budget = p.work;
            best = Some(p);
        }
    }
    let winner = best?;
    if winner.cuts.is_empty() {
        return Some(winner);
    }
    // Cutting an index changes the dimensions of both operands. Revisit
    // the winning tree at those dimensions, keeping its cuts and limits.
    let axes: Vec<Vec<usize>> = leaves
        .iter()
        .map(|l| {
            l.axes
                .iter()
                .copied()
                .filter(|edge| !winner.cuts.contains(edge))
                .collect()
        })
        .collect();
    let path = winner
        .merges
        .iter()
        .map(|m| (m.left, m.right))
        .collect::<Vec<_>>();
    let mut path = refine(axes.clone(), &path);
    let mut best = winner;
    for attempt in 0..=4 {
        if attempt > 0 {
            let Some(next) = window::refine(axes.clone(), &path) else {
                break;
            };
            path = next;
        }
        if let Some(p) = price(
            leaves,
            &path,
            graph.edge_count,
            best.cuts.len(),
            &best.cuts,
            best.work,
            workspace,
        ) {
            best = p;
        }
    }
    Some(best)
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    #[test]
    fn reuse_can_admit_a_tree_only_when_its_retained_result_fits() {
        // Two scalar dot products. Fixing edge 1 repeats the other dot
        // product twice, so retaining it saves exactly one merge.
        let leaves = [0, 0, 1, 1].map(|edge| Leaf {
            axes: vec![edge],
            mask: 0,
            values: vec![Complex64::ONE; 2],
        });
        let path = [(0, 1), (2, 3), (4, 5)];
        let attempt = |budget, workspace| price(&leaves, &path, 2, 1, &[1], budget, workspace);
        // Independent slices cost 1552, the cached tree costs 1290.
        assert!(attempt(1400., 144).is_none());
        assert!(attempt(1290., 512).is_none());
        let plan = attempt(1400., 512).unwrap();
        assert_eq!(plan.work, 1290.);
        let footprint = plan.peak + size_of::<Complex64>() + 128;
        assert!(plan.fits(1400., footprint));
        assert!(!plan.fits(1400., footprint - 1));
        assert!(!plan.fits(plan.work, footprint));
        assert_eq!(plan.merges[0].cache, Cache::CurrentKey);
        assert_eq!(
            super::super::contract(leaves.to_vec(), plan),
            Complex64::new(4., 0.)
        );
    }

    #[test]
    fn reordered_ring_matches_direct_sum_over_all_edges() {
        use super::super::tests::tree_macs;
        let leaves: Vec<_> = (0..12)
            .map(|i| Leaf {
                axes: vec![i, (i + 1) % 12],
                mask: 0,
                values: (0..4)
                    .map(|j| {
                        Complex64::new(((i + 2 * j) % 5) as f64 - 2., ((2 * i + j) % 3) as f64 - 1.)
                    })
                    .collect(),
            })
            .collect();
        let mut path: Vec<_> = (0..6).map(|i| (i, i + 6)).collect();
        path.extend([(12, 13), (14, 15), (16, 17), (18, 19), (21, 20)]);
        let next = window::refine(leaves.iter().map(|l| l.axes.clone()).collect(), &path).unwrap();
        let macs =
            |p: &[(usize, usize)]| tree_macs(&leaves, p.iter().copied()).iter().sum::<u128>();
        assert!(macs(&next) < macs(&path));
        let expected: Complex64 = (0usize..1 << 12)
            .map(|assignment| {
                leaves
                    .iter()
                    .map(|l| {
                        let index = l
                            .axes
                            .iter()
                            .fold(0, |v, e| 2 * v + ((assignment >> e) & 1));
                        l.values[index]
                    })
                    .product::<Complex64>()
            })
            .sum();
        assert_ne!(expected, Complex64::ZERO);
        let plan = price(&leaves, &next, 12, 0, &[], 1e12, 64 << 20).unwrap();
        assert_eq!(super::super::contract(leaves, plan), expected);
    }

    #[test]
    #[ignore = "measure the multiplication count of the native graph partitions"]
    fn sycamore_candidate_macs() {
        use super::super::tests::{folded_zero_output, tree_macs};
        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        for depth in [36, 40, 44, 45] {
            let (leaves, _) = folded_zero_output(&circuit, depth);
            let graph = Graph::new(&leaves);
            let vertices: Vec<_> = (0..leaves.len()).collect();
            let mut rng = StdRng::seed_from_u64(42);
            let (before, after): (Vec<u128>, Vec<u128>) = (0..48)
                .map(|_| {
                    let mut path = Vec::with_capacity(leaves.len() - 1);
                    graph.tree(&vertices, &mut path, &mut rng);
                    let path = refine(leaves.iter().map(|l| l.axes.clone()).collect(), &path);
                    let before: u128 = tree_macs(&leaves, path.iter().copied()).iter().sum();
                    let mut path = path;
                    for _ in 0..4 {
                        let Some(next) =
                            window::refine(leaves.iter().map(|l| l.axes.clone()).collect(), &path)
                        else {
                            break;
                        };
                        path = next;
                    }
                    (
                        before,
                        tree_macs(&leaves, path.into_iter()).iter().sum::<u128>(),
                    )
                })
                .unzip();
            for (order, mut counts) in [("initial", before), ("reordered", after)] {
                counts.sort_unstable();
                eprintln!(
                "depth={depth} order={order} trees={} min_macs={} median_macs={} within_work_cap={}",
                counts.len(),
                counts[0],
                (counts[23] + counts[24]) / 2,
                counts.iter().filter(|&&n| n <= 20_000_000_000).count()
            );
            }
        }
    }
}
