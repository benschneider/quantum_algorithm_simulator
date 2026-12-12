//! Recursively separate a closed network, then price cuts on that same tree.
use super::{
    plan::{Cache, Merge, MAX_RANK},
    Leaf,
};
use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
use std::collections::VecDeque;
#[cfg(test)]
mod coarsen;
#[cfg(test)]
mod cut_restoration;
#[cfg(test)]
mod diffusion;
#[cfg(all(test, not(target_arch = "wasm32")))]
mod distance_split;
#[cfg(all(test, not(target_arch = "wasm32")))]
mod distance_split_cost;
mod interval;
#[cfg(test)]
mod local_budget;
mod memo;
#[cfg(not(target_arch = "wasm32"))]
mod relocate;
#[cfg(test)]
mod reuse_bounds;
#[cfg(test)]
pub(super) use reuse_bounds::second_slot;
mod window;

const CUT_WINDOW_PASSES: usize = 4;
const MAX_TRIALS: usize = 48;

#[derive(Clone)]
pub(super) struct Plan {
    pub cuts: Vec<usize>,
    pub merges: Vec<Merge>,
    pub peak: usize,
    // Larger of execution payload (tree, retained entries and cache) and planning scratch.
    pub workspace_bytes: usize,
    // Sequential tree refinements can change the execution peak after the search ran.
    pub planning_bytes: usize,
    pub work: f64,
}

const CACHE_ENTRY_OVERHEAD: usize = 128;

fn cache_bytes(rank: usize) -> usize {
    (size_of::<num_complex::Complex64>() << rank) + CACHE_ENTRY_OVERHEAD
}

impl Plan {
    fn with_planning_bytes(mut self, bytes: usize) -> Self {
        self.planning_bytes = bytes;
        self.workspace_bytes = self.workspace_bytes.max(bytes);
        self
    }

    pub(super) fn fits(&self, budget: f64, workspace: usize) -> bool {
        self.work < budget && self.workspace_bytes <= workspace
    }
}

#[derive(Clone, Copy)]
enum Balance {
    Balanced,
    Relaxed,
    Adaptive,
}

impl Balance {
    fn minimum(self, n: usize, external: usize, volume: usize) -> usize {
        // The outside edges are open tensor indices. When many edges leave
        // the region, peeling a small cluster can leave nearly the whole
        // boundary on its sibling. Otherwise allow smaller clusters.
        let divisor = match self {
            Self::Balanced => 4,
            Self::Relaxed => 10,
            Self::Adaptive if external * 8 >= volume => 4,
            Self::Adaptive => 12,
        };
        n.div_ceil(divisor)
    }
}

struct Graph {
    balance: Balance,
    #[cfg(test)]
    traversal_rank: Option<Vec<usize>>,
    #[cfg(test)]
    diffuse_order: bool,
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
            #[cfg(test)]
            diffuse_order: false,
            #[cfg(test)]
            traversal_rank: None,
            balance: Balance::Balanced,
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
        #[cfg(test)]
        if self.diffuse_order && n >= 12 {
            diffusion::reorder(&self.neighbors, &side, &mut traversal);
        }
        #[cfg(test)]
        if let Some(rank) = &self.traversal_rank {
            traversal.sort_unstable_by_key(|&v| rank[v]);
        }
        let volume = if matches!(self.balance, Balance::Adaptive) {
            vertices.iter().map(|&v| self.neighbors[v].len()).sum()
        } else {
            0
        };
        let minimum = self.balance.minimum(n, total_external as usize, volume);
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

    fn orders<'a>(
        &'a self,
        axes: &'a [Vec<usize>],
        trials: usize,
    ) -> impl Iterator<Item = Vec<(usize, usize)>> + 'a {
        let vertices = (0..axes.len()).collect::<Vec<_>>();
        let mut rng = StdRng::seed_from_u64(42);
        (0..trials).map(move |_| {
            let mut path = Vec::with_capacity(axes.len() - 1);
            self.tree(&vertices, &mut path, &mut rng);
            refine(axes.to_vec(), &path)
        })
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
    postorder_from(base, children, base + children.len() - 1)
}

fn postorder_from(base: usize, children: &[(usize, usize)], root: usize) -> Vec<(usize, usize)> {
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
    emit(root, base, children, &mut out);
    out
}

// During the first visit the entry is empty. On later visits the evaluator
// returns the entry immediately, skipping every allocation inside its subtree.
// One downward pass prices each possible entry in both situations.
fn retained_peaks(
    path: &[(usize, usize)],
    axes: &[Vec<usize>],
    peaks: &[f64],
    local: &[usize],
) -> Vec<usize> {
    let bytes = |node: usize| size_of::<num_complex::Complex64>() << axes[node].len();
    let leaves = axes.len() - path.len();
    let mut held = vec![0usize; axes.len()];
    let mut outside = vec![0usize; axes.len()];
    let mut result = vec![0usize; path.len()];
    for (i, &(a, b)) in path.iter().enumerate().rev() {
        let node = leaves + i;
        let start = held[node];
        let entry = bytes(node);
        // Prepacking a retained value may briefly need its original and
        // reordered outputs. Old entries are evicted before computing a new key.
        let build = start + (peaks[node] as usize).max(2 * entry);
        // Keep counting the operand at its parent even on hits. This is a
        // conservative bound, including when the parent borrows the entry.
        let reuse = outside[node].max(start + entry) + entry;
        result[i] = build.max(reuse) + CACHE_ENTRY_OVERHEAD;
        let parent = outside[node].max(start + local[i]);
        held[a] = start;
        held[b] = start + bytes(a);
        outside[a] = parent.max(held[b] + peaks[b] as usize);
        outside[b] = parent.max(start + peaks[a] as usize);
    }
    result
}

// Retain one subtree while visiting all assignments that agree on its cuts.
// Choosing by subtree work also counts contractions below the retained result.
fn choose_reuse(leaves: &[Leaf], plan: &mut Plan, workspace: usize, retained_peaks: &[usize]) {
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
        let independent = plan.peak.saturating_add(cache_bytes(rank));
        let required = retained_peaks
            .get(i)
            .map_or(independent, |&peak| peak.min(independent));
        if saved > saving && required <= workspace {
            best = Some((i, required));
            saving = saved;
        }
    }
    if let Some((i, required)) = best {
        plan.workspace_bytes = required;
        plan.work -= saving;
        plan.merges[i].cache = Cache::CurrentKey;
    }
}

// A final binary cut halves only the incident buffers. Discard cuts that
// cannot fit even the two packed operands and the result of a single merge.
// The regular pricing pass then checks held siblings, reuse and the work limit.
fn final_cut_candidates(
    path: &[(usize, usize)],
    axes: &[Vec<usize>],
    votes: &[f64],
    workspace: f64,
) -> Vec<usize> {
    let mut ranked: Vec<_> = (0..votes.len()).filter(|&e| votes[e] > 0.).collect();
    let leaves = axes.len() - path.len();
    for (j, &(a, b)) in path.iter().enumerate() {
        let out = &axes[leaves + j];
        if out.len() > MAX_RANK {
            ranked.retain(|e| out.contains(e));
        }
        let buffers = [(&axes[a], 32.), (&axes[b], 32.), (out, 16.)]
            .map(|(row, entry)| (row, entry * 2f64.powi(row.len() as i32)));
        let excess = buffers.iter().map(|(_, size)| size).sum::<f64>() - workspace;
        if excess > 0. {
            ranked.retain(|e| {
                buffers
                    .iter()
                    .filter(|(row, _)| row.contains(e))
                    .map(|(_, size)| 0.5 * size)
                    .sum::<f64>()
                    >= excess
            });
        }
        if ranked.is_empty() {
            break;
        }
    }
    ranked.sort_unstable_by(|&a, &b| votes[b].total_cmp(&votes[a]).then(b.cmp(&a)));
    ranked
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
    price_tree::<false>(
        leaves,
        path,
        edge_count,
        max_cuts,
        initial_cuts,
        budget,
        workspace,
    )
}

// The greedy search uses a monotone two-copy bound. Once the cuts are
// fixed, deleting axes can no longer change which operand needs a pack.
fn price_tree<const FIXED_LAYOUT: bool>(
    leaves: &[Leaf],
    path: &[(usize, usize)],
    edge_count: usize,
    max_cuts: usize,
    initial_cuts: &[usize],
    budget: f64,
    workspace: usize,
) -> Option<Plan> {
    price_at_rank::<FIXED_LAYOUT, MAX_RANK>(
        leaves,
        path,
        edge_count,
        max_cuts,
        initial_cuts,
        budget,
        workspace,
    )
}

fn price_at_rank<const FIXED_LAYOUT: bool, const RANK_LIMIT: usize>(
    leaves: &[Leaf],
    path: &[(usize, usize)],
    edge_count: usize,
    max_cuts: usize,
    initial_cuts: &[usize],
    budget: f64,
    workspace: usize,
) -> Option<Plan> {
    debug_assert!(FIXED_LAYOUT || RANK_LIMIT == MAX_RANK);
    debug_assert!(!FIXED_LAYOUT || max_cuts == initial_cuts.len());
    let mut cuts = initial_cuts.to_vec();
    let mut removed = vec![false; edge_count];
    for &edge in &cuts {
        removed[edge] = true;
    }
    // Estimate in floating point so a rejected tree never allocates exponential storage.
    loop {
        let remaining = max_cuts.saturating_sub(cuts.len());
        let recoverable_peak = workspace as f64 * 2f64.powi(remaining as i32);
        let mut axes: Vec<Vec<usize>> = leaves
            .iter()
            .map(|l| l.axes.iter().copied().filter(|&e| !removed[e]).collect())
            .collect();
        let bytes = |rank| 16. * 2f64.powi(rank as i32);
        let mut peak: Vec<_> = axes.iter().map(|v| bytes(v.len())).collect();
        let mut work = 0.;
        let mut fits = true;
        let mut locals = Vec::new();
        for &(a, b) in path {
            let (la, lb) = (&axes[a], &axes[b]);
            let out = outer(la, lb);
            let shared = (la.len() + lb.len() - out.len()) / 2;
            let (ba, bb, bo) = (bytes(la.len()), bytes(lb.len()), bytes(out.len()));
            let local = if FIXED_LAYOUT {
                if la.len().max(lb.len()).max(out.len()) > RANK_LIMIT {
                    return None;
                }
                let (pack_a, pack_b) = super::super::evaluate::operand_pack_bytes(la, lb);
                let (pack_a, pack_b) = (pack_a as f64, pack_b as f64);
                // The evaluator consumes its two intermediate sources in
                // order. Input rows are borrowed and remain resident. Any
                // packed cache entry is charged separately by choose_reuse.
                let held_a = if a < leaves.len() { pack_a } else { 0. };
                let held_b = if b < leaves.len() { pack_b } else { 0. };
                ba + bb + pack_a.max(held_a + pack_b).max(held_a + held_b + bo)
            } else {
                2. * (ba + bb) + bo
            };
            if FIXED_LAYOUT {
                locals.push(local as usize);
            }
            let p = peak[a].max(ba + peak[b]).max(local);
            if p > workspace as f64 || out.len() > RANK_LIMIT {
                // Each remaining binary cut can at most halve a tensor. The
                // same bound holds for sums of live tensors and their peak.
                if p > recoverable_peak || out.len() > RANK_LIMIT + remaining {
                    return None;
                }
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
            let retained = if FIXED_LAYOUT && !cuts.is_empty() {
                retained_peaks(path, &axes, &peak, &locals)
            } else {
                Vec::new()
            };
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
                workspace_bytes: *peak.last()? as usize,
                planning_bytes: 0,
            };
            if !plan.cuts.is_empty() {
                choose_reuse(leaves, &mut plan, workspace, &retained);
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
            if 2. * (ba + bb) + bo > allowance[i] || axes[i].len() > RANK_LIMIT {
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
        if remaining == 1 {
            return final_cut_candidates(path, &axes, &votes, workspace as f64)
                .into_iter()
                .find_map(|edge| {
                    cuts.push(edge);
                    let plan = price(leaves, path, edge_count, max_cuts, &cuts, budget, workspace);
                    cuts.pop();
                    plan
                });
        }
        let (edge, vote) = votes.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1))?;
        if *vote == 0. {
            return None;
        }
        removed[edge] = true;
        cuts.push(edge);
    }
}

fn trial_charge(leaves: usize) -> f64 {
    250.0 * (leaves as f64).powi(2)
}

// For a fixed unsliced tree the two children are independent until their
// parent runs. Minimize its peak bottom up, keeping the old order on ties.
// After k binary cuts no live buffer can shrink by more than a factor of 2^k.
fn orient_for_memory(
    leaves: &[Leaf],
    path: &mut [(usize, usize)],
    max_cuts: usize,
    workspace: usize,
) -> bool {
    let limit = workspace as f64 * 2f64.powi(max_cuts as i32);
    let bytes = |rank: usize| 16. * 2f64.powi(rank as i32);
    let mut axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
    let mut peaks: Vec<_> = axes.iter().map(|row| bytes(row.len())).collect();
    let mut changed = false;
    for pair in path {
        let (a, b) = *pair;
        let out = outer(&axes[a], &axes[b]);
        let (ba, bb) = (bytes(axes[a].len()), bytes(axes[b].len()));
        let local = 2. * (ba + bb) + bytes(out.len());
        let left = peaks[a].max(ba + peaks[b]).max(local);
        let right = peaks[b].max(bb + peaks[a]).max(local);
        let peak = left.min(right);
        if peak > limit || out.len() > MAX_RANK + max_cuts {
            return false;
        }
        if right < left {
            *pair = (b, a);
            changed = true;
        }
        peaks.push(peak);
        axes.push(out);
    }
    changed
}

fn partition_trials(leaves: usize, budget: f64) -> usize {
    ((0.04 * budget / trial_charge(leaves)) as usize).min(MAX_TRIALS)
}

pub(super) fn search(leaves: &[Leaf], budget: f64, workspace: usize) -> Option<Plan> {
    search_charged(leaves, budget, workspace).map(|(plan, _)| plan)
}

pub(super) fn search_charged(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
) -> Option<(Plan, f64)> {
    let (plan, remaining) = memo::search(leaves, budget, workspace)?;
    Some(finish_readout(leaves, budget, workspace, plan, remaining))
}

pub(super) use memo::clear as clear_memo;

/// Additional layout-search storage for a folded pair (at most two open
/// axes). All other labels have exactly two endpoints. Trial orders store
/// only node pairs; the optimizer forms the full incidence table for one
/// unsliced tree at a time. The last-cut recursion has two bounded tables.
pub(super) fn planning_workspace(leaves: &[Leaf], budget: f64, workspace: usize) -> usize {
    let n = leaves.len();
    let trials = partition_trials(n, budget);
    if n < 2 || trials == 0 {
        return 0;
    }
    let span = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .max()
        .map_or(0, |e| e + 1);
    let ends: usize = leaves.iter().map(|l| l.axes.len()).sum();
    let distinct = ends.div_ceil(2) + 1;
    let word = size_of::<usize>();
    // Original/oriented order pairs, graph lists and DFS/rotation scratch,
    // input-axis clones, nested per-label tables, and call frames.
    let common = word * (n * (4 * trials + 68) + 8 * ends + 4 * span + 512);
    // Vec growth can use twice the number of axes in an intermediate. Price
    // may also retain an incumbent and re-enter once when pricing the last cut.
    let axis_table = 2 * (n + 2) * distinct * word;
    let pricing = (6 * (MAX_RANK + 8) + 18) * n * word;
    // Up to four subset arrays coexist while a ten-leaf DP window is refined.
    let window = if n >= 10 { 4 * 1024 * 8 } else { 0 };
    let interval = interval::Proposal::new(leaves, span, workspace, budget).map_or(0, |p| p.bytes);
    common + (axis_table + window).max(pricing).max(interval)
}

// A bounded group owns its plan and scratch. An additional thread-local copy
// could survive both the numerical contraction and a change of representation.
pub(super) fn attempt(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
    spent: &mut f64,
) -> Option<(Plan, f64)> {
    let (plan, remaining) = partition_attempt(leaves, budget, workspace, 8, spent)?;
    let result = finish_readout(leaves, budget, workspace, plan, remaining);
    *spent = result.1;
    Some(result)
}

fn finish_readout(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
    plan: Plan,
    remaining: f64,
) -> (Plan, f64) {
    let planning_bytes = plan.planning_bytes;
    #[cfg(target_arch = "wasm32")]
    let _ = (leaves, workspace);
    #[cfg(not(target_arch = "wasm32"))]
    let (plan, remaining) = relocate::for_readout(leaves, plan, workspace, remaining);
    #[cfg(all(test, not(target_arch = "wasm32")))]
    let plan = if std::env::var_os("QUANTSIM_DISTANCE_TRIAL").is_some() {
        distance_split::for_readout(leaves, plan, workspace, remaining)
    } else {
        plan
    };
    (plan.with_planning_bytes(planning_bytes), budget - remaining)
}

#[cfg(test)]
pub(super) fn search_with_cut_limit(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
    max_cuts: usize,
) -> Option<Plan> {
    partition_plan(leaves, budget, workspace, max_cuts).map(|(plan, _)| plan)
}

fn partition_plan(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
    max_cuts: usize,
) -> Option<(Plan, f64)> {
    partition_attempt(leaves, budget, workspace, max_cuts, &mut 0.)
}

fn partition_attempt(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
    max_cuts: usize,
    spent: &mut f64,
) -> Option<(Plan, f64)> {
    let (plan, remaining) = partition_search(
        leaves,
        budget,
        workspace,
        max_cuts,
        workspace.saturating_add(workspace / 2),
        spent,
    )?;
    let planning_bytes = plan.planning_bytes;
    let (plan, remaining) = restore_layout_cuts(leaves, plan, workspace, remaining);
    *spent = budget - remaining;
    Some((plan.with_planning_bytes(planning_bytes), remaining))
}

// Revisit one cut at a time on the winning tree. Keeping another axis may
// make matrix packing cheaper or dearer, so compile its actual layout anew.
fn restore_layout_cuts(
    leaves: &[Leaf],
    mut plan: Plan,
    workspace: usize,
    mut remaining: f64,
) -> (Plan, f64) {
    if plan.cuts.is_empty() {
        return (plan, remaining);
    }
    let path: Vec<_> = plan.merges.iter().map(|m| (m.left, m.right)).collect();
    let edges = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .max()
        .map_or(0, |e| e + 1);
    let charge = 250. * path.len() as f64;
    if charge <= 0.01 * plan.work && plan.work < remaining - charge {
        remaining -= charge;
        if let Some(repriced) = price_tree::<true>(
            leaves,
            &path,
            edges,
            plan.cuts.len(),
            &plan.cuts,
            plan.work - charge,
            workspace,
        ) {
            plan = repriced;
        }
    }
    while !plan.cuts.is_empty() {
        let charge = 250. * (path.len() * plan.cuts.len()) as f64;
        if charge > 0.01 * plan.work || plan.work >= remaining - charge {
            break;
        }
        remaining -= charge;
        let mut ceiling = plan.work - charge;
        let mut best = None;
        for remove in 0..plan.cuts.len() {
            let mut cuts = plan.cuts.clone();
            cuts.remove(remove);
            if let Some(p) =
                price_tree::<true>(leaves, &path, edges, cuts.len(), &cuts, ceiling, workspace)
            {
                ceiling = p.work;
                best = Some(p);
            }
        }
        let Some(p) = best else { break };
        plan = p;
    }
    (plan, remaining)
}

fn partition_search(
    leaves: &[Leaf],
    budget: f64,
    workspace: usize,
    max_cuts: usize,
    planning_cap: usize,
    spent: &mut f64,
) -> Option<(Plan, f64)> {
    // Reserve a fraction of the estimated fallback cost for the partition search.
    // Vertex-move refinement checks O(n²) candidates per trial. Cap the
    // number of trials on larger networks before building any orders.
    let trial_charge = trial_charge(leaves.len());
    let trials = partition_trials(leaves.len(), budget);
    if trials == 0 || leaves.is_empty() {
        *spent = 0.;
        return None;
    }
    let mut remaining = budget - trials as f64 * trial_charge;
    let mut ceiling = remaining;
    let graph = Graph::new(leaves);
    let mut best = None;
    let full_axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
    let mut alternate_orders = Vec::new();
    for path in graph.orders(&full_axes, trials) {
        if let Some(p) = price(
            leaves,
            &path,
            graph.edge_count,
            max_cuts,
            &[],
            ceiling,
            workspace,
        ) {
            ceiling = p.work;
            best = Some(p);
            alternate_orders.clear();
        } else if best.is_none() {
            alternate_orders.push(path);
        }
    }
    if let Some(winner) = best {
        return Some((
            refine_cuts(leaves, graph.edge_count, winner, workspace),
            remaining,
        ));
    }

    let mut planning_bytes = 0;
    if let Some(proposal) = interval::Proposal::new(leaves, graph.edge_count, workspace, budget)
        .filter(|p| p.charge <= remaining)
    {
        // Every primary tree declined. Try one traversal and debit its work
        // even if the subsequent child-order fallback is the one that fits.
        remaining -= proposal.charge;
        planning_bytes = proposal.bytes;
        if let Some(plan) = proposal.try_order(
            leaves,
            &alternate_orders[0],
            max_cuts,
            planning_cap,
            remaining,
        ) {
            return Some((plan.with_planning_bytes(planning_bytes), remaining));
        }
    }

    // Keep the original trees for a possible second pricing pass. Only the
    // order of evaluating children changes in the first rescue search.
    let oriented: Vec<_> = alternate_orders
        .iter()
        .filter_map(|path| {
            let mut order = path.clone();
            orient_for_memory(leaves, &mut order, max_cuts, workspace).then_some(order)
        })
        .collect();
    remaining -= oriented.len() as f64 * trial_charge;
    let best_at = |paths: &[Vec<(usize, usize)>], cap, limit| {
        let mut ceiling = limit;
        let mut best = None;
        for order in paths {
            if let Some(p) = price(leaves, order, graph.edge_count, max_cuts, &[], ceiling, cap) {
                ceiling = p.work;
                best = Some(p);
            }
        }
        best.map(|p| refine_cuts(leaves, graph.edge_count, p, cap))
    };
    let strict = best_at(&oriented, workspace, remaining);
    drop(oriented);

    // The greedy cut choices can change at a higher planning ceiling. Only
    // spend another trial allowance if the fallback can afford it even when
    // the speculative candidate fails. All tensor allocation uses the real cap.
    let charge = alternate_orders.len() as f64 * trial_charge;
    if planning_cap == workspace
        || strict
            .as_ref()
            .is_some_and(|p| charge > 0.04 * p.work || p.work + charge >= remaining)
    {
        *spent = budget - remaining;
        return strict.map(|p| (p.with_planning_bytes(planning_bytes), remaining));
    }
    remaining -= charge;
    *spent = budget - remaining;
    let candidate = best_at(&alternate_orders, planning_cap, remaining)
        .and_then(|p| at_workspace(leaves, graph.edge_count, p, remaining, workspace));
    let plan = match (strict, candidate) {
        (Some(original), Some(candidate)) if candidate.work + charge < original.work => candidate,
        (Some(original), _) => original,
        (None, Some(candidate)) => candidate,
        (None, None) => {
            // Balanced separators may force a wide boundary through two
            // unequal regions. Only retry after every usual order declined.
            // Keep the same rank, slice and workspace limits. Charge the
            // extra search even if it yields no executable tree.
            drop(alternate_orders);
            if trials < MAX_TRIALS {
                return None;
            }
            let mut retry_graph = graph;
            let mut winner = None;
            let mut ceiling = remaining;
            let mut allowance = 0.04 * remaining;
            // Preserve all fixed searches. A shorter adaptive pass can
            // compete only when we can still afford the incumbent. Charge
            // deeper vertex-move recursion even on a failed retry.
            for (balance, count, multiplier) in [
                (Balance::Relaxed, trials, 3.),
                (Balance::Adaptive, trials / 2, 4.),
            ] {
                let unit = multiplier * trial_charge;
                // Once a plan fits, spend at most 1% of its price on
                // alternatives. Shorten the search to fit that allowance.
                let count = if winner.is_some() {
                    count.min((0.01 * ceiling / unit) as usize)
                } else {
                    count
                };
                let charge = unit * count as f64;
                if count == 0
                    || charge > allowance
                    || (winner.is_some() && ceiling + charge >= remaining)
                {
                    break;
                }
                remaining -= charge;
                allowance -= charge;
                *spent = budget - remaining;
                ceiling = ceiling.min(remaining);
                retry_graph.balance = balance;
                for path in retry_graph.orders(&full_axes, count) {
                    if let Some(p) = price(
                        leaves,
                        &path,
                        retry_graph.edge_count,
                        max_cuts,
                        &[],
                        ceiling,
                        workspace,
                    ) {
                        ceiling = p.work;
                        winner = Some(p);
                    }
                }
            }
            winner?
        }
    };
    Some((plan.with_planning_bytes(planning_bytes), remaining))
}

fn at_workspace(
    leaves: &[Leaf],
    edges: usize,
    plan: Plan,
    budget: f64,
    workspace: usize,
) -> Option<Plan> {
    if plan.fits(budget, workspace) {
        return Some(plan);
    }
    // The looser search assumed two copies of every operand. Its cuts and
    // traversal are now fixed, so check the actual packs and select a cache
    // that fits the execution limit, even if the old tree peak exceeded it.
    let path: Vec<_> = plan.merges.iter().map(|m| (m.left, m.right)).collect();
    price_tree::<true>(
        leaves,
        &path,
        edges,
        plan.cuts.len(),
        &plan.cuts,
        budget,
        workspace,
    )
}

fn refine_cuts(leaves: &[Leaf], edges: usize, winner: Plan, workspace: usize) -> Plan {
    if winner.cuts.is_empty() {
        return winner;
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
    for attempt in 0..=CUT_WINDOW_PASSES {
        if attempt > 0 {
            let Some(next) = window::refine(axes.clone(), &path) else {
                break;
            };
            path = next;
        }
        if let Some(p) = price(
            leaves,
            &path,
            edges,
            best.cuts.len(),
            &best.cuts,
            best.work,
            workspace,
        ) {
            best = p;
        }
    }
    best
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
        // A looser discovery budget may have paid for a cache that will not
        // fit at execution. Recheck both limits after dropping that cache.
        // The unsliced dot product borrows two 32-byte rows and returns a scalar.
        // At the smaller limit it fits exactly if the retained entry is released.
        let tight_cap = 2 * 32 + 16;
        assert!(at_workspace(&leaves, 2, plan.clone(), 2_000., tight_cap - 1).is_none());
        let tight = at_workspace(&leaves, 2, plan.clone(), 2_000., tight_cap).unwrap();
        assert_eq!(tight.peak, tight_cap);
        assert!(tight.fits(2_000., tight_cap));
        assert_eq!(
            super::super::contract(leaves.to_vec(), tight),
            Complex64::new(4., 0.)
        );
        assert!(at_workspace(&leaves, 2, plan.clone(), 1_400., plan.peak).is_none());
        let uncached = at_workspace(&leaves, 2, plan.clone(), 2_000., plan.peak).unwrap();
        assert!(uncached.fits(2_000., plan.peak));
        assert_eq!(uncached.work, 1552.);
        assert_eq!(
            super::super::contract(leaves.to_vec(), uncached),
            Complex64::new(4., 0.)
        );
        assert_eq!(
            super::super::contract(leaves.to_vec(), plan),
            Complex64::new(4., 0.)
        );
    }

    #[test]
    fn retained_entry_reuses_its_build_space_with_either_visit_order() {
        let leaves =
            [vec![0, 1, 2, 3], vec![1, 2, 3, 4], vec![0, 4, 5], vec![5]].map(|axes| Leaf {
                values: vec![Complex64::ONE; 1 << axes.len()],
                axes,
                mask: 0,
            });
        // Cutting 5 repeats the first matrix product. It needs two 256-byte
        // inputs and a 64-byte output. While filling the sole cache slot,
        // only the slot's overhead is additional. Visiting it second also
        // holds the 64-byte result from the other side of the root.
        for (root, cap) in [((4, 5), 704), ((5, 4), 768)] {
            let path = [(0, 1), (2, 3), root];
            let price_at = |cap| price_tree::<true>(&leaves, &path, 6, 1, &[5], 1e9, cap).unwrap();
            let yes = price_at(cap);
            let no = price_at(cap - 1);
            assert_eq!(yes.merges[0].cache, Cache::CurrentKey);
            assert_eq!(no.merges[0].cache, Cache::None);
            assert_eq!(yes.workspace_bytes, cap);
            assert!(yes.fits(1e9, cap) && !yes.fits(1e9, cap - 1));
            assert!(yes.work < no.work);
            assert_eq!(
                super::super::contract(leaves.to_vec(), yes),
                Complex64::new(64., 0.)
            );
        }
    }

    #[test]
    fn a_final_cut_fits_at_the_exact_workspace_limit() {
        let leaf = Leaf {
            axes: vec![0],
            values: vec![Complex64::ONE, Complex64::I],
            mask: 0,
        };
        let leaves = vec![leaf.clone(), leaf];
        // The uncut dot product needs 144 bytes; fixing the shared binary
        // index reduces both packed operands to scalars and needs 80 bytes.
        let path = [(0, 1)];
        let fit = |limit| price(&leaves, &path, 1, 1, &[], 1e9, limit);
        assert!(fit(79).is_none());
        let plan = fit(80).unwrap();
        assert_eq!(plan.peak, 80);
        assert_eq!(plan.cuts, vec![0]);
        assert_eq!(super::super::contract(leaves, plan), Complex64::ZERO);
    }

    #[test]
    fn fixed_layout_charges_the_held_sibling_and_drops_a_redundant_cut() {
        // Two independent dots followed by a scalar product. Each dot
        // borrows its two input rows. The right dot holds the left scalar.
        let axes: Vec<_> = (0..14).collect();
        let other: Vec<_> = (14..28).collect();
        let leaves = [axes.clone(), axes, other.clone(), other].map(|axes| Leaf {
            axes,
            mask: 0,
            values: vec![Complex64::ONE; 16384],
        });
        let path = [(0, 1), (2, 3), (4, 5)];
        let cap = (2 * 16384 + 2) * size_of::<Complex64>();
        let fit = |limit| price_tree::<true>(&leaves, &path, 28, 0, &[], 1e12, limit);
        assert!(fit(cap - 1).is_none());
        let p = fit(cap).unwrap();
        assert_eq!(p.peak, cap);
        let sliced = price_tree::<true>(&leaves, &path, 28, 1, &[0], 1e12, cap).unwrap();
        let tight = sliced.work + 1.;
        let (unchanged, available) = restore_layout_cuts(&leaves, sliced.clone(), cap, tight);
        assert_eq!(unchanged.cuts, sliced.cuts);
        assert_eq!(available, tight);
        let (restored, available) = restore_layout_cuts(&leaves, sliced, cap, 1e12);
        assert_eq!(available, 1e12 - 500. * path.len() as f64);
        assert!(restored.cuts.is_empty());
        assert_eq!(restored.peak, p.peak);
        assert_eq!(
            super::super::contract(leaves.to_vec(), restored),
            Complex64::new(268435456., 0.)
        );
    }

    #[test]
    fn last_cut_recovers_a_feasible_order_when_the_highest_vote_misses() {
        let axes = [vec![0], vec![1, 2, 3], vec![4], vec![1, 3], vec![0, 2, 4]];
        let leaves = axes.map(|axes| Leaf {
            values: (0..1 << axes.len())
                .map(|i| Complex64::new(i as f64 + 1., 1.))
                .collect(),
            axes,
            mask: 0,
        });
        let path = [(0, 3), (5, 1), (4, 6), (7, 2)];
        let fit = |cuts: &[usize], limit| price(&leaves, &path, 5, 1, cuts, f64::INFINITY, limit);
        assert!(fit(&[2], 448).is_none());
        assert!(fit(&[], 447).is_none());
        let recovered = fit(&[], 448).unwrap();
        assert_eq!(recovered.peak, 448);
        assert!([1, 3].contains(&recovered.cuts[0]));
        let unsliced = fit(&[], 4096).unwrap();
        assert_eq!(
            super::super::contract(leaves.to_vec(), recovered),
            super::super::contract(leaves.to_vec(), unsliced)
        );
    }

    #[test]
    fn fixed_layout_checks_rank_and_workspace_independently() {
        let leaves = [vec![0, 1, 2], vec![0, 1, 2]].map(|axes| Leaf {
            values: vec![Complex64::ONE; 8],
            axes,
            mask: 0,
        });
        let path = [(0, 1)];
        let cap = (8 + 8 + 1) * size_of::<Complex64>();
        assert!(price_at_rank::<true, 2>(&leaves, &path, 3, 0, &[], 1e9, cap).is_none());
        assert!(price_at_rank::<true, 3>(&leaves, &path, 3, 0, &[], 1e9, cap - 1).is_none());
        let plan = price_at_rank::<true, 3>(&leaves, &path, 3, 0, &[], 1e9, cap).unwrap();
        assert_eq!(plan.peak, cap);
        assert_eq!(
            super::super::contract(leaves.to_vec(), plan),
            Complex64::new(8., 0.)
        );
    }

    #[test]
    fn computing_the_larger_subtree_first_preserves_open_output_order() {
        use super::super::outputs::{read_outputs, OUTPUT_BASE};
        // Each subtree retains one open bit. The right subtree has the
        // larger internal contraction, so it should finish first.
        let leaves = [
            vec![0, OUTPUT_BASE, 1],
            vec![1],
            vec![2, 3, 4],
            vec![2, 3, 4, 0, OUTPUT_BASE + 1],
        ]
        .map(|axes| Leaf {
            values: (0..1 << axes.len())
                .map(|n| Complex64::new(1. + n as f64, 1. - 0.25 * n as f64))
                .collect(),
            axes,
            mask: 0,
        });
        let path = [(0, 1), (2, 3), (4, 5)];
        let cost =
            |path: &[(usize, usize)], cap| price(&leaves, path, OUTPUT_BASE + 2, 0, &[], 1e9, cap);
        let original = cost(&path, usize::MAX).unwrap();
        let cap = original.peak - 64; // four complex entries held by the left child
        assert!(cost(&path, cap).is_none());
        let mut order = path;
        assert!(!orient_for_memory(&leaves, &mut order, 0, cap - 1));
        order = path;
        assert!(orient_for_memory(&leaves, &mut order, 0, cap));
        let recovered = cost(&order, cap).unwrap();
        assert_eq!(recovered.peak, cap);
        assert_ne!(
            original.merges.last().unwrap().axes,
            recovered.merges.last().unwrap().axes
        );
        let addresses = [2, 0, 3, 1, 2];
        assert_eq!(
            read_outputs(leaves.to_vec(), &original, 3, &addresses),
            read_outputs(leaves.to_vec(), &recovered, 3, &addresses)
        );
    }

    #[test]
    fn relaxed_balance_can_isolate_a_small_dense_region() {
        // A triangle and a 13-vertex clique share one edge. Every 25% split
        // has to cut the clique. A 10% split can keep both regions intact.
        let mut leaves: Vec<_> = (0..16)
            .map(|_| Leaf {
                axes: Vec::new(),
                mask: 0,
                values: Vec::new(),
            })
            .collect();
        let mut edge = 0;
        for i in 0..16 {
            for j in 0..i {
                if (i < 3) == (j < 3) || (i, j) == (3, 2) {
                    leaves[i].axes.push(edge);
                    leaves[j].axes.push(edge);
                    edge += 1;
                }
            }
        }
        let mut graph = Graph::new(&leaves);
        let vertices: Vec<_> = (0..16).collect();
        let smaller = |g: &Graph| {
            let mut rng = StdRng::seed_from_u64(42);
            (0..MAX_TRIALS)
                .map(|_| g.split(&vertices, &mut rng))
                .min_by_key(|p| p.0)
                .map(|(_, a, b)| a.len().min(b.len()))
                .unwrap()
        };
        assert!(smaller(&graph) >= 4);
        graph.balance = Balance::Relaxed;
        assert_eq!(smaller(&graph), 3);
        graph.balance = Balance::Adaptive;
        assert_eq!(smaller(&graph), 3);
    }

    #[test]
    fn adaptive_balance_uses_local_edge_exposure() {
        // Same vertex count, but one extra external edge crosses the
        // threshold. Parallel indices count separately in both totals.
        assert_eq!(Balance::Adaptive.minimum(48, 23, 192), 4);
        assert_eq!(Balance::Adaptive.minimum(48, 24, 192), 12);
        assert_eq!(Balance::Adaptive.minimum(48, 24, 384), 4);
        assert_eq!(Balance::Adaptive.minimum(2, 0, 0), 1);
    }

    #[test]
    fn refined_grid_plan_is_admitted_under_its_execution_cap() {
        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let (leaves, _) = super::super::tests::folded_zero_output(&circuit, 40);
        let workspace = 14 << 20;
        let (plan, remaining) = partition_plan(&leaves, 20e9, workspace, 8).unwrap();
        assert!(plan.fits(remaining, workspace));
    }

    #[test]
    fn tight_butterfly_search_recovers_the_cirq_amplitude() {
        let circuit = crate::circuits::load_template("butterfly_scrambler_32").unwrap();
        let (leaves, factor) = super::super::tests::folded_zero_output(&circuit, 13);
        let workspace = 20 << 10;
        let (plan, remaining) = partition_plan(&leaves, 20e9, workspace, 8).unwrap();
        assert!(plan.fits(remaining, workspace));
        let amplitude = super::super::contract(leaves, plan) * factor;
        let reference = Complex64::new(-3.2756706746183476e-6, -3.5111475755383462e-6);
        assert!((amplitude - reference).norm() < 1e-12 * reference.norm());
    }

    #[test]
    fn final_cut_recovers_one_trial_butterfly_amplitude() {
        let circuit = crate::circuits::load_template("butterfly_scrambler_32").unwrap();
        let (leaves, factor) = super::super::tests::folded_zero_output(&circuit, 13);
        let workspace = 28 << 10;
        let budget = 37.5 * trial_charge(leaves.len());
        assert_eq!(partition_trials(leaves.len(), budget), 1);
        let plan = search_with_cut_limit(&leaves, budget, workspace, 8).unwrap();
        assert!(plan.fits(budget - trial_charge(leaves.len()), workspace));
        let amplitude = super::super::contract(leaves, plan) * factor;
        // Cirq at the original editor angles, zero input and output.
        let reference = Complex64::new(-3.2756706746183476e-6, -3.5111475755383462e-6);
        assert!((amplitude - reference).norm() < 1e-12 * reference.norm());
    }

    #[test]
    fn last_cut_admission_matches_explicit_binary_cuts_on_small_trees() {
        use rand::Rng;
        let mut rng = StdRng::seed_from_u64(311);
        for _ in 0..40 {
            let n = rng.gen_range(4..=9);
            let mut rows = vec![Vec::new(); n];
            // Start with a cycle, then add parallel or long-range edges.
            for edge in 0..2 * n {
                let a = edge % n;
                let b = if edge < n {
                    (a + 1) % n
                } else {
                    (a + rng.gen_range(1..n)) % n
                };
                rows[a].push(edge);
                rows[b].push(edge);
            }
            let leaves: Vec<_> = rows
                .into_iter()
                .map(|axes| Leaf {
                    values: vec![Complex64::ONE; 1 << axes.len()],
                    axes,
                    mask: 0,
                })
                .collect();
            let mut active: Vec<_> = (0..n).collect();
            let mut path = Vec::new();
            while active.len() > 1 {
                let a = active.swap_remove(rng.gen_range(0..active.len()));
                let b = active.swap_remove(rng.gen_range(0..active.len()));
                active.push(n + path.len());
                path.push((a, b));
            }
            let fit =
                |cuts: &[usize], cap| price(&leaves, &path, 2 * n, 1, cuts, f64::INFINITY, cap);
            let minimum = (0..2 * n)
                .map(|e| fit(&[e], usize::MAX).unwrap().peak)
                .min()
                .unwrap();
            assert!(fit(&[], minimum - 1).is_none());
            assert!(fit(&[], minimum).is_some());
        }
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
    #[ignore = "time native cut pricing on fixed candidate trees"]
    fn sycamore_cut_pricing() {
        use super::super::tests::folded_zero_output;
        use std::hint::black_box;
        use std::time::Instant;

        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        for depth in [29, 44, 53, 81] {
            let (leaves, _) = folded_zero_output(&circuit, depth);
            let graph = Graph::new(&leaves);
            let vertices = (0..leaves.len()).collect::<Vec<_>>();
            let mut rng = StdRng::seed_from_u64(42);
            let orders: Vec<_> = (0..12)
                .map(|_| {
                    let mut path = Vec::new();
                    graph.tree(&vertices, &mut path, &mut rng);
                    refine(leaves.iter().map(|l| l.axes.clone()).collect(), &path)
                })
                .collect();
            for workspace in [16 << 20, 128 << 20] {
                let start = Instant::now();
                let mut accepted = 0;
                let mut selected = Vec::new();
                for repeat in 0..5 {
                    for path in &orders {
                        let plan = black_box(price(
                            &leaves,
                            path,
                            graph.edge_count,
                            8,
                            &[],
                            f64::INFINITY,
                            workspace,
                        ));
                        if let Some(plan) = plan {
                            accepted += 1;
                            if repeat == 0 {
                                selected.push((plan.cuts, plan.peak, plan.work.to_bits()));
                            }
                        }
                    }
                }
                eprintln!("price depth={depth} workspace={workspace} accepted={accepted} seconds={:.6} plans={selected:?}",
                    start.elapsed().as_secs_f64());
            }
        }
    }

    #[test]
    #[ignore = "survey final-cut feasibility across native workspace limits"]
    fn final_cut_workspace_sweep() {
        use super::super::tests::folded_zero_output;

        let mut caps: Vec<_> = (10..27)
            .flat_map(|p| (8..16).map(move |part| part << (p - 3)))
            .collect();
        caps.push(128 << 20);
        for (name, depths) in [
            ("sycamore_sampling_53", &[29, 36, 44, 53, 81][..]),
            ("butterfly_scrambler_32", &[9, 13, 19][..]),
            ("rewired_butterfly", &[9, 13, 19][..]),
        ] {
            let circuit = cut_restoration::sweep_circuit(name);
            for &depth in depths {
                let (leaves, _) = folded_zero_output(&circuit, depth);
                let graph = Graph::new(&leaves);
                let vertices = (0..leaves.len()).collect::<Vec<_>>();
                let mut rng = StdRng::seed_from_u64(42);
                for id in 0..12 {
                    let mut path = Vec::new();
                    graph.tree(&vertices, &mut path, &mut rng);
                    let path = refine(leaves.iter().map(|l| l.axes.clone()).collect(), &path);
                    for &cap in &caps {
                        for limit in [1, 4, 8] {
                            if let Some(p) = price(
                                &leaves,
                                &path,
                                graph.edge_count,
                                limit,
                                &[],
                                f64::INFINITY,
                                cap,
                            ) {
                                println!(
                                    "sweep,{name},{depth},{id},{cap},{limit},{},{},{}",
                                    p.cuts.len(),
                                    p.peak,
                                    p.work
                                );
                            }
                        }
                    }
                }
            }
        }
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
