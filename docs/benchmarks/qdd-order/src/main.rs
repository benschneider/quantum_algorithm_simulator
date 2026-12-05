#[path = "../../../../crates/quantsim_core/examples/qdd_probe/diagram.rs"]
mod diagram;
#[path = "../../entropy-budget/src/qdd.rs"]
mod entropy;
#[path = "../../gate-dominance/src/heap.rs"]
mod heap;
mod phase_graph;
use diagram::Diagram;
use num_complex::Complex64 as C;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
use std::{env, time::Instant};

const PROBE_EDGES: usize = 12;
const NODE_LIMIT: usize = 16_384;
static MEMORY_BUDGET: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(250_000_000);
fn memory_budget() -> usize {
    MEMORY_BUDGET.load(std::sync::atomic::Ordering::Relaxed)
}
type Edge = (usize, usize, i32);
struct Fixture {
    n: usize,
    signs: Vec<bool>,
    edges: Vec<Edge>,
    hub: usize,
    final_h: bool,
}

impl Fixture {
    fn new(name: &str, n: usize, mask: &[u8], seed: u64, final_h: bool) -> Self {
        let bit = |i: usize| mask[i / 8] >> (i % 8) & 1 != 0;
        let mut labels: Vec<_> = (0..n).collect();
        let mut rng = StdRng::seed_from_u64(seed);
        match name {
            "star-high" => labels.reverse(),
            "star-shuffled" | "two-hub" | "chain-shuffled" => labels.shuffle(&mut rng),
            _ => {}
        }
        let mut pairs: Vec<_> = (1..n)
            .map(|i| {
                let parent = match name {
                    "star-low" | "star-high" | "star-shuffled" => 0,
                    "two-hub" => {
                        if i == 1 {
                            0
                        } else {
                            i % 2
                        }
                    }
                    "chain" | "chain-shuffled" => i - 1,
                    "random-tree" | "random-graph" => rng.gen_range(0..i),
                    _ => panic!("unknown layout"),
                };
                (parent, i)
            })
            .collect();
        if name == "random-graph" {
            while pairs.len() < n - 1 + n / 2 {
                let i = rng.gen_range(0..n - 1);
                let j = rng.gen_range(i + 1..n);
                if !pairs.contains(&(i, j)) {
                    pairs.push((i, j));
                }
            }
        }
        let mut signs = vec![false; n];
        for (i, &wire) in labels.iter().enumerate() {
            signs[wire] = bit(i);
        }
        let edges = pairs
            .iter()
            .enumerate()
            .map(|(i, &(x, y))| (labels[x], labels[y], if bit(n + i) { -1 } else { 1 }))
            .collect();
        Self {
            n,
            signs,
            edges,
            hub: labels[0],
            final_h,
        }
    }

    fn degree_order(&self) -> Vec<usize> {
        let mut degree = vec![0usize; self.n];
        for &(a, b, _) in &self.edges {
            degree[a] += 1;
            degree[b] += 1;
        }
        let mut physical: Vec<_> = (0..self.n).rev().collect();
        physical.sort_by_key(|&wire| std::cmp::Reverse(degree[wire]));
        let mut levels = vec![0; self.n];
        for (rank, wire) in physical.into_iter().enumerate() {
            levels[wire] = self.n - 1 - rank;
        }
        levels
    }
    fn adjacency(&self) -> Vec<Vec<usize>> {
        let mut adj = vec![Vec::new(); self.n];
        for &(a, b, _) in &self.edges {
            adj[a].push(b);
            adj[b].push(a);
        }
        adj
    }

    // Refine ordered groups by adjacency to each visited wire. Most recently
    // touched groups go first. Within a group finish short branches first.
    fn refined_order(&self, adj: &[Vec<usize>]) -> Vec<usize> {
        let mut groups: Vec<Vec<usize>> = vec![(0..self.n).collect()];
        let mut remaining: Vec<_> = adj.iter().map(Vec::len).collect();
        let mut touched_at = vec![usize::MAX; self.n];
        let mut levels = vec![0; self.n];
        for level in (0..self.n).rev() {
            let group = &mut groups[0];
            let pivot = (0..group.len())
                .min_by_key(|&i| (remaining[group[i]], group[i]))
                .unwrap();
            let wire = group.swap_remove(pivot);
            levels[wire] = level;
            for &neighbor in &adj[wire] {
                touched_at[neighbor] = level;
                remaining[neighbor] -= 1;
            }
            let mut adjacent = Vec::new();
            let mut others = Vec::new();
            for group in groups {
                let (near, far): (Vec<_>, Vec<_>) =
                    group.into_iter().partition(|&q| touched_at[q] == level);
                if !near.is_empty() {
                    adjacent.push(near);
                }
                if !far.is_empty() {
                    others.push(far);
                }
            }
            adjacent.append(&mut others);
            groups = adjacent;
        }
        levels
    }

    fn frontier_order(&self, mode: &str) -> (&'static str, Vec<usize>) {
        let adj = self.adjacency();
        // A DFS starting at a low-degree wire also gives paths a label-independent order.
        let mut stack = Vec::new();
        let mut seen = vec![false; self.n];
        let mut walk = vec![0; self.n];
        let mut rank = 0;
        let mut starts: Vec<_> = (0..self.n).collect();
        starts.sort_by_key(|&q| (adj[q].len(), q));
        let mut components = 0;
        for start in starts {
            if seen[start] {
                continue;
            }
            components += 1;
            stack.push(start);
            while let Some(q) = stack.pop() {
                if seen[q] {
                    continue;
                }
                seen[q] = true;
                walk[q] = self.n - 1 - rank;
                rank += 1;
                stack.extend(adj[q].iter().rev().copied().filter(|v| !seen[*v]));
            }
        }
        // Score each cut by how many visited wires still touch an unvisited wire.
        // The cumulative count breaks ties between identical worst cuts.
        let score = |levels: &Vec<usize>| {
            let mut remaining: Vec<_> = adj.iter().map(Vec::len).collect();
            let mut wire_at = vec![0; self.n];
            for (q, &l) in levels.iter().enumerate() {
                wire_at[l] = q;
            }
            let (mut active, mut peak, mut sum) = (0usize, 0, 0);
            for &q in wire_at.iter().rev() {
                for &v in &adj[q] {
                    remaining[v] -= 1;
                    if levels[v] > levels[q] && remaining[v] == 0 {
                        active -= 1;
                    }
                }
                if remaining[q] != 0 {
                    active += 1;
                }
                peak = peak.max(active);
                sum += active;
            }
            (peak, sum)
        };
        let original = [
            ("authored", (0..self.n).collect()),
            ("degree", self.degree_order()),
            ("walk", walk),
        ];
        let (best_score, best) = original
            .into_iter()
            .map(|candidate| (score(&candidate.1), candidate))
            .min_by_key(|(score, _)| *score)
            .unwrap();
        let is_forest = self.edges.len() == self.n - components;
        if mode == "combined" || (mode == "forest" && is_forest && best_score.0 > 1) {
            let order = self.refined_order(&adj);
            if score(&order) < best_score {
                return ("refined", order);
            }
        }
        best
    }
    fn prepare(&self, levels: &[usize]) -> Diagram {
        let mut dd = Diagram::zero(self.n);
        for &q in levels {
            hadamard(&mut dd, q);
        }
        for (q, &negative) in self.signs.iter().enumerate() {
            if negative {
                dd.apply_one(levels[q], [[C::ONE, C::ZERO], [C::ZERO, -C::ONE]]);
            }
        }
        dd
    }
    fn apply(
        &self,
        dd: &mut Diagram,
        levels: &[usize],
        edges: &[Edge],
        mut peak: Option<&mut usize>,
    ) -> bool {
        for &edge in edges {
            apply_edge(dd, levels, edge);
            if peak.is_some() || dd.allocated_nodes() > NODE_LIMIT {
                let nodes = dd.node_count();
                if let Some(p) = peak.as_deref_mut() {
                    *p = (*p).max(nodes);
                }
                if nodes > NODE_LIMIT {
                    return false;
                }
            }
        }
        true
    }
    fn scaled_amplitude(&self, addr: u128) -> C {
        let phase = |x: u128| {
            let mut exponent = 0;
            for (q, &s) in self.signs.iter().enumerate() {
                if s && x >> q & 1 != 0 {
                    exponent += 2;
                }
            }
            for &(a, b, w) in &self.edges {
                if x >> a & x >> b & 1 != 0 {
                    exponent += w;
                }
            }
            [C::ONE, C::I, -C::ONE, -C::I][exponent.rem_euclid(4) as usize]
        };
        if !self.final_h {
            return phase(addr);
        }
        let bit = 1u128 << self.hub;
        (phase(addr & !bit)
            + if addr & bit == 0 {
                phase(addr | bit)
            } else {
                -phase(addr | bit)
            })
            * std::f64::consts::FRAC_1_SQRT_2
    }
    fn circuit(&self) -> Circuit {
        let mut c = Circuit::new(self.n);
        c.steps.push(
            (0..self.n)
                .map(|q| Operation::new(Gate::H, vec![q as u32], vec![]))
                .collect(),
        );
        c.steps.push(
            (0..self.n)
                .filter(|&q| self.signs[q])
                .map(|q| Operation::new(Gate::Z, vec![q as u32], vec![]))
                .collect(),
        );
        for &(a, b, w) in &self.edges {
            c.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![a as u32, b as u32],
                vec![0.5 * w as f32],
            )]);
        }
        if self.final_h {
            c.steps
                .push(vec![Operation::new(Gate::H, vec![self.hub as u32], vec![])]);
        }
        c
    }
    fn production_shots(&self, seed: u64) -> Vec<u128> {
        let c = self.circuit();
        let state = c.run_compact_prefix(c.steps.len()).unwrap();
        match state {
            CompactState::Grouped(s) => s.sample(256, seed),
            CompactState::Product(s) => s.sample(256, seed),
            CompactState::Stabilizer(s) => s.sample(256, seed),
            CompactState::CliffordDiagonal(s) => s.sample(256, seed),
            CompactState::PairedSite(s) => s
                .sample_wide(256, seed)
                .into_iter()
                .map(|x| u128::try_from(x).unwrap())
                .collect(),
        }
    }
}
fn apply_edge(dd: &mut Diagram, levels: &[usize], (a, b, weight): Edge) {
    dd.apply_controlled(
        levels[a],
        levels[b],
        [[C::ONE, C::ZERO], [C::ZERO, C::I * weight as f64]],
    );
}
fn hadamard(dd: &mut Diagram, q: usize) {
    let h = C::from(std::f64::consts::FRAC_1_SQRT_2);
    dd.apply_one(q, [[h, h], [h, -h]]);
}
fn remap(x: u128, levels: &[usize]) -> u128 {
    levels
        .iter()
        .enumerate()
        .fold(0, |v, (q, &l)| v | (((x >> q) & 1) << l))
}

struct Candidate {
    dd: Diagram,
    levels: Vec<usize>,
    nodes: usize,
    name: &'static str,
}
fn probe(c: &Fixture, levels: Vec<usize>, end: usize, name: &'static str) -> Candidate {
    let mut dd = c.prepare(&levels);
    let ok = c.apply(&mut dd, &levels, &c.edges[..end], None);
    let nodes = if ok { dd.node_count() } else { usize::MAX };
    Candidate {
        dd,
        levels,
        nodes,
        name,
    }
}
fn main() {
    let a: Vec<_> = env::args().collect();
    if a[1] == "entropy" {
        entropy::run(&a[2..]);
        return;
    }
    let n = a[2].parse().unwrap();
    let seed = a[3].parse().unwrap();
    let mask: Vec<_> = a[4]
        .as_bytes()
        .chunks_exact(2)
        .map(|v| u8::from_str_radix(std::str::from_utf8(v).unwrap(), 16).unwrap())
        .collect();
    let mode = &a[5];
    let final_h = a[6] == "h";
    let c = Fixture::new(&a[1], n, &mask, seed, final_h);
    if mode == "phase-graph" {
        phase_graph::run(&c, seed, a[7] == "verify");
        return;
    }
    if mode == "production" {
        let circuit = c.circuit();
        let started = Instant::now();
        let s = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
        let ns = started.elapsed().as_nanos();
        let route = match s {
            CompactState::Stabilizer(_) => "tableau",
            CompactState::CliffordDiagonal(_) => "clifford-diagonal",
            CompactState::Product(_) => "product",
            CompactState::PairedSite(_) => "mps",
            CompactState::Grouped(_) => "grouped",
        };
        println!("ok,{route},,{ns},");
        return;
    }
    let started = Instant::now();
    let authored: Vec<_> = (0..n).collect();
    let end = PROBE_EDGES.min(c.edges.len());
    let mut choice = match mode.as_str() {
        "auto" => {
            let degree = c.degree_order();
            let first = probe(&c, authored, end, "authored");
            if first.levels == degree {
                first
            } else {
                let second = probe(&c, degree, end, "degree");
                if second.nodes < first.nodes {
                    second
                } else {
                    first
                }
            }
        }
        "refined" => probe(&c, c.refined_order(&c.adjacency()), end, "refined"),
        "frontier" | "combined" | "forest" => {
            let (name, order) = c.frontier_order(mode);
            probe(&c, order, end, name)
        }
        "authored" => probe(&c, authored, end, "authored"),
        "degree" => probe(&c, c.degree_order(), end, "degree"),
        _ => unreachable!(),
    };
    if a[7] == "nodes" {
        let mut dd = c.prepare(&choice.levels);
        let mut peak = dd.node_count();
        let mut applied = 0;
        let mut ok = true;
        for edge in &c.edges {
            applied += 1;
            ok = c.apply(
                &mut dd,
                &choice.levels,
                std::slice::from_ref(edge),
                Some(&mut peak),
            );
            if !ok {
                break;
            }
        }
        if ok && final_h {
            hadamard(&mut dd, choice.levels[c.hub]);
            peak = peak.max(dd.node_count());
        }
        println!(
            "{},{},{},{}",
            if peak <= NODE_LIMIT {
                "ok"
            } else {
                "node_limit"
            },
            choice.name,
            peak,
            applied
        );
        return;
    }
    let prefix_ns = started.elapsed().as_nanos();
    let ok = choice.nodes != usize::MAX
        && c.apply(&mut choice.dd, &choice.levels, &c.edges[end..], None);
    if ok && final_h {
        hadamard(&mut choice.dd, choice.levels[c.hub]);
    }
    let nodes = choice.dd.node_count();
    let elapsed = started.elapsed().as_nanos();
    if !ok || nodes > NODE_LIMIT {
        println!("node_limit,{},{prefix_ns},{elapsed},{nodes}", choice.name);
        return;
    }
    if a[7] == "time" {
        println!("ok,{},{prefix_ns},{elapsed},{nodes}", choice.name);
        return;
    }
    let levels = &choice.levels;
    let all = (1u128 << n) - 1;
    let mut rng = StdRng::seed_from_u64(seed + 1000);
    let addresses: Vec<u128> = if n <= 16 {
        (0..=all).collect()
    } else {
        (0..256)
            .map(|_| rng.gen::<u128>() & all)
            .chain((0..n).map(|q| 1u128 << q))
            .chain([0, all])
            .collect()
    };
    let scale = 2f64.powf(n as f64 / 2.0);
    let mut error = 0f64;
    for &addr in &addresses {
        let actual = choice
            .dd
            .amplitude_wide(&remap(addr, levels).into())
            .unwrap()
            * scale;
        let diff = (actual - c.scaled_amplitude(addr)).norm();
        assert!(diff.is_finite() && diff < 1e-10);
        error = error.max(diff);
    }
    let mut physical: Vec<_> = (0..n).collect();
    physical.sort_by_key(|&q| std::cmp::Reverse(levels[q]));
    let mut weights = vec![0; n];
    for &(a, b, w) in &c.edges {
        if a == c.hub {
            weights[b] = w;
        }
        if b == c.hub {
            weights[a] = w;
        }
    }
    // Average the unassigned leaf phases to obtain each conditional probability analytically.
    let mut suffix = vec![C::ONE; n + 1];
    for (i, &q) in physical.iter().enumerate().rev() {
        suffix[i] = suffix[i + 1]
            * if weights[q] == 0 {
                C::ONE
            } else {
                (C::ONE + C::I * weights[q] as f64) * 0.5
            };
    }
    let units = [C::ONE, C::I, -C::ONE, -C::I];
    let mut prod_matches = 0;
    let mut hash = 0xcbf29ce484222325u64;
    for shot_seed in [42, 53, 314159] {
        let shots = choice.dd.sample_wide(256, shot_seed);
        let mut srng = StdRng::seed_from_u64(shot_seed);
        let production = if n <= 16 {
            c.production_shots(shot_seed)
        } else {
            vec![]
        };
        for (j, shot) in shots.iter().enumerate() {
            let mut phase = if c.signs[c.hub] { 2i32 } else { 0 };
            let mut addr = 0u128;
            let mut hub_sign = 0.0;
            for (i, &q) in physical.iter().enumerate() {
                let mass = |bit: bool| {
                    let sign = if q == c.hub {
                        if bit {
                            -1.0
                        } else {
                            1.0
                        }
                    } else {
                        hub_sign
                    };
                    let exponent = phase + if bit { weights[q] } else { 0 };
                    1.0 + sign * (units[exponent.rem_euclid(4) as usize] * suffix[i + 1]).re
                };
                let p = if final_h {
                    mass(true) / (mass(false) + mass(true))
                } else {
                    0.5
                };
                assert!(p.is_finite());
                if srng.gen::<f64>() < p {
                    addr |= 1u128 << q;
                    phase += weights[q];
                    if q == c.hub {
                        hub_sign = -1.;
                    }
                } else if q == c.hub {
                    hub_sign = 1.;
                }
            }
            assert_eq!(remap(addr, levels), u128::try_from(shot).unwrap());
            if production.get(j) == Some(&addr) {
                prod_matches += 1;
            }
            for b in addr.to_le_bytes() {
                hash = (hash ^ b as u64).wrapping_mul(0x100000001b3);
            }
        }
    }
    println!(
        "ok,{},{prefix_ns},{elapsed},{nodes},{},{error:e},{prod_matches},{hash:016x}",
        choice.name,
        addresses.len()
    );
}
