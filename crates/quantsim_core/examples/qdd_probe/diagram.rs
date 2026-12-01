//! Experimental binary, edge-weighted state-vector decision diagram.
//! Every nonterminal represents a unit vector. The incoming edge carries its
//! norm and the phase of its largest branch (ties go to zero). Node identities
//! use binary64 weight bits after normalizing signed zero. No tolerance-based
//! merging, amplitude truncation or intermediate statevector is used.
use num_complex::Complex64;
use quantsim_core::BasisIndex;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::collections::HashMap;

type Matrix = [[Complex64; 2]; 2];
type NodeId = usize;
const ONE: Complex64 = Complex64::new(1.0, 0.0);
const ZERO: Complex64 = Complex64::new(0.0, 0.0);

#[derive(Clone, Copy, PartialEq)]
struct Edge {
    weight: Complex64,
    id: NodeId,
}

impl Edge {
    const ZERO: Self = Self {
        weight: ZERO,
        id: 0,
    };
    const ONE: Self = Self { weight: ONE, id: 0 };

    fn scaled(self, scale: Complex64) -> Self {
        if scale == ONE {
            return self;
        }
        let weight = self.weight * scale;
        if weight == ZERO {
            Self::ZERO
        } else {
            Self { weight, ..self }
        }
    }

    fn key(self) -> (usize, u64, u64) {
        let bits = |x: f64| if x == 0.0 { 0 } else { x.to_bits() };
        (self.id, bits(self.weight.re), bits(self.weight.im))
    }
}

type EdgeKey = (usize, u64, u64);
type NodeKey = (usize, EdgeKey, EdgeKey);
type PairCache = HashMap<(EdgeKey, EdgeKey), Edge>;

#[derive(Clone, Copy)]
struct Node {
    wire: usize,
    branches: [Edge; 2],
}
impl Node {
    fn key(self) -> NodeKey {
        (self.wire, self.branches[0].key(), self.branches[1].key())
    }
}

pub struct Diagram {
    wires: usize,
    root: Edge,
    nodes: Vec<Node>,
    unique: HashMap<NodeKey, NodeId>,
    collect_at: usize,
}

impl Diagram {
    pub fn zero(wires: usize) -> Self {
        let mut dd = Self {
            wires,
            root: Edge::ONE,
            nodes: Vec::new(),
            unique: HashMap::new(),
            collect_at: 4096,
        };
        for wire in 0..wires {
            dd.root = dd.make(wire, [dd.root, Edge::ZERO]);
        }
        dd
    }

    fn intern(&mut self, node: Node) -> usize {
        *self.unique.entry(node.key()).or_insert_with(|| {
            self.nodes.push(node);
            self.nodes.len()
        })
    }

    fn make(&mut self, wire: usize, mut branches: [Edge; 2]) -> Edge {
        let [a, b] = branches.map(|e| e.weight);
        if a == ZERO && b == ZERO {
            return Edge::ZERO;
        }
        let weight = if a == ZERO || b == ZERO {
            let i = usize::from(a == ZERO);
            branches[i].weight = ONE;
            branches[1 - i] = Edge::ZERO;
            if a == ZERO {
                b
            } else {
                a
            }
        } else {
            let (am, bm) = (a.norm(), b.norm());
            let pivot = usize::from(bm > am);
            let pivot_norm = if pivot == 1 { bm } else { am };
            let phase = branches[pivot].weight / pivot_norm;
            let norm = am.hypot(bm);
            // Divide in two steps, avoiding the squared denominator of
            // complex division for very small (but representable) weights.
            branches[pivot].weight = Complex64::new(pivot_norm / norm, 0.0);
            branches[1 - pivot].weight = (branches[1 - pivot].weight / norm) * phase.conj();
            phase * norm
        };
        Edge {
            weight,
            id: self.intern(Node { wire, branches }),
        }
    }

    fn branches(&self, edge: Edge) -> [Edge; 2] {
        if edge.weight == ZERO {
            return [Edge::ZERO; 2];
        }
        self.nodes[edge.id - 1]
            .branches
            .map(|e| e.scaled(edge.weight))
    }

    fn add(&mut self, a: Edge, b: Edge, cache: &mut PairCache) -> Edge {
        if a.weight == ZERO {
            return b;
        }
        if b.weight == ZERO {
            return a;
        }
        if a.id == b.id {
            let weight = a.weight + b.weight;
            return if weight == ZERO {
                Edge::ZERO
            } else {
                Edge { weight, id: a.id }
            };
        }
        let key = (a.key(), b.key());
        if let Some(&e) = cache.get(&key) {
            return e;
        }
        let wire = self.nodes[a.id - 1].wire;
        let [a0, a1] = self.branches(a);
        let [b0, b1] = self.branches(b);
        let low = self.add(a0, b0, cache);
        let high = self.add(a1, b1, cache);
        let e = self.make(wire, [low, high]);
        cache.insert(key, e);
        e
    }

    // For a control below its target, keep old amplitudes with control zero
    // and transformed amplitudes with control one.
    fn select(&mut self, old: Edge, new: Edge, control: usize, cache: &mut PairCache) -> Edge {
        if old == new {
            return old;
        }
        let key = (old.key(), new.key());
        if let Some(&e) = cache.get(&key) {
            return e;
        }
        let live = if old.weight == ZERO { new } else { old };
        let wire = self.nodes[live.id - 1].wire;
        let [a, b] = self.branches(old);
        let [c, d] = self.branches(new);
        let branches = if wire == control {
            [a, d]
        } else {
            [
                self.select(a, c, control, cache),
                self.select(b, d, control, cache),
            ]
        };
        let e = self.make(wire, branches);
        cache.insert(key, e);
        e
    }

    pub fn apply_one(&mut self, wire: usize, gate: Matrix) {
        self.apply(None, wire, gate);
    }

    pub fn apply_controlled(&mut self, control: usize, target: usize, gate: Matrix) {
        assert!(control < self.wires && control != target);
        self.apply(Some(control), target, gate);
    }

    fn apply(&mut self, control: Option<usize>, target: usize, gate: Matrix) {
        assert!(target < self.wires);
        let mut op = Operation {
            gate,
            target,
            control,
            transformed: HashMap::new(),
            sums: HashMap::new(),
            selections: HashMap::new(),
        };
        self.root = op.visit(self, self.root);
        drop(op);
        if self.nodes.len() >= self.collect_at {
            self.collect();
        }
    }

    fn reachable(&self) -> Vec<bool> {
        let mut seen = vec![false; self.nodes.len() + 1];
        let mut stack = vec![self.root.id];
        while let Some(id) = stack.pop() {
            if id == 0 || seen[id] {
                continue;
            }
            seen[id] = true;
            stack.extend(self.nodes[id - 1].branches.map(|e| e.id));
        }
        seen
    }

    pub fn node_count(&self) -> usize {
        self.reachable().into_iter().filter(|&v| v).count()
    }
    pub fn allocated_nodes(&self) -> usize {
        self.nodes.len()
    }

    fn collect(&mut self) {
        // Interning a parent always follows both children, so ascending IDs
        // provide a topological order for remapping the surviving subgraph.
        let seen = self.reachable();
        let mut moved = vec![0; seen.len()];
        self.unique = HashMap::new();
        for (i, mut node) in std::mem::take(&mut self.nodes).into_iter().enumerate() {
            if seen[i + 1] {
                for branch in &mut node.branches {
                    branch.id = moved[branch.id];
                }
                moved[i + 1] = self.intern(node);
            }
        }
        self.root.id = moved[self.root.id];
        self.collect_at = (2 * self.nodes.len()).max(4096);
    }

    pub fn amplitude_wide(&self, address: &BasisIndex) -> Option<Complex64> {
        if address.bits() > self.wires as u64 {
            return None;
        }
        let mut edge = self.root;
        while edge.id != 0 {
            let node = self.nodes[edge.id - 1];
            edge = node.branches[usize::from(address.bit(node.wire as u64))].scaled(edge.weight);
        }
        Some(edge.weight)
    }

    pub fn probability_one(&self, wire: usize) -> Option<f64> {
        if wire >= self.wires {
            return None;
        }
        fn visit(dd: &Diagram, id: usize, wire: usize, cache: &mut HashMap<usize, f64>) -> f64 {
            if let Some(&value) = cache.get(&id) {
                return value;
            }
            let node = dd.nodes[id - 1];
            let p = if node.wire == wire {
                node.branches[1].weight.norm_sqr()
            } else {
                node.branches
                    .into_iter()
                    .filter(|e| e.weight != ZERO)
                    .map(|e| e.weight.norm_sqr() * visit(dd, e.id, wire, cache))
                    .sum()
            };
            cache.insert(id, p);
            p
        }
        Some(self.root.weight.norm_sqr() * visit(self, self.root.id, wire, &mut HashMap::new()))
    }

    pub fn sample_wide(&self, shots: usize, seed: u64) -> Vec<BasisIndex> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..shots)
            .map(|_| {
                let mut id = self.root.id;
                let mut address = BasisIndex::default();
                while id != 0 {
                    let node = self.nodes[id - 1];
                    let high = rng.gen::<f64>() < node.branches[1].weight.norm_sqr();
                    if high {
                        address.set_bit(node.wire as u64, true);
                    }
                    id = node.branches[usize::from(high)].id;
                }
                address
            })
            .collect()
    }
}

struct Operation {
    gate: Matrix,
    target: usize,
    control: Option<usize>,
    transformed: HashMap<NodeId, Edge>,
    sums: PairCache,
    selections: PairCache,
}

impl Operation {
    fn visit(&mut self, dd: &mut Diagram, edge: Edge) -> Edge {
        if edge.weight == ZERO {
            return edge;
        }
        if let Some(&cached) = self.transformed.get(&edge.id) {
            return cached.scaled(edge.weight);
        }
        let node = dd.nodes[edge.id - 1];
        let [lo, hi] = node.branches;
        let branches = if node.wire == self.target {
            let mix = |dd: &mut Diagram, coeff: [Complex64; 2], cache: &mut PairCache| {
                dd.add(lo.scaled(coeff[0]), hi.scaled(coeff[1]), cache)
            };
            let a = mix(dd, self.gate[0], &mut self.sums);
            let b = mix(dd, self.gate[1], &mut self.sums);
            if let Some(control) = self.control.filter(|&c| c < self.target) {
                [
                    dd.select(lo, a, control, &mut self.selections),
                    dd.select(hi, b, control, &mut self.selections),
                ]
            } else {
                [a, b]
            }
        } else if Some(node.wire) == self.control {
            [lo, self.visit(dd, hi)]
        } else {
            [self.visit(dd, lo), self.visit(dd, hi)]
        };
        let out = if branches == node.branches {
            Edge {
                weight: ONE,
                id: edge.id,
            }
        } else {
            dd.make(node.wire, branches)
        };
        self.transformed.insert(edge.id, out);
        out.scaled(edge.weight)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const X: Matrix = [[ZERO, ONE], [ONE, ZERO]];
    fn h() -> Matrix {
        let v = Complex64::new(std::f64::consts::FRAC_1_SQRT_2, 0.0);
        [[v, v], [v, -v]]
    }

    #[test]
    fn controlled_gates_work_above_and_below_target_across_collection() {
        let mut dd = Diagram::zero(5);
        let mut dense = [ZERO; 32];
        dense[0] = ONE;
        let i = Complex64::new(0.0, 1.0);
        let root_x = [
            [(ONE + i) * 0.5, (ONE - i) * 0.5],
            [(ONE - i) * 0.5, (ONE + i) * 0.5],
        ];
        for (target, control, matrix) in [
            (1, None, h()),
            (3, None, h()),
            (0, Some(3), X),
            (4, Some(1), root_x),
            (1, Some(4), h()),
            (3, Some(0), root_x),
            (4, None, h()),
            (0, Some(4), h()),
        ] {
            if let Some(control) = control {
                dd.apply_controlled(control, target, matrix);
            } else {
                dd.apply_one(target, matrix);
            }
            for low in 0..dense.len() {
                let high = low | (1 << target);
                if low == high || control.is_some_and(|c| low & (1 << c) == 0) {
                    continue;
                }
                let (a, b) = (dense[low], dense[high]);
                dense[low] = matrix[0][0] * a + matrix[0][1] * b;
                dense[high] = matrix[1][0] * a + matrix[1][1] * b;
            }
            dd.collect();
            assert_eq!(dd.node_count(), dd.allocated_nodes());
            for (address, want) in dense.iter().enumerate() {
                let got = dd.amplitude_wide(&BasisIndex::from(address)).unwrap();
                assert!((got - want).norm() < 1e-14);
            }
            for wire in 0..5 {
                let want: f64 = dense
                    .iter()
                    .enumerate()
                    .filter(|(a, _)| a & (1 << wire) != 0)
                    .map(|(_, v)| v.norm_sqr())
                    .sum();
                assert!((dd.probability_one(wire).unwrap() - want).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn entanglement_across_130_wires_uses_wide_addresses() {
        let mut dd = Diagram::zero(130);
        dd.apply_one(0, h());
        dd.apply_controlled(0, 129, X);
        let a = (BasisIndex::from(1u32) << 129usize) | BasisIndex::from(1u32);
        let zero = BasisIndex::default();
        assert_eq!(dd.amplitude_wide(&a), dd.amplitude_wide(&zero));
        assert!((dd.probability_one(129).unwrap() - 0.5).abs() < 1e-14);
        assert!(dd
            .amplitude_wide(&(BasisIndex::from(1u32) << 130usize))
            .is_none());
        let shots = dd.sample_wide(64, 53);
        assert!(shots.iter().all(|q| q == &a || q == &zero));
        assert!(shots.contains(&a) && shots.contains(&zero));
        assert_eq!(shots, dd.sample_wide(64, 53));
        assert!(dd.node_count() <= 260);
    }
}
