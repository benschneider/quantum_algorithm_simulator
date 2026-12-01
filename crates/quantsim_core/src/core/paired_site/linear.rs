//! Costed, uncapped two-wire-site MPS for gates on one or two neighboring sites.
use super::{Circuit, ColumnMps, Complex64, DMatrix, Gate, Operation, PairedSiteState, QubitPrep};
use crate::core::{
    gates::registry::GateRegistry,
    product_state::z_eigenvalue,
    types::{GateMatrix, Param},
};
use std::collections::HashMap;

// Each two-site update factors a matrix of at most (4 * bond)² complex entries.
// Bound the cost of that QR separately from the retained tensor storage.
const MAX_BOND_LOG2: u8 = 6;
const MIN_STORAGE_ADVANTAGE: u64 = 4;

#[derive(Default)]
struct InteractionGroups {
    // Give each touched physical wire a compact node ID. SWAP relabels nodes
    // just as the grouped backend relabels wires without joining factors.
    wires: HashMap<u32, usize>,
    nodes: Vec<(usize, usize)>, // parent ID, component size at roots
    largest: usize,
}

impl InteractionGroups {
    fn node(&mut self, wire: u32) -> usize {
        *self.wires.entry(wire).or_insert_with(|| {
            let node = self.nodes.len();
            self.nodes.push((node, 1));
            node
        })
    }

    fn root(&mut self, mut i: usize) -> usize {
        while self.nodes[i].0 != i {
            let parent = self.nodes[i].0;
            self.nodes[i].0 = self.nodes[parent].0;
            i = self.nodes[i].0;
        }
        i
    }

    fn observe(&mut self, a: u32, b: u32, swap: bool) {
        let a_node = self.node(a);
        let b_node = self.node(b);
        if swap {
            self.wires.insert(a, b_node);
            self.wires.insert(b, a_node);
            return;
        }
        let mut a = self.root(a_node);
        let mut b = self.root(b_node);
        if a == b {
            return;
        }
        if self.nodes[a].1 < self.nodes[b].1 {
            std::mem::swap(&mut a, &mut b);
        }
        self.nodes[b].0 = a;
        self.nodes[a].1 += self.nodes[b].1;
        self.largest = self.largest.max(self.nodes[a].1);
    }
}

pub(in crate::core) struct LinearChain<'a> {
    registry: &'a GateRegistry,
    groups: InteractionGroups,
    // Cut i lies between sites i-1 and i. Missing cuts have rank one.
    ranks: HashMap<u32, u8>,
    entries: u64,
}

impl<'a> LinearChain<'a> {
    pub(in crate::core) fn new(circuit: &'a Circuit) -> Option<Self> {
        (circuit.num_qubits % 2 == 0
            && circuit.initial_state.is_none()
            && circuit
                .initial_preps
                .iter()
                .flatten()
                .all(|p| *p == QubitPrep::Zero))
        .then(|| Self {
            registry: &circuit.registry,
            groups: InteractionGroups::default(),
            ranks: HashMap::new(),
            entries: circuit.num_qubits as u64 * 2,
        })
    }

    /// The compact visitor already checked bounds, custom matrices and timestep conflicts.
    pub(in crate::core) fn accept(&mut self, op: &Operation) -> bool {
        // Fast paths avoid a registry lookup for common fixed or physical rotations.
        match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
            (Gate::H, [_], []) => return true,
            (Gate::Rz, [_], [Param::Scalar(v)]) => return v.is_finite(),
            (Gate::CX, [_, _], []) => {}
            _ => {
                if op.id == Gate::Custom
                    || op.params.iter().any(|Param::Scalar(v)| !v.is_finite())
                    || !self
                        .registry
                        .get_meta(&op.id)
                        .is_some_and(|m| m.arity.as_usize() == op.qubits.len())
                {
                    return false;
                }
            }
        }
        let (a, b) = match *op.qubits.as_slice() {
            [_] => return true,
            [a, b] if (a / 2).abs_diff(b / 2) <= 1 => (a, b),
            _ => return false,
        };
        self.groups.observe(a, b, op.id == Gate::SWAP);
        if a / 2 == b / 2 {
            return true;
        }
        let cut = a.max(b) / 2;
        let old = self.rank(cut);
        let left = self.rank(cut - 1);
        let right = self.rank(cut + 1);
        let growth = crate::core::mps_bound::log2_gate_rank(op) as u8;
        // A crossing gate multiplies the rank bound by its operator Schmidt
        // rank. The same rank is bounded by either neighboring bond times four.
        let next = (old + growth).min(2 + left.min(right));
        if next > MAX_BOND_LOG2 {
            return false;
        }
        if next != old {
            self.ranks.insert(cut, next);
            // Only tensors immediately adjoining this cut change size.
            self.entries +=
                4 * ((1_u64 << next) - (1_u64 << old)) * ((1_u64 << left) + (1_u64 << right));
        }
        true
    }

    fn rank(&self, cut: u32) -> u8 {
        self.ranks.get(&cut).copied().unwrap_or(0)
    }

    pub(in crate::core) fn eligible(&self) -> bool {
        let dense = 1_u64
            .checked_shl(self.groups.largest.min(64) as u32)
            .unwrap_or(u64::MAX);
        dense >= self.entries * MIN_STORAGE_ADVANTAGE
    }
}

// Alternate site orientation so consecutive physical wires naturally share a leg.
fn leg(wire: usize) -> usize {
    (wire % 2) ^ (wire / 2 % 2)
}

// Registry coefficients use ascending physical wire order (lower wire first).
// Restore unitarity after widening the registry's f32 coefficients. The polar
// Newton step removes first-order roundoff in U†U, preserving the MPS gauge.
fn gate_matrix(op: &Operation, registry: &GateRegistry) -> Option<DMatrix<Complex64>> {
    let GateMatrix::BigEndian(matrix) = registry.eval(&op.id, &op.params, &op.qubits)? else {
        return None;
    };
    let matrix = matrix.map(|z| Complex64::new(z.re.into(), z.im.into()));
    let size = 1 << op.qubits.len();
    if matrix.shape() != (size, size) || !matrix.iter().all(|z| z.is_finite()) {
        return None;
    }
    let gram = matrix.adjoint() * &matrix;
    let mut correction = DMatrix::identity(size, size) - gram;
    correction *= Complex64::from(0.5);
    Some(&matrix * correction + matrix)
}

pub(in crate::core) fn execute(circuit: &Circuit, depth: usize) -> Option<PairedSiteState> {
    let columns = circuit.num_qubits / 2;
    let sites = (0..columns)
        .map(|i| [2 * i + i % 2, 2 * i + (1 - i % 2)])
        .collect();
    let mut state = ColumnMps::new(columns);
    let h = Complex64::from(std::f64::consts::FRAC_1_SQRT_2);
    let hadamard = DMatrix::from_row_slice(2, 2, &[h, h, h, -h]);
    let mut diagonal = DMatrix::identity(2, 2);
    let mut phase_11 = DMatrix::identity(4, 4);
    let mut forward = DMatrix::identity(4, 4);
    forward.swap_rows(2, 3);
    let mut reverse = DMatrix::identity(4, 4);
    reverse.swap_rows(1, 3);
    let mut swap = DMatrix::identity(4, 4);
    swap.swap_rows(1, 2);
    for op in circuit.steps.iter().take(depth).flatten() {
        let wire = op.qubits[0] as usize;
        let angle = op
            .params
            .first()
            .map_or(0., |Param::Scalar(v)| f64::from(*v));
        if op.qubits.len() == 1 {
            let matrix = match op.id {
                Gate::H => &hadamard,
                Gate::Rz => {
                    if angle == 0. {
                        continue;
                    }
                    let phase = Complex64::from_polar(1., angle / 2.);
                    diagonal[(0, 0)] = phase.conj();
                    diagonal[(1, 1)] = phase;
                    &diagonal
                }
                Gate::ZPow => {
                    diagonal[(0, 0)] = Complex64::ONE;
                    diagonal[(1, 1)] = z_eigenvalue(angle);
                    &diagonal
                }
                _ => &gate_matrix(op, &circuit.registry)?,
            };
            state.apply_one(wire / 2, leg(wire), matrix);
            continue;
        }
        let other = op.qubits[1] as usize;
        let first = wire.min(other);
        let last = wire.max(other);
        let same_site = first / 2 == last / 2;
        // The kernel expects top-before-bottom on a rung, left-before-right
        // on a leg. Only an odd site's rung reverses physical wire order.
        let flip_order = same_site && leg(first) == 1;
        let mut evaluated;
        let matrix = match op.id {
            Gate::CX if (wire == first) ^ flip_order => &forward,
            Gate::CX => &reverse,
            Gate::CZPow | Gate::CRz => {
                phase_11[(3, 3)] = if op.id == Gate::CZPow {
                    z_eigenvalue(angle)
                } else {
                    Complex64::from_polar(1., angle)
                };
                &phase_11
            }
            Gate::CXPow | Gate::CYPow if angle % 2. == 0. => continue,
            _ => {
                evaluated = gate_matrix(op, &circuit.registry)?;
                if flip_order {
                    evaluated.swap_rows(1, 2);
                    evaluated.swap_columns(1, 2);
                }
                &evaluated
            }
        };
        if same_site {
            state.apply_rung(first / 2, matrix);
        } else {
            let other_leg = leg(first) != leg(last);
            if other_leg {
                state.apply_rung(last / 2, &swap);
            }
            state.apply_leg(first / 2, leg(first), matrix).ok()?;
            if other_leg {
                state.apply_rung(last / 2, &swap);
            }
        }
    }
    Some(PairedSiteState {
        state,
        sites,
        bell_pair_sampling: false,
    })
}
#[cfg(test)]
mod tests {
    use super::*;

    fn cx(a: u32, b: u32) -> Operation {
        Operation::new(Gate::CX, vec![a, b], vec![])
    }

    #[test]
    fn compares_disconnected_groups_and_charges_for_idle_sites() {
        for (width, expected) in [(32, true), (16384, false)] {
            let circuit = Circuit::new(width);
            let mut candidate = LinearChain::new(&circuit).unwrap();
            for q in (0..16).step_by(2) {
                assert!(candidate.accept(&cx(q, q + 1)));
            }
            assert!(!candidate.eligible());
            for q in (1..15).step_by(2) {
                assert!(candidate.accept(&cx(q + 1, q)));
            }
            assert_eq!(candidate.groups.largest, 16);
            assert_eq!(candidate.eligible(), expected);
        }
    }

    #[test]
    fn high_rank_and_unsupported_geometry_decline_mps() {
        let circuit = Circuit::new(32);
        let candidate = || LinearChain::new(&circuit).unwrap();
        assert!(!candidate().accept(&cx(0, 4)));
        assert!(!candidate().accept(&Operation::new(Gate::H, vec![0, 1], vec![])));
        assert!(!candidate().accept(&Operation::new(Gate::Rz, vec![0], vec![f32::NAN])));
        let mut deep = candidate();
        let bounded = (0..10).all(|_| (0..31).all(|q| deep.accept(&cx(q, q + 1))));
        assert!(!bounded);
    }

    #[test]
    fn swap_relabels_dense_group_membership() {
        let circuit = Circuit::new(8);
        let mut candidate = LinearChain::new(&circuit).unwrap();
        for q in 0..3 {
            assert!(candidate.accept(&cx(q, q + 1)));
        }
        assert!(candidate.accept(&Operation::new(Gate::SWAP, vec![3, 4], vec![])));
        assert!(candidate.accept(&cx(4, 5)));
        assert_eq!(candidate.groups.largest, 5);
        assert!(candidate.accept(&cx(2, 3)));
        assert_eq!(candidate.groups.largest, 6);
    }

    #[test]
    fn both_control_directions_preserve_wire_order_and_phase() {
        let mut circuit = Circuit::new(6);
        for q in 0..6 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![q], vec![])]);
            circuit.steps.push(vec![Operation::new(
                Gate::Rz,
                vec![q],
                vec![0.3 * (q + 1) as f32],
            )]);
        }
        // Exercise both orientations of an intra-site gate, plus both
        // directions on each of the two inter-site legs.
        for (a, b) in [
            (0, 1),
            (4, 5),
            (3, 2),
            (2, 1),
            (1, 2),
            (3, 4),
            (4, 3),
            (1, 0),
            (2, 3),
        ] {
            circuit.steps.push(vec![cx(a, b)]);
        }
        for (gate, wires, params) in [
            (Gate::Rx, vec![4], vec![0.82]),
            (Gate::YPow, vec![1], vec![-0.21]),
            (Gate::SqrtX, vec![5], vec![]),
            (Gate::ZPow, vec![3], vec![-0.25]),
            (Gate::CY, vec![2, 0], vec![]),
            (Gate::CYPow, vec![3, 2], vec![0.17]),
            (Gate::CXPow, vec![3, 1], vec![0.25]),
            (Gate::CZPow, vec![1, 3], vec![-0.49]),
            (Gate::SWAP, vec![2, 3], vec![]),
            (Gate::MOVE, vec![4, 2], vec![]),
            (Gate::SYC, vec![5, 3], vec![]),
            (Gate::CRz, vec![4, 3], vec![-0.42]),
        ] {
            circuit
                .steps
                .push(vec![Operation::new(gate, wires, params)]);
        }
        let depth = circuit.steps.len();
        let mps = execute(&circuit, depth).unwrap();
        let reference = circuit.run_grouped_prefix(depth).unwrap();
        for index in 0..64u32 {
            let index = index.into();
            let actual = mps.amplitude_wide(&index).unwrap();
            let expected = reference.amplitude_wide(&index).unwrap();
            assert!((expected - actual).norm() < 1e-7, "index {index}");
        }
    }
}
