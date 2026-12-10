//! Costed, uncapped two-wire-site MPS for gates on one or two neighboring sites.
pub(in crate::core) use super::linear_order::{infer, interaction_orders};
use super::{Circuit, ColumnMps, Complex64, DMatrix, Gate, Operation, PairedSiteState, QubitPrep};
use crate::core::{
    gates::registry::GateRegistry,
    product_state::z_eigenvalue,
    types::{GateMatrix, Param},
};
use std::collections::HashMap;

// Each two-site update factors a matrix of at most (4 * bond)² complex entries.
// Bound the cost of that QR separately from the retained tensor storage.
pub(in crate::core) const MAX_BOND_LOG2: u8 = 6;
const MIN_STORAGE_ADVANTAGE: u64 = 4;
const MAX_OBSERVED_ENTRIES: u64 = 1 << 24; // 256 MiB of retained Complex64 tensors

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
    max_rank_log2: u8,
    initial_entries: u64,
    bounded_entries: Option<u64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in crate::core) enum ExecutionBudget {
    Static {
        tensor_entries: u64,
        max_bond: usize,
    },
    Observed {
        max_entries: usize,
    },
}

impl<'a> LinearChain<'a> {
    pub(in crate::core) fn new(circuit: &'a Circuit) -> Option<Self> {
        let initial_entries = circuit.num_qubits.div_ceil(2) as u64 * 4;
        circuit.initial_state.is_none().then(|| Self {
            registry: &circuit.registry,
            groups: InteractionGroups::default(),
            ranks: HashMap::new(),
            max_rank_log2: 0,
            initial_entries,
            bounded_entries: Some(initial_entries),
        })
    }

    /// The compact visitor already checked bounds, custom matrices and timestep conflicts.
    pub(in crate::core) fn accept(&mut self, op: &Operation) -> bool {
        self.accept_mapped(op, |q| q)
    }

    pub(super) fn accept_mapped(&mut self, op: &Operation, position: impl Fn(u32) -> u32) -> bool {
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
            [a, b] => (position(a), position(b)),
            _ => return false,
        };
        if (a / 2).abs_diff(b / 2) > 1 {
            return false;
        }
        self.groups.observe(a, b, op.id == Gate::SWAP);
        if a / 2 == b / 2 || self.bounded_entries.is_none() {
            return true;
        }
        let cut = a.max(b) / 2;
        let old = self.rank(cut);
        let left = self.rank(cut - 1);
        let right = self.rank(cut + 1);
        let growth = crate::core::mps_bound::log2_gate_rank(op) as u8;
        // A crossing gate multiplies the rank bound by its operator Schmidt
        // rank. The same rank is bounded by either neighboring bond times four.
        let next = next_rank_log2(old, left, right, growth);
        if next > MAX_BOND_LOG2 {
            // Geometry still qualifies. From here on track just connectivity;
            // execution can measure the actual rank if a dense group is costly.
            self.bounded_entries = None;
        } else if next != old {
            self.ranks.insert(cut, next);
            self.max_rank_log2 = self.max_rank_log2.max(next);
            // Only tensors immediately adjoining this cut change size.
            *self.bounded_entries.as_mut().unwrap() +=
                4 * ((1_u64 << next) - (1_u64 << old)) * ((1_u64 << left) + (1_u64 << right));
        }
        true
    }

    fn rank(&self, cut: u32) -> u8 {
        self.ranks.get(&cut).copied().unwrap_or(0)
    }

    pub(in crate::core) fn execution_budget(
        &self,
        circuit: &Circuit,
        depth: usize,
    ) -> Option<ExecutionBudget> {
        let budget = self.budget()?;
        if matches!(budget, ExecutionBudget::Observed { .. }) {
            // Geometry alone can connect wires through gates that act trivially
            // on definite input bits. Refine only speculative trials, and stop
            // once a factor could justify the cost of the initial MPS.
            let min_entries = self.initial_entries * MIN_STORAGE_ADVANTAGE;
            let min_wires = min_entries.next_power_of_two().ilog2().max(16);
            if !crate::core::grouped::may_form_large_group(circuit, depth, min_wires) {
                return None;
            }
        }
        Some(budget)
    }

    pub(super) fn budget(&self) -> Option<ExecutionBudget> {
        let dense = 1_u64
            .checked_shl(self.groups.largest.min(64) as u32)
            .unwrap_or(u64::MAX);
        let max_entries = dense / MIN_STORAGE_ADVANTAGE;
        if let Some(tensor_entries) = self.bounded_entries.filter(|&n| n <= max_entries) {
            return Some(ExecutionBudget::Static {
                tensor_entries,
                max_bond: 1 << self.max_rank_log2,
            });
        }
        // Reserve speculative evolution for connected factors of at least
        // 1 MiB. Include idle sites and require the same storage advantage
        // as the static route, checked against the actual evolving tensors.
        let max_entries = max_entries.min(MAX_OBSERVED_ENTRIES);
        (self.groups.largest >= 16 && self.initial_entries <= max_entries).then_some(
            ExecutionBudget::Observed {
                max_entries: max_entries as usize,
            },
        )
    }
}

pub(super) fn next_rank_log2(old: u8, left: u8, right: u8, growth: u8) -> u8 {
    (old + growth).min(2 + left.min(right))
}

// Alternate site orientation so consecutive physical wires naturally share a leg.
pub(super) fn leg(wire: usize) -> usize {
    (wire % 2) ^ (wire / 2 % 2)
}

// Registry coefficients use ascending physical wire order (lower wire first).
pub(super) fn gate_matrix(op: &Operation, registry: &GateRegistry) -> Option<DMatrix<Complex64>> {
    match (&op.id, op.params.as_slice(), op.qubits.as_slice()) {
        (Gate::XPow | Gate::YPow, [Param::Scalar(a)], [_]) if a.is_finite() => {
            let block = crate::core::gates::pauli_power_matrix(&op.id, (*a).into());
            return Some(DMatrix::from_column_slice(2, 2, block.as_slice()));
        }
        (Gate::CXPow | Gate::CYPow, [Param::Scalar(a)], [control, target]) if a.is_finite() => {
            let block = crate::core::gates::pauli_power_matrix(&op.id, (*a).into());
            let mut matrix = DMatrix::identity(4, 4);
            let active = if control < target { [2, 3] } else { [1, 3] };
            for (i, row) in active.into_iter().enumerate() {
                for (j, col) in active.into_iter().enumerate() {
                    matrix[(row, col)] = block[(i, j)];
                }
            }
            return Some(matrix);
        }
        _ => {}
    }
    // The registry supplies f32 coefficients. A polar Newton step restores
    // unitarity to first order after widening them, preserving the MPS gauge.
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

impl ExecutionBudget {
    fn apply_leg(
        self,
        state: &mut ColumnMps,
        entries: &mut usize,
        site: usize,
        bit: usize,
        matrix: &DMatrix<Complex64>,
    ) -> Option<()> {
        let Self::Observed { max_entries } = self else {
            return state.apply_leg(site, bit, matrix).ok();
        };
        let pair_entries = |s: &ColumnMps| s.tensors()[site].len() + s.tensors()[site + 1].len();
        let before = pair_entries(state);
        // All incoming bonds are <= 64, so this uncapped QR operates on at
        // most a 256 x 256 matrix. Never truncate a rank to satisfy the budget.
        state
            .apply_leg_with_limit(site, bit, matrix, 1 << MAX_BOND_LOG2)
            .ok()?;
        *entries = *entries - before + pair_entries(state);
        if *entries > max_entries {
            // Moving the center can also shrink bonds outside this pair.
            // Recount before declining, without scanning the chain every gate.
            *entries = state.state_bytes() / size_of::<Complex64>();
        }
        (*entries <= max_entries).then_some(())
    }
}

pub(in crate::core) fn execute(
    circuit: &Circuit,
    depth: usize,
    budget: ExecutionBudget,
    order: Option<&[usize]>,
) -> Option<PairedSiteState> {
    let physical = |pos: usize| order.and_then(|w| w.get(pos)).copied().unwrap_or(pos);
    let positions = order.map(|wires| {
        let mut pos = vec![0; wires.len()];
        for (i, &q) in wires.iter().enumerate() {
            pos[q] = i;
        }
        pos
    });
    let sites = (0..circuit.num_qubits.div_ceil(2))
        .map(|i| [physical(2 * i + i % 2), physical(2 * i + (1 - i % 2))])
        .collect();
    let mut entries = 4 * circuit.num_qubits.div_ceil(2);
    let state = evolve(
        circuit.num_qubits,
        (0..circuit.num_qubits).map(|i| circuit.initial_preps.get(physical(i)).copied().flatten()),
        circuit.steps.iter().take(depth).flatten(),
        &circuit.registry,
        |q| positions.as_ref().map_or(q as usize, |p| p[q as usize]),
        |state, site, leg, gate| budget.apply_leg(state, &mut entries, site, leg, gate),
    )?;
    Some(PairedSiteState {
        state,
        sites,
        num_qubits: circuit.num_qubits,
        basis_readout: super::alternating::AlternatingChain::from_prefix(circuit, depth).map_or(
            super::BasisReadout::General,
            super::BasisReadout::Alternating,
        ),
    })
}

// Borrow the authored gates for both the full chain and a selected subsystem.
// The gate registry works in physical wire order even when the sites are permuted.
pub(super) fn evolve<'a>(
    width: usize,
    preparations: impl Iterator<Item = Option<QubitPrep>>,
    ops: impl Iterator<Item = &'a Operation>,
    registry: &GateRegistry,
    wire_index: impl Fn(u32) -> usize,
    mut apply_leg: impl FnMut(&mut ColumnMps, usize, usize, &DMatrix<Complex64>) -> Option<()>,
) -> Option<ColumnMps> {
    let columns = width.div_ceil(2);
    let mut state = ColumnMps::new(columns);
    let h = Complex64::from(std::f64::consts::FRAC_1_SQRT_2);
    let hadamard = DMatrix::from_row_slice(2, 2, &[h, h, h, -h]);
    let mut x = DMatrix::identity(2, 2);
    x.swap_rows(0, 1);
    for (wire, prep) in preparations.enumerate() {
        let gate = match prep {
            None | Some(QubitPrep::Zero) => continue,
            Some(QubitPrep::One) => &x,
            Some(QubitPrep::Plus) => &hadamard,
            Some(QubitPrep::Minus) => {
                state.apply_one(wire / 2, leg(wire), &x);
                &hadamard
            }
        };
        state.apply_one(wire / 2, leg(wire), gate);
    }
    let mut diagonal = DMatrix::identity(2, 2);
    let mut phase_11 = DMatrix::identity(4, 4);
    let mut forward = DMatrix::identity(4, 4);
    forward.swap_rows(2, 3);
    let mut reverse = DMatrix::identity(4, 4);
    reverse.swap_rows(1, 3);
    let mut swap = DMatrix::identity(4, 4);
    swap.swap_rows(1, 2);
    for op in ops {
        let wire = wire_index(op.qubits[0]);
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
                _ => &gate_matrix(op, registry)?,
            };
            state.apply_one(wire / 2, leg(wire), matrix);
            continue;
        }
        let other = wire_index(op.qubits[1]);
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
                evaluated = gate_matrix(op, registry)?;
                let permuted = (wire < other) != (op.qubits[0] < op.qubits[1]);
                if flip_order ^ permuted {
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
            apply_leg(&mut state, first / 2, leg(first), matrix)?;
            if other_leg {
                state.apply_rung(last / 2, &swap);
            }
        }
    }
    Some(state)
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
            assert!(candidate.budget().is_none());
            for q in (1..15).step_by(2) {
                assert!(candidate.accept(&cx(q + 1, q)));
            }
            assert_eq!(candidate.groups.largest, 16);
            assert_eq!(candidate.budget().is_some(), expected);
        }
    }

    #[test]
    fn pessimistic_rank_bound_keeps_local_geometry_eligible() {
        let circuit = Circuit::new(32);
        let candidate = || LinearChain::new(&circuit).unwrap();
        assert!(!candidate().accept(&cx(0, 4)));
        assert!(!candidate().accept(&Operation::new(Gate::H, vec![0, 1], vec![])));
        assert!(!candidate().accept(&Operation::new(Gate::Rz, vec![0], vec![f32::NAN])));
        let mut deep = candidate();
        for _ in 0..10 {
            assert!((0..31).all(|q| deep.accept(&cx(q, q + 1))));
        }
        assert!(matches!(
            deep.budget(),
            Some(ExecutionBudget::Observed { .. })
        ));
        assert!(!deep.accept(&cx(0, 4)));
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
    fn odd_chain_mixed_preparations_match_all_grouped_amplitudes() {
        use crate::core::compact::CompactState;
        use QubitPrep::*;

        // The final physical wire occupies opposite legs at these two widths.
        for n in [9, 11] {
            let mut circuit = Circuit::new(n);
            let preps = [Some(Zero), Some(One), Some(Plus), Some(Minus), None];
            for (q, prep) in circuit.initial_preps.iter_mut().enumerate() {
                *prep = preps[q % preps.len()];
            }
            circuit.initial_preps[n - 1] = Some(Minus);
            for q in 1..n as u32 {
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::CRz, vec![q - 1, q], vec![0.375])]);
            }
            // This CX spans opposite legs, temporarily swapping the last wire
            // with its padding leg during the two-site update.
            circuit.steps.push(vec![cx(n as u32 - 3, n as u32 - 1)]);
            let depth = circuit.steps.len();
            let CompactState::PairedSite(mps) = circuit.run_compact_prefix(depth).unwrap() else {
                panic!("expected the linear MPS route at width {n}");
            };
            let reference = circuit.run_grouped_prefix(depth).unwrap();
            for index in 0..1u32 << n {
                let index = index.into();
                let error =
                    mps.amplitude_wide(&index).unwrap() - reference.amplitude_wide(&index).unwrap();
                assert!(error.norm() < 1e-12, "width {n}, index {index}");
            }
        }
    }

    #[test]
    fn power_chain_matches_dense_pauli_rotations() {
        use crate::core::compact::CompactState;
        let width = 10;
        let mut circuit = Circuit::new(width);
        let mut reference = vec![Complex64::ZERO; 1 << width];
        reference[0] = Complex64::ONE;
        let mut gates = Vec::new();
        for q in 0..width as u32 {
            gates.push((Gate::YPow, vec![q], 0.21 + q as f32 * 0.017));
        }
        for q in 1..width as u32 {
            gates.push((Gate::CXPow, vec![q - 1, q], -0.73));
            gates.push((Gate::CYPow, vec![q, q - 1], 0.81));
        }
        gates.push((Gate::XPow, vec![0], -0.27));
        for (gate, wires, exponent) in gates {
            let target = 1 << wires.last().unwrap();
            let y = matches!(gate, Gate::YPow | Gate::CYPow);
            let control = if wires.len() == 2 { 1 << wires[0] } else { 0 };
            // Apply exp(i angle) * (cos(angle) I - i sin(angle) P) in address order.
            let angle = std::f64::consts::FRAC_PI_2 * f64::from(exponent);
            let phase = Complex64::from_polar(1., angle);
            let (sin, cos) = angle.sin_cos();
            for lo in 0..reference.len() {
                if lo & target != 0 || lo & control != control {
                    continue;
                }
                let hi = lo | target;
                let (a, b) = (reference[lo], reference[hi]);
                let (pa, pb) = if y {
                    (-Complex64::I * b, Complex64::I * a)
                } else {
                    (b, a)
                };
                reference[lo] = phase * (cos * a - Complex64::I * sin * pa);
                reference[hi] = phase * (cos * b - Complex64::I * sin * pb);
            }
            circuit
                .steps
                .push(vec![Operation::new(gate, wires, vec![exponent])]);
        }
        let CompactState::PairedSite(state) =
            circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("expected a paired-site chain")
        };
        for (address, expected) in reference.iter().enumerate() {
            let error = (state.amplitude_wide(&address.into()).unwrap() - expected).norm();
            assert!(
                error < 1e-12,
                "address {address}, amplitude error {error:e}"
            );
        }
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
        let mps = execute(
            &circuit,
            depth,
            ExecutionBudget::Observed {
                max_entries: usize::MAX,
            },
            None,
        )
        .unwrap();
        let reference = circuit.run_grouped_prefix(depth).unwrap();
        for index in 0..64u32 {
            let index = index.into();
            let actual = mps.amplitude_wide(&index).unwrap();
            let expected = reference.amplitude_wide(&index).unwrap();
            assert!((expected - actual).norm() < 1e-7, "index {index}");
        }
    }
}
