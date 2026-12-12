mod amplitude;
mod monomial;
pub use monomial::{MonomialReadout, TerminalMonomialRemap};
mod blocks;
pub(in crate::core) use blocks::network::{
    one_wire as local_one_wire_matrix, two_wire as local_two_wire_matrix,
};
pub use blocks::{FoldedMarginalPlan, LocalAmplitudeResponse};
mod cut_rank;
mod cut_tree;
mod fourier_window;
mod gate_by_gate;
pub use gate_by_gate::GateByGateSampler;
mod phase_echo;
mod phase_walsh;
mod predicate;
pub use amplitude::{AmplitudeBatch, AmplitudeBatchMethod, AmplitudeReadout, TerminalBasisRemap};

use super::circuit::{Circuit, ValidationError};
use super::gates::registry::GateRegistry;
use super::paired_site::{linear, strip_plan::StripPlan, strip_replay, PairLayout, PairPath};
pub use super::stabilizer::CliffordDiagonalState;
use super::stabilizer::{CliffordOperation, DiagonalPlan};
use super::types::{Gate, Operation, Param};

use std::collections::HashSet;

// Budget for concurrent Complex64 factor buffers in an automatic grouped
// retry. Native can fit a 26-wire factor alongside its input buffers.
const MAX_GROUPED_RETRY_ENTRIES: usize = if cfg!(target_arch = "wasm32") {
    1 << 24 // 256 MiB
} else {
    1 << 27 // 2 GiB
};

fn validate_finite_parameters(op: &Operation) -> Result<(), String> {
    if matches!(op.id, Gate::FSim | Gate::PhasedXPow) && op.params.len() != 2 {
        return Err(format!("Gate {} requires two parameters.", op.id));
    }
    if op.params.iter().any(|Param::Scalar(v)| !v.is_finite()) {
        return Err(format!("Gate {} requires finite parameters.", op.id));
    }
    Ok(())
}

pub(super) fn gate_parameter(op: &Operation, registry: &GateRegistry) -> Result<f64, String> {
    let arity = registry
        .get_meta(&op.id)
        .ok_or_else(|| format!("Unknown gate {}.", op.id))?
        .arity
        .as_usize();
    if op.qubits.len() != arity {
        return Err(format!("Gate {} requires {arity} qubits.", op.id));
    }
    validate_finite_parameters(op)?;
    Ok(op
        .params
        .first()
        .map_or(0.0, |Param::Scalar(v)| f64::from(*v)))
}

impl Circuit {
    pub(super) fn validate_compact_input(&self, backend: &str) -> Result<(), ValidationError> {
        let error = |message| ValidationError {
            step: 0,
            op_index: 0,
            message,
        };
        super::circuit::validate_wire_count(self.num_qubits).map_err(error)?;
        if self.initial_state.is_some() {
            return Err(error(format!(
                "{backend} simulation requires a product preparation. Found an explicit initial state vector."
            )));
        }
        if let Some((wire, _)) = self
            .initial_preps
            .iter()
            .enumerate()
            .skip(self.num_qubits)
            .find(|(_, prep)| prep.is_some())
        {
            return Err(error(format!(
                "Initial preparation wire {wire} is out of bounds."
            )));
        }
        Ok(())
    }

    pub(super) fn visit_compact_operations(
        &self,
        step_count: usize,
        backend: &str,
        apply: impl FnMut(&Operation) -> Result<(), String>,
    ) -> Result<(), ValidationError> {
        self.visit_compact_columns(
            self.steps.iter().take(step_count).enumerate(),
            backend,
            apply,
        )
    }

    fn visit_compact_columns<'a>(
        &self,
        columns: impl Iterator<Item = (usize, &'a Vec<Operation>)>,
        backend: &str,
        mut apply: impl FnMut(&Operation) -> Result<(), String>,
    ) -> Result<(), ValidationError> {
        let mut occupied = smallvec::SmallVec::<[u64; 4]>::new();
        let mut sparse = HashSet::new();
        let mut visit = |op: &Operation| {
            validate_finite_parameters(op)?;
            apply(op)
        };
        for (step, column) in columns {
            // A leading sequence q0, q1, ... of one-wire gates is disjoint by
            // construction. Record its length instead of setting one bit per wire.
            let mut ordered = 0;
            for op in column.iter().take(self.num_qubits) {
                if op.matrix.is_some() || op.qubits.as_slice() != [ordered as u32] {
                    break;
                }
                visit(op).map_err(|message| ValidationError {
                    step,
                    op_index: ordered,
                    message,
                })?;
                ordered += 1;
            }
            if ordered == column.len() {
                continue;
            }
            // Bound bitmap storage by the work in this column. Sparse gates on
            // very high wire labels can use the overflow set without a wide allocation.
            occupied.clear();
            occupied.resize(self.num_qubits.div_ceil(64).min(column.len()), 0);
            sparse.clear();
            for (op_index, op) in column.iter().enumerate().skip(ordered) {
                let error = |message| ValidationError {
                    step,
                    op_index,
                    message,
                };
                if op.matrix.is_some() {
                    return Err(error(format!(
                        "Gate {} has an explicit matrix. {backend} simulation requires a built-in definition.", op.id
                    )));
                }
                for &wire in &op.qubits {
                    if wire as usize >= self.num_qubits {
                        return Err(error(format!(
                            "Qubit {wire} is out of bounds for a {}-qubit circuit.",
                            self.num_qubits
                        )));
                    }
                    let fresh = if (wire as usize) < ordered {
                        false
                    } else if let Some(word) = occupied.get_mut(wire as usize / 64) {
                        let mask = 1_u64 << (wire % 64);
                        let fresh = *word & mask == 0;
                        *word |= mask;
                        fresh
                    } else {
                        sparse.insert(wire)
                    };
                    if !fresh {
                        return Err(error(format!(
                            "Qubit {wire} is used more than once in the same timestep."
                        )));
                    }
                }
                visit(op).map_err(error)?;
            }
        }
        Ok(())
    }

    pub(super) fn execute_compact_operations(
        &self,
        depth: usize,
        backend: &str,
        checked: bool,
        apply: impl FnMut(&Operation) -> Result<(), String>,
    ) -> Result<(), ValidationError> {
        self.execute_compact_columns(
            self.steps.iter().take(depth).enumerate(),
            backend,
            checked,
            apply,
        )
    }

    pub(super) fn execute_compact_columns<'a>(
        &self,
        columns: impl Iterator<Item = (usize, &'a Vec<Operation>)>,
        backend: &str,
        checked: bool,
        mut apply: impl FnMut(&Operation) -> Result<(), String>,
    ) -> Result<(), ValidationError> {
        if !checked {
            return self.visit_compact_columns(columns, backend, apply);
        }
        for (step, column) in columns {
            for (op_index, op) in column.iter().enumerate() {
                apply(op).map_err(|message| ValidationError {
                    step,
                    op_index,
                    message,
                })?;
            }
        }
        Ok(())
    }
}

/// Compact backend selected for an authored circuit prefix.
pub enum CompactState {
    Stabilizer(super::stabilizer::StabilizerState),
    CliffordDiagonal(CliffordDiagonalState),
    Product(super::product_state::ProductState),
    PairedSite(super::paired_site::PairedSiteState),
    Grouped(super::grouped::GroupedState),
}

/// Initial execution route. ProductOrGrouped resolves controlled gates from
/// the actual wire states; an allocation failure can also require a fallback.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CompactMethod {
    Stabilizer,
    CliffordDiagonal,
    Product,
    ProductOrGrouped,
    PairedSite,
    Grouped,
}

/// Prepared routing decision borrowing the exact prefix whose wires and
/// timestep conflicts were checked. Gate-specific execution errors remain possible.
pub struct CompactPlan<'a> {
    circuit: &'a Circuit,
    depth: usize,
    method: CompactMethod,
    paired_layout: Option<PlannedLayout>,
    diagonal: Option<DiagonalPlan>,
    product_possible: bool,
}

enum PlannedLayout {
    Strips(StripPlan),
    Bell(PairLayout),
    Linear(linear::ExecutionBudget, Option<Vec<usize>>),
}

/// Storage inputs from the MPS route selected by the planner. Tensor entries
/// are complex f64 values. Factorization and readout require additional space.
#[derive(Clone, Copy, Debug)]
pub struct MpsStorage {
    pub tensor_entries: u64,
    pub max_bond: usize,
    /// Maximum simultaneous dense factor entries in a subsequent grouped retry.
    pub retry_entries: Option<usize>,
}

impl Circuit {
    /// Classify the requested prefix without evolving it, refining candidate storage costs when needed.
    pub fn plan_compact_prefix(&self, depth: usize) -> Result<CompactPlan<'_>, ValidationError> {
        self.plan_before_strips(depth)
            .map(CompactPlan::consider_strips)
    }

    fn plan_before_strips(&self, depth: usize) -> Result<CompactPlan<'_>, ValidationError> {
        self.validate_compact_input("Grouped")?;
        let mut clifford = true;
        let mut product_possible = true;
        let mut price_phase_joins = false;
        let mut conditional = false;
        // On zero input the first occupied column of a pair path can only
        // create future Bell controls with H. Each needs a distinct target.
        let first = self
            .steps
            .iter()
            .take(depth)
            .find(|layer| !layer.is_empty());
        let mut paired = if first.is_some_and(|layer| layer.len() <= self.num_qubits / 2) {
            PairPath::new(self)
        } else {
            None
        };
        let mut chain = linear::LinearChain::new(self);
        self.visit_compact_operations(depth, "Grouped", |op| {
            // A local H affects only the Bell-pair recognizer. The remaining
            // candidates accept it and its application cannot cross a site cut.
            if paired.is_none() && op.id == Gate::H && op.qubits.len() == 1 && op.params.is_empty()
            {
                return Ok(());
            }
            if !price_phase_joins && op.qubits.len() > 1 {
                price_phase_joins = DiagonalPlan::coupler_outside_grouped_phase(op);
            }
            if chain.as_mut().is_some_and(|c| !c.accept(op)) {
                chain = None;
            }
            if clifford {
                clifford = CliffordOperation::decode(op).is_ok();
            }
            if clifford {
                conditional |= matches!(op.id, Gate::CX | Gate::CZ);
            } else if product_possible {
                match (&op.id, op.qubits.as_slice()) {
                    (Gate::Custom, _) => product_possible = false,
                    (_, [_]) | (Gate::SWAP, [_, _]) => {}
                    (Gate::CX | Gate::CZ | Gate::CZPow, [_, _]) => conditional = true,
                    _ => product_possible = false,
                }
            }
            if let Some(path) = &mut paired {
                if path.accept(op).is_none() {
                    paired = None;
                } else if path.has_bell_pair() {
                    // The accepted first H/CX pair on zero input already ruled
                    // out Product, even if the rest of the path later fails.
                    product_possible = false;
                }
            }
            Ok(())
        })?;

        let native_chain_rejected = chain.is_none();
        let mut paired_layout = if clifford {
            None
        } else {
            paired
                .and_then(|p| p.finish(self.num_qubits))
                .map(PlannedLayout::Bell)
                .or_else(|| {
                    chain
                        .and_then(|c| c.execution_budget(self, depth))
                        .map(|budget| PlannedLayout::Linear(budget, None))
                })
        };
        let diagonal = if !clifford && paired_layout.is_none() && (!product_possible || conditional)
        {
            DiagonalPlan::candidate(self, depth, price_phase_joins)
        } else {
            None
        };
        if paired_layout.is_none()
            && diagonal.is_none()
            && !clifford
            && native_chain_rejected
            && (!product_possible || conditional)
        {
            paired_layout = linear::infer(self, depth)
                .map(|(budget, order)| PlannedLayout::Linear(budget, Some(order)));
        }
        let method = if clifford {
            CompactMethod::Stabilizer
        } else if paired_layout.is_some() {
            CompactMethod::PairedSite
        } else if diagonal.is_some() {
            CompactMethod::CliffordDiagonal
        } else if product_possible {
            if conditional {
                CompactMethod::ProductOrGrouped
            } else {
                CompactMethod::Product
            }
        } else {
            CompactMethod::Grouped
        };
        Ok(CompactPlan {
            circuit: self,
            depth,
            method,
            paired_layout,
            diagonal,
            product_possible,
        })
    }

    fn compact_error(
        &self,
        depth: usize,
        clifford: Option<ValidationError>,
        product: Option<ValidationError>,
        grouped: ValidationError,
    ) -> ValidationError {
        // A backend rejected statically can still supply a later, more precise
        // location than the one whose execution failed.
        [
            clifford.or_else(|| self.validate_stabilizer_prefix(depth).err()),
            product.or_else(|| self.run_product_prefix(depth).err()),
            Some(grouped),
        ]
        .into_iter()
        .flatten()
        .max_by_key(|e| (e.step, e.op_index))
        .unwrap()
    }

    pub fn run_compact_prefix(&self, depth: usize) -> Result<CompactState, ValidationError> {
        self.run_compact_prefix_with_method(depth)
            .map(|(_, state)| state)
    }

    /// Report the initial plan alongside the state that actually produced the readout.
    /// State-dependent product checks and bounded MPS trials can change the route.
    pub fn run_compact_prefix_with_method(
        &self,
        depth: usize,
    ) -> Result<(CompactMethod, CompactState), ValidationError> {
        self.run_compact_prefix_with_budget(depth, None)
    }

    /// Run the selected prefix with an optional byte limit on simultaneous
    /// grouped dense amplitude buffers. Certified strip replay also checks its
    /// estimated replay and conversion workspace against this limit. Other
    /// readouts and process overhead use additional memory. Grouped retries
    /// retain their platform ceiling and report the first over-budget gate.
    pub fn run_compact_prefix_with_budget(
        &self,
        depth: usize,
        grouped_bytes: Option<u64>,
    ) -> Result<(CompactMethod, CompactState), ValidationError> {
        match self.plan_compact_prefix(depth) {
            Ok(plan) => {
                let method = plan.method();
                plan.execute_with_budget(grouped_bytes)
                    .map(|state| (method, state))
            }
            Err(error) => {
                self.validate_compact_input("Grouped")?;
                // An unsupported gate can precede the structural error. Locate
                // it without materializing an exponential factor just to report it.
                let grouped = self
                    .visit_compact_operations(depth, "Grouped", |op| {
                        super::grouped::grouped_gate_parameter(op, &self.registry).map(|_| ())
                    })
                    .err()
                    .unwrap_or(error);
                Err(self.compact_error(depth, None, None, grouped))
            }
        }
    }
}

impl CompactPlan<'_> {
    fn consider_strips(mut self) -> Self {
        // Reserve a graph search for fallbacks where even one dense factor
        // could reach 4 GiB. Existing compact paths have already been priced.
        if matches!(
            self.method,
            CompactMethod::Grouped | CompactMethod::ProductOrGrouped
        ) && (28..=64).contains(&self.circuit.num_qubits)
            && super::grouped::may_form_large_group(self.circuit, self.depth, 28)
        {
            if let Some(plan) = StripPlan::infer(self.circuit, self.depth) {
                self.paired_layout = Some(PlannedLayout::Strips(plan));
                self.method = CompactMethod::PairedSite;
            }
        }
        self
    }

    /// Whether a caller that needs both amplitudes and wire marginals should
    /// also price the phase index. A layout inferred from the interactions
    /// or a costly suffix join can replace the grouped fallback internally.
    pub fn consider_monomial_readout(&self) -> bool {
        if self.method == CompactMethod::Grouped {
            return true;
        }
        let inferred_layout = matches!(
            self.paired_layout,
            Some(PlannedLayout::Strips(_) | PlannedLayout::Linear(_, Some(_)))
        );
        !self.product_possible
            && (inferred_layout || self.diagonal.as_ref().is_some_and(|p| p.priced_suffix_join))
    }

    /// Estimated live bytes for certified strip replay and conversion to the readout MPS.
    pub fn strip_replay_workspace_bytes(&self) -> Option<u64> {
        match self.paired_layout.as_ref()? {
            PlannedLayout::Strips(plan) => Some(plan.workspace_bytes),
            _ => None,
        }
    }

    /// Structural bounds for a fixed layout, or the admitted budget for an
    /// observed-rank trial. A trial can briefly exceed its retained-tensor
    /// allowance while it factors a crossing gate and checks the new bond.
    pub fn mps_storage(&self) -> Option<MpsStorage> {
        match self.paired_layout.as_ref()? {
            PlannedLayout::Strips(plan) => Some(MpsStorage {
                tensor_entries: plan.output_entries,
                max_bond: plan.max_output_bond,
                retry_entries: None,
            }),
            PlannedLayout::Bell(_) => Some(MpsStorage {
                // One diagonal edge per neighboring pair of sites gives rank at most two.
                tensor_entries: self.circuit.num_qubits.div_ceil(2) as u64 * 4 * 2 * 2,
                max_bond: 2,
                retry_entries: None,
            }),
            PlannedLayout::Linear(
                linear::ExecutionBudget::Static {
                    tensor_entries,
                    max_bond,
                },
                _,
            ) => Some(MpsStorage {
                tensor_entries: *tensor_entries,
                max_bond: *max_bond,
                retry_entries: None,
            }),
            PlannedLayout::Linear(linear::ExecutionBudget::Observed { max_entries }, _) => {
                let max_bond = 1 << linear::MAX_BOND_LOG2;
                let layout_entries =
                    self.circuit.num_qubits.div_ceil(2) as u64 * 4 * (max_bond * max_bond) as u64;
                Some(MpsStorage {
                    tensor_entries: layout_entries.min(*max_entries as u64),
                    max_bond,
                    retry_entries: Some(MAX_GROUPED_RETRY_ENTRIES),
                })
            }
        }
    }
    pub fn method(&self) -> CompactMethod {
        self.method
    }

    /// Estimated working storage for the diagonal suffix and optional one-wire
    /// readout, excluding the Clifford tableau.
    pub fn diagonal_phase_bytes(&self) -> usize {
        self.diagonal.as_ref().map_or(0, DiagonalPlan::phase_bytes)
    }

    /// Execute using the validated wire layout and the cached pair ordering.
    pub fn execute(self) -> Result<CompactState, ValidationError> {
        self.execute_with_budget(None)
    }

    /// Execute this plan with the grouped dense-buffer limit described by
    /// [`Circuit::run_compact_prefix_with_budget`].
    pub fn execute_with_budget(
        self,
        grouped_bytes: Option<u64>,
    ) -> Result<CompactState, ValidationError> {
        let mut clifford_error = None;
        if self.method == CompactMethod::Stabilizer {
            match self.circuit.execute_clifford_prefix(self.depth) {
                Ok(state) => return Ok(CompactState::Stabilizer(state)),
                Err(e) => clifford_error = Some(e),
            }
        }
        let mut product_error = None;
        if self.product_possible {
            match self.circuit.execute_product_prefix(self.depth, true) {
                Ok(state) => return Ok(CompactState::Product(state)),
                Err(e) => product_error = Some(e),
            }
        }
        if self.paired_layout.is_none()
            || matches!(
                self.paired_layout,
                Some(PlannedLayout::Linear(_, Some(_)) | PlannedLayout::Strips(_))
            )
        {
            if let Some(state) = product_error
                .as_ref()
                .and_then(|e| self.circuit.grouped_phase_prefix(self.depth, e.step))
            {
                return Ok(CompactState::Grouped(state));
            }
        }
        if let Some(diagonal) = self.diagonal {
            return diagonal
                .execute(self.circuit)
                .map(CompactState::CliffordDiagonal);
        }
        let mut grouped_budget = grouped_bytes.map(super::grouped::DenseBudget::caller);
        if let Some(state) = self.paired_layout.and_then(|layout| match layout {
            PlannedLayout::Strips(plan) => {
                // A declined replay must not fall through to an unlimited dense allocation.
                grouped_budget = Some(super::grouped::DenseBudget::for_retry(
                    grouped_budget,
                    MAX_GROUPED_RETRY_ENTRIES as u64 * size_of::<num_complex::Complex64>() as u64,
                ));
                if grouped_bytes.is_some_and(|limit| plan.workspace_bytes > limit) {
                    None
                } else {
                    strip_replay::run(self.circuit, self.depth, &plan)
                }
            }
            PlannedLayout::Bell(p) => p.execute(self.circuit, self.depth),
            PlannedLayout::Linear(budget, order) => {
                if matches!(budget, linear::ExecutionBudget::Observed { .. }) {
                    grouped_budget = Some(super::grouped::DenseBudget::for_retry(
                        grouped_budget,
                        MAX_GROUPED_RETRY_ENTRIES as u64
                            * size_of::<num_complex::Complex64>() as u64,
                    ));
                }
                linear::execute(self.circuit, self.depth, budget, order.as_deref())
            }
        }) {
            return Ok(CompactState::PairedSite(state));
        }
        self.circuit
            .execute_grouped_prefix(self.depth, true, grouped_budget)
            .map(CompactState::Grouped)
            .map_err(|e| {
                // When enforcing a caller's budget, report the actual grouped gate
                // that stopped execution, even if a static route rejects a later gate.
                if grouped_bytes.is_some() {
                    e
                } else {
                    self.circuit
                        .compact_error(self.depth, clifford_error, product_error, e)
                }
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::BasisIndex;

    fn push(circuit: &mut Circuit, gate: Gate, wires: &[u32], params: &[f32]) {
        circuit
            .steps
            .push(vec![Operation::new(gate, wires.to_vec(), params.to_vec())]);
    }

    #[test]
    fn entangled_local_prefix_switches_to_mps_when_a_rotation_breaks_clifford_structure() {
        let mut circuit = Circuit::new(16);
        push(&mut circuit, Gate::H, &[0], &[]);
        for q in 0..15 {
            push(&mut circuit, Gate::CX, &[q, q + 1], &[]);
        }
        push(&mut circuit, Gate::Rz, &[15], &[0.5]);
        assert_eq!(
            circuit.plan_compact_prefix(16).unwrap().method(),
            CompactMethod::Stabilizer
        );
        let CompactState::PairedSite(state) = circuit.run_compact_prefix(17).unwrap() else {
            panic!("expected automatic MPS");
        };
        let zero = BasisIndex::ZERO;
        let ones = BasisIndex::from(u16::MAX);
        let a = state.amplitude_wide(&zero).unwrap();
        let b = state.amplitude_wide(&ones).unwrap();
        assert!((a.norm_sqr() - 0.5).abs() < 1e-12);
        assert!((b / a - num_complex::Complex64::from_polar(1.0, 0.5)).norm() < 1e-12);
        let shots = state.sample_wide(128, 53);
        assert!(shots.contains(&zero) && shots.contains(&ones));
        assert!(shots.iter().all(|s| s == &zero || s == &ones));
        push(&mut circuit, Gate::CX, &[0, 15], &[]);
        // Closing the ring needs a new site order. Its CNOT clears q15 on
        // the all-one branch and must retain the relative phase from Rz.
        let plan = circuit.plan_compact_prefix(18).unwrap();
        assert!(matches!(
            plan.paired_layout,
            Some(PlannedLayout::Linear(_, Some(_)))
        ));
        let CompactState::PairedSite(ring) = plan.execute().unwrap() else {
            panic!("expected reordered MPS");
        };
        assert!((ring.amplitude_wide(&zero).unwrap() - a).norm() < 1e-12);
        assert!((ring.amplitude_wide(&0x7fffu32.into()).unwrap() - b).norm() < 1e-12);
        // Six distinct neighbors cannot all be in this site's three-site window.
        for q in 2..=5 {
            push(&mut circuit, Gate::CX, &[0, q], &[]);
        }
        assert_ne!(
            circuit
                .plan_compact_prefix(circuit.steps.len())
                .unwrap()
                .method(),
            CompactMethod::PairedSite
        );
    }

    #[test]
    fn cz_selects_tableau_until_a_non_clifford_gate() {
        let mut circuit = Circuit::new(100);
        push(&mut circuit, Gate::H, &[0], &[]);
        push(&mut circuit, Gate::H, &[99], &[]);
        push(&mut circuit, Gate::CZ, &[99, 0], &[]);
        assert!(matches!(
            circuit.run_compact_prefix(3).unwrap(),
            CompactState::Stabilizer(_)
        ));
        push(&mut circuit, Gate::Rz, &[0], &[0.3]);
        let plan = circuit.plan_compact_prefix(4).unwrap();
        assert_eq!(plan.method(), CompactMethod::ProductOrGrouped);
        assert!(matches!(plan.execute().unwrap(), CompactState::Grouped(_)));
    }

    #[test]
    fn ordered_prefix_and_sparse_tail_share_wire_occupancy() {
        for target in [1, 2] {
            let mut circuit = Circuit::new(257);
            circuit.steps.push(vec![
                Operation::new(Gate::H, vec![0], vec![]),
                Operation::new(Gate::H, vec![1], vec![]),
                Operation::new(Gate::CX, vec![256, target], vec![]),
            ]);
            let plan = circuit.plan_compact_prefix(1);
            if target == 1 {
                let err = plan.err().unwrap();
                assert_eq!((err.step, err.op_index), (0, 2));
                assert!(err.message.contains("Qubit 1 is used more than once"));
            } else {
                assert_eq!(plan.unwrap().method(), CompactMethod::Stabilizer);
            }
        }
    }

    #[test]
    fn grouping_depends_on_the_wire_state_for_conditional_gates() {
        for (angle, separable) in [(0.0, true), (0.7, false)] {
            let mut circuit = Circuit::new(2);
            push(&mut circuit, Gate::Ry, &[0], &[angle]);
            push(&mut circuit, Gate::CX, &[0, 1], &[]);
            let product = circuit.plan_compact_prefix(1).unwrap();
            assert_eq!(product.method(), CompactMethod::Product);
            let plan = circuit.plan_compact_prefix(2).unwrap();
            assert_eq!(plan.method(), CompactMethod::ProductOrGrouped);
            let state = plan.execute().unwrap();
            match (state, separable) {
                (CompactState::Product(state), true) => {
                    let expected = circuit.run_product_prefix(2).unwrap();
                    assert_eq!(state.sample_wide(64, 53), expected.sample_wide(64, 53));
                    for q in 0..4 {
                        assert_eq!(state.amplitude(q), expected.amplitude(q));
                    }
                }
                (CompactState::Grouped(state), false) => {
                    let expected = circuit.run_grouped_prefix(2).unwrap();
                    assert_eq!(state.sample_wide(64, 53), expected.sample_wide(64, 53));
                    for q in 0..4 {
                        assert_eq!(
                            state.amplitude_wide(&BasisIndex::from(q as u32)),
                            expected.amplitude_wide(&BasisIndex::from(q as u32))
                        );
                    }
                }
                _ => panic!("wrong backend"),
            }
        }
    }

    #[test]
    fn budget_is_charged_only_when_grouped_evolution_allocates_dense_factors() {
        let mut c = Circuit::new(22);
        push(&mut c, Gate::H, &[0], &[]);
        for q in 1..22 {
            push(&mut c, Gate::CX, &[0, q], &[]);
        }
        let clifford = c.steps.len();
        push(&mut c, Gate::ZPow, &[0], &[0.25]);
        push(&mut c, Gate::H, &[0], &[]);
        push(&mut c, Gate::CX, &[0, 21], &[]);
        assert!(matches!(
            c.run_compact_prefix_with_budget(clifford, Some(0))
                .unwrap()
                .1,
            CompactState::Stabilizer(_)
        ));
        assert!(matches!(
            c.run_compact_prefix_with_budget(clifford + 2, Some(0))
                .unwrap()
                .1,
            CompactState::CliffordDiagonal(_)
        ));
        let err = c
            .run_compact_prefix_with_budget(clifford + 3, Some(0))
            .err()
            .unwrap();
        assert_eq!((err.step, err.op_index), (1, 0));
        assert!(err.message.contains("CX on [0, 1]"));

        // A compact grouped phase graph stores weights and inline spectators,
        // including when the connected factor spans the whole register.
        let mut phase = Circuit::new(22);
        phase
            .initial_preps
            .fill(Some(crate::types::QubitPrep::Plus));
        for q in 1..22 {
            push(&mut phase, Gate::CZPow, &[0, q], &[0.5]);
        }
        let (_, CompactState::Grouped(state)) = phase
            .run_compact_prefix_with_budget(phase.steps.len(), Some(0))
            .unwrap()
        else {
            panic!("expected compact grouped phase evolution");
        };
        assert_eq!(state.largest_group_size(), 22);
        let CompactState::Grouped(reference) = phase.run_compact_prefix(phase.steps.len()).unwrap()
        else {
            panic!("expected unbounded compact grouped phase evolution");
        };
        assert_eq!(state.sample(128, 7), reference.sample(128, 7));
        assert_eq!(state.amplitude(3), reference.amplitude(3));
    }

    #[test]
    fn crossing_bell_pairs_retry_with_small_actual_groups_when_the_mps_rank_grows() {
        let mut circuit = Circuit::new(32);
        // These phases are identity on |0...0>, but make the static
        // connectivity estimate a single 32-wire factor.
        for q in 1..32 {
            push(&mut circuit, Gate::CRz, &[q - 1, q], &[0.125]);
        }
        // Separate the ends of eight independent Bell pairs by adjacent swaps.
        // Seven crossing pairs already require a Schmidt rank of 128.
        for q in (0..16).step_by(2) {
            push(&mut circuit, Gate::H, &[q], &[]);
            push(&mut circuit, Gate::CX, &[q, q + 1], &[]);
        }
        for pair in 1..8 {
            for q in (pair..2 * pair).rev() {
                push(&mut circuit, Gate::SWAP, &[q, q + 1], &[]);
            }
        }
        let direct = circuit.plan_compact_prefix(circuit.steps.len()).unwrap();
        assert_eq!(direct.method(), CompactMethod::Grouped);
        let CompactState::Grouped(direct) = direct.execute().unwrap() else {
            panic!("expected grouped")
        };
        // The two H layers cancel, but the conservative bit analysis no longer
        // knows the CRz controls are zero. Exercise the actual retry as well.
        for _ in 0..2 {
            circuit.steps.insert(
                0,
                (0..32)
                    .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                    .collect(),
            );
        }
        let plan = circuit.plan_compact_prefix(circuit.steps.len()).unwrap();
        assert!(matches!(
            plan.paired_layout,
            Some(PlannedLayout::Linear(
                linear::ExecutionBudget::Observed { .. },
                None
            ))
        ));
        // The eighth Bell factor needs 64 bytes beside seven other live
        // 64-byte factors, after observed MPS execution hands off to grouped.
        let error = circuit
            .run_compact_prefix_with_budget(circuit.steps.len(), Some(511))
            .err()
            .unwrap();
        assert_eq!((error.step, error.op_index), (48, 0));
        assert!(error.message.contains("64 bytes with 448 bytes"));
        let (_, CompactState::Grouped(bounded)) = circuit
            .run_compact_prefix_with_budget(circuit.steps.len(), Some(512))
            .unwrap()
        else {
            panic!("expected bounded grouped retry");
        };
        let CompactState::Grouped(state) = plan.execute().unwrap() else {
            panic!("expected an exact grouped retry");
        };
        assert_eq!(state.largest_group_size(), 2);
        assert_eq!(direct.largest_group_size(), 2);
        assert_eq!(state.sample(128, 7), direct.sample(128, 7));
        assert_eq!(bounded.sample(128, 7), state.sample(128, 7));
        let amp = 1.0 / 16.0;
        for bits in [0_u32, 1, 0xab, 0xff] {
            assert!(
                (state.amplitude_wide(&(bits | bits << 8).into()).unwrap().re - amp).abs() < 1e-12
            );
        }
        assert_eq!(state.amplitude_wide(&1u8.into()).unwrap().norm(), 0.0);
    }

    #[test]
    fn one_recognizer_selects_tableau_pair_path_then_grouped() {
        let mut circuit = Circuit::new(4);
        for (a, b) in [(2, 0), (3, 1)] {
            push(&mut circuit, Gate::H, &[a], &[]);
            push(&mut circuit, Gate::CX, &[a, b], &[]);
        }
        push(&mut circuit, Gate::CZPow, &[0, 1], &[0.25]);
        push(&mut circuit, Gate::CZPow, &[0, 1], &[0.25]);
        assert_eq!(
            circuit.plan_compact_prefix(4).unwrap().method(),
            CompactMethod::Stabilizer
        );
        let plan = circuit.plan_compact_prefix(5).unwrap();
        assert_eq!(plan.method(), CompactMethod::PairedSite);
        let CompactState::PairedSite(state) = plan.execute().unwrap() else {
            panic!("wrong backend")
        };
        let expected = circuit.run_grouped_prefix(5).unwrap();
        for i in 0..16u32 {
            let addr = BasisIndex::from(i);
            assert!(
                (state.amplitude_wide(&addr).unwrap() - expected.amplitude_wide(&addr).unwrap())
                    .norm()
                    < 1e-12
            );
        }
        assert_eq!(
            circuit.plan_compact_prefix(6).unwrap().method(),
            CompactMethod::Grouped
        );
    }

    #[test]
    fn planning_is_prefix_local_and_runner_preserves_earliest_unsupported_location() {
        let mut circuit = Circuit::new(2);
        push(&mut circuit, Gate::Ry, &[0], &[0.1]);
        push(&mut circuit, Gate::Custom, &[0], &[]);
        push(&mut circuit, Gate::X, &[2], &[]);
        assert_eq!(
            circuit.plan_compact_prefix(1).unwrap().method(),
            CompactMethod::Product
        );
        let planning_error = circuit.plan_compact_prefix(3).err().unwrap();
        assert_eq!((planning_error.step, planning_error.op_index), (2, 0));
        let error = circuit.run_compact_prefix(3).err().unwrap();
        let grouped = circuit.run_grouped_prefix(3).unwrap_err();
        assert_eq!(
            (error.step, error.op_index, error.message),
            (1, 0, grouped.message)
        );
    }
}
