//! A tensor product of independent state vectors. A multi-wire gate reserves
//! space for the combined state before joining the factors it acts on.
use super::circuit::{Circuit, ValidationError};
use super::compact::gate_parameter;
use super::engine::OtherQubitStateIterator;
use super::gates::registry::GateRegistry;
use super::product_state::{z_eigenvalue, Wire};
use super::types::{Gate, GateMatrix, Operation, QubitPrep};
use num_complex::Complex64;
use smallvec::SmallVec;
use std::alloc::Layout;

mod bound;
mod budget;
pub use bound::amplitude_bound;
pub(super) use bound::{
    certifies_product_operations, estimated_factor_visits, may_form_large_group,
};
pub(super) use budget::DenseBudget;

mod dense;
pub(in crate::core) mod fragments;
mod independent;
mod independent_cdf;
mod independent_sum;
mod layer_cdf;
mod leaf_product;
mod mass;
mod matrix_pairs;
#[cfg(not(target_arch = "wasm32"))]
mod ordered_norm;
mod phase;
pub(in crate::core) mod phase_batch;
mod phase_layer;
mod phase_prefix;
pub(super) use phase_prefix::DENSE_COMPAT_MAX_WIRES;
mod phase_update;
pub(super) use phase_update::PhaseKind;
mod readout;
mod real_rows;
#[cfg(not(target_arch = "wasm32"))]
mod real_run;
mod rejoin;
mod schedule;
mod schmidt;
mod split;

#[cfg(not(target_arch = "wasm32"))]
const DENSE_FACTOR_WIRES: usize = 16;
// Minimum factor size to probe before a full singleton split check.
const MIN_PROBE_WIRES: usize = 9;

pub(super) fn grouped_gate_parameter(
    op: &Operation,
    registry: &GateRegistry,
) -> Result<f64, String> {
    let param = gate_parameter(op, registry)?;
    if op.id == Gate::Custom {
        return Err("Gate Custom is unsupported by the grouped simulator.".into());
    }
    Ok(param)
}

/// Reserve the exponential allocation before changing the source factors.
/// Vec requires an addressable allocation of at most isize::MAX bytes.
fn reserve_group(width: usize) -> Result<(usize, Vec<Complex64>), String> {
    let (len, layout) = u32::try_from(width)
        .ok()
        .and_then(|shift| 1usize.checked_shl(shift))
        .and_then(|len| Layout::array::<Complex64>(len).ok().map(|layout| (len, layout)))
        .ok_or_else(|| format!(
            "A {width}-qubit group needs 2^{width} complex amplitudes, exceeding the addressable allocation size of this build. Use fewer jointly entangled qubits."
        ))?;
    let mut amplitudes = Vec::new();
    amplitudes.try_reserve_exact(len).map_err(|_| format!(
        "Could not reserve {} bytes for a {width}-qubit group. Reduce the number of jointly entangled qubits or use a host with more memory.",
        layout.size()
    ))?;
    Ok((len, amplitudes))
}

// Populate a reserved two-factor join without initializing and revisiting
// the output. Retain the original left-to-right complex multiplication.
fn append_tensor(low: &[Complex64], high: &[Complex64], out: &mut Vec<Complex64>) {
    #[cfg(not(target_arch = "wasm32"))]
    use rayon::prelude::*;
    #[cfg(not(target_arch = "wasm32"))]
    let len = low.len() * high.len();
    if let &[a, b] = low {
        let (a, b) = (Complex64::ONE * a, Complex64::ONE * b);
        #[cfg(not(target_arch = "wasm32"))]
        if ordered_norm::uses_parallel_tiles(len) {
            // Share the rounded lower products across every output row.
            let pair = [a, b];
            out.par_extend((0..len).into_par_iter().map(|i| pair[i & 1] * high[i >> 1]));
            return;
        }
        out.extend(high.iter().flat_map(|&z| [a * z, b * z]));
    } else {
        #[cfg(not(target_arch = "wasm32"))]
        if ordered_norm::uses_parallel_tiles(len) {
            out.par_extend(
                (0..len)
                    .into_par_iter()
                    .map(rejoin::pair_entries(low, high)),
            );
            return;
        }
        for &h in high {
            out.extend(low.iter().map(|&l| (Complex64::ONE * l) * h));
        }
    }
}

#[derive(Debug, Clone)]
enum FactorState {
    Single(Wire),
    Group(Vec<Complex64>),
}

impl FactorState {
    fn dense_bytes(&self) -> u64 {
        match self {
            Self::Single(_) => 0,
            Self::Group(values) => (values.capacity() * size_of::<Complex64>()) as u64,
        }
    }
}

#[derive(Debug, Clone)]
struct Factor {
    // Append order determines tensor bit order and seeded readout order.
    order: usize,
    // wires[i] is the physical wire for bit i of this factor's amplitude index.
    wires: SmallVec<[u32; 1]>,
    state: FactorState,
}

/// Physical target and optional control supported by the native pair kernel.
fn dense_pair_operands(op: &Operation) -> Option<(u32, Option<u32>)> {
    match (&op.id, op.qubits.as_slice()) {
        (Gate::H | Gate::Rx | Gate::Ry | Gate::Rz, &[target]) => Some((target, None)),
        (Gate::CX, &[control, target]) => Some((target, Some(control))),
        _ => None,
    }
}

#[derive(Default)]
struct EvolutionScratch {
    #[cfg(not(target_arch = "wasm32"))]
    real: real_run::Run,
    division: Option<(usize, f64)>,
    tiles: dense::GateTiles,
}

enum FactorUpdate {
    CheckSplit(Option<usize>),
    Complete,
    DivideLater(f64),
}

// A large two-column minor on every wire rules out the existing
// exact singleton split. A failed probe always keeps the full test.
fn needs_split_check(values: &[Complex64], width: usize, norm: f64) -> bool {
    width < MIN_PROBE_WIRES || !split::all_wires_resist_split(values, width, norm)
}

impl Factor {
    fn amplitudes(&self) -> &[Complex64] {
        match &self.state {
            FactorState::Single(wire) => &wire.amplitudes,
            FactorState::Group(values) => values,
        }
    }

    fn local_bit(&self, wire: u32) -> usize {
        self.wires
            .iter()
            .position(|&w| w == wire)
            .expect("factor contains operand")
    }

    fn apply_matrix(
        &mut self,
        op: &Operation,
        registry: &GateRegistry,
        param: f64,
        input_norm: f64,
        scratch: &mut EvolutionScratch,
    ) -> Result<FactorUpdate, String> {
        if matches!(op.id, Gate::XPow | Gate::YPow | Gate::CXPow | Gate::CYPow) {
            let squared_norm = self
                .apply_power_pairs(op, param, input_norm, &mut scratch.tiles)
                .expect("validated power gate on grouped amplitudes");
            return self.finish_pair_update(op, squared_norm);
        }
        let Some(GateMatrix::BigEndian(matrix)) = registry.eval(&op.id, &op.params, &op.qubits)
        else {
            return Err(format!("Could not evaluate built-in gate {}.", op.id));
        };
        self.apply_evaluated_matrix(op, &matrix, input_norm, scratch)
    }

    fn apply_evaluated_matrix(
        &mut self,
        op: &Operation,
        matrix: &nalgebra::DMatrix<num_complex::Complex32>,
        input_norm: f64,
        scratch: &mut EvolutionScratch,
    ) -> Result<FactorUpdate, String> {
        if let Some(squared_norm) = self
            .apply_dense_pairs(op, matrix, input_norm, &mut scratch.tiles)
            .or_else(|| self.apply_matrix_pairs(op, matrix, input_norm, &mut scratch.tiles))
        {
            return self.finish_pair_update(op, squared_norm);
        }
        if input_norm != 1.0 {
            self.materialize_norm(input_norm);
        }
        self.apply_matrix_entries(op, matrix);
        self.normalize_group(op)
    }

    fn finish_pair_update(
        &mut self,
        op: &Operation,
        squared_norm: f64,
    ) -> Result<FactorUpdate, String> {
        let defer = !cfg!(target_arch = "wasm32") && self.wires.len() >= MIN_PROBE_WIRES;
        self.finish_normalization(op, squared_norm.sqrt(), defer)
    }

    fn matrix_bits(&self, op: &Operation) -> SmallVec<[usize; 3]> {
        // The lowest physical operand is the most significant registry bit,
        // including reversed controls. Factor bits can be in any order.
        let mut wires = SmallVec::<[u32; 3]>::from_slice(&op.qubits);
        wires.sort_unstable_by(|a, b| b.cmp(a));
        wires.iter().map(|&wire| self.local_bit(wire)).collect()
    }

    fn apply_matrix_entries(
        &mut self,
        op: &Operation,
        matrix: &nalgebra::DMatrix<num_complex::Complex32>,
    ) {
        let bits = self.matrix_bits(op);
        let dimension = 1 << bits.len();
        let mut offsets = [0; 8];
        for (index, offset) in offsets[..dimension].iter_mut().enumerate() {
            for (i, &local_bit) in bits.iter().enumerate() {
                *offset |= ((index >> i) & 1) << local_bit;
            }
        }
        let FactorState::Group(values) = &mut self.state else {
            unreachable!("one-wire operations retain their singleton state")
        };
        let mut input = [Complex64::ZERO; 8];
        for base in OtherQubitStateIterator::new(self.wires.len(), &bits) {
            for local in 0..dimension {
                input[local] = values[base | offsets[local]];
            }
            for row in 0..dimension {
                values[base | offsets[row]] = (0..dimension)
                    .map(|col| {
                        let z = matrix[(row, col)];
                        Complex64::new(f64::from(z.re), f64::from(z.im)) * input[col]
                    })
                    .sum();
            }
        }
    }

    fn materialize_norm(&mut self, norm: f64) {
        let FactorState::Group(values) = &mut self.state else {
            unreachable!("pending dense division")
        };
        Self::divide_group(values, norm);
    }

    fn divide_group(values: &mut [Complex64], norm: f64) {
        #[cfg(not(target_arch = "wasm32"))]
        if values.len() >= 1 << DENSE_FACTOR_WIRES {
            use rayon::prelude::*;
            values.par_chunks_mut(4096).for_each(|chunk| {
                for value in chunk {
                    *value /= norm;
                }
            });
            return;
        }
        for value in values {
            *value /= norm;
        }
    }

    fn normalize_group(&mut self, op: &Operation) -> Result<FactorUpdate, String> {
        let FactorState::Group(values) = &mut self.state else {
            unreachable!("normalizing a joined factor")
        };
        // The registry stores unitary coefficients as f32. Normalize the
        // complete factor, preserving relative amplitudes across subspaces.
        #[cfg(not(target_arch = "wasm32"))]
        let norm = ordered_norm::sum(values).sqrt();
        #[cfg(target_arch = "wasm32")]
        let norm = mass::ordered_sum(values).sqrt();
        self.finish_normalization(op, norm, false)
    }

    fn finish_normalization(
        &mut self,
        op: &Operation,
        norm: f64,
        can_defer: bool,
    ) -> Result<FactorUpdate, String> {
        let FactorState::Group(values) = &mut self.state else {
            unreachable!("normalizing a joined factor")
        };
        if norm == 0.0 || !norm.is_finite() {
            return Err(format!("Gate {} produced invalid amplitudes.", op.id));
        }
        let check_split = op.qubits.len() > 1 && needs_split_check(values, self.wires.len(), norm);
        if check_split {
            return Ok(FactorUpdate::CheckSplit(self.prepare_split(norm)));
        }
        if norm != 1.0 {
            if can_defer {
                return Ok(FactorUpdate::DivideLater(norm));
            }
            Self::divide_group(values, norm);
        }
        Ok(FactorUpdate::Complete)
    }

    fn prepare_split(&mut self, norm: f64) -> Option<usize> {
        if norm == 1.0 {
            return None;
        }
        let FactorState::Group(values) = &mut self.state else {
            unreachable!("splitting a joined factor")
        };
        #[cfg(not(target_arch = "wasm32"))]
        if self.wires.len() >= DENSE_FACTOR_WIRES {
            return Some(split::divide_and_find_pivot(values, norm));
        }
        Self::divide_group(values, norm);
        None
    }
}

/// A pure state whose independent factors partition the physical wires.
#[derive(Debug, Clone)]
pub struct GroupedState {
    num_qubits: usize,
    factors: Vec<Factor>,
    // Ordinary wires map to a factor slot. Terminal phase wires map to
    // factors.len() + their local bit, since that factor is readout-only.
    wire_locations: Vec<u32>,
    next_order: usize,
    #[cfg(not(target_arch = "wasm32"))]
    widest_split: usize,
    // Compact terminal factor, in the same position as the last dense join.
    phase: Option<Box<phase_prefix::PhaseFactor>>,
    dense_budget: Option<DenseBudget>,
    // Factor slots and amplitudes are immutable once the prepared state is returned.
    sampling_checkpoints: std::sync::OnceLock<Vec<readout::FactorCheckpoints>>,
}

impl Circuit {
    /// Executes up to `step_count` columns using independent factors. A gate
    /// whose group cannot be allocated returns its authored location.
    /// Separable single wires can leave a factor after a gate.
    pub fn run_grouped_prefix(&self, step_count: usize) -> Result<GroupedState, ValidationError> {
        self.run_grouped_prefix_with_budget(step_count, None)
    }

    /// Limit simultaneous heap storage for grouped dense complex amplitudes
    /// during evolution, including the inputs and output of a join. Inline
    /// wire states, gate scratch, metadata, and subsequent readout use additional memory.
    /// A join may reuse capacity retained by an earlier in-place split when
    /// a fresh allocation would exceed the limit.
    /// On a rejected join, evolution can restart with a smaller effective
    /// limit to retain storage that an earlier split or join released.
    /// Each attempt drops its factors before the next starts.
    /// A limit of zero allows execution while all factors stay inline.
    pub fn run_grouped_prefix_with_budget(
        &self,
        step_count: usize,
        grouped_bytes: Option<u64>,
    ) -> Result<GroupedState, ValidationError> {
        self.validate_compact_input("Grouped")?;
        self.execute_grouped_prefix(step_count, false, grouped_bytes.map(DenseBudget::caller))
    }

    fn execute_grouped_once(
        &self,
        step_count: usize,
        checked: bool,
        dense_budget: Option<DenseBudget>,
        recovery: &mut budget::Recovery,
    ) -> Result<GroupedState, ValidationError> {
        let mut factors = Vec::new();
        factors
            .try_reserve_exact(self.num_qubits)
            .map_err(|_| ValidationError {
                step: 0,
                op_index: 0,
                message: format!(
                    "Could not reserve memory for {} independent qubits.",
                    self.num_qubits
                ),
            })?;
        let mut wire_locations = Vec::new();
        wire_locations
            .try_reserve_exact(self.num_qubits)
            .map_err(|_| ValidationError {
                step: 0,
                op_index: 0,
                message: format!(
                    "Could not reserve the wire index for {} qubits.",
                    self.num_qubits
                ),
            })?;
        for i in 0..self.num_qubits {
            wire_locations.push(i as u32);
            let prep = self
                .initial_preps
                .get(i)
                .copied()
                .flatten()
                .unwrap_or(QubitPrep::Zero);
            factors.push(Factor {
                order: i,
                wires: SmallVec::from_buf([i as u32]),
                state: FactorState::Single(Wire::new(prep)),
            });
        }
        let mut state = GroupedState {
            num_qubits: self.num_qubits,
            factors,
            wire_locations,
            next_order: self.num_qubits,
            #[cfg(not(target_arch = "wasm32"))]
            widest_split: 0,
            phase: None,
            sampling_checkpoints: Default::default(),
            dense_budget,
        };
        let mut scratch = EvolutionScratch::default();
        if let Err(e) = self.evolve_grouped(step_count, checked, &mut state, &mut scratch) {
            if let Some(b) = state.dense_budget {
                recovery.record(b);
            }
            return Err(e);
        }
        #[cfg(not(target_arch = "wasm32"))]
        scratch.real.finish(&mut state);
        state.take_input_norm(&mut scratch.division, None);
        // swap_remove keeps gate updates local. Restore append order once for
        // floating-point products, support queries and the public seeded sampler.
        if state.next_order != self.num_qubits {
            state.factors.sort_unstable_by_key(|f| f.order);
            for (slot, f) in state.factors.iter().enumerate() {
                for &q in &f.wires {
                    state.wire_locations[q as usize] = slot as u32;
                }
            }
        }
        Ok(state)
    }
}

impl GroupedState {
    fn factor_index(&self, wire: u32) -> usize {
        self.wire_locations[wire as usize] as usize
    }

    fn singleton(&self, wire: u32) -> Option<&Wire> {
        match &self.factors[self.factor_index(wire)].state {
            FactorState::Single(state) => Some(state),
            FactorState::Group(_) => None,
        }
    }

    // Tensor the sources into the already reserved buffer, in factor append
    // order. Multiplying by ONE first preserves the original signed zeros.
    fn populate_join(&self, inputs: &[u32], len: usize, values: &mut Vec<Complex64>) {
        if let &[high_wire, low_wire] = inputs {
            let low = self.factors[self.factor_index(low_wire)].amplitudes();
            let high = self.factors[self.factor_index(high_wire)].amplitudes();
            append_tensor(low, high, values);
            return;
        }
        self.populate_product(inputs, len, values);
    }

    fn join(&mut self, operands: &[u32], gate: &Gate) -> Result<usize, String> {
        if let &[wire] = operands {
            return Ok(self.factor_index(wire));
        }
        // Keep a representative physical wire for each input factor. Its slot
        // may change when a preceding input is removed.
        let mut inputs = SmallVec::<[u32; 3]>::from_slice(operands);
        inputs.sort_unstable_by_key(|&q| self.factors[self.factor_index(q)].order);
        inputs.dedup_by_key(|q| self.factor_index(*q));
        if let &[q] = inputs.as_slice() {
            return Ok(self.factor_index(q));
        }
        let width = inputs
            .iter()
            .map(|&q| self.factors[self.factor_index(q)].wires.len())
            .sum::<usize>();
        let retained = if self.dense_budget.is_some() {
            self.join_storage(&inputs, width, gate, operands)?
        } else {
            None
        };
        let mut wires = SmallVec::new();
        wires
            .try_reserve_exact(width)
            .map_err(|_| format!("Could not reserve wire indices for a {width}-qubit group."))?;
        #[cfg(not(target_arch = "wasm32"))]
        let retained = retained.or_else(|| self.grow_input(&inputs, width));
        let values = if let Some((slot, len)) = retained {
            self.expand_input(&inputs, slot, len)
        } else {
            let (len, mut values) = reserve_group(width)
                .map_err(|reason| format!("Gate {gate} on {operands:?}: {reason}"))?;
            self.populate_join(&inputs, len, &mut values);
            values
        };
        // Concatenate the local wire lists. Each source amplitude depends on
        // just its contiguous field of bits in the new factor.
        for &representative in inputs.iter().rev() {
            let index = self.factor_index(representative);
            let factor = self.factors.swap_remove(index);
            if let Some(budget) = &mut self.dense_budget {
                budget.live -= factor.state.dense_bytes();
            }
            wires.extend(factor.wires);
            if let Some(moved) = self.factors.get(index) {
                for &q in &moved.wires {
                    self.wire_locations[q as usize] = index as u32;
                }
            }
        }
        for &q in &wires {
            self.wire_locations[q as usize] = self.factors.len() as u32;
        }
        let state = FactorState::Group(values);
        if let Some(budget) = &mut self.dense_budget {
            // The moved capacity is still counted in live. Its retired slot
            // had zero capacity, so the removal loop did not subtract it.
            if retained.is_none() {
                budget.live += state.dense_bytes();
            }
            budget.observe_capacity(state.dense_bytes());
            debug_assert!(budget.live <= budget.limit);
        }
        self.factors.push(Factor {
            order: self.next_order,
            wires,
            state,
        });
        self.next_order += 1;
        Ok(self.factors.len() - 1)
    }

    // A registry matrix on the same factor can consume the pending
    // division on load. A join, phase update or public readout needs
    // normalized amplitudes first. A wire relabel leaves the factor
    // slot and its values in place, so the divisor remains valid.
    fn take_input_norm(
        &mut self,
        pending: &mut Option<(usize, f64)>,
        op: Option<&Operation>,
    ) -> f64 {
        let Some((slot, norm)) = pending.take() else {
            return 1.0;
        };
        if op.is_some_and(|op| {
            op.qubits
                .iter()
                .all(|&wire| self.factor_index(wire) == slot)
        }) {
            return norm;
        }
        self.factors[slot].materialize_norm(norm);
        1.0
    }

    fn apply(
        &mut self,
        op: &Operation,
        registry: &GateRegistry,
        scratch: &mut EvolutionScratch,
    ) -> Result<(), String> {
        let param = grouped_gate_parameter(op, registry)?;
        #[cfg(not(target_arch = "wasm32"))]
        if scratch.real.apply(
            self,
            op,
            registry,
            &mut scratch.division,
            &mut scratch.tiles,
        )? {
            return Ok(());
        }

        if let Some(kind) = phase_update::PhaseKind::of(&op.id) {
            self.take_input_norm(&mut scratch.division, None);
            let (weight, clifford) = kind.weight(param);
            return self.apply_phase(&op.qubits, weight, clifford, &op.id);
        }
        match op.id {
            Gate::SWAP => {
                let (a, b) = (op.qubits[0], op.qubits[1]);
                let left = self.factor_index(a);
                let right = self.factor_index(b);
                let bit_a = self.factors[left].local_bit(a);
                let bit_b = self.factors[right].local_bit(b);
                self.factors[left].wires[bit_a] = b;
                self.factors[right].wires[bit_b] = a;
                self.wire_locations.swap(a as usize, b as usize);
                return Ok(());
            }
            Gate::CXPow | Gate::CYPow if param % 2.0 == 0.0 => return Ok(()),
            _ => {}
        }
        // Only singleton values are inspected here. A pending divisor
        // belongs to a joined factor, so reductions can keep it pending.
        if let Some((controls, target, action)) = op.controlled_action() {
            let mut active = SmallVec::<[u32; 2]>::new();
            for &control in controls {
                match self.singleton(control).and_then(Wire::basis_bit) {
                    Some(false) => return Ok(()),
                    Some(true) => {}
                    None => active.push(control),
                }
            }
            if active.len() < controls.len() {
                let gate = if active.is_empty() { action } else { Gate::CX }; // CCNOT with one fixed control
                active.push(target);
                let reduced = Operation {
                    id: gate,
                    qubits: active,
                    params: op.params.clone(),
                    evolution: None,
                    matrix: None,
                    name: None,
                };
                return self.apply(&reduced, registry, scratch).map_err(|reason| {
                    format!(
                        "Gate {} on {:?} reduced to {}: {reason}",
                        op.id, op.qubits, reduced.id
                    )
                });
            }
            if matches!(action, Gate::X | Gate::XPow) {
                if let Some(minus) = self.singleton(target).and_then(Wire::x_minus) {
                    return if minus {
                        self.take_input_norm(&mut scratch.division, None);
                        self.apply_z_power(
                            controls,
                            if action == Gate::X { 1.0 } else { param },
                            &op.id,
                        )
                    } else {
                        Ok(())
                    };
                }
            }
        }
        let input_norm = self.take_input_norm(&mut scratch.division, Some(op));
        let index = self.join(&op.qubits, &op.id)?;
        let factor = &mut self.factors[index];
        match &mut factor.state {
            FactorState::Single(wire) => wire.apply_single(op, registry, param),
            FactorState::Group(_) => {
                match factor.apply_matrix(op, registry, param, input_norm, scratch)? {
                    FactorUpdate::CheckSplit(pivot) => self.split_singletons(index, pivot)?,
                    FactorUpdate::DivideLater(norm) => scratch.division = Some((index, norm)),
                    FactorUpdate::Complete => {}
                }
                Ok(())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn controlled_pauli_powers_retain_complex64_phase_in_both_operand_orders() {
        let exponent = -0.37_f32;
        let angle = std::f64::consts::FRAC_PI_2 * f64::from(exponent);
        // Cirq's convention is exp(i angle) (cos(angle) I - i sin(angle) P).
        let phase = Complex64::from_polar(1., angle);
        let half = std::f64::consts::FRAC_1_SQRT_2;
        for (controlled, single, axis) in [
            (Gate::CXPow, Gate::XPow, Complex64::ONE),
            (Gate::CYPow, Gate::YPow, Complex64::I),
        ] {
            for control in 0..2 {
                let target = 1 - control;
                for (control_prep, control_amplitudes) in [
                    (QubitPrep::Zero, [1., 0.]),
                    (QubitPrep::One, [0., 1.]),
                    (QubitPrep::Plus, [half, half]),
                ] {
                    for (target_prep, [a, b]) in [
                        (QubitPrep::Zero, [1., 0.]),
                        (QubitPrep::One, [0., 1.]),
                        (QubitPrep::Plus, [half, half]),
                        (QubitPrep::Minus, [half, -half]),
                    ] {
                        let mut c = Circuit::new(2);
                        c.initial_preps[control] = Some(control_prep);
                        c.initial_preps[target] = Some(target_prep);
                        c.steps.push(vec![Operation::new(
                            controlled.clone(),
                            vec![control as u32, target as u32],
                            vec![exponent],
                        )]);
                        let grouped = c.run_grouped_prefix(1).unwrap();
                        c.steps[0][0] =
                            Operation::new(single.clone(), vec![target as u32], vec![exponent]);
                        let product = c.run_product_prefix(1).unwrap();
                        let rotated = [
                            phase
                                * (Complex64::from(a * angle.cos())
                                    - Complex64::I * axis.conj() * (b * angle.sin())),
                            phase
                                * (Complex64::from(b * angle.cos())
                                    - Complex64::I * axis * (a * angle.sin())),
                        ];
                        for address in 0..4 {
                            let cb = (address >> control) & 1;
                            let tb = (address >> target) & 1;
                            let expected = if cb == 1 {
                                rotated[tb]
                            } else {
                                [a, b][tb].into()
                            };
                            assert!(
                                (grouped.amplitude(address as u128).unwrap()
                                    - expected * control_amplitudes[cb])
                                    .norm()
                                    < 2e-15
                            );
                            assert!(
                                (product.amplitude(address as u128).unwrap()
                                    - rotated[tb] * control_amplitudes[cb])
                                    .norm()
                                    < 2e-15
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn explicit_budget_checks_live_factor_buffers_before_joining() {
        let mut circuit = Circuit::new(5);
        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        for wire in 1..5 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![wire - 1, wire], vec![])]);
        }
        // The final 32-entry allocation also needs the live 16-entry input.
        let error = circuit
            .run_grouped_prefix_with_budget(5, Some(767))
            .unwrap_err();
        assert_eq!((error.step, error.op_index), (4, 0));
        assert!(error.message.contains("5-qubit group"));
        assert!(error.message.contains("512 bytes with 256 bytes"));
        assert!(error
            .message
            .contains("767-byte grouped dense-buffer limit"));
        let explicit = circuit.run_grouped_prefix(5).unwrap();
        let bounded = circuit
            .run_grouped_prefix_with_budget(5, Some(768))
            .unwrap();
        assert_eq!(bounded.sample_wide(64, 53), explicit.sample_wide(64, 53));
    }

    #[test]
    fn tight_split_compacts_in_place_and_preserves_seeded_factor_order() {
        let mut c = Circuit::new(6);
        let mut gate =
            |g, wires: &[u32]| c.steps.push(vec![Operation::new(g, wires.into(), vec![])]);
        for base in [0, 3] {
            gate(Gate::H, &[base]);
            gate(Gate::CX, &[base, base + 1]);
            gate(Gate::CX, &[base, base + 2]);
        }
        // Two live eight-entry inputs fit beside their 64-entry join.
        gate(Gate::CX, &[0, 3]);
        gate(Gate::CX, &[0, 3]);
        gate(Gate::CX, &[0, 1]);
        let expected = c.run_grouped_prefix(c.steps.len()).unwrap();
        let state = c
            .run_grouped_prefix_with_budget(c.steps.len(), Some(80 * 16))
            .unwrap();
        assert_eq!(state.largest_group_size(), 5);
        assert_eq!(state.dense_budget.unwrap().live, 64 * 16);
        for address in 0..64 {
            assert_eq!(state.amplitude(address), expected.amplitude(address));
        }
        assert_eq!(state.sample(256, 41), expected.sample(256, 41));
    }

    #[test]
    fn unaddressable_factor_allocation_reports_its_width() {
        // Exercise shift overflow, byte-size overflow, and an allocation of
        // isize::MAX + 1 bytes on both 32- and 64-bit targets.
        let bits = usize::BITS as usize;
        for width in [bits, bits - 4, bits - 5] {
            let error = reserve_group(width).unwrap_err();
            assert!(error.contains(&format!("{width}-qubit group")));
            assert!(error.contains("addressable allocation"));
        }
    }

    #[test]
    fn phase_on_fixed_operand_and_identity_powers_preserve_independent_factors() {
        let mut circuit = Circuit::new(9);
        circuit.initial_preps[..8].fill(Some(QubitPrep::Plus));
        for wire in 1..8 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CZPow, vec![0, wire], vec![0.25])]);
        }
        circuit
            .steps
            .push(vec![Operation::new(Gate::CRz, vec![0, 8], vec![-0.5])]);
        circuit
            .steps
            .push(vec![Operation::new(Gate::X, vec![8], vec![])]);
        circuit
            .steps
            .push(vec![Operation::new(Gate::CRz, vec![8, 0], vec![0.375])]);
        let state = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        assert_eq!(state.largest_group_size(), 8);
        assert!((state.amplitude(256).unwrap() - 1.0 / 16.0).norm() < 1e-12);
        let expected = Complex64::from_polar(1.0 / 16.0, 0.375);
        assert!((state.amplitude(257).unwrap() - expected).norm() < 1e-12);

        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![8], vec![])]);
        circuit
            .steps
            .push(vec![Operation::new(Gate::SqrtZ, vec![8], vec![])]);
        let before = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        for gate in [Gate::CXPow, Gate::CYPow, Gate::CRz] {
            circuit
                .steps
                .push(vec![Operation::new(gate, vec![0, 8], vec![0.0])]);
        }
        let after = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        assert_eq!(after.largest_group_size(), 8);
        for i in 0..512 {
            assert_eq!(after.amplitude(i), before.amplitude(i));
        }
    }
}
