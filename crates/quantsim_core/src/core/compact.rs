use super::circuit::{Circuit, ValidationError};
use super::gates::registry::GateRegistry;
use super::types::{Operation, Param};

use std::collections::HashSet;

pub(super) fn gate_parameter(op: &Operation, registry: &GateRegistry) -> Result<f64, String> {
    let arity = registry
        .get_meta(&op.id)
        .ok_or_else(|| format!("Unknown gate {}.", op.id))?
        .arity
        .as_usize();
    if op.qubits.len() != arity {
        return Err(format!("Gate {} requires {arity} qubits.", op.id));
    }
    if op.params.iter().any(|Param::Scalar(v)| !v.is_finite()) {
        return Err(format!("Gate {} requires finite parameters.", op.id));
    }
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
        mut apply: impl FnMut(&Operation) -> Result<(), String>,
    ) -> Result<(), ValidationError> {
        let mut occupied = smallvec::SmallVec::<[u64; 4]>::new();
        let mut sparse = HashSet::new();
        for (step, column) in self.steps.iter().take(step_count).enumerate() {
            // Bound bitmap storage by the work in this column. Sparse gates on
            // very high wire labels can use the overflow set without a wide allocation.
            occupied.clear();
            occupied.resize(self.num_qubits.div_ceil(64).min(column.len()), 0);
            sparse.clear();
            for (op_index, op) in column.iter().enumerate() {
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
                    let fresh = if let Some(word) = occupied.get_mut(wire as usize / 64) {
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
                apply(op).map_err(error)?;
            }
        }
        Ok(())
    }
}

/// Compact backend selected for an authored circuit prefix.
pub enum CompactState {
    Stabilizer(super::stabilizer::StabilizerState),
    Product(super::product_state::ProductState),
    PairedSite(super::paired_site::PairedSiteState),
    Grouped(super::grouped::GroupedState),
}

impl Circuit {
    pub fn run_compact_prefix(&self, depth: usize) -> Result<CompactState, ValidationError> {
        let stabilizer_error = match self.run_stabilizer_prefix(depth) {
            Ok(state) => return Ok(CompactState::Stabilizer(state)),
            Err(error) => error,
        };
        let product_error = match self.run_product_prefix(depth) {
            Ok(state) => return Ok(CompactState::Product(state)),
            Err(error) => error,
        };
        if let Some(state) = self.paired_site_prefix(depth) {
            return Ok(CompactState::PairedSite(state));
        }
        self.run_grouped_prefix(depth)
            .map(CompactState::Grouped)
            .map_err(|error| {
                [stabilizer_error, product_error, error]
                    .into_iter()
                    .max_by_key(|e| (e.step, e.op_index))
                    .unwrap()
            })
    }
}
