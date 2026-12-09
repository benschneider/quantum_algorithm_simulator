//! Budgeted single-wire marginals of a connected Clifford component.
use super::{Circuit, Group};
use quantsim_core::stabilizer::StabilizerState;

pub(super) fn estimated_bytes(circuit: &Circuit, group: &Group<'_>) -> Option<u64> {
    if circuit.initial_state.is_some()
        || !group
            .ops
            .iter()
            .all(|op| StabilizerState::supports_operation(op))
    {
        return None;
    }
    StabilizerState::marginal_workspace_bytes(group.wires.len())
        .try_into()
        .ok()
}
