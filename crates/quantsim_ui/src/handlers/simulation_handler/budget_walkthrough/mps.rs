use super::{dense_bytes, Circuit, Group};
use quantsim_core::core::paired_site::workspace::WireMarginalPlan;

pub(super) enum Solver<'a> {
    Dense(u64),
    Mps(WireMarginalPlan<'a>),
    Skip(Option<u64>),
}

pub(super) fn select<'a>(circuit: &'a Circuit, group: &'a Group<'_>, budget: u64) -> Solver<'a> {
    let dense = dense_bytes(group.wires.len());
    if let Some(bytes) = dense.filter(|&n| n <= budget) {
        return Solver::Dense(bytes);
    }
    if let Some(plan) = WireMarginalPlan::new(circuit, &group.wires, &group.ops) {
        let start = plan.minimum_workspace_bytes();
        if start <= budget {
            return Solver::Mps(plan);
        }
        return Solver::Skip(Some(start.min(dense.unwrap_or(u64::MAX))));
    }
    Solver::Skip(dense)
}
