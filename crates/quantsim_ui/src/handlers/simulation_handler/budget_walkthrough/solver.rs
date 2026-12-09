use super::{dense_bytes, Circuit, Group};
use quantsim_core::core::paired_site::workspace::WireMarginalPlan;

use quantsim_core::product_state::ProductComponent;

pub(super) enum Solver<'a> {
    Dense(u64),
    Tableau(u64),
    Product(ProductComponent<'a>),
    Mps(WireMarginalPlan<'a>, Option<u64>),
    Skip(Option<u64>),
}

pub(super) fn select<'a>(circuit: &'a Circuit, group: &'a Group<'_>, budget: u64) -> Solver<'a> {
    select_for(circuit, group, budget, false)
}

pub(super) fn select_for<'a>(
    circuit: &'a Circuit,
    group: &'a Group<'_>,
    budget: u64,
    needs_joint: bool,
) -> Solver<'a> {
    let dense = dense_bytes(group.wires.len());
    let product = (group.wires.len() >= 2)
        .then(|| ProductComponent::new(circuit, &group.wires, &group.ops))
        .flatten();
    let product_need = product.as_ref().map(ProductComponent::workspace_bytes);
    if let Some(plan) = product.filter(|p| {
        let cost = p.workspace_bytes();
        cost <= budget && dense.is_none_or(|bytes| cost < bytes)
    }) {
        return Solver::Product(plan);
    }
    let dense_fit = dense.filter(|&bytes| bytes <= budget);
    if let Some(bytes) = dense_fit.filter(|_| needs_joint || group.wires.len() <= 4) {
        return Solver::Dense(bytes);
    }
    let tableau = super::tableau::estimated_bytes(circuit, group);
    if let Some(bytes) =
        tableau.filter(|&bytes| bytes <= budget && dense_fit.is_none_or(|d| bytes < d))
    {
        return Solver::Tableau(bytes);
    }
    if let Some(bytes) = dense_fit {
        return Solver::Dense(bytes);
    }
    let need = super::next_workspace(super::next_workspace(dense, product_need), tableau);
    if let Some(plan) = WireMarginalPlan::new(circuit, &group.wires, &group.ops) {
        let start = plan.minimum_workspace_bytes();
        if start <= budget {
            return Solver::Mps(plan, need);
        }
        return Solver::Skip(super::next_workspace(need, Some(start)));
    }
    Solver::Skip(need)
}
