use super::{cone, dense_bytes, Circuit, Group};
use quantsim_core::core::paired_site::workspace::WireMarginalPlan;

use quantsim_core::product_state::ProductComponent;

pub(super) enum Solver<'a> {
    Dense(u64),
    Tableau(u64),
    Product(ProductComponent<'a>),
    Cones(cone::Plan<'a>),
    Mps(WireMarginalPlan<'a>, Option<u64>),
    Skip(Option<u64>),
}

impl<'a> Solver<'a> {
    pub(super) fn price_inferred_layout(
        self,
        circuit: &Circuit,
        group: &Group<'a>,
        allowance: &mut cone::Allowance<'_>,
    ) -> Self {
        if let Self::Mps(ref plan, _) = self {
            if plan.uses_inferred_order() {
                if let Some(cones) = cone::complete_below(
                    circuit,
                    group,
                    plan.minimum_workspace_bytes() - 1,
                    allowance,
                ) {
                    return Self::Cones(cones);
                }
            }
        }
        self
    }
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
    let need = super::next_workspace(super::next_workspace(dense, product_need), tableau);
    if let Some(plan) = WireMarginalPlan::new(circuit, &group.wires, &group.ops) {
        // When both solvers fit, compare the complete MPS bound. Its
        // startup cost alone does not bound growth during evolution.
        if let Some(bytes) = dense_fit.filter(|&bytes| bytes <= plan.workspace_bytes()) {
            return Solver::Dense(bytes);
        }
        let start = plan.minimum_workspace_bytes();
        if start <= budget {
            return Solver::Mps(plan, need);
        }
        return Solver::Skip(super::next_workspace(need, Some(start)));
    }
    dense_fit.map_or(Solver::Skip(need), Solver::Dense)
}
