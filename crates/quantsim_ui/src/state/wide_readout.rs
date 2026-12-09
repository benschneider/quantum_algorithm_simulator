use quantsim_core::circuit::{Circuit, ValidationError};
use quantsim_core::core::compact::{CompactPlan, MonomialReadout};

pub(crate) enum WideReadoutPlan<'a> {
    Compact(CompactPlan<'a>),
    Monomial(MonomialReadout),
}

/// Select a representation that supplies both amplitudes and wire probabilities.
/// Retain phase-index priority when a newly inferred layout replaces the grouped fallback.
pub(crate) fn wide_readout_plan(
    circuit: &Circuit,
    depth: usize,
    workspace_limit: Option<u64>,
) -> Result<WideReadoutPlan<'_>, ValidationError> {
    let plan = circuit.plan_compact_prefix(depth)?;
    if plan.consider_monomial_readout() {
        if let Some(readout) =
            circuit.monomial_readout_with_budget(depth, workspace_limit.unwrap_or(u64::MAX))
        {
            return Ok(WideReadoutPlan::Monomial(readout));
        }
    }
    Ok(WideReadoutPlan::Compact(plan))
}
