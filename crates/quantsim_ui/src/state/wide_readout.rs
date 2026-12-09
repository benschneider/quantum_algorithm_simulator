use quantsim_core::circuit::{Circuit, ValidationError};
use quantsim_core::core::compact::{CompactMethod, CompactPlan, MonomialReadout};

pub(crate) enum WideReadoutPlan<'a> {
    Compact(CompactPlan<'a>),
    Monomial(MonomialReadout),
}

/// Select a representation that supplies both amplitudes and wire probabilities.
/// Only reconsider the grouped route; the other compact routes already exploit
/// structure and provide their own readouts and sampling conventions.
pub(crate) fn wide_readout_plan(
    circuit: &Circuit,
    depth: usize,
    workspace_limit: Option<u64>,
) -> Result<WideReadoutPlan<'_>, ValidationError> {
    let plan = circuit.plan_compact_prefix(depth)?;
    if plan.method() == CompactMethod::Grouped {
        if let Some(readout) =
            circuit.monomial_readout_with_budget(depth, workspace_limit.unwrap_or(u64::MAX))
        {
            return Ok(WideReadoutPlan::Monomial(readout));
        }
    }
    Ok(WideReadoutPlan::Compact(plan))
}
