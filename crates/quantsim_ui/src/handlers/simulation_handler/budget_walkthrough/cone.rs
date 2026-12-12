//! For a product input, an output probability depends only on the gates in
//! its backward causal cone. All other unitary gates cancel with their adjoints.
use super::{dense_bytes, Circuit, Group};
use quantsim_core::core::compact::FoldedMarginalPlan;
use quantsim_core::core::temporal_marginal::{
    TemporalMarginalCut, TemporalMarginalPlan, TemporalMarginalSearch,
};

// These per-readout limits bound both discovering cones and repeatedly evolving
// overlapping ones. Budget bytes separately bound each dense state allocation.
pub(super) struct Allowance<'a> {
    temporal: std::cell::OnceCell<Option<(TemporalMarginalSearch<'a>, usize)>>,
    execution: Limits,
    estimate: Limits,
    candidates: Limits,
    folded_scans: usize,
    parity_scans: usize,
    // Only speculative checks share this allowance across circuit prefixes.
    pub(super) preview_scans: usize,
    pub(super) preview_deferred: bool,
}

impl Default for Allowance<'_> {
    fn default() -> Self {
        Self {
            temporal: Default::default(),
            execution: Limits::default(),
            estimate: Limits::default(),
            candidates: Limits::default(),
            folded_scans: Limits::default().visits,
            parity_scans: Limits::default().visits,
            preview_scans: usize::MAX,
            preview_deferred: false,
        }
    }
}

#[derive(Clone, Copy)]
struct Limits {
    operands: usize,
    visits: usize,
    amplitude_visits: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            operands: 250_000,
            visits: 250_000,
            amplitude_visits: 4 * 1024 * 1024,
        }
    }
}

#[derive(Default)]
pub(super) struct Coverage {
    pub wires: usize,
    pub bytes: u64,
    pub completion_bytes: Option<u64>,
}

pub(super) struct Plan<'a> {
    pub parts: Vec<(Group<'a>, Vec<usize>)>,
    pub bytes: u64,
}

// A new interaction layout can make a whole-group MPS possible where cheap
// complete cones previously sufficed. Price the cones before evolving either.
pub(super) fn complete_below<'a>(
    circuit: &Circuit,
    group: &Group<'a>,
    ceiling: u64,
    allowance: &mut Allowance<'_>,
) -> Option<Plan<'a>> {
    let start = Limits {
        operands: allowance
            .execution
            .operands
            .min(allowance.candidates.operands),
        visits: allowance.execution.visits.min(allowance.candidates.visits),
        amplitude_visits: allowance
            .execution
            .amplitude_visits
            .min(allowance.candidates.amplitude_visits),
    };
    let mut remaining = start;
    let mut parts = Vec::new();
    let coverage = visit(circuit, group, ceiling, &mut remaining, |cone, outputs| {
        parts.push((cone, outputs.to_vec()));
        Ok(())
    })
    .ok()?;
    // Failed searches spend their own bounded allowance so they cannot
    // consume the existing fallback allowance for unrelated components.
    let complete = coverage.wires == group.wires.len();
    let account = if complete {
        &mut allowance.execution
    } else {
        &mut allowance.candidates
    };
    account.operands -= start.operands - remaining.operands;
    account.visits -= start.visits - remaining.visits;
    account.amplitude_visits -= start.amplitude_visits - remaining.amplitude_visits;
    complete.then_some(Plan {
        parts,
        bytes: coverage.bytes,
    })
}

pub(super) enum Readout<'a> {
    Dense(Group<'a>),
    Parity(super::parity::Plan<'a>),
    Temporal(TemporalMarginalPlan<'a>),
    Folded(FoldedMarginalPlan),
}

pub(super) fn recover<'a>(
    circuit: &'a Circuit,
    steps: usize,
    group: &Group<'a>,
    budget: u64,
    allowance: &mut Allowance<'a>,
    mut accept: impl FnMut(Readout<'a>, &[usize]) -> Result<(), String>,
) -> Result<Coverage, String> {
    // Reserve affordable dense results first. Replacing one with a cheaper
    // readout returns its unused work to this step's execution allowance.
    let fair_work = allowance.execution.amplitude_visits / group.wires.len();
    let mut dense = Vec::new();
    let mut cover = visit(
        circuit,
        group,
        budget,
        &mut allowance.execution,
        |cone, outputs| {
            dense.push((cone, outputs.to_vec()));
            Ok(())
        },
    )?;
    if cover.wires == group.wires.len() {
        for (cone, outputs) in dense {
            accept(Readout::Dense(cone), &outputs)?;
        }
        return Ok(cover);
    }
    let scans = &mut allowance.candidates.visits;
    // Each caller owns one allowance per selected circuit prefix. All its
    // disconnected groups can reuse that prefix's structural validation.
    let search = if budget >= 4096 {
        allowance
            .temporal
            .get_or_init(|| {
                let depth = steps.min(circuit.steps.len());
                if !spend(scans, depth + 1) {
                    return None;
                }
                let gates = circuit.steps[..depth].iter().map(Vec::len).sum::<usize>();
                if !spend(scans, gates) {
                    return None;
                }
                Some((
                    TemporalMarginalSearch::new(circuit, depth)?,
                    depth + gates + 1,
                ))
            })
            .as_ref()
    } else {
        None
    };
    // Wires with the same last interaction share the contraction leading to
    // that gate. Only their trailing local rotations may differ.
    let mut partners = std::collections::HashMap::new();
    let mut wire_order = Vec::new();
    let mut ranks = std::collections::HashMap::new();
    if search.is_some() && spend(scans, group.ops.len()) {
        for op in &group.ops {
            // Price the same outputs first if the circuit's wires are relabeled.
            for &q in &op.qubits {
                ranks.entry(q as usize).or_insert_with(|| {
                    wire_order.push(q as usize);
                    wire_order.len() - 1
                });
            }
            if let &[a, b] = op.qubits.as_slice() {
                partners.insert(a as usize, b as usize);
                partners.insert(b as usize, a as usize);
            }
        }
    }
    let wires = if wire_order.len() == group.wires.len() {
        &wire_order
    } else {
        &group.wires
    };
    let mut temporal = |outputs: &[usize], work: usize| {
        let (search, scan_cost) = search?;
        if work == 0 || !spend(scans, *scan_cost) {
            return None;
        }
        search.select(outputs, budget, work as u64)
    };
    // Use an independent search allowance so failed contraction orders cannot
    // consume the structural scans reserved for known temporal readouts.
    let mut folded = |outputs: &[usize], work: u64| {
        let (validated, scan_cost) = search?;
        if work == 0 || !spend(&mut allowance.folded_scans, *scan_cost) {
            return None;
        }
        if !spend(&mut allowance.preview_scans, *scan_cost) {
            allowance.preview_deferred = true;
            return None;
        }
        validated.folded(outputs, budget, work)
    };
    cover.bytes = 0;
    let mut known = std::collections::HashSet::new();
    for (cone, outputs) in dense {
        let bytes = dense_bytes(cone.wires.len()).expect("admitted dense cone");
        let work = dense_work(bytes, cone.ops.len(), cone.wires.len());
        let cut = temporal(&outputs, work.saturating_sub(1));
        let price = cut.as_ref().map_or(work, |cut| cut.work() as usize);
        // Give expensive reserved cones the same folded alternative as later readouts.
        let cheaper = if price > fair_work * outputs.len() {
            folded(&outputs, price.saturating_sub(1) as u64)
        } else {
            None
        };
        if let Some(plan) = cheaper {
            allowance.execution.amplitude_visits += work - plan.work() as usize;
            cover.bytes = cover.bytes.max(plan.workspace_bytes());
            accept(Readout::Folded(plan), &outputs)?;
        } else if let Some(plan) = cut.and_then(|cut| cut.compile()) {
            allowance.execution.amplitude_visits += work - plan.work() as usize;
            cover.bytes = cover.bytes.max(plan.workspace_bytes());
            accept(Readout::Temporal(plan), &outputs)?;
        } else {
            cover.bytes = cover.bytes.max(bytes);
            accept(Readout::Dense(cone), &outputs)?;
        }
        known.extend(outputs);
    }
    if search.is_some() {
        let mut saved_work = 0;
        for &wire in wires {
            if known.contains(&wire) {
                continue;
            }
            let work = allowance.execution.amplitude_visits;
            let single = std::slice::from_ref(&wire);
            let Some(cut) = temporal(single, work) else {
                continue;
            };
            let pair;
            let shared = match partners.get(&wire) {
                Some(&b) if partners.get(&b) == Some(&wire) && !known.contains(&b) => {
                    pair = [wire, b];
                    temporal(&pair, work).map(|cut| (cut, pair.as_slice()))
                }
                _ => None,
            };
            // Preserve the single-output fallback if a shared cut cannot compile.
            let mut admit = |cut: TemporalMarginalCut<'a>, outputs: &[usize]| {
                let price = cut.work() as usize;
                let fair_share = work / (group.wires.len() - cover.wires) * outputs.len();
                if price > fair_share {
                    if let Some(plan) = folded(outputs, price.saturating_sub(1) as u64) {
                        saved_work += price - plan.work() as usize;
                        let bytes = plan.workspace_bytes();
                        return Some((Readout::Folded(plan), bytes, price));
                    }
                }
                let plan = cut.compile()?;
                let bytes = plan.workspace_bytes();
                Some((Readout::Temporal(plan), bytes, price))
            };
            let chosen = shared
                .and_then(|(cut, outputs)| admit(cut, outputs).map(|r| (r, outputs)))
                .or_else(|| admit(cut, single).map(|r| (r, single)));
            if let Some(((readout, bytes, price), outputs)) = chosen {
                allowance.execution.amplitude_visits -= price;
                cover.bytes = cover.bytes.max(bytes);
                cover.wires += outputs.len();
                accept(readout, outputs)?;
                known.extend(outputs.iter().copied());
            }
        }
        // Let all the previously affordable wires reserve their work before
        // spending the savings on the ones that were still missing.
        allowance.execution.amplitude_visits += saved_work;
        for &wire in wires {
            if known.contains(&wire) || allowance.execution.amplitude_visits == 0 {
                continue;
            }
            let pair;
            let single = std::slice::from_ref(&wire);
            let work = allowance.execution.amplitude_visits as u64;
            let shared = match partners.get(&wire) {
                Some(&b)
                    if ranks[&wire] < ranks[&b]
                        && partners.get(&b) == Some(&wire)
                        && !known.contains(&b) =>
                {
                    pair = [wire, b];
                    folded(&pair, work).map(|plan| (plan, pair.as_slice()))
                }
                _ => None,
            };
            if let Some((plan, outputs)) =
                shared.or_else(|| folded(single, work).map(|plan| (plan, single)))
            {
                allowance.execution.amplitude_visits -= plan.work() as usize;
                cover.bytes = cover.bytes.max(plan.workspace_bytes());
                cover.wires += outputs.len();
                accept(Readout::Folded(plan), outputs)?;
                known.extend(outputs.iter().copied());
            }
        }
    }
    // Reserve the previous exact routes before trying to recover additional
    // outputs. A custom matrix may be slightly nonunitary, even on a wire
    // outside the eventual cone. Such groups stay on the original routes.
    if cover.wires < group.wires.len()
        && circuit.initial_state.is_none()
        && spend(&mut allowance.parity_scans, group.ops.len())
        && group
            .ops
            .iter()
            .all(|op| op.matrix.is_none() && op.evolution.is_none())
    {
        for &wire in wires {
            if known.contains(&wire) {
                continue;
            }
            if allowance.parity_scans == 0 || allowance.preview_deferred {
                break;
            }
            let scan = |visits| {
                if !spend(&mut allowance.parity_scans, visits) {
                    allowance.parity_scans = 0;
                    return false;
                }
                if !spend(&mut allowance.preview_scans, visits) {
                    allowance.preview_deferred = true;
                    return false;
                }
                true
            };
            if let Some(plan) = super::parity::Plan::new(circuit, group, wire, budget, scan) {
                if spend(&mut allowance.execution.amplitude_visits, plan.work) {
                    cover.bytes = cover.bytes.max(plan.bytes);
                    cover.wires += 1;
                    accept(Readout::Parity(plan), &[wire])?;
                }
            }
        }
    }
    if cover.wires < group.wires.len() {
        // Quote a budget that admits every cone using the same work-bounded
        // planner. No quantum states are constructed for this estimate.
        let upper = (32 * allowance.estimate.amplitude_visits as u64).min(usize::MAX as u64);
        if upper > budget {
            let estimate = visit(
                circuit,
                group,
                upper,
                &mut allowance.estimate,
                |_, _| Ok(()),
            )?;
            if estimate.wires == group.wires.len() && estimate.bytes > budget {
                cover.completion_bytes = Some(estimate.bytes);
            }
        }
    }
    Ok(cover)
}

fn spend(remaining: &mut usize, cost: usize) -> bool {
    if cost > *remaining {
        return false;
    }
    *remaining -= cost;
    true
}

fn dense_work(bytes: u64, gates: usize, wires: usize) -> usize {
    usize::try_from(bytes / 32)
        .expect("admitted local state fits address space")
        .saturating_mul(gates + wires)
}

fn visit<'a>(
    circuit: &Circuit,
    group: &Group<'a>,
    budget: u64,
    allowance: &mut Limits,
    mut accept: impl FnMut(Group<'a>, &[usize]) -> Result<(), String>,
) -> Result<Coverage, String> {
    let mut coverage = Coverage::default();
    if circuit.initial_state.is_some()
        || group.wires.len() <= 2
        || budget < 128
        || group.ops.len() > allowance.operands
        || allowance.visits == 0
        || allowance.amplitude_visits == 0
    {
        return Ok(coverage);
    }
    // Built-in gates are unitary by construction. A numerically validated
    // custom matrix may be slightly nonunitary and must stay on the full path.
    let mut count = 0;
    for op in &group.ops {
        count += op.qubits.len();
        if op.matrix.is_some() || count > allowance.operands {
            return Ok(coverage);
        }
    }
    allowance.operands -= count;
    // Each operand points straight to its preceding gate. Discovery touches
    // only ancestors, even for thousands of wires with short histories.
    let mut previous = Vec::with_capacity(count);
    let mut offsets = Vec::with_capacity(group.ops.len() + 1);
    let mut last = vec![usize::MAX; group.wires.len()];
    for (i, op) in group.ops.iter().enumerate() {
        offsets.push(previous.len());
        for &q in &op.qubits {
            let local = group.wires.binary_search(&(q as usize)).unwrap();
            previous.push((local, std::mem::replace(&mut last[local], i)));
        }
    }
    offsets.push(previous.len());

    let mut resolved = vec![false; last.len()];
    let mut visited = vec![usize::MAX; group.ops.len()];
    let mut pending = Vec::new();
    let mut events = Vec::new();
    let mut wires = Vec::new();
    let mut outputs = Vec::new();
    'wire: for target in 0..last.len() {
        if resolved[target] {
            continue;
        }
        pending.clear();
        pending.push(last[target]);
        events.clear();
        wires.clear();
        while let Some(i) = pending.pop() {
            if i == usize::MAX || visited[i] == target {
                continue;
            }
            visited[i] = target;
            events.push(i);
            for &(local, prior) in &previous[offsets[i]..offsets[i + 1]] {
                if allowance.visits == 0 {
                    return Ok(coverage);
                }
                allowance.visits -= 1;
                if !wires.contains(&local) {
                    wires.push(local);
                    if wires.len() == group.wires.len()
                        || dense_bytes(wires.len()).is_none_or(|bytes| bytes > budget)
                    {
                        continue 'wire;
                    }
                }
                pending.push(prior);
            }
        }
        let bytes = dense_bytes(wires.len()).unwrap();
        let work = dense_work(bytes, events.len(), wires.len());
        if work > allowance.amplitude_visits {
            continue;
        }
        allowance.amplitude_visits -= work;
        events.sort_unstable();
        wires.sort_unstable();
        // Other wires whose final gate is present have their entire histories
        // here too. Read those marginals from the same state evolution.
        outputs.clear();
        for &local in &wires {
            if !resolved[local] && visited[last[local]] == target {
                resolved[local] = true;
                outputs.push(group.wires[local]);
            }
        }
        let cone = Group {
            wires: wires.iter().map(|&q| group.wires[q]).collect(),
            ops: events.iter().map(|&i| group.ops[i]).collect(),
        };
        accept(cone, &outputs)?;
        coverage.wires += outputs.len();
        coverage.bytes = coverage.bytes.max(bytes);
    }
    Ok(coverage)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{messages::Message, QCSimApp};

    #[test]
    fn dense_and_temporal_readouts_share_one_work_allowance() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("sycamore_sampling_53.json".into()));
        let circuit = &app.state.circuit_state.circuit;
        let bytes = 1 << 20;
        let step = 15;
        let prefix = super::super::plan_prefix(circuit, step, bytes).unwrap();
        let mut allowance = Allowance::default();
        let initial_work = 50_000;
        allowance.execution.amplitude_visits = initial_work;
        let mut reported = std::collections::BTreeSet::new();
        let mut charged = 0;
        let mut cuts = 0;
        for group in &prefix.groups {
            let cover = recover(
                circuit,
                step,
                group,
                bytes,
                &mut allowance,
                |readout, outputs| {
                    charged += match readout {
                        Readout::Dense(cone) => dense_work(
                            dense_bytes(cone.wires.len()).unwrap(),
                            cone.ops.len(),
                            cone.wires.len(),
                        ),
                        Readout::Parity(plan) => plan.work,
                        Readout::Folded(plan) => plan.work() as usize,
                        Readout::Temporal(plan) => {
                            cuts += 1;
                            plan.work() as usize
                        }
                    };
                    for &wire in outputs {
                        assert!(reported.insert(wire));
                    }
                    Ok(())
                },
            )
            .unwrap();
            assert!(cover.bytes <= bytes);
        }
        assert!(cuts > 0);
        assert!((1..circuit.num_qubits).contains(&reported.len()));
        assert_eq!(charged, initial_work - allowance.execution.amplitude_visits);
    }
}
