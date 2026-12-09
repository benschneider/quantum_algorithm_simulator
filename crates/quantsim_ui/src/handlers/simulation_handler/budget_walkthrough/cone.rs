//! For a product input, an output probability depends only on the gates in
//! its backward causal cone. All other unitary gates cancel with their adjoints.
use super::{dense_bytes, Circuit, Group};

// These per-readout limits bound both discovering cones and repeatedly evolving
// overlapping ones. Budget bytes separately bound each dense state allocation.
#[derive(Default)]
pub(super) struct Allowance {
    execution: Limits,
    estimate: Limits,
    candidates: Limits,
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
    allowance: &mut Allowance,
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

pub(super) fn recover(
    circuit: &Circuit,
    group: &Group<'_>,
    budget: u64,
    allowance: &mut Allowance,
    mut accept: impl FnMut(&Group<'_>, &[usize]) -> Result<(), String>,
) -> Result<Coverage, String> {
    let mut cover = visit(
        circuit,
        group,
        budget,
        &mut allowance.execution,
        |cone, outputs| accept(&cone, outputs),
    )?;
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
        let states = usize::try_from(bytes / 32).expect("admitted local state fits address space");
        let work = states.saturating_mul(events.len() + wires.len());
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
