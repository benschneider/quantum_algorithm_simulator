//! A selected prefix factors across the connected components of its gate operands,
//! for product input and unitary gates. We run affordable components sequentially.
//! A missing state is never substituted for the input to another gate.
mod cone;
mod conserved;
mod parity;
use conserved::Conserved;
mod solver;
mod tableau;
use quantsim_core::core::paired_site::workspace::WireMarginalError;
use solver::Solver;

use crate::state::simulation_state::{StepAvailability, WalkthroughReadout};
use crate::state::wide_readout::{wide_readout_plan, WideReadoutPlan};
use crate::state::CircuitState;
use quantsim_core::{
    circuit::Circuit,
    circuits::ModularBlock,
    core::endian_utils::is_unitary,
    types::{Gate, GateMatrix, Operation, Param, QubitPrep},
};

/// A conservative dense working-set allowance per component (amplitude vector,
/// output, and gate application scratch). Gate definitions and circuit metadata
/// are outside this model. This is not a limit on process RSS.
pub(crate) fn dense_bytes(width: usize) -> Option<u64> {
    1u64.checked_shl(u32::try_from(width).ok()?.checked_add(5)?)
}

struct Components {
    parent: Vec<usize>,
    width: Vec<usize>,
}

impl Components {
    fn new(wires: usize) -> Self {
        Self {
            parent: (0..wires).collect(),
            width: vec![1; wires],
        }
    }

    fn root(&mut self, mut q: usize) -> usize {
        while self.parent[q] != q {
            self.parent[q] = self.parent[self.parent[q]];
            q = self.parent[q];
        }
        q
    }

    fn join(&mut self, a: usize, b: usize) -> usize {
        let (mut a, mut b) = (self.root(a), self.root(b));
        if a != b {
            if self.width[a] < self.width[b] {
                std::mem::swap(&mut a, &mut b);
            }
            self.parent[b] = a;
            self.width[a] += self.width[b];
        }
        a
    }
}

// Certify explicit matrices before allowing an unrelated wire's probability to
// survive a skipped block. An unnormalised map could change its total mass.
fn check_gate(circuit: &Circuit, op: &Operation) -> Result<(), String> {
    if op.evolution.is_some() {
        return op
            .has_valid_controlled_evolution()
            .then_some(())
            .ok_or_else(|| {
                "Invalid controlled molecular evolution descriptor or operands.".into()
            });
    }
    if let Some(matrix) = op.matrix.as_deref() {
        let (rows, cols) = match matrix {
            GateMatrix::BigEndian(m) => m.shape(),
            GateMatrix::LittleEndian(m) => (m.nrows(), m.ncols()),
        };
        if rows != cols || !rows.is_power_of_two() || rows.ilog2() as usize != op.qubits.len() {
            return Err("matrix dimensions do not match the operands".into());
        }
        if let GateMatrix::LittleEndian(m) = matrix {
            // Full residue permutations cost one visit per stored entry, even if
            // the controlled multiplication itself exceeds the simulation budget.
            if m.nnz() == rows && m.row_offsets().iter().copied().eq(0..=rows) {
                let mut seen = vec![false; cols];
                if m.col_indices().iter().zip(m.values()).all(|(&col, z)| {
                    !std::mem::replace(&mut seen[col], true) && (z.norm_sqr() - 1.).abs() <= 1e-6
                }) {
                    return Ok(());
                }
            }
        }
        if rows > 16 {
            return Err("Walkthrough supports explicit matrices up to 16 × 16 and larger sparse phase permutations.".into());
        }
        if !is_unitary(&matrix.to_dmatrix()).0 {
            return Err("Walkthrough requires unitary gates.".into());
        }
    } else {
        let meta = circuit.registry.get_meta(&op.id).ok_or("unknown gate")?;
        if op.id == Gate::Custom || op.qubits.len() != meta.arity.as_usize() {
            return Err("missing gate matrix or incorrect operand count".into());
        }
        if op.params.len() != meta.parameter_labels().len()
            || op.params.iter().any(|Param::Scalar(v)| !v.is_finite())
        {
            return Err("incorrect or nonfinite gate parameters".into());
        }
    }
    Ok(())
}

fn check_operands(
    circuit: &Circuit,
    op: &Operation,
    step: usize,
    j: usize,
    last_seen: &mut [usize],
) -> Result<(), String> {
    let location = || format!("Step {step}, gate {}", j + 1);
    if op.qubits.is_empty() {
        return Err(format!("{}: missing wire", location()));
    }
    for &q in &op.qubits {
        let q = q as usize;
        if q >= last_seen.len() || last_seen[q] == step {
            return Err(format!("{}: invalid or repeated wire q{q}", location()));
        }
        last_seen[q] = step;
    }
    check_gate(circuit, op).map_err(|e| format!("{}: {e}", location()))
}

/// For each requested (count, residue), sum this component's Born probabilities
/// over every assignment of its other wires. Independent components multiply.
fn accumulate_joint(
    joint: &mut [f64],
    block: &ModularBlock,
    wires: &[usize],
    probabilities: &[f32],
) {
    let local_bits = |register: &[usize]| -> Vec<(usize, usize)> {
        register
            .iter()
            .enumerate()
            .filter_map(|(bit, q)| wires.binary_search(q).ok().map(|local| (bit, local)))
            .collect()
    };
    let count_bits = local_bits(&block.count_wires);
    let residue_bits = local_bits(&block.work_wires);
    if count_bits.is_empty() && residue_bits.is_empty() {
        return;
    }
    let mask = count_bits
        .iter()
        .chain(&residue_bits)
        .fold(0, |mask, &(_, local)| mask | (1 << local));
    let free = (probabilities.len() - 1) ^ mask;
    let scatter = |value, bits: &[(usize, usize)]| {
        bits.iter()
            .fold(0, |v, &(src, dst)| v | (((value >> src) & 1usize) << dst))
    };
    for (x, (p, &residue)) in joint.iter_mut().zip(&block.remainders).enumerate() {
        let fixed = scatter(x, &count_bits) | scatter(residue, &residue_bits);
        let mut mass = 0.;
        let mut extra = free;
        loop {
            mass += f64::from(probabilities[fixed | extra]);
            if extra == 0 {
                break;
            }
            extra = (extra - 1) & free;
        }
        *p *= mass;
    }
}

struct Group<'a> {
    wires: Vec<usize>,
    ops: Vec<&'a Operation>,
}

impl Group<'_> {
    fn requires_evolution(&self) -> bool {
        self.ops.iter().any(|op| op.evolution.is_some())
    }
}

struct Prefix<'a> {
    groups: Vec<Group<'a>>,
    untouched: Vec<(usize, f64)>,
    first_dense_overflow: Option<usize>,
}

fn plan_prefix(circuit: &Circuit, steps: usize, max_bytes: u64) -> Result<Prefix<'_>, String> {
    let n = circuit.num_qubits;
    if n == 0 || circuit.initial_preps.len() > n {
        return Err("Invalid input register or preparation width.".into());
    }
    let mut components = Components::new(n);
    let mut first_dense_overflow = None;
    if let Some(input) = &circuit.initial_state {
        if n >= usize::BITS as usize || input.len() != 1usize << n {
            return Err("Invalid input state vector dimension.".into());
        }
        let norm: f64 = input
            .iter()
            .map(|a| f64::from(a.re).powi(2) + f64::from(a.im).powi(2))
            .sum();
        if !norm.is_finite() || (norm - 1.).abs() > 1e-6 {
            return Err("Input state vector is not normalized.".into());
        }
        // A supplied vector can already entangle any pair of wires.
        for q in 1..n {
            components.join(0, q);
        }
        if dense_bytes(n).is_none_or(|bytes| bytes > max_bytes) {
            first_dense_overflow = Some(0);
        }
    }
    let columns = &circuit.steps[..steps.min(circuit.steps.len())];
    let mut last_seen = vec![0; n];
    for (i, ops) in columns.iter().enumerate() {
        let step = i + 1;
        for (j, op) in ops.iter().enumerate() {
            check_operands(circuit, op, step, j, &mut last_seen)?;
            let (&first, others) = op.qubits.split_first().expect("validated operands");
            let mut root = components.root(first as usize);
            for &q in others {
                root = components.join(root, q as usize);
            }
            if dense_bytes(components.width[root]).is_none_or(|bytes| bytes > max_bytes) {
                first_dense_overflow.get_or_insert(step);
            }
        }
    }

    let mut groups: Vec<_> = (0..n)
        .map(|_| Group {
            wires: vec![],
            ops: vec![],
        })
        .collect();
    let mut untouched = Vec::new();
    for (q, &last) in last_seen.iter().enumerate() {
        if last == 0 && circuit.initial_state.is_none() {
            let one = match circuit.initial_preps.get(q).copied().flatten() {
                None | Some(QubitPrep::Zero) => 0.,
                Some(QubitPrep::One) => 1.,
                Some(QubitPrep::Plus | QubitPrep::Minus) => 0.5,
            };
            untouched.push((q, one));
        } else {
            groups[components.root(q)].wires.push(q);
        }
    }
    for op in columns.iter().flatten() {
        groups[components.root(op.qubits[0] as usize)].ops.push(op);
    }
    groups.retain(|group| !group.wires.is_empty());
    Ok(Prefix {
        groups,
        untouched,
        first_dense_overflow,
    })
}

/// Charge each prefix for scanning the register, previous columns and validating
/// their inputs. A large tail should not hide the affordable leading columns.
pub(super) fn preview_steps(circuit: &Circuit) -> usize {
    let mut remaining = 250_000usize;
    let mut prefix_cost = circuit
        .num_qubits
        .saturating_add(circuit.initial_state.as_ref().map_or(0, Vec::len));
    for (i, ops) in circuit.steps.iter().enumerate() {
        prefix_cost = prefix_cost.saturating_add(1);
        for op in ops {
            prefix_cost = prefix_cost.saturating_add(op.qubits.len().max(1));
            if let Some(matrix) = op.matrix.as_deref() {
                let rows = match matrix {
                    GateMatrix::BigEndian(m) => m.nrows(),
                    GateMatrix::LittleEndian(m) => m.nrows(),
                };
                // Small matrices may require a dense unitarity check. For larger
                // ones, check_gate only accepts a sparse permutation in linear time.
                let validation = if rows <= 16 { rows.pow(3) } else { rows };
                prefix_cost = prefix_cost.saturating_add(validation);
            }
            if prefix_cost > remaining {
                return i;
            }
        }
        let Some(rest) = remaining.checked_sub(prefix_cost) else {
            return i;
        };
        remaining = rest;
    }
    circuit.steps.len()
}

pub(super) struct StepPreview {
    pub blocked_tail: Option<BlockedTail>,
    pub marker: Option<(StepAvailability, Option<u64>)>,
    pub complete: bool,
    pub peak_bytes: u64,
}

fn monomial_readout(
    circuit: &Circuit,
    steps: usize,
    budget: u64,
) -> Option<quantsim_core::core::compact::MonomialReadout> {
    if circuit.num_qubits <= CircuitState::MAX_DENSE_QUBITS
        || circuit.initial_preps.len() > circuit.num_qubits
        || circuit
            .steps
            .iter()
            .take(steps)
            .flatten()
            .any(|op| op.evolution.is_some())
    {
        return None;
    }
    // With a small budget, keep the component preview cheap. The full planner
    // only adds a walkthrough route when its index can fit.
    if circuit.monomial_readout_workspace_bound(steps)? > budget {
        return None;
    }
    match wide_readout_plan(circuit, steps, Some(budget)).ok()? {
        WideReadoutPlan::Monomial(plan) => Some(plan),
        _ => None,
    }
}

// A refresh prices many prefixes synchronously. Bound repeated folded-network
// searches across that entire pass, charging each for the prefix it scans.
pub(super) const PREVIEW_FOLDED_SCANS: usize = 16_384;

pub(super) fn preview_availability(
    circuit: &Circuit,
    steps: usize,
    budget: u64,
    remaining: &mut usize,
) -> Result<Option<StepPreview>, String> {
    let mut allowance = cone::Allowance::default();
    allowance.preview_scans = *remaining;
    let preview = price_step(circuit, steps, budget, &mut allowance)?;
    *remaining = allowance.preview_scans;
    Ok((!allowance.preview_deferred).then_some(preview))
}

fn step_availability(circuit: &Circuit, steps: usize, budget: u64) -> Result<StepPreview, String> {
    price_step(circuit, steps, budget, &mut cone::Allowance::default())
}

/// Admission check only. No dense state vectors or MPS tensors are constructed.
fn price_step<'a>(
    circuit: &'a Circuit,
    steps: usize,
    budget: u64,
    allowance: &mut cone::Allowance<'a>,
) -> Result<StepPreview, String> {
    let budget = budget.min(usize::MAX as u64);
    if let Some(plan) = monomial_readout(circuit, steps, budget) {
        return Ok(StepPreview {
            blocked_tail: None,
            marker: None,
            complete: true,
            peak_bytes: plan.workspace_bytes(),
        });
    }
    let prefix = plan_prefix(circuit, steps, budget)?;
    let mut skipped = 0;
    let mut evolution_wires = 0;
    let mut conserved = None;
    let mut required = Some(0);
    let mut known = prefix.untouched.len();
    let mut peak_bytes = 0;
    let mut complete = true;
    for group in &prefix.groups {
        if group.requires_evolution() {
            evolution_wires += group.wires.len();
            let tracker =
                conserved.get_or_insert_with(|| Conserved::prefix(circuit, steps, budget));
            let recovered = group
                .wires
                .iter()
                .filter(|&&q| tracker.probability(q).is_some())
                .count();
            known += recovered;
            peak_bytes = peak_bytes.max(tracker.bytes());
            skipped += group.wires.len() - recovered;
            if recovered < group.wires.len() {
                required = None;
            }
            continue;
        }
        match solver::select(circuit, group, budget)
            .price_inferred_layout(circuit, group, allowance)
        {
            Solver::Cones(plan) => {
                peak_bytes = peak_bytes.max(plan.bytes);
                known += group.wires.len();
            }
            Solver::Skip(need) => {
                let cover = cone::recover(circuit, steps, group, budget, allowance, |_, _| Ok(()))?;
                peak_bytes = peak_bytes.max(cover.bytes);
                known += cover.wires;
                skipped += group.wires.len() - cover.wires;
                if cover.wires < group.wires.len() {
                    required = required
                        .zip(next_workspace(need, cover.completion_bytes))
                        .map(|(a, b)| a.max(b));
                }
            }
            Solver::Product(plan) => {
                known += group.wires.len();
                peak_bytes = peak_bytes.max(plan.workspace_bytes());
            }
            Solver::Dense(bytes) | Solver::Tableau(bytes) => {
                known += group.wires.len();
                peak_bytes = peak_bytes.max(bytes);
            }
            Solver::Mps(plan, _) if plan.workspace_bytes() <= budget => {
                known += group.wires.len();
                peak_bytes = peak_bytes.max(plan.workspace_bytes());
            }
            // This group might fit, depending on how the bonds grow during execution.
            Solver::Mps(..) => complete = false,
        }
    }
    let marker = if skipped == circuit.num_qubits {
        Some((StepAvailability::Unavailable, required))
    } else if skipped > 0 && known > 0 {
        Some((StepAvailability::Partial, required))
    } else {
        None
    };
    Ok(StepPreview {
        blocked_tail: conserved
            .filter(|_| evolution_wires == circuit.num_qubits)
            .map(BlockedTail),
        marker,
        complete,
        peak_bytes,
    })
}

// Each available estimate describes a route to further exact readouts.
fn next_workspace(group: Option<u64>, cone: Option<u64>) -> Option<u64> {
    match (group, cone) {
        (Some(a), Some(b)) => Some(a.min(b)),
        _ => group.or(cone),
    }
}

fn component_circuit<'a>(
    circuit: &Circuit,
    group: &Group<'_>,
    workspace: &'a mut Option<Circuit>,
) -> Result<&'a Circuit, String> {
    let wires = &group.wires;
    let local = workspace.get_or_insert_with(|| Circuit::new(wires.len()));
    local.resize_wires(wires.len())?;
    local.steps.clear();
    if let Some(input) = &circuit.initial_state {
        local.initial_state = Some(input.clone());
    } else {
        local.initial_state = None;
        for (prep, &q) in local.initial_preps.iter_mut().zip(wires) {
            *prep = circuit.initial_preps.get(q).copied().flatten();
        }
    }
    // Global ascending wire order preserves the engine's local endianness.
    // Distinct operations in a column commute, as verified during the scan.
    for &op in &group.ops {
        let mut op = op.clone();
        for q in &mut op.qubits {
            *q = wires
                .binary_search(&(*q as usize))
                .expect("component contains operand") as u32;
        }
        local.steps.push(vec![op]);
    }
    Ok(local)
}

/// Execute a component or causal cone using the same dense engine and wire ordering.
fn dense_probabilities(
    circuit: &Circuit,
    group: &Group<'_>,
    workspace: &mut Option<Circuit>,
) -> Result<Vec<f32>, String> {
    let local = component_circuit(circuit, group, workspace)?;
    let result = local.run(&Default::default());
    if let Some(error) = result.diagnostics.first() {
        return Err(error.message.clone());
    }
    Ok(result.final_probabilities)
}

fn read_cone(
    circuit: &Circuit,
    cone: &Group<'_>,
    outputs: &[usize],
    workspace: &mut Option<Circuit>,
    wire_one: &mut [Option<f64>],
) -> Result<(), String> {
    let probabilities = dense_probabilities(circuit, cone, workspace)?;
    let values = wire_marginals(&cone.wires, &probabilities);
    for &q in outputs {
        wire_one[q] = Some(values[cone.wires.binary_search(&q).unwrap()]);
    }
    Ok(())
}

fn wire_marginals(wires: &[usize], probabilities: &[f32]) -> Vec<f64> {
    let mut p1 = vec![0.; wires.len()];
    for (index, p) in probabilities.iter().copied().enumerate() {
        let mut bits = index;
        while bits != 0 {
            p1[bits.trailing_zeros() as usize] += f64::from(p);
            bits &= bits - 1;
        }
    }
    p1
}

/// Once every wire belongs to a component with unavailable evolution, subsequent
/// unitary columns cannot disconnect those components in the walkthrough planner.
/// Validate these cheap columns once instead of rescanning the complete prefix.
pub(super) struct BlockedTail(Conserved);

impl BlockedTail {
    pub(super) fn visit(
        mut self,
        circuit: &Circuit,
        step: usize,
        mut mark: impl FnMut(usize, StepAvailability),
    ) -> usize {
        let mut last_seen = vec![0; circuit.num_qubits];
        let mut remaining = 250_000usize;
        for (column, ops) in circuit.steps.iter().enumerate().skip(step) {
            let Some(rest) = remaining.checked_sub(1 + circuit.num_qubits) else {
                return column;
            };
            remaining = rest;
            for (j, op) in ops.iter().enumerate() {
                let Some(rest) = remaining.checked_sub(op.qubits.len()) else {
                    return column;
                };
                remaining = rest;
                if op.matrix.is_some()
                    || check_operands(circuit, op, column + 1, j, &mut last_seen).is_err()
                {
                    return column;
                }
                self.0.apply(op);
            }
            let status = if self.0.any_known() {
                StepAvailability::Partial
            } else {
                StepAvailability::Unavailable
            };
            mark(column + 1, status);
        }
        circuit.steps.len()
    }
}

pub(crate) fn run(
    circuit: &Circuit,
    steps: usize,
    requested_bytes: u64,
    block: Option<&ModularBlock>,
) -> Result<(WalkthroughReadout, Option<Vec<f64>>), String> {
    // Report the same cost on desktop and web while enforcing the target address space.
    let max_bytes = requested_bytes.min(usize::MAX as u64);
    let steps = steps.min(circuit.steps.len());
    if block.is_none() {
        if let Some(plan) = monomial_readout(circuit, steps, max_bytes) {
            return Ok((
                WalkthroughReadout {
                    wire_one: plan
                        .wire_probabilities()
                        .iter()
                        .copied()
                        .map(Some)
                        .collect(),
                    monomial_wires: circuit.num_qubits,
                    budget_bytes: requested_bytes,
                    required_bytes: Some(plan.workspace_bytes()),
                    ..Default::default()
                },
                None,
            ));
        }
    }
    let prefix = plan_prefix(circuit, steps, max_bytes)?;
    let mut wire_one = vec![None; circuit.num_qubits];
    for &(q, p) in &prefix.untouched {
        wire_one[q] = Some(p);
    }
    let mut joint = block.map(|block| {
        let mut joint = vec![1.; block.remainders.len()];
        for &q in block.count_wires.iter().chain(&block.work_wires) {
            if let Some(one) = wire_one[q] {
                // Untouched product wire: its prepared marginal is its entire distribution.
                accumulate_joint(&mut joint, block, &[q], &[(1. - one) as f32, one as f32]);
            }
        }
        joint
    });
    let mut tableau_wires = 0;
    let mut mps_wires = 0;
    let mut cone_wires = 0;
    let mut allowance = cone::Allowance::default();
    let mut workspace = None;
    let mut required_bytes = Some(0_u64);
    // A refused fallback can be much larger than the workspaces actually used.
    // Retain the latter for a subsequent exact readout of the missing wires.
    let mut used_bytes = 0;
    let mut blocked_groups = prefix
        .groups
        .iter()
        .filter(|group| group.requires_evolution())
        .peekable();
    if blocked_groups.peek().is_some() {
        let tracker = Conserved::prefix(circuit, steps, max_bytes);
        for group in blocked_groups {
            for &q in &group.wires {
                wire_one[q] = tracker.probability(q);
            }
            if group.wires.iter().any(|&q| wire_one[q].is_none()) {
                required_bytes = None;
            }
        }
        required_bytes = required_bytes.map(|b| b.max(tracker.bytes()));
        used_bytes = tracker.bytes();
    }
    for group in &prefix.groups {
        let wires = &group.wires;
        let needs_joint = joint.is_some()
            && block.is_some_and(|b| {
                b.count_wires
                    .iter()
                    .chain(&b.work_wires)
                    .any(|q| wires.binary_search(q).is_ok())
            });
        if group.requires_evolution() {
            if needs_joint {
                joint = None;
            }
            continue;
        }
        let solver = solver::select_for(circuit, group, max_bytes, needs_joint)
            .price_inferred_layout(circuit, group, &mut allowance);
        // Single-wire marginals cannot certify joint events on the same component.
        if needs_joint && !matches!(solver, Solver::Dense(_) | Solver::Product(_)) {
            joint = None;
        }
        let mut use_dense = matches!(solver, Solver::Dense(_));
        let mut need = match solver {
            Solver::Skip(bytes) => bytes,
            Solver::Cones(ref plan) => {
                for (cone, outputs) in &plan.parts {
                    read_cone(circuit, cone, outputs, &mut workspace, &mut wire_one)?;
                    cone_wires += outputs.len();
                }
                Some(plan.bytes)
            }
            Solver::Tableau(bytes) => {
                let local = component_circuit(circuit, group, &mut workspace)?;
                let state = local
                    .run_stabilizer_prefix(local.steps.len())
                    .map_err(|e| e.message)?;
                state.visit_probabilities_one(|i, p| wire_one[wires[i]] = Some(f64::from(p)));
                tableau_wires += wires.len();
                Some(bytes)
            }
            Solver::Product(ref plan) => {
                let product = plan.run()?;
                for (i, &q) in wires.iter().enumerate() {
                    let p = product.probability_one(i).expect("component wire");
                    wire_one[q] = Some(f64::from(p));
                    if let (Some(block), Some(joint)) = (block, &mut joint) {
                        accumulate_joint(joint, block, &[q], &[1. - p, p]);
                    }
                }
                Some(plan.workspace_bytes())
            }
            Solver::Mps(ref plan, fallback_bytes) => match plan.run_budgeted(max_bytes) {
                Ok((values, peak)) => {
                    mps_wires += wires.len();
                    for (&q, value) in wires.iter().zip(values) {
                        wire_one[q] = Some(value);
                    }
                    Some(peak)
                }
                Err(_) if dense_bytes(wires.len()).is_some_and(|bytes| bytes <= max_bytes) => {
                    // A fitting dense group can still supply all marginals if
                    // the preferred compact evolution cannot finish.
                    use_dense = true;
                    used_bytes = max_bytes;
                    dense_bytes(wires.len())
                }
                Err(WireMarginalError::Budget { required_bytes }) => {
                    // An interrupted MPS trial may have used its whole allowance.
                    used_bytes = max_bytes;
                    next_workspace(Some(required_bytes), fallback_bytes)
                }
                Err(WireMarginalError::Evolution) => {
                    return Err("MPS wire evolution failed.".into())
                }
            },
            Solver::Dense(bytes) => Some(bytes),
        };
        if !matches!(solver, Solver::Skip(_)) {
            if let Some(bytes) = need.filter(|b| *b <= max_bytes) {
                used_bytes = used_bytes.max(bytes);
            }
        }
        if !use_dense && wire_one[wires[0]].is_none() {
            let cover = cone::recover(
                circuit,
                steps,
                group,
                max_bytes,
                &mut allowance,
                |plan, outputs| {
                    let values = match plan {
                        cone::Readout::Dense(cone) => {
                            return read_cone(
                                circuit,
                                &cone,
                                outputs,
                                &mut workspace,
                                &mut wire_one,
                            )
                        }
                        cone::Readout::Parity(plan) => {
                            wire_one[outputs[0]] = Some(plan.probability(circuit, &mut workspace)?);
                            return Ok(());
                        }
                        cone::Readout::Temporal(plan) => plan.probabilities_one(),
                        cone::Readout::Folded(plan) => plan.probabilities_one(),
                    };
                    for (&wire, p) in outputs.iter().zip(values) {
                        wire_one[wire] = Some(p);
                    }
                    Ok(())
                },
            )?;
            cone_wires += cover.wires;
            used_bytes = used_bytes.max(cover.bytes);
            if cover.wires == wires.len() {
                // A failed MPS trial already used up to its admitted allowance.
                need = Some(if matches!(solver, Solver::Mps(..)) {
                    max_bytes
                } else {
                    cover.bytes
                });
            } else {
                need = next_workspace(need, cover.completion_bytes);
            }
        }
        required_bytes = required_bytes.zip(need).map(|(a, b)| a.max(b));
        if !use_dense {
            continue;
        }
        let probabilities = dense_probabilities(circuit, group, &mut workspace)?;
        if let (Some(block), Some(joint)) = (block, &mut joint) {
            accumulate_joint(joint, block, wires, &probabilities);
        }
        for (&q, p) in wires.iter().zip(wire_marginals(wires, &probabilities)) {
            wire_one[q] = Some(p);
        }
    }
    // Only name the earliest skipped step when it is established. A prefix
    // that qualifies for an MPS trial can still fail while the bonds grow.
    let mut first_skipped_step = None;
    let partial = wire_one.iter().any(Option::is_none);
    if partial {
        if let Some(start) = prefix.first_dense_overflow {
            if start == steps
                || step_availability(circuit, start, max_bytes)?
                    .marker
                    .is_some()
            {
                first_skipped_step = Some(start);
            }
        }
    }
    Ok((
        WalkthroughReadout {
            wire_one,
            first_skipped_step,
            required_bytes,
            budget_bytes: requested_bytes,
            mps_wires,
            tableau_wires,
            cone_wires,
            monomial_wires: 0,
            resolution: (partial && steps > 0).then(|| {
                super::resolve_wires::Resolution::new(steps, used_bytes)
            }),
        },
        joint,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::{Complex, DMatrix};

    fn gate(id: Gate, wires: &[u32]) -> Operation {
        Operation::new(id, wires.to_vec(), vec![])
    }

    #[test]
    fn affine_echo_recovers_correlated_parity_below_the_dense_budget() {
        let data: quantsim_core::circuit::CircuitData = serde_json::from_str(include_str!(
            "../../../tests/data/affine-parity-echo.json"
        )).unwrap();
        let mut circuit = Circuit::new(data.num_qubits);
        circuit.update_from_data(data).unwrap();
        // Cirq complex128 on the same f32-rounded rotations.
        for (edit, expected) in [(false, 0.17408312262557193), (true, 0.04551712665340363)] {
            if edit {
                circuit.steps.pop();
            }
            let dense = circuit.run(&Default::default()).final_probabilities;
            let p7 = dense[128..].iter().map(|&p| f64::from(p)).sum::<f64>();
            let budget = run(&circuit, circuit.steps.len(), 256, None).unwrap().0;
            let recovered = budget.wire_one[7].unwrap();
            assert!((recovered - p7).abs() < 1e-6);
            assert!((recovered - expected).abs() < 1e-6);
            assert!(budget.wire_one.iter().all(Option::is_some));
            assert_eq!(budget.required_bytes, Some(128));
            if !edit {
                let below = run(&circuit, circuit.steps.len(), 127, None).unwrap().0;
                assert!(below.wire_one[7].is_none());
            }
        }
        // Replace the removed control with a different wire, prepared in |1⟩.
        circuit.initial_preps[5] = Some(QubitPrep::One);
        circuit.steps.push(vec![gate(Gate::CX, &[5, 7])]);
        let edited = run(&circuit, circuit.steps.len(), 256, None).unwrap().0;
        let expected = 1.0 - 0.04551712665340363;
        assert!((edited.wire_one[7].unwrap() - expected).abs() < 1e-6);
    }

    #[test]
    fn barrier_readout_preserves_clock_populations_until_phase_is_measured() {
        let circuit = quantsim_core::circuits::load_template("ruthenium_barrier_full.qpe").unwrap();
        let budget = 1 << 20;
        let first_remainder = circuit.steps.iter().position(|ops| {
            ops.iter().any(|op| op.evolution.is_some())
        }).unwrap() + 1;
        assert_eq!(first_remainder, 51);
        for step in [1, 2, 3, 26, first_remainder - 1] {
            let readout = run(&circuit, step, budget, None).unwrap().0;
            assert!(readout.wire_one.iter().all(Option::is_some));
            assert!(step_availability(&circuit, step, budget).unwrap().marker.is_none());
        }
        // Column 23 changes basis on the first occupied down-spin orbital of each geometry.
        for (step, expected) in [(22, 1.0), (23, 0.5)] {
            let readout = run(&circuit, step, budget, None).unwrap().0;
            for orbital in [90, 152 + 93] {
                assert!((readout.wire_one[orbital].unwrap() - expected).abs() < 1e-6);
            }
        }
        for (step, bytes, missing) in [(25, 256, 0), (26, 256, 2), (26, 511, 2), (26, 512, 0)] {
            let r = run(&circuit, step, bytes, None).unwrap().0;
            assert_eq!(r.wire_one.iter().filter(|p| p.is_none()).count(), missing);
            let reference = run(&circuit, step, budget, None).unwrap().0;
            for (q, p) in r.wire_one.iter().enumerate() {
                if let Some(p) = p {
                    assert!((p - reference.wire_one[q].unwrap()).abs() < 1e-6);
                }
            }
        }
        let readout = run(&circuit, first_remainder, budget, None).unwrap().0;
        assert_eq!(readout.first_skipped_step, Some(first_remainder));
        assert_eq!(readout.required_bytes, None);
        for (q, p) in readout.wire_one.iter().enumerate() {
            let touches = circuit.steps[first_remainder - 1]
                .iter()
                .any(|op| op.qubits[1..].contains(&(q as u32)));
            if touches {
                assert_eq!(*p, None, "q{q}");
            } else {
                assert!((p.unwrap() - 0.5).abs() < 1e-6, "q{q}");
            }
        }
        assert_eq!(
            step_availability(&circuit, first_remainder, budget).unwrap().marker,
            Some((StepAvailability::Partial, None))
        );
        let all_powers = first_remainder + 27;
        let end = circuit.steps.len();
        let mut preview = step_availability(&circuit, all_powers, budget).unwrap();
        assert_eq!(preview.marker, Some((StepAvailability::Partial, None)));
        let mut statuses = Vec::new();
        let tail_end =
            preview
                .blocked_tail
                .take()
                .unwrap()
                .visit(&circuit, all_powers, |_, status| {
                    statuses.push(status);
                });
        assert_eq!(tail_end, end);
        assert_eq!(statuses.last(), Some(&StepAvailability::Unavailable));
        for (step, remaining_clocks) in
            [(all_powers, 56), (all_powers + 1, 56), (all_powers + 2, 54)]
        {
            let trace = run(&circuit, step, budget, None).unwrap().0;
            assert_eq!(trace.wire_one.iter().flatten().count(), remaining_clocks);
            assert!(trace
                .wire_one
                .iter()
                .flatten()
                .all(|&p| (p - 0.5).abs() < 1e-6));
        }
        assert!(run(&circuit, end, budget, None)
            .unwrap()
            .0
            .wire_one
            .iter()
            .all(Option::is_none));
        let error =
            super::super::simulate(&circuit, end, &mut Default::default(), false, false, None)
                .unwrap_err();
        assert!(
            error.contains(&format!("Step {first_remainder}, gate 1")) && error.contains("unexpanded molecular evolution"),
            "{error}"
        );
    }

    #[test]
    fn speculative_preview_leaves_expensive_prefixes_pending() {
        let circuit = quantsim_core::circuits::load_template("sycamore_sampling_53").unwrap();
        let budget = 1 << 20;
        let mut remaining = PREVIEW_FOLDED_SCANS;
        let depth = preview_steps(&circuit);
        let pending = (1..=depth)
            .find(|&step| {
                preview_availability(&circuit, step, budget, &mut remaining)
                    .unwrap()
                    .is_none()
            })
            .expect("the complete grid exceeds the speculative limit");
        assert!(pending > 1 && remaining < PREVIEW_FOLDED_SCANS);
        // The same exhausted allowance can still price a cheap product prefix.
        let mut empty = 0;
        let first = preview_availability(&circuit, 1, budget, &mut empty)
            .unwrap()
            .unwrap();
        assert!(first.complete && first.marker.is_none());
        // Selecting a deferred prefix receives the regular per-step allowance.
        let selected = run(&circuit, pending, budget, None).unwrap().0;
        let reference: std::collections::BTreeMap<usize, Vec<Option<f64>>> = serde_json::from_str(
            include_str!("../../../tests/data/sycamore-53-cone-marginals.json"),
        )
        .unwrap();
        let row = &reference[&pending];
        assert!(selected.wire_one.iter().any(Option::is_some));
        for (actual, expected) in selected.wire_one.iter().zip(row) {
            if let Some(value) = actual {
                assert!((value - expected.unwrap()).abs() < 2e-6);
            }
        }
    }

    fn phased_cnot_chain(wires: usize, rounds: usize) -> Circuit {
        let mut circuit = Circuit::new(wires);
        let wires = wires as u32;
        circuit
            .steps
            .push((0..wires).map(|q| gate(Gate::H, &[q])).collect());
        circuit.steps.push(
            (0..wires)
                .map(|q| Operation::new(Gate::ZPow, vec![q], vec![0.25]))
                .collect(),
        );
        for _ in 0..rounds {
            for q in 0..wires - 1 {
                circuit.steps.push(vec![gate(Gate::CX, &[q, q + 1])]);
            }
        }
        circuit
    }

    #[test]
    fn wide_phase_readout_and_preview_agree_across_the_workspace_limit() {
        let mut circuit = Circuit::new(48);
        circuit
            .steps
            .push((0..48).map(|q| gate(Gate::H, &[q])).collect());
        for q in 0..23 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CRz, vec![q, q + 1], vec![0.35])]);
        }
        circuit.steps.push(vec![gate(Gate::CCNOT, &[0, 23, 47])]);
        let depth = circuit.steps.len();
        let affordable = step_availability(&circuit, depth, 1 << 20).unwrap();
        let bound = affordable.peak_bytes;
        let trace = run(&circuit, depth, bound, None).unwrap().0;
        assert!(affordable.complete && affordable.marker.is_none());
        assert_eq!(trace.monomial_wires, 48);
        assert_eq!(trace.required_bytes, Some(bound));
        assert!(trace
            .wire_one
            .iter()
            .all(|p| (p.unwrap() - 0.5).abs() < 1e-12));

        let too_small = step_availability(&circuit, depth, 64).unwrap();
        let partial = run(&circuit, depth, 64, None).unwrap().0;
        assert_eq!(partial.monomial_wires, 0);
        assert!(partial.wire_one.iter().any(Option::is_none));
        assert_eq!(
            too_small.marker,
            Some((StepAvailability::Partial, partial.required_bytes))
        );
    }

    #[test]
    fn phased_chain_uses_the_cheaper_mps_bound_across_readout_budgets() {
        let mut circuit = phased_cnot_chain(20, 1);
        let steps = circuit.steps.len();
        let dense = dense_bytes(20).unwrap();
        let prefix = plan_prefix(&circuit, steps, dense).unwrap();
        let group = &prefix.groups[0];
        let Solver::Mps(plan, _) = solver::select(&circuit, group, dense) else {
            panic!("marginals fit in a smaller MPS workspace");
        };
        let bound = plan.workspace_bytes();
        assert!(bound < 32 * 1024);
        assert!(matches!(
            solver::select_for(&circuit, group, dense, true),
            Solver::Dense(_)
        ));

        for budget in [bound, 1024 * 1024, dense] {
            let preview = step_availability(&circuit, steps, budget).unwrap();
            assert!(preview.complete && preview.marker.is_none());
            assert_eq!(preview.peak_bytes, bound);
            let readout = run(&circuit, steps, budget, None).unwrap().0;
            assert_eq!(readout.mps_wires, 20);
            assert!(readout.required_bytes.unwrap() <= bound);
            // Diagonal phases preserve the uniform basis probabilities, and
            // CNOT only permutes them.
            assert!(readout
                .wire_one
                .iter()
                .all(|p| (p.unwrap() - 0.5).abs() < 1e-12));
        }
        let small = run(&circuit, steps, 1024, None).unwrap().0;
        assert_eq!(small.cone_wires, 5);
        assert_eq!(small.wire_one.iter().flatten().count(), 5);
        assert!(small.wire_one.iter().flatten().all(|p| (p - 0.5).abs() < 1e-6));

        // One final H reveals the phase on the last input. Conditional on
        // q18, CNOT either swapped or preserved the two complex amplitudes.
        circuit.steps.push(vec![gate(Gate::H, &[19])]);
        let readout = run(&circuit, steps + 1, dense, None).unwrap().0;
        let expected = (1. - std::f64::consts::FRAC_1_SQRT_2) / 2.;
        assert!((readout.wire_one[19].unwrap() - expected).abs() < 1e-12);
    }

    #[test]
    fn dense_stays_preferred_when_only_the_mps_startup_is_cheaper() {
        let circuit = phased_cnot_chain(12, 4);
        let dense = dense_bytes(12).unwrap();
        let prefix = plan_prefix(&circuit, circuit.steps.len(), dense).unwrap();
        let group = &prefix.groups[0];
        let Solver::Mps(plan, _) = solver::select(&circuit, group, dense - 1) else {
            panic!("a smaller budget admits a bounded MPS trial");
        };
        assert!(plan.minimum_workspace_bytes() < dense && plan.workspace_bytes() > dense);
        assert!(matches!(
            solver::select(&circuit, group, dense),
            Solver::Dense(_)
        ));
    }

    #[test]
    fn small_custom_tables_preview_partial_and_unavailable_then_clear_at_the_required_budget() {
        let mut circuit = Circuit::new(3);
        let table =
            quantsim_core::circuits::reversible::ReversibleTable::new(vec![1, 2, 3, 0]).unwrap();
        circuit.steps = vec![
            vec![table.operation(&[0, 1]).unwrap()],
            vec![gate(Gate::CX, &[1, 2])],
        ];
        assert_eq!(preview_steps(&circuit), 2);
        for (step, status, bytes, known) in [
            (1, StepAvailability::Partial, 128, 1),
            (2, StepAvailability::Unavailable, 256, 0),
        ] {
            let low = step_availability(&circuit, step, 64).unwrap();
            assert!(low.complete);
            assert_eq!(low.marker, Some((status, Some(bytes))));
            let readout = run(&circuit, step, 64, None).unwrap().0;
            assert_eq!(readout.wire_one.iter().flatten().count(), known);
            let fits = step_availability(&circuit, step, bytes).unwrap();
            assert!(fits.complete);
            assert_eq!(fits.marker, None);
            assert_eq!(fits.peak_bytes, bytes);
        }
    }

    #[test]
    fn preview_cost_charges_joint_inputs_and_keeps_early_steps_of_long_schedules() {
        let mut circuit = Circuit::new(3);
        let mut basis = vec![Complex::default(); 8];
        basis[0].re = 1.;
        circuit.initial_state = Some(basis);
        circuit.steps = vec![vec![gate(Gate::X, &[0])]];
        assert_eq!(preview_steps(&circuit), 1);
        assert_eq!(
            step_availability(&circuit, 1, 64).unwrap().marker,
            Some((StepAvailability::Unavailable, Some(256)))
        );
        circuit.steps.resize(2000, vec![]);
        let count = preview_steps(&circuit);
        assert!(count > 0 && count < circuit.steps.len());

        let mut large = Circuit::new(18);
        large.initial_state = Some(vec![Complex::default(); 1 << 18]);
        large.steps = vec![vec![]];
        assert_eq!(preview_steps(&large), 0);
    }

    #[test]
    fn independent_components_keep_their_own_preparations_and_gate_lists() {
        let mut circuit = Circuit::new(1024);
        circuit.initial_preps[2] = Some(QubitPrep::One);
        circuit.initial_preps[4] = Some(QubitPrep::One);
        circuit.steps = vec![vec![
            gate(Gate::H, &[0]),
            gate(Gate::CX, &[2, 3]),
            gate(Gate::X, &[4]),
            gate(Gate::X, &[1023]),
        ]];
        let trace = run(&circuit, 1, 128, None).unwrap().0;
        assert_eq!(trace.first_skipped_step, None);
        for (q, value) in trace.wire_one.into_iter().enumerate() {
            let expected = match q {
                0 => 0.5,
                2 | 3 | 1023 => 1.,
                _ => 0.,
            };
            assert!((value.unwrap() - expected).abs() < 1e-6, "q{q}");
        }
    }

    #[test]
    fn exhausted_mps_growth_recovers_each_local_cone() {
        // A connected chain of 32 wires and an independent spectator prepared in |1>.
        let mut circuit = Circuit::new(33);
        circuit.initial_preps[32] = Some(QubitPrep::One);
        circuit.steps = vec![
            (1..32).step_by(2).map(|q| gate(Gate::H, &[q])).collect(),
            (0..32)
                .step_by(2)
                .map(|q| gate(Gate::CX, &[q, q + 1]))
                .collect(),
            (1..31)
                .step_by(2)
                .map(|q| gate(Gate::CX, &[q, q + 1]))
                .collect(),
        ];
        // This phase on |0> preserves the expected probabilities and exercises
        // the non-Clifford MPS route when its actual bond growth exceeds budget.
        circuit.steps[0].push(Operation::new(Gate::Rz, vec![0], vec![0.25]));
        let wires: Vec<_> = (0..32).collect();
        let ops: Vec<_> = circuit.steps.iter().flatten().collect();
        let plan = quantsim_core::core::paired_site::workspace::WireMarginalPlan::new(
            &circuit, &wires, &ops,
        )
        .unwrap();
        let start = plan.minimum_workspace_bytes();
        // No readout has failed before the trial actually runs.
        let preview = step_availability(&circuit, 3, start).unwrap();
        assert_eq!(preview.marker, None);
        assert!(!preview.complete);
        let recovered = run(&circuit, 3, start, None).unwrap().0;
        assert_eq!(recovered.mps_wires, 0);
        assert_eq!(recovered.cone_wires, 32);
        assert_eq!(recovered.first_skipped_step, None);
        assert!(recovered.required_bytes.unwrap() <= start);
        let full = run(&circuit, 3, plan.workspace_bytes(), None).unwrap().0;
        assert_eq!(full.mps_wires, 32);
        for q in 0..33 {
            let expected = match q {
                0 => 0.,
                32 => 1.,
                _ => 0.5,
            };
            assert!((recovered.wire_one[q].unwrap() - expected).abs() < 1e-6);
            assert!((full.wire_one[q].unwrap() - expected).abs() < 1e-6);
        }
        assert_eq!(full.first_skipped_step, None);
    }

    #[test]
    fn tracks_skips_through_entangled_and_later_partners() {
        let mut circuit = Circuit::new(6);
        circuit.initial_preps[5] = Some(QubitPrep::Plus);
        circuit.steps = vec![
            vec![gate(Gate::H, &[2]), gate(Gate::X, &[4])],
            vec![gate(Gate::CX, &[2, 0])],
            vec![gate(Gate::CX, &[0, 1]), gate(Gate::H, &[4])],
            vec![gate(Gate::CZ, &[1, 3])],
        ];
        for step in 0..=4 {
            let trace = run(&circuit, step, 128, None).unwrap().0;
            let exact = circuit.run_prefix(step, &Default::default());
            let exact_p = exact.final_probabilities;
            for (q, value) in trace.wire_one.iter().enumerate() {
                let unknown = step >= 3 && q == 1;
                assert_eq!(value.is_none(), unknown, "step {step}, q{q}");
                if let Some(p) = value {
                    let reference: f64 = exact_p
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| (i >> q) & 1 == 1)
                        .map(|(_, &p)| f64::from(p))
                        .sum();
                    assert!((p - reference).abs() < 1e-6, "step {step}, q{q}");
                }
            }
            assert_eq!(trace.first_skipped_step, (step >= 3).then_some(3));
            if step >= 3 {
                assert_eq!(trace.cone_wires, step - 1);
                let preview = step_availability(&circuit, step, 128).unwrap().marker;
                assert_eq!(
                    preview,
                    Some((StepAvailability::Partial, trace.required_bytes))
                );
            }
        }
        assert!(run(&circuit, 4, 512, None)
            .unwrap()
            .0
            .wire_one
            .iter()
            .all(Option::is_some));
    }

    #[test]
    fn joint_events_use_simulated_correlations_and_only_depend_on_their_own_components() {
        let block = ModularBlock {
            elementary_step: None,
            count_wires: vec![0, 1],
            work_wires: vec![4, 6],
            control: 0,
            multiplier: 2,
            modulus: 3,
            incoming_remainders: vec![0, 2, 1, 0],
            // Deliberately request two outcomes with zero joint probability.
            remainders: vec![0, 1, 1, 0],
        };
        let mut circuit = Circuit::new(9);
        circuit.initial_preps[1] = Some(QubitPrep::Plus);
        // Keep the unrelated component genuinely entangled and non-Clifford.
        circuit.initial_preps[3] = Some(QubitPrep::Plus);
        circuit.initial_preps[5] = Some(QubitPrep::Plus);
        circuit.steps = vec![
            vec![
                gate(Gate::H, &[0]),
                Operation::new(Gate::CZPow, vec![3, 5], vec![0.5]),
            ],
            vec![gate(Gate::CX, &[0, 4]), gate(Gate::CX, &[5, 7])],
            vec![gate(Gate::CX, &[0, 2]), gate(Gate::CX, &[7, 8])],
        ];
        let (trace, joint) = run(&circuit, 3, 256, Some(&block)).unwrap();
        assert_eq!(trace.first_skipped_step, None);
        assert!((trace.wire_one[3].unwrap() - 0.5).abs() < 1e-6);
        assert!((trace.wire_one[8].unwrap() - 0.5).abs() < 1e-6);
        let joint = joint.unwrap();
        for (actual, expected) in joint.iter().zip([0.25, 0.25, 0., 0.]) {
            assert!((actual - expected).abs() < 1e-6);
        }
        circuit.steps.push(vec![gate(Gate::CZ, &[0, 3])]);
        let (trace, joint) = run(&circuit, 4, 256, Some(&block)).unwrap();
        assert!(joint.is_none());
        assert_eq!(trace.wire_one[1], Some(0.5));
    }

    #[test]
    fn every_lesson_multiplication_matches_full_joint_events_and_known_marginals() {
        use quantsim_core::circuits::{inspect_modular_block, load_template};
        for (name, count_width, work_width, blocks) in [
            ("period_finding_15", 4, 4, 2),
            ("period_finding_221", 6, 8, 6),
        ] {
            let circuit = load_template(name).unwrap();
            let bins = 1 << count_width;
            let witness_bit = 1 << (count_width + work_width);
            for column in 1..=blocks {
                let block = inspect_modular_block(&circuit, column).unwrap();
                let steps = column + 1;
                let full = circuit.run_prefix(steps, &Default::default());
                assert!(full.diagnostics.is_empty());
                let mut marginals = vec![0.; circuit.num_qubits];
                for (address, &p) in full.final_probabilities.iter().enumerate() {
                    for (q, marginal) in marginals.iter_mut().enumerate() {
                        if address & (1 << q) != 0 {
                            *marginal += f64::from(p);
                        }
                    }
                }
                for bytes in [1024, 16384, 524288] {
                    let (trace, joint) = run(&circuit, steps, bytes, Some(&block)).unwrap();
                    assert_eq!(joint.is_some(), bytes >= 32 << (work_width + column));
                    if let Some(events) = joint {
                        assert_eq!(events.len(), bins);
                        for (x, &p) in events.iter().enumerate() {
                            let address = x | (block.remainders[x] << count_width);
                            let expected = f64::from(full.final_probabilities[address])
                                + f64::from(full.final_probabilities[address | witness_bit]);
                            assert!((p - expected).abs() < 1e-6, "{name} t{steps} x={x}");
                        }
                    }
                    assert!(trace.wire_one[count_width + work_width].is_some());
                    for (q, p) in trace.wire_one.iter().enumerate() {
                        if let Some(p) = p {
                            assert!((p - marginals[q]).abs() < 1e-6, "{name} t{steps} q{q}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn validates_skipped_columns_and_honours_a_supplied_joint_input() {
        let mut circuit = Circuit::new(2);
        let t = std::f32::consts::FRAC_1_SQRT_2;
        circuit.initial_state = Some(vec![t.into(), 0f32.into(), 0f32.into(), t.into()]);
        circuit.initial_preps[0] = Some(QubitPrep::One);
        let known = run(&circuit, 0, 128, None).unwrap().0;
        assert!(known
            .wire_one
            .into_iter()
            .all(|x| (x.unwrap() - 0.5).abs() < 1e-6));
        let skipped = run(&circuit, 0, 64, None).unwrap().0;
        assert_eq!(skipped.first_skipped_step, Some(0));
        assert_eq!(skipped.wire_one, [None, None]);
        circuit.steps = vec![vec![gate(Gate::CX, &[0, 1]), gate(Gate::X, &[1])]];
        assert!(run(&circuit, 1, 0, None)
            .unwrap_err()
            .contains("repeated wire"));
        circuit.initial_state.as_mut().unwrap().pop();
        assert!(run(&circuit, 0, 0, None).unwrap_err().contains("dimension"));
    }

    #[test]
    fn unnormalised_maps_cannot_leave_a_false_known_probability() {
        let mut circuit = Circuit::new(2);
        circuit.initial_preps[1] = Some(QubitPrep::One);
        let mut bad = gate(Gate::Custom, &[0]);
        bad.matrix = Some(Box::new(GateMatrix::BigEndian(DMatrix::from_element(
            2,
            2,
            Complex::new(0., 0.),
        ))));
        circuit.steps = vec![vec![bad]];
        assert!(run(&circuit, 1, 0, None).unwrap_err().contains("unitary"));
    }

    #[test]
    fn forward_qft_fits_two_kib_at_every_step_and_preserves_each_wire_readout() {
        let circuit = quantsim_core::circuits::load_template("qft_50").unwrap();
        let mut expected = vec![0.; circuit.num_qubits];
        let mut last_peak = 0;
        for (col, gates) in circuit.steps.iter().enumerate() {
            for gate in gates {
                let q = gate.qubits[0] as usize;
                match gate.id {
                    Gate::X => expected[q] = 1. - expected[q],
                    Gate::H => expected[q] = 0.5,
                    Gate::SWAP => expected.swap(q, gate.qubits[1] as usize),
                    Gate::CZPow => {}
                    _ => panic!("unexpected gate in the Forward QFT fixture"),
                }
            }
            let step = col + 1;
            let preview = step_availability(&circuit, step, 2048).unwrap();
            assert!(preview.complete && preview.marker.is_none(), "step {step}");
            let (read, _) = run(&circuit, step, 2048, None).unwrap();
            assert_eq!(read.required_bytes, Some(preview.peak_bytes));
            for (q, (p, &expect)) in read.wire_one.iter().zip(&expected).enumerate() {
                assert!((p.unwrap() - expect).abs() < 1e-6, "step {step}, q{q}");
            }
            last_peak = preview.peak_bytes;
        }
        assert!(last_peak <= 2048);
        assert!(expected.iter().all(|p| *p == 0.5));
        let (tight, _) = run(&circuit, circuit.steps.len(), last_peak - 1, None).unwrap();
        assert!(tight.wire_one.iter().any(Option::is_none));
        assert_eq!(tight.required_bytes, Some(last_peak));
    }

    #[test]
    fn a_superposed_qft_control_declines_product_and_matches_dense_interference() {
        let mut circuit = Circuit::new(2);
        circuit.steps = vec![
            vec![gate(Gate::H, &[0]), gate(Gate::H, &[1])],
            vec![Operation::new(Gate::CZPow, vec![0, 1], vec![0.5])],
            vec![gate(Gate::H, &[0]), gate(Gate::H, &[1])],
        ];
        let group = plan_prefix(&circuit, 3, 128).unwrap();
        assert!(matches!(
            solver::select(&circuit, &group.groups[0], 128),
            Solver::Dense(_)
        ));
        let read = run(&circuit, 3, 128, None).unwrap().0;
        // A controlled quarter turn between two |+> states makes P(1) = 1/4 after H.
        assert!(read
            .wire_one
            .iter()
            .all(|p| (p.unwrap() - 0.25).abs() < 1e-6));

        circuit.steps[0][0] = gate(Gate::X, &[0]);
        let group = plan_prefix(&circuit, 3, 128).unwrap();
        assert!(matches!(
            solver::select(&circuit, &group.groups[0], 128),
            Solver::Product(_)
        ));
        let block = ModularBlock {
            elementary_step: None,
            count_wires: vec![0],
            work_wires: vec![1],
            control: 0,
            multiplier: 1,
            modulus: 2,
            incoming_remainders: vec![0, 1],
            remainders: vec![0, 1],
        };
        let (read, joint) = run(&circuit, 3, 128, Some(&block)).unwrap();
        assert!(read
            .wire_one
            .iter()
            .all(|p| (p.unwrap() - 0.5).abs() < 1e-6));
        assert!(joint.unwrap().iter().all(|p| (p - 0.25).abs() < 1e-6));
    }
}
