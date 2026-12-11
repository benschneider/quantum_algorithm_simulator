//! A user-requested, work-bounded search for missing P(1) values at one step.
use crate::state::AppState;
use quantsim_core::{circuit::Circuit, core::temporal_marginal::TemporalMarginalSearch};
use smallvec::{smallvec, SmallVec};
use std::collections::{HashMap, VecDeque};

// The editor yields between groups and enforces a shared allowance for this step.
const MAX_ATTEMPTS: usize = 128;
const GROUP_WORK: u64 = 1_000_000_000;
const STEP_WORK: u64 = 4_000_000_000;
type Outputs = SmallVec<[usize; 2]>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Status {
    Ready,
    Running,
    Paused,
    Finished,
}

#[derive(Debug)]
pub(crate) struct Resolution {
    depth: usize,
    prior_peak_bytes: u64,
    pending: VecDeque<Outputs>,
    pub(crate) status: Status,
    pub(crate) recovered: usize,
    pub(crate) attempts: usize,
    pub(crate) work: u64,
    pub(crate) sliced_peak_bytes: u64,
}

impl Resolution {
    pub(crate) fn new(depth: usize, quick_peak_bytes: u64) -> Self {
        Self {
            depth,
            prior_peak_bytes: quick_peak_bytes,
            pending: VecDeque::new(),
            status: Status::Ready,
            recovered: 0,
            attempts: 0,
            work: 0,
            sliced_peak_bytes: 0,
        }
    }
}

// The endpoints of a common last interaction have the same preceding cone,
// even when subsequent one-wire gates differ.
fn missing_groups(circuit: &Circuit, depth: usize, values: &[Option<f64>]) -> VecDeque<Outputs> {
    let mut partners = HashMap::new();
    for op in circuit.steps[..depth].iter().flatten() {
        if let &[a, b] = op.qubits.as_slice() {
            partners.insert(a as usize, b as usize);
            partners.insert(b as usize, a as usize);
        }
    }
    let mut groups = VecDeque::new();
    for (q, value) in values.iter().enumerate() {
        if value.is_some() {
            continue;
        }
        match partners.get(&q) {
            Some(&b) if partners.get(&b) == Some(&q) && values.get(b) == Some(&None) => {
                if q < b {
                    groups.push_back(smallvec![q, b]);
                }
            }
            _ => groups.push_back(smallvec![q]),
        }
        if groups.len() == MAX_ATTEMPTS {
            break;
        }
    }
    groups
}

pub(crate) fn start(state: &mut AppState) {
    let Some(walk) = state.simulation_state.walkthrough.as_mut() else {
        return;
    };
    let Some(job) = &mut walk.resolution else {
        return;
    };
    let circuit = &state.circuit_state.circuit;
    if state.ui_state.current_timestep != job.depth
        || job.depth > circuit.steps.len()
        || walk.wire_one.len() != circuit.num_qubits
        || state.ui_state.active_walkthrough_budget_bytes() != Some(walk.budget_bytes)
    {
        return;
    }
    if job.status == Status::Ready {
        if walk.budget_bytes == 0 || TemporalMarginalSearch::new(circuit, job.depth).is_none() {
            job.status = Status::Finished;
            return;
        }
        job.pending = missing_groups(circuit, job.depth, &walk.wire_one);
    } else if job.status != Status::Paused {
        return;
    }
    state.ui_state.next_playback_step_at = None;
    job.status = Status::Running;
}

pub(crate) fn pause(state: &mut AppState) {
    if let Some(job) = state
        .simulation_state
        .walkthrough
        .as_mut()
        .and_then(|walk| walk.resolution.as_mut())
        .filter(|job| job.status == Status::Running)
    {
        job.status = Status::Paused;
    }
}

/// Only a completed contraction can publish a wire probability. Return to the
/// event loop between output groups on both native and WebAssembly.
pub(crate) fn advance(state: &mut AppState) -> bool {
    let Some(walk) = state.simulation_state.walkthrough.as_mut() else {
        return false;
    };
    let Some(job) = &mut walk.resolution else {
        return false;
    };
    if job.status != Status::Running {
        return false;
    }
    let circuit = &state.circuit_state.circuit;
    if !state.ui_state.show_results_window
        || job.depth != state.ui_state.current_timestep
        || job.depth > circuit.steps.len()
        || walk.wire_one.len() != circuit.num_qubits
        || Some(walk.budget_bytes) != state.ui_state.active_walkthrough_budget_bytes()
    {
        job.status = Status::Paused;
        return false;
    }
    let Some(outputs) = job.pending.pop_front() else {
        job.status = Status::Finished;
        return false;
    };
    if outputs.iter().any(|&q| walk.wire_one.get(q) != Some(&None)) {
        job.status = Status::Finished;
        return false;
    }
    job.attempts += 1;
    let Some(search) = TemporalMarginalSearch::new(circuit, job.depth) else {
        job.status = Status::Finished;
        return false;
    };
    let budget = walk.budget_bytes.min(usize::MAX as u64);
    let allowance = (STEP_WORK - job.work).min(GROUP_WORK);
    if let Some(readout) = search.sliced_readout(&outputs, budget, allowance) {
        job.work += readout.work;
        job.sliced_peak_bytes = job.sliced_peak_bytes.max(readout.workspace_bytes);
        job.recovered += outputs.len();
        for (&q, probability) in outputs.iter().zip(readout.probabilities) {
            walk.wire_one[q] = Some(probability);
        }
    } else {
        // A refusal has no measured price. Reserve its offered allowance so
        // even a sequence of failed searches stays within the step cap.
        job.work += allowance;
        job.prior_peak_bytes = job.prior_peak_bytes.max(budget);
        // Even if a joint contraction is too expensive, one endpoint may fit.
        if outputs.len() == 2 {
            for &q in outputs.iter().rev() {
                job.pending.push_front(smallvec![q]);
            }
        }
    }
    if job.pending.is_empty() || job.attempts == MAX_ATTEMPTS || job.work == STEP_WORK {
        job.status = Status::Finished;
        if walk.wire_one.iter().all(Option::is_some) {
            walk.required_bytes = Some(job.prior_peak_bytes.max(job.sliced_peak_bytes));
            walk.first_skipped_step = None;
        }
    }
    let running = job.status == Status::Running;
    super::update_step_marker(&mut state.circuit_state.walkthrough_steps, job.depth, walk);
    running
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{messages::Message, QCSimApp};

    fn partial(budget: u64) -> QCSimApp {
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(r#"{
            "num_qubits":5, "steps":[
                [{"id":"X","qubits":[0]}, {"id":"Ry","qubits":[2],"params":[0.4]}, {"id":"H","qubits":[4]}],
                [{"id":"CX","qubits":[0,1]}, {"id":"CX","qubits":[2,3]}],
                [{"id":"Z","qubits":[1]}, {"id":"Rz","qubits":[2],"params":[0.1]}]
            ]}"#.into()));
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
        app.handle_message(Message::SelectTimestep(3));
        // Isolate the recovery action from earlier readout choices. The fifth
        // probability was independently established and must survive every attempt.
        let walk = app.state.simulation_state.walkthrough.as_mut().unwrap();
        walk.wire_one = vec![None, None, None, None, Some(0.5)];
        walk.first_skipped_step = Some(2);
        walk.required_bytes = Some(2 << 20);
        walk.resolution = Some(Resolution::new(3, 0));
        app
    }

    #[test]
    fn exact_resolution_can_pause_and_resume_without_recomputing_completed_wires() {
        let mut app = partial(1 << 20);
        assert!(!app.advance_wire_resolution());
        app.handle_message(Message::ResolveMissingWires);
        assert!(app.advance_wire_resolution());
        let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(walk.resolution.as_ref().unwrap().recovered, 2);
        assert_eq!(walk.wire_one[2..], [None, None, Some(0.5)]);
        let before = walk.wire_one.clone();
        app.handle_message(Message::StopResolvingWires);
        assert!(!app.advance_wire_resolution());
        assert_eq!(
            app.state
                .simulation_state
                .walkthrough_wire_probabilities()
                .unwrap(),
            before
        );
        app.handle_message(Message::ResolveMissingWires);
        while app.advance_wire_resolution() {}
        let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
        let p = (f64::from(0.4_f32) / 2.).sin().powi(2);
        for (value, expected) in walk.wire_one.iter().zip([1., 1., p, p, 0.5]) {
            assert!((value.unwrap() - expected).abs() < 1e-7);
        }
        let job = walk.resolution.as_ref().unwrap();
        assert_eq!(
            (job.recovered, job.attempts, job.status),
            (4, 2, Status::Finished)
        );
        assert!(job.work > 0);
        assert!(walk
            .required_bytes
            .is_some_and(|b| b > 0 && b <= walk.budget_bytes));
        assert!(walk.first_skipped_step.is_none());
        assert!(!app.state.circuit_state.walkthrough_steps.contains_key(&3));
        assert!(app.state.simulation_state.quantum_state.is_none());
    }

    #[test]
    fn rejected_pairs_try_singles_and_leave_every_unverified_probability_unknown() {
        let mut app = partial(1);
        app.handle_message(Message::ResolveMissingWires);
        assert!(app.advance_wire_resolution());
        let job = app
            .state
            .simulation_state
            .walkthrough
            .as_ref()
            .unwrap()
            .resolution
            .as_ref()
            .unwrap();
        assert_eq!(job.pending.front().map(Outputs::as_slice), Some(&[0][..]));
        while app.advance_wire_resolution() {}
        let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(walk.wire_one, [None, None, None, None, Some(0.5)]);
        let job = walk.resolution.as_ref().unwrap();
        assert_eq!(
            (job.recovered, job.attempts, job.status),
            (0, 4, Status::Finished)
        );
        assert_eq!(job.work, STEP_WORK);
        assert_eq!(walk.required_bytes, Some(2 << 20));
        assert!(app.state.circuit_state.walkthrough_steps.contains_key(&3));
    }

    #[test]
    fn only_unresolved_endpoints_with_a_shared_last_interaction_are_paired() {
        use quantsim_core::types::{Gate, Operation};
        let mut app = partial(1 << 20);
        let circuit = &mut app.state.circuit_state.circuit;
        circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![2, 4], vec![])]);
        let unknown = [None; 5];
        let groups = missing_groups(circuit, 4, &unknown);
        assert_eq!(
            groups.into_iter().map(|w| w.into_vec()).collect::<Vec<_>>(),
            [vec![0, 1], vec![2, 4], vec![3]]
        );
        let known_four = [None, None, None, None, Some(0.5)];
        let groups = missing_groups(circuit, 4, &known_four);
        assert_eq!(
            groups.into_iter().map(|w| w.into_vec()).collect::<Vec<_>>(),
            [vec![0, 1], vec![2], vec![3]]
        );
    }

    #[test]
    fn changing_step_budget_or_prefix_discards_pending_work() {
        use quantsim_core::types::Gate;
        for change in [
            Message::SelectTimestep(2),
            Message::SetWalkthroughBudgetBytes(Some(8192)),
            Message::PlaceGate(Gate::H, 4, 1),
        ] {
            let mut app = partial(1 << 20);
            app.handle_message(Message::ResolveMissingWires);
            assert!(app.advance_wire_resolution());
            app.handle_message(change);
            assert!(!app.advance_wire_resolution());
            let job = app
                .state
                .simulation_state
                .walkthrough
                .as_ref()
                .and_then(|walk| walk.resolution.as_ref());
            assert!(job.is_none_or(|job| job.recovered == 0));
        }
    }
}
