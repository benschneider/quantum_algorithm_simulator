//! Read a catalyst circuit in primitive order, extending the grid when Run reaches a power.
mod incremental;
use super::{molecular_expansion, replace_column};
use crate::handlers::simulation_handler;
use crate::state::AppState;
use quantsim_core::types::Operation;

#[derive(Debug, Default)]
pub(crate) struct Run {
    pub(crate) active: bool,
    checked: usize,
    visited: usize,
    numerical_stop: bool,
    #[cfg(not(target_arch = "wasm32"))]
    streams: Vec<molecular_expansion::native::PowerStream>,
    #[cfg(not(target_arch = "wasm32"))]
    fallback: Option<incremental::Fallback>,
    retained_bytes: u64,
    factors: Option<incremental::Factors>,
    pub(crate) status: Option<String>,
    windows: Vec<(usize, Window)>,
}

#[derive(Debug)]
enum Window {
    Ready(Vec<Operation>),
    #[cfg(not(target_arch = "wasm32"))]
    Compiling(usize),
}

impl Run {
    pub(crate) fn stop(&mut self) {
        if self.active {
            self.active = false;
            self.windows.clear();
            #[cfg(not(target_arch = "wasm32"))]
            self.streams.clear();
            self.status = Some(format!("Paused after column {}.", self.visited));
        }
    }

    pub(crate) fn has_progress(&self) -> bool {
        self.visited > 0 || self.numerical_stop
    }

    pub(crate) fn waiting(&self) -> bool {
        !self.windows.is_empty()
    }
    pub(crate) fn start(&mut self) {
        if self.numerical_stop {
            return;
        }
        self.retained_bytes = 0;
        self.active = true;
        self.status = None;
    }
}

fn request(op: &Operation, run: &mut Run) -> Result<Window, String> {
    let mut power = op.clone();
    let gates = power
        .expand_evolution_prefix(molecular_expansion::CHUNK)
        .ok_or("Invalid controlled molecular evolution.")?;
    if !gates.is_empty() {
        return Ok(Window::Ready(gates));
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let index = if let Some(i) = run.streams.iter().position(|stream| stream.matches(&power)) {
            i
        } else {
            run.streams
                .push(molecular_expansion::native::PowerStream::start(&power)?);
            run.streams.len() - 1
        };
        Ok(Window::Compiling(index))
    }
    #[cfg(target_arch = "wasm32")]
    {
        let _ = run;
        Err("Bundled gates exhausted. The native checkout can continue using the original molecular integrals.".into())
    }
}

fn expand_column(state: &mut AppState, run: &mut Run) -> Result<bool, String> {
    let column = run.checked;
    let ops = &state.circuit_state.circuit.steps[column];
    if run.windows.is_empty() {
        #[cfg(not(target_arch = "wasm32"))]
        run.streams.retain(|stream| {
            ops.iter()
                .any(|op| op.evolution.is_some() && stream.matches(op))
        });
        for (index, op) in ops
            .iter()
            .enumerate()
            .filter(|(_, op)| op.evolution.is_some())
        {
            let window = request(op, run)?;
            run.windows.push((index, window));
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    for (op_index, window) in &mut run.windows {
        if let Window::Compiling(job) = window {
            let Some(result) = run.streams[*job].take(&ops[*op_index]) else {
                return Ok(false);
            };
            *window = Window::Ready(result?);
        }
    }
    // Advance all disjoint powers together. This also works for edited powers
    // with different resume offsets or fewer than one batch left to expand.
    let mut columns = Vec::<Vec<Operation>>::new();
    let mut tail = Vec::new();
    let powers = run.windows.len();
    let mut windows = run.windows.drain(..).peekable();
    for (index, op) in ops.iter().enumerate() {
        if !windows.peek().is_some_and(|(i, _)| *i == index) {
            tail.push(op.clone());
            continue;
        }
        let (_, window) = windows.next().unwrap();
        let gates = match window {
            Window::Ready(gates) => gates,
            #[cfg(not(target_arch = "wasm32"))]
            Window::Compiling(_) => unreachable!(),
        };
        let mut remainder = op.clone();
        remainder.evolution.as_mut().unwrap().skip_primitives += gates.len() as u128;
        if remainder.has_valid_controlled_evolution() {
            tail.push(remainder);
        }
        if columns.len() < gates.len() {
            columns.resize_with(gates.len(), || Vec::with_capacity(powers));
        }
        for (col, primitive) in columns.iter_mut().zip(gates) {
            col.push(primitive);
        }
    }
    // The new primitives have inline operands and parameters. Count the explicit
    // column headers and their reserved operation slots apart from solver workspace.
    let bytes: usize = columns
        .iter()
        .map(|col| size_of::<Vec<Operation>>() + col.capacity() * size_of::<Operation>())
        .sum();
    run.retained_bytes = run.retained_bytes.saturating_add(bytes as u64);
    if !tail.is_empty() {
        columns.push(tail);
    }
    replace_column(state, column, columns);
    let cs = &mut state.circuit_state;
    cs.wide_buffer_estimate = None;
    cs.inferred_check_regions = None;
    cs.modular_block_cache = None;
    cs.walkthrough_steps.split_off(&(column + 1));
    cs.walkthrough_preview.complete = false;
    cs.walkthrough_preview.steps = cs.walkthrough_preview.steps.min(column);
    Ok(true)
}

// Retain the latest page for ordinary grid clicks while the full prefix is
// addressable in the archive. The size bounds editor operations, independently
// of the user's numerical working-set limit.
#[cfg(not(target_arch = "wasm32"))]
fn trim_live_grid(state: &mut AppState, run: &mut Run) {
    const PAGE: usize = 2048;
    if run.checked < 2 * PAGE || (run.factors.is_none() && run.fallback.is_none()) {
        return;
    }
    let drop = run.checked - PAGE;
    let cs = &mut state.circuit_state;
    cs.circuit.steps.drain(..drop);
    cs.circuit.sections.retain_mut(|section| {
        if section.end <= drop {
            return false;
        }
        section.start = section.start.saturating_sub(drop).max(1);
        section.end -= drop;
        true
    });
    for layout in cs
        .circuit
        .layout
        .iter_mut()
        .chain(&mut state.ui_state.layout_draft)
    {
        layout.check_regions.retain_mut(|region| {
            if region.end <= drop {
                return false;
            }
            region.start = region.start.saturating_sub(drop).max(1);
            region.end -= drop;
            true
        });
    }
    cs.retime_reversible_traces(0, drop, 0);
    cs.retime_folds(0, drop, 0);
    cs.num_timesteps = cs.circuit.steps.len();
    cs.walkthrough_steps = cs
        .walkthrough_steps
        .split_off(&(drop + 1))
        .into_iter()
        .map(|(step, mark)| (step - drop, mark))
        .collect();
    cs.walkthrough_preview.steps = cs.walkthrough_preview.steps.saturating_sub(drop);
    cs.wide_buffer_estimate = None;
    cs.modular_block_cache = None;
    cs.inferred_check_regions = None;
    cs.molecular_history.evicted += drop;
    run.checked -= drop;
    state.ui_state.current_timestep = state.ui_state.current_timestep.saturating_sub(drop);
    state.ui_state.selected_gate_for_editing = None;
}

pub(crate) fn advance(state: &mut AppState) -> bool {
    if !state.molecular_run.active {
        return false;
    }
    let mut run = std::mem::take(&mut state.molecular_run);
    if run.visited == 0 {
        run.factors = state
            .ui_state
            .active_walkthrough_budget_bytes()
            .and_then(|b| incremental::Factors::new(&state.circuit_state.circuit, b));
    }
    let budgeted = state.ui_state.active_walkthrough_budget_bytes().is_some();
    #[cfg(not(target_arch = "wasm32"))]
    if budgeted && run.visited == 0 {
        let cs = &mut state.circuit_state;
        if let Err(e) = cs.molecular_history.begin(&cs.circuit) {
            run.active = false;
            run.status = Some(format!("Could not open gate history: {e}"));
            state.molecular_run = run;
            return false;
        }
    }
    // Yield between readouts so Stop and edits remain usable. Every primitive
    // column is checked even when later CNOTs would restore lost marginals.
    #[cfg(not(target_arch = "wasm32"))]
    let began = std::time::Instant::now();
    for _ in 0..if cfg!(target_arch = "wasm32") { 8 } else { 128 } {
        let Some(column) = state.circuit_state.circuit.steps.get(run.checked) else {
            run.active = false;
            run.status = Some(format!("Read all {} columns.", run.visited));
            break;
        };
        if column.iter().any(|op| op.evolution.is_some()) {
            if (cfg!(target_arch = "wasm32") || !budgeted)
                && run.retained_bytes > state.molecular_history_warning_mib.saturating_mul(1 << 20)
            {
                run.status = Some(format!("Paused at column {}. Expanded grid storage reached the {} MiB RAM warning. Run again to continue.", run.checked, state.molecular_history_warning_mib));
                run.active = false;
                break;
            }
            match expand_column(state, &mut run) {
                Ok(false) => break,
                Err(e) => {
                    run.active = false;
                    run.windows.clear();
                    run.status = Some(format!(
                        "Expansion stopped after column {}. {e}",
                        run.visited
                    ));
                    break;
                }
                Ok(true) => {}
            }
        }
        let next = run.checked + 1;
        let evolved = run
            .factors
            .as_mut()
            .is_some_and(|factors| factors.advance(&state.circuit_state.circuit.steps[next - 1]));
        #[cfg(not(target_arch = "wasm32"))]
        if !evolved && run.fallback.is_none() {
            run.fallback = run.factors.take().map(incremental::Fallback::new);
        }
        #[cfg(not(target_arch = "wasm32"))]
        let alternate = run
            .fallback
            .as_mut()
            .map(|solver| solver.advance(&state.circuit_state.circuit.steps[next - 1]))
            .filter(|_| state.circuit_state.molecular_history.evicted > 0);
        // The ordinary planner can also try alternative representations while
        // the entire prefix is resident. Once evicted, only the continuation
        // from the actual checkpoint can furnish a result.
        #[cfg(not(target_arch = "wasm32"))]
        if !evolved && state.circuit_state.molecular_history.evicted > 0 && alternate.is_none() {
            run.status = Some(format!(
                "No streaming continuation for column {}.",
                run.visited + 1
            ));
            run.active = false;
            break;
        }
        #[cfg(target_arch = "wasm32")]
        let alternate = None;
        let alternate_used = alternate.is_some();
        let readout = if evolved {
            Some(run.factors.as_ref().unwrap().readout())
        } else {
            alternate
        };
        if let Some(readout) = readout {
            state.ui_state.current_timestep = next;
            state.ui_state.error_message = None;
            simulation_handler::update_step_marker(
                &mut state.circuit_state.walkthrough_steps,
                next,
                &readout,
            );
            state.simulation_state = crate::state::SimulationState::from_walkthrough(readout);
        } else {
            // Other solvers can still recover a readout if dense admission fails.
            run.factors = None;
            simulation_handler::read_step_in_place(state, next);
        }
        let absolute = run.visited + 1;
        if state.ui_state.error_message.is_some() {
            run.status = Some(format!("Simulation stopped at column {absolute}."));
            run.active = false;
            break;
        }
        if let Some(readout) = &state.simulation_state.walkthrough {
            let total = readout.wire_one.len();
            let known = readout.wire_one.iter().flatten().count();
            #[cfg(not(target_arch = "wasm32"))]
            if state.circuit_state.molecular_history.len() < absolute {
                let cs = &mut state.circuit_state;
                if let Err(error) = cs
                    .molecular_history
                    .record(&cs.circuit.steps[next - 1], &readout.wire_one)
                {
                    run.numerical_stop = true; // The numerical state has already advanced.
                    run.status = Some(format!(
                        "Gate history write failed at column {absolute}: {error}"
                    ));
                    run.active = false;
                    break;
                }
            }
            if known != total {
                run.numerical_stop = true;
                let solver = if alternate_used {
                    "Checkpointed Pauli-observable solver"
                } else {
                    "Walkthrough planner"
                };
                let workspace = match readout.required_bytes {
                    Some(bytes) if bytes > readout.budget_bytes => format!(
                        "{solver} needs {bytes} bytes for this readout; budget {} bytes.",
                        readout.budget_bytes
                    ),
                    _ => format!("{solver} budget {} bytes.", readout.budget_bytes),
                };
                run.status = Some(format!(
                    "Column {absolute} · {known}/{total} wire probabilities available. {workspace}"
                ));
                run.active = false;
                break;
            }
        }
        run.checked = next;
        run.visited = absolute;
        #[cfg(not(target_arch = "wasm32"))]
        if budgeted {
            if run.checked >= 4096 && run.factors.is_none() && run.fallback.is_none() {
                run.status = Some(format!("At column {absolute} the edited input requires whole-prefix replay. No bounded streaming state is available."));
                run.numerical_stop = true;
                run.active = false;
                break;
            }
            trim_live_grid(state, &mut run);
        }
        #[cfg(not(target_arch = "wasm32"))]
        if began.elapsed() >= std::time::Duration::from_millis(8) {
            break;
        }
    }
    if !run.active {
        run.windows.clear();
        #[cfg(not(target_arch = "wasm32"))]
        run.streams.clear();
    }
    let active = run.active;
    state.molecular_run = run;
    active
}

#[cfg(test)]
mod tests {
    use crate::{messages::Message, QCSimApp};

    const PAIR: &str = "ruthenium_barrier_full.qpe.json";

    #[test]
    fn run_stops_at_first_actual_gap_instead_of_expanding_past_it() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(PAIR.into()));
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(256)));
        app.handle_message(Message::RunSimulation);
        while app.advance_molecular_run() {}
        assert_eq!(app.state.ui_state.current_timestep, 26);
        let known = app
            .state
            .simulation_state
            .walkthrough_wire_probabilities()
            .unwrap();
        let missing = |values: &[Option<f64>]| {
            values
                .iter()
                .enumerate()
                .filter_map(|(wire, p)| p.is_none().then_some(wire))
                .collect::<Vec<_>>()
        };
        assert_eq!(missing(known), [91, 246]);
        app.handle_message(Message::RunSimulation);
        assert!(!app.advance_molecular_run());
        assert_eq!(app.state.ui_state.current_timestep, 26);
        assert_eq!(app.state.circuit_state.circuit.steps.len(), 134);
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(512)));
        app.handle_message(Message::RunSimulation);
        while app.state.molecular_run.active {
            app.advance_molecular_run();
        }
        // A larger budget solves the entire initially visible prefix. The
        // later partial readout must now point to an actual expanded gate.
        let stop = app.state.ui_state.current_timestep;
        assert_eq!(stop, 70);
        assert!(app.state.circuit_state.circuit.steps[stop - 1]
            .iter()
            .all(|op| op.evolution.is_none()));
        let values = app
            .state
            .simulation_state
            .walkthrough_wire_probabilities()
            .unwrap();
        assert_eq!(missing(values), [29, 181]);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn budgeted_native_stream_is_independent_of_the_grid_warning() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(PAIR.into()));
        app.state.molecular_history_warning_mib = 0;
        app.handle_message(Message::RunSimulation);
        while app.state.ui_state.current_timestep < 146 {
            assert!(app.advance_molecular_run());
        }
        app.handle_message(Message::CancelMolecularExpansion);
        assert!(app.state.circuit_state.molecular_history.len() >= 146);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn pruning_keeps_the_exact_prefix_and_resume_state() {
        use quantsim_core::types::{Gate, Operation};
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(PAIR.into()));
        let c = &mut app.state.circuit_state.circuit;
        let gates = (0..4300).map(|_| vec![Operation::new(Gate::X, vec![18], vec![])]);
        c.steps.splice(0..0, gates);
        c.sections.clear();
        app.state.circuit_state.num_timesteps = c.steps.len();
        app.handle_message(Message::RunSimulation);
        while app.state.circuit_state.molecular_history.len() < 4098 {
            assert!(app.advance_molecular_run());
        }
        app.handle_message(Message::CancelMolecularExpansion);
        let cs = &app.state.circuit_state;
        let before = cs.molecular_history.len();
        assert_eq!(cs.molecular_history.evicted, 2048);
        assert!(cs.circuit.steps.len() < 2600);
        for step in [1, 2, 4095, 4096] {
            let (ops, probabilities) = cs.molecular_history.read(step).unwrap();
            assert_eq!(ops[0].id, Gate::X);
            assert_eq!(ops[0].qubits.as_slice(), [18]);
            assert_eq!(probabilities[18], Some((step % 2) as f64));
        }
        app.handle_message(Message::RunSimulation);
        assert!(app.state.circuit_state.molecular_history.len() > before);
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn clicking_the_terminal_column_opens_its_recorded_gate_and_partial_readout() {
        use quantsim_core::types::{Gate, Operation};
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(PAIR.into()));
        let c = &mut app.state.circuit_state.circuit;
        c.steps.splice(
            0..0,
            (0..4300).map(|_| vec![Operation::new(Gate::X, vec![18], vec![])]),
        );
        c.sections.clear();
        app.state.circuit_state.num_timesteps = c.steps.len();
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(256)));
        app.handle_message(Message::RunSimulation);
        while app.advance_molecular_run() {}
        let cs = &app.state.circuit_state;
        assert!(cs.molecular_history.evicted > 0);
        let terminal = cs.molecular_history.len();
        let (ops, expected) = cs.molecular_history.read(terminal).unwrap();
        assert!(expected.iter().any(Option::is_none));
        assert!(app
            .state
            .molecular_run
            .status
            .as_ref()
            .unwrap()
            .contains("Pauli-observable solver needs"));
        let wire = ops[0].qubits[0] as usize;
        let local_column = terminal - cs.display_column_offset() - 1;
        app.handle_message(Message::SelectGateForEditing(wire, local_column));
        assert_eq!(
            app.state.circuit_state.inspected_molecular_step(),
            Some(terminal)
        );
        assert!(app.state.ui_state.show_gate_editor_window);
        assert_eq!(
            app.state
                .simulation_state
                .walkthrough_wire_probabilities()
                .unwrap(),
            expected
        );
    }

    #[test]
    fn run_advances_both_geometries_and_can_be_paused_and_resumed() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(PAIR.into()));
        app.handle_message(Message::RunSimulation);
        while app.state.ui_state.current_timestep < 98 {
            assert!(app.advance_molecular_run());
        }
        let circuit = &app.state.circuit_state.circuit;
        for column in &circuit.steps[50..98] {
            assert_eq!(column.len(), 2);
            assert!(column.iter().all(|op| op.evolution.is_none()));
            assert!(column[0].qubits.iter().all(|q| *q < 152));
            assert!(column[1].qubits.iter().all(|q| *q >= 152));
        }
        let before = app.state.ui_state.current_timestep;
        app.handle_message(Message::CancelMolecularExpansion);
        assert!(!app.advance_molecular_run());
        assert_eq!(app.state.ui_state.current_timestep, before);
        app.handle_message(Message::RunSimulation);
        assert!(app.state.ui_state.current_timestep > before);
        assert!(!app.state.ui_state.show_gate_editor_window);
        app.handle_message(Message::LoadTemplate("bell.json".into()));
        assert!(!app.advance_molecular_run());
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.current_timestep, 2);
    }
}
