use super::site_readout::SiteReadout;
use crate::{messages::Message, state::AppState};
use quantsim_core::{circuits::reversible::ReversibleTable, types::Operation};

fn wire_order(ui: &mut egui::Ui, wires: &[u32]) {
    let bits = wires
        .iter()
        .rev()
        .map(|q| format!("q{q}"))
        .collect::<Vec<_>>()
        .join(" ");
    ui.small(format!("Bit order: {bits} (q{} is the low bit).", wires[0]));
}

fn readout(
    ui: &mut egui::Ui,
    state: &AppState,
    wires: &[u32],
    step: usize,
    messages: &mut Vec<Message>,
) {
    if state.ui_state.current_timestep != step || !state.simulation_state.has_readout() {
        if ui.button("Read this step").clicked() {
            messages.push(Message::ReadInspectorStep(step));
        }
        return;
    }
    ui.separator();
    ui.strong(format!("Circuit probabilities after step {step}"));
    let values = SiteReadout::for_step(&state.circuit_state.circuit, step, &state.simulation_state);
    ui.horizontal_wrapped(|ui| {
        for &wire in wires {
            let value = match values.probability(wire as usize) {
                Some(p) => format!("{:.2}%", p * 100.),
                None if values.depends_on_skip(wire as usize) => "?".to_string(),
                None => "—".to_string(),
            };
            ui.monospace(format!("P(q{wire} = 1) {value}"));
        }
    });
    if wires.iter().any(|&q| values.depends_on_skip(q as usize)) {
        ui.small("? means this wire depends on skipped work.");
    }
}

pub(super) fn show_block(
    ui: &mut egui::Ui,
    state: &AppState,
    row: usize,
    col: usize,
    op: &Operation,
    messages: &mut Vec<Message>,
) -> bool {
    let Some(table) = ReversibleTable::from_operation(op) else {
        return false;
    };
    ui.heading("Reversible function");
    wire_order(ui, &op.qubits);
    let width = op.qubits.len();
    egui::Grid::new("reversible_table")
        .striped(true)
        .show(ui, |ui| {
            ui.strong("Input");
            ui.strong("Output");
            ui.end_row();
            for (x, y) in table.outputs().iter().enumerate() {
                ui.monospace(format!("{x:0width$b}"));
                ui.monospace(format!("{y:0width$b}"));
                ui.end_row();
            }
        });
    if ui.button("Expand into gates").clicked() {
        messages.push(Message::ExpandReversibleFunction { row, column: col });
    }
    readout(ui, state, &op.qubits, col + 1, messages);
    true
}

pub(super) fn show_expanded(
    ui: &mut egui::Ui,
    state: &AppState,
    row: usize,
    col: usize,
    messages: &mut Vec<Message>,
) -> bool {
    let Some(trace) = state.circuit_state.reversible_trace_at(row, col) else {
        return false;
    };
    let part = col - trace.start;
    let total = trace.gates.len();
    ui.heading("Reversible function");
    if let Some(op) = trace.gates[part].first() {
        let action = match op.qubits.as_slice() {
            [t] => format!("X flips q{t}."),
            [c, t] => format!("CNOT flips q{t} when q{c} is 1."),
            [a, b, t] => format!("Toffoli flips q{t} when q{a} and q{b} are both 1."),
            _ => return false,
        };
        ui.label(format!("Gate {} of {total} · {action}", part + 1));
    } else {
        ui.label("Identity · every input passes through in one empty step.");
    }
    if total > 1 {
        ui.horizontal_wrapped(|ui| {
            for (label, next) in [
                ("Previous gate", part.checked_sub(1)),
                ("Next gate", (part + 1 < total).then_some(part + 1)),
            ] {
                if ui
                    .add_enabled(next.is_some(), egui::Button::new(label))
                    .clicked()
                {
                    if let Some(i) = next {
                        let row = trace.gates[i][0].qubits[0] as usize;
                        messages.push(Message::SelectGateForEditing(row, trace.start + i));
                        messages.push(Message::ReadInspectorStep(trace.start + i + 1));
                    }
                }
            }
            let (start, end) = (trace.start + 1, trace.start + total);
            let action = if state.circuit_state.is_folded(start, end) {
                "Show"
            } else {
                "Collapse"
            };
            if ui
                .button(format!("{action} {total} gates in grid"))
                .clicked()
            {
                messages.push(Message::ToggleCircuitFold { start, end });
            }
        });
    }
    wire_order(ui, &trace.wires);
    ui.strong("Basis-state trace");
    if trace.checked_outputs.get().is_none() && ui.button("Check all inputs").on_hover_text(
        "Run the expanded block on each basis input in a separate circuit of up to three wires."
    ).clicked() {
        trace.check_outputs();
    }
    let checked = trace.checked_outputs.get();
    if let Some(outputs) = checked {
        let count = outputs
            .iter()
            .zip(trace.table.outputs())
            .filter(|(actual, expected)| **actual == Some(**expected))
            .count();
        ui.label(format!(
            "{count}/{} inputs match the truth table in the isolated block.",
            outputs.len()
        ));
    }
    let width = trace.wires.len();
    egui::Grid::new("reversible_trace")
        .striped(true)
        .show(ui, |ui| {
            for label in ["Block input", "Before gate", "After gate", "Block output"] {
                ui.strong(label);
            }
            if checked.is_some() {
                ui.strong("Simulated");
            }
            ui.end_row();
            for (x, &out) in trace.table.outputs().iter().enumerate() {
                let before = trace.values_after(x, part);
                let after = trace.values_after(x, part + 1);
                for value in [x, before, after, out] {
                    ui.monospace(format!("{value:0width$b}"));
                }
                if let Some(outputs) = checked {
                    ui.monospace(
                        outputs[x].map_or_else(|| "?".into(), |y| format!("{y:0width$b}")),
                    );
                }
                ui.end_row();
            }
        });
    readout(ui, state, &trace.wires, col + 1, messages);
    true
}
