use crate::{messages::Message, state::AppState};

pub(super) fn show(
    ui: &mut egui::Ui,
    state: &mut AppState,
    row: usize,
    col: usize,
    messages: &mut Vec<Message>,
) -> bool {
    let folds = state.circuit_state.visible_folds();
    let (circuit, Some(block)) = state.circuit_state.circuit_and_block(Some(col)) else {
        return false;
    };
    if row != block.control && !block.work_wires.contains(&row) {
        return false;
    }
    let step = col + 1;
    ui.heading(format!(
        "Multiply by {} modulo {}",
        block.multiplier, block.modulus
    ));
    let bit = block
        .count_wires
        .binary_search(&block.control)
        .expect("verified count wire");
    if let Some((part, total)) = block.elementary_step {
        let Some(gate) = circuit.steps[col]
            .iter()
            .find(|op| op.qubits.contains(&(row as u32)))
        else {
            return false;
        };
        let Some((controls, target, _)) = gate.controlled_action() else {
            return false;
        };
        let action = match controls {
            [c] => format!("CNOT flips q{target} when q{c} is 1."),
            [a, b] => format!("Toffoli flips q{target} when q{a} and q{b} are both 1."),
            _ => return false,
        };
        ui.label(format!("Gate {part} of {total} · {action}"));
        let navigate =
            |ui: &mut egui::Ui, label, next: Option<usize>, messages: &mut Vec<Message>| {
                if ui
                    .add_enabled(next.is_some(), egui::Button::new(label))
                    .clicked()
                {
                    if let Some(next) = next {
                        if let Some(op) = circuit.steps[next].iter().find(|op| {
                            op.qubits
                                .iter()
                                .any(|q| block.work_wires.contains(&(*q as usize)))
                        }) {
                            messages
                                .push(Message::SelectGateForEditing(op.qubits[0] as usize, next));
                            messages.push(Message::ReadInspectorStep(next + 1));
                        }
                    }
                }
            };
        ui.horizontal(|ui| {
            navigate(ui, "Previous gate", (part > 1).then(|| col - 1), messages);
            navigate(ui, "Next gate", (part < total).then_some(col + 1), messages);
            let start = step + 1 - part;
            let end = start + total - 1;
            if !folds
                .iter()
                .any(|&(a, b)| a <= start && end <= b && (a, b) != (start, end))
            {
                let action = if folds.contains(&(start, end)) {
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
            }
        });
    } else {
        ui.label(format!(
            "Step {step} multiplies the work register when q{} is 1.",
            block.control
        ));
        if let Some(n) = block.expansion_len() {
            if ui
                .button(format!("Expand into {n} gates"))
                .on_hover_text(
                    "Replace this block in the circuit with editable CNOT and Toffoli gates.",
                )
                .clicked()
            {
                messages.push(Message::ExpandModularBlock { column: col });
            }
        }
    }
    let id = ui.make_persistent_id(("modular_count", block.modulus));
    let mut count = ui
        .data_mut(|d| d.get_temp::<usize>(id))
        .unwrap_or(1 << bit)
        .min(block.remainders.len() - 1);
    ui.horizontal(|ui| {
        ui.label("Follow count");
        ui.add(egui::DragValue::new(&mut count).range(0..=block.remainders.len() - 1));
        ui.monospace(format!(
            "q{} = {}    work {} → {}",
            block.control,
            (count >> bit) & 1,
            block.incoming_remainders[count],
            block.remainders[count]
        ));
    });
    if block.elementary_step.is_none() && block.incoming_remainders[count] >= block.modulus {
        ui.small("This work value is outside the modulus and passes through unchanged.");
    }
    ui.data_mut(|d| d.insert_temp(id, count));

    let snapshot = state
        .simulation_state
        .modular
        .as_ref()
        .filter(|r| r.step == step && state.ui_state.current_timestep == step);
    let pairs = snapshot.and_then(|r| r.pair_probabilities.as_deref());
    let skipped =
        snapshot.is_some() && pairs.is_none() && state.simulation_state.walkthrough.is_some();
    ui.separator();
    let intermediate = block
        .elementary_step
        .is_some_and(|(part, total)| part < total);
    if intermediate {
        ui.strong("Counts with the same work value");
        ui.small("The work bits can hold temporary values until the last gate completes the multiplication.");
    } else {
        ui.strong("Counts with the same remainder");
    }
    if snapshot.is_none() {
        if ui.button("Read this step").clicked() {
            messages.push(Message::ReadInspectorStep(step));
        }
        ui.weak(format!(
            "Read step {step} to see its simulated probabilities."
        ));
    } else if skipped {
        ui.label("Budget reached. ? means the joint probability depends on a skipped operation.");
        if let Some(walk) = &state.simulation_state.walkthrough {
            if walk.wire_one.iter().any(Option::is_some) {
                ui.collapsing("Available single-wire probabilities", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        for (q, p) in walk.wire_one.iter().enumerate() {
                            if let Some(p) = p {
                                ui.monospace(format!("P(q{q} = 1) {:.2}%", 100. * p));
                            }
                        }
                    });
                });
            }
        }
    } else if pairs.is_none() {
        ui.weak("Joint probabilities are unavailable for this readout.");
    }
    ui.small("Counts follow the gate rules. Each probability sums the simulated count and work-register pairs in its row.");
    let counts_width = (ui.available_width() - 160.).clamp(105., 300.);
    egui::ScrollArea::vertical()
        .id_salt("modular_rows")
        .max_height(230.)
        .show(ui, |ui| {
            egui::Grid::new("count_remainders")
                .striped(true)
                .show(ui, |ui| {
                    ui.strong(if intermediate {
                        "Work value"
                    } else {
                        "Remainder"
                    });
                    ui.strong("Counts");
                    ui.strong("Simulated P");
                    ui.end_row();
                    for (remainder, counts) in block.groups() {
                        ui.monospace(remainder.to_string());
                        let labels = counts
                            .iter()
                            .map(usize::to_string)
                            .collect::<Vec<_>>()
                            .join(", ");
                        ui.vertical(|ui| {
                            ui.set_max_width(counts_width);
                            ui.add(egui::Label::new(labels).wrap());
                        });
                        if let Some(p) = pairs {
                            let total: f64 = counts.iter().map(|&x| p[x]).sum();
                            ui.monospace(format!("{:.4}%", 100. * total));
                        } else {
                            ui.monospace(if skipped { "?" } else { "—" });
                        }
                        ui.end_row();
                    }
                });
        });
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::QCSimApp;

    fn labels(app: &mut QCSimApp, column: usize) -> Vec<String> {
        let frame = egui::Context::default().run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                assert!(show(
                    ui,
                    &mut app.state,
                    column - 1,
                    column,
                    &mut app.messages
                ));
            });
        });
        frame
            .shapes
            .into_iter()
            .filter_map(|s| match s.shape {
                egui::Shape::Text(t) => Some(t.galley.text().to_owned()),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn arithmetic_groups_survive_skips_and_only_the_selected_step_supplies_probabilities() {
        for (modulus, last, counts, chance) in [
            (15, 3, "0, 4, 8, 12", "25.0000%"),
            (221, 7, "0, 24, 48", "4.6875%"),
        ] {
            let mut app = QCSimApp::default();
            app.handle_message(Message::LoadTemplate(format!(
                "period_finding_{modulus}.json"
            )));
            let col = last - 1;
            for (budget, step, expected) in [
                (None, 1, "—"),
                (None, last, chance),
                (Some(512), last, chance),
                (Some(1), last, "?"),
                (Some(1), last + 1, "—"),
            ] {
                app.handle_message(Message::SetWalkthroughBudgetKiB(budget));
                app.handle_message(Message::ReadInspectorStep(step));
                assert_eq!(app.state.ui_state.error_message, None);
                let text = labels(&mut app, col);
                for label in [counts, expected] {
                    assert!(
                        text.iter().any(|v| v == label),
                        "N={modulus} step={step}: {text:?}"
                    );
                }
                if expected == "?" || expected == "—" {
                    assert!(!text.iter().any(|s| s.ends_with('%')));
                }
            }
        }
    }
}
