use crate::{
    messages::Message,
    state::{ui_state::ReversibleDraft, AppState},
};
use quantsim_core::circuits::reversible::ReversibleTable;

impl ReversibleDraft {
    fn new(width: usize, after_step: usize) -> Self {
        let mut draft = Self {
            first_wire: 0,
            width: width.min(2),
            after_step,
            xor_target: false,
            rows: Vec::new(),
        };
        draft.reset_rows();
        draft
    }

    fn reset_rows(&mut self) {
        // Start with X, CNOT or Toffoli, depending on the number of wires.
        let target = 1 << (self.width - 1);
        if self.xor_target {
            self.rows = (0..target).map(|x| usize::from(x == target - 1)).collect();
        } else {
            self.rows = (0..2 * target)
                .map(|x| {
                    if x & (target - 1) == target - 1 {
                        x ^ target
                    } else {
                        x
                    }
                })
                .collect();
        }
    }

    fn outputs(&self) -> Vec<usize> {
        if !self.xor_target {
            return self.rows.clone();
        }
        let target = self.rows.len();
        (0..2 * target)
            .map(|x| x ^ (self.rows[x & (target - 1)] * target))
            .collect()
    }
}

pub(super) fn button(ui: &mut egui::Ui, state: &mut AppState) {
    let width = state.circuit_state.circuit.num_qubits;
    if ui
        .add_enabled(width > 0, egui::Button::new("Reversible function…"))
        .on_hover_text("Build an editable gate from a truth table")
        .clicked()
    {
        state.ui_state.reversible_draft =
            Some(ReversibleDraft::new(width, state.ui_state.current_timestep));
    }
}

pub(crate) fn show(ctx: &egui::Context, state: &mut AppState, messages: &mut Vec<Message>) {
    let Some(draft) = &mut state.ui_state.reversible_draft else {
        return;
    };
    let circuit = &state.circuit_state.circuit;
    let max_width = circuit.num_qubits.min(3);
    if max_width == 0 {
        state.ui_state.reversible_draft = None;
        return;
    }
    let dialog = egui::Modal::new(egui::Id::new("reversible_function_builder")).show(ctx, |ui| {
        ui.heading("Reversible function");
        let previous = (draft.width, draft.xor_target);
        draft.width = draft.width.min(max_width);
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut draft.xor_target, false, "In place");
            ui.add_enabled_ui(max_width >= 2, |ui| {
                if ui
                    .selectable_value(&mut draft.xor_target, true, "XOR into target")
                    .clicked()
                {
                    draft.width = draft.width.max(2);
                }
            });
        });
        draft.xor_target &= max_width >= 2;
        egui::Grid::new("reversible_fields").show(ui, |ui| {
            ui.label("Wires");
            ui.horizontal(|ui| {
                let min_width = if draft.xor_target { 2 } else { 1 };
                for n in min_width..=max_width {
                    ui.selectable_value(&mut draft.width, n, n.to_string());
                }
            });
            ui.end_row();
            ui.label("First wire");
            draft.first_wire = draft.first_wire.min(circuit.num_qubits - draft.width);
            ui.add(
                egui::DragValue::new(&mut draft.first_wire)
                    .prefix("q")
                    .range(0..=circuit.num_qubits - draft.width),
            );
            ui.end_row();
            ui.label("After step");
            draft.after_step = draft.after_step.min(circuit.steps.len());
            ui.add(egui::DragValue::new(&mut draft.after_step).range(0..=circuit.steps.len()));
            ui.end_row();
        });
        if previous != (draft.width, draft.xor_target) {
            draft.reset_rows();
        }
        let bits = draft.width - usize::from(draft.xor_target);
        let order = (draft.first_wire..draft.first_wire + bits)
            .rev()
            .map(|q| format!("q{q}"))
            .collect::<Vec<_>>()
            .join(" ");
        if draft.xor_target {
            ui.label(format!(
                "Read {order} from left to right. Flip q{} when f(input) is 1.",
                draft.first_wire + bits
            ));
        } else {
            ui.label(format!(
                "Read {order} from left to right. Use each output once."
            ));
        }
        egui::ScrollArea::vertical()
            .id_salt("function_rows")
            .max_height((ctx.screen_rect().height() - 225.).clamp(70., 300.))
            .show(ui, |ui| {
                egui::Grid::new("truth_table").striped(true).show(ui, |ui| {
                    ui.strong("Input");
                    ui.strong(if draft.xor_target {
                        "f(input)"
                    } else {
                        "Output"
                    });
                    ui.end_row();
                    for (input, output) in draft.rows.iter_mut().enumerate() {
                        ui.monospace(format!("{input:0bits$b}"));
                        if draft.xor_target {
                            let mut flip = *output == 1;
                            ui.checkbox(&mut flip, output.to_string());
                            *output = usize::from(flip);
                        } else {
                            egui::ComboBox::from_id_salt(("function_output", input))
                                .width(64.)
                                .selected_text(format!("{output:0bits$b}"))
                                .show_ui(ui, |ui| {
                                    for y in 0..(1 << bits) {
                                        ui.selectable_value(output, y, format!("{y:0bits$b}"));
                                    }
                                });
                        }
                        ui.end_row();
                    }
                });
            });
        let outputs = draft.outputs();
        let validation = ReversibleTable::new(outputs.clone());
        if let Err(error) = &validation {
            ui.colored_label(ui.visuals().error_fg_color, error);
        }
        ui.horizontal(|ui| {
            if ui
                .add_enabled(validation.is_ok(), egui::Button::new("Insert block"))
                .clicked()
            {
                let wires = (draft.first_wire..draft.first_wire + draft.width)
                    .map(|q| q as u32)
                    .collect();
                messages.push(Message::InsertReversibleFunction {
                    after_step: draft.after_step,
                    wires,
                    outputs,
                });
                return true;
            }
            ui.button("Cancel").clicked()
        })
        .inner
    });
    if dialog.inner || dialog.should_close() {
        state.ui_state.reversible_draft = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::QCSimApp;
    use egui::{Context, Event, Modifiers, PointerButton, RawInput};

    #[test]
    fn every_boolean_table_preserves_inputs_and_xors_either_target_state() {
        for input_bits in [1, 2] {
            let target = 1 << input_bits;
            let mut draft = ReversibleDraft::new(input_bits + 1, 0);
            draft.width = input_bits + 1;
            draft.xor_target = true;
            for function in 0..1 << target {
                draft.rows = (0..target).map(|x| (function >> x) & 1).collect();
                let outputs = draft.outputs();
                assert!(ReversibleTable::new(outputs.clone()).is_ok());
                for (input, &output) in outputs.iter().enumerate() {
                    let x = input % target;
                    assert_eq!(x, output % target);
                    assert_eq!(output / target, (input / target) ^ draft.rows[x]);
                }
            }
        }
    }

    #[test]
    fn compact_palette_checks_permutation_and_inserts_edited_boolean_table() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::ChangeQubits(4));
        app.state.ui_state.current_timestep = 4;
        let ctx = Context::default();
        let render = |app: &mut QCSimApp, events| {
            ctx.run(
                RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        egui::vec2(600.0, 700.0),
                    )),
                    events,
                    ..Default::default()
                },
                |ctx| crate::ui::central_panel::render(&mut app.state, ctx, &mut app.messages),
            )
        };
        let click = |app: &mut QCSimApp, label: &str| {
            render(app, vec![]);
            let pos = render(app, vec![])
                .shapes
                .iter()
                .rev()
                .find_map(|shape| match &shape.shape {
                    egui::Shape::Text(text) if text.galley.text() == label => {
                        Some(text.visual_bounding_rect().center())
                    }
                    _ => None,
                })
                .unwrap_or_else(|| panic!("Missing {label}"));
            let mut events = vec![Event::PointerMoved(pos)];
            events.extend([true, false].map(|pressed| Event::PointerButton {
                pos,
                pressed,
                button: PointerButton::Primary,
                modifiers: Modifiers::NONE,
            }));
            render(app, events);
        };
        click(&mut app, "Gates");
        click(&mut app, "Reversible function…");
        let draft = app.state.ui_state.reversible_draft.as_mut().unwrap();
        assert_eq!((draft.after_step, draft.width), (4, 2));
        assert_eq!(draft.rows, [0, 3, 2, 1]);
        draft.rows[1] = 0;
        click(&mut app, "Insert block");
        assert!(app.state.ui_state.reversible_draft.is_some());
        assert!(app.messages.is_empty());
        click(&mut app, "XOR into target");
        click(&mut app, "3");
        // Only the last function value is set in the default AND table.
        click(&mut app, "1");
        assert_eq!(
            app.state.ui_state.reversible_draft.as_ref().unwrap().rows,
            [0; 4]
        );
        click(&mut app, "Insert block");
        assert!(app.state.ui_state.reversible_draft.is_none());
        assert!(matches!(app.messages.as_slice(),
            [Message::InsertReversibleFunction{ after_step: 4, wires, outputs }]
            if wires == &[0,1,2] && outputs == &[0,1,2,3,4,5,6,7]));
    }
}
