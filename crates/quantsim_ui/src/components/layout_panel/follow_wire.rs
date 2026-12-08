use super::SiteReadout;
use crate::messages::Message;
use egui::Ui;
use quantsim_core::{circuit::Circuit, types::Operation};
use std::{collections::HashSet, ops::Range};

mod diagram;

const STEPS_PER_WINDOW: usize = 8;
const PARTNERS_PER_PAGE: usize = 8;

/// Use stable windows inside an authored section so nodes stay put during playback.
fn columns(circuit: &Circuit, step: usize) -> Range<usize> {
    let column = step.saturating_sub(1);
    let mut range = 0..circuit.steps.len();
    for section in circuit.sections.iter().filter(|s| !s.automatic) {
        if section.end <= column {
            range.start = section.end;
        } else if section.start > column + 1 {
            range.end = section.start - 1;
            break;
        } else {
            range = section.start - 1..section.end;
            break;
        }
    }
    let start =
        range.start + column.saturating_sub(range.start) / STEPS_PER_WINDOW * STEPS_PER_WINDOW;
    start.min(range.end)..(start + STEPS_PER_WINDOW).min(range.end)
}

pub(super) fn show(
    ui: &mut Ui,
    circuit: &Circuit,
    step: usize,
    selected: &mut Option<usize>,
    readout: SiteReadout<'_>,
    messages: &mut Vec<Message>,
) {
    if circuit.num_qubits == 0 {
        return;
    }
    let wire = selected.get_or_insert(0);
    *wire = (*wire).min(circuit.num_qubits - 1);
    let window = columns(circuit, step);
    ui.horizontal_wrapped(|ui| {
        ui.label("Follow");
        ui.add(
            egui::DragValue::new(wire)
                .prefix("q")
                .range(0..=circuit.num_qubits - 1),
        )
        .on_hover_text("Drag or enter a wire number.");
        readout.show_probability(ui, *wire);
        if window.len() > 1 {
            ui.weak(format!("Steps {}–{}", window.start + 1, window.end));
        }
    });
    let wire = *wire;
    let mut events = Vec::new();
    let mut partners = Vec::new();
    let mut seen = HashSet::new();
    let mut active = None;
    for col in window {
        let Some(op) = circuit.steps[col]
            .iter()
            .find(|op| op.qubits.contains(&(wire as u32)))
        else {
            continue;
        };
        events.push((col + 1, op));
        if col + 1 == step {
            active = Some(op);
        }
        for &q in &op.qubits {
            let q = q as usize;
            if q != wire && q < circuit.num_qubits && seen.insert(q) {
                partners.push(q);
            }
        }
    }
    let mut page = 1;
    let pages = partners.len().div_ceil(PARTNERS_PER_PAGE);
    if pages > 1 {
        let id = ui
            .id()
            .with(("partner_page", wire, events.first().map(|e| e.0)));
        page = ui
            .data(|d| d.get_temp::<usize>(id).unwrap_or(1))
            .clamp(1, pages);
        ui.horizontal(|ui| {
            ui.label("Partners");
            ui.add(egui::DragValue::new(&mut page).range(1..=pages));
            ui.label(format!("of {pages} pages"));
        });
        ui.data_mut(|d| d.insert_temp(id, page));
    }
    let from = (page - 1) * PARTNERS_PER_PAGE;
    diagram::show(
        ui,
        circuit,
        wire,
        &partners[from..(from + PARTNERS_PER_PAGE).min(partners.len())],
        active,
        readout,
    );
    if events.is_empty() {
        ui.weak(format!("No gates on q{wire} in these steps."));
        return;
    }
    ui.horizontal_wrapped(|ui| {
        for (t, op) in events {
            let label = step_label(t, op, wire);
            if ui
                .selectable_label(t == step, label)
                .on_hover_text(format!(
                    "{} on q{wire} at step {t}",
                    op.name.as_deref().unwrap_or(&op.id.to_string())
                ))
                .clicked()
            {
                messages.push(Message::ReadInspectorStep(t));
            }
        }
    });
}

fn step_label(t: usize, op: &Operation, wire: usize) -> String {
    if let [a, b] = op.qubits.as_slice() {
        let partner = if *a as usize == wire { b } else { a };
        format!("{t} · q{partner}")
    } else {
        format!("{t} · {}", op.id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use quantsim_core::circuits::load_template;

    #[test]
    fn single_step_section_shows_the_selected_wires_readout_without_hover() {
        let circuit = load_template("ising_chain_1000").unwrap();
        let probabilities = [Some(0.14644661), None, Some(0.0)];
        let ctx = egui::Context::default();
        for (wire, expected) in [
            (0, "P(1) = 14.64%"),
            (1, "P(1) = ? · Depends on skipped work"),
            (2, "P(1) = 0.00%"),
        ] {
            let frame = ctx.run(Default::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    show(
                        ui,
                        &circuit,
                        9,
                        &mut Some(wire),
                        SiteReadout::Walkthrough(&probabilities),
                        &mut Vec::new(),
                    );
                });
            });
            let labels: Vec<_> = frame
                .shapes
                .iter()
                .filter_map(|shape| match &shape.shape {
                    egui::Shape::Text(text) => Some(text.galley.text()),
                    _ => None,
                })
                .collect();
            assert!(labels.contains(&expected));
            assert!(!labels.contains(&"Steps 9–9"));
        }
    }

    #[test]
    fn playback_keeps_the_entire_steane_check_in_view() {
        let circuit = load_template("error_correction_steane").unwrap();
        for step in 9..=12 {
            assert_eq!(columns(&circuit, step), 8..12);
        }
        assert_eq!(columns(&circuit, 13), 12..18);
        assert_eq!(columns(&circuit, 0), 0..2);
    }
}
