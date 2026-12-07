//! A read-only view of the same preparation that the circuit editor receives.
use super::{label, AMBER, BG, BLUE, LEFT, PAPER};
use egui::{pos2, vec2, Color32, Rect, Sense, Ui};
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation, Param},
};

fn angle(op: &Operation) -> Option<f32> {
    match (&op.id, op.params.as_slice()) {
        (Gate::Ry, [Param::Scalar(a)]) => Some(*a),
        _ => None,
    }
}

pub(super) fn show(ui: &mut Ui, circuit: &Circuit, reference: &Circuit, step: &mut usize) {
    ui.label(format!(
        "Stretching the bond changes the Ry angles. Δ is the change from {LEFT:.3} Å, in radians."
    ));
    egui::ScrollArea::horizontal()
        .id_salt("water_gates")
        .show(ui, |ui| {
            const COL: f32 = 87.;
            const LEFT_EDGE: f32 = 80.;
            let n = circuit.steps.len();
            let (r, _) =
                ui.allocate_exact_size(vec2(LEFT_EDGE + COL * n as f32 + 7., 116.), Sense::hover());
            let p = ui.painter_at(r);
            p.rect_filled(r, 5., BG);
            let x0 = r.left() + LEFT_EDGE;
            let y = |q: u32| r.top() + 39. + q as f32 * 34.;
            for q in 0..2 {
                let spin = if q == 0 { "α" } else { "β" };
                label(
                    &p,
                    pos2(r.left() + 39., y(q)),
                    format!("q{q}   {spin}   |0>"),
                    14.,
                    PAPER,
                );
                p.line_segment(
                    [pos2(x0 - 6., y(q)), pos2(r.right() - 5., y(q))],
                    (1., PAPER),
                );
            }
            for (i, ops) in circuit.steps.iter().enumerate() {
                let x = x0 + (i as f32 + 0.5) * COL;
                let col =
                    Rect::from_center_size(pos2(x, r.center().y), vec2(COL - 4., r.height() - 5.));
                let resp = ui.interact(col, ui.id().with(i), Sense::click());
                if resp.clicked() {
                    *step = i + 1;
                }
                let active = *step == i + 1;
                let color = if active { AMBER } else { BLUE };
                if active || resp.hovered() || resp.has_focus() {
                    p.rect_stroke(
                        col,
                        3.,
                        (if active { 2. } else { 1. }, color),
                        egui::StrokeKind::Inside,
                    );
                }
                label(&p, pos2(x, r.top() + 12.), format!("{}", i + 1), 12., color);
                for (j, op) in ops.iter().enumerate() {
                    if let Some(a) = angle(op) {
                        let center = pos2(x, y(op.qubits[0]));
                        p.rect_filled(
                            Rect::from_center_size(center, vec2(COL - 12., 24.)),
                            4.,
                            color,
                        );
                        label(&p, center, format!("Ry {a:+.3}"), 13., BG);
                        if let Some(b) = reference
                            .steps
                            .get(i)
                            .and_then(|s| s.get(j))
                            .filter(|b| b.qubits == op.qubits)
                            .and_then(angle)
                        {
                            label(
                                &p,
                                pos2(x, r.bottom() - 13.),
                                format!("Δ {:+.3}", a - b),
                                12.,
                                PAPER,
                            );
                        }
                    } else if let Some(([control], target, Gate::X)) = op.controlled_action() {
                        let c = pos2(x, y(*control));
                        let t = pos2(x, y(target));
                        p.line_segment([c, t], (2., color));
                        p.circle_filled(c, 4.5, color);
                        p.circle_filled(t, 8., BG);
                        p.circle_stroke(t, 8., (2., color));
                        for d in [vec2(6., 0.), vec2(0., 6.)] {
                            p.line_segment([t - d, t + d], (1.5, color));
                        }
                        label(&p, pos2(x, r.bottom() - 13.), "fixed CX", 12., PAPER);
                    } else {
                        for &q in &op.qubits {
                            label(&p, pos2(x, y(q)), &op.id, 13., Color32::WHITE);
                        }
                    }
                }
            }
        });
    if let Some(ops) = step.checked_sub(1).and_then(|i| circuit.steps.get(i)) {
        for op in ops {
            if let Some(a) = angle(op) {
                ui.label(format!(
                    "Gate {step} rotates q{} by {a:+.4} rad, mixing its two orbital choices.",
                    op.qubits[0]
                ));
            } else if let Some(([c], t, Gate::X)) = op.controlled_action() {
                ui.label(format!(
                    "Gate {step} swaps the orbital choices on q{t} wherever q{c} is 1."
                ));
            }
        }
    } else {
        ui.label("Start in |00>. Select a column to see the state after that gate.");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, PointerButton, RawInput, Shape};
    use quantsim_core::ry_preparation::RyPreparation;

    #[test]
    fn clicking_a_rotation_uses_its_bound_angle_and_reference_difference() {
        let reference = RyPreparation::new(&[0.2, 0.4, -0.6]).unwrap();
        let bound = RyPreparation::new(&[0.5, 0.4, -0.6]).unwrap();
        let ctx = egui::Context::default();
        let mut step = 0;
        let mut render = |events| {
            let out = ctx.run(
                RawInput {
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        show(ui, bound.circuit(), reference.circuit(), &mut step);
                    });
                },
            );
            out.shapes
                .into_iter()
                .filter_map(|s| match s.shape {
                    Shape::Text(t) => {
                        Some((t.galley.text().to_owned(), t.pos + t.galley.size() * 0.5))
                    }
                    _ => None,
                })
                .collect::<Vec<_>>()
        };
        let entries = render(vec![]);
        let (_, pos) = entries.iter().find(|(t, _)| t == "Ry +0.500").unwrap();
        assert!(entries.iter().any(|(t, _)| t == "Δ +0.300"));
        assert_eq!(entries.iter().filter(|(t, _)| t == "fixed CX").count(), 2);
        let pointer = |pressed| Event::PointerButton {
            pos: *pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        render(vec![Event::PointerMoved(*pos), pointer(true)]);
        let after = render(vec![pointer(false)]);
        assert!(after
            .iter()
            .any(|(t, _)| t.starts_with("Gate 1 rotates q1 by +0.5000")));
        assert_eq!(step, 1);
    }
}
