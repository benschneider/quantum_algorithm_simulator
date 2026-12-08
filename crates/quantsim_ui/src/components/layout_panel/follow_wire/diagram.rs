use crate::components::site_readout::{probability_color, SiteReadout};
use egui::{vec2, Align2, Color32, FontId, Rect, Sense, Shape, Stroke, StrokeKind, Ui, Vec2};
use quantsim_core::{
    circuit::{Circuit, QubitRole},
    types::{Gate, Operation},
};

pub(super) fn show(
    ui: &mut Ui,
    circuit: &Circuit,
    wire: usize,
    partners: &[usize],
    active: Option<&Operation>,
    readout: SiteReadout<'_>,
) {
    let width = ui.available_width().max(1.0);
    let scale = (width / 225.0).min(1.0);
    let height = match partners.len() {
        0..=2 => 90.0,
        3..=5 => 178.0,
        _ => 215.0,
    } * scale;
    let (canvas, _) = ui.allocate_exact_size(vec2(width, height), Sense::hover());
    let painter = ui.painter_at(canvas);
    let visuals = ui.visuals();
    let surface = visuals.extreme_bg_color;
    painter.rect_filled(canvas, 6, surface);
    let dark = visuals.dark_mode;
    let (amber, lavender, blue) = if dark {
        (
            Color32::from_rgb(255, 198, 100),
            Color32::from_rgb(205, 149, 244),
            Color32::from_rgb(139, 199, 234),
        )
    } else {
        (
            Color32::from_rgb(152, 82, 6),
            Color32::from_rgb(114, 48, 155),
            Color32::from_rgb(31, 103, 148),
        )
    };
    let quiet = visuals.weak_text_color().gamma_multiply(0.65);
    let radius = 20.0 * scale;
    let orbit = vec2(
        (width * 0.5 - radius - 10.0).clamp(0.0, 185.0),
        (height * 0.5 - radius - 8.0).max(0.0),
    );
    let center = canvas.center();
    let role = active.and_then(Operation::controlled_action);
    let nodes =
        std::iter::once((wire, center)).chain(partners.iter().enumerate().map(|(i, &q)| {
            let start = if partners.len() <= 2 {
                0.0
            } else {
                -std::f32::consts::FRAC_PI_2
            };
            let angle = start + std::f32::consts::TAU * i as f32 / partners.len() as f32;
            (
                q,
                center + vec2(orbit.x * angle.cos(), orbit.y * angle.sin()),
            )
        }));
    for (q, pos) in nodes.clone().skip(1) {
        let points = [center, pos];
        if active.is_some_and(|op| op.qubits.contains(&(q as u32))) {
            painter.line_segment(points, Stroke::new(3.0_f32, amber));
        } else {
            painter.extend(Shape::dashed_line(
                &points,
                Stroke::new(1.2_f32, quiet),
                5.0,
                4.0,
            ));
        }
    }
    for (q, pos) in nodes {
        let ancilla = circuit.qubit_roles.get(q) == Some(&Some(QubitRole::Ancilla));
        let p = readout.probability(q);
        let fill = p.map_or(surface, |p| probability_color(p, dark));
        let rect = Rect::from_center_size(pos, Vec2::splat(2.0 * radius));
        let active_here = active.is_some_and(|op| op.qubits.contains(&(q as u32)));
        let draw = |rect: Rect, fill, stroke| {
            if ancilla {
                painter.rect(rect, 4, fill, stroke, StrokeKind::Inside);
            } else {
                painter.circle(rect.center(), rect.width() / 2.0, fill, stroke);
            }
        };
        if active_here {
            draw(
                rect.expand(3.0 * scale),
                surface,
                Stroke::new(1.5_f32, amber),
            );
        }
        draw(
            rect,
            fill,
            Stroke::new(2.0_f32, if ancilla { lavender } else { blue }),
        );
        let ink = if dark {
            Color32::WHITE
        } else {
            Color32::from_rgb(19, 31, 42)
        };
        let name = format!("q{q}");
        let font_size = (59.0 / name.len() as f32).min(14.0) * scale;
        let value = if readout.depends_on_skip(q) {
            Some("?".to_owned())
        } else if ancilla {
            p.map(|p| match p {
                p if p <= 1e-6 => "0".to_owned(),
                p if p >= 1.0 - 1e-6 => "1".to_owned(),
                _ => format!("{:.1}%", p * 100.0),
            })
        } else {
            None
        };
        let text_pos = if let Some(value) = value {
            painter.text(
                pos + vec2(0.0, 8.0 * scale),
                Align2::CENTER_CENTER,
                value,
                FontId::monospace(10.0 * scale),
                ink,
            );
            pos - vec2(0.0, 6.0 * scale)
        } else {
            pos
        };
        painter.text(
            text_pos,
            Align2::CENTER_CENTER,
            &name,
            FontId::monospace(font_size),
            ink,
        );
        // Draw controls and targets from the gate's declared action. A shared
        // SWAP, CZ or overridden matrix has no directional marker.
        if let Some((controls, target, action)) = &role {
            let mark = pos + vec2(0.75, -0.75) * radius;
            let r = 5.5 * scale;
            if controls.contains(&(q as u32)) {
                painter.circle(mark, r, amber, Stroke::new(1.3_f32, surface));
            } else if q == *target as usize && *action == Gate::X {
                let pen = Stroke::new(1.5_f32, amber);
                painter.circle(mark, r + scale, surface, pen);
                for delta in [vec2(r * 0.72, 0.0), vec2(0.0, r * 0.72)] {
                    painter.line_segment([mark - delta, mark + delta], pen);
                }
            }
        }
        ui.interact(
            rect.expand(3.0),
            ui.id().with(("follow_wire_site", q)),
            Sense::hover(),
        )
        .on_hover_ui(|ui| {
            ui.strong(name);
            readout.show_probability(ui, q);
            if let Some(op) = active.filter(|_| active_here) {
                ui.label(op.id.to_string());
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn playback_moves_the_highlight_between_fixed_partners() {
        let ctx = egui::Context::default();
        let mut circuit = Circuit::new(8);
        circuit.qubit_roles[7] = Some(QubitRole::Ancilla);
        let partners = [0, 6, 4, 2];
        let render = |gate, partner| {
            let op = Operation::new(gate, vec![partner, 7], vec![]);
            let output = ctx.run(Default::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    ui.set_width(320.0);
                    show(
                        ui,
                        &circuit,
                        7,
                        &partners,
                        Some(&op),
                        SiteReadout::Unavailable,
                    );
                });
            });
            let mut sites = Vec::new();
            let mut active_link = None;
            let mut small_markers = 0;
            for clipped in output.shapes {
                match clipped.shape {
                    Shape::Text(t) if t.galley.text().starts_with('q') => {
                        sites.push((
                            t.galley.text().to_owned(),
                            t.visual_bounding_rect().center(),
                        ));
                    }
                    Shape::LineSegment { points, stroke } if stroke.width == 3.0 => {
                        assert!(active_link.replace(points).is_none());
                    }
                    Shape::Circle(circle) if circle.radius < 8.0 => small_markers += 1,
                    _ => {}
                }
            }
            (
                sites,
                active_link.expect("one current two-wire gate"),
                small_markers,
            )
        };
        let (sites, first, markers) = render(Gate::CX, 0);
        let (next_sites, second, neutral_markers) = render(Gate::SWAP, 6);
        assert_eq!(sites, next_sites);
        assert_eq!(sites.len(), 5);
        assert_eq!(first[0], second[0]);
        assert_ne!(first[1], second[1]);
        for (wire, endpoint) in [("q0", first[1]), ("q6", second[1])] {
            let center = sites.iter().find(|(name, _)| name == wire).unwrap().1;
            assert!(center.distance(endpoint) < 2.0);
        }
        assert_eq!(markers, 2);
        assert_eq!(neutral_markers, 0);
    }
}
