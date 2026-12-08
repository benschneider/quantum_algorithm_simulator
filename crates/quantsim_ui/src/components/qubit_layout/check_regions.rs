use egui::{pos2, vec2, Align2, Color32, FontId, Painter, Pos2, Shape, Stroke, Ui};
use quantsim_core::circuit::{CheckBasis, CheckRegion, QubitLayout};

fn style(basis: &CheckBasis, dark: bool) -> (&'static str, Color32) {
    match (basis, dark) {
        (CheckBasis::X, true) => ("X", Color32::from_rgb(255, 144, 132)),
        (CheckBasis::Y, true) => ("Y", Color32::from_rgb(100, 213, 147)),
        (CheckBasis::Z, true) => ("Z", Color32::from_rgb(121, 185, 255)),
        (CheckBasis::X, false) => ("X", Color32::from_rgb(169, 51, 50)),
        (CheckBasis::Y, false) => ("Y", Color32::from_rgb(23, 115, 68)),
        (CheckBasis::Z, false) => ("Z", Color32::from_rgb(38, 96, 171)),
    }
}

pub(in crate::components) fn legend(
    ui: &mut Ui,
    layout: &QubitLayout,
    regions: &[CheckRegion],
    step: usize,
) {
    ui.horizontal_wrapped(|ui| {
        ui.menu_button("Check regions", |ui| {
            let mut active = regions
                .iter()
                .filter(|r| (r.start..=r.end).contains(&step))
                .peekable();
            if active.peek().is_none() {
                ui.weak(format!("No active checks at step {step}."));
                return;
            }
            let source = if layout
                .check_regions
                .iter()
                .any(|r| (r.start..=r.end).contains(&step))
            {
                "Authored"
            } else {
                "Gate-derived"
            };
            ui.strong(format!("{source} · Step {step}"));
            egui::ScrollArea::vertical()
                .max_height(210.0)
                .show(ui, |ui| {
                    ui.set_max_width(260.0);
                    for region in active {
                        let (label, color) = style(&region.basis, ui.visuals().dark_mode);
                        ui.horizontal_wrapped(|ui| {
                            ui.colored_label(color, format!("{label} check"));
                            for wire in &region.wires {
                                ui.monospace(format!("q{wire}"));
                            }
                        });
                    }
                });
        })
        .response
        .on_hover_text("Show the exact wires in each check at this step.");
        for basis in [CheckBasis::X, CheckBasis::Y, CheckBasis::Z] {
            let (label, color) = style(&basis, ui.visuals().dark_mode);
            ui.colored_label(color, label);
        }
    });
}

// The convex hull of padded sites also gives a narrow band for two collinear sites.
// This keeps the outline attached to its wires when the student rearranges the layout.
fn outline(sites: impl Iterator<Item = Pos2>, radius: f32) -> Vec<Pos2> {
    let mut points = Vec::new();
    for p in sites {
        let d = radius * 0.42;
        for (x, y) in [
            (-radius, -d),
            (-d, -radius),
            (d, -radius),
            (radius, -d),
            (radius, d),
            (d, radius),
            (-d, radius),
            (-radius, d),
        ] {
            points.push(pos2(p.x + x, p.y + y));
        }
    }
    points.sort_unstable_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    points.dedup();
    if points.len() < 3 {
        return points;
    }
    let half = |points: &mut dyn Iterator<Item = &Pos2>| {
        let mut chain: Vec<Pos2> = Vec::new();
        for &p in points {
            while let [.., a, b] = chain.as_slice() {
                let ab = *b - *a;
                let bp = p - *b;
                if ab.x * bp.y > ab.y * bp.x {
                    break;
                }
                chain.pop();
            }
            chain.push(p);
        }
        chain.pop(); // The other half supplies this endpoint.
        chain
    };
    let mut hull = half(&mut points.iter());
    hull.extend(half(&mut points.iter().rev()));
    hull
}

pub(super) fn paint(ui: &Ui, region: &CheckRegion, centers: &[Pos2], zoom: f32) {
    let sites = region.wires.iter().filter_map(|&w| centers.get(w).copied());
    paint_projected(ui, ui.painter(), &region.basis, sites, 26.0 * zoom, zoom);
}

pub(in crate::components) fn paint_projected(
    ui: &Ui,
    painter: &Painter,
    basis: &CheckBasis,
    sites: impl Iterator<Item = Pos2>,
    radius: f32,
    zoom: f32,
) {
    let hull = outline(sites, radius);
    if hull.len() < 3 {
        return;
    }
    let (label, color) = style(basis, ui.visuals().dark_mode);
    // A badge on the perimeter leaves the centre free for an extraction ancilla.
    let (a, b) = hull
        .iter()
        .zip(hull.iter().cycle().skip(1))
        .max_by(|(a, b), (c, d)| a.distance_sq(**b).total_cmp(&c.distance_sq(**d)))
        .unwrap();
    let badge = a.lerp(*b, 0.32);
    painter.add(Shape::convex_polygon(
        hull,
        color.gamma_multiply(0.17),
        Stroke::new(1.6 * zoom, color),
    ));
    let font = FontId::monospace((13.0 * zoom).max(1.0));
    let rect = egui::Rect::from_center_size(badge, vec2(17.0, 17.0) * zoom);
    painter.rect_filled(rect, 3.0 * zoom, ui.visuals().panel_fill);
    painter.text(badge, Align2::CENTER_CENTER, label, font, color);
}

#[cfg(test)]
mod tests {
    use super::super::{draw_map, SiteReadout};
    use super::*;
    use quantsim_core::circuits::load_template;

    #[test]
    fn check_menu_lists_only_the_active_support_and_identifies_its_source() {
        let layout = QubitLayout::grid(4);
        let regions = [
            CheckRegion {
                basis: CheckBasis::X,
                wires: vec![0, 3],
                start: 1,
                end: 1,
            },
            CheckRegion {
                basis: CheckBasis::Z,
                wires: vec![1, 2],
                start: 2,
                end: 2,
            },
        ];
        let ctx = egui::Context::default();
        let render = |events| {
            ctx.run(
                egui::RawInput {
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| legend(ui, &layout, &regions, 1));
                },
            )
        };
        let origin = render(vec![])
            .shapes
            .into_iter()
            .find_map(|clipped| match clipped.shape {
                Shape::Text(t) if t.galley.job.text == "Check regions" => {
                    Some(t.pos + t.galley.size() * 0.5)
                }
                _ => None,
            })
            .unwrap();
        for pressed in [true, false] {
            render(vec![
                egui::Event::PointerMoved(origin),
                egui::Event::PointerButton {
                    pos: origin,
                    button: egui::PointerButton::Primary,
                    pressed,
                    modifiers: egui::Modifiers::NONE,
                },
            ]);
        }
        let labels: Vec<_> = render(vec![])
            .shapes
            .into_iter()
            .filter_map(|clipped| match clipped.shape {
                Shape::Text(t) => Some(t.galley.job.text.clone()),
                _ => None,
            })
            .collect();
        for label in ["Gate-derived · Step 1", "X check", "q0", "q3"] {
            assert!(labels.iter().any(|s| s == label), "{labels:?}");
        }
        assert!(labels.iter().all(|s| s != "q1" && s != "q2"));
    }

    #[test]
    fn a_y_region_has_a_green_outline_and_a_letter() {
        let ctx = egui::Context::default();
        let frame = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                paint(
                    ui,
                    &CheckRegion {
                        basis: CheckBasis::Y,
                        wires: vec![0, 1],
                        start: 1,
                        end: 1,
                    },
                    &[pos2(40., 40.), pos2(100., 100.)],
                    1.,
                );
            });
        });
        assert!(frame
            .shapes
            .iter()
            .any(|s| matches!(&s.shape, Shape::Text(t) if t.galley.job.text == "Y")));
        assert!(frame.shapes.iter().any(|s| matches!(&s.shape, Shape::Path(p) if p.fill.g() > p.fill.r() && p.fill.g() > p.fill.b())));
    }

    #[test]
    fn surgery_shows_the_two_seam_bands_merged_check_and_split_edges() {
        let circuit = load_template("error_correction_lattice_surgery").unwrap();
        let layout = circuit.layout.as_ref().unwrap();
        let inferred = circuit.infer_check_regions();
        let ctx = egui::Context::default();
        for dark in [false, true] {
            ctx.set_visuals(if dark {
                egui::Visuals::dark()
            } else {
                egui::Visuals::light()
            });
            for (step, xs, zs) in [
                (3, 0, 0),
                (5, 0, 2),
                (11, 1, 0),
                (13, 0, 2),
                (17, 2, 0),
                (21, 0, 0),
            ] {
                let frame = ctx.run(egui::RawInput::default(), |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        draw_map(
                            ui,
                            &circuit,
                            (
                                layout,
                                super::super::regions_at_step(layout, &inferred, step),
                            ),
                            step,
                            &mut None,
                            SiteReadout::Unavailable,
                        );
                    });
                });
                for (basis, expected) in
                    [(CheckBasis::X, xs), (CheckBasis::Y, 0), (CheckBasis::Z, zs)]
                {
                    let fill = style(&basis, dark).1.gamma_multiply(0.17);
                    let count = frame
                        .shapes
                        .iter()
                        .filter(|s| matches!(&s.shape, Shape::Path(p) if p.fill == fill))
                        .count();
                    assert_eq!(count, expected, "step {step} {basis:?}, dark={dark}");
                }
            }
        }
    }
}
