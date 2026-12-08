use egui::Ui;
use egui_plot::{Bar, BarChart, GridMark, Plot, PlotPoint, Points, Text};

pub(super) fn show(ui: &mut Ui, page: impl ExactSizeIterator<Item = (usize, Option<f64>)> + Clone) {
    let Some((first, _)) = page.clone().next() else {
        return;
    };
    if page.clone().all(|(_, p)| p.is_none()) {
        ui.label("No computed probabilities on this wire page.");
        return;
    }
    let last = first + page.len() - 1;
    let color = ui.visuals().hyperlink_color;
    let unknown_color = ui.visuals().error_fg_color;
    Plot::new("walkthrough_wire_probabilities")
        .height(150.0)
        .reset()
        .allow_zoom(false)
        .allow_drag(false)
        .allow_scroll(false)
        .allow_axis_zoom_drag(false)
        .allow_boxed_zoom(false)
        .show_x(false)
        .show_y(false)
        .default_x_bounds(first as f64 - 0.6, last as f64 + 0.6)
        .default_y_bounds(-5.0, 102.0)
        .x_axis_formatter(move |tick, _| {
            if tick.value.fract() == 0.0 && (first as f64..=last as f64).contains(&tick.value) {
                format!("q{:.0}", tick.value)
            } else {
                String::new()
            }
        })
        .y_grid_spacer(|_| {
            [0., 50., 100.]
                .map(|value| GridMark {
                    value,
                    step_size: 50.,
                })
                .into()
        })
        .y_axis_formatter(|tick, _| format!("{:.0}%", tick.value))
        .show(ui, |plot| {
            let mut bars = Vec::with_capacity(page.len());
            for (wire, value) in page {
                let x = wire as f64;
                match value {
                    Some(0.0) => plot.points(
                        Points::new(format!("q{wire} · 0%"), vec![[x, 0.0]])
                            .radius(2.5_f32)
                            .color(color),
                    ),
                    Some(p) => bars.push(
                        Bar::new(x, p * 100.0)
                            .name(format!("q{wire} · {:.2}%", p * 100.0))
                            .width(0.72)
                            .fill(color),
                    ),
                    None => plot.text(
                        Text::new(
                            format!("q{wire} · unavailable"),
                            PlotPoint::new(x, 0.0),
                            "?",
                        )
                        .color(unknown_color),
                    ),
                }
            }
            plot.bar_chart(
                BarChart::new("P(1)", bars).element_formatter(Box::new(|bar, _| bar.name.clone())),
            );
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn draws_known_wires_and_distinguishes_unknowns_from_zero() {
        let ctx = egui::Context::default();
        let render = |values: &[Option<f64>]| {
            ctx.run(Default::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    show(ui, (96..96 + values.len()).zip(values.iter().copied()));
                });
            })
            .shapes
        };
        let mixed = render(&[None, Some(0.0), Some(0.25)]);
        let label = |shapes: &[egui::epaint::ClippedShape], text: &str| {
            shapes
                .iter()
                .any(|s| matches!(&s.shape, egui::Shape::Text(t) if t.galley.text() == text))
        };
        assert!(label(&mixed, "?"));
        assert!(mixed
            .iter()
            .any(|s| matches!(&s.shape, egui::Shape::Circle(c) if c.radius == 2.5)));
        assert!(label(
            &render(&[None, None]),
            "No computed probabilities on this wire page."
        ));
    }
}
