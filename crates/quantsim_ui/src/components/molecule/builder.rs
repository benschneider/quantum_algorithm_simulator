//! Planar nuclear positions in ångström, edited independently of the circuit.
use super::{
    label,
    model::{Atom, Element, MAX_ORBITALS},
    AMBER, BG, BLUE, GRID, PAPER,
};
use egui::{pos2, vec2, Color32, Pos2, Sense, Ui};
use std::collections::BTreeMap;

const INITIAL_HALF_HEIGHT: f64 = 1.6;

#[derive(Debug)]
pub(super) struct Builder {
    pub(super) atoms: Vec<Atom>,
    pub(super) charge: i32,
    element: Element,
    selected: Option<usize>,
    drag_offset: Option<[f64; 2]>,
    center: [f64; 2],
    half_height: f64,
}

impl Default for Builder {
    fn default() -> Self {
        Self {
            atoms: [-0.37, 0.37]
                .map(|x| Atom {
                    element: Element::H,
                    xy: [x, 0.],
                })
                .into(),
            charge: 0,
            element: Element::H,
            selected: Some(1),
            drag_offset: None,
            center: [0., 0.],
            half_height: INITIAL_HALF_HEIGHT,
        }
    }
}

impl Builder {
    pub(super) fn title(&self) -> String {
        let mut counts = BTreeMap::new();
        for atom in &self.atoms {
            *counts.entry(atom.element.symbol()).or_insert(0usize) += 1;
        }
        let mut formula = String::new();
        // Hill order puts carbon and hydrogen first in carbon compounds.
        let carbon = counts.contains_key("C");
        let mut append = |symbol: &str, count: usize| {
            formula.push_str(symbol);
            if count > 1 {
                formula.push_str(&count.to_string());
            }
        };
        if carbon {
            for symbol in ["C", "H"] {
                if let Some(count) = counts.remove(symbol) {
                    append(symbol, count);
                }
            }
        }
        for (symbol, count) in counts {
            append(symbol, count);
        }
        if formula.is_empty() {
            return "Empty geometry".into();
        }
        if self.charge != 0 {
            formula.push_str(&format!(" (charge {:+})", self.charge));
        }
        formula
    }

    fn orbital_count(&self) -> usize {
        self.atoms.iter().map(|a| a.element.orbitals()).sum()
    }

    fn place(&mut self, xy: [f64; 2]) -> bool {
        if self.orbital_count() + self.element.orbitals() > MAX_ORBITALS {
            return false;
        }
        self.atoms.push(Atom {
            element: self.element,
            xy,
        });
        self.selected = Some(self.atoms.len() - 1);
        true
    }

    fn fit(&mut self, aspect: f64) {
        let Some(first) = self.atoms.first() else {
            return;
        };
        let (mut lo, mut hi) = (first.xy, first.xy);
        for atom in &self.atoms {
            for i in 0..2 {
                lo[i] = lo[i].min(atom.xy[i]);
                hi[i] = hi[i].max(atom.xy[i]);
            }
        }
        self.center = [(lo[0] + hi[0]) * 0.5, (lo[1] + hi[1]) * 0.5];
        self.half_height = (0.65 * (hi[1] - lo[1]).max((hi[0] - lo[0]) / aspect)).max(1.0);
    }

    pub(super) fn show(&mut self, ui: &mut Ui) -> bool {
        let mut changed = false;
        ui.heading("Geometry");
        ui.horizontal_wrapped(|ui| {
            ui.label("Place atom");
            egui::ComboBox::from_id_salt("element")
                .width(54.)
                .selected_text(self.element.symbol())
                .show_ui(ui, |ui| {
                    for &element in Element::ALL {
                        ui.selectable_value(&mut self.element, element, element.symbol());
                    }
                });
            if ui.button("Reset H₂").clicked() {
                let default = Self::default();
                changed |= self.charge != 0 || self.atoms != default.atoms;
                *self = default;
            }
            if ui
                .add_enabled(!self.atoms.is_empty(), egui::Button::new("Clear"))
                .clicked()
            {
                self.atoms.clear();
                self.selected = None;
                self.drag_offset = None;
                self.charge = 0;
                self.center = [0., 0.];
                self.half_height = INITIAL_HALF_HEIGHT;
                changed = true;
            }
        });
        let width = ui.available_width().max(1.);
        let height = (width * 0.55).clamp(168., 280.);
        let (response, painter) = ui.allocate_painter(vec2(width, height), Sense::click_and_drag());
        let rect = response.rect;
        let scale = rect.height() / (2. * self.half_height as f32);
        let center = self.center;
        let to_screen = |xy: [f64; 2]| {
            rect.center() + vec2((xy[0] - center[0]) as f32, (center[1] - xy[1]) as f32) * scale
        };
        let to_plane = |pos: Pos2| {
            let delta = (pos - rect.center()) / scale;
            [
                center[0] + f64::from(delta.x),
                center[1] - f64::from(delta.y),
            ]
        };
        let hit = |atoms: &[Atom], pos: Pos2| {
            atoms
                .iter()
                .enumerate()
                .rev()
                .filter_map(|(i, atom)| {
                    let distance = to_screen(atom.xy).distance(pos);
                    (distance <= 17.).then_some((i, distance))
                })
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(i, _)| i)
        };

        if response.drag_started() {
            self.drag_offset = None;
            if let Some(start) = ui.input(|i| i.pointer.press_origin()) {
                self.selected = hit(&self.atoms, start);
                if let Some(i) = self.selected {
                    let at = to_plane(start);
                    self.drag_offset =
                        Some([self.atoms[i].xy[0] - at[0], self.atoms[i].xy[1] - at[1]]);
                }
            }
        }
        if response.dragged() || response.drag_stopped() {
            if let (Some(i), Some(offset), Some(pos)) = (
                self.selected,
                self.drag_offset,
                response.interact_pointer_pos(),
            ) {
                let at = to_plane(rect.clamp(pos));
                let xy = [at[0] + offset[0], at[1] + offset[1]];
                if self.atoms[i].xy != xy {
                    self.atoms[i].xy = xy;
                    changed = true;
                }
            }
        }
        if response.drag_stopped() {
            self.drag_offset = None;
        }
        if response.clicked() {
            if let Some(pos) = response.interact_pointer_pos() {
                if let Some(i) = hit(&self.atoms, pos) {
                    self.selected = Some(i);
                } else {
                    changed |= self.place(to_plane(pos));
                }
            }
        }

        painter.rect_filled(rect, 4., BG);
        let nearest = self.selected.and_then(|i| {
            self.atoms
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .map(|(j, other)| (j, self.atoms[i].distance(other)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(j, distance)| (i, j, distance))
        });
        if let Some((i, j, _)) = nearest {
            painter.line_segment(
                [to_screen(self.atoms[i].xy), to_screen(self.atoms[j].xy)],
                (1., AMBER),
            );
        }
        let radius = 13.;
        for (i, atom) in self.atoms.iter().enumerate() {
            let pos = to_screen(atom.xy);
            let color = match atom.element {
                Element::H => PAPER,
                Element::O => Color32::from_rgb(233, 131, 108),
                Element::N => BLUE,
                _ => Color32::from_rgb(161, 199, 172),
            };
            painter.circle_filled(pos, radius, color);
            label(&painter, pos, atom.element.symbol(), 15., BG);
            if self.selected == Some(i) {
                painter.circle_stroke(pos, radius + 3., (2., AMBER));
            }
        }
        // Scale bar stays readable after fitting geometries of different sizes.
        let distance = 10f32.powf((width * 0.24 / scale).log10().floor());
        let start = pos2(rect.left() + 12., rect.bottom() - 10.);
        painter.line_segment(
            [start, start + vec2(distance * scale, 0.)],
            (2., GRID.gamma_multiply(2.)),
        );
        painter.text(
            start - vec2(0., 2.),
            egui::Align2::LEFT_BOTTOM,
            format!("{distance} Å"),
            egui::FontId::proportional(11.),
            PAPER,
        );

        ui.label("Click empty space to place an atom. Click or drag an atom to select or move it.");
        if self.orbital_count() + self.element.orbitals() > MAX_ORBITALS {
            ui.weak(format!(
                "Adding {} would exceed the {MAX_ORBITALS}-orbital limit.",
                self.element.symbol()
            ));
        }
        ui.horizontal_wrapped(|ui| {
            ui.label("Charge");
            changed |= ui
                .add(egui::DragValue::new(&mut self.charge).range(-24..=24))
                .changed();
            let electrons = self
                .atoms
                .iter()
                .map(|a| a.element.charge() as i32)
                .sum::<i32>()
                - self.charge;
            ui.label(format!(
                "{electrons} electrons  ·  {} STO-3G orbitals",
                self.orbital_count()
            ));
            if ui
                .add_enabled(!self.atoms.is_empty(), egui::Button::new("Fit atoms"))
                .clicked()
            {
                self.fit(f64::from(rect.width() / rect.height()));
            }
        });
        if !self.atoms.is_empty() {
            ui.horizontal_wrapped(|ui| {
                let name = |i: usize| format!("{} {}", self.atoms[i].element.symbol(), i + 1);
                egui::ComboBox::from_id_salt("inspect_atom")
                    .width(66.)
                    .selected_text(self.selected.map(name).unwrap_or_else(|| "Atom".into()))
                    .show_ui(ui, |ui| {
                        for i in 0..self.atoms.len() {
                            ui.selectable_value(&mut self.selected, Some(i), name(i));
                        }
                    });
                let Some(i) = self.selected else { return };
                let atom = &mut self.atoms[i];
                for (axis, value) in ["x", "y"].into_iter().zip(&mut atom.xy) {
                    ui.label(axis);
                    changed |= ui
                        .add(
                            egui::DragValue::new(value)
                                .speed(0.01)
                                .range(-1000.0..=1000.0)
                                .fixed_decimals(3)
                                .suffix(" Å"),
                        )
                        .changed();
                }
                if ui.small_button("Remove atom").clicked() {
                    self.atoms.remove(i);
                    self.selected = None;
                    self.drag_offset = None;
                    changed = true;
                }
            });
            if let Some((i, j, distance)) = nearest {
                if self.selected == Some(i) {
                    ui.weak(format!(
                        "Nearest atom: {} {} at {distance:.3} Å",
                        self.atoms[j].element.symbol(),
                        j + 1
                    ));
                }
            }
        }
        changed
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, PointerButton, RawInput, Rect, Shape};

    #[test]
    fn canvas_add_select_drag_and_remove() {
        let mut builder = Builder::default();
        let ctx = egui::Context::default();
        let frame = |builder: &mut Builder, events: Vec<Event>| {
            let mut changed = false;
            let output = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(660., 620.))),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| changed |= builder.show(ui));
                },
            );
            (output, changed)
        };
        let button = |pos, pressed| Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let click = |builder: &mut Builder, pos| {
            frame(builder, vec![Event::PointerMoved(pos), button(pos, true)]);
            frame(builder, vec![button(pos, false)])
        };
        let (initial, _) = frame(&mut builder, vec![]);
        let canvas = initial
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                Shape::Rect(rect) if rect.fill == BG => Some(rect.rect),
                _ => None,
            })
            .unwrap();
        let pos = canvas.center() + vec2(0., -60.);
        builder.element = Element::O;
        assert!(click(&mut builder, pos).1);
        assert_eq!(builder.title(), "H2O");
        assert!(!click(&mut builder, pos).1);
        assert_eq!(builder.selected, Some(2));

        let old = builder.atoms[2].xy;
        frame(
            &mut builder,
            vec![Event::PointerMoved(pos), button(pos, true)],
        );
        let end = pos + vec2(25., -12.);
        assert!(frame(&mut builder, vec![Event::PointerMoved(end)]).1);
        let (moved, _) = frame(&mut builder, vec![button(end, false)]);
        assert_eq!(builder.atoms.len(), 3);
        assert!(builder.atoms[2].xy[0] > old[0] && builder.atoms[2].xy[1] > old[1]);
        let remove = moved
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                Shape::Text(t) if t.galley.text() == "Remove atom" => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
            .unwrap();
        assert!(click(&mut builder, remove).1);
        assert_eq!(builder.title(), "H2");
        assert!(builder.selected.is_none());
    }
}
