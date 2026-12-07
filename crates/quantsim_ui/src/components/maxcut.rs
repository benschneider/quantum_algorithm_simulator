//! Explore a cut by hand, then compare a QAOA layer with exhaustive scoring.
mod model;
use egui::{vec2, Color32, Ui};
pub(crate) use model::Graph;
use model::{Readout, DEFAULT_SQUARE, EDGES};
use quantsim_core::{circuit::Circuit, core::engine::QuantumState};
use std::f32::consts::{FRAC_PI_4, FRAC_PI_8, PI};

#[derive(Debug)]
pub(crate) struct Lesson {
    petersen: bool,
    square_edges: [bool; 6],
    assignments: [usize; 2],
    gamma: f32,
    beta: f32,
    circuit: Circuit,
    result: Option<Readout>,
}

impl Default for Lesson {
    fn default() -> Self {
        let graph = Graph::default();
        let circuit = graph.circuit(FRAC_PI_4, FRAC_PI_8);
        let result = final_readout(graph, &circuit);
        Self {
            petersen: false,
            square_edges: DEFAULT_SQUARE,
            assignments: [0b0011, 0b01010_10101],
            gamma: FRAC_PI_4,
            beta: FRAC_PI_8,
            circuit,
            result,
        }
    }
}

fn final_readout(graph: Graph, circuit: &Circuit) -> Option<Readout> {
    let result = circuit.run_readout_prefix(circuit.steps.len());
    if !result.diagnostics.is_empty() {
        return None;
    }
    let state =
        QuantumState::from_evolved_vector(circuit.num_qubits, result.final_state_vector?).ok()?;
    graph.readout(&state)
}

fn show_readout(ui: &mut Ui, result: Option<Readout>) {
    if let Some(result) = result {
        ui.label(format!("Expected cut   {:.3} edges", result.expected_cut));
        ui.label(format!(
            "Chance of a maximum cut   {:.2}%",
            100. * result.optimal_probability
        ));
    } else {
        ui.label("The state does not match this graph.");
    }
}

impl Graph {
    pub(crate) fn show_context(
        &self,
        ui: &mut Ui,
        step: usize,
        state: Option<&QuantumState>,
    ) -> bool {
        ui.label(format!(
            "Step {step} · maximum cut {} edges",
            self.optimum()
        ));
        let Some(state) = state else {
            return ui.small_button("Read step cut").clicked();
        };
        show_readout(ui, self.readout(state));
        false
    }
}

impl Lesson {
    fn graph(&self) -> Graph {
        if self.petersen {
            Graph::Petersen
        } else {
            Graph::Square(self.square_edges)
        }
    }

    pub(crate) fn preparation(&self) -> (&Circuit, Graph) {
        (&self.circuit, self.graph())
    }

    pub(crate) fn show(&mut self, ui: &mut Ui, confirm: &mut bool) -> bool {
        ui.heading("Max-Cut");
        ui.label("Split the vertices into two groups. Each edge joining opposite groups scores one point. Click a vertex to switch its group.");
        let before = (self.graph(), self.gamma, self.beta);
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.petersen, false, "Four vertices");
            ui.selectable_value(&mut self.petersen, true, "Petersen · 10 vertices");
        });
        if self.petersen {
            ui.label("The outer pentagon has five edges. Try alternating the groups around it and see where they meet.");
        } else {
            ui.horizontal_wrapped(|ui| {
                ui.label("Edges");
                for (enabled, (a, b)) in self.square_edges.iter_mut().zip(EDGES) {
                    ui.checkbox(enabled, format!("{a}–{b}"));
                }
            });
        }
        let graph = self.graph();
        let assignments = 1 << graph.vertices();
        let (maximum, optimal_count) = graph.exact_solution();
        let hand_cut = &mut self.assignments[usize::from(self.petersen)];
        Self::show_graph(ui, graph, hand_cut);
        ui.label(format!(
            "Your cut   {} of {} edges     Maximum   {}",
            graph.cut(*hand_cut),
            graph.edges().count(),
            maximum
        ));
        ui.separator();
        ui.heading("One QAOA layer");
        ui.label("The cost angle marks assignments by their score. The mixer turns those phase differences into measurement probabilities.");
        ui.add(egui::Slider::new(&mut self.gamma, 0.0..=2. * PI).text("Cost γ (rad)"));
        ui.add(egui::Slider::new(&mut self.beta, 0.0..=PI).text("Mixer β (rad)"));
        if before != (graph, self.gamma, self.beta) {
            self.circuit = graph.circuit(self.gamma, self.beta);
            self.result = final_readout(graph, &self.circuit);
            *confirm = false;
        }
        ui.label(format!(
            "Uniform random cut: {:.1} edges on average · {:.2}% chance of a maximum ({}/{assignments})",
            graph.edges().count() as f64 / 2.,
            100. * optimal_count as f64 / assignments as f64,
            optimal_count
        ));
        show_readout(ui, self.result);
        super::molecule::open_in_editor(ui, confirm)
    }

    fn show_graph(ui: &mut Ui, graph: Graph, assignment: &mut usize) {
        let square = matches!(graph, Graph::Square(_));
        let width = ui.available_width().min(if square { 370. } else { 420. });
        let height = if square {
            150.
        } else {
            width.clamp(160., 300.)
        };
        let (rect, _) = ui.allocate_exact_size(vec2(width, height), egui::Sense::hover());
        let points = graph.positions();
        let bounds = |axis: usize| {
            let min = points.iter().map(|p| p[axis]).min().unwrap() as f32;
            let max = points.iter().map(|p| p[axis]).max().unwrap() as f32;
            ((min + max) / 2., max - min)
        };
        let (cx, w) = bounds(0);
        let (cy, h) = bounds(1);
        let dx = (width - 60.).max(1.);
        let dy = (height - 38.).max(1.);
        let scale = (dx / w).min(dy / h);
        let node = |index: usize| {
            let [x, y] = points[index];
            rect.center() + vec2((x as f32 - cx) * scale, (y as f32 - cy) * scale)
        };
        for (a, b) in graph.edges() {
            let crossing = (*assignment >> a ^ *assignment >> b) & 1 != 0;
            let stroke = if crossing {
                (3., ui.visuals().strong_text_color())
            } else {
                (1., ui.visuals().weak_text_color())
            };
            ui.painter().line_segment([node(a), node(b)], stroke);
        }
        for i in 0..graph.vertices() {
            let pos = node(i);
            let mask = 1 << i;
            let (group, color) = if *assignment & mask == 0 {
                ("A", Color32::from_rgb(42, 91, 139))
            } else {
                ("B", Color32::from_rgb(142, 77, 36))
            };
            let label = egui::RichText::new(format!("q{i} · {group}")).color(Color32::WHITE);
            let vertex = egui::Button::new(label).fill(color).corner_radius(12.);
            if ui
                .place(egui::Rect::from_center_size(pos, vec2(47., 24.)), vertex)
                .clicked()
            {
                *assignment ^= mask;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn petersen_score_starts_below_the_whole_graph() {
        let ctx = egui::Context::default();
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                ui.set_width(420.);
                let top = ui.next_widget_position().y;
                Lesson::show_graph(ui, Graph::Petersen, &mut 0);
                let score = ui.label("Your cut");
                assert!(score.rect.top() >= top + 300.);
            });
        });
    }
}
