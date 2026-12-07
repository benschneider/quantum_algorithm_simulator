//! Student-built geometries and the guided water bond scan share an active-space circuit editor.
mod active_readout;
mod builder;
mod deuteron;
mod deuteron_binding;
mod diagram;
mod drawing;
mod hyperfine;
mod spin_context;
mod spin_scan;
pub(crate) use spin_context::EditorExperiment;
mod model;
mod orbitals;
mod sector;
mod sector_circuit;
mod workspace;
use active_readout::MolecularOperator;
use egui::{pos2, vec2, Align2, Color32 as C, FontId, Pos2, Rect, Sense, Ui};
use model::*;
use quantsim_core::{circuit::Circuit, core::engine::QuantumState};
pub(crate) use workspace::Lesson;

#[derive(Debug)]
pub(crate) struct MoleculeEnergy {
    title: String,
    geometry: String,
    operator: MolecularOperator,
    selected_atom: Option<usize>,
    electrons: usize,
    spin: usize,
    pub reference: f64,
}

impl MoleculeEnergy {
    pub(crate) fn show_orbitals(&mut self, ui: &mut Ui, step: usize, state: Option<&QuantumState>) {
        self.operator
            .show_orbitals(ui, &mut self.selected_atom, step, state);
    }

    /// Returns true when the student requests the current step's energy.
    pub(crate) fn show_context(
        &self,
        ui: &mut Ui,
        step: usize,
        state: Option<&QuantumState>,
    ) -> bool {
        ui.strong(&self.title);
        ui.label(&self.geometry);
        ui.label(self.operator.encoding_description(self.electrons));
        ui.separator();
        let current = state.and_then(|state| self.expectation(state));
        let mut calculate = false;
        egui::Grid::new("molecule_step_energies").show(ui, |ui| {
            ui.label(format!("Energy after step {step}"));
            if let Some(energy) = current {
                ui.monospace(format!("{energy:.6} Eh"));
            } else if state.is_some() {
                ui.label("Outside the molecular basis");
            } else {
                calculate = ui.small_button("Calculate step energy").clicked();
            }
            ui.end_row();
            ui.label("Solved energy");
            ui.monospace(format!("{:.6} Eh", self.reference));
            ui.end_row();
            if let Some(energy) = current {
                ui.label("Difference");
                ui.monospace(format!("{:+.6} Eh", energy - self.reference));
                ui.end_row();
            }
            if let Some(s2) = state.and_then(|s| self.operator.spin_squared(s)) {
                ui.label(format!("Mean S² after step {step}"));
                ui.monospace(format!("{s2:.6} ħ²"));
                ui.end_row();
            }
        });
        ui.weak(format!("Solved energy is the lowest {} energy in this active space, including nuclear repulsion.", spin_label(self.spin).to_lowercase()));
        calculate
    }

    pub fn expectation(&self, state: &QuantumState) -> Option<f64> {
        self.operator.expectation(state)
    }
}

fn spin_label(spin: usize) -> &'static str {
    // S = 4 would need at least eight singly occupied orbitals (4,900 configurations).
    ["Singlet", "Triplet", "Quintet", "Septet"][spin]
}

const AMBER: C = C::from_rgb(250, 192, 92);
const BLUE: C = C::from_rgb(132, 195, 238);
const PAPER: C = C::from_rgb(228, 233, 238);
const BG: C = C::from_rgb(23, 26, 30);
const GRID: C = C::from_rgb(47, 53, 60);
const N: usize = 25;
const NAMES: [&str; 4] = [
    "Electron motion",
    "Electron–nucleus attraction",
    "Electron repulsion",
    "Nuclear repulsion",
];
#[derive(Debug, Default, PartialEq, Copy, Clone)]
enum Stage {
    #[default]
    Build,
    Hamiltonian,
    Solve,
}
#[derive(Debug)]
struct WaterLesson {
    r: f64,
    stage: Stage,
    view: usize,
    term: usize,
    model: Option<Model>,
    points: Vec<Point>,
    pending: Vec<f64>,
    selected: Option<usize>,
    force: bool,
    step: usize,
    error: Option<String>,
    confirm: bool,
}
impl Default for WaterLesson {
    fn default() -> Self {
        Self {
            r: LEFT,
            stage: Stage::Build,
            view: 0,
            term: 1,
            model: None,
            points: vec![],
            pending: vec![],
            selected: None,
            force: false,
            step: 0,
            error: None,
            confirm: false,
        }
    }
}
fn label(p: &egui::Painter, pos: Pos2, text: impl ToString, size: f32, color: C) {
    p.text(
        pos,
        Align2::CENTER_CENTER,
        text.to_string(),
        FontId::proportional(size),
        color,
    );
}
fn primary(ui: &mut Ui, text: &str) -> bool {
    ui.add(
        egui::Button::new(egui::RichText::new(text).color(C::WHITE))
            .fill(C::from_rgb(40, 102, 148))
            .min_size(vec2(0., 30.)),
    )
    .clicked()
}
fn equation(ui: &mut Ui) {
    let mut job = egui::text::LayoutJob::default();
    for (symbol, index) in [
        ("H = T", "e"),
        (" + V", "en"),
        (" + V", "ee"),
        (" + V", "nn"),
    ] {
        for (s, size) in [(symbol, 23.), (index, 14.)] {
            job.append(
                s,
                0.,
                egui::TextFormat {
                    font_id: FontId::proportional(size),
                    color: ui.visuals().strong_text_color(),
                    valign: egui::Align::BOTTOM,
                    ..Default::default()
                },
            );
        }
    }
    ui.label(job);
}
pub(super) fn open_in_editor(ui: &mut Ui, confirm: &mut bool) -> bool {
    let mut open = false;
    if *confirm {
        ui.label("Replace the current editor circuit with this preparation?");
        ui.horizontal(|ui| {
            if ui.button("Replace circuit").clicked() {
                open = true;
                *confirm = false;
            }
            if ui.button("Cancel").clicked() {
                *confirm = false;
            }
        });
    } else if ui.button("Edit in Circuit tab").clicked() {
        *confirm = true;
    }
    open
}

fn show_hamiltonian(ui: &mut Ui, m: &Model, view: &mut usize, term: &mut usize) {
    ui.heading("Molecular Hamiltonian");
    ui.horizontal(|ui| {
        for (i, t) in ["Physical", "Orbital", "Qubit"].iter().enumerate() {
            ui.selectable_value(view, i, *t);
        }
    });
    ui.add_space(8.);
    match *view {
        0 => {
            equation(ui);
            ui.label("Contributions in the starting state |00> (Eh)");
            egui::Grid::new("parts").show(ui, |ui| {
                for (i, t) in NAMES.iter().enumerate() {
                    ui.selectable_value(term, i, *t);
                    ui.monospace(format!("{:+.5}", m.parts[i][(0, 0)]));
                    ui.end_row();
                }
            });
            ui.separator();
            ui.label(
                [
                    "Kinetic energy depends on how the electron wavefunction varies in space.",
                    "Each electron is attracted to the nuclei.",
                    "Repulsion depends on how the electrons are distributed together.",
                    "A constant for every electronic state at this geometry.",
                ][*term],
            );
        }
        1 => {
            ui.strong("Active Hamiltonian (Eh)");
            ui.label("Rows and columns follow 00, 01, 10, 11. Each bit chooses orbital 0 or 1 for one electron.");
            egui::ScrollArea::horizontal().show(ui, |ui| {
                egui::Grid::new("orbital_matrix")
                    .spacing(vec2(5., 6.))
                    .show(ui, |ui| {
                        for i in 0..4 {
                            for j in 0..4 {
                                ui.monospace(format!("{:+.4}", m.h[(i, j)]));
                            }
                            ui.end_row();
                        }
                    });
            });
            ui.weak("Includes the frozen electrons and nuclear repulsion.");
        }
        _ => {
            ui.label("Pauli coefficients (Eh)  ·  q1 β, q0 α");
            let cs = coefficients(&m.h);
            egui::Grid::new("pauli").show(ui, |ui| {
                for i in 0..9 {
                    ui.strong(LABELS[i]);
                    ui.monospace(format!("{:+.6}", cs[i]));
                    if i % 2 == 1 {
                        ui.end_row();
                    }
                }
            });
            ui.weak("Energy is the weighted sum of these expectations.");
        }
    }
}

impl WaterLesson {
    fn change(&mut self, r: f64) {
        let r = (r.clamp(MIN, MAX) * 1000.).round() / 1000.;
        if (r - self.r).abs() < 1e-10 {
            return;
        }
        if self.stage == Stage::Solve && self.selected.is_some() {
            let i = (0..self.points.len())
                .min_by(|&i, &j| {
                    (self.points[i].model.r - r)
                        .abs()
                        .total_cmp(&(self.points[j].model.r - r).abs())
                })
                .unwrap();
            if self.selected != Some(i) {
                self.select(i);
            }
            return;
        }
        let live = self.stage == Stage::Hamiltonian;
        *self = Self {
            r,
            view: self.view,
            term: self.term,
            force: self.force,
            ..Self::default()
        };
        if live {
            self.inspect();
        }
    }
    fn inspect(&mut self) {
        match generate(self.r) {
            Ok(m) => {
                self.model = Some(m);
                self.stage = Stage::Hamiltonian;
                self.error = None
            }
            Err(e) => self.error = Some(e),
        }
    }
    fn start(&mut self) {
        self.stage = Stage::Solve;
        if self.selected.is_some() || !self.pending.is_empty() {
            return;
        }
        self.error = None;
        self.points.clear();
        self.pending = (0..N).map(|i| (780 + 25 * i) as f64 / 1000.).collect();
        self.pending.push(LEFT);
        if !self.pending.contains(&self.r) {
            self.pending.push(self.r);
        }
        self.pending.sort_by(|a, b| b.total_cmp(a));
    }
    fn tick(&mut self) {
        if let Some(r) = self.pending.pop() {
            match generate(r).and_then(point) {
                Ok(p) => {
                    self.points.push(p);
                    if self.pending.is_empty() {
                        let i = self
                            .points
                            .iter()
                            .position(|p| p.model.r == self.r)
                            .unwrap();
                        self.select(i);
                    }
                }
                Err(e) => {
                    self.error = Some(e);
                    self.pending.clear();
                    self.points.clear();
                    self.stage = Stage::Hamiltonian;
                }
            }
        }
    }
    fn select(&mut self, i: usize) {
        self.selected = Some(i);
        self.step = self.step.min(self.points[i].circuit.steps.len());
        self.confirm = false;
        let m = self.points[i].model.clone();
        self.r = m.r;
        self.model = Some(m);
    }
    pub(crate) fn preparation(&self) -> Option<(&Circuit, usize, MoleculeEnergy)> {
        let point = self.points.get(self.selected?)?;
        Some((
            &point.circuit,
            self.step,
            MoleculeEnergy {
                title: format!("Water · O–H stretch {:.3} Å", point.model.r),
                geometry: format!(
                    "The other O–H bond is fixed at {LEFT:.3} Å and the bond angle is {ANGLE:.1}°."
                ),
                operator: MolecularOperator::frontier(&point.model),
                selected_atom: Some(0),
                electrons: 10,
                spin: 0,
                reference: point.energy,
            },
        ))
    }

    pub fn show(&mut self, ui: &mut Ui) -> bool {
        if !self.pending.is_empty() {
            self.tick();
            ui.ctx().request_repaint();
        }
        ui.add_space(6.);
        ui.heading("Water · H₂O");
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.stage, Stage::Build, "Build");
            ui.add_enabled_ui(self.model.is_some(), |ui| {
                ui.selectable_value(&mut self.stage, Stage::Hamiltonian, "Hamiltonian");
            });
            ui.add_enabled_ui(self.selected.is_some() || !self.pending.is_empty(), |ui| {
                ui.selectable_value(&mut self.stage, Stage::Solve, "Solve");
            });
        });
        ui.add_space(8.);
        if ui.available_width() >= 690. {
            ui.columns(2, |cols| {
                self.geometry(&mut cols[0]);
                self.inspector(&mut cols[1]);
            });
        } else {
            self.geometry(ui);
            ui.add_space(6.);
            self.inspector(ui);
        }
        if let Some(e) = &self.error {
            ui.colored_label(ui.visuals().error_fg_color, e);
        }
        if self.stage == Stage::Solve && self.selected.is_some() {
            ui.add_space(8.);
            return self.steps(ui);
        }
        self.confirm = false;
        false
    }
    fn geometry(&mut self, ui: &mut Ui) {
        ui.group(|ui| {
            ui.heading("Geometry");
            ui.label("Right O–H stretch");
            let width = ui.available_width();
            let (resp, p) = ui.allocate_painter(
                vec2(width, (width * 0.52).clamp(171., 274.)),
                Sense::hover(),
            );
            let rect = resp.rect;
            p.rect_filled(rect, 4., BG);
            for i in 0..(rect.width() / 20.) as usize {
                for j in 0..(rect.height() / 20.) as usize {
                    p.circle_filled(
                        rect.min + vec2(10. + 20. * i as f32, 10. + 20. * j as f32),
                        1.,
                        GRID,
                    );
                }
            }
            let scale = (width * 0.38).min(rect.height() * 0.72);
            let (s, c) = (ANGLE.to_radians() as f32 / 2.).sin_cos();
            let o = rect.center() - vec2(0.12 * scale, 0.33 * scale);
            let d = vec2(s, c);
            let a = o + vec2(-s, c) * scale * LEFT as f32;
            let b = o + d * scale * self.r as f32;
            let rad = (scale * 0.12).clamp(13., 22.);
            let drag = ui
                .interact(
                    Rect::from_center_size(b, vec2(2. * rad + 16., 2. * rad + 16.)),
                    ui.id().with("mobile_h"),
                    Sense::drag(),
                )
                .on_hover_cursor(egui::CursorIcon::Grab);
            if drag.dragged() {
                if let Some(pos) = drag.interact_pointer_pos() {
                    self.change(((pos - o).dot(d) / scale) as f64);
                }
            }
            let b = o + d * scale * self.r as f32;
            for (end, color, r, side) in [(a, PAPER, LEFT, -1.), (b, AMBER, self.r, 1.)] {
                drawing::paint_link(&p, [o, end], [Element::O, Element::H]);
                label(
                    &p,
                    o + (end - o) * 0.57 + vec2(19. * side, -19.),
                    format!("{r:.3} Å"),
                    14.,
                    color,
                );
            }
            let arc = (0..=24)
                .map(|i| {
                    let angle = (i as f32 / 24. - 0.5) * ANGLE.to_radians() as f32;
                    o + vec2(angle.sin(), angle.cos()) * (0.34 * scale)
                })
                .collect();
            p.add(egui::Shape::line(arc, (1., C::GRAY)));
            label(&p, o + vec2(0., 0.53 * scale), "104.5°", 14., PAPER);
            drawing::paint_atom(&p, Element::O, o, rad * 1.38, false);
            drawing::paint_atom(&p, Element::H, a, rad, false);
            drawing::paint_atom(&p, Element::H, b, rad, true);
            ui.label(if self.stage == Stage::Solve && self.selected.is_some() {
                "Drag H to select a scanned distance."
            } else {
                "Drag the outlined H along its bond."
            });
            let mut r = self.r;
            ui.horizontal(|ui| {
                if ui
                    .add(
                        egui::Slider::new(&mut r, MIN..=MAX)
                            .fixed_decimals(3)
                            .suffix(" Å")
                            .text("O–H"),
                    )
                    .changed()
                {
                    self.change(r);
                }
                if ui.small_button("Reset").clicked() {
                    self.change(LEFT);
                }
            });
            ui.weak("Neutral  ·  10 electrons  ·  Singlet");
        });
    }
    fn inspector(&mut self, ui: &mut Ui) {
        ui.group(|ui| {
            ui.set_min_width(ui.available_width());
            self.detail(ui);
        });
    }
    fn detail(&mut self, ui: &mut Ui) {
        match self.stage {
            Stage::Build => {
                ui.heading("Stretch one bond");
                ui.add_space(10.);
                ui.strong("Where does the hydrogen settle?");
                ui.label("Move the right hydrogen. The other bond and the angle stay fixed.");
                ui.separator();
                ui.strong("Electronic model");
                ui.label("STO-3G  ·  2 active electrons in 2 orbitals");
                ui.collapsing("Which orbitals?",|ui|{ui.label("We solve for all ten electrons in a mean field. The movable H selects one occupied and one empty orbital. Four other orbitals stay doubly occupied and one stays empty.");});
                ui.add_space(12.);
                if primary(ui, "Generate Hamiltonian") {
                    self.inspect();
                }
            }
            Stage::Hamiltonian => {
                show_hamiltonian(
                    ui,
                    self.model.as_ref().unwrap(),
                    &mut self.view,
                    &mut self.term,
                );
                ui.add_space(10.);
                if primary(ui, "Solve bond scan") {
                    self.start();
                }
            }
            Stage::Solve => self.plot(ui),
        }
    }
    fn plot(&mut self, ui: &mut Ui) {
        ui.heading("Bond scan");
        let Some(i) = self.selected else {
            let n = self.points.len();
            ui.label("Solving the singlet at each distance…");
            ui.add(
                egui::ProgressBar::new(n as f32 / (n + self.pending.len()) as f32)
                    .show_percentage(),
            );
            return;
        };
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.force, false, "Energy");
            ui.selectable_value(&mut self.force, true, "Force");
        });
        let emin = self
            .points
            .iter()
            .map(|p| p.energy)
            .fold(f64::INFINITY, f64::min);
        let y = |p: &Point| {
            if self.force {
                p.force
            } else {
                EV * (p.energy - emin)
            }
        };
        ui.label(if self.force {
            "Force along stretch (eV/Å)"
        } else {
            "Energy above scan minimum (eV)"
        });
        let low = self.points.iter().map(y).fold(0., f64::min);
        let high = self.points.iter().map(y).fold(0., f64::max);
        let (resp, p) =
            ui.allocate_painter(vec2(ui.available_width(), 180.), Sense::click_and_drag());
        p.rect_filled(resp.rect, 4., BG);
        let area = Rect::from_min_max(
            resp.rect.min + vec2(40., 15.),
            resp.rect.max - vec2(21., 30.),
        );
        let pos = |r: f64, v: f64| {
            pos2(
                area.left() + ((r - MIN) / (MAX - MIN)) as f32 * area.width(),
                area.bottom() - ((v - low) / (high - low)) as f32 * area.height(),
            )
        };
        for k in 0..5 {
            let r = MIN + (MAX - MIN) * k as f64 / 4.;
            let v = low + (high - low) * k as f64 / 4.;
            p.line_segment([pos(r, low), pos(r, high)], (1., GRID));
            p.line_segment([pos(MIN, v), pos(MAX, v)], (1., GRID));
            label(
                &p,
                pos(r, low) + vec2(0., 15.),
                format!("{r:.2}"),
                11.,
                PAPER,
            );
            label(
                &p,
                pos(MIN, v) - vec2(20., 0.),
                format!("{v:.1}"),
                11.,
                PAPER,
            );
        }
        if self.force {
            p.line_segment([pos(MIN, 0.), pos(MAX, 0.)], (1., PAPER));
        }
        let pts = self
            .points
            .iter()
            .map(|q| pos(q.model.r, y(q)))
            .collect::<Vec<_>>();
        p.add(egui::Shape::line(pts.clone(), (2., BLUE)));
        for a in &pts {
            p.circle_filled(*a, 2.7, BLUE);
        }
        p.line_segment([pts[i], pos(self.r, low)], (1., AMBER));
        p.circle_filled(pts[i], 5., AMBER);
        if resp.clicked() || resp.dragged() {
            if let Some(ptr) = resp.interact_pointer_pos() {
                let j = (0..pts.len())
                    .min_by(|&i, &j| {
                        (pts[i].x - ptr.x)
                            .abs()
                            .total_cmp(&(pts[j].x - ptr.x).abs())
                    })
                    .unwrap();
                self.select(j);
            }
        }
        ui.label("O–H distance (Å)  ·  Select a point to inspect");
        let i = self.selected.unwrap();
        ui.horizontal(|ui| {
            if ui
                .add_enabled(i > 0, egui::Button::new("Previous point"))
                .clicked()
            {
                self.select(i - 1);
            }
            if ui
                .add_enabled(i + 1 < pts.len(), egui::Button::new("Next point"))
                .clicked()
            {
                self.select(i + 1);
            }
        });
        let q = &self.points[self.selected.unwrap()];
        ui.monospace(format!("{:.3} Å   {:.6} Eh", self.r, q.energy));
        ui.label(format!("Force  {:+.3} eV/Å", q.force));
        if self.force {
            ui.weak("Negative slope of the energy. Positive pushes H outward.");
        }
    }
    fn steps(&mut self, ui: &mut Ui) -> bool {
        let q = &self.points[self.selected.unwrap()];
        let n = q.circuit.steps.len();
        let mut export = false;
        ui.group(|ui| {
            ui.set_min_width(ui.available_width());
            ui.heading("State preparation circuit");
            export = open_in_editor(ui, &mut self.confirm);
            ui.label("Each wire chooses orbital 0 or 1 for one electron. Both orbitals extend across the molecule.");
            let reference = self.points.iter().find(|p| p.model.r == LEFT).expect("scan includes the reference bond");
            diagram::show(ui, &q.circuit, &reference.circuit, &mut self.step);
            ui.horizontal(|ui| {
                ui.selectable_value(&mut self.step, 0, "Start");
                if ui
                    .add_enabled(self.step > 0, egui::Button::new("Back"))
                    .clicked()
                {
                    self.step -= 1;
                }
                ui.label(format!("Step {} / {n}", self.step));
                if ui
                    .add_enabled(self.step < n, egui::Button::new("Next gate"))
                    .clicked()
                {
                    self.step += 1;
                }
            });
            let (energy, x) = read(&q.circuit, self.step, &q.model.h);
            let [_, a01, a10, a11] = x;
            ui.label(format!("Chance of orbital 1    α (q0) {:.1}%    β (q1) {:.1}%",
                100. * (a01*a01 + a11*a11), 100. * (a10*a10 + a11*a11)));
            ui.monospace(format!("Step energy  {energy:.6} Eh"));
            ui.horizontal_wrapped(|ui| {
                for (j, v) in x.iter().enumerate() {
                    ui.monospace(format!("|{j:02b}> {v:+.4}"));
                }
            });
            ui.weak("The graph uses the final state. Intermediate steps can mix spins.");
 ui.collapsing("How is this solved?",|ui|{ui.label("We diagonalize the active singlet Hamiltonian, prepare its lowest state with five gates and measure the Pauli expectations exactly. Force uses the energy difference between two nearby distances (±0.001 Å).");});

        });
        export
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn circuit_tab_edits_the_annotated_preparation_at_its_exported_geometry() {
        use crate::{messages::Message, state::ui_state::CentralPanelTab, QCSimApp};
        let mut app = QCSimApp::default();
        let point = point(generate(1.130).unwrap()).unwrap();
        let solved = point.energy;
        let lesson = &mut app.state.ui_state.molecule.water;
        lesson.points.push(point);
        lesson.select(0);
        lesson.step = 5;
        app.handle_message(Message::EditWaterCircuit);
        let state = &app.state;
        assert_eq!(state.ui_state.active_central_tab, CentralPanelTab::Circuit);
        assert_eq!(
            state.ui_state.layout_view,
            crate::state::ui_state::LayoutView::Orbitals
        );
        let circuit = &state.circuit_state.circuit;
        assert_eq!(circuit.layout.as_ref().unwrap().links, [[0, 1]]);
        assert_eq!(circuit.section_at(1).unwrap().label, "β orbital");
        assert_eq!(
            circuit.section_at(5).unwrap().label,
            "Conditional α rotation"
        );
        assert!(circuit.steps.iter().flatten().all(|op| op.name.is_some()));
        let energy = |app: &QCSimApp| {
            app.state
                .ui_state
                .experiment
                .as_ref()
                .and_then(|e| e.molecule())
                .unwrap()
                .expectation(app.state.simulation_state.quantum_state.as_ref().unwrap())
                .unwrap()
        };
        assert!((energy(&app) - solved).abs() < 1e-8);
        app.handle_message(Message::SelectGateForEditing(1, 0));
        assert_eq!(app.state.ui_state.current_timestep, 1);
        let before = energy(&app);
        app.handle_message(Message::UpdateGateAngle(1.3));
        assert!((energy(&app) - before).abs() > 1e-3);
        app.handle_message(Message::SelectTimestep(5));
        assert!(energy(&app) > solved + 1e-3);
        assert_eq!(
            app.state
                .ui_state
                .experiment
                .as_ref()
                .and_then(|e| e.molecule())
                .unwrap()
                .reference,
            solved
        );
        app.handle_message(Message::LoadTemplate("bell.json".into()));
        assert!(app.state.ui_state.experiment.is_none());
        assert_eq!(
            app.state.ui_state.layout_view,
            crate::state::ui_state::LayoutView::Plane
        );
    }

    #[test]
    fn linked_scan() {
        let mut l = WaterLesson::default();
        l.change(1.073);
        l.inspect();
        l.change(1.074);
        assert_eq!(l.model.as_ref().unwrap().r, 1.074);
        l.start();
        while !l.pending.is_empty() {
            l.tick();
        }
        assert!(l.error.is_none());
        assert_eq!(l.points.len(), 27);
        assert_eq!(l.points[l.selected.unwrap()].model.r, 1.074);
        for p in &l.points {
            assert_eq!(p.circuit.steps.len(), 5);
            assert_eq!(read(&p.circuit, 5, &p.model.h).0, p.energy);
            assert!(read(&p.circuit, 0, &p.model.h).0 >= p.energy);
            assert!(p.force.is_finite());
        }
        l.step = 5;
        l.change(1.279);
        assert_eq!(l.step, 5);
        assert_eq!(l.r, 1.28);
        assert_eq!(
            l.model.as_ref().unwrap().h,
            l.points[l.selected.unwrap()].model.h
        );
        l.stage = Stage::Build;
        l.change(0.9);
        assert!(l.points.is_empty());
        assert!(l.model.is_none());
    }
}
