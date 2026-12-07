//! Single-atom 1s hyperfine spectroscopy, in MHz and millitesla.
use super::{open_in_editor, sector_circuit::compiler, spin_context::SpinContext};
use egui::Ui;
use egui_plot::{Line, Plot, PlotPoint, Points};
use quantsim_core::{
    circuit::{Circuit, QubitLayout},
    hyperfine::{SpinHamiltonian, SpinLevel},
};

const FIELD_LIMIT_MT: f64 = 50.0;
const FIELD_STEPS: usize = 200;
const HYDROGEN_BEAM_FIELD_MT: f64 = 0.037;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Isotope {
    Hydrogen,
    Deuterium,
}

impl Isotope {
    fn name(self) -> &'static str {
        match self {
            Self::Hydrogen => "Hydrogen",
            Self::Deuterium => "Deuterium",
        }
    }

    fn measured_gap(self) -> f64 {
        // Kramida (2010), 1s ground-state hyperfine intervals in MHz.
        match self {
            Self::Hydrogen => 1_420.405_751_768,
            Self::Deuterium => 327.384_352_522_2,
        }
    }

    fn model(self) -> SpinHamiltonian {
        // CODATA 2022. The point-nucleus Fermi contact coefficient for 1s
        // uses the reduced-mass wavefunction at the origin, electron g=2
        // and the measured nuclear magnetic moment in nuclear magnetons.
        const ALPHA: f64 = 7.297_352_564_3e-3;
        const HARTREE_OVER_H_MHZ: f64 = 6.579_683_920_500e9;
        const ELECTRON_OVER_PROTON: f64 = 5.446_170_214_889e-4;
        const BOHR_MAGNETON_OVER_H_MHZ_MT: f64 = 13.996_244_917;
        let (twice_i, electron_over_nucleus, nuclear_moment) = match self {
            Self::Hydrogen => (1, ELECTRON_OVER_PROTON, 2.792_847_344_63),
            Self::Deuterium => (2, 2.724_437_107_629e-4, 0.857_438_233_5),
        };
        let nuclear_g = 2.0 * nuclear_moment / f64::from(twice_i);
        let reduced_mass = 1.0 / (1.0 + electron_over_nucleus);
        SpinHamiltonian {
            twice_i,
            coupling_mhz: (4.0 / 3.0)
                * ALPHA.powi(2)
                * HARTREE_OVER_H_MHZ
                * ELECTRON_OVER_PROTON
                * nuclear_g
                * reduced_mass.powi(3),
            electron_mhz_per_mt: 2.0 * BOHR_MAGNETON_OVER_H_MHZ_MT,
            nuclear_mhz_per_mt: nuclear_g * ELECTRON_OVER_PROTON * BOHR_MAGNETON_OVER_H_MHZ_MT,
        }
    }
}

fn half_integer(twice: i16) -> String {
    if twice % 2 == 0 {
        (twice / 2).to_string()
    } else {
        format!("{twice}/2")
    }
}

// At zero field each conserved mF has one or two levels. Ordered within
// that block, the lower branch has F=I-1/2 and the upper branch F=I+1/2.
fn level_label(model: SpinHamiltonian, levels: &[SpinLevel], i: usize) -> String {
    let m = levels[i].twice_m;
    let is_lower = levels.get(i + 1).is_some_and(|next| next.twice_m == m);
    let f = i16::from(model.twice_i) + if is_lower { -1 } else { 1 };
    format!("F(0) = {}, mF = {}", half_integer(f), half_integer(m))
}

// For hydrogen, levels 1 and 2 are the two mF=0 states (the σ1 transition).
fn hydrogen_beam_shift_hz() -> f64 {
    let model = Isotope::Hydrogen.model();
    let gap = |field| {
        let levels = model.levels(field);
        levels[2].energy_mhz - levels[1].energy_mhz
    };
    (gap(HYDROGEN_BEAM_FIELD_MT) - gap(0.0)) * 1e6
}

fn compile_level(level: &SpinLevel) -> Circuit {
    let mut circuit = compiler::compile(level.amplitudes.clone(), "spin");
    if circuit.steps.is_empty() {
        circuit.steps.push(Vec::new());
    }
    circuit.layout = Some(QubitLayout::line(circuit.num_qubits));
    circuit
}

#[derive(Debug)]
pub(super) struct HyperfineLesson {
    isotope: Isotope,
    field_mt: f64,
    branch: usize,
    levels: Vec<SpinLevel>,
    spectrum: Vec<Vec<PlotPoint>>,
    circuit: Circuit,
    confirm: bool,
}

impl Default for HyperfineLesson {
    fn default() -> Self {
        Self::new(Isotope::Hydrogen, 0.0)
    }
}

impl HyperfineLesson {
    fn new(isotope: Isotope, field_mt: f64) -> Self {
        let model = isotope.model();
        let levels = model.levels(field_mt);
        // First non-stretched lower branch, mixed even at zero field.
        let branch = 1;
        let circuit = compile_level(&levels[branch]);
        let mut spectrum = vec![Vec::with_capacity(FIELD_STEPS + 1); levels.len()];
        for k in 0..=FIELD_STEPS {
            let field = FIELD_LIMIT_MT * (2.0 * k as f64 / FIELD_STEPS as f64 - 1.0);
            for (curve, level) in spectrum.iter_mut().zip(model.levels(field)) {
                curve.push(PlotPoint::new(field, level.energy_mhz));
            }
        }
        Self {
            isotope,
            field_mt,
            branch,
            levels,
            spectrum,
            circuit,
            confirm: false,
        }
    }

    fn select(&mut self, field_mt: f64, branch: usize) {
        if self.field_mt == field_mt && self.branch == branch {
            return;
        }
        if self.field_mt != field_mt {
            self.levels = self.isotope.model().levels(field_mt);
        }
        self.field_mt = field_mt;
        self.branch = branch;
        self.circuit = compile_level(&self.levels[branch]);
        self.confirm = false;
    }

    pub(super) fn reset_confirmation(&mut self) {
        self.confirm = false;
    }

    pub(super) fn preparation(&self) -> (&Circuit, SpinContext) {
        let level = &self.levels[self.branch];
        (
            &self.circuit,
            SpinContext {
                model: self.isotope.model(),
                field_mt: self.field_mt,
                isotope: self.isotope.name(),
                twice_m: level.twice_m,
                reference_mhz: level.energy_mhz,
            },
        )
    }

    pub(super) fn show(&mut self, ui: &mut Ui) -> bool {
        ui.heading("Atomic hyperfine spectrum");
        let mut isotope = self.isotope;
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut isotope, Isotope::Hydrogen, "Hydrogen");
            ui.selectable_value(&mut isotope, Isotope::Deuterium, "Deuterium");
        });
        if isotope != self.isotope {
            *self = Self::new(isotope, self.field_mt);
        }
        let model = isotope.model();
        ui.label(format!(
            "1s electron spin 1/2 · nuclear spin {}",
            half_integer(i16::from(model.twice_i))
        ));
        let mut field = self.field_mt;
        ui.add(
            egui::Slider::new(&mut field, -FIELD_LIMIT_MT..=FIELD_LIMIT_MT)
                .fixed_decimals(3)
                .suffix(" mT")
                .text("Magnetic field"),
        );
        let mut branch = self.branch;
        let labels: Vec<_> = (0..self.levels.len())
            .map(|i| level_label(model, &self.levels, i))
            .collect();
        ui.horizontal_wrapped(|ui| {
            ui.label("Prepare level");
            egui::ComboBox::from_id_salt("hyperfine_level")
                .selected_text(&labels[branch])
                .show_ui(ui, |ui| {
                    for (i, label) in labels.iter().enumerate() {
                        ui.selectable_value(&mut branch, i, label);
                    }
                });
        });
        self.select(field, branch);

        let selected = ui.visuals().hyperlink_color;
        let muted = ui.visuals().weak_text_color();
        let point = &self.levels[self.branch];
        let response = Plot::new(("hyperfine_spectrum", isotope.name()))
            .height(208.0)
            .allow_drag(false)
            .allow_zoom(false)
            .allow_scroll(false)
            .allow_axis_zoom_drag(false)
            .allow_boxed_zoom(false)
            .x_axis_label("Magnetic field (mT)")
            .y_axis_label("Energy / h (MHz)")
            .show(ui, |plot| {
                for (i, (curve, label)) in self.spectrum.iter().zip(&labels).enumerate() {
                    let active = i == self.branch;
                    plot.line(
                        Line::new(label, curve.as_slice())
                            .color(if active { selected } else { muted })
                            .width(if active { 2.5_f32 } else { 1.0_f32 }),
                    );
                }
                plot.points(
                    Points::new("Selected level", [self.field_mt, point.energy_mhz])
                        .color(selected)
                        .radius(4.0_f32),
                );
                plot.pointer_coordinate().map(|p| p.x)
            });
        if response.response.clicked() {
            if let Some(x) = response.inner {
                self.select(x.clamp(-FIELD_LIMIT_MT, FIELD_LIMIT_MT), self.branch);
            }
        }
        let level = &self.levels[self.branch];
        ui.monospace(format!(
            "Selected energy / h   {:+.3} MHz",
            level.energy_mhz
        ));
        if let Some(partner) = self
            .levels
            .iter()
            .enumerate()
            .find(|(i, other)| *i != self.branch && other.twice_m == level.twice_m)
        {
            ui.label(format!(
                "Gap to the other mF = {} level   {:.6} MHz",
                half_integer(level.twice_m),
                (level.energy_mhz - partner.1.energy_mhz).abs()
            ));
        } else {
            ui.weak("Only one level has this spin projection.");
        }
        let open = open_in_editor(ui, &mut self.confirm);
        ui.separator();
        ui.strong("Zero-field hyperfine interval");
        let predicted = (f64::from(model.twice_i) + 1.0) * model.coupling_mhz / 2.0;
        let measured = isotope.measured_gap();
        egui::Grid::new("hyperfine_comparison").show(ui, |ui| {
            for (label, value) in [
                ("Model", predicted),
                ("Measured", measured),
                ("Model − measured", predicted - measured),
            ] {
                ui.label(label);
                ui.monospace(format!("{value:.6} MHz"));
                ui.end_row();
            }
        });
        ui.collapsing("Model and measurements", |ui| {
            ui.label("H/h = A I·S + B (γe Sz − γn Iz). F(0) labels total spin at zero field. Along the field, mF stays fixed.");
            ui.label(format!("A = {:.6} MHz · γe = {:.6} MHz/mT · γn = {:.6} MHz/mT", model.coupling_mhz, model.electron_mhz_per_mt, model.nuclear_mhz_per_mt));
            ui.label("The model uses a point nucleus, the reduced-mass 1s orbital and electron g = 2. Radiative and nuclear-structure corrections account for differences at higher precision.");
            if isotope == Isotope::Hydrogen {
                ui.label(format!(
                    "At 0.037 mT the mF = 0 transition shifts by {:+.1} Hz from its zero-field frequency. The hydrogen beam measurement found +379 ± 102 Hz at 0.037 ± 0.0042 mT.",
                    hydrogen_beam_shift_hz()
                ));
                ui.hyperlink_to("Hydrogen beam measurement · Table 1", "https://arxiv.org/abs/1501.02635");
            }
            ui.hyperlink_to("Fermi contact calculation, Table I", "https://arxiv.org/pdf/2011.02779");
            ui.hyperlink_to("CODATA 2022 magnetic moments and constants", "https://doi.org/10.1103/RevModPhys.97.025002");
            ui.hyperlink_to("Measured atomic intervals · Kramida (2010)", "https://doi.org/10.1016/j.adt.2010.05.001");
        });
        open
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hydrogen_weak_field_shift_matches_beam_measurement() {
        let shift = hydrogen_beam_shift_hz();
        assert!((shift - 379.18).abs() < 0.01);
        assert!((shift - 379.).abs() < 102.);
    }

    #[test]
    fn every_selectable_level_replays_in_its_physical_product_basis() {
        for isotope in [Isotope::Hydrogen, Isotope::Deuterium] {
            let mut lesson = HyperfineLesson::new(isotope, 0.);
            for field in [-50., -3.5, 0., HYDROGEN_BEAM_FIELD_MT, 50.] {
                for branch in 0..lesson.levels.len() {
                    lesson.select(field, branch);
                    let level = &lesson.levels[branch];
                    let (circuit, spin) = lesson.preparation();
                    assert!(!circuit.steps.is_empty());
                    let replay = circuit.run_readout_prefix(circuit.steps.len());
                    assert!(replay.diagnostics.is_empty());
                    let state = replay.final_state_vector.unwrap();
                    let amplitudes = state.as_slice();
                    let overlap: f64 = amplitudes
                        .iter()
                        .zip(&level.amplitudes)
                        .map(|(actual, target)| f64::from(actual.re) * target)
                        .sum();
                    for (index, actual) in amplitudes.iter().enumerate() {
                        let target = level.amplitudes.get(index).copied().unwrap_or(0.);
                        assert!(
                            (f64::from(actual.re) - overlap.signum() * target)
                                .hypot(f64::from(actual.im))
                                < 2e-6
                        );
                    }
                    let energy = spin.model.expectation_mhz(field, amplitudes).unwrap();
                    assert!((energy - level.energy_mhz).abs() < 1e-7);
                }
            }
        }
    }

    #[test]
    fn zero_field_intervals_match_published_fermi_terms() {
        // Table I, arXiv:2011.02779, rounded to 1 Hz. Allow 5 Hz for
        // CODATA revisions between that publication and the 2022 inputs.
        for (isotope, reference) in [
            (Isotope::Hydrogen, 1418.840093),
            (Isotope::Deuterium, 326.967681),
        ] {
            let model = isotope.model();
            let levels = model.levels(0.);
            let gap = levels[2].energy_mhz - levels[1].energy_mhz;
            assert!((gap - reference).abs() < 0.000005, "{gap}");
            assert!(gap < isotope.measured_gap());
        }
    }
}
