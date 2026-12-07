//! The coupled spin basis for one proton and one neutron in an S wave.
use super::{deuteron_binding, open_in_editor};
use egui::Ui;
use quantsim_core::{
    circuit::{Circuit, CircuitSection, QubitLayout},
    core::engine::QuantumState,
    types::{Gate, Operation},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PairSpin {
    TripletDown,
    TripletZero,
    TripletUp,
    Singlet,
}

impl PairSpin {
    const ALL: [Self; 4] = [
        Self::TripletDown,
        Self::TripletZero,
        Self::TripletUp,
        Self::Singlet,
    ];

    fn label(self) -> &'static str {
        match self {
            Self::TripletDown => "Triplet, m = -1",
            Self::TripletZero => "Triplet, m = 0",
            Self::TripletUp => "Triplet, m = +1",
            Self::Singlet => "Singlet, m = 0",
        }
    }

    fn state_label(self) -> &'static str {
        match self {
            Self::TripletDown => "|00>",
            Self::TripletZero => "(|01> + |10>) / sqrt(2)",
            Self::TripletUp => "|11>",
            Self::Singlet => "(|01> - |10>) / sqrt(2)",
        }
    }

    fn circuit(self) -> Circuit {
        let mut circuit = Circuit::new(2);
        circuit.layout = Some(QubitLayout::line(2));
        let mut step = |ops, label: &str, description: &str| {
            circuit.steps.push(ops);
            let i = circuit.steps.len();
            circuit
                .set_section(
                    None,
                    CircuitSection {
                        start: i,
                        end: i,
                        label: label.into(),
                        description: description.into(),
                        automatic: false,
                    },
                )
                .expect("each section labels its own preparation step");
        };
        let x = |q| Operation::new(Gate::X, vec![q], vec![]);
        match self {
            Self::TripletDown => step(
                vec![],
                "Both down",
                "The initial state already has both spins down.",
            ),
            Self::TripletUp => step(
                vec![x(0), x(1)],
                "Flip both spins",
                "Turn both spins up with independent X gates.",
            ),
            Self::TripletZero | Self::Singlet => {
                step(
                    vec![x(1)],
                    "Flip neutron",
                    "Start with the neutron up and the proton down.",
                );
                step(
                    vec![Operation::new(Gate::H, vec![0], vec![])],
                    "Superpose proton",
                    "Give the two proton projections equal amplitude.",
                );
                step(vec![Operation::new(Gate::CX, vec![0, 1], vec![])], "Correlate spins", "Flip the neutron when the proton is up. The opposite-spin terms now add in phase.");
                if self == Self::Singlet {
                    step(
                        vec![Operation::new(Gate::Z, vec![1], vec![])],
                        "Change relative sign",
                        "Reverse the sign of the neutron-up term to prepare the singlet.",
                    );
                }
            }
        }
        circuit
    }

    pub(crate) fn show_context(
        self,
        ui: &mut Ui,
        step: usize,
        state: Option<&QuantumState>,
    ) -> bool {
        ui.label(format!("Preparation target   {}", self.label()));
        ui.monospace(self.state_label());
        ui.weak(
            "q0 is the proton and q1 is the neutron. In |q1 q0>, 0 is spin down and 1 is spin up.",
        );
        let Some(state) = state else {
            return ui.small_button("Read step spins").clicked();
        };
        let Some(weights) = spin_probabilities(state) else {
            ui.label("Spin readout requires a normalized two-qubit state.");
            return false;
        };
        ui.label(format!("Step {step} · total spin probabilities"));
        egui::Grid::new("pn_spin_probabilities").show(ui, |ui| {
            for (label, probability) in [
                ("Triplet (S = 1)", weights[0] + weights[1] + weights[2]),
                ("Singlet (S = 0)", weights[3]),
            ] {
                ui.label(label);
                ui.monospace(format!("{:.2}%", 100. * probability));
                ui.end_row();
            }
        });
        false
    }
}

// Project the actual complex vector onto the coupled basis, including coherences.
// Register ordering is neutron, proton when read from left to right.
pub(super) fn spin_probabilities(state: &QuantumState) -> Option<[f64; 4]> {
    let &[down, proton_up, neutron_up, up] = state.state_vector.as_slice() else {
        return None;
    };
    if state.num_qubits != 2 {
        return None;
    }
    let [down, proton_up, neutron_up, up] = [down, proton_up, neutron_up, up]
        .map(|v| nalgebra::Complex::new(f64::from(v.re), f64::from(v.im)));
    let total = down.norm_sqr() + proton_up.norm_sqr() + neutron_up.norm_sqr() + up.norm_sqr();
    if !total.is_finite() || total <= 0.0 {
        return None;
    }
    Some([
        down.norm_sqr() / total,
        0.5 * (proton_up + neutron_up).norm_sqr() / total,
        up.norm_sqr() / total,
        0.5 * (proton_up - neutron_up).norm_sqr() / total,
    ])
}

#[derive(Debug)]
pub(super) struct DeuteronLesson {
    selected: PairSpin,
    circuit: Circuit,
    confirm: bool,
}

impl Default for DeuteronLesson {
    fn default() -> Self {
        let selected = PairSpin::TripletZero;
        Self {
            selected,
            circuit: selected.circuit(),
            confirm: false,
        }
    }
}

impl DeuteronLesson {
    pub(super) fn show(&mut self, ui: &mut Ui) -> bool {
        ui.heading("Proton and neutron in the deuteron");
        ui.label("One proton and one neutron form a single nucleus. In this S-wave model their orbital angular momentum is zero. The bound deuteron is in the spin-1 triplet channel. The spin-0 singlet is unbound.");
        let mut selected = self.selected;
        ui.horizontal_wrapped(|ui| {
            ui.label("Prepare spin state");
            egui::ComboBox::from_id_salt("deuteron_spin_state")
                .selected_text(selected.label())
                .show_ui(ui, |ui| {
                    for spin in PairSpin::ALL {
                        ui.selectable_value(&mut selected, spin, spin.label());
                    }
                });
        });
        if selected != self.selected {
            self.selected = selected;
            self.circuit = selected.circuit();
            self.confirm = false;
        }
        ui.monospace(selected.state_label());
        ui.weak("Wire order |neutron proton>, with 0 down and 1 up.");
        if matches!(selected, PairSpin::TripletZero | PairSpin::Singlet) {
            ui.label("Both m = 0 states give the same up/down counts on each wire. Their relative sign determines the total spin.");
        }
        let open = open_in_editor(ui, &mut self.confirm);
        ui.separator();
        deuteron_binding::show(ui);
        open
    }

    pub(super) fn reset_confirmation(&mut self) {
        self.confirm = false;
    }

    pub(super) fn preparation(&self) -> (&Circuit, PairSpin) {
        (&self.circuit, self.selected)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_spin_preparation_has_its_coupled_basis_projection() {
        for (target, spin) in PairSpin::ALL.into_iter().enumerate() {
            let circuit = spin.circuit();
            assert_eq!(circuit.sections.len(), circuit.steps.len());
            let result = circuit.run_readout_prefix(circuit.steps.len());
            assert!(result.diagnostics.is_empty());
            let state =
                QuantumState::from_evolved_vector(2, result.final_state_vector.unwrap()).unwrap();
            let probabilities = spin_probabilities(&state).unwrap();
            for (index, probability) in probabilities.into_iter().enumerate() {
                assert!((probability - if index == target { 1.0 } else { 0.0 }).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn singlet_circuit_changes_the_measured_spin_one_gate_at_a_time() {
        let circuit = PairSpin::Singlet.circuit();
        for (step, singlet) in [0.0, 0.5, 0.25, 0.0, 1.0].into_iter().enumerate() {
            let result = circuit.run_readout_prefix(step);
            assert!(result.diagnostics.is_empty());
            let state =
                QuantumState::from_evolved_vector(2, result.final_state_vector.unwrap()).unwrap();
            assert!((spin_probabilities(&state).unwrap()[3] - singlet).abs() < 1e-6);
        }
    }

    #[test]
    fn opposite_spin_projection_depends_on_complex_relative_phase() {
        let mut state = QuantumState::new(2);
        state.state_vector.fill(Default::default());
        let v = std::f32::consts::FRAC_1_SQRT_2;
        state.state_vector[1].im = v;
        state.state_vector[2].re = v;
        assert_eq!(spin_probabilities(&state), Some([0.0, 0.5, 0.0, 0.5]));
        state.state_vector[2] = -state.state_vector[1];
        assert_eq!(spin_probabilities(&state), Some([0.0, 0.0, 0.0, 1.0]));
        assert_eq!(spin_probabilities(&QuantumState::new(3)), None);
    }
}
