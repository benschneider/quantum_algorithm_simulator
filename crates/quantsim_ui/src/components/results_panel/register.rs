use crate::state::SimulationState;
use egui_plot::{Bar, BarChart, Plot};
use quantsim_core::circuit::{Circuit, CircuitSection, QubitRole};

/// Marginalize over the other wires before displaying a counting-register spectrum.
/// Keeping at most 256 bars makes individual outcomes inspectable in the editor.
pub(crate) fn ancilla_register(
    circuit: &Circuit,
    readout: &SimulationState,
) -> Option<(Vec<usize>, Vec<f64>)> {
    if readout.quantum_state.is_none() && !readout.has_phase_index() {
        return None;
    }
    let wires: Vec<_> = circuit
        .qubit_roles
        .iter()
        .enumerate()
        .filter_map(|(wire, role)| (*role == Some(QubitRole::Ancilla)).then_some(wire))
        .take(9)
        .collect();
    if !(1..=8).contains(&wires.len()) {
        return None;
    }
    let outcomes = 1 << wires.len();
    if readout.has_phase_index() {
        // Uniform joint probabilities stay uniform after summing over spectators.
        return Some((wires, vec![1.0 / outcomes as f64; outcomes]));
    }
    let state = readout.quantum_state.as_ref()?;
    let mut probabilities = vec![0.0; outcomes];
    for (index, amp) in state.state_vector.iter().enumerate() {
        let mass = f64::from(amp.norm_sqr());
        if mass > 0.0 {
            let address = wires
                .iter()
                .enumerate()
                .fold(0, |a, (i, wire)| a | ((index >> wire) & 1) << i);
            probabilities[address] += mass;
        }
    }
    Some((wires, probabilities))
}

pub(super) fn show(
    ui: &mut egui::Ui,
    wires: &[usize],
    probabilities: &[f64],
    section: Option<&CircuitSection>,
) {
    let fourier_step = section.is_some_and(|s| s.label == "Inverse Fourier transform");
    egui::CollapsingHeader::new("Ancilla register probabilities")
        .default_open(fourier_step)
        .id_salt(("ancilla_register", wires, fourier_step))
        .show(ui, |ui| {
            let register = wires
                .iter()
                .rev()
                .map(|q| format!("q{q}"))
                .collect::<Vec<_>>()
                .join(" ");
            ui.small(format!("Outcome bits, most significant first: {register}"));
            let bars = probabilities
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    Bar::new(i as f64, p * 100.0).width(0.8).name(format!(
                        "Outcome {i} ({i:0width$b}) · {:.2}%",
                        p * 100.0,
                        width = wires.len()
                    ))
                })
                .collect();
            let chart = BarChart::new("Register probability", bars)
                .element_formatter(Box::new(|bar, _| bar.name.clone()));
            Plot::new(("ancilla_register_plot", wires))
                .height(140.)
                .x_axis_label("Register outcome")
                .y_axis_label("P (%)")
                .show(ui, |plot| plot.bar_chart(chart));
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn register_uses_wire_order_and_sums_over_unobserved_wires() {
        let mut circuit = Circuit::new(4);
        circuit.qubit_roles[1] = Some(QubitRole::Ancilla);
        circuit.qubit_roles[3] = Some(QubitRole::Ancilla);
        let mut amps = vec![nalgebra::Complex::new(0.0, 0.0); 16];
        // q3:q1 = 01 twice (different spectator bits), and 10 twice.
        for index in [2, 7, 8, 13] {
            amps[index].re = 0.5;
        }
        let state = quantsim_core::core::engine::QuantumState::from_vector(4, &amps).unwrap();
        let mut readout = SimulationState::default();
        readout.quantum_state = Some(state);
        let (wires, probabilities) = ancilla_register(&circuit, &readout).unwrap();
        assert_eq!(wires, [1, 3]);
        assert_eq!(probabilities, [0.0, 0.5, 0.5, 0.0]);
    }
}
