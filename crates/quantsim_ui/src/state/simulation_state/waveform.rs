use super::{CompactAmplitudes, SimulationState};
use nalgebra::Complex;
use quantsim_core::BasisIndex;

pub(crate) const WAVEFORM_POINTS: usize = 64;

/// Point j is the amplitude of |first + j * stride⟩. Only this window is materialized.
#[derive(Debug)]
pub(crate) struct Waveform {
    pub first: BasisIndex,
    pub stride: BasisIndex,
    pub last_index: BasisIndex,
    pub points: Vec<Complex<f64>>,
    pub phase_reference: Option<BasisIndex>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{messages::Message, QCSimApp};

    #[test]
    fn wide_diagonal_tail_preserves_support_and_shows_relative_phase() {
        use quantsim_core::types::{Gate, Operation};
        let wires = 129u32;
        let mut steps = vec![vec![
            Operation::new(Gate::X, vec![0], vec![]),
            Operation::new(Gate::H, vec![1], vec![]),
        ]];
        for q in 2..wires {
            steps.push(vec![Operation::new(Gate::CX, vec![1, q], vec![])]);
        }
        steps.push(vec![
            Operation::new(Gate::Rz, vec![0], vec![0.35]),
            Operation::new(Gate::ZPow, vec![wires - 1], vec![0.25]),
        ]);
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            serde_json::json!({"num_qubits":wires,"steps":steps}).to_string(),
        ));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let state = &mut app.state.simulation_state;
        assert!(matches!(
            state.compact_amplitudes,
            Some(CompactAmplitudes::CliffordDiagonal(_))
        ));
        assert_eq!(state.wire_one_probabilities[0], 1.0);
        assert!(state.wire_one_probabilities[1..].iter().all(|&p| p == 0.5));
        let last = (BasisIndex::from(1u8) << wires) - 1u8;
        let samples = state.compact_samples.as_ref().unwrap();
        assert_eq!(samples.distinct, 2);
        assert!(samples
            .rows
            .iter()
            .all(|(s, _)| s == &last || s == &1u8.into()));
        state.set_waveform_window(1u8.into(), &last - 1u8);
        let wave = state.waveform().unwrap();
        assert_eq!(wave.phase_reference, Some(1u8.into()));
        assert_eq!(wave.points.len(), 2);
        assert!((wave.points[0] - std::f64::consts::FRAC_1_SQRT_2).norm() < 1e-12);
        assert!((wave.points[1] - Complex::new(0.5, 0.5)).norm() < 1e-12);
    }

    #[test]
    fn linear_mps_readout_uses_wire_marginals_and_reference_phase() {
        use quantsim_core::types::{Gate, Operation};

        for (wires, start) in [(22u32, 1u32), (23, 11), (129, 117)] {
            let angle = 0.4_f32;
            let mut steps = vec![
                vec![Operation::new(Gate::H, vec![start], vec![])],
                vec![Operation::new(Gate::Rz, vec![start], vec![angle])],
            ];
            for q in start..wires - 1 {
                steps.push(vec![Operation::new(Gate::CX, vec![q, q + 1], vec![])]);
            }
            let mut app = QCSimApp::default();
            app.handle_message(Message::UpdateCircuitFromJson(
                serde_json::json!({"num_qubits": wires, "steps": steps}).to_string(),
            ));
            app.handle_message(Message::RunSimulation);
            assert_eq!(app.state.ui_state.error_message, None);
            let state = &mut app.state.simulation_state;
            assert!(state.retained_paired_site_bytes().is_some());
            assert_eq!(state.wire_one_probabilities.len(), wires as usize);
            for (wire, &p) in state.wire_one_probabilities.iter().enumerate() {
                let expected = if wire < start as usize { 0.0 } else { 0.5 };
                assert!((p - expected).abs() < 1e-6);
            }
            let wave = state.waveform().unwrap();
            assert_eq!(wave.first, BasisIndex::ZERO);
            let first_bit = BasisIndex::from(1u8) << start;
            let dimension = BasisIndex::from(1u8) << wires;
            assert_eq!(wave.stride, first_bit);
            assert_eq!(wave.last_index, &dimension - 1u8);
            assert_eq!(wave.phase_reference, Some(BasisIndex::ZERO));

            let ones = dimension - first_bit;
            let samples = state.compact_samples.as_ref().unwrap();
            assert_eq!(samples.distinct, 2);
            assert!(samples
                .rows
                .iter()
                .all(|(bits, _)| bits == &BasisIndex::ZERO || bits == &ones));
            state.set_waveform_window(BasisIndex::ZERO, ones);
            let points = &state.waveform().unwrap().points;
            let scale = std::f64::consts::FRAC_1_SQRT_2;
            assert_eq!(points.len(), 2);
            assert!((points[0] - scale).norm() < 1e-12);
            assert!((points[1] - Complex::from_polar(scale, f64::from(angle))).norm() < 1e-12);
        }
    }

    #[test]
    fn fourier_lesson_prepares_the_register_then_builds_the_wave_one_phase_bit_at_a_time() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("fourier_wave_50.json".into()));
        // Number of wires in superposition, then the index bits contributing phase.
        let stages = [
            (1, 0),
            (2, 0),
            (5, 0),
            (6, 0),
            (50, 0),
            (50, 16),
            (50, 24),
            (50, 28),
            (50, 30),
            (50, 31),
        ];
        let circuit = &app.state.circuit_state.circuit;
        assert_eq!(circuit.steps.len(), stages.len());
        assert_eq!(circuit.steps.iter().map(Vec::len).sum::<usize>(), 55);
        assert_eq!(circuit.sections.len(), stages.len());
        for (index, section) in circuit.sections.iter().enumerate() {
            assert_eq!((section.start, section.end), (index + 1, index + 1));
            assert!(!section.description.trim().is_empty());
        }
        for (i, (active_wires, phase_bits)) in stages.into_iter().enumerate() {
            let step = i + 1;
            app.handle_message(Message::SelectTimestep(step));
            let readout = &app.state.simulation_state;
            assert_eq!(readout.wire_one_probabilities.len(), 50);
            for (wire, p) in readout.wire_one_probabilities.iter().enumerate() {
                let expected = if wire < active_wires { 0.5 } else { 0.0 };
                assert!((p - expected).abs() < 1e-6, "step {step}, wire {wire}");
            }
            let wave = readout.waveform().unwrap();
            assert_eq!(
                (&wave.first, &wave.stride, wave.points.len()),
                (&BasisIndex::ZERO, &1u8.into(), 64)
            );
            let occupied_indices = 1_u128 << active_wires;
            let magnitude = 1.0 / (occupied_indices as f64).sqrt();
            for (index, amp) in wave.points.iter().enumerate() {
                let angle = std::f64::consts::TAU * (index & phase_bits) as f64 / 32.0;
                let expected = if (index as u128) < occupied_indices {
                    Complex::from_polar(magnitude, angle)
                } else {
                    Complex::ZERO
                };
                assert!(
                    (*amp - expected).norm() < 1e-13,
                    "step {step}, index {index}"
                );
            }
        }
    }

    #[test]
    fn changing_executor_at_an_identity_gate_preserves_the_drawn_phase() {
        for wires in [2, 50] {
            let mut app = QCSimApp::default();
            app.handle_message(Message::UpdateCircuitFromJson(
                serde_json::json!({
                    "num_qubits": wires,
                    "steps": [
                        [{"id":"Y","qubits":[0]}, {"id":"H","qubits":[1]}],
                        [{"id":"SqrtZ","qubits":[1]}],
                        [{"id":"Rz","qubits":[1],"params":[0]}]
                    ]
                })
                .to_string(),
            ));
            // The 50-wire run switches from the tableau to the product backend at step 3.
            for step in [2, 3] {
                app.handle_message(Message::SelectTimestep(step));
                app.state
                    .simulation_state
                    .set_waveform_window(0u8.into(), 1u8.into());
                let wave = app.state.simulation_state.waveform().unwrap();
                assert_eq!(wave.phase_reference, Some(1u8.into()));
                let plus = std::f64::consts::FRAC_1_SQRT_2;
                assert!((wave.points[1] - plus).norm() < 1e-6);
                assert!((wave.points[3] - Complex::new(0.0, plus)).norm() < 1e-6);
            }
        }
    }

    #[test]
    fn indexed_waveform_tracks_a_manual_window_through_the_dense_handoff() {
        use quantsim_core::types::{Gate, Operation};
        let h_layer: Vec<_> = (0..10)
            .map(|q| Operation::new(Gate::H, vec![q], vec![]))
            .collect();
        let steps = vec![
            h_layer,
            vec![Operation::new(Gate::ZPow, vec![3], vec![0.25])],
            vec![Operation::new(Gate::CX, vec![3, 7], vec![])],
            vec![Operation::new(Gate::H, vec![3], vec![])],
        ];
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            serde_json::json!({"num_qubits":10, "steps":steps}).to_string(),
        ));
        app.handle_message(Message::SelectTimestep(3));
        app.state
            .simulation_state
            .set_waveform_window(980u32.into(), 5u8.into());
        for step in [3, 4, 2] {
            app.handle_message(Message::SelectTimestep(step));
            let state = &app.state.simulation_state;
            assert_eq!(state.has_phase_index(), step != 4);
            let eager = app
                .state
                .circuit_state
                .circuit
                .run_readout_prefix(step)
                .final_state_vector
                .unwrap();
            let wave = state.waveform().unwrap();
            assert_eq!(wave.first, 980u32.into());
            assert_eq!(wave.stride, 5u8.into());
            assert_eq!(wave.points.len(), 9);
            assert_eq!(wave.phase_reference, Some(BasisIndex::ZERO));
            let reference = Complex::new(f64::from(eager[0].re), f64::from(eager[0].im));
            let phase = reference.conj() / reference.norm();
            for (j, &point) in wave.points.iter().enumerate() {
                let expected = eager[980 + j * 5];
                assert_eq!(
                    point,
                    Complex::new(f64::from(expected.re), f64::from(expected.im)) * phase
                );
            }
        }
    }

    #[test]
    fn a_manual_window_survives_scrubbing_and_handles_the_last_basis_index() {
        for (wires, last_index) in [(64, u128::from(u64::MAX)), (128, u128::MAX)] {
            let mut app = QCSimApp::default();
            app.handle_message(Message::ChangeQubits(wires));
            app.handle_message(Message::SelectTimestep(0));
            app.state
                .simulation_state
                .set_waveform_window(1u8.into(), (last_index - 1).into());
            let wave = app.state.simulation_state.waveform().unwrap();
            assert_eq!(wave.points, [Complex::ZERO; 2]);
            assert_eq!(&wave.first + &wave.stride, last_index.into());
            app.handle_message(Message::SelectTimestep(1));
            let wave = app.state.simulation_state.waveform().unwrap();
            assert_eq!(
                (&wave.first, &wave.stride, &wave.last_index),
                (&1u8.into(), &(last_index - 1).into(), &last_index.into())
            );
            app.state.simulation_state.reset_waveform_window();
            assert_eq!(
                app.state.simulation_state.waveform().unwrap().first,
                BasisIndex::ZERO
            );
        }
    }
}

impl SimulationState {
    pub(crate) fn waveform(&self) -> Option<&Waveform> {
        self.waveform.as_ref()
    }

    pub(crate) fn set_waveform_window(&mut self, first: BasisIndex, stride: BasisIndex) {
        self.manual_window = Some((first, stride.max(1u8.into())));
        self.refresh_waveform();
    }

    pub(crate) fn reset_waveform_window(&mut self) {
        self.manual_window = None;
        self.refresh_waveform();
    }

    pub(crate) fn replace_compact_readout(&mut self, mut next: Self) {
        if let Some((first, stride)) = self.manual_window.take() {
            next.set_waveform_window(first, stride);
        }
        *self = next;
    }

    pub(super) fn refresh_waveform(&mut self) {
        let wires = self.wire_one_probabilities.len();
        if wires == 0 {
            self.waveform = None;
            return;
        }
        let last_index = (BasisIndex::from(1u8) << wires) - 1u8;
        let small_window = (BasisIndex::ZERO, BasisIndex::from(1u8));
        let default_window = if last_index < WAVEFORM_POINTS.into() {
            &small_window
        } else {
            &self.auto_window
        };
        let (first, stride) = self.manual_window.as_ref().unwrap_or(default_window);
        let first = first.min(&last_index).clone();
        let indices = std::iter::successors(Some(first.clone()), |index| Some(index + stride))
            .take(WAVEFORM_POINTS)
            .take_while(|index| index <= &last_index);
        let (points, phase_reference) = match &self.compact_amplitudes {
            Some(view) => {
                let phase = match view {
                    CompactAmplitudes::Stabilizer(_) => Complex::ONE,
                    CompactAmplitudes::CliffordDiagonal(state) => state.reference_phase().conj(),
                    CompactAmplitudes::PairedSite(_, reference_phase) => reference_phase.conj(),
                    CompactAmplitudes::Product(state) => state.reference_phase().conj(),
                    CompactAmplitudes::Grouped(state) => state.reference_phase().conj(),
                    CompactAmplitudes::Monomial(state) => state.reference_phase().conj(),
                };
                let points = indices
                    .map(|k| {
                        self.basis_amplitude_wide(&k).expect("index within register") * phase
                    })
                    .collect();
                (points, Some(self.auto_window.0.clone()))
            }
            None => {
                let reference_index = &self.auto_window.0;
                let reference = self
                    .basis_amplitude(usize::try_from(reference_index).expect("joint-state address"))
                    .expect("valid reference address");
                let reference = Complex::new(f64::from(reference.re), f64::from(reference.im));
                let phase = if reference == Complex::ZERO {
                    Complex::ONE
                } else {
                    reference.conj() / reference.norm()
                };
                let points = indices
                    .map(|k| {
                        let a = self
                            .basis_amplitude(usize::try_from(&k).expect("joint-state address"))
                            .expect("valid waveform address");
                        Complex::new(f64::from(a.re), f64::from(a.im)) * phase
                    })
                    .collect();
                (
                    points,
                    (reference != Complex::ZERO).then(|| reference_index.clone()),
                )
            }
        };
        self.waveform = Some(Waveform {
            first,
            stride: stride.clone(),
            last_index,
            points,
            phase_reference,
        });
    }
}
