use super::{CompactAmplitudes, SimulationState};
use quantsim_core::circuit::Circuit;
use quantsim_core::core::schmidt::{cut_readout, CutSpectrumSummary, MAX_SCHMIDT_QUBITS};
use quantsim_core::mps_ladder::{cut_bound, CutOrder};
use quantsim_core::BasisIndex;

#[derive(Debug)]
pub(crate) struct CutInspection {
    pub step: usize,
    pub order: CutOrder,
    pub left_sites: usize,
    pub rank_bound: Result<BasisIndex, String>,
    pub crossing_gates: Vec<usize>,
    pub state_readout: Option<Result<CutSpectrumSummary, String>>,
}

impl SimulationState {
    pub(crate) fn inspect_cut(
        &mut self,
        circuit: &Circuit,
        step: usize,
        order: CutOrder,
        left_sites: usize,
    ) -> &CutInspection {
        let needs_update = self
            .cut
            .as_ref()
            .is_none_or(|cut| (cut.step, cut.order, cut.left_sites) != (step, order, left_sites));
        if needs_update {
            let wires = circuit.num_qubits;
            let (rank_bound, crossing_gates) = match cut_bound(circuit, step, order, left_sites) {
                Ok(bound) => (Ok(bound.rank), bound.crossing_gates),
                Err(message) => {
                    // An imported entangled input can still be measured and its gates drawn.
                    let crossing = step
                        .checked_sub(1)
                        .and_then(|i| circuit.steps.get(i))
                        .into_iter()
                        .flatten()
                        .enumerate()
                        .filter(|(_, op)| order.crosses(&op.qubits, wires, left_sites))
                        .map(|(index, _)| index)
                        .collect();
                    (Err(message), crossing)
                }
            };
            let state_readout = if let Some(CompactAmplitudes::Grouped(state)) =
                &self.compact_amplitudes
            {
                Some(state.cut_readout(order, left_sites))
            } else if let Some(CompactAmplitudes::PairedSite(state, _)) = &self.compact_amplitudes {
                Some(state.cut_readout(order, left_sites).and_then(|result| {
                    result.map(CutSpectrumSummary::from).ok_or_else(|| "This interleaved MPS cut exceeds the cut readout’s workspace or work limit.".into())
                }))
            } else if matches!(self.compact_amplitudes, Some(CompactAmplitudes::Product(_))) {
                Some(order.site_count(wires).and_then(|sites| {
                    if (1..sites).contains(&left_sites) {
                        Ok(CutSpectrumSummary {
                            rank: Some(1),
                            certified_rank: Some(1u8.into()),
                            entropy_bits: 0.0,
                        })
                    } else {
                        Err("The cut must have at least one site on each side.".into())
                    }
                }))
            } else if wires > MAX_SCHMIDT_QUBITS {
                None
            } else if let Some(state) = &self.quantum_state {
                Some(
                    cut_readout(state.state_vector.as_slice(), wires, order, left_sites)
                        .map(Into::into),
                )
            } else if self.has_phase_index() {
                // Only opening this cut needs the complete state. At the Schmidt
                // limit its temporary amplitude buffer occupies at most 512 KiB.
                let amplitudes: Vec<_> = (0..1 << wires)
                    .map(|index| self.basis_amplitude(index).expect("valid basis address"))
                    .collect();
                Some(cut_readout(&amplitudes, wires, order, left_sites).map(Into::into))
            } else {
                None
            };
            self.cut = Some(CutInspection {
                step,
                order,
                left_sites,
                rank_bound,
                crossing_gates,
                state_readout,
            });
        }
        self.cut
            .as_ref()
            .expect("the selected cut has been analyzed")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{messages::Message, QCSimApp};
    use nalgebra::Complex;

    #[test]
    fn editor_reads_product_and_mps_cuts_as_the_prefix_changes() {
        use serde_json::json;
        let wires = 32;
        let mut steps = vec![(0..wires)
            .map(|q| json!({"id":"Ry","qubits":[q],"params":[0.73]}))
            .collect::<Vec<_>>()];
        for q in 1..wires {
            steps.push(vec![json!({"id":"CRz","qubits":[q-1,q],"params":[0.125]})]);
        }
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":wires,"steps":steps}).to_string(),
        ));
        app.handle_message(Message::RunSimulation);
        assert!(app.state.ui_state.error_message.is_none());
        let circuit = &app.state.circuit_state.circuit;
        let sim = &mut app.state.simulation_state;
        assert!(matches!(
            sim.compact_amplitudes,
            Some(CompactAmplitudes::PairedSite(..))
        ));
        let shots = sim.compact_samples.as_ref().unwrap().rows.clone();
        for (order, cut) in [(CutOrder::WireOrder, 16), (CutOrder::WireOrder, 17)] {
            let measured = sim
                .inspect_cut(circuit, wires, order, cut)
                .state_readout
                .as_ref()
                .unwrap()
                .as_ref()
                .unwrap();
            assert_eq!(measured.rank, Some(2));
            assert!(measured.entropy_bits > 0.0);
        }
        let scattered = sim
            .inspect_cut(circuit, wires, CutOrder::PairedColumns, 1)
            .state_readout
            .as_ref()
            .unwrap()
            .as_ref()
            .unwrap();
        assert_eq!(scattered.rank, Some(4));
        assert_eq!(sim.compact_samples.as_ref().unwrap().rows, shots);
        assert!(sim.quantum_state.is_none());
        app.handle_message(Message::SelectTimestep(1));
        let sim = &mut app.state.simulation_state;
        assert!(matches!(
            sim.compact_amplitudes,
            Some(CompactAmplitudes::Product(_))
        ));
        let actual = sim
            .inspect_cut(&app.state.circuit_state.circuit, 1, CutOrder::WireOrder, 16)
            .state_readout
            .as_ref()
            .unwrap()
            .as_ref()
            .unwrap();
        assert_eq!(
            *actual,
            CutSpectrumSummary {
                rank: Some(1),
                certified_rank: Some(1u8.into()),
                entropy_bits: 0.0
            }
        );
    }

    #[test]
    fn imported_state_keeps_its_dense_readout_when_the_gate_bound_is_unavailable() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("bell.json".into()));
        app.handle_message(Message::DeleteGate(0, 0)); // Leave only CX.
        let a = std::f64::consts::FRAC_1_SQRT_2;
        app.handle_message(Message::ApplyInitialStateFromEditor(
            [a, 0.0, 0.0, a].map(|x| Complex::new(x, 0.0)).to_vec(),
        ));
        for (step, rank) in [(0, 2), (2, 1)] {
            app.handle_message(Message::SelectTimestep(step));
            let analysis = app.state.simulation_state.inspect_cut(
                &app.state.circuit_state.circuit,
                step,
                CutOrder::WireOrder,
                1,
            );
            assert!(analysis.rank_bound.is_err());
            assert_eq!(
                analysis
                    .state_readout
                    .as_ref()
                    .unwrap()
                    .as_ref()
                    .unwrap()
                    .rank,
                Some(rank)
            );
            assert_eq!(analysis.crossing_gates.len(), usize::from(step == 2));
        }
        app.handle_message(Message::ResetInitialState);
        assert!(app.state.simulation_state.cut.is_none());
        let analysis = app.state.simulation_state.inspect_cut(
            &app.state.circuit_state.circuit,
            2,
            CutOrder::WireOrder,
            1,
        );
        assert_eq!(analysis.rank_bound, Ok(2u8.into()));
        assert!(analysis.state_readout.is_none());
    }
}
