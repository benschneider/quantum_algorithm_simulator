use crate::{messages::Message, QCSimApp};

#[test]
fn both_budgeted_period_lessons_match_full_editor_runs_at_every_step() {
    for (modulus, first_skip, witness) in [(15, 3, 8), (221, 2, 14)] {
        let template = format!("period_finding_{modulus}.json");
        let mut full = QCSimApp::default();
        let mut limited = QCSimApp::default();
        for app in [&mut full, &mut limited] {
            app.handle_message(Message::LoadTemplate(template.clone()));
            assert_eq!(app.state.circuit_state.circuit.num_qubits, witness + 1);
        }
        limited.handle_message(Message::SetWalkthroughBudgetKiB(Some(1)));
        let depth = full.state.circuit_state.circuit.steps.len();
        let mut compared = 0;
        let mut unknown = 0;
        let mut max_error = 0.0_f64;
        for step in 0..=depth {
            let action = if step == depth {
                Message::RunSimulation
            } else {
                Message::ReadInspectorStep(step)
            };
            full.handle_message(action.clone());
            limited.handle_message(action);
            assert_eq!(full.state.ui_state.error_message, None);
            assert_eq!(limited.state.ui_state.error_message, None);
            let reference = &full.state.simulation_state.wire_one_probabilities;
            let readout = limited.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(readout.wire_one.len(), reference.len());
            assert_eq!(reference.len(), witness + 1);
            assert_eq!(
                readout.first_skipped_step,
                (step >= first_skip).then_some(first_skip)
            );
            for (q, (&got, &expected)) in readout.wire_one.iter().zip(reference).enumerate() {
                if let Some(value) = got {
                    compared += 1;
                    let error = (value - expected).abs();
                    assert!(
                        error < 2e-6,
                        "N={modulus}, step {step}, q{q}: {value} vs {expected}"
                    );
                    max_error = max_error.max(error);
                } else {
                    unknown += 1;
                    assert!(step >= first_skip && q != witness);
                }
            }
            let witness_value = if step == 0 {
                0.0
            } else if step == depth {
                0.75
            } else {
                0.25
            };
            assert!((readout.wire_one[witness].unwrap() - witness_value).abs() < 2e-6);
            if step == depth {
                assert!(readout.wire_one[..witness].iter().all(Option::is_none));
                assert!(full.state.simulation_state.ancilla_register.is_some());
                assert!(limited.state.simulation_state.quantum_state.is_none());
                assert!(limited.state.simulation_state.ancilla_register.is_none());
            }
        }
        eprintln!("N={modulus}, {depth} columns, cap 1 KiB: compared {compared} wire values, {unknown} unknowns, max absolute difference {max_error:.3e}");
        limited.handle_message(Message::SelectTimestep(1));
        assert_eq!(
            limited
                .state
                .simulation_state
                .walkthrough
                .as_ref()
                .unwrap()
                .first_skipped_step,
            None
        );
        limited.handle_message(Message::SetWalkthroughBudgetKiB(None));
        limited.handle_message(Message::RunSimulation);
        assert!(limited.state.simulation_state.walkthrough.is_none());
        assert_eq!(
            limited.state.simulation_state.ancilla_register,
            full.state.simulation_state.ancilla_register
        );
    }
}
