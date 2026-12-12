use crate::messages::Message;
use crate::state::simulation_state::COMPACT_SHOTS;
use crate::state::ui_state::{CentralPanelTab, LayoutView};
use crate::QCSimApp;
use quantsim_core::types::Gate;
use quantsim_core::BasisIndex;

#[test]
fn ghz_bridge_retains_exact_independent_readouts_and_recovers_after_an_edit() {
    use crate::state::simulation_state::StepAvailability;

    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("ghz_workspace_bridge.json".into()));
    assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), Some(1024 * 1024));
    let mut exact = QCSimApp::default();
    exact.handle_message(Message::LoadTemplate("ghz_workspace_bridge.json".into()));
    exact.handle_message(Message::SetWalkthroughBudgetKiB(None));
    for budget in [2048, 968, 936, 256, 896] {
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
        for step in 0..=8 {
            app.handle_message(Message::SelectTimestep(step));
            exact.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            assert_eq!(exact.state.ui_state.error_message, None);
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            let reference = &exact.state.simulation_state.wire_one_probabilities;
            let partial = trace.wire_one.iter().any(Option::is_none);
            if step >= 6 {
                let tableau = if step == 8 { 968 } else { 936 };
                let bytes = if budget < tableau && budget >= 512 { 512 } else { tableau };
                assert_eq!(trace.required_bytes, Some(bytes));
            }
            assert_eq!(trace.wire_one.len(), 29);
            assert_eq!(reference.len(), 29);
            for (q, (&value, &expected)) in trace.wire_one.iter().zip(reference).enumerate() {
                if budget >= 512 || step >= 5 {
                    let unknown = budget == 256 && matches!(q, 7 | 11 | 13 | 21 | 25 | 27);
                    assert_eq!(value.is_none(), unknown, "{budget} B, step {step}, q{q}");
                }
                if let Some(p) = value {
                    assert!((p - expected).abs() < 1e-6, "{budget} B, step {step}, q{q}");
                }
            }
            let mark = app.state.circuit_state.walkthrough_steps.get(&step).map(|m| &m.availability);
            assert_eq!(mark, partial.then_some(&StepAvailability::Partial));
        }
    }
    // At 896 B, the separate 14- and 15-wire tableaux fit after removing the bridge.
    app.handle_message(Message::DeleteGate(0, 5));
    app.handle_message(Message::RunSimulation);
    let restored = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert!(restored.wire_one.iter().all(|v| v.is_some_and(|p| (p - 0.5).abs() < 1e-6)));
    app.handle_message(Message::PlaceMultiQubitGate(Gate::CZ, vec![0, 14], 5));
    app.handle_message(Message::RunSimulation);
    let reconnected = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert!(reconnected.wire_one.iter().all(|v| v.is_some_and(|p| (p - 0.5).abs() < 1e-6)));
}

#[test]
fn sycamore_echo_returns_the_phase_flip_to_q23() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("sycamore_echo_53.json".into()));
    assert_eq!(app.state.ui_state.error_message, None);
    assert_eq!(
        app.state.ui_state.active_central_tab,
        CentralPanelTab::Layout
    );
    assert_eq!(app.state.ui_state.layout_view, LayoutView::Plane);
    let circuit = &app.state.circuit_state.circuit;
    assert_eq!(circuit.num_qubits, 53);
    let layout = circuit.layout.as_ref().unwrap();
    for op in circuit.steps.iter().flatten() {
        if let [a, b] = op.qubits.as_slice() {
            let (a, b) = (*a as usize, *b as usize);
            assert!(layout.links.contains(&[a, b]) || layout.links.contains(&[b, a]));
        }
    }
    for step in [8, 9] {
        app.handle_message(Message::SelectTimestep(step));
        assert_eq!(
            app.state.simulation_state.wire_one_probabilities,
            vec![0.5; 53]
        );
        let all_ones = (BasisIndex::from(1u8) << 53usize) - 1u8;
        let samples = app.state.simulation_state.compact_samples.as_ref().unwrap();
        assert_eq!(samples.distinct, 2);
        assert!(samples
            .rows
            .iter()
            .all(|(bits, _)| *bits == BasisIndex::ZERO || *bits == all_ones));
    }
    for phase_flip in [true, false] {
        if !phase_flip {
            app.handle_message(Message::DeleteGate(33, 8));
        }
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(app.state.ui_state.current_timestep, 17);
        let expected = BasisIndex::from(u8::from(phase_flip)) << 23usize;
        let samples = app.state.simulation_state.compact_samples.as_ref().unwrap();
        assert_eq!(samples.rows, [(expected, COMPACT_SHOTS)]);
    }
}

#[test]
fn bell_256_pairs_only_the_endpoint_bits() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("bell_256.json".into()));
    app.handle_message(Message::RunSimulation);
    assert_eq!(app.state.ui_state.error_message, None);
    assert_eq!(app.state.ui_state.current_timestep, 2);
    let readout = &app.state.simulation_state;
    let mut expected = vec![0.0; 256];
    expected[0] = 0.5;
    expected[255] = 0.5;
    assert_eq!(readout.wire_one_probabilities, expected);
    let endpoints = (BasisIndex::from(1u8) << 255usize) + 1u8;
    let samples = readout.compact_samples.as_ref().unwrap();
    assert_eq!(samples.distinct, 2);
    assert!(samples
        .rows
        .iter()
        .all(|(bits, _)| *bits == BasisIndex::ZERO || *bits == endpoints));
}

#[test]
fn phase_echo_512_returns_to_zero_until_one_inverse_rotation_is_removed() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("phase_echo_512.json".into()));
    app.handle_message(Message::RunSimulation);
    assert_eq!(app.state.ui_state.error_message, None);
    assert_eq!(app.state.ui_state.current_timestep, 4);
    let readout = &app.state.simulation_state;
    assert_eq!(readout.wire_one_probabilities.len(), 512);
    assert!(readout.wire_one_probabilities.iter().all(|&p| p < 1e-6));
    assert_eq!(
        readout.compact_samples.as_ref().unwrap().rows,
        [(BasisIndex::ZERO, COMPACT_SHOTS)]
    );

    app.handle_message(Message::DeleteGate(0, 2));
    app.handle_message(Message::RunSimulation);
    assert_eq!(app.state.ui_state.error_message, None);
    let probabilities = &app.state.simulation_state.wire_one_probabilities;
    let expected = std::f64::consts::FRAC_PI_8.sin().powi(2);
    assert!((probabilities[0] - expected).abs() < 1e-6);
    assert!(probabilities[1..].iter().all(|&p| p < 1e-6));
}

#[test]
fn grouped_blocks_1024_bridge_changes_correlations_with_equal_wire_marginals() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("grouped_blocks_1024.json".into()));
    assert_eq!(app.state.circuit_state.num_timesteps, 5);
    // An extra CNOT reads the q4/q5 disagreement probability directly on q4.
    app.handle_message(Message::ChangeTimesteps(6));
    app.handle_message(Message::PlaceMultiQubitGate(Gate::CX, vec![5, 4], 5));

    for bridged in [true, false] {
        if !bridged {
            app.handle_message(Message::DeleteGate(3, 4));
        }
        app.handle_message(Message::SelectTimestep(5));
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &app.state.simulation_state;
        assert_eq!(readout.wire_one_probabilities.len(), 1024);
        for (wire, &p) in readout.wire_one_probabilities.iter().enumerate() {
            assert!((p - 0.5).abs() < 1e-6, "q{wire}: {p}");
            let size = if bridged && wire < 8 { 8 } else { 4 };
            let group = readout.group_wires(wire).unwrap();
            assert_eq!(group.len(), size);
            assert!(group.iter().all(|&q| q as usize / size == wire / size));
        }

        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let disagreement = app.state.simulation_state.wire_one_probabilities[4];
        let expected = if bridged { 0.5 } else { 0.0 };
        assert!((disagreement - expected).abs() < 1e-6);
    }
}

#[test]
fn ising_template_shows_interference_and_respects_the_lesson_budget() {
    let mut app = QCSimApp::default();
    app.state.ui_state.active_central_tab = CentralPanelTab::Molecule;
    app.handle_message(Message::LoadTemplate("ising_chain_1000.json".into()));
    assert_eq!(
        app.state.ui_state.active_central_tab,
        CentralPanelTab::Circuit
    );
    assert!(app.state.ui_state.show_results_window);
    assert_eq!(app.state.ui_state.current_timestep, 1);
    assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), Some(180 * 1024));
    assert_eq!(app.state.circuit_state.num_timesteps, 9);
    let theta = std::f64::consts::FRAC_PI_4;
    for step in 0..=9 {
        app.handle_message(Message::SelectTimestep(step));
        let readout = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(readout.wire_one.len(), 1000);
        for (q, p) in readout.wire_one.iter().enumerate() {
            // Each neighbor contributes cos(theta) to <X>. An odd wire's local
            // phase contributes cos(pi/2) = 0. The final H reads <X> as <Z>.
            let expected = match (step, q) {
                (0, _) => 0.0,
                (9, 0) => (1.0 - theta.cos()) / 2.0,
                (9, q) if q % 2 == 0 => (1.0 - theta.cos().powi(2)) / 2.0,
                _ => 0.5,
            };
            assert!((p.unwrap() - expected).abs() < 2e-6, "step {step} wire {q}");
        }
    }
    app.handle_message(Message::DeleteGate(1, 1));
    app.handle_message(Message::RunSimulation);
    let readout = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert!((readout.wire_one[1].unwrap() - 0.25).abs() < 2e-6);

    app.handle_message(Message::SetWalkthroughBudgetKiB(Some(1)));
    app.handle_message(Message::ReadInspectorStep(6));
    let readout = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert_eq!(readout.first_skipped_step, None);
    assert_eq!(readout.cone_wires, 1000);
    assert_eq!(readout.mps_wires, 0);
    assert!(readout
        .wire_one
        .iter()
        .all(|p| p.is_some_and(|p| (p - 0.5).abs() < 2e-6)));
    app.handle_message(Message::ReadInspectorStep(9));
    let readout = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert_eq!(readout.cone_wires, 1000);
    // Re-read the edited interference signal with dense causal cones.
    assert!((readout.wire_one[1].unwrap() - 0.25).abs() < 2e-6);
    app.handle_message(Message::ReadInspectorStep(5));
    let readout = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert!(readout
        .wire_one
        .iter()
        .all(|p| p.is_some_and(|p| (p - 0.5).abs() < 2e-6)));
    app.handle_message(Message::DeleteGate(1, 5));
    assert!(!app.state.circuit_state.walkthrough_steps.contains_key(&6));
    app.handle_message(Message::ReadInspectorStep(6));
    let edited = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert_eq!(edited.cone_wires, 998); // q0 and q1 form a separate dense group
    assert!(edited
        .wire_one
        .iter()
        .all(|p| p.is_some_and(|p| (p - 0.5).abs() < 2e-6)));
    app.handle_message(Message::LoadTemplate("bell.json".into()));
    assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), None);
}


#[test]
fn fourier_wave_budget_marks_only_missing_readouts_at_the_one_wire_boundary() {
    use crate::state::simulation_state::StepAvailability;
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("fourier_wave_50.json".into()));
    let touched = [1, 2, 5, 6, 50, 50, 50, 50, 50, 50];
    for budget in [1024, 63, 64] {
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
        assert!(app.state.circuit_state.walkthrough_preview.complete);
        for (index, count) in touched.into_iter().enumerate() {
            let step = index + 1;
            let marker = app.state.circuit_state.walkthrough_steps.get(&step);
            if budget >= 64 {
                assert!(marker.is_none());
                assert_eq!(app.state.circuit_state.walkthrough_preview.peak_bytes, 64);
            } else {
                let mark = marker.expect("budget change marks unvisited steps");
                assert_eq!(mark.required_bytes, Some(64));
                assert_eq!(mark.availability, if count == 50 {
                    StepAvailability::Unavailable
                } else {
                    StepAvailability::Partial
                });
            }
            app.handle_message(Message::SelectTimestep(step));
            let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
            for (q, p) in walk.wire_one.iter().enumerate() {
                if q >= count {
                    assert_eq!(*p, Some(0.0));
                } else if budget >= 64 {
                    assert!((p.unwrap() - 0.5).abs() < 1e-6);
                } else {
                    assert_eq!(*p, None);
                }
            }
        }
    }
}
