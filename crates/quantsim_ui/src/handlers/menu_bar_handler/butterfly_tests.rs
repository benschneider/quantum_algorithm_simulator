use crate::{messages::Message, state::simulation_state::StepAvailability, QCSimApp};
use quantsim_core::{circuit::Circuit, circuits::load_template, engine::QuantumState};

// Up to and including step 9, the two 16-wire halves factor exactly. Evolve
// each whole half in a fixed dense vector independently of the walkthrough.
fn dense_prefixes(circuit: &Circuit) -> Vec<Vec<f64>> {
    let mut reference = vec![vec![0.0; 32]; 10];
    for first in [0, 16] {
        let mut half = Circuit::new(16);
        for column in &circuit.steps[..9] {
            let mut local = Vec::new();
            for op in column {
                let inside = |q: u32| (first..first + 16).contains(&q);
                assert!(op.qubits.iter().all(|&q| inside(q) == inside(op.qubits[0])));
                if inside(op.qubits[0]) {
                    let mut op = op.clone();
                    op.qubits.iter_mut().for_each(|q| *q -= first);
                    local.push(op);
                }
            }
            half.steps.push(local);
        }
        assert!(half.prepare_for_execution().is_empty());
        let mut state = QuantumState::new(16);
        for (step, column) in half.steps.iter().enumerate() {
            for op in column {
                state.apply_operation(op, &half.registry);
            }
            let probabilities = state.probabilities();
            for q in 0..16 {
                reference[step + 1][first as usize + q] = probabilities
                    .chunks_exact(2 << q)
                    .flat_map(|chunk| &chunk[1 << q..])
                    .map(|&p| f64::from(p))
                    .sum();
            }
        }
    }
    reference
}

#[test]
fn butterfly_readout_stops_on_two_successive_register_merges() {
    const MIB: u64 = 1 << 20;
    let circuit = load_template("butterfly_scrambler_32").unwrap();
    assert_eq!((circuit.num_qubits, circuit.steps.len()), (32, 19));
    let reference = dense_prefixes(&circuit);
    for (q, p) in [(0, 0.64642537), (1, 0.70564926)] {
        assert!((reference[9][q] - p).abs() < 2e-6);
    }
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("butterfly_scrambler_32.json".into()));
    assert_eq!(app.state.ui_state.current_timestep, 1);
    assert_eq!(
        app.state.ui_state.active_walkthrough_budget_bytes(),
        Some(MIB)
    );
    for (budget, first_missing) in [(MIB, 8), (2 * MIB, 10)] {
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
        for step in 0..=19 {
            let cost = match step {
                0 => 0,
                1 => 64,
                2 | 3 => 128,
                4 | 5 => 512,
                6 | 7 => 8192,
                8 | 9 => 2 * MIB,
                _ => 128 << 30,
            };
            let marker = app.state.circuit_state.walkthrough_steps.get(&step);
            if step >= first_missing {
                let marker = marker.expect("unavailable column is marked before selection");
                assert_eq!(marker.availability, StepAvailability::Unavailable);
                assert_eq!(marker.required_bytes, Some(cost));
            } else {
                assert!(marker.is_none());
            }
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(trace.required_bytes, Some(cost), "step {step}");
            assert_eq!(trace.wire_one.len(), 32);
            for (q, &observed) in trace.wire_one.iter().enumerate() {
                if step < first_missing {
                    let p = observed.unwrap();
                    assert!(
                        (p - reference[step][q]).abs() < 2e-6,
                        "step {step}, q{q}: {p}"
                    );
                } else {
                    assert_eq!(observed, None, "step {step}, q{q}");
                }
            }
        }
    }
    app.handle_message(Message::SetWalkthroughBudgetBytes(Some(2 * MIB - 1)));
    app.handle_message(Message::SelectTimestep(8));
    let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert!(trace.wire_one.iter().all(Option::is_none));
    assert_eq!(trace.required_bytes, Some(2 * MIB));
}
