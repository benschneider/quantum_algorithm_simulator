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
fn butterfly_readout_crosses_both_register_merges_with_bounded_work() {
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
    // Complex128 Cirq gate tensors contracted against the single-wire
    // projector after the halves first interact. Only covered wires are listed.
    let later: std::collections::BTreeMap<usize, Vec<Option<f64>>> = serde_json::from_str(
        include_str!("../../../tests/data/butterfly-temporal-marginals.json"),
    )
    .unwrap();
    for budget in [MIB, 2 * MIB, 2 * MIB - 1] {
        // Start each preview at the initial state. A selected late step would
        // already have an actual result, independently of the preview.
        app.handle_message(Message::SelectTimestep(0));
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
        let screened = app.state.circuit_state.walkthrough_preview.steps;
        for step in 0..=19 {
            let expected = if let Some(row) = reference.get(step) {
                row.iter().copied().map(Some).collect()
            } else {
                later.get(&step).cloned().unwrap_or_else(|| vec![None; 32])
            };
            let preview = app
                .state
                .circuit_state
                .walkthrough_steps
                .get(&step)
                .copied();
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(trace.wire_one.len(), 32);
            let count = trace.wire_one.iter().flatten().count();
            let marker = match count {
                32 => None,
                0 => Some(StepAvailability::Unavailable),
                _ => Some(StepAvailability::Partial),
            };
            assert_eq!(
                preview.map(|m| m.availability),
                if step <= screened { marker } else { None },
                "preview, step {step}, budget {budget}"
            );
            assert_eq!(
                app.state
                    .circuit_state
                    .walkthrough_steps
                    .get(&step)
                    .map(|m| m.availability),
                marker
            );
            let minimum = match step {
                0..=13 => 32,
                14..=15 => 4,
                _ => 0,
            };
            assert!(
                count >= minimum,
                "step {step}, budget {budget}, got {count}, minimum {minimum}"
            );
            if count == 32 {
                assert!(trace.required_bytes.unwrap() <= budget);
            } else {
                assert_eq!(trace.required_bytes, Some(128 << 30));
            }
            for (wire, value) in trace.wire_one.iter().enumerate() {
                if let Some(value) = value {
                    let p = expected[wire]
                        .unwrap_or_else(|| panic!("missing reference at step {step}, q{wire}"));
                    assert!(
                        (value - p).abs() < 2e-6,
                        "step {step}, q{wire}, budget {budget}"
                    );
                }
            }
        }
    }
}

#[test]
#[ignore = "collect budgeted butterfly marginals for comparison with an independent contraction"]
fn butterfly_walkthrough_reference_sweep() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("butterfly_scrambler_32.json".into()));
    for budget in [1 << 20, 2 << 20, (2 << 20) - 1] {
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
        for step in 0..=19 {
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            println!(
                r#"{step},{budget},"{}""#,
                serde_json::to_string(&trace.wire_one).unwrap()
            );
        }
    }
}
