use crate::{messages::Message, QCSimApp};

#[test]
fn sycamore_sampling_preserves_calibrated_cycles_and_bounds_the_readout() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("sycamore_sampling_53.json".into()));
    assert_eq!(app.state.ui_state.error_message, None);
    assert_eq!(
        app.state.ui_state.active_walkthrough_budget_bytes(),
        Some(1 << 20)
    );
    let c = &app.state.circuit_state.circuit;
    assert_eq!((c.num_qubits, c.steps.len()), (53, 81));
    assert_eq!(c.steps.iter().flatten().count(), 3263);
    assert_eq!(
        c.steps
            .iter()
            .flatten()
            .filter(|op| op.qubits.len() == 2)
            .count(),
        430
    );
    // Cirq double-precision P(1) from the source circuit. Every even step
    // here is an Rz layer, so it has the same marginals as the preceding step.
    let expected: Vec<Vec<f64>> = serde_json::from_str(include_str!(
        "../../../tests/data/sycamore-53-prefix-marginals.json"
    ))
    .unwrap();
    let mut max_error = 0.0_f64;
    for step in 1..=10 {
        app.handle_message(Message::SelectTimestep(step));
        assert_eq!(app.state.ui_state.error_message, None);
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.wire_one.len(), 53);
        for (q, p) in trace.wire_one.iter().enumerate() {
            let error = (p.unwrap() - expected[(step - 1) / 2][q]).abs();
            assert!(error < 5e-6, "step {step}, q{q}, error {error}");
            max_error = max_error.max(error);
        }
    }
    // Independent complex128 evolution on the source gates in each backward cone.
    let references: std::collections::BTreeMap<usize, Vec<Option<f64>>> = serde_json::from_str(
        include_str!("../../../tests/data/sycamore-53-cone-marginals.json"),
    )
    .unwrap();
    for (step, expected) in references {
        app.handle_message(Message::SelectTimestep(step));
        assert_eq!(app.state.ui_state.error_message, None);
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.wire_one.len(), expected.len());
        let count = trace.wire_one.iter().flatten().count();
        assert!(count > 0);
        if step <= 14 {
            assert_eq!(count, 53);
            assert!(trace.required_bytes.unwrap() <= 1 << 20);
        }
        for (q, (reported, reference)) in trace.wire_one.iter().zip(expected).enumerate() {
            if let Some(value) = reported {
                let error = (value - reference.unwrap()).abs();
                assert!(error < 1e-5, "step {step}, q{q}, error {error}");
                max_error = max_error.max(error);
            }
        }
    }
    eprintln!("Maximum checked wire probability error: {max_error:e}");
    app.handle_message(Message::RunSimulation);
    assert_eq!(app.state.ui_state.error_message, None);
    let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert_eq!(trace.wire_one.len(), 53);
    assert!(trace.wire_one.iter().all(Option::is_none));
    assert_eq!(app.state.ui_state.current_timestep, 81);
}

// Measures selecting individual columns in the native editor. Circuit loading,
// compilation and the initial availability preview are outside the timer.
#[test]
#[ignore = "release timing sweep for the Sycamore walkthrough"]
fn sycamore_sampling_depth_sweep() {
    use std::time::Instant;

    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("sycamore_sampling_53.json".into()));
    println!(
        "step,resolved,cone_wires,workspace_or_requirement_bytes,median_us,wire_probabilities"
    );
    for step in 1..=81 {
        let mut times = [0; 3];
        for elapsed in &mut times {
            let start = Instant::now();
            app.handle_message(Message::SelectTimestep(step));
            *elapsed = start.elapsed().as_micros();
            assert_eq!(app.state.ui_state.error_message, None);
        }
        times.sort_unstable();
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        let resolved = trace.wire_one.iter().flatten().count();
        println!(
            "{step},{resolved},{},{},{},\"{}\"",
            trace.cone_wires,
            trace.required_bytes.unwrap_or(0),
            times[1],
            serde_json::to_string(&trace.wire_one).unwrap()
        );
    }
}
