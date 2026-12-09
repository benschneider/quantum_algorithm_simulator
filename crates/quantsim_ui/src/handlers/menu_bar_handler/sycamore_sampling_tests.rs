use crate::{
    messages::Message,
    state::simulation_state::StepAvailability::{Partial, Unavailable},
    QCSimApp,
};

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
    // Independent complex128 evolution of each backward cone up to 16 wires.
    let cones: std::collections::BTreeMap<usize, Vec<Option<f64>>> = serde_json::from_str(
        include_str!("../../../tests/data/sycamore-53-cone-marginals.json"),
    )
    .unwrap();
    let start = std::time::Instant::now();
    let mut max_error = 0.0_f64;
    let mut counts = Vec::new();
    for step in 0..=81 {
        app.handle_message(Message::SelectTimestep(step));
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(app.state.ui_state.current_timestep, step);
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.wire_one.len(), 53);
        assert_eq!(trace.budget_bytes, 1 << 20);
        let count = trace.wire_one.iter().flatten().count();
        counts.push(count);
        let marker = app.state.circuit_state.walkthrough_steps.get(&step);
        match count {
            53 => {
                assert!(marker.is_none(), "step {step}");
                assert!(trace.required_bytes.unwrap_or(0) <= trace.budget_bytes);
            }
            0 => assert_eq!(marker.unwrap().availability, Unavailable, "step {step}"),
            _ => assert_eq!(marker.unwrap().availability, Partial, "step {step}"),
        }
        if step <= 14 {
            assert_eq!(count, 53, "step {step}");
        } else if step <= 42 {
            assert!(count > 0, "missing every readout at step {step}");
        }
        for (q, reported) in trace.wire_one.iter().enumerate() {
            if let Some(value) = reported {
                let reference = match step {
                    0 => 0.0,
                    1..=10 => expected[(step - 1) / 2][q],
                    _ => cones[&step][q].expect("reported wire needs an independent reference"),
                };
                let error = (value - reference).abs();
                let tolerance = if step <= 10 { 5e-6 } else { 1e-5 };
                assert!(error < tolerance, "step {step}, q{q}, error {error}");
                max_error = max_error.max(error);
            }
        }
    }
    eprintln!(
        "Steps 0–81: {:?}; P(1) max error {max_error:e}; counts {counts:?}",
        start.elapsed()
    );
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
