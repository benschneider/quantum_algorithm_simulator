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
    // Independent complex128 dense cones and Cirq bra/ket contractions for wider cones.
    let cones: std::collections::BTreeMap<usize, Vec<Option<f64>>> = serde_json::from_str(
        include_str!("../../../tests/data/sycamore-53-cone-marginals.json"),
    )
    .unwrap();
    let start = std::time::Instant::now();
    let mut max_error = 0.0_f64;
    let mut counts = Vec::new();
    for step in 0..=81 {
        let preview = app
            .state
            .circuit_state
            .walkthrough_steps
            .get(&step)
            .copied();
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
        let minimum = match step {
            0..=30 => 53,
            31..=34 => 23,
            35..=38 => 8,
            39..=42 => 6,
            43..=46 => 3,
            47..=50 => 1,
            _ => 0,
        };
        assert!(
            count >= minimum,
            "step {step}, got {count}, minimum {minimum}"
        );
        if let Some(predicted) = preview {
            assert_eq!(
                marker.copied(),
                Some(predicted),
                "preview differed at step {step}"
            );
        }
        for (q, reported) in trace.wire_one.iter().enumerate() {
            if let Some(value) = reported {
                let reference = match step {
                    0 => 0.0,
                    1..=10 => expected[(step - 1) / 2][q],
                    _ => cones
                        .get(&step)
                        .and_then(|row| row[q])
                        .unwrap_or_else(|| panic!("missing reference at step {step}, q{q}")),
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
    let selected_final = app
        .state
        .simulation_state
        .walkthrough
        .as_ref()
        .unwrap()
        .wire_one
        .clone();
    app.handle_message(Message::RunSimulation);
    assert_eq!(app.state.ui_state.error_message, None);
    let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
    assert_eq!(trace.wire_one.len(), 53);
    assert_eq!(trace.wire_one, selected_final);
    assert_eq!(app.state.ui_state.current_timestep, 81);
}

fn sycamore_with_reference(
    edited: bool,
) -> (
    QCSimApp,
    std::collections::BTreeMap<usize, Vec<Option<f64>>>,
) {
    let name = "sycamore_sampling_53.json";
    let mut app = QCSimApp::default();
    let fixture = if edited {
        // Apply the same edit as the sampler benchmark, before the editor imports f32 angles.
        let raw = quantsim_core::circuits::get_circuit(name).unwrap();
        let mut data: serde_json::Value = serde_json::from_str(&raw).unwrap();
        for layer in data["steps"].as_array_mut().unwrap() {
            for gate in layer.as_array_mut().unwrap() {
                for q in gate["qubits"].as_array_mut().unwrap() {
                    *q = (52 - q.as_u64().unwrap()).into();
                }
                if gate["id"] == "FSim" {
                    gate["params"][0] = (gate["params"][0].as_f64().unwrap() + 0.31).into();
                }
            }
        }
        app.handle_message(Message::UpdateCircuitFromJson(data.to_string()));
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(1 << 20)));
        include_str!("../../../tests/data/sycamore-53-edited-marginals.json")
    } else {
        app.handle_message(Message::LoadTemplate(name.into()));
        include_str!("../../../tests/data/sycamore-53-cone-marginals.json")
    };
    (app, serde_json::from_str(fixture).unwrap())
}

#[test]
fn sycamore_direct_readouts_match_independent_wire_marginals_after_edits() {
    for edited in [false, true] {
        let (mut app, reference) = sycamore_with_reference(edited);
        // Jump directly to each prefix. Revisit the exchange layer under a tighter budget.
        for (step, budget, minimum) in [
            (31, 1 << 20, 23),
            (29, 1 << 20, 53),
            (28, 1 << 20, 53),
            (31, 16 << 10, 1),
        ] {
            if budget != 1 << 20 {
                app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
            }
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(trace.budget_bytes, budget);
            assert_eq!(trace.wire_one.len(), 53);
            assert_eq!(reference[&step].len(), 53);
            let mut max_error = 0.0_f64;
            for (q, p) in trace.wire_one.iter().enumerate() {
                let Some(actual) = p else { continue };
                let error = (actual - reference[&step][q].unwrap()).abs();
                assert!(
                    error < 2e-7,
                    "edited={edited} step {step} q{q} error {error:e}"
                );
                max_error = max_error.max(error);
            }
            let known = trace.wire_one.iter().flatten().count();
            assert!(
                known >= minimum,
                "edited={edited} step {step} resolved {known}/53"
            );
            let marker = app.state.circuit_state.walkthrough_steps.get(&step);
            if known == 53 {
                assert!(marker.is_none());
                assert!(trace.required_bytes.is_some_and(|bytes| bytes <= budget));
            } else {
                assert_eq!(marker.unwrap().availability, Partial);
            }
            eprintln!(
                "edited={edited} step {step} at {budget} B: {known} marginals, max error {max_error:e}"
            );
        }
    }
}

fn check_step31_completion(edited: bool) {
    use std::time::{Duration, Instant};
    let cold = Instant::now();
    let (mut app, reference) = sycamore_with_reference(edited);
    let loaded = Instant::now();
    app.handle_message(Message::SelectTimestep(31));
    assert_eq!(app.state.ui_state.error_message, None);
    let quick = app
        .state
        .simulation_state
        .walkthrough
        .as_ref()
        .unwrap()
        .wire_one
        .clone();
    let known = quick.iter().flatten().count();
    assert!((23..53).contains(&known));
    let selected = Instant::now();
    app.handle_message(Message::ResolveMissingWires);
    let planned = Instant::now();
    let mut longest_group = Duration::ZERO;
    loop {
        let tick = Instant::now();
        let running = app.advance_wire_resolution();
        longest_group = longest_group.max(tick.elapsed());
        if !running {
            break;
        }
    }
    let finished = Instant::now();

    assert_eq!(app.state.ui_state.error_message, None);
    assert_eq!(app.state.ui_state.current_timestep, 31);
    let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
    let peak = trace.required_bytes.unwrap();
    assert_eq!(trace.budget_bytes, 1 << 20);
    assert!(peak <= trace.budget_bytes && peak > 0);
    assert!(!app.state.circuit_state.walkthrough_steps.contains_key(&31));
    let mut error = 0.0_f64;
    for (q, (&old, p)) in quick.iter().zip(&trace.wire_one).enumerate() {
        let actual = p.unwrap_or_else(|| panic!("edited={edited} q{q} missing after completion"));
        if let Some(saved) = old {
            assert_eq!(
                actual, saved,
                "edited={edited} q{q} changed during completion"
            );
        }
        let err = (actual - reference[&31][q].unwrap()).abs();
        assert!(err < 2e-7, "edited={edited} q{q} error {err:e}");
        error = error.max(err);
    }
    let run = trace.resolution.as_ref().unwrap();
    assert_eq!(run.recovered, 53 - known);
    assert!(run.work > 0 && run.attempts > 0);
    assert!(run.sliced_peak_bytes > 0 && run.sliced_peak_bytes <= peak);
    eprintln!(
        "Step 31 edited={edited}: {known} -> 53, max error {error:e}, numerical peak {peak} B, deferred peak {} B, work {}, attempts {}, recovered {}, load {:?}, select {:?}, start {:?}, resolve {:?}, longest group {longest_group:?}, total {:?}",
        run.sliced_peak_bytes, run.work, run.attempts, run.recovered,
        loaded-cold, selected-loaded, planned-selected, finished-planned, finished-cold
    );
}

#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "full 53-wire deferred contractions run in release mode"
)]
fn sycamore_step31_completion_recovers_original_marginals() {
    check_step31_completion(false);
}

#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "full 53-wire deferred contractions run in release mode"
)]
fn sycamore_step31_completion_recovers_edited_marginals() {
    check_step31_completion(true);
}

#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "full step-35 group contractions run in release mode"
)]
fn step35_resolve_recovers_shared_fsim_pairs_at_two_mib() {
    // Cirq complex128 contractions of the same gates, rounded to the
    // parameters imported by the editor. Nulls denote unreferenced wires.
    let references: std::collections::BTreeMap<String, Vec<Option<f64>>> = serde_json::from_str(
        include_str!("../../../tests/data/sycamore-53-step35-cirq.json"),
    )
    .unwrap();
    // Start a fresh editor at each budget. Check the other 43 wires too:
    // an early refusal can consume work the scheduler needs for later groups.
    for (name, pair, cap) in [
        ("original", [31, 39], 1 << 20),
        ("edited", [21, 13], 1 << 20),
        ("original", [31, 39], 2 << 20),
        ("edited", [21, 13], 2 << 20),
    ] {
        let (mut app, _) = sycamore_with_reference(name == "edited");
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(cap)));
        app.handle_message(Message::SelectTimestep(35));
        let quick = app
            .state
            .simulation_state
            .walkthrough_wire_probabilities()
            .unwrap()
            .to_vec();
        app.handle_message(Message::ResolveMissingWires);
        let mut prior = 0;
        loop {
            let running = app.advance_wire_resolution();
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            let job = trace.resolution.as_ref().unwrap();
            assert!(job.work - prior <= 1_000_000_000 && job.work <= 4_000_000_000);
            assert!(job.sliced_peak_bytes <= cap);
            prior = job.work;
            if !running {
                break;
            }
        }
        assert!(app.state.ui_state.error_message.is_none());
        let got = app
            .state
            .simulation_state
            .walkthrough_wire_probabilities()
            .unwrap();
        for (q, &reference) in references[name].iter().enumerate() {
            if let Some(old) = quick[q] {
                assert_eq!(got[q], Some(old));
            }
            if let Some(p) = reference {
                if got[q].is_none() && cap == 1 << 20 && pair.contains(&q) {
                    continue;
                }
                let value = got[q].unwrap_or_else(|| panic!("missing {name} q{q} at {cap} bytes"));
                let tolerance = if pair.contains(&q) { 5e-13 } else { 1e-9 };
                assert!((value - p).abs() < tolerance, "{name} q{q}: {value} vs {p}");
            }
        }
    }
}

#[test]
fn shared_exchange_outputs_match_independent_contractions_after_edits() {
    use quantsim_core::types::{Gate, Operation, Param};
    // Independent complex128 Cirq bra/ket contractions, one projector per wire.
    let prior_sum = 0.4942939101438935 + 0.5004632614730748;
    for (edit, reference) in [
        ("original", [0.500465708657428, 0.4942914629595394]),
        ("angle", [0.5002510378662246, 0.49450613375074276]),
        ("cx", [0.4942939101438929, 0.5000315214218632]),
    ] {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("sycamore_sampling_53.json".into()));
        let gate = app.state.circuit_state.circuit.steps[26]
            .iter_mut()
            .find(|op| op.qubits.as_slice() == [18, 27])
            .unwrap();
        match edit {
            "angle" => {
                let Param::Scalar(theta) = &mut gate.params[0];
                *theta += 0.19;
            }
            "cx" => *gate = Operation::new(Gate::CX, vec![18, 27], vec![]),
            _ => {}
        }
        // Jump straight to 27, so no previous probability can supply the answer.
        app.handle_message(Message::SelectTimestep(27));
        assert_eq!(app.state.ui_state.error_message, None);
        let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(walk.budget_bytes, 1 << 20);
        for (wire, expected) in [18, 27].into_iter().zip(reference) {
            let actual = walk.wire_one[wire].unwrap();
            assert!(
                (actual - expected).abs() < 2e-7,
                "{edit} q{wire}: {actual} vs {expected}"
            );
        }
        let residual = (walk.wire_one[18].unwrap() + walk.wire_one[27].unwrap() - prior_sum).abs();
        assert_eq!(residual < 2e-7, edit != "cx");
    }
}

#[test]
fn folded_pair_readouts_follow_wire_relabeling_and_gate_edits() {
    use quantsim_core::types::{Gate, Operation, Param};

    // Independent complex128 U†ZU controls for the calibrated q45/q49 pair.
    // Relabel both wires so the budgeted editor encounters this pair early.
    for (edit, expected) in [
        ("original", [0.49649882954239744, 0.49739286570915797]),
        ("angle", [0.4965809974271106, 0.4973106978244448]),
        ("cx", [0.49737368740015286, 0.5000246444558218]),
    ] {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("sycamore_sampling_53.json".into()));
        let circuit = &mut app.state.circuit_state.circuit;
        let gate = circuit.steps[26]
            .iter_mut()
            .find(|op| op.qubits.as_slice() == [45, 49])
            .unwrap();
        match edit {
            "angle" => {
                let Param::Scalar(theta) = &mut gate.params[0];
                *theta += 0.19;
            }
            "cx" => *gate = Operation::new(Gate::CX, vec![45, 49], vec![]),
            _ => {}
        }
        for wire in circuit
            .steps
            .iter_mut()
            .flatten()
            .flat_map(|op| op.qubits.iter_mut())
        {
            *wire = match *wire {
                0 => 45,
                45 => 0,
                1 => 49,
                49 => 1,
                q => q,
            };
        }
        app.handle_message(Message::SelectTimestep(27));
        assert_eq!(app.state.ui_state.error_message, None);
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.budget_bytes, 1 << 20);
        for (wire, p) in expected.into_iter().enumerate() {
            let actual =
                trace.wire_one[wire].unwrap_or_else(|| panic!("{edit} q{wire} was skipped"));
            assert!((actual - p).abs() < 2e-7, "{edit} q{wire}: {actual} vs {p}");
        }
    }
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

#[test]
#[ignore = "release sweep of exact wire readout at the deep grid boundary"]
fn sycamore_deep_wire_coverage() {
    // Independent Cirq complex128 contractions at editor precision. Step 54
    // applies only Rz gates, preserving all computational-basis marginals.
    for edited in [false, true] {
        let reference = if edited {
            [
                (0, 0.4876434309729544),
                (51, 0.4910023510600754),
                (52, 0.5065217958133026),
            ]
        } else {
            [
                (0, 0.5008873028293601),
                (1, 0.5010570719865464),
                (52, 0.5011043121268176),
            ]
        };
        for mib in [8, 256] {
            let mut previous: Vec<Option<f64>> = Vec::new();
            for step in [53, 54] {
                let (mut app, _) = sycamore_with_reference(edited);
                let start = std::time::Instant::now();
                app.handle_message(Message::SetWalkthroughBudgetBytes(Some(mib << 20)));
                app.handle_message(Message::SelectTimestep(step));
                app.handle_message(Message::ResolveMissingWires);
                while app.advance_wire_resolution() {}
                assert!(app.state.ui_state.error_message.is_none());
                let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
                let job = trace.resolution.as_ref().unwrap();
                assert!(job.work <= 4_000_000_000 && job.sliced_peak_bytes <= mib << 20);
                assert_eq!(trace.wire_one.len(), 53);
                for (q, p) in reference {
                    let actual = trace.wire_one[q].expect("missing reference wire");
                    assert!((actual - p).abs() < 1e-10, "step {step} q{q}");
                }
                for (a, b) in previous.iter().zip(&trace.wire_one) {
                    if let (Some(x), Some(y)) = (a, b) {
                        assert!((x - y).abs() < 1e-10);
                    }
                }
                previous.clone_from(&trace.wire_one);
                eprintln!(
                    "edited={edited} mib={mib} step={step} count={} work={} time={:?}",
                    trace.wire_one.iter().flatten().count(),
                    job.work,
                    start.elapsed()
                );
            }
        }
    }
}
