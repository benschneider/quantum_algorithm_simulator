use nalgebra::Complex;
use quantsim_core::{
    circuit::CircuitData,
    types::{Gate, Operation},
};
use quantsim_ui::{messages::Message, QCSimApp};

const TEMPLATE: &str = "error_correction_steane.json";
const LOGICAL: usize = 2;

fn section_end(data: &CircuitData, label: &str) -> usize {
    data.sections
        .iter()
        .find(|s| s.label == label)
        .unwrap_or_else(|| panic!("missing lesson section {label}"))
        .end
}

fn amplitudes(app: &QCSimApp) -> &[Complex<f32>] {
    assert_eq!(app.state.ui_state.error_message, None);
    let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
    assert_eq!(
        state.state_vector.len(),
        1 << app.state.circuit_state.circuit.num_qubits
    );
    state.state_vector.as_slice()
}

fn assert_syndrome(app: &QCSimApp, syndrome: usize, case: &str) {
    // q7..q9 store the Z checks, q10..q12 the X checks; q13 stays clean.
    let mut expected_weight = 0.0_f64;
    let mut leakage = 0.0_f64;
    for (i, amp) in amplitudes(app).iter().enumerate() {
        if i >> 7 == syndrome {
            expected_weight += f64::from(amp.norm_sqr());
        } else {
            leakage += f64::from(amp.norm_sqr());
        }
    }
    assert!(
        (expected_weight - 1.).abs() < 1e-5 && leakage < 1e-10,
        "{case}, step {}, syndrome {syndrome:06b}: probability {expected_weight}, leakage {leakage}",
        app.state.ui_state.current_timestep
    );
}

fn logical_amplitude(one: bool) -> Complex<f32> {
    if one {
        Complex::new(0., 0.5)
    } else {
        Complex::new(3.0_f32.sqrt() / 2., 0.)
    }
}

fn encoded_amplitude(bits: usize) -> Complex<f32> {
    // Hamming codewords satisfy all three parity checks. Even and odd
    // weight split them into the eight terms each of |0L> and |1L>.
    let parity = (0..7)
        .filter(|q| bits & (1 << q) != 0)
        .fold(0, |parity, q| parity ^ (q + 1));
    if parity == 0 {
        logical_amplitude(bits.count_ones() % 2 == 1) / 8.0_f32.sqrt()
    } else {
        Complex::default()
    }
}

fn assert_state_up_to_phase(
    app: &QCSimApp,
    syndrome: usize,
    case: &str,
    expected: impl Fn(usize) -> Complex<f32>,
) {
    let actual = amplitudes(app);
    // The all-zero data address has positive reference amplitude both
    // before and after decoding. Align once so a Y fault's global i is free.
    let anchor = actual[syndrome << 7];
    assert!(anchor.norm() > 0.25, "{case}: missing reference amplitude");
    let phase = anchor / anchor.norm();
    let mut squared_error = 0.0_f64;
    for (i, &amp) in actual.iter().enumerate() {
        squared_error += f64::from((amp - phase * expected(i)).norm_sqr());
    }
    assert!(
        squared_error.sqrt() < 1e-5,
        "{case}, step {}: state-vector error {}",
        app.state.ui_state.current_timestep,
        squared_error.sqrt()
    );
}

fn assert_recovery(app: &QCSimApp, syndrome: usize, encoded: bool, case: &str) {
    assert_state_up_to_phase(app, syndrome, case, |i| {
        let bits = i & 0x7f;
        if i >> 7 != syndrome {
            Complex::default()
        } else if encoded {
            encoded_amplitude(bits)
        } else if bits == 0 || bits == 1 << LOGICAL {
            logical_amplitude(bits != 0)
        } else {
            Complex::default()
        }
    });
}

fn check_entangled_input(app: &mut QCSimApp, mut data: CircuitData, syndrome: usize, case: &str) {
    // Entangling the logical input with an untouched reference tests the
    // identity channel on an arbitrary logical qubit, including its coherence.
    let reference = data.num_qubits;
    data.num_qubits += 1;
    data.qubit_roles.push(None);
    data.layout = None;
    data.initial_preps.resize(data.num_qubits, None);
    data.steps[0] = vec![Operation::new(Gate::H, vec![LOGICAL as u32], vec![])];
    data.steps[1] = vec![Operation::new(
        Gate::CX,
        vec![LOGICAL as u32, reference as u32],
        vec![],
    )];
    app.handle_message(Message::UpdateCircuitFromJson(
        serde_json::to_string(&data).unwrap(),
    ));
    app.handle_message(Message::RunSimulation);
    let first = syndrome << 7;
    let second = first | (1 << LOGICAL) | (1 << reference);
    assert_state_up_to_phase(app, syndrome, case, |i| {
        if i == first || i == second {
            Complex::new(std::f32::consts::FRAC_1_SQRT_2, 0.)
        } else {
            Complex::default()
        }
    });
}

#[test]
fn inspector_syndromes_and_logical_recovery_for_every_single_data_pauli() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate(TEMPLATE.into()));
    let mut data: CircuitData =
        serde_json::from_str(&app.state.ui_state.circuit_json_string).unwrap();
    let fault_step = section_end(&data, "Inject fault") - 1;
    let z_ready = section_end(&data, "Z checks");
    let x_ready = section_end(&data, "X checks");
    let corrected = section_end(&data, "Correct Z errors");
    let default_fault = &data.steps[fault_step];
    assert_eq!(default_fault.len(), 1);
    assert_eq!(default_fault[0].id, Gate::Y);
    assert_eq!(default_fault[0].qubits.as_slice(), &[4]);

    let faults = (0..7u32).flat_map(|q| [Gate::X, Gate::Y, Gate::Z].map(|gate| (gate, q)));
    for fault in std::iter::once(None).chain(faults.map(Some)) {
        let case = format!("{fault:?}");
        data.steps[fault_step] = fault
            .iter()
            .map(|(gate, q)| Operation::new(gate.clone(), vec![*q], vec![]))
            .collect();
        if fault == Some((Gate::Y, 4)) {
            // Exercise the example exactly as a student opens it from the menu.
            app.handle_message(Message::LoadTemplate(TEMPLATE.into()));
        } else {
            app.handle_message(Message::UpdateCircuitFromJson(
                serde_json::to_string(&data).unwrap(),
            ));
        }
        let (z, x) = fault.map_or((0, 0), |(gate, q)| {
            let address = q as usize + 1;
            (
                if gate == Gate::Z { 0 } else { address },
                if gate == Gate::X { 0 } else { address },
            )
        });
        let syndrome = z | (x << 3);
        for (wire, step, expected) in [(7, z_ready, z), (10, x_ready, syndrome)] {
            app.handle_message(Message::InspectLayoutSite { wire, step });
            assert_eq!(app.state.ui_state.current_timestep, step);
            assert_eq!(app.state.ui_state.selected_layout_wire, Some(wire));
            assert_syndrome(&app, expected, &case);
        }
        app.handle_message(Message::SelectTimestep(corrected));
        assert_recovery(&app, syndrome, true, &case);
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.current_timestep, data.steps.len());
        assert_recovery(&app, syndrome, false, &case);
        check_entangled_input(&mut app, data.clone(), syndrome, &case);
    }
}
