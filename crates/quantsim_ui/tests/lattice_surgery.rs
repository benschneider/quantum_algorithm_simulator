use nalgebra::Complex;
use quantsim_core::{
    circuit::CircuitData,
    types::{Gate, Operation},
};
use quantsim_ui::{messages::Message, QCSimApp};

const TEMPLATE: &str = "error_correction_lattice_surgery.json";
const DATA_STATES: usize = 1 << 8;

fn load_example() -> (QCSimApp, CircuitData) {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate(TEMPLATE.into()));
    assert_eq!(app.state.ui_state.error_message, None);
    let data = serde_json::from_str(&app.state.ui_state.circuit_json_string).unwrap();
    (app, data)
}

fn amplitudes(app: &QCSimApp) -> &[Complex<f32>] {
    assert_eq!(app.state.ui_state.error_message, None);
    let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
    assert_eq!(state.state_vector.len(), 1 << 14);
    state.state_vector.as_slice()
}

// In one patch ZZZZ requires even weight. The logical Z is the parity
// of the left column, and the two vertical XX stabilizers give all four
// addresses with that same logical value equal, positive amplitude.
fn logical_bit(patch: usize) -> Option<usize> {
    patch
        .count_ones()
        .is_multiple_of(2)
        .then_some((patch ^ (patch >> 2)) & 1)
}

fn assert_split_state(app: &QCSimApp, input: Option<(usize, usize)>, aligned: bool) {
    let (branches, _) = amplitudes(app).as_chunks::<DATA_STATES>();
    for (record, branch) in branches.iter().enumerate() {
        let seam_top = record & 1;
        let seam_bottom = (record >> 1) & 1;
        let parity = (record >> 2) & 1;
        let split_a = (record >> 3) & 1;
        let split_b = (record >> 4) & 1;
        let merged_x = record >> 5;
        let valid = parity == (seam_top ^ seam_bottom)
            && split_a == split_b
            && merged_x == 0
            && input.is_none_or(|(a, b)| parity == (a ^ b));
        let weight: f32 = branch.iter().map(|amp| amp.norm_sqr()).sum();
        let context = format!("input {input:?}, record {record:06b}, aligned {aligned}");
        if !valid {
            assert!(weight < 1e-10, "{context}: unexpected probability {weight}");
            continue;
        }
        let expected_weight = if input.is_some() { 0.25 } else { 0.125 };
        assert!(
            (weight - expected_weight).abs() < 1e-6,
            "{context}: {weight}"
        );

        // Inner product against the independently specified encoded ket,
        // allowing a single unobservable phase per measurement record.
        let mut overlap = Complex::<f32>::default();
        for (bits, amp) in branch.iter().enumerate() {
            let (Some(a), Some(b)) = (logical_bit(bits & 15), logical_bit(bits >> 4)) else {
                continue;
            };
            let b_before_alignment = b ^ if aligned { parity } else { 0 };
            if let Some(pair) = input {
                if (a, b_before_alignment) == pair {
                    overlap += amp / 4.0;
                }
            } else if a ^ b_before_alignment == parity {
                overlap += amp * (std::f32::consts::FRAC_1_SQRT_2 / 4.0);
            }
        }
        let fidelity = overlap.norm_sqr() / weight;
        assert!(
            (fidelity - 1.0).abs() < 1e-5,
            "{context}: fidelity {fidelity}"
        );
    }
}

#[test]
fn two_independent_patches_split_into_a_bell_pair_in_every_recorded_branch() {
    let (mut app, data) = load_example();
    let section_end = |name| data.sections.iter().find(|s| s.label == name).unwrap().end;
    app.handle_message(Message::ReadInspectorStep(section_end(
        "Encode two patches",
    )));
    for (address, actual) in amplitudes(&app).iter().enumerate() {
        let supported = address < DATA_STATES
            && logical_bit(address & 15).is_some()
            && logical_bit(address >> 4).is_some();
        let expected = if supported { 0.125 } else { 0.0 };
        assert!((*actual - expected).norm() < 1e-6);
    }
    app.handle_message(Message::ReadInspectorStep(section_end("Read logical ZZ")));
    for (address, actual) in amplitudes(&app).iter().enumerate() {
        let data = address & 255;
        let top = ((data >> 1) ^ (data >> 4)) & 1;
        let bottom = ((data >> 3) ^ (data >> 6)) & 1;
        let record = top | (bottom << 1) | ((top ^ bottom) << 2);
        let supported = address >> 8 == record
            && logical_bit(data & 15).is_some()
            && logical_bit(data >> 4).is_some();
        let expected = if supported { 0.125 } else { 0.0 };
        assert!((*actual - expected).norm() < 1e-6);
    }
    app.handle_message(Message::ReadInspectorStep(section_end(
        "Restore patch checks",
    )));
    assert_split_state(&app, None, false);
    app.handle_message(Message::RunSimulation);
    assert_split_state(&app, None, true);
}

#[test]
fn surgery_reports_the_parity_and_preserves_each_logical_basis_input() {
    let (mut app, mut data) = load_example();
    let restored = data
        .sections
        .iter()
        .find(|s| s.label == "Restore patch checks")
        .unwrap()
        .end;
    for a in 0..=1 {
        for b in 0..=1 {
            data.steps[0] = [(a, 0), (b, 4)]
                .into_iter()
                .filter(|(value, _)| *value == 1)
                .map(|(_, wire)| Operation::new(Gate::X, vec![wire], vec![]))
                .collect();
            app.handle_message(Message::UpdateCircuitFromJson(
                serde_json::to_string(&data).unwrap(),
            ));
            app.handle_message(Message::ReadInspectorStep(restored));
            assert_split_state(&app, Some((a, b)), false);
        }
    }
}
