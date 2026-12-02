use quantsim_core::circuits::get_circuit;
use quantsim_ui::{app::QCSimApp, messages::Message, state::app_state::AppState};

#[test]
fn test_circuit_to_json() {
    let mut app = QCSimApp {
        state: AppState::new(),
        messages: Vec::new(),
    };
    app.handle_message(Message::LoadTemplate("bell.json".to_string()));

    app.handle_message(Message::UpdateJsonFromCircuit);

    assert!(!app.state.ui_state.circuit_json_string.is_empty());

    let circuit_data: quantsim_core::core::circuit::CircuitData =
        serde_json::from_str(&app.state.ui_state.circuit_json_string).unwrap();
    let bell_json = get_circuit("bell.json").unwrap();
    let original_circuit_data: quantsim_core::core::circuit::CircuitData =
        serde_json::from_str(&bell_json).unwrap();

    assert_eq!(circuit_data.num_qubits, original_circuit_data.num_qubits);
    assert_eq!(circuit_data.steps, original_circuit_data.steps);
}

#[test]
fn test_json_to_circuit() {
    let mut app = QCSimApp {
        state: AppState::new(),
        messages: Vec::new(),
    };
    let bell_json = get_circuit("bell.json").unwrap();
    let original_circuit_data: quantsim_core::core::circuit::CircuitData =
        serde_json::from_str(&bell_json).unwrap();
    app.state.ui_state.circuit_json_string = bell_json.clone();
    app.handle_message(Message::UpdateCircuitFromJson(bell_json));

    assert_eq!(
        app.state.circuit_state.circuit.num_qubits,
        original_circuit_data.num_qubits
    );
    assert_eq!(
        app.state.circuit_state.circuit.steps,
        original_circuit_data.steps
    );
}

#[test]
fn wire_annotations_survive_json_export_and_follow_wire_resizing() {
    use quantsim_core::circuit::QubitRole::{Ancilla, Data};

    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("bell.json".into()));
    app.handle_message(Message::SetQubitRole {
        row: 0,
        role: Some(Data),
    });
    app.handle_message(Message::SetQubitRole {
        row: 1,
        role: Some(Ancilla),
    });
    app.handle_message(Message::UpdateJsonFromCircuit);
    let json = app.state.ui_state.circuit_json_string.clone();
    let exported: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(
        exported["qubit_roles"],
        serde_json::json!(["data", "ancilla"])
    );

    app.handle_message(Message::NewCircuit);
    assert_eq!(app.state.circuit_state.circuit.qubit_roles, [None, None]);
    app.handle_message(Message::UpdateCircuitFromJson(json));
    assert_eq!(
        app.state.circuit_state.circuit.qubit_roles,
        [Some(Data), Some(Ancilla)]
    );

    app.handle_message(Message::ChangeQubits(1));
    app.handle_message(Message::ChangeQubits(3));
    assert_eq!(
        app.state.circuit_state.circuit.qubit_roles,
        [Some(Data), None, None]
    );
    app.handle_message(Message::SetQubitRole { row: 0, role: None });
    app.handle_message(Message::UpdateJsonFromCircuit);
    let cleared: serde_json::Value =
        serde_json::from_str(&app.state.ui_state.circuit_json_string).unwrap();
    assert!(cleared.get("qubit_roles").is_none());
}

#[test]
fn sparse_custom_gate_exports_reloads_and_displays_authored_indices() {
    let mut app = QCSimApp::default();
    let rows: Vec<Vec<_>> = (0..8)
        .map(|r| (0..8).map(|c| i32::from(r == (c + 1) % 8)).collect())
        .collect();
    let input = serde_json::json!({
        "num_qubits": 3,
        "steps": [[{"id":"Custom","qubits":[0,1,2],"matrix":{"BigEndian":rows}}]]
    });
    app.handle_message(Message::UpdateCircuitFromJson(input.to_string()));
    app.handle_message(Message::SelectTimestep(1));
    let expected = app
        .state
        .simulation_state
        .quantum_state
        .as_ref()
        .unwrap()
        .state_vector
        .clone();
    app.handle_message(Message::UpdateJsonFromCircuit);
    let exported = app.state.ui_state.circuit_json_string.clone();
    let json: serde_json::Value = serde_json::from_str(&exported).unwrap();
    let sparse = &json["steps"][0][0]["matrix"]["LittleEndian"];
    assert_eq!(sparse["values"].as_array().unwrap().len(), 8);

    app.handle_message(Message::UpdateCircuitFromJson(exported));
    app.handle_message(Message::SelectTimestep(1));
    assert_eq!(
        app.state
            .simulation_state
            .quantum_state
            .as_ref()
            .unwrap()
            .state_vector,
        expected
    );

    app.handle_message(Message::SelectGateForEditing(0, 0));
    let ctx = egui::Context::default();
    let input = egui::RawInput {
        screen_rect: Some(egui::Rect::from_min_size(
            egui::Pos2::ZERO,
            egui::vec2(1000.0, 1200.0),
        )),
        ..Default::default()
    };
    let frame = ctx.run(input, |ctx| {
        egui::CentralPanel::default().show(ctx, |ui| {
            quantsim_ui::components::gate_editor::gate_editor_panel(
                &mut app.state,
                ui,
                &mut Vec::new(),
            );
        });
    });
    // The coefficient at authored (1, 0) is stored at (4, 0) in engine wire order.
    assert!(frame.shapes.iter().any(|shape|
        matches!(&shape.shape, egui::Shape::Text(text) if text.galley.text().starts_with("(1, 0)  "))
    ));
}
