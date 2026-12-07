use quantsim_core::circuit::CircuitSection;
use quantsim_ui::{app::QCSimApp, messages::Message, state::ui_state::SectionDraft};
use serde_json::json;

#[test]
fn editing_sections_preserves_the_readout_and_exports_the_saved_ranges() {
    let mut app = QCSimApp::default();
    let unannotated = json!({
        "num_qubits": 2,
        "steps": [[{"id": "H", "qubits": [0]}], [{"id": "CX", "qubits": [0, 1]}]]
    });
    app.handle_message(Message::UpdateCircuitFromJson(unannotated.to_string()));
    app.handle_message(Message::ChangeTimesteps(5));
    app.handle_message(Message::SelectTimestep(2));
    let state_vector = app
        .state
        .simulation_state
        .quantum_state
        .as_ref()
        .unwrap()
        .state_vector
        .clone();

    let mut draft = SectionDraft::new(2, None);
    draft.section.label = "Couple".into();
    draft.section.description = "Flip q1 when q0 is one.".into();
    app.state.ui_state.section_editor = Some(draft);
    app.handle_message(Message::SaveSection);
    assert!(app.state.ui_state.section_editor.is_none());
    let first = app
        .state
        .circuit_state
        .circuit
        .section_at(2)
        .unwrap()
        .clone();

    let mut draft = SectionDraft::new(4, None);
    draft.section.label = "Readout".into();
    app.state.ui_state.section_editor = Some(draft);
    app.handle_message(Message::SaveSection);

    let mut draft = SectionDraft::new(2, Some(&first));
    assert_eq!(draft.section.description, "Flip q1 when q0 is one.");
    let description = "Spread q0 across both states.\nThen flip q1 when q0 is one.";
    draft.section = CircuitSection {
        automatic: false,
        start: 1,
        end: 4,
        label: "Prepare Bell pair".into(),
        description: description.into(),
    };
    app.state.ui_state.section_editor = Some(draft);
    app.handle_message(Message::SaveSection);
    let draft = app.state.ui_state.section_editor.as_mut().unwrap();
    assert!(draft.error.as_deref().unwrap().contains("overlap"));
    assert_eq!(app.state.circuit_state.circuit.section_at(2), Some(&first));
    draft.section.end = 2;
    app.handle_message(Message::SaveSection);
    assert!(app.state.ui_state.section_editor.is_none());
    assert_eq!(app.state.ui_state.current_timestep, 2);
    assert_eq!(
        app.state
            .simulation_state
            .quantum_state
            .as_ref()
            .unwrap()
            .state_vector,
        state_vector
    );

    app.handle_message(Message::UpdateJsonFromCircuit);
    let exported: serde_json::Value =
        serde_json::from_str(&app.state.ui_state.circuit_json_string).unwrap();
    assert_eq!(
        exported["sections"],
        json!([
            {"start": 1, "end": 2, "label": "Prepare Bell pair", "description": description},
            {"start": 4, "end": 4, "label": "Readout"}
        ])
    );
    app.handle_message(Message::UpdateCircuitFromJson(exported.to_string()));
    let saved = app.state.circuit_state.circuit.section_at(2);
    assert_eq!(saved.unwrap().description, description);
    app.state.ui_state.section_editor = Some(SectionDraft::new(2, saved));
    app.handle_message(Message::DeleteSection);
    assert!(app.state.circuit_state.circuit.section_at(2).is_none());
    assert_eq!(app.state.circuit_state.circuit.sections.len(), 1);
}

#[test]
fn failed_import_keeps_the_current_edit_while_resize_and_replacement_clear_it() {
    let mut app = QCSimApp::default();
    let mut data = json!({
        "num_qubits": 1,
        "steps": [[], [], [], [], [], []],
        "sections": [
            {"start": 2, "end": 4, "label": "Couple"},
            {"start": 6, "end": 6, "label": "Readout"}
        ]
    });
    app.handle_message(Message::UpdateCircuitFromJson(data.to_string()));
    app.handle_message(Message::RunSimulation);
    let saved = app.state.circuit_state.circuit.section_at(6);
    app.state.ui_state.section_editor = Some(SectionDraft::new(6, saved));
    data["sections"][1]["end"] = json!(7);
    app.handle_message(Message::UpdateCircuitFromJson(data.to_string()));
    assert!(app.state.ui_state.error_message.is_some());
    assert_eq!(
        app.state
            .ui_state
            .section_editor
            .as_ref()
            .unwrap()
            .original_start,
        Some(6)
    );
    assert_eq!(
        app.state.circuit_state.circuit.section_at(6).unwrap().end,
        6
    );
    assert_eq!(app.state.ui_state.current_timestep, 6);
    assert!(app.state.simulation_state.quantum_state.is_some());

    app.handle_message(Message::ChangeTimesteps(3));
    assert!(app.state.ui_state.section_editor.is_none());
    assert!(app.state.simulation_state.quantum_state.is_none());
    assert_eq!(app.state.ui_state.current_timestep, 3);
    assert_eq!(
        app.state.circuit_state.circuit.section_at(3).unwrap().end,
        3
    );
    app.handle_message(Message::ChangeTimesteps(6));
    assert!(app.state.circuit_state.circuit.section_at(4).is_none());
    assert!(app.state.circuit_state.circuit.section_at(6).is_none());

    app.state.ui_state.section_editor = Some(SectionDraft::new(
        3,
        app.state.circuit_state.circuit.section_at(3),
    ));
    app.handle_message(Message::LoadTemplate("bell.json".into()));
    assert!(app.state.ui_state.section_editor.is_none());
    assert!(app.state.ui_state.error_message.is_none());
    let bell = quantsim_core::circuits::load_template("bell").unwrap();
    assert_eq!(app.state.circuit_state.circuit.sections, bell.sections);
}

#[test]
fn run_fills_gaps_and_refreshes_only_automatic_sections_after_reload() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::UpdateCircuitFromJson(
        json!({
            "num_qubits":2,
            "steps":[[{"id":"H","qubits":[0]}],[{"id":"H","qubits":[1]}],
                     [{"id":"CX","qubits":[0,1]}],[],[{"id":"H","qubits":[0]}]],
            "sections":[{"start":3,"end":3,"label":"My coupling","description":"Keep this."}]
        })
        .to_string(),
    ));
    app.handle_message(Message::SelectTimestep(2));
    assert_eq!(app.state.circuit_state.circuit.sections.len(), 1);
    app.handle_message(Message::RunSimulation);
    let sections = &app.state.circuit_state.circuit.sections;
    let ranges: Vec<_> = sections
        .iter()
        .map(|s| (s.start, s.end, s.automatic))
        .collect();
    assert_eq!(ranges, [(1, 2, true), (3, 3, false), (5, 5, true)]);
    assert_eq!(sections[0].label, sections[2].label);
    assert_eq!(sections[1].description, "Keep this.");
    let mut draft = SectionDraft::new(1, Some(&sections[0]));
    draft.section.label = "Prepare inputs".into();
    app.state.ui_state.section_editor = Some(draft);
    app.handle_message(Message::SaveSection);
    app.handle_message(Message::UpdateJsonFromCircuit);
    let json = app.state.ui_state.circuit_json_string.clone();
    app.handle_message(Message::UpdateCircuitFromJson(json));
    app.handle_message(Message::DeleteGate(0, 4));
    app.handle_message(Message::RunSimulation);
    app.handle_message(Message::RunSimulation);
    let sections = &app.state.circuit_state.circuit.sections;
    assert_eq!(sections.len(), 2);
    assert_eq!(sections[0].label, "Prepare inputs");
    assert!(!sections[0].automatic);
    assert_eq!(sections[1].label, "My coupling");
}

#[test]
fn authored_range_can_span_several_automatic_sections() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::UpdateCircuitFromJson(
        json!({
            "num_qubits":2, "steps":[[{"id":"H","qubits":[0]}],
            [{"id":"CX","qubits":[0,1]}],[{"id":"X","qubits":[0]}]]
        })
        .to_string(),
    ));
    app.handle_message(Message::RunSimulation);
    let mut draft = SectionDraft::new(1, app.state.circuit_state.circuit.section_at(1));
    draft.section.end = 2;
    draft.section.label = "Prepare Bell pair".into();
    app.state.ui_state.section_editor = Some(draft);
    app.handle_message(Message::SaveSection);
    assert!(app.state.ui_state.section_editor.is_none());
    let sections = &app.state.circuit_state.circuit.sections;
    assert_eq!(sections.len(), 2);
    assert_eq!(sections[0].label, "Prepare Bell pair");
    assert!(sections[1].automatic);
}
