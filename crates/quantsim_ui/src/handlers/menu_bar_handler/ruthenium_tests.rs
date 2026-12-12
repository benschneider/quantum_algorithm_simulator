use crate::{messages::Message, state::ui_state::CentralPanelTab, QCSimApp};

#[test]
fn full_chemistry_templates_load_and_show_their_boundary_in_the_circuit_grid() {
    let mut app = QCSimApp::default();
    for (name, wires) in [
        ("ruthenium_ii_full.qpe.json", 152),
        ("ruthenium_ii_iii_full.qpe.json", 158),
        ("ruthenium_barrier_full.qpe.json", 310),
    ] {
        app.handle_message(Message::LoadTemplate("bell.json".into()));
        app.state.ui_state.active_central_tab = CentralPanelTab::JsonEditor;
        app.handle_message(Message::LoadTemplate(name.into()));
        assert_eq!(app.state.ui_state.error_message, None, "{name}");
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Circuit
        );
        assert_eq!(app.state.circuit_state.circuit.num_qubits, wires);
        assert_eq!(app.state.ui_state.current_timestep, 1);
        assert!(!app.state.ui_state.show_results_window);
        let (first, _) = app
            .state
            .circuit_state
            .walkthrough_steps
            .first_key_value()
            .expect("the grid must show an unavailable step immediately on load");
        let first = *first;
        assert_eq!(first, 51);
        assert_eq!(app.state.circuit_state.num_timesteps, 134);

        app.handle_message(Message::ReadInspectorStep(first - 1));
        let preparation = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(preparation.wire_one.len(), wires);
        assert!(preparation.wire_one.iter().all(Option::is_some));
        assert!((preparation.wire_one[0].unwrap() - 0.5).abs() < 1e-6);

        app.handle_message(Message::ReadInspectorStep(first));
        assert_eq!(app.state.ui_state.error_message, None, "{name} t{first}");
        let boundary = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert!(boundary.wire_one.iter().any(Option::is_none));
        let ctx = egui::Context::default();
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1200., 800.),
            )),
            ..Default::default()
        };
        let frame = ctx.run(input, |ctx| {
            crate::ui::central_panel::render(&mut app.state, ctx, &mut app.messages);
        });
        assert!(
            frame.shapes.iter().any(|shape| matches!(&shape.shape,
                egui::Shape::Text(t) if t.galley.text().contains("unavailable wire readouts")
            )),
            "{name} must paint the availability caption on the Circuit tab"
        );
        app.handle_message(Message::SelectGateForEditing(0, 2));
        let phase = &app.state.circuit_state.circuit.steps[2][0];
        let quantsim_core::types::Param::Scalar(exponent) = phase.params[0];
        let exponent_text = format!("{exponent:e}");
        let frame = ctx.run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                crate::components::gate_editor::gate_editor_panel(
                    &mut app.state, ui, &mut app.messages,
                );
            });
        });
        assert!(frame.shapes.iter().any(|shape| matches!(&shape.shape,
            egui::Shape::Text(t) if t.galley.text() == exponent_text
        )), "Missing phase exponent {exponent_text} for {name}");
        app.handle_message(Message::SelectGateForEditing(0, first - 1));
        let frame = ctx.run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                crate::components::gate_editor::gate_editor_panel(
                    &mut app.state,
                    ui,
                    &mut app.messages,
                );
            });
        });
        assert!(frame.shapes.iter().any(|shape| matches!(&shape.shape,
            egui::Shape::Text(t) if t.galley.text().ends_with("primitive gates remaining")
        )));
        assert!(frame.shapes.iter().any(|shape| matches!(&shape.shape,
            egui::Shape::Text(t) if t.galley.text() == "Expand next gates"
        )));
    }
    app.handle_message(Message::LoadTemplate("bell.json".into()));
    assert!(app.state.circuit_state.walkthrough_steps.is_empty());
    assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), None);
}
