use quantsim_core::core::gates::Gate;
use quantsim_core::core::types::Param;
use quantsim_ui::messages::Message;
use quantsim_ui::prelude::*;

#[test]
fn test_gate_editor_content_is_correct() {
    let mut app = QCSimApp::default();

    // Place a parametric gate
    app.handle_message(Message::SelectGate(Gate::Rx));
    app.handle_message(Message::PlaceGate(Gate::Rx, 0, 0));

    // Select the gate for editing
    app.handle_message(Message::SelectGateForEditing(0, 0));

    // Check that the gate editor shows the correct angle
    let op = &app.state.circuit_state.circuit.steps[0][0];
    assert_eq!(op.params[0], Param::Scalar(0.0));
}

#[test]
fn clicking_a_modular_block_opens_its_inspector_without_running_the_step() {
    use egui::{Event, PointerButton, Pos2, RawInput, Rect, Shape};
    use quantsim_ui::components::{circuit_grid::circuit_grid, gate_editor::gate_editor_panel};

    for modulus in [15, 221] {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(format!(
            "period_finding_{modulus}.json"
        )));
        app.handle_message(Message::SetWalkthroughBudgetKiB(Some(1)));
        let original_step = app.state.ui_state.current_timestep;
        let ctx = egui::Context::default();
        let mut render = |events| {
            ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(950., 720.))),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        circuit_grid(&mut app.state, ui, &mut app.messages, original_step);
                    });
                },
            )
        };
        let frame = render(vec![]);
        // Click the last work-wire cell of ×4, rather than the control wire.
        let pos = frame
            .shapes
            .iter()
            .rev()
            .find_map(|shape| match &shape.shape {
                Shape::Text(t) if t.galley.text() == "×4" => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
            .expect("visible second modular block");
        for pressed in [true, false] {
            render(vec![
                Event::PointerMoved(pos),
                Event::PointerButton {
                    pos,
                    button: PointerButton::Primary,
                    pressed,
                    modifiers: Default::default(),
                },
            ]);
        }
        for message in app.drain_messages() {
            app.handle_message(message);
        }
        assert_eq!(app.state.ui_state.selected_gate_for_editing, Some((1, 2)));
        assert!(app.state.ui_state.show_gate_editor_window);
        let inspected = ctx.run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                gate_editor_panel(&mut app.state, ui, &mut app.messages);
            });
        });
        for label in [
            format!("Multiply by 4 modulo {modulus}"),
            "Read this step".into(),
            "Matrix coefficients".into(),
        ] {
            assert!(
                inspected
                    .shapes
                    .iter()
                    .any(|s| { matches!(&s.shape, Shape::Text(t) if t.galley.text() == label) }),
                "missing {label}"
            );
        }
        assert!(app.messages.is_empty());
        assert_eq!(app.state.ui_state.current_timestep, original_step);
    }
}

use egui::{Event, PointerButton, Pos2, RawInput, Rect, Shape};
use quantsim_ui::components::gate_editor::gate_editor_panel;

fn frame(ctx: &egui::Context, app: &mut QCSimApp, events: Vec<Event>) -> Vec<(String, Pos2)> {
    let output = ctx.run(
        RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(840., 720.))),
            events,
            ..Default::default()
        },
        |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                gate_editor_panel(&mut app.state, ui, &mut app.messages);
            });
        },
    );
    for message in app.drain_messages() {
        app.handle_message(message);
    }
    output
        .shapes
        .into_iter()
        .filter_map(|s| match s.shape {
            Shape::Text(t) => Some((
                t.galley.text().to_owned(),
                t.visual_bounding_rect().center(),
            )),
            _ => None,
        })
        .collect()
}

#[test]
fn expanding_and_stepping_shows_intermediate_work_and_respects_the_budget() {
    for budget in [None, Some(0)] {
        let ctx = egui::Context::default();
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("period_finding_15.json".into()));
        app.handle_message(Message::SetWalkthroughBudgetKiB(budget));
        app.handle_message(Message::SelectGateForEditing(0, 1));
        for (part, button) in (1..=9)
            .map(|p| {
                (
                    p,
                    if p == 1 {
                        "Expand into 9 gates"
                    } else {
                        "Next gate"
                    },
                )
            })
            .chain([(8, "Previous gate")])
        {
            let pos = frame(&ctx, &mut app, vec![])
                .into_iter()
                .find(|(s, _)| s == button)
                .unwrap_or_else(|| panic!("missing {button} at gate {part}"))
                .1;
            for pressed in [true, false] {
                frame(
                    &ctx,
                    &mut app,
                    vec![
                        Event::PointerMoved(pos),
                        Event::PointerButton {
                            pos,
                            button: PointerButton::Primary,
                            pressed,
                            modifiers: Default::default(),
                        },
                    ],
                );
            }
            assert_eq!(app.state.ui_state.error_message, None);
            assert_eq!(app.state.ui_state.current_timestep, part + 1);
            let view = frame(&ctx, &mut app, vec![]);
            assert!(view
                .iter()
                .any(|(s, _)| s.starts_with(&format!("Gate {part} of 9"))));
            let heading = if part == 9 { "Remainder" } else { "Work value" };
            assert!(view.iter().any(|(s, _)| s == heading));
            if part == 1 {
                assert!(view.iter().any(|(s, _)| s.contains("work 1 → 3")));
            }
            assert_eq!(view.iter().any(|(s, _)| s == "?"), budget.is_some());
        }
    }
}

#[test]
fn reversible_function_inspector_steps_the_authored_table_with_or_without_a_budget() {
    for budget in [None, Some(0)] {
        let ctx = egui::Context::default();
        let mut app = QCSimApp::default();
        app.handle_message(Message::SetWalkthroughBudgetKiB(budget));
        app.handle_message(Message::InsertReversibleFunction {
            after_step: 0,
            wires: vec![0, 1],
            outputs: vec![1, 2, 3, 0],
        });
        for (button, expected_step, gate) in [
            ("Expand into gates", 1, "CNOT"),
            ("Check all inputs", 1, "CNOT"),
            ("Next gate", 2, "X flips"),
            ("Previous gate", 1, "CNOT"),
        ] {
            let pos = frame(&ctx, &mut app, vec![])
                .into_iter()
                .find(|(s, _)| s == button)
                .unwrap_or_else(|| panic!("missing {button}"))
                .1;
            for pressed in [true, false] {
                frame(
                    &ctx,
                    &mut app,
                    vec![
                        Event::PointerMoved(pos),
                        Event::PointerButton {
                            pos,
                            button: PointerButton::Primary,
                            pressed,
                            modifiers: Default::default(),
                        },
                    ],
                );
            }
            let view = frame(&ctx, &mut app, vec![]);
            assert_eq!(app.state.ui_state.current_timestep, expected_step);
            assert!(view
                .iter()
                .any(|(s, _)| s.starts_with("Gate ") && s.contains(gate)));
            assert!(view.iter().any(|(s, _)| s == "Basis-state trace"));
            if button != "Expand into gates" {
                assert!(view.iter().any(|(s, _)| s.starts_with("4/4 inputs match")));
                assert!(view.iter().any(|(s, _)| s == "Simulated"));
            }
            let value = if budget.is_some() {
                "?"
            } else if expected_step == 2 {
                "100.00%"
            } else {
                "0.00%"
            };
            assert!(
                view.iter().any(|(s, _)| s == &format!("P(q0 = 1) {value}")),
                "{view:?}"
            );
        }
    }
}

#[test]
fn one_click_on_a_catalyst_continuation_opens_the_first_explicit_gate() {
    use quantsim_ui::ui::central_panel;

    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("ruthenium_barrier_full.qpe.json".into()));
    let ctx = egui::Context::default();
    let mut grid_frame = |events| ctx.run(RawInput {
        // Show the unexpanded column 51 in the same viewport as the opening gates.
        screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(3500., 800.))),
        events,
        ..Default::default()
    }, |ctx| central_panel::render(&mut app.state, ctx, &mut app.messages));
    grid_frame(vec![]);
    let grid = grid_frame(vec![]);
    let marker = grid.shapes.iter().filter_map(|shape| match &shape.shape {
        Shape::Text(t) if t.galley.text() == "More…" => {
            let pos = t.visual_bounding_rect().center();
            shape.clip_rect.contains(pos).then_some(pos)
        }
        _ => None,
    }).min_by(|a, b| a.x.total_cmp(&b.x)).expect("visible continuation");
    for pressed in [true, false] {
        grid_frame(vec![
            Event::PointerMoved(marker),
            Event::PointerButton { pos: marker, button: PointerButton::Primary, pressed, modifiers: Default::default() },
        ]);
    }
    for message in app.drain_messages() {
        app.handle_message(message);
    }
    assert!(app.state.ui_state.show_gate_editor_window);
    assert_eq!(app.state.ui_state.selected_gate_for_editing, Some((0, 50)));
    let first = &app.state.circuit_state.circuit.steps[50][0];
    assert_eq!(first.id, Gate::CZPow);
    assert_eq!(first.qubits.as_slice(), &[0, 91]);
    let Param::Scalar(exponent) = first.params[0];
    let labels = frame(&ctx, &mut app, vec![]);
    assert!(labels.iter().any(|(text, _)| text == "CZPow"));
    assert!(labels.iter().any(|(text, _)| text == &format!(
        "Adds a phase of {exponent:e} × π radians to the branch where q0 and q91 are both 1."
    )));
}

#[cfg(not(target_arch = "wasm32"))]
fn click_first_grid_label(
    ctx: &egui::Context,
    app: &mut QCSimApp,
    description: &str,
    matches: impl Fn(&str) -> bool,
) {
    use quantsim_ui::ui::central_panel;

    let mut draw_grid = |events| {
        ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(1100., 800.))),
                events,
                ..Default::default()
            },
            |ctx| central_panel::render(&mut app.state, ctx, &mut app.messages),
        )
    };
    draw_grid(vec![]);
    let grid = draw_grid(vec![]);
    let pos = grid
        .shapes
        .iter()
        .filter_map(|shape| match &shape.shape {
            Shape::Text(t) if matches(t.galley.text()) => {
                let pos = t.visual_bounding_rect().center();
                shape.clip_rect.contains(pos).then_some(pos)
            }
            _ => None,
        })
        .min_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)))
        .unwrap_or_else(|| panic!("missing visible grid cell: {description}"));
    for pressed in [true, false] {
        draw_grid(vec![
            Event::PointerMoved(pos),
            Event::PointerButton {
                pos,
                button: PointerButton::Primary,
                pressed,
                modifiers: Default::default(),
            },
        ]);
    }
    for message in app.drain_messages() {
        app.handle_message(message);
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn click_catalyst_opening_phase(ctx: &egui::Context, app: &mut QCSimApp, exponent: f32) {
    click_first_grid_label(ctx, app, "collapsed opening phases, columns 3–8", |label| {
        label == "3–8"
    });
    click_first_grid_label(ctx, app, "expanded CZPow on q0 and q28", |label| {
        label.starts_with("CZPow")
    });
    assert!(app.state.ui_state.show_gate_editor_window);
    let labels = frame(ctx, app, vec![]);
    assert!(labels.iter().any(|(text, _)| text == "CZPow"));
    assert!(labels.iter().any(|(text, _)| text == &format!(
        "Adds a phase of {exponent:e} × π radians to the branch where q0 and q28 are both 1."
    )));
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn clicking_the_opening_phase_group_reveals_the_original_catalyst_gate() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate(
        "ruthenium_barrier_full.qpe.json".into(),
    ));
    let original = app.state.circuit_state.circuit.steps[4][0].clone();
    let Param::Scalar(exponent) = original.params[0];
    let ctx = egui::Context::default();
    click_catalyst_opening_phase(&ctx, &mut app, exponent);
    assert_eq!(app.state.ui_state.selected_gate_for_editing, Some((0, 4)));
    assert_eq!(app.state.circuit_state.circuit.steps[4][0], original);
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn clicking_an_evicted_phase_gate_restores_its_operands_and_recorded_readout() {
    use quantsim_core::{circuit::CircuitData, types::Operation};

    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate(
        "ruthenium_barrier_full.qpe.json".into(),
    ));
    let mut data: CircuitData = app.state.circuit_state.circuit.clone().into();
    let phase = data.steps[4][0].clone();
    assert_eq!(phase.id, Gate::CZPow);
    assert_eq!(phase.qubits.as_slice(), &[0, 28]);
    let Param::Scalar(exponent) = phase.params[0];

    // Keep this test offline. Extend the initial explicit prefix until the first
    // live page is evicted. A later X makes the live readout visibly different.
    let mut extra = vec![data.steps[2].clone(); 5500];
    extra[0] = vec![Operation::new(Gate::X, vec![300], vec![])];
    data.steps.splice(50..50, extra);
    data.sections.retain(|section| section.end <= 50);
    app.handle_message(Message::UpdateCircuitFromJson(
        serde_json::to_string(&data).unwrap(),
    ));
    app.handle_message(Message::SetWalkthroughBudgetBytes(Some(1 << 20)));
    app.handle_message(Message::RunSimulation);
    while app.state.circuit_state.molecular_history_page_start() <= 5 {
        assert!(
            app.advance_molecular_run(),
            "{:?}",
            app.molecular_run_status()
        );
    }
    app.handle_message(Message::CancelMolecularExpansion);
    let frontier = app.state.circuit_state.recorded_molecular_steps();
    let live = app
        .state
        .simulation_state
        .walkthrough_wire_probabilities()
        .unwrap()
        .to_vec();
    assert_eq!(live[300], Some(1.));

    app.handle_message(Message::InspectMolecularHistory(6));
    assert_eq!(app.state.circuit_state.inspected_molecular_step(), Some(6));
    let (_, saved) = app.state.circuit_state.read_molecular_step(5).unwrap();
    assert_eq!(saved[300], Some(0.));

    let ctx = egui::Context::default();
    click_catalyst_opening_phase(&ctx, &mut app, exponent);
    assert_eq!(app.state.circuit_state.inspected_molecular_step(), Some(5));
    assert_eq!(app.state.circuit_state.recorded_molecular_steps(), frontier);
    assert_eq!(
        app.state.simulation_state.walkthrough_wire_probabilities(),
        Some(saved.as_slice())
    );

    app.handle_message(Message::ReturnToMolecularRun);
    assert_eq!(
        app.state.simulation_state.walkthrough_wire_probabilities(),
        Some(live.as_slice())
    );
    app.handle_message(Message::RunSimulation);
    if app.state.circuit_state.recorded_molecular_steps() == frontier {
        assert!(app.advance_molecular_run());
    }
    assert!(app.state.circuit_state.recorded_molecular_steps() > frontier);
}
