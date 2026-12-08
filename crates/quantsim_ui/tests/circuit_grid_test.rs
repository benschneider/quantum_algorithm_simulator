use quantsim_core::circuit::{Circuit, CircuitSection};
use quantsim_core::core::types::{Gate, Operation};
use quantsim_ui::ui::circuit_grid::{generate_circuit_grid, GridCell};

#[test]
fn timeline_scrollbars_reach_the_last_cell_and_keep_gates_visible() {
    use egui::{Event, PointerButton, Pos2, RawInput, Rect, Shape};
    use quantsim_ui::{messages::Message, ui::central_panel, QCSimApp};

    for (size, qubits, steps) in [
        (egui::vec2(1200.0, 700.0), 50, 100),
        (egui::vec2(1720.0, 940.0), 23, 48),
        (egui::vec2(390.0, 640.0), 3, 100),
    ] {
        let screen = Rect::from_min_size(Pos2::ZERO, size);
        let ctx = egui::Context::default();
        let track_color = egui::Color32::from_rgb(1, 2, 3);
        ctx.style_mut(|style| {
            style.visuals.extreme_bg_color = track_color;
            style.animation_time = 0.0;
        });
        let mut app = QCSimApp::default();
        app.handle_message(Message::ChangeQubits(qubits));
        app.handle_message(Message::ChangeTimesteps(steps));
        app.handle_message(Message::PlaceGate(Gate::Z, qubits - 1, steps - 1));
        app.state
            .circuit_state
            .circuit
            .set_section(
                None,
                CircuitSection {
                    automatic: false,
                    start: steps - 2,
                    end: steps,
                    label: "Final gates".into(),
                    description: String::new(),
                },
            )
            .unwrap();
        let mut render = |events| {
            ctx.run(
                RawInput {
                    screen_rect: Some(screen),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    central_panel::render(&mut app.state, ctx, &mut app.messages);
                },
            )
        };
        render(vec![]);
        let frame = render(vec![]);
        let track = frame
            .shapes
            .iter()
            .find_map(|shape| {
                if let Shape::Rect(rect) = &shape.shape {
                    let visible = rect.rect.intersect(shape.clip_rect).intersect(screen);
                    if rect.fill == track_color
                        && visible.width() > size.x * 0.5
                        && visible.height() >= 6.0
                        && visible.height() <= 16.0
                    {
                        return Some(visible);
                    }
                }
                None
            })
            .expect("a visible horizontal scroll track within the viewport");
        let text_position = |frame: &egui::FullOutput, label: &str| {
            frame.shapes.iter().find_map(|shape| {
                let Shape::Text(text) = &shape.shape else {
                    return None;
                };
                let pos = text.visual_bounding_rect().center();
                (text.galley.text() == label && shape.clip_rect.intersect(screen).contains(pos))
                    .then_some(pos)
            })
        };
        let gates = text_position(&frame, "Gates").expect("palette below the visible timeline");
        // The toolbar also shows the total number of steps.
        let near_end = (steps - 1).to_string();
        assert!(text_position(&frame, &near_end).is_none());
        let mut click = |pos| {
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
            render(vec![])
        };
        let right = click(egui::pos2(track.right() - 2.0, track.center().y));
        assert!(text_position(&right, &near_end).is_some());
        let last = if qubits == 3 {
            assert!(gates.y < size.y / 2.0, "small circuits stay compact");
            right
        } else {
            let vertical = right
                .shapes
                .iter()
                .find_map(|shape| {
                    let Shape::Rect(rect) = &shape.shape else {
                        return None;
                    };
                    let visible = rect.rect.intersect(shape.clip_rect).intersect(screen);
                    (rect.fill == track_color
                        && visible.height() > size.y / 3.0
                        && visible.width() <= 16.0
                        && visible.bottom() < gates.y)
                        .then_some(visible)
                })
                .expect("vertical scrollbar beside the grid");
            click(egui::pos2(vertical.center().x, vertical.bottom() - 2.0))
        };
        assert!(
            text_position(&last, "Z").is_some(),
            "last wire and step are reachable"
        );
        assert!(text_position(&last, &format!("q{}", qubits - 1)).is_some());
        assert!(text_position(&last, &near_end).is_some());
        assert!(text_position(&last, "Final gates").is_some());
        assert_eq!(text_position(&last, "Gates"), Some(gates));
    }
}

#[test]
fn section_header_spans_its_numbered_columns_and_aligns_with_gates() {
    let mut circuit = Circuit::new(2);
    circuit.steps.resize(4, vec![]);
    circuit
        .set_section(
            None,
            CircuitSection {
                automatic: false,
                label: "X coupling".into(),
                description: String::new(),
                start: 2,
                end: 3,
            },
        )
        .unwrap();

    let ctx = egui::Context::default();
    let _ = ctx.run(Default::default(), |ctx| {
        egui::CentralPanel::default().show(ctx, |ui| {
            let grid = generate_circuit_grid(&circuit, ui, 4, 2);
            let headers = grid
                .cells
                .iter()
                .filter_map(|cell| match cell {
                    GridCell::Timestep { step, rect } => Some((*step, *rect)),
                    _ => None,
                })
                .collect::<Vec<_>>();
            assert_eq!(
                headers.iter().map(|&(step, _)| step).collect::<Vec<_>>(),
                [1, 2, 3, 4]
            );
            let section = grid
                .cells
                .iter()
                .find_map(|cell| match cell {
                    GridCell::Section { rect, index: 0 } => Some(*rect),
                    _ => None,
                })
                .unwrap();
            assert_eq!(section.left(), headers[1].1.left());
            assert_eq!(section.right(), headers[2].1.right());
            assert!(section.bottom() < headers[1].1.top());
            for cell in &grid.cells {
                if let GridCell::Empty { rect, col, .. } = cell {
                    assert_eq!(rect.center().x, headers[*col].1.center().x);
                }
            }
        });
    });
}

#[test]
fn directional_gates_label_their_actual_wires_and_parallel_pairs() {
    let mut circuit = Circuit::new(4);
    circuit.steps = vec![
        vec![
            Operation::new(Gate::CX, vec![2, 0], vec![]),
            Operation::new(Gate::CY, vec![1, 3], vec![]),
        ],
        vec![Operation::new(Gate::CCNOT, vec![2, 3, 1], vec![])],
        vec![Operation::new(Gate::SWAP, vec![0, 1], vec![])],
    ];
    let ctx = egui::Context::default();
    let _ = ctx.run(Default::default(), |ctx| {
        egui::CentralPanel::default().show(ctx, |ui| {
            let grid = generate_circuit_grid(&circuit, ui, 3, 0);
            let column = |col| {
                grid.cells
                    .iter()
                    .filter_map(|cell| match cell {
                        GridCell::Gate(gate) if gate.col == col => Some(gate.label.as_str()),
                        _ => None,
                    })
                    .collect::<Vec<_>>()
            };
            assert_eq!(column(0), ["X tgt·1", "Ctrl·2", "Ctrl·1", "Y tgt·2"]);
            assert_eq!(column(1), ["X tgt", "Ctrl", "Ctrl"]);
            assert_eq!(column(2), ["SWAP", "SWAP"]);
        });
    });
}

#[test]
fn section_disclosure_and_folded_column_reopen_the_original_gates() {
    use egui::{Event, PointerButton, Pos2, RawInput, Rect, Shape};
    use quantsim_ui::{components::circuit_grid::circuit_grid, messages::Message, QCSimApp};

    let ctx = egui::Context::default();
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("period_finding_15.json".into()));
    app.handle_message(Message::ExpandModularBlock { column: 1 });
    app.handle_message(Message::ToggleCircuitFold { start: 2, end: 10 });
    let frame = |app: &mut QCSimApp, events| {
        let out = ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(1250., 710.))),
                events,
                ..Default::default()
            },
            |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    let step = app.state.ui_state.current_timestep;
                    circuit_grid(&mut app.state, ui, &mut app.messages, step);
                });
            },
        );
        for msg in app.drain_messages() {
            app.handle_message(msg);
        }
        out.shapes
            .into_iter()
            .filter_map(|s| match s.shape {
                Shape::Text(t) => Some((
                    t.galley.text().to_owned(),
                    t.visual_bounding_rect().center(),
                )),
                Shape::Path(path) if path.points.len() == 3 => Some((
                    "disclosure".to_string(),
                    path.visual_bounding_rect().center(),
                )),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    let start_step = app.state.ui_state.current_timestep;
    // The first multi-step section is the parent of the ×2 group.
    for (label, outer, inner) in [
        ("disclosure", true, true),
        ("2–11", false, true),
        ("×2", false, false),
    ] {
        let labels = frame(&mut app, vec![]);
        let pos = labels
            .iter()
            .find(|(s, _)| s == label)
            .unwrap_or_else(|| panic!("missing {label}: {labels:?}"))
            .1;
        for pressed in [true, false] {
            frame(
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
        assert_eq!(app.state.circuit_state.is_folded(2, 11), outer);
        assert_eq!(app.state.circuit_state.is_folded(2, 10), inner);
        assert_eq!(app.state.ui_state.current_timestep, start_step);
    }
    assert!(frame(&mut app, vec![]).iter().any(|(s, _)| s == "Ctrl"));
}
