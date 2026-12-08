#![cfg(not(target_arch = "wasm32"))]

use egui::{Context, Event, FullOutput, PointerButton, Pos2, RawInput, Rect, Shape};
use quantsim_ui::{
    messages::Message,
    state::{ui_state::LayoutView, CentralPanelTab},
    QCSimApp,
};

fn frame(app: &mut QCSimApp, ctx: &Context, events: Vec<Event>) -> FullOutput {
    ctx.run(
        RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(1280., 1080.))),
            events,
            ..Default::default()
        },
        |ctx| eframe::App::update(app, ctx, &mut eframe::Frame::_new_kittest()),
    )
}

fn label(output: &FullOutput, expected: &str) -> Pos2 {
    output
        .shapes
        .iter()
        .find_map(|shape| {
            let Shape::Text(text) = &shape.shape else {
                return None;
            };
            let pos = text.visual_bounding_rect().center();
            (text.galley.text() == expected && shape.clip_rect.contains(pos)).then_some(pos)
        })
        .unwrap_or_else(|| panic!("Missing visible label {expected:?}"))
}

fn click(app: &mut QCSimApp, ctx: &Context, pos: Pos2) -> FullOutput {
    let mut events = vec![Event::PointerMoved(pos)];
    events.extend([true, false].map(|pressed| Event::PointerButton {
        pos,
        pressed,
        button: PointerButton::Primary,
        modifiers: egui::Modifiers::NONE,
    }));
    frame(app, ctx, events);
    frame(app, ctx, vec![])
}

#[test]
fn follow_steane_check_steps_in_the_circuit_inspector() {
    let mut app = QCSimApp::default();
    app.state.ui_state.show_welcome_screen = false;
    app.handle_message(Message::LoadTemplate("error_correction_steane.json".into()));
    app.handle_message(Message::ReadInspectorStep(12));
    assert_eq!(app.state.ui_state.selected_layout_wire, Some(7));
    let ctx = Context::default();
    ctx.style_mut(|style| style.animation_time = 0.0);
    frame(&mut app, &ctx, vec![]);
    let map = frame(&mut app, &ctx, vec![]);
    let mut focused = click(&mut app, &ctx, label(&map, "Follow wire"));
    assert_eq!(app.state.ui_state.layout_view, LayoutView::Follow);

    for (step, partner) in [(9, 0), (10, 6), (11, 4), (12, 2)] {
        let pos = label(&focused, &format!("{step} · q{partner}"));
        focused = click(&mut app, &ctx, pos);
        assert_eq!(app.state.ui_state.current_timestep, step);
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Circuit
        );
        assert_eq!(app.state.ui_state.selected_layout_wire, Some(7));
        assert!(!app.state.ui_state.show_results_window);
        label(&focused, if step == 12 { "q7 1" } else { "q7 50.00%" });
    }
}
