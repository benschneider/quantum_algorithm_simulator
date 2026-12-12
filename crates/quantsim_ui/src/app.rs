use crate::handlers;
use crate::messages::Message;
use crate::state::AppState;
use crate::ui::theme;

#[derive(Default)]
pub struct QCSimApp {
    pub state: AppState,
    pub messages: Vec<Message>,
}

impl QCSimApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        log::debug!("QCSimApp::new() called");
        theme::apply_theme(&cc.egui_ctx);

        Self {
            state: AppState::new(),
            messages: Vec::new(),
        }
    }

    pub fn dispatch(&mut self, message: Message) {
        self.messages.push(message);
    }
    pub fn handle_message(&mut self, message: Message) {
        handlers::handle_message(&mut self.state, message, &mut self.messages);
    }

    /// Advance an automatic molecular Run by a bounded batch, as the editor does per frame.
    /// Returns true while additional computation or compiler I/O remains.
    pub fn advance_molecular_run(&mut self) -> bool {
        handlers::circuit_grid_handler::molecular_run::advance(&mut self.state)
    }

    /// Advance a requested exact wire readout by one group. Returns true if more remain.
    pub fn advance_wire_resolution(&mut self) -> bool {
        handlers::simulation_handler::resolve_wires::advance(&mut self.state)
    }

    /// Last automatic molecular Run status, as displayed above the circuit grid.
    pub fn molecular_run_status(&self) -> Option<&str> {
        self.state.molecular_run.status.as_deref()
    }

    /// Drains the message queue, returning all pending messages.
    /// This is primarily a helper for testing environments where the main
    /// `eframe::App::update` loop is not running.
    pub fn drain_messages(&mut self) -> Vec<Message> {
        std::mem::take(&mut self.messages)
    }
}

impl eframe::App for QCSimApp {
    #[cfg(target_arch = "wasm32")]
    fn as_any_mut(&mut self) -> Option<&mut dyn std::any::Any> {
        Some(self)
    }

    /// The `update` function is the main entry point for the application's
    /// update loop. It is called by `eframe` on every frame.
    ///
    /// The application follows a message-based architecture. The `update`
    /// function first processes any messages that have been dispatched since
    /// the last frame. These messages can trigger changes in the application
    /// state.
    ///
    /// After processing messages, the `update` function renders the UI. The
    /// UI is rendered by calling the `render` functions of the various UI
    /// components. These `render` functions can dispatch new messages, which
    /// will be processed in the next frame.
    ///
    /// This architecture allows for a clear separation of concerns between
    /// the application logic and the UI. The application logic is implemented
    /// in the message handlers, and the UI is implemented in the `render`
    /// functions.
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        let messages: Vec<Message> = std::mem::take(&mut self.messages);
        for message in messages {
            handlers::handle_message(&mut self.state, message, &mut self.messages);
        }
        #[cfg(not(target_arch = "wasm32"))]
        if self.state.molecular_expansion.is_some() {
            handlers::circuit_grid_handler::molecular_expansion::poll(&mut self.state);
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        }
        if self.advance_molecular_run() {
            if self.state.molecular_run.waiting() {
                ctx.request_repaint_after(std::time::Duration::from_millis(25));
            } else {
                ctx.request_repaint();
            }
        }
        if let Some(delay) = handlers::playback::advance(&mut self.state, ctx.input(|i| i.time)) {
            ctx.request_repaint_after(delay);
        }
        if self.advance_wire_resolution() {
            ctx.request_repaint();
        }

        let state = &mut self.state;
        let mut ui_messages = Vec::new();

        let top_panel_messages = crate::ui::top_panel::render(state, ctx);
        ui_messages.extend(top_panel_messages);

        if state.ui_state.show_gate_editor_window {
            let mut open = state.ui_state.show_gate_editor_window;
            egui::Window::new("Gate Editor")
                .vscroll(true)
                .open(&mut open)
                .show(ctx, |ui| {
                    crate::components::gate_editor::gate_editor_panel(state, ui, &mut ui_messages);
                });
            if !open {
                state.ui_state.palette_gate_for_editing = None;
            }
            state.ui_state.show_gate_editor_window = open;
        }

        crate::ui::learning_panels::render(state, ctx, &mut ui_messages);
        crate::ui::central_panel::render(state, ctx, &mut ui_messages);
        crate::ui::welcome_screen::render(state, ctx);
        crate::ui::info_panel::render(state, ctx);
        state.ui_state.mps_ladder.show(ctx);

        if let Some(message) =
            crate::components::initial_state_editor::initial_state_editor(state, ctx)
        {
            ui_messages.push(message);
        }

        crate::components::custom_gate_definition_editor::custom_gate_definition_editor(
            state,
            ctx,
            &mut ui_messages,
        );

        self.messages.extend(ui_messages);

        self.state.ui_state.bloch_sphere_animation_time += ctx.input(|i| i.unstable_dt) as f64;
        if self.state.ui_state.bloch_sphere_animation_time > 1.0 {
            self.state.ui_state.bloch_sphere_animation_time = 0.0;
        }
        if !self.messages.is_empty() {
            ctx.request_repaint();
        }
    }
}
