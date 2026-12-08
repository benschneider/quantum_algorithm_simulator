use crate::state::ui_state::StackCamera;
use egui::{PointerButton, Pos2, Response, Ui, Vec2};

#[derive(Clone, Copy)]
pub(super) struct Navigation {
    pub(super) zoom: f32,
    pub(super) pan: Vec2,
    pan_mode: bool,
}

impl Default for Navigation {
    fn default() -> Self {
        Self {
            zoom: 1.0,
            pan: Vec2::ZERO,
            pan_mode: false,
        }
    }
}

impl Navigation {
    const MAX_ZOOM: f32 = 128.0;

    /// Keep the point under the pointer fixed as the projection expands.
    fn zoom_at(&mut self, factor: f32, anchor: Vec2) {
        let zoom = (self.zoom * factor).clamp(1.0, Self::MAX_ZOOM);
        self.pan = if zoom == 1.0 {
            Vec2::ZERO
        } else {
            anchor + (self.pan - anchor) * (zoom / self.zoom)
        };
        self.zoom = zoom;
    }

    pub(super) fn gestures(
        &mut self,
        ui: &Ui,
        response: &Response,
        center: Pos2,
        camera: &mut StackCamera,
    ) -> bool {
        let touch = ui.input(|i| i.multi_touch());
        if let Some(gesture) = touch.filter(|g| {
            response.rect.contains(g.start_pos) && ui.rect_contains_pointer(response.rect)
        }) {
            self.zoom_at(
                gesture.zoom_delta,
                gesture.center_pos - gesture.translation_delta - center,
            );
            self.pan += gesture.translation_delta;
            return true;
        }
        if let Some(pointer) = response.hover_pos() {
            let factor = ui.input_mut(|i| {
                let delta = std::mem::take(&mut i.smooth_scroll_delta.y);
                i.zoom_delta() * (delta * 0.01).exp()
            });
            if factor != 1.0 {
                self.zoom_at(factor, pointer - center);
            }
        }
        let primary = response.dragged_by(PointerButton::Primary);
        if response.dragged_by(PointerButton::Middle)
            || (primary && (self.pan_mode || ui.input(|i| i.modifiers.shift)))
        {
            self.pan += response.drag_delta();
            return true;
        }
        if primary {
            let delta = response.drag_delta();
            camera.yaw = (camera.yaw + delta.x * 0.55 + 180.0).rem_euclid(360.0) - 180.0;
            camera.pitch = (camera.pitch - delta.y * 0.35).clamp(0.0, 75.0);
        }
        primary
    }

    pub(super) fn controls(&mut self, ui: &mut Ui, anchor: Vec2) {
        ui.horizontal_wrapped(|ui| {
            ui.label("Zoom").on_hover_text("Scroll or pinch over the stack to zoom at the pointer.");
            if ui
                .add_enabled(self.zoom > 1.0, egui::Button::new("−"))
                .clicked()
            {
                self.zoom_at(1.0 / 1.5, anchor);
            }
            if ui
                .add_enabled(self.zoom < Self::MAX_ZOOM, egui::Button::new("+"))
                .clicked()
            {
                self.zoom_at(1.5, anchor);
            }
            ui.label(format!("{:.0}%", self.zoom * 100.0));
            if ui.button("Fit").clicked() {
                self.zoom = 1.0;
                self.pan = Vec2::ZERO;
            }
            ui.separator();
            ui.selectable_value(&mut self.pan_mode, false, "Orbit")
                .on_hover_text("Drag to rotate the stack.");
            ui.selectable_value(&mut self.pan_mode, true, "Pan")
                .on_hover_text("Drag to move the stack. Shift-drag also pans in Orbit mode.");
        });
    }
}
