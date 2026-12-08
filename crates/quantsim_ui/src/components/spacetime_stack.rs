mod navigation;
mod section_axis;

use navigation::Navigation;

use super::qubit_layout::{check_regions, local_coordinates, site_name};
use super::site_readout::{probability_color, SiteReadout};
use crate::state::ui_state::StackCamera;
use egui::{
    pos2, vec2, Align2, Color32, FontId, PointerButton, Pos2, Rect, Sense, Shape, Stroke,
    StrokeKind, Ui, Vec2,
};
use quantsim_core::{
    circuit::{CheckRegion, Circuit, QubitLayout, QubitRole},
    core::types::Operation,
};

/// Orthographic projection of a physical plane and its displacement through time.
struct Projection {
    base: Vec<(Pos2, f32)>,
    corners: [Pos2; 4],
    time_origin: Pos2,
    rise: f32,
    depth_rise: f32,
}

impl Projection {
    #[cfg(test)]
    fn new(layout: &QubitLayout, steps: usize, camera: &StackCamera, viewport: Rect) -> Self {
        Self::project(layout, steps, camera, viewport, &Navigation::default())
    }

    fn project(
        layout: &QubitLayout,
        steps: usize,
        camera: &StackCamera,
        viewport: Rect,
        nav: &Navigation,
    ) -> Self {
        let coords = local_coordinates(&layout.positions);
        let bounds = Rect::from_points(&coords);
        let unit = bounds.width().max(bounds.height()).max(1.0);
        let (sy, cy) = camera.yaw.to_radians().sin_cos();
        let (sp, cp) = camera.pitch.to_radians().sin_cos();
        let rotate = |p: Pos2| {
            let local = (p - bounds.center()) / unit;
            let forward = local.x * sy + local.y * cy;
            (
                pos2(local.x * cy - local.y * sy, forward * sp),
                forward * cp,
            )
        };
        let plate = bounds.expand(unit * 0.075);
        // Near a cardinal angle two corners trade places at the left edge.
        // Slide along the edge between them so the time labels follow the orbit.
        // At least one component is saturated, keeping the anchor on the perimeter.
        let edge_fraction = |component: f32| (component / 0.2).clamp(-1.0, 1.0);
        let axis_point = plate.center()
            + vec2(
                -plate.width() * edge_fraction(cy),
                plate.height() * edge_fraction(sy),
            ) * 0.5;
        let corners = [
            plate.left_top(),
            plate.right_top(),
            plate.right_bottom(),
            plate.left_bottom(),
        ]
        .map(|p| rotate(p).0);
        let height = if steps == 0 {
            0.0
        } else {
            0.26 + 0.025 * steps.min(18) as f32
        };
        let rise = vec2(0.0, -height * cp);
        let mut extents = Rect::from_points(&corners);
        extents = extents.union(extents.translate(rise));
        let space = viewport.shrink2(vec2(32.0, 23.0));
        let scale = (space.width() / extents.width().max(0.001))
            .min(space.height() / extents.height().max(0.001))
            .max(1.0);
        let scale = scale * nav.zoom;
        let center = space.center() + nav.pan;
        let place = |p: Pos2| center + (p - extents.center()) * scale;
        let base = coords
            .into_iter()
            .map(|p| {
                let (p, depth) = rotate(p);
                (place(p), depth)
            })
            .collect();
        let intervals = steps.max(1) as f32;
        Self {
            base,
            corners: corners.map(place),
            time_origin: place(rotate(axis_point).0),
            rise: rise.y * scale / intervals,
            depth_rise: height * sp / intervals,
        }
    }

    fn site(&self, wire: usize, step: usize) -> (Pos2, f32) {
        let (p, depth) = self.base[wire];
        (
            p + vec2(0.0, self.rise * step as f32),
            depth + self.depth_rise * step as f32,
        )
    }

    fn plate(&self, step: usize) -> [Pos2; 4] {
        self.corners.map(|p| p + vec2(0.0, self.rise * step as f32))
    }
}

fn time_divisions(end: usize, intervals: usize) -> impl Iterator<Item = usize> {
    (0..=intervals).map(move |i| ((end as u128 * i as u128) / intervals as u128) as usize)
}

// Sample long timelines across their full extent and include the current slice
// and its immediate neighbors at full resolution.
fn visible_steps(end: usize, active: usize) -> Vec<usize> {
    const LIMIT: usize = 100;
    if end <= LIMIT {
        return (0..=end).collect();
    }
    let mut steps: Vec<_> = time_divisions(end, LIMIT).collect();
    steps.extend([
        active.saturating_sub(1),
        active,
        active.saturating_add(1).min(end),
    ]);
    steps.sort_unstable();
    steps.dedup();
    steps
}

struct Site<'a> {
    wire: usize,
    step: usize,
    pos: Pos2,
    depth: f32,
    op: Option<&'a Operation>,
}

fn pick_site<'a, 'op>(
    sites: &'a [Site<'op>],
    pointer: Pos2,
    active: usize,
) -> Option<&'a Site<'op>> {
    // The last painted glyph wins when the pointer is inside overlapping glyphs.
    // Between glyphs, use the nearest center inside the larger touch target.
    let mut closest = None;
    let mut best = 12.0_f32.powi(2);
    for site in sites.iter().rev() {
        let d = site.pos.distance_sq(pointer);
        if d <= site_radius(site, active).powi(2) {
            return Some(site);
        }
        if d < best {
            closest = Some(site);
            best = d;
        }
    }
    closest
}

fn site_radius(site: &Site<'_>, active: usize) -> f32 {
    if site.step == active {
        5.5
    } else if site.op.is_some() {
        3.2
    } else {
        2.0
    }
}

fn canvas_size(ui: &Ui, expanded: bool) -> Vec2 {
    let width = ui.available_width().max(1.0);
    if expanded && ui.layer_id().order == egui::Order::Middle {
        // The window scroll area's viewport follows the user's resize in both directions.
        return vec2(width, (ui.clip_rect().height() - 170.0).max(140.0));
    }
    if expanded {
        // The scroll area's clip height tracks the space above a mobile results drawer.
        let height = (ui.ctx().screen_rect().height() * 0.60)
            .min(ui.clip_rect().height() - 92.0)
            .min(width * 0.90)
            .clamp(140.0, 600.0);
        return vec2(width, height);
    }
    let height_limit = (ui.ctx().screen_rect().height() * 0.39).clamp(230.0, 355.0);
    vec2(width, (width * 0.65).clamp(230.0, height_limit))
}

/// Display the physical sites at successive circuit steps. Only a click returns a new readout.
pub(super) fn draw_stack(
    ui: &mut Ui,
    circuit: &Circuit,
    (layout, regions): (&QubitLayout, &[CheckRegion]),
    (timestep, selected): (usize, Option<usize>),
    camera: &mut StackCamera,
    expanded: bool,
    readout: SiteReadout<'_>,
) -> Option<(usize, usize)> {
    if layout.positions.is_empty() {
        return None;
    }
    let end = circuit.steps.len();
    let active = timestep.min(end);
    let (rect, response) =
        ui.allocate_exact_size(canvas_size(ui, expanded), Sense::click_and_drag());
    let mut plot = rect;
    if !circuit.sections.is_empty() {
        plot.min.x += (rect.width() * 0.30).min(132.0);
    }
    // Section descriptions and readout controls change the preceding widget count while stepping.
    let nav_id = egui::Id::new(("stack_navigation", circuit.num_qubits, end));
    let mut nav = ui
        .data(|data| data.get_temp::<Navigation>(nav_id))
        .unwrap_or_default();
    let dragging = nav.gestures(ui, &response, plot.center(), camera);
    let view = Projection::project(layout, end, camera, plot, &nav);
    let steps = visible_steps(end, active);
    let painter = ui.painter_at(rect);
    let visuals = ui.visuals();
    let ink = visuals.text_color();
    let muted = visuals.weak_text_color();
    let physical = if visuals.dark_mode {
        Color32::from_rgb(117, 196, 231)
    } else {
        Color32::from_rgb(28, 100, 144)
    };
    let gate = if visuals.dark_mode {
        Color32::from_rgb(255, 198, 100)
    } else {
        Color32::from_rgb(152, 82, 6)
    };
    let ancilla = if visuals.dark_mode {
        Color32::from_rgb(205, 156, 234)
    } else {
        Color32::from_rgb(115, 58, 157)
    };
    let surface = visuals.extreme_bg_color;
    painter.rect_filled(rect, 4.0, surface);

    // A time axis and the selected wire's continuous trace provide an orientation
    // reference even for an arrangement with no links or no gates.
    // Every fifth of the time range is also present in the 100-interval overview.
    let mut ticks = time_divisions(end, end.clamp(1, 5)).peekable();
    for &step in &steps {
        if ticks.next_if_eq(&step).is_none() && step != active {
            continue;
        }
        let corners = view.plate(step);
        let focus = step == active;
        let stroke = if focus {
            Stroke::new(1.2_f32, physical.gamma_multiply(0.8))
        } else {
            Stroke::new(0.7_f32, muted.gamma_multiply(0.32))
        };
        if focus {
            painter.add(Shape::convex_polygon(
                corners.to_vec(),
                physical.gamma_multiply(0.09),
                stroke,
            ));
        } else {
            painter.add(Shape::closed_line(corners.to_vec(), stroke));
        }
        // Adjacent end/active labels can coincide in long circuits.
        let label_clear = (step.abs_diff(active) as f32 * view.rise.abs()) > 16.0;
        if focus || ((step == 0 || step == end) && label_clear) {
            let left = view.time_origin + vec2(0.0, step as f32 * view.rise);
            painter.text(
                left - vec2(4.0, 0.0),
                Align2::RIGHT_CENTER,
                format!("t{step}"),
                FontId::monospace(10.0),
                if focus { ink } else { muted },
            );
        }
    }
    // Use screen-space padding, as for the active qubit glyphs. This leaves a
    // visible band even when the camera projects the entire plane onto a line.
    for region in regions
        .iter()
        .filter(|r| (r.start..=r.end).contains(&active))
    {
        let sites = region
            .wires
            .iter()
            .copied()
            .filter(|&wire| wire < view.base.len())
            .map(|wire| view.site(wire, active).0);
        check_regions::paint_projected(ui, &painter, &region.basis, sites, 10.0, 0.85);
    }
    for wire in 0..layout.positions.len() {
        let traced = selected == Some(wire);
        let stroke = if traced {
            Stroke::new(2.0_f32, ancilla)
        } else {
            Stroke::new(0.7_f32, muted.gamma_multiply(0.45))
        };
        painter.line_segment([view.site(wire, 0).0, view.site(wire, end).0], stroke);
    }

    let count = layout.positions.len();
    let crowded = count > 16;
    // Even a small register gets visually dense when adjacent slices are
    // closer on screen than the diameter of an active site.
    let dense_stack = crowded || (end > 0 && view.rise.abs() < 11.0);
    let context_strength = |step: usize| {
        if dense_stack {
            0.23 + 0.22 / step.abs_diff(active).max(1) as f32
        } else {
            0.72
        }
    };
    let link_stroke = Stroke::new(
        if dense_stack { 1.0_f32 } else { 1.5_f32 },
        surface.lerp_to_gamma(physical, if dense_stack { 0.45 } else { 0.62 }),
    );
    for &[a, b] in &layout.links {
        let line = [view.site(a, active).0, view.site(b, active).0];
        painter.extend(Shape::dashed_line(&line, link_stroke, 5.0, 3.0));
    }
    let mut sites = Vec::with_capacity(count * steps.len());
    let mut active_connections = Vec::new();
    for &step in &steps {
        let mut on_wire = vec![None; count];
        if let Some(ops) = step.checked_sub(1).and_then(|i| circuit.steps.get(i)) {
            for op in ops.iter().take(count) {
                for &wire in op.qubits.iter().take(count) {
                    if let Some(slot) = on_wire.get_mut(wire as usize) {
                        *slot = Some(op);
                    }
                }
                // Directional gates have one target and one or more controls. For
                // other multi-site operations draw undirected group membership.
                if let Some((&last, others)) = op.qubits.split_last() {
                    let last = last as usize;
                    if last < count {
                        let stroke = if step == active {
                            Stroke::new(if dense_stack { 3.5_f32 } else { 2.2_f32 }, gate)
                        } else {
                            Stroke::new(
                                1.0_f32,
                                surface.lerp_to_gamma(gate, 0.72 * context_strength(step)),
                            )
                        };
                        for &other in others.iter().take(count).filter(|&&w| (w as usize) < count) {
                            let line = Shape::line_segment(
                                [view.site(last, step).0, view.site(other as usize, step).0],
                                stroke,
                            );
                            if dense_stack && step == active {
                                active_connections.push(line);
                            } else {
                                painter.add(line);
                            }
                        }
                    }
                }
            }
        }
        for (wire, op) in on_wire.into_iter().enumerate() {
            let (pos, depth) = view.site(wire, step);
            sites.push(Site {
                wire,
                step,
                pos,
                depth,
                op,
            });
        }
    }
    // On a crowded chip paint the active bonds and their endpoints in front of
    // the other time slices. Hit testing uses the same order.
    let foreground = |s: &Site<'_>| {
        dense_stack && s.step == active && (s.op.is_some() || selected == Some(s.wire))
    };
    sites.sort_by(|a, b| {
        foreground(a)
            .cmp(&foreground(b))
            .then_with(|| a.depth.total_cmp(&b.depth))
            .then(a.step.cmp(&b.step))
    });
    let hovered = response
        .hover_pos()
        .filter(|_| !dragging)
        .and_then(|p| pick_site(&sites, p, active));
    let mut label_rects: Vec<Rect> = Vec::new();
    for site in &sites {
        if foreground(site) && !active_connections.is_empty() {
            painter.extend(active_connections.drain(..));
        }
        let role = circuit.qubit_roles[site.wire];
        let role_color = if role == Some(QubitRole::Ancilla) {
            ancilla
        } else {
            physical
        };
        let color = if site.op.is_some() { gate } else { role_color };
        let chosen = site.step == active && selected == Some(site.wire);
        let near = hovered.is_some_and(|other| (other.wire, other.step) == (site.wire, site.step));
        let r = site_radius(site, active);
        let (fill, border) = if site.step == active {
            if let Some(p) = readout.probability(site.wire) {
                let width = if site.op.is_some() { 2.0_f32 } else { 0.8_f32 };
                (
                    probability_color(p, visuals.dark_mode),
                    Stroke::new(width, color),
                )
            } else if readout.depends_on_skip(site.wire) {
                (surface, Stroke::new(1.0_f32, color))
            } else if crowded && site.op.is_none() && !chosen {
                (surface.lerp_to_gamma(role_color, 0.56), Stroke::NONE)
            } else {
                (color, Stroke::NONE)
            }
        } else {
            let strength = context_strength(site.step) * if site.op.is_some() { 1.0 } else { 0.6 };
            (surface.lerp_to_gamma(color, strength), Stroke::NONE)
        };
        let mark = Rect::from_center_size(site.pos, Vec2::splat(2.0 * r));
        if role == Some(QubitRole::Ancilla) {
            painter.rect(mark, 1.0, fill, border, StrokeKind::Inside);
        } else {
            painter.circle(site.pos, r, fill, border);
        }
        if chosen || near {
            let outline = Stroke::new(1.6_f32, if near { ink } else { ancilla });
            if role == Some(QubitRole::Ancilla) {
                painter.rect_stroke(mark.expand(2.7), 2.0, outline, StrokeKind::Inside);
            } else {
                painter.circle_stroke(site.pos, r + 2.7, outline);
            }
        }
        // A target cross is meaningful only for a gate with a known direction.
        if site.step == active
            && site
                .op
                .and_then(Operation::controlled_action)
                .is_some_and(|(_, t, _)| t as usize == site.wire)
        {
            let cross = Stroke::new(
                1.0_f32,
                if fill.intensity() > 0.5 {
                    Color32::BLACK
                } else {
                    Color32::WHITE
                },
            );
            painter.line_segment(
                [site.pos - vec2(2.8, 0.0), site.pos + vec2(2.8, 0.0)],
                cross,
            );
            painter.line_segment(
                [site.pos - vec2(0.0, 2.8), site.pos + vec2(0.0, 2.8)],
                cross,
            );
        }
    }
    // Label the selected site first so dense circuits never displace its annotation.
    for site in sites
        .iter()
        .filter(|s| s.step == active && selected == Some(s.wire))
        .chain(
            sites
                .iter()
                .rev()
                .filter(|s| s.step == active && selected != Some(s.wire)),
        )
    {
        if !rect.contains(site.pos)
            || (nav.zoom == 1.0
                && selected != Some(site.wire)
                && (crowded || (count > 8 && site.op.is_none())))
        {
            continue;
        }
        let mut name = site_name(circuit, site.wire);
        if readout.depends_on_skip(site.wire) {
            name.push('?');
        }
        let label = match site.op {
            Some(op) => format!("{name} · {}", op.id),
            None => name,
        };
        let text = painter.layout_no_wrap(label, FontId::monospace(11.0), ink);
        let label_rect = Rect::from_min_size(site.pos + vec2(5.0, -19.0), text.size()).expand(1.5);
        if rect.contains_rect(label_rect) && !label_rects.iter().any(|r| r.intersects(label_rect)) {
            label_rects.push(label_rect);
            painter.rect_filled(label_rect, 2.0, surface);
            painter.galley(label_rect.min + vec2(1.5, 1.5), text, ink);
        }
    }
    let hovered_section = section_axis::paint(
        ui,
        rect,
        &view,
        circuit,
        active,
        physical,
        response.hover_pos().filter(|_| !dragging),
    );
    let picked = if !dragging && response.clicked_by(PointerButton::Primary) {
        response
            .interact_pointer_pos()
            .and_then(|pos| pick_site(&sites, pos, active))
            .map(|s| (s.wire, s.step))
    } else {
        None
    };
    let response = response.on_hover_cursor(if dragging {
        egui::CursorIcon::Grabbing
    } else if hovered.is_some() {
        egui::CursorIcon::PointingHand
    } else {
        egui::CursorIcon::Grab
    });
    if let Some(section) = hovered_section {
        response.on_hover_ui_at_pointer(|ui| {
            ui.strong(&section.label);
            ui.label(section_axis::range_text(section));
        });
    } else if let Some(site) = hovered {
        response.on_hover_ui_at_pointer(|ui| {
            ui.strong(format!("q{} · Step {}", site.wire, site.step));
            if site.step == active {
                readout.show_probability(ui, site.wire);
            }
            if let Some(section) = circuit.section_at(site.step) {
                ui.label(&section.label);
            }
            if let Some(op) = site.op {
                let wires = op
                    .qubits
                    .iter()
                    .take(count)
                    .map(|q| format!("q{q}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                ui.label(format!("{} on {wires}", op.id));
                if let Some(name) = &op.name {
                    ui.label(name);
                }
            } else if site.step == 0 {
                ui.label("Initial state");
            } else {
                ui.label("Idle");
            }
        });
    }
    let anchor = selected
        .filter(|&q| q < count)
        .map(|q| view.site(q, active).0)
        .filter(|p| rect.contains(*p))
        .unwrap_or(plot.center());
    nav.controls(ui, anchor - plot.center());
    ui.data_mut(|data| data.insert_temp(nav_id, nav));
    ui.horizontal_wrapped(|ui| {
        ui.weak("Time runs upward");
        ui.colored_label(physical, "Dashed · physical link");
        ui.colored_label(gate, "Gold · gate");
    });
    if !regions.is_empty() {
        check_regions::legend(ui, layout, regions, active);
    }
    if end > 100 {
        ui.weak(format!(
            "Showing {} slices across steps 0–{end}.",
            steps.len()
        ));
    }
    picked
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, Modifiers, RawInput};
    use quantsim_core::core::types::Gate;

    #[test]
    fn time_axis_stays_on_the_plate_as_the_camera_crosses_a_cardinal_angle() {
        let layout = QubitLayout::grid(9);
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(660.0, 280.0));
        let project = |yaw| Projection::new(&layout, 17, &StackCamera { yaw, pitch: 60.0 }, rect);
        for yaw in [-180.0, -90.0, 0.0, 90.0, 180.0] {
            let before = project(yaw - 0.01);
            let after = project(yaw + 0.01);
            assert!(before.time_origin.distance(after.time_origin) < 1.0);
            for view in [before, after] {
                let on_edge = (0..4).any(|i| {
                    let a = view.corners[i];
                    let b = view.corners[(i + 1) % 4];
                    let edge = b - a;
                    let along =
                        ((view.time_origin - a).dot(edge) / edge.length_sq()).clamp(0.0, 1.0);
                    view.time_origin.distance(a + along * edge) < 0.01
                });
                assert!(on_edge);
            }
        }
    }

    #[test]
    fn fitting_preserves_vertical_worldlines_and_camera_depth() {
        let camera = StackCamera::default();
        let viewport = Rect::from_min_size(Pos2::ZERO, vec2(320.0, 245.0));
        let layout = QubitLayout::grid(21);
        for yaw in [-180.0, -45.0, 90.0] {
            let view = Projection::new(&layout, 100, &StackCamera { yaw, ..camera }, viewport);
            for wire in 0..21 {
                let (start, _) = view.site(wire, 0);
                let (end, _) = view.site(wire, 100);
                assert_eq!(start.x, end.x);
                assert!(end.y < start.y);
                assert!(viewport.contains(start) && viewport.contains(end));
            }
        }
        assert_eq!(visible_steps(100, 43), (0..=100).collect::<Vec<_>>());
        let steps = visible_steps(1_000_000, 543_219);
        assert!(steps.len() <= 104);
        for step in [0, 543_218, 543_219, 543_220, 1_000_000] {
            assert!(steps.contains(&step));
        }
    }

    #[test]
    fn long_import_draws_intermediate_time_guides_on_sampled_slices() {
        let ctx = egui::Context::default();
        let mut circuit = Circuit::new(1);
        circuit.steps.resize_with(1001, Vec::new);
        let layout = QubitLayout::line(1);
        let mut camera = StackCamera::default();
        let mut rect = Rect::NOTHING;
        let drawn = ctx.run(RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                rect = Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                draw_stack(
                    ui,
                    &circuit,
                    (&layout, &layout.check_regions),
                    (502, None),
                    &mut camera,
                    false,
                    SiteReadout::Unavailable,
                );
            });
        });
        let view = Projection::new(&layout, 1001, &camera, rect);
        for step in [0, 200, 400, 600, 800, 1001] {
            let plate = view.plate(step);
            assert!(
                drawn.shapes.iter().any(|c| matches!(
                    &c.shape, Shape::Path(path) if path.closed && path.points.as_slice() == plate
                )),
                "missing guide at t{step}"
            );
        }
    }

    #[test]
    fn picks_the_front_glyph_when_projected_sites_coincide() {
        let mut layout = QubitLayout::line(2);
        layout.positions = vec![[0, -1], [0, 1]];
        let view = Projection::new(
            &layout,
            2,
            &StackCamera {
                yaw: 0.0,
                pitch: 0.0,
            },
            Rect::from_min_size(Pos2::ZERO, vec2(600.0, 320.0)),
        );
        let sites: Vec<_> = (0..2)
            .map(|wire| {
                let (pos, depth) = view.site(wire, 1);
                Site {
                    wire,
                    step: 1,
                    pos,
                    depth,
                    op: None,
                }
            })
            .collect();
        assert_eq!(sites[0].pos, sites[1].pos);
        assert!(sites[0].depth < sites[1].depth);
        assert_eq!(pick_site(&sites, sites[0].pos, 1).unwrap().wire, 1);
    }

    #[test]
    fn stepping_a_large_layout_highlights_only_the_current_bonds_in_front_of_spectators() {
        let mut circuit = Circuit::new(53);
        circuit.steps = vec![
            vec![Operation::new(Gate::H, vec![19], vec![])],
            vec![
                Operation::new(Gate::CZ, vec![19, 20], vec![]),
                Operation::new(Gate::CZ, vec![27, 28], vec![]),
            ],
            vec![Operation::new(Gate::CZ, vec![19, 27], vec![])],
        ];
        let layout = QubitLayout::grid(53);
        let ctx = egui::Context::default();
        for active in 1..=3 {
            let mut rect = Rect::NOTHING;
            let mut camera = StackCamera::default();
            let output = ctx.run(RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    rect = Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                    draw_stack(
                        ui,
                        &circuit,
                        (&layout, &layout.check_regions),
                        (active, None),
                        &mut camera,
                        false,
                        SiteReadout::Unavailable,
                    );
                });
            });
            let view = Projection::new(&layout, 3, &camera, rect);
            let gate = Color32::from_rgb(255, 198, 100);
            let bonds: Vec<_> = output
                .shapes
                .iter()
                .enumerate()
                .filter_map(|(i, c)| match c.shape {
                    Shape::LineSegment { points, stroke } if stroke.color == gate => {
                        Some((i, points))
                    }
                    _ => None,
                })
                .collect();
            let expected: Vec<_> = circuit.steps[active - 1]
                .iter()
                .filter_map(|op| {
                    let [a, b] = *op.qubits.as_slice() else {
                        return None;
                    };
                    Some([
                        view.site(b as usize, active).0,
                        view.site(a as usize, active).0,
                    ])
                })
                .collect();
            assert_eq!(
                bonds.iter().map(|&(_, points)| points).collect::<Vec<_>>(),
                expected
            );
            if let Some(&(index, _)) = bonds.first() {
                let foreground_nodes: Vec<_> = output.shapes[index..]
                    .iter()
                    .filter_map(|c| {
                        if let Shape::Circle(site) = &c.shape {
                            Some(site.fill)
                        } else {
                            None
                        }
                    })
                    .collect();
                assert_eq!(foreground_nodes, vec![gate; 2 * expected.len()]);
            }
        }
    }

    #[test]
    fn long_steane_stack_keeps_the_three_active_checks_above_fainter_context() {
        let circuit = quantsim_core::circuits::load_template("error_correction_steane").unwrap();
        let layout = circuit.layout.as_ref().unwrap();
        for visuals in [egui::Visuals::light(), egui::Visuals::dark()] {
            let background = visuals.extreme_bg_color;
            let contrast = |color: Color32| {
                i32::from(color.r().abs_diff(background.r()))
                    + i32::from(color.g().abs_diff(background.g()))
                    + i32::from(color.b().abs_diff(background.b()))
            };
            let ctx = egui::Context::default();
            ctx.set_visuals(visuals);
            let mut camera = StackCamera::default();
            let mut plot = Rect::NOTHING;
            let probabilities = vec![0.5; circuit.num_qubits];
            let output = ctx.run(RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    plot = Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                    plot.min.x += (plot.width() * 0.30).min(132.0);
                    draw_stack(
                        ui,
                        &circuit,
                        (layout, &layout.check_regions),
                        (13, Some(7)),
                        &mut camera,
                        false,
                        SiteReadout::Measured(&probabilities),
                    );
                });
            });
            let view = Projection::new(layout, circuit.steps.len(), &camera, plot);
            let square = |wire, step| {
                let pos = view.site(wire, step).0;
                output
                    .shapes
                    .iter()
                    .enumerate()
                    .find_map(|(i, s)| match &s.shape {
                        Shape::Rect(r) if r.rect.center().distance(pos) < 0.01 => Some((i, r)),
                        _ => None,
                    })
                    .expect("ancilla site")
            };
            // q7 participates in the Z checks at t9 and t12.
            let (far_index, far) = square(7, 9);
            let (near_index, near) = square(7, 12);
            assert!(contrast(far.fill) < contrast(near.fill));
            for wire in 10..=12 {
                let (index, site) = square(wire, 13);
                assert!(index > near_index && index > far_index);
                assert!(site.stroke.width > 0.0);
                assert!(contrast(site.stroke.color) > 2 * contrast(near.fill));
            }
        }
    }

    #[test]
    fn check_regions_follow_the_active_slice_through_orbit_and_stay_behind_sites() {
        let mut circuit = Circuit::new(4);
        circuit.steps.resize(3, vec![]);
        let layout = QubitLayout::grid(4);
        // Supply a region separately from the authored layout, just as for a detected check.
        let regions = [CheckRegion {
            basis: quantsim_core::circuit::CheckBasis::Y,
            wires: vec![0, 1, 2, 3],
            start: 1,
            end: 2,
        }];
        let ctx = egui::Context::default();
        let green = Color32::from_rgb(100, 213, 147).gamma_multiply(0.17);
        for (yaw, pitch) in [(0.0, 0.0), (45.0, 45.0), (-60.0, 75.0)] {
            let mut camera = StackCamera { yaw, pitch };
            for step in 0..=3 {
                let mut rect = Rect::NOTHING;
                let output = ctx.run(RawInput::default(), |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        rect =
                            Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                        draw_stack(
                            ui,
                            &circuit,
                            (&layout, &regions),
                            (step, None),
                            &mut camera,
                            false,
                            SiteReadout::Unavailable,
                        );
                    });
                });
                let mut faces =
                    output
                        .shapes
                        .iter()
                        .enumerate()
                        .filter_map(|(i, s)| match &s.shape {
                            Shape::Path(path) if path.fill == green => Some((i, path)),
                            _ => None,
                        });
                if !(1..=2).contains(&step) {
                    assert!(faces.next().is_none());
                    continue;
                }
                let (face_index, face) = faces.next().unwrap();
                assert!(
                    faces.next().is_none(),
                    "only the inspected layer gets a face"
                );

                let view = Projection::new(&layout, 3, &camera, rect);
                let centers = [0, 1, 2, 3].map(|wire| view.site(wire, step).0);
                let bounds = Rect::from_points(&face.points);
                let expected = Rect::from_points(&centers).expand(10.0);
                assert!(bounds.min.distance(expected.min) < 0.01);
                assert!(bounds.max.distance(expected.max) < 0.01);
                let later = &output.shapes[face_index + 1..];
                assert!(later.iter().any(|s| matches!(&s.shape,
                    Shape::Text(t) if t.galley.job.text == "Y" && bounds.expand(16.0).contains(t.pos))));
                for p in centers {
                    assert!(later.iter().any(|s| matches!(&s.shape,
                        Shape::Circle(c) if c.center == p && c.radius == 5.5)));
                }
            }
        }
    }

    #[test]
    fn probability_colors_only_the_active_layer_and_preserves_gate_rings() {
        let mut circuit = Circuit::new(3);
        circuit.steps = vec![vec![Operation::new(Gate::H, vec![1], vec![])], vec![]];
        let layout = QubitLayout::line(3);
        let ctx = egui::Context::default();
        let active = 1;
        let mut rect = Rect::NOTHING;
        let mut camera = StackCamera::default();
        let probabilities = [1.0, 0.5, 0.0];
        let mut render = |readout| {
            ctx.run(RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    rect = Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                    draw_stack(
                        ui,
                        &circuit,
                        (&layout, &layout.check_regions),
                        (active, None),
                        &mut camera,
                        false,
                        readout,
                    );
                });
            })
        };
        let plain = render(SiteReadout::Unavailable);
        let colored = render(SiteReadout::Measured(&probabilities));
        let view = Projection::new(&layout, 2, &camera, rect);
        let glyph = |shapes: &[egui::epaint::ClippedShape], pos| {
            shapes
                .iter()
                .find_map(|c| match &c.shape {
                    Shape::Circle(site) if site.center == pos => Some((site.fill, site.stroke)),
                    _ => None,
                })
                .expect("wire glyph")
        };
        for (wire, probability) in probabilities.into_iter().enumerate() {
            let (fill, stroke) = glyph(&colored.shapes, view.site(wire, active).0);
            assert_eq!(fill, probability_color(probability, true));
            if wire == 1 {
                assert_eq!(stroke.color, Color32::from_rgb(255, 198, 100));
                assert!(stroke.width > 0.0);
            }
            for step in [0, 2] {
                let position = view.site(wire, step).0;
                assert_eq!(
                    glyph(&plain.shapes, position),
                    glyph(&colored.shapes, position)
                );
            }
        }
    }

    #[test]
    fn zoom_pan_and_fit_keep_the_rendered_sites_clickable() {
        let ctx = egui::Context::default();
        let circuit = Circuit::new(3);
        let layout = QubitLayout::line(3);
        let mut camera = StackCamera::default();
        let mut canvas = Rect::NOTHING;
        let section_description = std::cell::Cell::new(false);
        let mut frame = |events| {
            let mut picked = None;
            let output = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1000.0, 600.0))),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        if section_description.get() {
                            ui.label("Read the interference");
                        }
                        canvas =
                            Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                        picked = draw_stack(
                            ui,
                            &circuit,
                            (&layout, &[]),
                            (0, Some(1)),
                            &mut camera,
                            false,
                            SiteReadout::Unavailable,
                        );
                    });
                },
            );
            (picked, output)
        };
        let button = |p, pressed| Event::PointerButton {
            pos: p,
            button: PointerButton::Primary,
            pressed,
            modifiers: Modifiers::NONE,
        };
        let click = |p| vec![Event::PointerMoved(p), button(p, true), button(p, false)];
        let label = |out: &egui::FullOutput, name: &str| {
            out.shapes
                .iter()
                .find_map(|s| match &s.shape {
                    Shape::Text(t) if t.galley.text() == name => {
                        Some(t.visual_bounding_rect().center())
                    }
                    _ => None,
                })
                .unwrap()
        };
        let sites = |out: &egui::FullOutput| {
            out.shapes
                .iter()
                .filter_map(|s| match &s.shape {
                    Shape::Circle(c) if c.radius == 5.5 => Some(c.center),
                    _ => None,
                })
                .collect::<Vec<_>>()
        };

        let (_, initial) = frame(vec![]);
        let before = sites(&initial);
        assert_eq!(before.len(), 3);
        frame(click(label(&initial, "+")));
        let (_, zoomed) = frame(vec![]);
        label(&zoomed, "150%");
        let after = sites(&zoomed);
        assert!((after[0].distance(after[1]) / before[0].distance(before[1]) - 1.5).abs() < 1e-4);
        let anchor = before[1];
        assert!(after[1].distance(anchor) < 0.1);
        frame(click(label(&zoomed, "Pan")));
        let delta = vec2(30.0, 16.0);
        frame(vec![Event::PointerMoved(anchor), button(anchor, true)]);
        frame(vec![Event::PointerMoved(anchor + delta)]);
        assert!(frame(vec![button(anchor + delta, false)]).0.is_none());
        let (_, panned) = frame(vec![]);
        assert!(sites(&panned)[1].distance(anchor + delta) < 0.1);
        assert_eq!(frame(click(anchor + delta)).0, Some((1, 0)));
        frame(click(label(&panned, "Fit")));
        assert_eq!(sites(&frame(vec![]).1), before);

        // Pinch and Ctrl-scroll zoom at the pointer instead of the selection.
        frame(vec![Event::PointerMoved(before[0]), Event::Zoom(2.0)]);
        let pinched = sites(&frame(vec![]).1);
        assert!(pinched[0].distance(before[0]) < 0.1);
        assert!(
            (pinched[0].distance(pinched[1]) / before[0].distance(before[1]) - 2.0).abs() < 1e-4
        );
        section_description.set(true);
        label(&frame(vec![]).1, "200%");
    }

    #[test]
    fn click_selects_wire_and_step_but_orbit_leaves_readout_alone() {
        let ctx = egui::Context::default();
        let mut camera = StackCamera::default();
        let mut circuit = Circuit::new(3);
        // Include a non-neighbor two-qubit operation and an out-of-bounds
        // operand, as can happen when a user shrinks an existing circuit.
        circuit.steps = vec![
            vec![],
            vec![Operation::new(Gate::CX, vec![2, 0], vec![])],
            vec![Operation::new(Gate::CX, vec![8, 1], vec![])],
        ];
        let layout = QubitLayout::line(3);
        let mut frame = |events: Vec<Event>| {
            let mut picked = None;
            let mut rect = Rect::NOTHING;
            let output = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(640.0, 480.0))),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        rect =
                            Rect::from_min_size(ui.next_widget_position(), canvas_size(ui, false));
                        picked = draw_stack(
                            ui,
                            &circuit,
                            (&layout, &layout.check_regions),
                            (2, Some(1)),
                            &mut camera,
                            false,
                            SiteReadout::Unavailable,
                        );
                    });
                },
            );
            (picked, rect, output)
        };
        let (_, rect, drawn) = frame(vec![]);
        let view = Projection::new(&layout, 3, &StackCamera::default(), rect);
        let endpoints = [view.site(2, 2).0, view.site(0, 2).0];
        assert!(drawn.shapes.iter().any(|c| matches!(c.shape, Shape::LineSegment{points,stroke} if stroke.width == 2.2 && (points == endpoints || points == [endpoints[1],endpoints[0]]))));
        let pos = view.site(2, 1).0;
        let button = |pos, pressed| Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Modifiers::NONE,
        };
        assert!(frame(vec![Event::PointerMoved(pos), button(pos, true)])
            .0
            .is_none());
        assert_eq!(frame(vec![button(pos, false)]).0, Some((2, 1)));

        let dest = pos + vec2(40.0, -16.0);
        assert!(frame(vec![button(pos, true)]).0.is_none());
        assert!(frame(vec![Event::PointerMoved(dest)]).0.is_none());
        assert!(frame(vec![button(dest, false)]).0.is_none());
        assert_ne!(camera.yaw, StackCamera::default().yaw);
        assert_ne!(camera.pitch, StackCamera::default().pitch);
    }
}
