use egui::{Color32, Rect};
use quantsim_core::core::gates::Gate;

/// Represents the entire drawable circuit canvas.
/// This structure is an intermediate representation, generated from the
/// core `Circuit` data, and is designed to be directly consumed by the
/// rendering logic.
pub struct CircuitGrid {
    /// The bounding box of the entire grid.
    pub rect: Rect,
    /// The bounding box of the grid cells, excluding labels.
    pub grid_rect: Rect,
    /// Intersection of the stationary wire-label column and timestep header.
    pub(crate) header_corner: Rect,
    /// The number of qubit rows in the grid.
    pub num_qubits: usize,
    /// Number of authored time steps, including steps hidden in a fold.
    pub num_steps: usize,
    columns: DisplayColumns,
    /// A flattened vector of all cells in the grid. The cells are stored
    /// in row-major order, but also contain their own `Rect` for flexible
    /// rendering. The interactive view retains only visible cells.
    pub cells: Vec<GridCell>,
}

impl CircuitGrid {
    pub(crate) fn qubit_cell_rect(&self, row: usize, col: usize) -> Option<Rect> {
        if row >= self.num_qubits || col >= self.num_steps {
            return None;
        }
        let display = self.columns.display_for(col);
        let (first, end) = self.columns.span(display);
        if end - first > 1 {
            return None;
        }
        let width = self.grid_rect.width() / self.columns.len as f32;
        let height = self.grid_rect.height() / (self.num_qubits as f32 + 1.0);
        let corner =
            self.grid_rect.min + egui::vec2(display as f32 * width, (row + 1) as f32 * height);
        Some(Rect::from_min_size(corner, egui::vec2(width, height)).shrink(2.0))
    }
}

/// Map authored steps to display columns without materializing every timestep.
struct DisplayColumns {
    len: usize,
    folds: Vec<DisplayFold>,
}

struct DisplayFold {
    first: usize,
    past_last: usize,
    display: usize,
}

impl DisplayColumns {
    fn new(steps: usize, ranges: &[(usize, usize)]) -> Self {
        let mut hidden = 0;
        let mut previous_end = 0;
        let mut folds = Vec::with_capacity(ranges.len());
        for &(start, end) in ranges {
            if start <= previous_end || start >= end || end > steps {
                continue;
            }
            folds.push(DisplayFold {
                first: start - 1,
                past_last: end,
                display: start - 1 - hidden,
            });
            previous_end = end;
            hidden += end - start;
        }
        Self {
            len: steps - hidden,
            folds,
        }
    }

    /// Zero-based authored column, or the boundary one past the circuit.
    fn display_for(&self, col: usize) -> usize {
        let count = self.folds.partition_point(|fold| fold.first <= col);
        match self.folds[..count].last() {
            None => col,
            Some(fold) if col < fold.past_last => fold.display,
            Some(fold) => fold.display + 1 + (col - fold.past_last),
        }
    }

    /// Half-open range of authored columns represented by this display column.
    fn span(&self, display: usize) -> (usize, usize) {
        let count = self.folds.partition_point(|fold| fold.display <= display);
        let first = match self.folds[..count].last() {
            None => display,
            Some(fold) if fold.display == display => return (fold.first, fold.past_last),
            Some(fold) => fold.past_last + (display - fold.display - 1),
        };
        (first, first + 1)
    }

    /// Fractional positions retain section boundaries and playback progress inside a fold.
    fn boundary(&self, step: usize) -> f32 {
        let display = self.display_for(step);
        if display == self.len {
            return display as f32;
        }
        let (first, end) = self.span(display);
        display as f32 + (step - first) as f32 / (end - first) as f32
    }
}

/// Represents a single cell on the circuit grid.
/// Each cell has a pre-calculated `Rect` for its position and size,
/// making the rendering loop simpler.
#[derive(Clone, Debug)]
pub enum GridCell {
    /// The area for a wire's index and role selector.
    QubitLabel { rect: Rect, row: usize },
    /// A named range above its gate columns.
    Section { rect: Rect, index: usize },
    /// Numbered column for inspecting the state after this step.
    Timestep { rect: Rect, step: usize },
    /// One column representing an inclusive, one-based range of authored steps.
    Folded {
        rect: Rect,
        start: usize,
        end: usize,
    },
    /// A quantum gate.
    Gate(GateCell),
    /// An empty cell, representing a point where a gate could be placed.
    Empty { rect: Rect, row: usize, col: usize },
}

impl GridCell {
    /// Widget position in the full grid, including cells outside the scroll viewport.
    pub(crate) fn widget_index(&self, sections: usize, qubits: usize, steps: usize) -> u64 {
        let (sections, qubits, steps) = (sections as u64, qubits as u64, steps as u64);
        match self {
            Self::Section { index, .. } => *index as u64,
            Self::QubitLabel { row, .. } => sections + *row as u64,
            Self::Timestep { step, .. } | Self::Folded { start: step, .. } => {
                sections + qubits + *step as u64 - 1
            }
            Self::Gate(GateCell { row, col, .. }) | Self::Empty { row, col, .. } => {
                sections + qubits + steps + *row as u64 * steps + *col as u64
            }
        }
    }
}

/// Represents a quantum gate on the circuit grid.
#[derive(Clone, Debug)]
pub struct GateCell {
    /// A unique identifier for the gate instance.
    pub id: Gate,
    /// Visible cell label, including this wire's role in a directional gate.
    pub label: String,
    /// The pre-calculated bounding box for the gate.
    pub rect: Rect,
    /// The color of the gate, used for visual distinction, especially
    /// for multi-qubit gates.
    pub color: Color32,
    /// Text color chosen for contrast against the gate fill.
    pub text_color: Color32,
    /// The qubits this gate acts on.
    pub qubits: Vec<usize>,
    /// The row of the gate
    pub row: usize,
    /// The column (time step) of the gate.
    pub col: usize,
    /// Index of the authored operation in this column, shared by all its wire cells.
    pub operation_index: usize,
    /// The full name of the gate.
    pub full_name: String,
    /// A description of the gate's function.
    pub description: String,
    /// The parameters of the gate.
    pub params: Vec<quantsim_core::core::types::Param>,
    pub instance_id: Option<usize>,
}
use quantsim_core::core::circuit::Circuit;

fn choose_gate_fill(ui: &egui::Ui, gate_group: Option<usize>) -> Color32 {
    let visuals = ui.visuals();
    if let Some(id) = gate_group {
        let palette_light = [
            Color32::from_rgb(236, 244, 255),
            Color32::from_rgb(238, 248, 242),
            Color32::from_rgb(255, 243, 232),
            Color32::from_rgb(244, 238, 255),
        ];
        let palette_dark = [
            Color32::from_rgb(58, 87, 128),
            Color32::from_rgb(46, 104, 76),
            Color32::from_rgb(133, 86, 43),
            Color32::from_rgb(88, 67, 130),
        ];
        if visuals.dark_mode {
            palette_dark[id % palette_dark.len()]
        } else {
            palette_light[id % palette_light.len()]
        }
    } else if visuals.dark_mode {
        Color32::from_rgb(72, 78, 92)
    } else {
        Color32::from_rgb(242, 245, 249)
    }
}

fn choose_text_color(fill: Color32) -> Color32 {
    let luminance = 0.2126 * (fill.r() as f32 / 255.0)
        + 0.7152 * (fill.g() as f32 / 255.0)
        + 0.0722 * (fill.b() as f32 / 255.0);
    if luminance > 0.55 {
        Color32::from_rgb(20, 24, 30)
    } else {
        Color32::from_rgb(245, 247, 250)
    }
}

/// Generates an intermediate representation of the circuit grid that can be
/// consumed by the rendering logic.
///
/// # Arguments
///
/// * `circuit` - The circuit to render.
/// * `ui` - The `egui` user interface.
/// * `num_timesteps` - The number of timesteps in the circuit.
/// * `current_timestep` - The currently selected timestep.
///
/// # Returns
///
/// A `CircuitGrid` struct that contains all the information needed to render
/// the circuit grid.
pub fn generate_circuit_grid(
    circuit: &Circuit,
    ui: &mut egui::Ui,
    num_timesteps: usize,
    current_timestep: usize,
) -> CircuitGrid {
    generate_grid_in_view(
        circuit,
        ui,
        num_timesteps,
        current_timestep,
        Rect::EVERYTHING,
    )
}

// Reserve the full scrollable canvas, but build widgets only for the visible rows and columns.
pub(crate) fn generate_grid_in_view(
    circuit: &Circuit,
    ui: &mut egui::Ui,
    num_timesteps: usize,
    current_timestep: usize,
    viewport: Rect,
) -> CircuitGrid {
    calculate_grid_layout_with_folds(circuit, ui, num_timesteps, current_timestep, viewport, &[])
}

pub(crate) fn calculate_grid_layout_with_folds(
    circuit: &Circuit,
    ui: &mut egui::Ui,
    num_timesteps: usize,
    current_timestep: usize,
    viewport: Rect,
    folds: &[(usize, usize)],
) -> CircuitGrid {
    let num_qubits = circuit.num_qubits;
    let num_steps = num_timesteps;
    let display_columns = DisplayColumns::new(num_steps, folds);

    let label_width = 108.0;
    let cell_width = ((ui.available_width() - label_width) / display_columns.len.max(1) as f32)
        .floor()
        .clamp(48.0, 60.0);
    let cell_height = 30.0;
    let section_height = if circuit.sections.is_empty() {
        0.0
    } else {
        26.0
    };
    let required_width = label_width + cell_width * display_columns.len as f32;
    let required_height = section_height + cell_height * (num_qubits as f32 + 1.0);

    let (response, _painter) = ui.allocate_painter(
        egui::Vec2::new(required_width, required_height),
        egui::Sense::hover(),
    );
    let canvas_rect = response.rect;

    let grid_rect = egui::Rect::from_min_max(
        canvas_rect.min + egui::vec2(label_width, section_height),
        canvas_rect.max,
    );
    let header_corner = Rect::from_min_size(
        canvas_rect.min.max(viewport.min),
        egui::vec2(label_width, section_height + cell_height),
    );
    let columns = visible_indices(
        header_corner.right(),
        viewport.right(),
        grid_rect.left(),
        cell_width,
        display_columns.len,
    );
    let rows = visible_indices(
        header_corner.bottom(),
        viewport.bottom(),
        grid_rect.top() + cell_height,
        cell_height,
        num_qubits,
    );

    let mut cells = Vec::new();
    for (index, section) in circuit.sections.iter().enumerate() {
        let rect = Rect::from_min_max(
            egui::pos2(
                grid_rect.left() + display_columns.boundary(section.start - 1) * cell_width,
                header_corner.top(),
            ),
            egui::pos2(
                grid_rect.left() + display_columns.boundary(section.end) * cell_width,
                header_corner.top() + section_height,
            ),
        );
        let rect = rect
            .intersect(viewport.with_min_x(header_corner.right()))
            .shrink(2.0);
        if rect.is_positive() {
            cells.push(GridCell::Section { rect, index });
        }
    }

    for row in rows.clone() {
        let label_pos = egui::pos2(
            header_corner.left(),
            grid_rect.top() + (row + 1) as f32 * cell_height,
        );
        let rect = Rect::from_min_size(label_pos, egui::vec2(label_width, cell_height));
        if viewport.intersects(rect) {
            cells.push(GridCell::QubitLabel {
                rect: rect.shrink(2.0),
                row,
            });
        }
    }

    let mut column_maps = Vec::new();
    for display in columns.clone() {
        let (col, end) = display_columns.span(display);
        let rect = Rect::from_min_size(
            egui::pos2(
                grid_rect.left() + display as f32 * cell_width,
                header_corner.top() + section_height,
            ),
            egui::vec2(cell_width, cell_height),
        );
        if end - col > 1 {
            cells.push(GridCell::Folded {
                rect: rect.shrink(2.0),
                start: col + 1,
                end,
            });
            let band = Rect::from_min_max(
                egui::pos2(rect.left(), header_corner.bottom()),
                egui::pos2(rect.right(), grid_rect.bottom()),
            );
            let clip = viewport
                .with_min_x(header_corner.right())
                .with_min_y(header_corner.bottom());
            ui.painter_at(clip).rect_filled(
                band,
                0.0,
                ui.visuals().selection.bg_fill.gamma_multiply(0.2),
            );
            continue;
        }
        if viewport.intersects(rect) {
            cells.push(GridCell::Timestep {
                rect: rect.shrink(2.0),
                step: col + 1,
            });
        }
        // Index the endpoints in view once per column. Parallel layers can have
        // thousands of operations even when only a few wires are on screen.
        let mut endpoints = vec![None; rows.len()];
        let mut multi_gate_counter = 0;
        for (index, op) in circuit.steps[col].iter().enumerate() {
            let group = (op.qubits.len() > 1).then(|| {
                let group = multi_gate_counter;
                multi_gate_counter += 1;
                group
            });
            for &qubit in &op.qubits {
                let row = qubit as usize;
                if rows.contains(&row) {
                    endpoints[row - rows.start].get_or_insert((index, group));
                }
            }
        }
        column_maps.push((display, col, endpoints, multi_gate_counter));
    }

    for row in rows.clone() {
        for &(display, col, ref endpoints, group_count) in &column_maps {
            let gate_rect = egui::Rect::from_min_size(
                grid_rect.min
                    + egui::vec2(display as f32 * cell_width, (row + 1) as f32 * cell_height),
                egui::vec2(cell_width, cell_height),
            )
            .shrink(2.0);

            if let Some((operation_index, gate_group)) = endpoints[row - rows.start] {
                let op = &circuit.steps[col][operation_index];
                let color = choose_gate_fill(ui, gate_group);
                let text_color = choose_text_color(color);
                let (full_name, mut description) =
                    if let Some(meta) = circuit.registry.get_meta(&op.id) {
                        (meta.label.clone(), meta.description.clone())
                    } else {
                        (op.id.to_string(), "Unknown gate".to_string())
                    };
                let mut label = if let Some((_, target, action)) = op.controlled_action() {
                    if row as u32 == target {
                        description.push_str(&format!("\nTarget wire q{row}"));
                        match action {
                            Gate::XPow => "X^t tgt".to_owned(),
                            Gate::YPow => "Y^t tgt".to_owned(),
                            _ => format!("{action} tgt"),
                        }
                    } else {
                        description.push_str(&format!("\nControl wire q{row}"));
                        "Ctrl".to_owned()
                    }
                } else if let Some(evolution) = &op.evolution {
                    let role = if op.qubits.first() == Some(&(row as u32)) {
                        "Clock control"
                    } else {
                        "Occupation wire"
                    };
                    description = format!("{role} q{row}. Select this block to expand its next gates in the grid.");
                    if let Some(gates) = evolution.primitive_gates() {
                        description.push_str(&format!(" {gates} primitive gates remain."));
                    }
                    "More…".into()
                } else if op.id == Gate::Custom && op.name.as_deref() == Some(quantsim_core::circuits::reversible::BLOCK_NAME) {
                    "f(x)".into()
                } else if op.id == Gate::Custom {
                    // A short authored symbol (e.g. ×16) identifies a custom block
                    // without decoding its matrix in every visible grid cell.
                    op.name
                        .as_deref()
                        .and_then(|name| name.split_whitespace().next())
                        .filter(|word| {
                            word.strip_prefix('×').is_some_and(|n| {
                                !n.is_empty()
                                    && n.len() <= 5
                                    && n.bytes().all(|b| b.is_ascii_digit())
                            })
                        })
                        .unwrap_or("Custom")
                        .to_owned()
                } else {
                    op.id.to_string()
                };
                if let Some(group) = gate_group.filter(|_| group_count > 1 && op.evolution.is_none()) {
                    label.push_str(&format!("·{}", group + 1));
                }
                cells.push(GridCell::Gate(GateCell {
                    id: op.id.clone(),
                    label,
                    rect: gate_rect,
                    color,
                    text_color,
                    qubits: op.qubits.iter().map(|&q| q as usize).collect(),
                    row,
                    col,
                    operation_index,
                    full_name: match &op.name {
                        Some(name) => format!("{name} ({full_name})"),
                        None => full_name,
                    },
                    description,
                    params: op.params.to_vec(),
                    instance_id: gate_group,
                }));
            } else {
                cells.push(GridCell::Empty {
                    rect: gate_rect,
                    row,
                    col,
                });
            }
        }
    }

    let painter = ui.painter_at(
        viewport
            .with_min_x(header_corner.right())
            .with_min_y(header_corner.top() + section_height),
    );

    // Draw lines for qubit lanes
    for row in rows.start..=rows.end.saturating_add(1).min(num_qubits) {
        let y = grid_rect.min.y + row as f32 * cell_height;
        let start_pos = egui::pos2(grid_rect.min.x, y);
        let end_pos = egui::pos2(grid_rect.max.x, y);
        painter.line_segment(
            [start_pos, end_pos],
            ui.style().visuals.widgets.noninteractive.bg_stroke,
        );
    }

    // Draw lines for time steps
    for col in columns.start..=columns.end {
        let x = grid_rect.min.x + col as f32 * cell_width;
        let start_pos = egui::pos2(x, grid_rect.min.y);
        let end_pos = egui::pos2(x, grid_rect.max.y);
        painter.line_segment(
            [start_pos, end_pos],
            ui.style().visuals.widgets.noninteractive.bg_stroke,
        );
    }
    // Gray out the area of the circuit that is not part of the current step
    if current_timestep < num_steps {
        let gray_out_rect = egui::Rect::from_min_max(
            egui::pos2(
                grid_rect.min.x + display_columns.boundary(current_timestep) * cell_width,
                grid_rect.min.y,
            ),
            egui::pos2(grid_rect.max.x, grid_rect.max.y),
        );
        painter.rect_filled(
            gray_out_rect,
            0.0,
            Color32::from_rgba_unmultiplied(128, 128, 128, 128),
        );
    }
    CircuitGrid {
        rect: canvas_rect,
        header_corner,
        grid_rect,
        num_qubits,
        num_steps,
        columns: display_columns,
        cells,
    }
}

fn visible_indices(
    min: f32,
    max: f32,
    origin: f32,
    size: f32,
    count: usize,
) -> std::ops::Range<usize> {
    let start = ((min - origin) / size).floor() as usize;
    let end = ((max - origin) / size).ceil() as usize;
    start.min(count)..end.min(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use quantsim_core::core::types::Operation;

    #[test]
    fn crossing_gate_endpoints_share_the_authored_operation_index() {
        let mut circuit = Circuit::new(4);
        circuit.steps = vec![vec![
            Operation::new(Gate::H, vec![2], vec![]),
            Operation::new(Gate::CX, vec![0, 1], vec![]),
        ]];
        let _ = egui::Context::default().run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let grid = generate_circuit_grid(&circuit, ui, 1, 1);
                let indices: Vec<_> = grid
                    .cells
                    .iter()
                    .filter_map(|cell| match cell {
                        GridCell::Gate(gate) => Some((gate.row, gate.operation_index)),
                        _ => None,
                    })
                    .collect();
                assert_eq!(indices, [(0, 1), (1, 1), (2, 0)]);
            });
        });
    }

    #[test]
    fn folded_grid_projects_real_steps_and_has_no_hidden_edit_targets() {
        use quantsim_core::circuit::CircuitSection;
        let mut circuit = Circuit::new(2);
        circuit.steps.resize_with(10, Vec::new);
        for col in [1, 4, 5] {
            circuit.steps[col].push(Operation::new(Gate::X, vec![1], vec![]));
        }
        // This fold crosses a section boundary. Both headers must keep independent hit boxes.
        for (start, end) in [(1, 3), (4, 10)] {
            circuit.sections.push(CircuitSection {
                automatic: false,
                start,
                end,
                label: format!("Steps {start}–{end}"),
                description: String::new(),
            });
        }
        let _ = egui::Context::default().run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let grid = calculate_grid_layout_with_folds(
                    &circuit,
                    ui,
                    10,
                    3,
                    Rect::EVERYTHING,
                    &[(2, 5), (7, 9)],
                );
                assert_eq!(grid.columns.len, 5);
                assert_eq!(grid.num_steps, 10);
                assert_eq!(grid.columns.boundary(3), 1.5);
                let mut headers = Vec::new();
                let mut sections = Vec::new();
                let mut last_id = None;
                for cell in &grid.cells {
                    let id = cell.widget_index(2, 2, 10);
                    assert!(last_id.is_none_or(|last| id > last));
                    last_id = Some(id);
                    match cell {
                        GridCell::Section { rect, .. } => sections.push(*rect),
                        GridCell::Folded { start, end, .. } => headers.push((*start, *end)),
                        GridCell::Timestep { step, .. } => headers.push((*step, *step)),
                        GridCell::Empty { row, col, rect } => {
                            assert!(matches!(*col, 0 | 5 | 9));
                            assert_eq!(grid.qubit_cell_rect(*row, *col), Some(*rect));
                        }
                        GridCell::Gate(gate) => {
                            assert_eq!((gate.row, gate.col), (1, 5));
                            assert_eq!(grid.qubit_cell_rect(1, 5), Some(gate.rect));
                        }
                        _ => {}
                    }
                }
                assert_eq!(headers, [(1, 1), (2, 5), (6, 6), (7, 9), (10, 10)]);
                assert_eq!(sections.len(), 2);
                assert!(sections[0].right() < sections[1].left());
                for col in [1, 2, 3, 4, 6, 7, 8] {
                    assert!(grid.qubit_cell_rect(0, col).is_none());
                }
            });
        });
    }

    #[test]
    fn virtual_cells_keep_distinct_ids_beyond_four_billion_positions() {
        let index = |row, col| {
            GridCell::Empty {
                rect: Rect::NOTHING,
                row,
                col,
            }
            .widget_index(0, 5_000_000, 1000)
        };
        assert_eq!(index(4_999_998, 999), 5_004_999_999);
        assert_eq!(index(4_999_999, 0), 5_005_000_000);
    }

    #[test]
    fn scrolling_past_a_long_fold_keeps_the_last_gate_at_its_original_address() {
        let mut circuit = Circuit::new(128);
        circuit.steps.resize_with(1000, Vec::new);
        circuit.steps[999].push(Operation::new(Gate::Z, vec![127], vec![]));
        let input = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(800., 600.),
            )),
            ..Default::default()
        };
        let output = egui::Context::default().run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let origin = ui.next_widget_position();
                // 21 visual columns. Scroll right and down to the last one.
                let viewport = Rect::from_min_max(
                    origin + egui::vec2(20. * 48., 127. * 30.),
                    origin + egui::vec2(108. + 21. * 48., 129. * 30.),
                );
                let grid = calculate_grid_layout_with_folds(
                    &circuit,
                    ui,
                    1000,
                    1000,
                    viewport,
                    &[(2, 981)],
                );
                assert_eq!(grid.cells.len(), 3);
                assert!(matches!(
                    grid.cells[1],
                    GridCell::Timestep { step: 1000, .. }
                ));
                let GridCell::Gate(gate) = &grid.cells[2] else {
                    panic!("last gate missing");
                };
                assert_eq!((gate.row, gate.col), (127, 999));
                assert_eq!(grid.qubit_cell_rect(127, 999), Some(gate.rect));
                assert!(grid.qubit_cell_rect(0, 980).is_none());
            });
        });
        assert!(output.shapes.len() < 20);
    }

    #[test]
    fn scrolled_view_builds_only_visible_cells_with_original_coordinates() {
        let mut circuit = Circuit::new(1024);
        circuit.steps.resize_with(4096, Vec::new);
        circuit.steps[4095] = (0..1024).step_by(2)
            .map(|q| Operation::new(Gate::CX, vec![q, q + 1], vec![]))
            .collect();
        let ctx = egui::Context::default();
        let input = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(800.0, 600.0),
            )),
            ..Default::default()
        };
        let output = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let origin = ui.next_widget_position();
                let viewport = Rect::from_min_max(
                    origin + egui::vec2(4093.0 * 48.0, 1021.0 * 30.0),
                    origin + egui::vec2(108.0 + 4096.0 * 48.0, 1025.0 * 30.0),
                );
                let grid = generate_grid_in_view(&circuit, ui, 4096, 4096, viewport);
                assert_eq!(
                    grid.grid_rect.size(),
                    egui::vec2(4096.0 * 48.0, 1025.0 * 30.0)
                );
                assert_eq!(grid.cells.len(), 15);
                let Some(GridCell::Gate(gate)) = grid.cells.last() else {
                    panic!("Missing final gate");
                };
                assert_eq!((gate.row, gate.col, &gate.id), (1023, 4095, &Gate::CX));
                assert_eq!(gate.operation_index, 511);
                assert_eq!(gate.label, "X tgt·512");
                assert_eq!(grid.qubit_cell_rect(1023, 4095), Some(gate.rect));
            });
        });
        assert!(output.shapes.len() < 50, "only paint visible grid lines");
    }
}
