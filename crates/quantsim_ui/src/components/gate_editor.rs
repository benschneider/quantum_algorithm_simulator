use crate::messages::Message;
use crate::state::AppState;
use egui::{DragValue, Frame, RichText, ScrollArea, Stroke};
use nalgebra::{Complex, Matrix2};
use std::borrow::Cow;
use quantsim_core::core::formatters::format_matrix;
use quantsim_core::core::gates::Gate;
use quantsim_core::core::types::{GateMatrix, Operation, Param};

fn gate_semantics_text(gate: &Gate) -> &'static str {
    match gate {
        Gate::H => "Hadamard gate.\n\nMatrix in basis |0>, |1>:\n    (1/sqrt(2)) * [[1, 1], [1, -1]]\n\nAction:\n- |0> -> (|0> + |1>) / sqrt(2)\n- |1> -> (|0> - |1>) / sqrt(2)\n\nConvention:\n- Single-qubit basis ordering is big-endian: |0>, |1>.",
        Gate::X => "Pauli-X gate.\n\nMatrix in basis |0>, |1>:\n    [[0, 1], [1, 0]]\n\nAction:\n- |0> -> |1>\n- |1> -> |0>",
        Gate::Y => "Pauli-Y gate.\n\nMatrix in basis |0>, |1>:\n    [[0, -i], [i, 0]]\n\nAction:\n- |0> -> i|1>\n- |1> -> -i|0>\n\nConvention:\n- Relative phase matters; probabilities alone do not fully describe the result.",
        Gate::Z => "Pauli-Z gate.\n\nMatrix in basis |0>, |1>:\n    [[1, 0], [0, -1]]\n\nAction:\n- |0> -> |0>\n- |1> -> -|1>",
        Gate::SqrtX => "Square-root X gate.\n\nA principal square root of X such that (SqrtX)^2 = X up to numerical tolerance.\n\nConvention:\n- Acts on the big-endian single-qubit basis |0>, |1>.",
        Gate::SqrtY => "Square-root Y gate.\n\nA principal square root of Y such that (SqrtY)^2 = Y up to numerical tolerance.\n\nConvention:\n- Acts on the big-endian single-qubit basis |0>, |1>.",
        Gate::SqrtZ => "Square-root Z gate (the S gate).\n\nMatrix in basis |0>, |1>:\n    [[1, 0], [0, i]]\n\nAction:\n- |0> -> |0>\n- |1> -> i|1>",
        Gate::Rx => "Rotation about the X axis.\n\nParameter:\n- theta in radians\n\nMatrix:\n    Rx(theta) = cos(theta/2) I - i sin(theta/2) X\n\nAction examples:\n- Rx(pi) |0> = -i|1>\n- Rx(pi/2) |0> = (|0> - i|1>) / sqrt(2)\n\nConvention:\n- Matches the standard physics convention.\n- Single-qubit basis ordering is |0>, |1>.",
        Gate::Ry => "Rotation about the Y axis.\n\nParameter:\n- theta in radians\n\nMatrix:\n    Ry(theta) = cos(theta/2) I - i sin(theta/2) Y\n\nAction examples:\n- Ry(pi) |0> = |1>\n- Ry(pi/2) |0> = (|0> + |1>) / sqrt(2)\n\nConvention:\n- Matches the standard physics convention.\n- Single-qubit basis ordering is |0>, |1>.",
        Gate::Rz => "Rotation about the Z axis.\n\nParameter:\n- theta in radians\n\nMatrix:\n    Rz(theta) = diag(exp(-i theta/2), exp(+i theta/2))\n\nAction:\n- |0> -> exp(-i theta/2) |0>\n- |1> -> exp(+i theta/2) |1>\n\nConvention:\n- Matches the standard physics convention.\n- Single-qubit basis ordering is |0>, |1>.",
        Gate::CX => "Controlled-X gate (CNOT).\n\nMatrix in big-endian computational basis |00>, |01>, |10>, |11>:\n    [[1, 0, 0, 0],\n     [0, 1, 0, 0],\n     [0, 0, 0, 1],\n     [0, 0, 1, 0]]\n\nAction:\n- |00> -> |00>\n- |01> -> |01>\n- |10> -> |11>\n- |11> -> |10>\n\nConvention:\n- Qubit list is interpreted as [control, target].\n- Basis ordering shown here is big-endian.",
        Gate::CY => "Controlled-Y gate.\n\nMatrix in big-endian computational basis |00>, |01>, |10>, |11>:\n    block-diag(I, Y)\n\nAction:\n- Leaves |00>, |01> unchanged.\n- Applies Y to the target when the control is |1>.\n\nConvention:\n- Qubit list is interpreted as [control, target].\n- Basis ordering shown here is big-endian.",
        Gate::CZ => "Controlled-Z gate.\n\nMatrix in big-endian computational basis |00>, |01>, |10>, |11>:\n    diag(1, 1, 1, -1)\n\nAction:\n- |00> -> |00>\n- |01> -> |01>\n- |10> -> |10>\n- |11> -> -|11>\n\nConvention:\n- First qubit is the control / most significant qubit.\n- Basis ordering is big-endian.",
        Gate::SWAP => "SWAP gate.\n\nMatrix in big-endian computational basis |00>, |01>, |10>, |11>:\n    [[1, 0, 0, 0],\n     [0, 0, 1, 0],\n     [0, 1, 0, 0],\n     [0, 0, 0, 1]]\n\nAction:\n- |01> <-> |10>\n- |00> and |11> are unchanged.",
        Gate::FSim => "The exchange angle mixes |01> and |10>. The phase angle multiplies |11> by exp(-i phi). Both angles are in radians.",
        Gate::PhasedXPow => "The first half-turn exponent sets the axis in the XY plane. The second turns the qubit about that axis, with the Cirq XPow global phase.",
        Gate::SYC => "Ideal Sycamore two-qubit gate, fSim(π/2, π/6). It exchanges |01⟩ and |10⟩ with a phase of −i, multiplies |11⟩ by exp(−iπ/6), and leaves |00⟩ unchanged.",
        Gate::MOVE => "Logical MOVE gate.\n\nAction:\n- |00> -> |00>\n- |01> -> -i|10>\n- |10> -> -i|01>\n- |11> -> |11>\n\nConvention:\n- This is an idealized logical state-transfer abstraction with a -i transfer phase.\n- It is not a calibrated physical Jaynes-Cummings MOVE pulse.\n- Basis ordering is big-endian: |00>, |01>, |10>, |11>.",
        Gate::CCNOT => "Toffoli gate (CCNOT).\n\nAction:\n- Flips the target qubit iff both control qubits are |1>.\n\nConvention:\n- Qubit list is interpreted as [control1, control2, target].",
        Gate::CCZ => "Controlled-controlled-Z gate.\n\nAction:\n- Applies a phase of -1 only to |111>.\n\nConvention:\n- Qubit list is interpreted as [control1, control2, target-like ordering].\n- In big-endian basis, only the |111> amplitude changes sign.",
        Gate::CRz => "Controlled phase gate used by this simulator.\n\nParameter:\n- theta in radians\n\nMatrix in big-endian computational basis |00>, |01>, |10>, |11>:\n    diag(1, 1, 1, exp(i theta))\n\nAction:\n- Only the |11> amplitude acquires phase exp(i theta).\n\nConvention:\n- This is a controlled phase form, not the block-diagonal controlled-Rz(theta) matrix.",
        Gate::XPow => "Cirq-style XPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nDefinition:\n- XPow(t) = exp(i pi t / 2) Rx(pi t)\n\nConvention:\n- Matches Cirq up to global phase when compared to Rx(pi t).",
        Gate::YPow => "Cirq-style YPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nDefinition:\n- YPow(t) = exp(i pi t / 2) Ry(pi t)\n\nConvention:\n- Matches Cirq up to global phase when compared to Ry(pi t).",
        Gate::ZPow => "Cirq-style ZPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nMatrix:\n    ZPow(t) = diag(1, exp(i pi t))\n\nConvention:\n- Matches Cirq exactly in the big-endian single-qubit basis.",
        Gate::CXPow => "Cirq-style controlled XPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nDefinition:\n- Controlled block is XPow(t)\n- CXPow(1) = CX\n\nConvention:\n- Matches the intended full-gate exponent semantics.\n- Any comparison to Rx-based forms may differ only by global phase.",
        Gate::CYPow => "Cirq-style controlled YPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nDefinition:\n- Controlled block is YPow(t)\n- CYPow(1) = CY\n\nConvention:\n- Any comparison to Ry-based forms may differ only by global phase.",
        Gate::CZPow => "Cirq-style controlled ZPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nMatrix in big-endian basis:\n    diag(1, 1, 1, exp(i pi t))\n\nAction:\n- Only the |11> amplitude acquires phase exp(i pi t)\n- CZPow(1) = CZ",
        Gate::CCZPow => "Cirq-style controlled-controlled ZPow exponent gate.\n\nParameter:\n- t, an exponent, not a physical angle\n\nAction:\n- Only the |111> amplitude acquires phase exp(i pi t).",
        Gate::Custom => "Custom user-defined gate.\n\nConvention:\n- The preview shows row and column indices in big-endian basis order.\n- The matrix should be unitary for physical simulation results.",
    }
}

fn placed_gate_action(op: &Operation) -> Option<String> {
    if op.matrix.is_some() { return None; }
    let phase = |t: f32| if t != 0.0 && t.abs() < 1e-4 { format!("{t:e}") } else { t.to_string() };
    match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
        (Gate::X, [q], []) => Some(format!("Flips q{q} between 0 and 1.")),
        (Gate::H, [q], []) => Some(format!("Changes basis on q{q}. It maps |0⟩ to |+⟩ and |1⟩ to |−⟩.")),
        (Gate::CX, [c, t], []) => Some(format!("Flips q{t} on the branch where q{c} is 1.")),
        (Gate::ZPow, [q], [Param::Scalar(t)]) => Some(format!("Adds a phase of {} × π radians to the branch where q{q} is 1.", phase(*t))),
        (Gate::CZPow, [a, b], [Param::Scalar(t)]) => Some(format!("Adds a phase of {} × π radians to the branch where q{a} and q{b} are both 1.", phase(*t))),
        (Gate::SWAP, [a, b], []) => Some(format!("Exchanges the states of q{a} and q{b}.")),
        _ => None,
    }
}

fn parametric_gate_editor(ui: &mut egui::Ui, op: &Operation, labels: &[&str], messages: &mut Vec<Message>) {
    let degrees = matches!(op.id, Gate::Rx | Gate::Ry | Gate::Rz | Gate::CRz);
    for (index, &label) in labels.iter().enumerate() {
        let &Param::Scalar(value) = op.params.get(index).unwrap_or(&Param::Scalar(0.0));
        let (label, mut displayed, speed) = if degrees {
            ("Angle (degrees)", value.to_degrees(), 1.0)
        } else {
            (label, value, 0.01)
        };
        ui.label(label);
        let tiny = displayed != 0.0 && displayed.abs() < 1e-4;
        let speed = if tiny { f64::from(displayed.abs()) / 100.0 } else { speed };
        let mut control = DragValue::new(&mut displayed).speed(speed);
        if tiny {
            control = control.min_decimals((-speed.log10()).ceil() as usize)
                .custom_formatter(|n, _| format!("{:e}", n as f32));
        }
        if ui.add(control).changed() {
            let value = if degrees { displayed.to_radians() } else { displayed };
            messages.push(Message::UpdateGateParameter(index, f64::from(value)));
        }
    }
}

fn render_semantics_panel(ui: &mut egui::Ui, gate: &Gate) {
    Frame::group(ui.style())
        .fill(ui.visuals().faint_bg_color)
        .stroke(Stroke::new(1.0_f32, ui.visuals().widgets.noninteractive.bg_stroke.color))
        .inner_margin(10.0)
        .show(ui, |ui| {
            ui.label(RichText::new("Gate Semantics").strong());
            ui.add_space(6.0);

            for section in gate_semantics_text(gate).split("\n\n") {
                let trimmed = section.trim();
                if trimmed.is_empty() {
                    continue;
                }

                if let Some((title, body)) = trimmed.split_once(":\n") {
                    if title.starts_with("Matrix") {
                        continue;
                    }
                    ui.label(RichText::new(title).strong());
                    for line in body.lines() {
                        let line = line.trim();
                        if line.is_empty() {
                            continue;
                        }
                        if let Some(item) = line.strip_prefix("- ") {
                            ui.horizontal_wrapped(|ui| {
                                ui.label(RichText::new("•").strong());
                                ui.label(item);
                            });
                        } else {
                            ui.label(line);
                        }
                    }
                } else {
                    ui.label(trimmed);
                }
                ui.add_space(8.0);
            }
        });
}

fn render_matrix_panel(ui: &mut egui::Ui, matrix: &GateMatrix) {
    Frame::group(ui.style())
        .fill(ui.visuals().extreme_bg_color)
        .stroke(Stroke::new(1.0_f32, ui.visuals().widgets.noninteractive.bg_stroke.color))
        .inner_margin(10.0)
        .show(ui, |ui| {
            ui.label(RichText::new("Gate Matrix").strong());
            ui.small("Big-endian basis ordering");
            ui.add_space(6.0);
            match matrix {
                GateMatrix::BigEndian(_) => {
                    ui.monospace(format_matrix(&matrix.to_sparse_matrix()));
                }
                GateMatrix::LittleEndian(csr) => {
                    let n = csr.nrows();
                    if n != csr.ncols() || !n.is_power_of_two() {
                        ui.label("Gate dimensions must be square and a power of two.");
                        return;
                    }
                    ui.small(format!("{n} × {n}, {} stored coefficients", csr.nnz()));
                    let height = ui.text_style_height(&egui::TextStyle::Monospace);
                    ScrollArea::vertical().id_salt("sparse_coefficients").max_height(240.0)
                        .show_rows(ui, height, csr.nnz(), |ui, entries| {
                            for i in entries {
                                let row = csr.row_offsets().partition_point(|&offset| offset <= i) - 1;
                                let r = big_endian_index(row, n);
                                let c = big_endian_index(csr.col_indices()[i], n);
                                ui.monospace(format!("({r}, {c})  {}", csr.values()[i]));
                            }
                        });
                }
            }
        });
}

// CSR indices use engine wire order. Express them in the authored gate basis.
fn big_endian_index(index: usize, dimension: usize) -> usize {
    index.reverse_bits().checked_shr(usize::BITS - dimension.ilog2()).unwrap_or(0)
}

fn ideal_zero_density() -> Matrix2<Complex<f64>> {
    Matrix2::new(
        Complex::new(1.0, 0.0),
        Complex::new(0.0, 0.0),
        Complex::new(0.0, 0.0),
        Complex::new(0.0, 0.0),
    )
}

fn plus_density() -> Matrix2<Complex<f64>> {
    let half = Complex::new(0.5, 0.0);
    Matrix2::new(half, half, half, half)
}

fn reference_preview_state(gate: &Gate) -> (&'static str, Matrix2<Complex<f64>>) {
    match gate {
        Gate::Z
        | Gate::SqrtZ
        | Gate::Rz
        | Gate::CRz
        | Gate::ZPow
        | Gate::CZPow
        | Gate::CCZPow => ("|+>", plus_density()),
        _ => ("|0>", ideal_zero_density()),
    }
}

/// Renders the gate editor panel, which displays information about the
/// selected gate and allows the user to edit its parameters.
///
/// # Arguments
///
/// * `state` - The application state.
/// * `ui` - The `egui` user interface.
/// * `messages` - A vector of messages to be sent to the application.
pub fn gate_editor_panel(state: &mut AppState, ui: &mut egui::Ui, messages: &mut Vec<Message>) {
    #[cfg(not(target_arch = "wasm32"))]
    crate::state::molecular_history::with_display_page(state, |state| draw_gate_editor_panel(state, ui, messages));
    #[cfg(target_arch = "wasm32")]
    draw_gate_editor_panel(state, ui, messages);
}

fn draw_gate_editor_panel(state: &mut AppState, ui: &mut egui::Ui, messages: &mut Vec<Message>) {
    let mut op = None;
    let mut expanded_gate = false;

    if let Some((row, col)) = state.ui_state.selected_gate_for_editing {
        expanded_gate = super::reversible_inspector::show_expanded(ui, state, row, col, messages);

        if let Some(index) = state
            .circuit_state
            .circuit
            .steps
            .get(col)
            .and_then(|ops| ops.iter().position(|op| op.qubits.contains(&(row as u32))))
        {
            let gate = &state.circuit_state.circuit.steps[col][index];
            if let Some(evolution) = &gate.evolution {
                ui.heading(gate.name.as_deref().unwrap_or("Controlled evolution"));
                ui.label("This part of the energy calculation applies orbital interactions while the phase-clock control is 1. Expand it to inspect the individual rotations and CNOTs.");
                if let Some((control, occupations)) = gate.qubits.split_first() {
                    ui.label(format!("Clock control q{control} · {} occupation wires", occupations.len()));
                }
                if evolution.skip_primitives > 0 {
                    ui.label(format!("First {} primitive gates already expanded", evolution.skip_primitives));
                }
                if let Some(count) = evolution.primitive_gates() {
                    ui.label(format!("{count} primitive gates remaining"));
                }
                let pending = state.molecular_expansion_pending();
                ui.horizontal(|ui| {
                    let label = if pending { "Expanding gates…" } else { "Expand next gates" };
                    if ui.add_enabled(!pending, egui::Button::new(label)).clicked() {
                        messages.push(Message::ExpandMolecularEvolution { row, column: col });
                    }
                    if pending && ui.small_button("Cancel").clicked() {
                        messages.push(Message::CancelMolecularExpansion);
                    }
                });
                ui.label(&evolution.descriptor).on_hover_text(&evolution.descriptor_sha256);
                return;
            }
            if super::reversible_inspector::show_block(ui, state, row, col, gate, messages) {
                return;
            }
            if !expanded_gate && matches!(gate.id, Gate::Custom | Gate::CX | Gate::CCNOT)
                && super::modular_inspector::show(ui, state, row, col, messages)
            {
                if let Some(matrix) = state.circuit_state.circuit.steps[col][index].matrix.as_deref()
                {
                    ui.collapsing("Matrix coefficients", |ui| render_matrix_panel(ui, matrix));
                    return;
                }
                expanded_gate = true;
            }
            op = Some(Cow::Borrowed(
                &state.circuit_state.circuit.steps[col][index],
            ));
        }
    } else if let Some(gate_id) = state.ui_state.palette_gate_for_editing.clone() {
        let gate_meta = state.circuit_state.circuit.registry.get_meta(&gate_id);
        if let Some(gate_meta) = gate_meta {
            let params = vec![0.0; gate_meta.parameter_labels().len()];
            let mut preview = Operation::new_for_editing(gate_id.clone(), params, gate_meta.arity);
            if gate_id == Gate::Custom {
                preview.matrix = Some(Box::new(GateMatrix::BigEndian(
                    state.circuit_state.palette_custom_matrix.clone(),
                )));
            }
            op = Some(Cow::Owned(preview));
        }
    }

    if let Some(op) = op {
        let gate_meta = state
            .circuit_state
            .circuit
            .registry
            .get_meta(&op.id)
            .cloned();
        if let Some(gate_meta) = gate_meta {
            let mut draw_gate = |ui: &mut egui::Ui| {
                ui.heading(gate_meta.id.to_string());
                let action = state.ui_state.selected_gate_for_editing.and_then(|_| placed_gate_action(&op));
                ui.label(action.as_deref().unwrap_or(&gate_meta.description));
                if let Some((_, col)) = state.ui_state.selected_gate_for_editing {
                    if state.circuit_state.recorded_page_visible() {
                        ui.small(format!("Recorded column {}", state.circuit_state.display_column_offset() + col + 1));
                    } else if let Some(section) = state.circuit_state.circuit.section_at(col + 1) {
                        ui.small(format!("Step {} · {}", state.circuit_state.display_column_offset() + col + 1, section.label));
                    }
                }
                ui.separator();
                let evaluated_matrix = op.matrix.as_deref().map(Cow::Borrowed).or_else(|| {
                    state.circuit_state.circuit.registry.eval(&op.id, &op.params, &op.qubits)
                        .map(Cow::Owned)
                });

                ui.columns(2, |columns| {
                    columns[0].vertical(|ui| {
                        if state.ui_state.selected_gate_for_editing.is_some() {
                            if let Some((controls, target, _)) = op.controlled_action() {
                                for wire in controls {
                                    ui.label(format!("Control  q{wire}"));
                                }
                                ui.label(format!("Target  q{target}"));
                                if controls.len() == 1 && !state.circuit_state.streamed_read_only() && ui.button("Swap control and target").clicked() {
                                    messages.push(Message::SwapControlAndTarget);
                                }
                            } else {
                                ui.label(RichText::new(format!("Applied to qubits: {:?}", op.qubits)).italics());
                            }
                            ui.add_space(6.0);
                        }

                        if gate_meta.is_parametric && op.matrix.is_none() {
                            Frame::group(ui.style())
                                .fill(ui.visuals().faint_bg_color)
                                .inner_margin(8.0)
                                .show(ui, |ui| {
                                    ui.label(RichText::new("Parameters").strong());
                                    ui.add_space(4.0);
                                    let placed = state.ui_state.selected_gate_for_editing.is_some() && !state.circuit_state.streamed_read_only();
                                    ui.add_enabled_ui(placed, |ui| {
                                        parametric_gate_editor(ui, &op, gate_meta.parameter_labels(), messages);
                                    });
                                });
                            ui.add_space(8.0);
                        }

                        if gate_meta.arity == quantsim_core::core::types::Arity::OneQ {
                            if let Some(single_qubit) = evaluated_matrix.as_deref().filter(|m| match m {
                                GateMatrix::BigEndian(m) => m.shape() == (2, 2),
                                GateMatrix::LittleEndian(m) => (m.nrows(), m.ncols()) == (2, 2),
                            }) {
                                let matrix_d = single_qubit.to_dmatrix();
                                let matrix = nalgebra::Matrix2::new(
                                    matrix_d[(0, 0)],
                                    matrix_d[(0, 1)],
                                    matrix_d[(1, 0)],
                                    matrix_d[(1, 1)],
                                );
                                let matrix_f64 =
                                    matrix.map(|c| nalgebra::Complex::new(c.re as f64, c.im as f64));
                                let (reference_label, reference_density) =
                                    reference_preview_state(&gate_meta.id);
                                ui.label(RichText::new("Bloch Sphere").strong());
                                ui.small(format!(
                                    "Preview shown from the reference input state {}.",
                                    reference_label
                                ));
                                state.ui_state.bloch_sphere.draw(
                                    ui,
                                    &matrix_f64,
                                    state.ui_state.bloch_sphere_animation_time,
                                    reference_density,
                                );
                                ui.ctx().request_repaint();
                            }
                        }
                    });

                    columns[1].vertical(|ui| {
                        ScrollArea::vertical()
                            .id_salt("gate_editor_right")
                            .show(ui, |ui| {
                                render_semantics_panel(ui, &gate_meta.id);
                                ui.add_space(8.0);
                                if let Some(matrix) = evaluated_matrix.as_deref() {
                                    render_matrix_panel(ui, matrix);
                                }
                            });
                    });
                });
            };
            if expanded_gate {
                ui.collapsing("Gate details and editing", draw_gate);
            } else {
                draw_gate(ui);
            }
        }
    } else if !expanded_gate {
        ui.label("No gate selected or found.");
    }
}
