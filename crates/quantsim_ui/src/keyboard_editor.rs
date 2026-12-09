//! Native browser controls share the canvas editor's circuit and simulation handlers.
use crate::{messages::Message, QCSimApp};
use eframe::{
    wasm_bindgen::{JsCast, JsValue},
    web_sys::{
        Document, Element, Event, HtmlDialogElement, HtmlInputElement, HtmlSelectElement,
        HtmlTextAreaElement,
    },
    WebRunner,
};
use quantsim_core::core::compact::CompactMethod;

fn element<T: JsCast>(doc: &Document, id: &str) -> Result<T, JsValue> {
    doc.get_element_by_id(id)
        .and_then(|e| e.dyn_into().ok())
        .ok_or_else(|| format!("Missing keyboard editor element {id}").into())
}

pub fn install(runner: &WebRunner, doc: &Document) -> Result<(), JsValue> {
    let open: Element = element(doc, "keyboard-open")?;
    let dialog: HtmlDialogElement = element(doc, "keyboard-editor")?;
    let size: Element = element(doc, "keyboard-size")?;
    let result: Element = element(doc, "keyboard-result")?;
    let gate: HtmlSelectElement = element(doc, "keyboard-gate")?;
    let wires: HtmlInputElement = element(doc, "keyboard-wires")?;
    let parameter: HtmlInputElement = element(doc, "keyboard-parameter")?;
    let parameter2: HtmlInputElement = element(doc, "keyboard-parameter2")?;
    let step: HtmlInputElement = element(doc, "keyboard-step")?;
    let wire: HtmlInputElement = element(doc, "keyboard-wire")?;
    let json: HtmlTextAreaElement = element(doc, "keyboard-json")?;
    let limit: HtmlInputElement = element(doc, "keyboard-limit")?;

    let dialog_to_open = dialog.clone();
    let menu = gate.clone();
    let status = result.clone();
    let dimensions_on_open = size.clone();
    let limit_on_open = limit.clone();
    let doc = doc.clone();
    runner.add_event_listener(&open, "click", move |_: Event, runner| {
        let app = runner.app_mut::<QCSimApp>();
        let circuit = &app.state.circuit_state.circuit;
        let previous = menu.value();
        let mut gates: Vec<_> = circuit.registry.iter().collect();
        gates.sort_by(|(a, _), (b, _)| a.to_string().cmp(&b.to_string()));
        menu.set_text_content(None);
        for (id, meta) in gates {
            let option = doc.create_element("option").unwrap();
            option.set_attribute("value", &id.to_string()).unwrap();
            for (index, label) in meta.parameter_labels().iter().enumerate() {
                option.set_attribute(&format!("data-parameter-{index}"), label).unwrap();
            }
            option.set_text_content(Some(&format!("{id} – {}", meta.label)));
            menu.append_child(&option).unwrap();
        }
        menu.set_value(if previous.is_empty() { "H" } else { &previous });
        menu.dispatch_event(&Event::new("change").unwrap()).unwrap();
        dimensions_on_open.set_text_content(Some(&dimensions(app)));
        limit_on_open.set_value(
            &app.state
                .ui_state
                .grouped_buffer_limit_mib
                .map(|mib| mib.to_string())
                .unwrap_or_default(),
        );
        status.set_text_content(None);
        let _ = dialog_to_open.show_modal();
    })?;

    let limit_field = limit.clone();
    let limit_status = result.clone();
    runner.add_event_listener(&limit, "change", move |_: Event, runner| {
        if let Err(error) = set_grouped_limit(runner.app_mut::<QCSimApp>(), &limit_field.value()) {
            limit_status.set_text_content(Some(&error));
        }
        runner.egui_ctx().request_repaint();
    })?;

    runner.add_event_listener(&dialog, "click", move |event: Event, runner| {
        let Some(button) = event.target().and_then(|e| e.dyn_into::<Element>().ok()) else {
            return;
        };
        let app = runner.app_mut::<QCSimApp>();
        let feedback = match button.id().as_str() {
            "keyboard-import" => {
                app.handle_message(Message::UpdateCircuitFromJson(json.value()));
                if let Some(error) = &app.state.ui_state.error_message {
                    Err(error.clone())
                } else {
                    let dimensions = dimensions(app);
                    size.set_text_content(Some(&dimensions));
                    wire.set_value("0");
                    step.set_value("1");
                    Ok(format!("Loaded circuit. {dimensions}"))
                }
            }
            "keyboard-place" => place(
                app,
                &gate.value(),
                &wires.value(),
                &step.value(),
                &[parameter.value(), parameter2.value()],
            ),
            "keyboard-previous" | "keyboard-read" | "keyboard-next" | "keyboard-run" => {
                let count = app.state.circuit_state.circuit.steps.len();
                let current = app.state.ui_state.current_timestep;
                let action = match button.id().as_str() {
                    "keyboard-run" => Message::RunSimulation,
                    "keyboard-previous" => Message::SelectTimestep(current.saturating_sub(1)),
                    "keyboard-next" => {
                        Message::SelectTimestep(current.saturating_add(1).min(count))
                    }
                    _ => Message::SelectTimestep(current),
                };
                read(app, action, &wire.value(), &limit.value())
            }
            _ => return,
        };
        result.set_text_content(Some(&feedback.unwrap_or_else(|message| message)));
        runner.egui_ctx().request_repaint();
    })?;
    open.remove_attribute("disabled")
}

fn dimensions(app: &QCSimApp) -> String {
    let circuit = &app.state.circuit_state.circuit;
    format!(
        "{} wires. {} steps.",
        circuit.num_qubits,
        circuit.steps.len()
    )
}

fn place(
    app: &mut QCSimApp,
    gate: &str,
    wires: &str,
    step: &str,
    parameters: &[String],
) -> Result<String, String> {
    let circuit = &app.state.circuit_state.circuit;
    let (id, meta) = circuit
        .registry
        .iter()
        .find(|(id, _)| id.to_string() == gate)
        .ok_or("Select a gate.")?;
    let rows = wires
        .split(',')
        .map(|s| s.trim().parse::<usize>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "Enter wire numbers separated by commas.")?;
    if rows.len() != meta.arity.as_usize()
        || rows
            .iter()
            .enumerate()
            .any(|(i, q)| *q >= circuit.num_qubits || rows[..i].contains(q))
    {
        return Err(format!(
            "Choose {} distinct wires in the range 0 to {}.",
            meta.arity.as_usize(),
            circuit.num_qubits.saturating_sub(1)
        ));
    }
    let col = step
        .parse::<usize>()
        .ok()
        .and_then(|s| s.checked_sub(1))
        .filter(|&s| s < circuit.steps.len())
        .ok_or_else(|| format!("Choose a placement step from 1 to {}.", circuit.steps.len()))?;
    let values = parameters[..meta.parameter_labels().len()].iter()
        .map(|s| s.parse::<f32>().ok().filter(|v| v.is_finite())
            .ok_or("Enter a finite value for each gate parameter."))
        .collect::<Result<Vec<_>, _>>()?;
    let first = rows[0];
    let before = circuit.steps[col].len();
    let action = if rows.len() == 1 {
        Message::PlaceGate(id.clone(), rows[0], col)
    } else {
        Message::PlaceMultiQubitGate(id.clone(), rows, col)
    };
    app.handle_message(action);
    if app.state.circuit_state.circuit.steps[col].len() == before {
        return Err("That placement conflicts with an existing gate.".to_owned());
    }
    if !values.is_empty() {
        app.handle_message(Message::SelectGateForEditing(first, col));
        for (index, parameter) in values.into_iter().enumerate() {
            app.handle_message(Message::UpdateGateParameter(index, f64::from(parameter)));
        }
    }
    Ok(format!("Placed {gate} on {wires} at step {step}."))
}

fn set_grouped_limit(app: &mut QCSimApp, limit: &str) -> Result<(), String> {
    let limit = match limit.trim() {
        "" => None,
        value => Some(
            value
                .parse::<u64>()
                .ok()
                .filter(|mib| mib.checked_mul(1 << 20).is_some())
                .ok_or("Enter a whole number of MiB or leave the limit blank.")?,
        ),
    };
    if app.state.ui_state.grouped_buffer_limit_mib != limit {
        app.handle_message(Message::SetGroupedBufferLimit(limit));
    }
    Ok(())
}

fn read(app: &mut QCSimApp, action: Message, wire: &str, limit: &str) -> Result<String, String> {
    let n = app.state.circuit_state.circuit.num_qubits;
    let q = wire
        .parse::<usize>()
        .ok()
        .filter(|q| *q < n)
        .ok_or_else(|| format!("Choose a wire from 0 to {}.", n.saturating_sub(1)))?;
    set_grouped_limit(app, limit)?;
    app.handle_message(action);
    if let Some(error) = &app.state.ui_state.error_message {
        return Err(error.clone());
    }
    let state = &app.state.simulation_state;
    let depth = app.state.ui_state.current_timestep;
    if let Some(walkthrough) = &state.walkthrough {
        let value = match walkthrough.wire_one.get(q) {
            Some(Some(p)) => percent(*p),
            Some(None) => "? (depends on skipped work)".to_owned(),
            None => return Err("No wire readout available.".into()),
        };
        return Ok(format!("Step {depth}. Wire {q}, probability of one: {value}."));
    }
    let probability = state
        .wire_one_probabilities
        .get(q)
        .ok_or("No wire readout available.")?;
    let mut summary = format!(
        "Step {depth}. Wire {q}, probability of one: {}.",
        percent(*probability)
    );
    if n <= 5 && state.quantum_state.is_some() {
        let outcomes = state
            .probability_bins()
            .iter()
            .enumerate()
            .filter(|(_, p)| **p > 0.)
            .map(|(index, p)| format!("{index:0n$b} {}", percent(*p)))
            .collect::<Vec<_>>();
        summary.push_str(&format!(" Joint probabilities: {}.", outcomes.join(", ")));
    }
    if let Some(planned) = state.planned_method {
        let label = match planned {
            CompactMethod::Stabilizer => "stabilizer tableau",
            CompactMethod::CliffordDiagonal => "Clifford prefix with compact readout",
            CompactMethod::PairedSite => "paired-site MPS",
            CompactMethod::Product => "product state",
            CompactMethod::ProductOrGrouped => "product or grouped state",
            CompactMethod::Grouped => "grouped state",
        };
        summary.push_str(&format!(" Planned {label}."));
    }
    if let Some(label) = state.solver_label() {
        summary.push_str(&format!(" Used {label}."));
    }
    Ok(summary)
}

fn percent(p: f64) -> String {
    let pct = p * 100.0;
    if pct > 0.0 && pct < 0.0001 {
        format!("{pct:.3e}%")
    } else {
        format!("{pct:.4}%")
    }
}
