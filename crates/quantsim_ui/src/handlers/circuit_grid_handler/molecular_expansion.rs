//! Expose a bounded interval of a molecular power without duplicating its prefix.
use super::{replace_with_gates, AppState, Operation};

pub(super) const CHUNK: usize = 48;

pub(super) fn expand(state: &mut AppState, row: usize, column: usize) -> Result<(), String> {
    if state.molecular_expansion_pending() {
        return Ok(());
    }
    let (index, op) = state
        .circuit_state
        .circuit
        .steps
        .get(column)
        .and_then(|ops| {
            ops.iter()
                .enumerate()
                .find(|(_, op)| op.qubits.contains(&(row as u32)))
        })
        .filter(|(_, op)| op.has_valid_controlled_evolution())
        .ok_or("Select a controlled molecular evolution to expand.")?;

    // Show the selected recipe while a native window is fetched, or if the inputs are missing.
    // A successful expansion selects the first revealed primitive in this same inspector.
    state.ui_state.selected_gate_for_editing = Some((row, column));
    state.ui_state.show_gate_editor_window = true;
    let mut remainder = op.clone();
    let gates = remainder
        .expand_evolution_prefix(CHUNK)
        .ok_or("Invalid controlled molecular evolution.")?;
    if !gates.is_empty() {
        install(state, column, index, gates, remainder);
        return Ok(());
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        state.molecular_expansion = Some(native::start(column, index, op.clone(), CHUNK)?);
        state.ui_state.error_message = None;
        Ok(())
    }
    #[cfg(target_arch = "wasm32")]
    Err("The rest of this power uses the original molecular integrals. Open the native checkout with the catalyst inputs to expand further.".into())
}

fn install(
    state: &mut AppState,
    column: usize,
    index: usize,
    gates: Vec<Operation>,
    remainder: Operation,
) {
    let first_wire = gates[0].qubits[0] as usize;
    let mut columns: Vec<_> = gates.into_iter().map(|g| vec![g]).collect();
    if remainder.has_valid_controlled_evolution() {
        columns.push(vec![remainder]);
    }
    // Keep the other geometry's pending evolution at the far end. It acts on
    // disjoint wires and need not run to read any newly exposed primitive.
    let last = columns.len() - 1;
    state.circuit_state.wide_buffer_estimate = None;
    state.circuit_state.inferred_check_regions = None;
    state.circuit_state.modular_block_cache = None;
    state.ui_state.error_message = None;
    replace_with_gates(state, column, index, columns, first_wire, last);
}

#[cfg(not(target_arch = "wasm32"))]
pub(crate) use native::{poll, Pending};

#[cfg(not(target_arch = "wasm32"))]
pub(super) mod native {
    use super::*;
    use std::{
        io::{self, Read},
        path::Path,
        process::{Child, Command, Stdio},
        thread::{self, JoinHandle},
    };

    #[derive(Debug)]
    pub(crate) struct Pending {
        column: usize,
        index: usize,
        original: Operation,
        child: Child,
        stdout: Option<JoinHandle<io::Result<String>>>,
        stderr: Option<JoinHandle<io::Result<String>>>,
        count: usize,
    }

    impl Drop for Pending {
        fn drop(&mut self) {
            if !matches!(self.child.try_wait(), Ok(Some(_))) {
                let _ = self.child.kill();
                let _ = self.child.wait();
            }
        }
    }

    fn drain(mut stream: impl Read + Send + 'static) -> JoinHandle<io::Result<String>> {
        thread::spawn(move || {
            let mut text = String::new();
            stream.read_to_string(&mut text)?;
            Ok(text)
        })
    }

    mod power_stream;
    pub(crate) use power_stream::PowerStream;

    fn compiler(original: &Operation, output: &str, count: u128) -> Result<Child, String> {
        // Validation binds the descriptor name to one of the two embedded SHA-256
        // values before a circuit-supplied string is ever used in a path.
        if !original.has_valid_controlled_evolution() {
            return Err("Invalid molecular evolution descriptor.".into());
        }
        let power = original.evolution.as_ref().unwrap();
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let script = root.join("examples/catalyst-energy/full_circuit.py");
        if !script.is_file() {
            return Err("Further expansion requires the native source checkout and its examples/catalyst-energy/full_circuit.py compiler.".into());
        }
        Command::new("python3")
            .arg(&script)
            .arg(
                root.join("crates/quantsim_core/src/circuits/catalyst_data")
                    .join(&power.descriptor),
            )
            .arg("--input-dir")
            .arg(root.join("target/catalyst-energy"))
            .arg(output)
            .arg(power.control_bit.to_string())
            .arg(power.skip_primitives.to_string())
            .arg(count.to_string())
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("Could not start the catalyst compiler with python3: {e}"))
    }

    pub(crate) fn start(
        column: usize,
        index: usize,
        original: Operation,
        limit: usize,
    ) -> Result<Pending, String> {
        let power = original
            .evolution
            .as_ref()
            .ok_or("Expected a molecular power.")?;
        let count = power
            .primitive_gates()
            .ok_or("Invalid molecular evolution descriptor.")?
            .min(limit as u128) as usize;
        let mut child = compiler(&original, "--power-window", count as u128)?;
        let stdout = Some(drain(child.stdout.take().unwrap()));
        let stderr = Some(drain(child.stderr.take().unwrap()));
        Ok(Pending {
            column,
            index,
            original,
            child,
            stdout,
            stderr,
            count,
        })
    }

    impl Pending {
        /// Poll a verified window without blocking the editor while the compiler runs.
        pub(crate) fn take_gates(&mut self) -> Option<Result<Vec<Operation>, String>> {
            let status = match self.child.try_wait() {
                Ok(None) => return None,
                Ok(Some(status)) => status,
                Err(e) => return Some(Err(format!("Could not finish catalyst expansion: {e}"))),
            };
            let read = |reader: Option<JoinHandle<io::Result<String>>>| {
                reader
                    .unwrap()
                    .join()
                    .map_err(|_| "Catalyst compiler output reader stopped.".to_owned())?
                    .map_err(|e| format!("Could not read catalyst compiler output: {e}"))
            };
            Some((|| {
                if !status.success() {
                    return Err(format!(
                        "Catalyst expansion failed. {}",
                        read(self.stderr.take())?.trim()
                    ));
                }
                let output = read(self.stdout.take())?;
                let mut gates: Vec<Operation> = serde_json::from_str(&output)
                    .map_err(|e| format!("Invalid catalyst compiler output: {e}"))?;
                if gates.len() != self.count {
                    return Err("Catalyst compiler returned an incomplete primitive window.".into());
                }
                self.original.remap_evolution_primitives(&mut gates)?;
                Ok(gates)
            })())
        }
    }

    pub(crate) fn poll(state: &mut AppState) {
        let Some(result) = state
            .molecular_expansion
            .as_mut()
            .and_then(Pending::take_gates)
        else {
            return;
        };
        let pending = state.molecular_expansion.take().unwrap();
        match result {
            Ok(gates)
                if state
                    .circuit_state
                    .circuit
                    .steps
                    .get(pending.column)
                    .and_then(|ops| ops.get(pending.index))
                    == Some(&pending.original) =>
            {
                let mut remainder = pending.original.clone();
                remainder.evolution.as_mut().unwrap().skip_primitives += gates.len() as u128;
                install(state, pending.column, pending.index, gates, remainder);
                crate::handlers::simulation_handler::refresh_walkthrough_steps(state);
            }
            Ok(_) => {}
            Err(error) => state.ui_state.error_message = Some(error),
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{messages::Message, QCSimApp};

    #[test]
    fn expanding_a_power_in_the_grid_preserves_sibling_and_tail() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(
            "ruthenium_barrier_full.qpe.json".into(),
        ));
        let c = &app.state.circuit_state.circuit;
        // Expand the *second* clock power so this test also exercises a
        // complete unexpanded operation and the global transition-state offset.
        let column = c
            .steps
            .iter()
            .position(|ops| {
                ops.iter()
                    .any(|op| op.evolution.as_ref().is_some_and(|e| e.control_bit == 1))
            })
            .unwrap();
        let original = c.steps[column].clone();
        let tail = c.steps[column + 1..].to_vec();
        let mut expected = original[1].clone();
        let expected_gates = expected.expand_evolution_prefix(48).unwrap();
        let row = original[1].qubits[0] as usize;
        app.handle_message(Message::ExpandMolecularEvolution { row, column });
        let c = &app.state.circuit_state.circuit;
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(
            c.steps[column..column + 48]
                .iter()
                .flatten()
                .collect::<Vec<_>>(),
            expected_gates.iter().collect::<Vec<_>>()
        );
        assert_eq!(c.steps[column + 48], vec![expected, original[0].clone()]);
        assert_eq!(c.steps[column + 49..], tail);
        assert_eq!(app.state.ui_state.current_timestep, column + 1);
        assert_eq!(app.state.circuit_state.num_timesteps, c.steps.len());
        assert_eq!(c.sections.last().unwrap().end, c.steps.len());
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    #[ignore = "requires the downloaded catalyst FCIDUMPs and python3"]
    fn native_verified_window_continues_after_bundled_gates() {
        use std::time::{Duration, Instant};
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("ruthenium_ii_full.qpe.json".into()));
        let mut column = 50;
        let mut inline = app.state.circuit_state.circuit.steps[column][0].clone();
        let cache_left = inline.expand_evolution_prefix(usize::MAX).unwrap().len();
        let mut shown = 0;
        while shown < cache_left {
            app.handle_message(Message::ExpandMolecularEvolution { row: 0, column });
            assert_eq!(app.state.ui_state.error_message, None);
            assert!(!app.state.molecular_expansion_pending());
            let added = 48.min(cache_left - shown);
            column += added;
            shown += added;
        }
        app.handle_message(Message::ExpandMolecularEvolution { row: 0, column });
        assert!(app.state.molecular_expansion_pending());
        let start = Instant::now();
        while app.state.molecular_expansion_pending() {
            super::poll(&mut app.state);
            assert!(start.elapsed() < Duration::from_secs(60));
            std::thread::sleep(Duration::from_millis(20));
        }
        assert_eq!(app.state.ui_state.error_message, None);
        let c = &app.state.circuit_state.circuit;
        assert!(c.steps[column..column + 48]
            .iter()
            .flatten()
            .all(|op| op.evolution.is_none()));
        assert_eq!(
            c.steps[column + 48][0]
                .evolution
                .as_ref()
                .unwrap()
                .skip_primitives,
            96 + shown as u128
        );
        assert!(app
            .state
            .simulation_state
            .walkthrough
            .as_ref()
            .unwrap()
            .wire_one
            .iter()
            .all(Option::is_some));
    }
}
