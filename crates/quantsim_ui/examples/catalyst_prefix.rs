//! Benchmark a generated molecular prefix through JSON import and editor Full Run.
use quantsim_core::BasisIndex;
use quantsim_ui::{messages::Message, QCSimApp};
use std::{env, fs, time::Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let file = env::args()
        .nth(1)
        .ok_or("expected a generated Ru editor prefix JSON file")?;
    let mut app = QCSimApp::default();
    let start = Instant::now();
    app.handle_message(Message::UpdateCircuitFromJson(fs::read_to_string(file)?));
    if let Some(error) = &app.state.ui_state.error_message {
        return Err(error.clone().into());
    }
    let circuit = &app.state.circuit_state.circuit;
    let wires = circuit.num_qubits;
    let electrons_per_spin = match wires {
        152 => 35,
        158 => 37,
        _ => return Err("expected a 152- or 158-wire full-space molecular prefix".into()),
    };
    let depth = circuit.steps.len();
    let gates: usize = circuit.steps.iter().map(Vec::len).sum();
    let plan = circuit
        .plan_compact_prefix(depth)
        .map_err(|e| format!("{e:?}"))?
        .method();
    println!(
        "{wires} wires, {gates} gates, {depth} columns, plan {plan:?}, import and preflight {:.3}s",
        start.elapsed().as_secs_f64()
    );

    app.state.ui_state.grouped_buffer_limit_mib = Some(128);
    let start = Instant::now();
    app.handle_message(Message::RunSimulation);
    if let Some(error) = &app.state.ui_state.error_message {
        return Err(error.clone().into());
    }
    let clock = 28;
    let sites = (wires - clock) / 2;
    let occupied = (BasisIndex::from(1u8) << electrons_per_spin) - 1u8;
    let determinant = (&occupied << clock) | (&occupied << (clock + sites));
    let amplitude = app
        .state
        .simulation_state
        .basis_amplitude_wide(&determinant)
        .ok_or("the editor did not retain the requested reference amplitude")?;
    println!(
        "Full Run {:.3}s, reference amplitude at clock zero {amplitude}",
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
