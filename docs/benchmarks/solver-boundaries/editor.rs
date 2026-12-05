// Measure the real editor Run action, including its full set of readouts.
mod fixtures;
#[path = "../../../crates/quantsim_core/examples/audit_benchmark/heap.rs"]
mod heap;
use quantsim_ui::{messages::Message, QCSimApp};
use std::time::Instant;

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n = args[2].parse().unwrap();
    assert!((22..=24).contains(&n) || (args[1].starts_with("crossing") && n == 32));
    let mut app = QCSimApp::default();
    let seed = args[3].parse().unwrap();
    let (circuit, prefix) = fixtures::make(&args[1], n, seed);
    let end = circuit.steps.len();
    app.state.circuit_state.circuit = circuit;
    let estimate = app.state.estimated_run_buffer_bytes().unwrap();
    let before = heap::start();
    let start = Instant::now();
    if args[1] == "steps" {
        for depth in [prefix, prefix + 1, end, prefix + 1, prefix, end] {
            app.handle_message(Message::SelectTimestep(depth));
            assert!(app.state.ui_state.error_message.is_none());
        }
    } else {
        app.handle_message(Message::RunSimulation);
    }
    let elapsed = start.elapsed().as_secs_f64() * 1000.;
    let peak = heap::peak();
    assert!(
        app.state.ui_state.error_message.is_none(),
        "{:?}",
        app.state.ui_state.error_message
    );
    println!("{estimate},{before},{peak},{elapsed:.6}");
}
