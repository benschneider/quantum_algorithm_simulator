//! Drive the full paired catalyst template through the editor's Run handlers.
//! Usage: catalyst_run [until-stop | seconds] [workspace bytes] [--inspect]
#[cfg(not(target_arch = "wasm32"))]
use quantsim_ui::{messages::Message, QCSimApp};
#[cfg(not(target_arch = "wasm32"))]
use std::time::{Duration, Instant};

#[cfg(not(target_arch = "wasm32"))]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1).peekable();
    let duration = match args.next().as_deref() {
        None | Some("until-stop") => None,
        Some(seconds) => Some(Duration::from_secs(seconds.parse()?)),
    };
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate(
        "ruthenium_barrier_full.qpe.json".into(),
    ));
    if matches!(args.peek(), Some(arg) if arg != "--inspect") {
        let bytes = args.next().unwrap().parse()?;
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(bytes)));
    }
    let inspect = match args.next().as_deref() {
        None => false,
        Some("--inspect") if args.next().is_none() => true,
        _ => return Err("Expected [until-stop | seconds] [workspace bytes] [--inspect]".into()),
    };

    let start = Instant::now();
    let mut last_report = start;
    let mut peak_live_columns = 0;
    app.handle_message(Message::RunSimulation);
    let reason = loop {
        let before = app.state.circuit_state.recorded_molecular_steps();
        let active = app.advance_molecular_run();
        let editor = &app.state.circuit_state;
        peak_live_columns = peak_live_columns.max(editor.circuit.steps.len());
        let steps = editor.recorded_molecular_steps();
        if last_report.elapsed() >= Duration::from_secs(20) {
            println!(
                "{:.1}s: {steps} recorded columns, {peak_live_columns} peak live grid columns",
                start.elapsed().as_secs_f64()
            );
            last_report = Instant::now();
        }
        if !active {
            break "Run stopped";
        }
        if duration.is_some_and(|limit| start.elapsed() >= limit) {
            app.handle_message(Message::CancelMolecularExpansion);
            break "Observation ended";
        }
        if before == steps {
            std::thread::sleep(Duration::from_millis(1));
        }
    };

    if let Some(error) = &app.state.ui_state.error_message {
        return Err(error.clone().into());
    }
    let editor = &mut app.state.circuit_state;
    let step = editor.recorded_molecular_steps();
    let (ops, probabilities) = editor.read_molecular_step(step)?;
    let known = probabilities.iter().flatten().count();
    println!("{reason} after {:.3}s at column {step}: {known}/{} wire probabilities available; peak live grid {peak_live_columns} columns.", start.elapsed().as_secs_f64(), probabilities.len());
    println!(
        "{} explicit gates, {} archive bytes",
        editor.recorded_molecular_gates(),
        editor.molecular_archive_bytes()
    );
    if known < probabilities.len() {
        let missing: Vec<_> = probabilities
            .iter()
            .enumerate()
            .filter_map(|(q, p)| p.is_none().then_some(q))
            .collect();
        println!("Unavailable wires: {missing:?}");
    }
    for op in ops {
        let readout: Vec<_> = op
            .qubits
            .iter()
            .map(|&q| probabilities[q as usize])
            .collect();
        println!(
            "  {} on {:?} {:?}, P(1) {:?}",
            op.id, op.qubits, op.params, readout
        );
    }
    for earlier in [
        3,
        51,
        622834,
        1215362,
        1222335,
        1222570,
        1222606,
        1222607,
        1222657,
        1222658,
        step.saturating_sub(2),
        step.saturating_sub(1),
    ]
    .into_iter()
    .filter(|i| *i > 0 && *i < step)
    {
        let (ops, marginals) = editor.read_molecular_step(earlier)?;
        if matches!(earlier, 1222335 | 1222570 | 1222606 | 1222607) {
            println!(
                "Recorded P(1) at column {earlier}: q90 {:?}, q245 {:?}",
                marginals[90], marginals[245]
            );
        }
        if matches!(earlier, 1222657 | 1222658) {
            println!(
                "Recorded P(1) at column {earlier}: q32 {:?}, q92 {:?}, q184 {:?}, q247 {:?}",
                marginals[32], marginals[92], marginals[184], marginals[247]
            );
        }
        if earlier >= step.saturating_sub(2) {
            for op in &ops {
                let readout: Vec<_> = op.qubits.iter().map(|&q| marginals[q as usize]).collect();
                println!(
                    "Recorded column {earlier} {} on {:?}, P(1) {:?}",
                    op.id, op.qubits, readout
                );
            }
        }
        println!(
            "History {earlier}: {:?}, {}/{} known",
            ops.iter()
                .map(|g| (&g.id, &g.qubits, &g.params))
                .collect::<Vec<_>>(),
            marginals.iter().flatten().count(),
            marginals.len()
        );
    }
    if let Some(status) = app.molecular_run_status() {
        println!("{status}");
    }
    if inspect {
        app.handle_message(Message::InspectMolecularHistory(step));
        app.state.ui_state.show_welcome_screen = false;
        eframe::run_native(
            "Quantsim · catalyst run",
            eframe::NativeOptions {
                viewport: egui::ViewportBuilder::default().with_inner_size([1200., 810.]),
                ..Default::default()
            },
            Box::new(move |_| Ok(Box::new(app))),
        )?;
    }
    Ok(())
}

#[cfg(target_arch = "wasm32")]
fn main() {}
