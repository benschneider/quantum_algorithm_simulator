use crate::{messages::Message, QCSimApp};

#[test]
fn wide_template_wire_readouts_agree_with_the_automatic_solver() {
    for (name, budgets) in [
        ("ghz_50", &[1640, 2048][..]),
        ("bell_256", &[128, 1024][..]),
        ("ising_chain_1000", &[1024, 180 * 1024][..]),
    ] {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate(format!("{name}.json")));
        app.handle_message(Message::SetWalkthroughBudgetBytes(None));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let reference = app.state.simulation_state.wire_one_probabilities.clone();
        assert_eq!(reference.len(), app.state.circuit_state.num_qubits);
        for &budget in budgets {
            app.handle_message(Message::SetWalkthroughBudgetBytes(Some(budget)));
            app.handle_message(Message::RunSimulation);
            let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
            let mut error = 0_f64;
            for (&p, expected) in walk.wire_one.iter().zip(&reference) {
                if let Some(value) = p {
                    error = error.max((value - expected).abs());
                }
            }
            assert_eq!(
                walk.wire_one.iter().flatten().count(),
                reference.len(),
                "{name} {budget} B"
            );
            assert!(walk.required_bytes.is_some_and(|bytes| bytes <= budget));
            if name == "ghz_50" {
                assert_eq!(walk.tableau_wires, 50);
                assert_eq!(walk.required_bytes, Some(1640));
            }
            assert!(error < 2e-6);
        }
    }
}
