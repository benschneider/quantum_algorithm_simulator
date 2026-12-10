//! Compare the editor's joint clock readout with independently diagonalizing the
//! fixed-spin sector and applying the finite-register phase estimation kernel.
use quantsim_ui::{messages::Message, QCSimApp};

#[test]
fn ruthenium_phase_peaks_match_both_full_sector_spectra() {
    let mut app = QCSimApp::default();
    // Independent NumPy eigh results, weighted by squared overlap with determinant 0.
    for (name, bin, expected) in [
        ("ruthenium_ii", 85, 0.686047452),
        ("ruthenium_ii_iii", 57, 0.868969433),
        ("ruthenium_ii_refined", 197, 0.918653842),
        ("ruthenium_ii_iii_refined", 156, 0.706266516),
    ] {
        let start = std::time::Instant::now();
        app.handle_message(Message::LoadTemplate(format!("{name}.json")));
        assert_eq!(app.state.ui_state.error_message, None, "{name}");
        let load_ms = start.elapsed().as_millis();
        let start = std::time::Instant::now();
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None, "{name}");
        let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
        let mut probabilities = [0.0_f64; 256];
        for (index, amp) in state.state_vector.iter().enumerate() {
            probabilities[index % 256] += f64::from(amp.norm_sqr());
        }
        let peak = probabilities
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0;
        assert_eq!(peak, bin, "{name}");
        assert!(
            (probabilities[bin] - expected).abs() < 1e-5,
            "{name}: {}",
            probabilities[bin]
        );
        assert!((probabilities.iter().sum::<f64>() - 1.).abs() < 1e-5);
        eprintln!(
            "{name}: load {load_ms} ms, full run + histogram {} ms, bin {peak}, p={:.8}",
            start.elapsed().as_millis(),
            probabilities[bin]
        );
    }
}

#[test]
fn large_hamiltonian_prefixes_run_through_the_editor() {
    use quantsim_core::BasisIndex;
    let mut app = QCSimApp::default();
    for (name, orbitals, per_spin, columns, final_factor) in [
        ("ruthenium_ii_full_prefix", 62usize, 35usize, 54, 1.0),
        ("ruthenium_ii_iii_full_prefix", 65, 37, 50, 0.5),
    ] {
        app.handle_message(Message::LoadTemplate(format!("{name}.json")));
        assert_eq!(app.state.ui_state.error_message, None);
        let c = &app.state.circuit_state.circuit;
        assert_eq!(c.num_qubits, 28 + 2 * orbitals);
        assert_eq!(c.steps.iter().map(Vec::len).sum::<usize>(), 150);
        assert_eq!(c.steps.len(), columns);
        let occupied = (BasisIndex::from(1u8) << per_spin) - 1u8;
        let determinant = (&occupied << 28) | (&occupied << (28 + orbitals));
        // Select the all-zero clock branch. It keeps the reference determinant
        // after completed word rotations. The TS prefix ends inside a basis
        // change, with its weight split evenly across four determinants.
        for (message, expected) in [
            (Message::SelectTimestep(1), 1.0),
            (Message::SelectTimestep(2), 2.0_f64.powi(-14)),
            (Message::RunSimulation, final_factor * 2.0_f64.powi(-14)),
        ] {
            app.handle_message(message);
            assert_eq!(app.state.ui_state.error_message, None, "{name}");
            let amplitude = app
                .state
                .simulation_state
                .basis_amplitude_wide(&determinant)
                .unwrap();
            assert!(
                (amplitude.norm() / expected - 1.).abs() < 1e-5,
                "{name}: {amplitude}"
            );
        }
    }
}
