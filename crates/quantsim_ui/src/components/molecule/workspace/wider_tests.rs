use super::{
    model::{Atom, Element},
    ActiveSpace, GeneratedModel,
};
use crate::{messages::Message, state::ui_state::CentralPanelTab, QCSimApp};

#[test]
fn twelve_electron_lif_exports_ten_qubits_and_matches_pyscf() {
    // PySCF 2.10.0: neutral LiF at 1.56 Å, STO-3G RHF, then singlet
    // CASCI with 12 electrons in the lowest eight canonical RHF orbitals.
    let mut app = QCSimApp::default();
    let lesson = &mut app.state.ui_state.molecule;
    lesson.builder.atoms = vec![
        Atom {
            element: Element::Li,
            xy: [0., 0.],
        },
        Atom {
            element: Element::F,
            xy: [1.56, 0.],
        },
    ];
    lesson.space = ActiveSpace {
        electrons: 12,
        orbitals: 8,
    };
    lesson.generate();
    assert!(lesson.error.is_none(), "{:?}", lesson.error);
    let result = lesson.generated.as_ref().unwrap();
    let GeneratedModel::Determinants(model) = &result.model else {
        panic!("expected a determinant Hamiltonian");
    };
    assert_eq!(model.sector.masks.len(), 784);
    let energy = result.energy;
    assert!((energy + 105.374598735613).abs() < 1e-7, "{energy}");
    app.handle_message(Message::EditMoleculeCircuit);
    assert_eq!(
        app.state.ui_state.active_central_tab,
        CentralPanelTab::Circuit
    );
    let circuit = &app.state.circuit_state.circuit;
    assert_eq!(circuit.num_qubits, 10);
    let end = circuit.steps.len();
    for (step, reference) in [(0, -105.362921139585), (end, energy)] {
        app.handle_message(Message::SelectTimestep(step));
        assert!(
            app.state.ui_state.error_message.is_none(),
            "{:?}",
            app.state.ui_state.error_message
        );
        assert_eq!(app.state.ui_state.current_timestep, step);
        let molecule = app
            .state
            .ui_state
            .experiment
            .as_ref()
            .unwrap()
            .molecule()
            .unwrap();
        let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
        let replay_energy = molecule.expectation(state).unwrap();
        assert!(
            (replay_energy - reference).abs() < 1e-7,
            "{replay_energy} vs {reference}"
        );
        assert!(molecule.operator.spin_squared(state).unwrap().abs() < 1e-8);
    }
}
