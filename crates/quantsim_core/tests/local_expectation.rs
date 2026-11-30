use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::{
        compact::CompactState,
        paired_site::{ColumnMps, LocalExpectationPlan, LocalPauliTerm, PairedSiteState, Pauli},
    },
    types::{Gate, Operation},
};
use std::f64::consts::PI;

fn bell_chain(pairs: [[u32; 2]; 2], exponent: f32) -> PairedSiteState {
    let mut circuit = Circuit::new(4);
    for [a, b] in pairs {
        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![a], vec![])]);
        circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
    }
    circuit.steps.push(vec![Operation::new(
        Gate::CZPow,
        vec![pairs[0][0], pairs[1][0]],
        vec![exponent],
    )]);
    match circuit.run_compact_prefix(circuit.steps.len()).unwrap() {
        CompactState::PairedSite(state) => state,
        _ => panic!("expected paired-site evolution"),
    }
}

#[test]
fn compact_plan_reuses_topology_across_phases_and_preserves_term_order() {
    use LocalPauliTerm::{One, Two};
    use Pauli::{X, Y, Z};
    let pairs = [[3, 0], [2, 1]];
    let terms = [
        Two(1, Y, 2, X),
        One(0, Z),
        Two(3, X, 0, X),
        Two(0, Y, 3, Y),
        Two(1, Y, 2, X),
        Two(0, Z, 3, Z),
        Two(2, Z, 3, Y),
    ];
    let first = bell_chain(pairs, 0.25);
    let plan = first.local_expectation_plan(&terms).unwrap();
    for exponent in [0.25_f32, -0.5, 0.75] {
        // Each encoded pair has coherence proportional to 1 + exp(i pi exponent).
        let (s, c) = (PI * f64::from(exponent)).sin_cos();
        let state = bell_chain(pairs, exponent);
        let values = state.local_expectations(&plan).unwrap();
        let expected = [s / 2., 0., (1. + c) / 2., -(1. + c) / 2., s / 2., 1., 0.];
        assert_eq!(values.len(), expected.len());
        for (actual, reference) in values.iter().zip(expected) {
            assert!(
                (actual - reference).abs() < 1e-12,
                "{actual} vs {reference}"
            );
        }
    }
    assert!(bell_chain([[2, 0], [3, 1]], 0.25)
        .local_expectations(&plan)
        .is_err());
}

#[test]
fn cross_site_paulis_match_dense_products_after_bond_change() {
    use nalgebra::DMatrix;
    use LocalPauliTerm::{One, Two};
    use Pauli::{X, Y, Z};
    // Logical labels are deliberately interleaved and reversed.
    let layout = [[3, 1], [0, 2]];
    let terms = [Two(0, Y, 3, X), One(3, Y), Two(3, Y, 0, Y), Two(3, Z, 0, Z)];
    let plan = LocalExpectationPlan::new(&layout, &terms).unwrap();
    let mut state = ColumnMps::new(2);
    let first = plan.evaluate(&state).unwrap();
    assert_eq!(first, vec![0., 0., 0., 1.]);

    let h = Complex64::new(std::f64::consts::FRAC_1_SQRT_2, 0.);
    state.apply_one(0, 0, &DMatrix::from_row_slice(2, 2, &[h, h, h, -h]));
    let mut cx = DMatrix::identity(4, 4);
    cx.swap_rows(2, 3);
    state.apply_leg(0, 0, &cx).unwrap();
    let angle = 0.431_f64;
    let mut phase = DMatrix::identity(2, 2);
    phase[(1, 1)] = Complex64::from_polar(1., angle);
    state.apply_one(1, 0, &phase);

    // Direct Pauli expectations of (|00> + exp(i angle)|11>)/sqrt(2).
    let actual = plan.evaluate(&state).unwrap();
    for (value, expected) in actual.iter().zip([angle.sin(), 0., -angle.cos(), 1.]) {
        assert!((value - expected).abs() < 1e-12, "{value} vs {expected}");
    }
}

#[test]
fn empty_batch_and_invalid_inputs() {
    use LocalPauliTerm::{One, Two};
    use Pauli::{X, Z};
    let layout = [[0, 1], [2, 3], [4, 5]];
    let plan = LocalExpectationPlan::new(&layout, &[]).unwrap();
    assert!(plan.evaluate(&ColumnMps::new(3)).unwrap().is_empty());
    assert!(plan.evaluate(&ColumnMps::new(2)).is_err());
    assert!(LocalExpectationPlan::new(&[[0, 0]], &[]).is_err());
    assert!(LocalExpectationPlan::new(&[[0, 2]], &[]).is_err());
    for invalid in [One(6, X), Two(0, X, 0, Z), Two(0, X, 5, Z)] {
        assert!(LocalExpectationPlan::new(&layout, &[invalid]).is_err());
    }
}
