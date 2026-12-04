use super::*;
use crate::core::paired_site::Pauli;

#[test]
fn asymmetric_two_wire_gates_follow_authored_wire_order() {
    // Wire zero is on the right site, high bit. Its targets exercise both a
    // right-to-left leg gate and a high-bit-first rung in a permuted layout.
    let layout = [[3, 1], [2, 0]];
    let mut cx = Matrix::identity(4, 4);
    cx.swap_rows(2, 3);
    for target in [1, 2] {
        let plan = MpsReversePlan::new(
            &layout,
            &[
                MpsReverseGate::Ry(0),
                MpsReverseGate::Two(0, target, cx.clone()),
                MpsReverseGate::Ry(target),
            ],
            &[LocalPauliTerm::One(target, Pauli::Z)],
            &[0.7],
            -0.3,
        )
        .unwrap();
        for (a, b) in [(0.41, -0.83), (0., 1.5), (-1.2, 0.7)] {
            let (energy, g) = plan.evaluate(&[a, b]).unwrap();
            assert!((energy - (-0.3 + 0.7 * a.cos() * b.cos())).abs() < 1e-12);
            assert!((g[0] + 0.7 * a.sin() * b.cos()).abs() < 1e-12);
            assert!((g[1] + 0.7 * a.cos() * b.sin()).abs() < 1e-12);
        }
    }
}

#[test]
fn gates_on_the_same_wire_keep_their_order_and_derivative_slots() {
    let z = Matrix::from_diagonal(&nalgebra::DVector::from_vec(vec![
        Complex64::ONE,
        -Complex64::ONE,
    ]));
    let plan = MpsReversePlan::new(
        &[[0, 1]],
        &[
            MpsReverseGate::Ry(1),
            MpsReverseGate::One(1, z),
            MpsReverseGate::Ry(0),
            MpsReverseGate::Ry(1),
            MpsReverseGate::Ry(1),
        ],
        &[LocalPauliTerm::One(1, Pauli::Z)],
        &[1.],
        0.,
    )
    .unwrap();
    let (energy, g) = plan.evaluate(&[0.1, 0.3, -0.42, 0.6]).unwrap();
    let angle: f64 = -0.1 - 0.42 + 0.6;
    assert!((energy - angle.cos()).abs() < 1e-12);
    for (actual, expected) in g.iter().zip([angle.sin(), 0., -angle.sin(), -angle.sin()]) {
        assert!((actual - expected).abs() < 1e-12);
    }
}

#[test]
fn zero_action_and_invalid_inputs() {
    let layout = [[0, 1], [2, 3]];
    let gates = [MpsReverseGate::Ry(0), MpsReverseGate::Cz(0, 2)];
    let plan = MpsReversePlan::new(&layout, &gates, &[], &[], 3.).unwrap();
    assert_eq!(plan.evaluate(&[0.72]).unwrap(), (3., vec![0.]));
    assert!(plan.evaluate(&[]).is_err());
    assert!(plan.evaluate(&[f64::NAN]).is_err());
    for gate in [
        MpsReverseGate::Cz(0, 0),
        MpsReverseGate::Cz(0, 3),
        MpsReverseGate::Ry(4),
        MpsReverseGate::One(1, Matrix::zeros(2, 2)),
    ] {
        assert!(MpsReversePlan::new(&layout, &[gate], &[], &[], 0.).is_err());
    }
}

#[test]
fn zero_energy_can_have_a_nonzero_derivative() {
    let plan = MpsReversePlan::new(
        &[[0, 1], [2, 3]],
        &[MpsReverseGate::Ry(0), MpsReverseGate::Cz(0, 2)],
        &[LocalPauliTerm::One(0, Pauli::X)],
        &[0.25],
        0.,
    )
    .unwrap();
    assert!(!plan.uses_deferred(&[0.]));
    assert!(!plan.uses_deferred(&[-std::f64::consts::PI]));
    assert!(plan.uses_deferred(&[0.1]));
    let (e, g) = plan.evaluate(&[0.]).unwrap();
    assert!(e.abs() < 1e-14 && (g[0] - 0.25).abs() < 1e-14);
}

#[test]
fn roundoff_scale_cancels_from_energy_and_each_derivative() {
    // Inject a known scale within the unitary validation tolerance so this
    // regression is independent of platform-specific QR rounding.
    let almost_identity = Matrix::identity(2, 2) * Complex64::from(1. + 2e-13);
    let plan = MpsReversePlan::new(
        &[[0, 1], [2, 3]],
        &[
            MpsReverseGate::Ry(0),
            MpsReverseGate::Ry(2),
            MpsReverseGate::Cz(0, 2),
            MpsReverseGate::One(0, almost_identity),
        ],
        &[LocalPauliTerm::Two(0, Pauli::Z, 2, Pauli::Z)],
        &[1.],
        2.,
    )
    .unwrap();
    let (a, b) = (0.71_f64, -0.38_f64);
    let (energy, gradient) = plan.evaluate(&[a, b]).unwrap();
    assert!((energy - (2. + a.cos() * b.cos())).abs() < 5e-15);
    assert!((gradient[0] + a.sin() * b.cos()).abs() < 5e-15);
    assert!((gradient[1] + a.cos() * b.sin()).abs() < 5e-15);
}

#[test]
fn bounded_cz_expansion_matches_canonical_reverse_at_its_boundary() {
    use MpsReverseGate::{Cz, One, Ry};
    let layout = [[2, 0], [5, 3], [1, 4]];
    let phase = Matrix::from_diagonal(&nalgebra::DVector::from_vec(vec![
        Complex64::ONE,
        Complex64::I,
    ]));
    // Two independently supplied angles rotate wire 0 in the same group.
    let mut gates = vec![Ry(0)];
    for _ in 0..3 {
        gates.extend((0..6).map(Ry));
        gates.extend([
            One(0, phase.clone()),
            One(1, phase.clone()),
            Cz(3, 0),
            Cz(1, 5),
            Cz(1, 4),
        ]);
    }
    let terms = [
        LocalPauliTerm::One(5, Pauli::X),
        LocalPauliTerm::Two(4, Pauli::Y, 3, Pauli::Z),
        LocalPauliTerm::Two(2, Pauli::X, 0, Pauli::Y),
    ];
    let weights = [0.71, -0.89, 0.37];
    let make =
        |ops: &[MpsReverseGate]| MpsReversePlan::new(&layout, ops, &terms, &weights, 0.29).unwrap();
    let params: Vec<_> = (0..19).map(|i| i as f64 * 0.25).collect();
    let mut plan = make(&gates);
    assert!(plan.defer_cz);
    let (e, g) = plan.evaluate(&params).unwrap();
    plan.defer_cz = false;
    let (expected, dg) = plan.evaluate(&params).unwrap();
    assert!((e - expected).abs() < 1e-12);
    for (x, y) in g.iter().zip(dg) {
        assert!((x - y).abs() < 1e-12);
    }
    for (i, &actual) in g.iter().enumerate() {
        let mut shifted = params.clone();
        shifted[i] += std::f64::consts::FRAC_PI_2;
        let plus = plan.evaluate(&shifted).unwrap().0;
        shifted[i] = params[i] - std::f64::consts::FRAC_PI_2;
        let minus = plan.evaluate(&shifted).unwrap().0;
        assert!((actual - (plus - minus) * 0.5).abs() < 1e-12);
    }
    gates.push(Cz(0, 3));
    assert!(!make(&gates).defer_cz);
    gates.pop();
    gates.push(MpsReverseGate::Two(5, 1, Matrix::identity(4, 4)));
    assert!(!make(&gates).defer_cz);
}

#[test]
fn mixing_fixed_gate_keeps_zero_angle_deferred_route_available() {
    let h = DMatrix::<f64>::from_row_slice(2, 2, &[1., 1., 1., -1.])
        .map(|v| Complex64::from(v * std::f64::consts::FRAC_1_SQRT_2));
    let plan = MpsReversePlan::new(
        &[[0, 1], [2, 3]],
        &[
            MpsReverseGate::One(0, h.clone()),
            MpsReverseGate::One(2, h),
            MpsReverseGate::Cz(0, 2),
            MpsReverseGate::Ry(0),
        ],
        &[LocalPauliTerm::Two(0, Pauli::Z, 2, Pauli::Z)],
        &[1.],
        0.,
    )
    .unwrap();
    assert!(plan.uses_deferred(&[0.]));
    let (energy, gradient) = plan.evaluate(&[0.]).unwrap();
    // The two-node graph state has <ZZ> = 0 and <XZ> = 1.
    assert!(energy.abs() < 1e-14);
    assert!((gradient[0] + 1.).abs() < 1e-14);
}
