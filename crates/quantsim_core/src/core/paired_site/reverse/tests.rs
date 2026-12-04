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
