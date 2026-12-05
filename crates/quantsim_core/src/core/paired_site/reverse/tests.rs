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
    assert!(plan.vacuum_elements.is_none());
    let (energy, gradient) = plan.evaluate(&[0.]).unwrap();
    // The two-node graph state has <ZZ> = 0 and <XZ> = 1.
    assert!(energy.abs() < 1e-14);
    assert!((gradient[0] + 1.).abs() < 1e-14);
}

#[test]
fn vacuum_gradients_follow_complex_hopping_and_pauli_phases() {
    use LocalPauliTerm::{One, Two};
    use MpsReverseGate::{Cz, One as Gate, Ry, Two as Pair};
    use Pauli::{X, Y, Z};
    let layout = [[3, 1], [2, 0]];
    let mut hop = Matrix::identity(4, 4);
    let (s, c) = 0.42_f64.sin_cos();
    hop[(1, 1)] = c.into();
    hop[(2, 2)] = c.into();
    let off_diagonal = Complex64::from_polar(s, -0.62);
    hop[(1, 2)] = off_diagonal;
    hop[(2, 1)] = -off_diagonal.conj();
    hop *= Complex64::from_polar(1., 0.73);
    let mut phase = Matrix::identity(2, 2);
    phase[(0, 0)] = Complex64::I;
    let gates = [
        Ry(0),
        Ry(2),
        Pair(0, 2, hop.clone()),
        Ry(0),
        Gate(2, phase),
        Pair(2, 3, hop),
        Cz(1, 0),
        Ry(1),
        Ry(1),
        Ry(3),
    ];
    let terms = [
        One(0, Y),
        Two(2, Z, 0, X),
        Two(2, Y, 3, Z),
        Two(1, X, 3, Z),
        Two(1, Y, 0, X),
        Two(1, Z, 3, Z),
    ];
    let mut plan = MpsReversePlan::new(
        &layout,
        &gates,
        &terms,
        &[0.3, -0.7, 0.2, 0.6, 0.8, -1.25],
        0.25,
    )
    .unwrap();
    assert!(plan.vacuum_elements.is_some());
    let angles = [0.; 6];
    let (energy, gradient) = plan.evaluate(&angles).unwrap();
    assert_eq!(energy, -1.);
    // Compare each independent slot with two full MPS energy evaluations.
    plan.vacuum_elements = None;
    for (index, actual) in gradient.iter().enumerate() {
        let mut shifted = angles;
        shifted[index] = std::f64::consts::FRAC_PI_2;
        let plus = plan.evaluate(&shifted).unwrap().0;
        shifted[index] = -std::f64::consts::FRAC_PI_2;
        let minus = plan.evaluate(&shifted).unwrap().0;
        assert!((actual - (plus - minus) / 2.).abs() < 5e-14);
    }
}

#[test]
fn vacuum_shortcut_requires_exact_zeros_in_parameters_and_gates() {
    let layout = [[0, 1]];
    let terms = [LocalPauliTerm::One(0, Pauli::Z)];
    let plan = MpsReversePlan::new(&layout, &[MpsReverseGate::Ry(0)], &terms, &[1.], 0.).unwrap();
    let theta = 1e-16;
    let (_, g) = plan.evaluate(&[theta]).unwrap();
    assert!((g[0] + theta).abs() < 1e-30);

    let fixed = MpsReverseGate::One(0, ry(theta, false));
    let plan =
        MpsReversePlan::new(&layout, &[fixed, MpsReverseGate::Ry(0)], &terms, &[1.], 0.).unwrap();
    assert!(plan.vacuum_elements.is_none());
}

#[test]
fn reused_plan_keeps_sparse_points_cheap_and_discovers_local_observables_on_demand() {
    use MpsReverseGate::{Cz, Ry};
    let n = 32;
    let layout: Vec<_> = (0..n).step_by(2).map(|w| [w, w + 1]).collect();
    let mut gates: Vec<_> = (0..n).map(Ry).collect();
    for i in 0..layout.len() - 1 {
        gates.push(Cz(2 * i, 2 * i + 2));
    }
    let terms: Vec<_> = (0..n).map(|w| LocalPauliTerm::One(w, Pauli::X)).collect();
    let plan = MpsReversePlan::new(&layout, &gates, &terms, &vec![1.; n], 0.).unwrap();
    let mut p = vec![0.; n];
    assert_eq!(plan.evaluation_method(&p), Ok("vacuum"));
    p[0] = 0.5;
    assert_eq!(plan.evaluation_method(&p), Ok("one-angle"));
    p[2] = 0.25;
    assert_eq!(plan.evaluation_method(&p), Ok("active-wires"));
    let sparse = plan.evaluate(&p).unwrap();
    assert!(plan.cones.get().is_none());
    let dense = vec![0.37; n];
    assert_eq!(plan.evaluation_method(&dense), Ok("observable-cones"));
    let (expected, dg) = plan.evaluate_canonical(&dense).unwrap();
    let (energy, grad) = plan.evaluate(&dense).unwrap();
    assert!((energy - expected).abs() < 1e-12);
    for (g, reference) in grad.iter().zip(dg) {
        assert!((g - reference).abs() < 1e-12);
    }
    assert_eq!(plan.evaluate(&p).unwrap(), sparse);
    assert!(plan.evaluation_method(&[f64::NAN; 32]).is_err());
}
