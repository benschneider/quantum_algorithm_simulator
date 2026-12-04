use super::*;
use crate::core::paired_site::Pauli;

// Independent dense reference in logical wire order for this diagonal-gate fixture.
fn dense_energy(
    gates: &[MpsReverseGate],
    angles: &[f64],
    observable: &[(LocalPauliTerm, f64)],
    constant: f64,
) -> f64 {
    let mut ket = [Complex64::ZERO; 64];
    ket[0] = Complex64::ONE;
    let mut rotations = angles.iter();
    for gate in gates {
        match gate {
            MpsReverseGate::Ry(q) => {
                let (s, c) = (0.5 * rotations.next().unwrap()).sin_cos();
                let stride = 1 << q;
                for pair in ket.chunks_exact_mut(2 * stride) {
                    let (zeros, ones) = pair.split_at_mut(stride);
                    for (lo, hi) in zeros.iter_mut().zip(ones) {
                        (*lo, *hi) = (c * *lo - s * *hi, s * *lo + c * *hi);
                    }
                }
            }
            gate => {
                for (address, value) in ket.iter_mut().enumerate() {
                    let bit = |q: usize| (address >> q) & 1;
                    match gate {
                        MpsReverseGate::One(q, matrix) => *value *= matrix[(bit(*q), bit(*q))],
                        MpsReverseGate::Two(a, b, matrix) => {
                            let i = 2 * bit(*a) + bit(*b);
                            *value *= matrix[(i, i)];
                        }
                        MpsReverseGate::Cz(a, b) if bit(*a) & bit(*b) == 1 => *value = -*value,
                        _ => {}
                    }
                }
            }
        }
    }
    assert!(rotations.next().is_none());
    let mut energy = constant;
    for &(term, weight) in observable {
        for (address, amplitude) in ket.iter().enumerate() {
            let mut out = address;
            let mut phase = Complex64::ONE;
            let mut apply = |q: usize, op| {
                let sign = if address & (1usize << q) == 0 {
                    1.
                } else {
                    -1.
                };
                match op {
                    Pauli::Z => phase *= sign,
                    Pauli::X => out ^= 1usize << q,
                    Pauli::Y => {
                        phase *= Complex64::I * sign;
                        out ^= 1usize << q;
                    }
                }
            };
            match term {
                LocalPauliTerm::One(q, p) => apply(q, p),
                LocalPauliTerm::Two(a, p, b, r) => {
                    apply(a, p);
                    apply(b, r);
                }
            }
            energy += weight * (ket[out].conj() * phase * amplitude).re;
        }
    }
    energy
}

#[test]
fn one_and_two_angles_match_dense_shifts_at_every_parameter_slot() {
    use LocalPauliTerm::{One, Two};
    use MpsReverseGate::{Cz, One as Gate, Ry, Two as Pair};
    use Pauli::{X, Y, Z};
    let layout = [[5, 2], [1, 4], [3, 0]];
    let phase = |radians: &[f64]| {
        Matrix::from_diagonal(&nalgebra::DVector::from_iterator(
            radians.len(),
            radians.iter().map(|&r| Complex64::from_polar(1., r)),
        ))
    };
    let pair = phase(&[0.37, -0.83, 0.52, 1.16]);
    let gates = [
        Ry(5),
        Ry(4),
        Gate(4, phase(&[-1.1, 0.41])),
        Ry(0),
        Pair(4, 2, pair.clone()),
        Ry(4),
        Ry(4),
        Ry(2),
        Cz(4, 0),
        Pair(4, 1, pair),
        Ry(1),
        Ry(4),
        Ry(0),
    ];
    let observable = [
        (One(5, X), 0.47),
        (One(2, Y), 0.31),
        (One(4, Z), -0.29),
        (Two(2, X, 4, Y), 0.61),
        (Two(2, Y, 4, X), -0.43),
        (Two(0, Z, 4, Y), -1.1),
        (Two(4, Z, 2, X), -0.36),
        (Two(1, Y, 4, Y), 0.3),
        (Two(1, X, 4, X), 0.27),
        (Two(0, Z, 4, Z), 0.82),
    ];
    let (terms, weights): (Vec<_>, Vec<_>) = observable.iter().copied().unzip();
    let constant = -0.73;
    let plan = MpsReversePlan::new(&layout, &gates, &terms, &weights, constant).unwrap();
    let energy = |p: &[f64]| dense_energy(&gates, p, &observable, constant);
    let mut cases = Vec::new();
    let angles = [
        -0.41,
        1.2,
        0.2,
        -2.3,
        0.6,
        std::f64::consts::PI,
        1.7,
        0.001,
        -0.93,
    ];
    for (i, angle) in angles.iter().copied().enumerate() {
        let mut point = [0.; 9];
        point[i] = angle;
        cases.push(point);
        // Every pair of slots, including repeated rotations on one wire and
        // distant wires with a spectator between them.
        for (j, other) in angles.iter().copied().enumerate().skip(i + 1) {
            let mut pair = point;
            pair[j] = other;
            cases.push(pair);
        }
    }
    // Exercise the general path with three distinct active wires.
    cases.push([0., 0.75, -0.35, 0., 0., 0.8, 0., 0., 0.]);
    for p in cases {
        let (actual_energy, gradient) = plan.evaluate(&p).unwrap();
        assert!(
            (actual_energy - energy(&p)).abs() < 4e-14,
            "energy at {p:?}"
        );
        assert_eq!(gradient.len(), p.len());
        for (j, g) in gradient.iter().enumerate() {
            let mut shifted = p;
            shifted[j] += std::f64::consts::FRAC_PI_2;
            let plus = energy(&shifted);
            shifted[j] = p[j] - std::f64::consts::FRAC_PI_2;
            let expected = (plus - energy(&shifted)) / 2.;
            assert!(
                (g - expected).abs() < 4e-14,
                "angles {p:?}, derivative {j}: got {g}, expected {expected}"
            );
        }
    }
}

#[test]
fn one_angle_resolves_a_tiny_rotation_and_respects_fixed_mixing() {
    use MpsReverseGate::{Ry, Two};
    let layout = [[1, 0]];
    let z = [LocalPauliTerm::One(1, Pauli::Z)];
    let theta = 1e-16;
    let plan = MpsReversePlan::new(&layout, &[Ry(1), Ry(1)], &z, &[1.], 0.).unwrap();
    let (_, gradient) = plan.evaluate(&[theta, -0.]).unwrap();
    for g in gradient {
        assert!((g + theta).abs() < 1e-30);
    }
    // SWAP preserves excitation number, but moves it to the other wire.
    let mut swap = Matrix::identity(4, 4);
    swap.swap_rows(1, 2);
    let plan = MpsReversePlan::new(&layout, &[Ry(0), Two(0, 1, swap)], &z, &[1.], 0.).unwrap();
    let angle = -0.61_f64;
    let (energy, gradient) = plan.evaluate(&[angle]).unwrap();
    assert!((energy - angle.cos()).abs() < 1e-14);
    assert!((gradient[0] + angle.sin()).abs() < 1e-14);
}

#[test]
fn a_spectator_energy_offset_does_not_mask_the_active_gradient() {
    let plan = MpsReversePlan::new(
        &[[0, 1]],
        &[MpsReverseGate::Ry(1), MpsReverseGate::Ry(0)],
        &[
            LocalPauliTerm::One(1, Pauli::Z),
            LocalPauliTerm::One(0, Pauli::Z),
        ],
        &[1e16, 1.],
        0.,
    )
    .unwrap();
    let theta = 0.37_f64;
    let (_, gradient) = plan.evaluate(&[0., theta]).unwrap();
    assert_eq!(gradient[0], 0.);
    assert!((gradient[1] + theta.sin()).abs() < 1e-14);
}

#[test]
fn two_active_rotations_keep_small_gradients_with_a_large_spectator_term() {
    use MpsReverseGate::{Cz, Ry};
    let plan = MpsReversePlan::new(
        &[[0, 1], [2, 3]],
        &[Ry(1), Ry(0), Ry(2), Cz(0, 2), Ry(0)],
        &[
            LocalPauliTerm::One(1, Pauli::Z),
            LocalPauliTerm::One(0, Pauli::Z),
            LocalPauliTerm::One(2, Pauli::Z),
        ],
        &[1e16, 1., -0.75],
        0.,
    )
    .unwrap();
    let (a, b) = (0.37_f64, -0.82_f64);
    let (_, gradients) = plan.evaluate(&[0., a, b, 0.]).unwrap();
    // The final Ry reads X on wire 0 after CZ, hence the extra cos(b).
    let expected = [0., -a.sin(), 0.75 * b.sin(), -a.sin() * b.cos()];
    for (actual, target) in gradients.iter().zip(expected) {
        assert!(
            (actual - target).abs() < 1e-14,
            "got {actual}, expected {target}"
        );
    }
}
