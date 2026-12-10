use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation, QubitPrep},
};
use std::f64::consts::{FRAC_PI_2, PI};

// Each right-hand value is the same rotation as the authored f32 exponent.
const EXPONENTS: &[(f32, f64)] = &[
    (0.375, 0.375),
    (1_048_576.0 + 0.375, 0.375),
    (-1_048_576.0 - 0.375, -0.375),
    (16_777_215.0, 1.0),
    (16_777_216.0, 0.0),
    (f32::MAX, 0.0),
    (-f32::MAX, 0.0),
];

fn check_column(gate: &Gate, wires: &[u32], params: &[f32], input: usize, expected: &[Complex64]) {
    let n = expected.len().ilog2() as usize;
    let mut circuit = Circuit::new(n);
    circuit.initial_preps = (0..n)
        .map(|wire| (input & (1 << wire) != 0).then_some(QubitPrep::One))
        .collect();
    circuit.steps = vec![vec![Operation::new(
        gate.clone(),
        wires.to_vec(),
        params.to_vec(),
    )]];
    let result = circuit.run_prefix(1, &Default::default());
    assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
    let actual = result.final_state_vector.unwrap();
    assert_eq!(actual.len(), expected.len());
    for (index, (actual, expected)) in actual.iter().zip(expected).enumerate() {
        let actual = Complex64::new(actual.re.into(), actual.im.into());
        if *expected == Complex64::ONE {
            assert_eq!(
                actual, *expected,
                "{gate:?} input {input}, params {params:?}"
            );
        }
        assert!((actual - expected).norm() < 1e-7,
            "{gate:?} wires {wires:?}, params {params:?}, input {input}, output {index}: {actual} vs {expected}");
    }
}

#[test]
fn dense_equatorial_powers_preserve_control_order_phase_and_periodicity() {
    for (gate, wires, axis_turns) in [
        (Gate::XPow, &[0][..], 0.0),
        (Gate::YPow, &[0], 0.5),
        (Gate::CXPow, &[0, 1], 0.0),
        (Gate::CXPow, &[1, 0], 0.0),
        (Gate::CYPow, &[0, 1], 0.5),
        (Gate::CYPow, &[1, 0], 0.5),
        (Gate::PhasedXPow, &[0], 0.25),
    ] {
        let target_bit = 1 << wires[wires.len() - 1];
        for &(exponent, reduced) in EXPONENTS {
            let params = if gate == Gate::PhasedXPow {
                vec![1_048_576.0 + 0.25, exponent]
            } else {
                vec![exponent]
            };
            let half_angle = FRAC_PI_2 * reduced;
            let phase = Complex64::from_polar(1.0, half_angle);
            for input in 0..(1 << wires.len()) {
                let mut expected = vec![Complex64::ZERO; 1 << wires.len()];
                if wires.len() == 2 && input & (1 << wires[0]) == 0 {
                    expected[input] = Complex64::ONE;
                } else {
                    // Rotate about cos(a)X + sin(a)Y and restore the eigen-gate phase.
                    let direction = if input & target_bit == 0 { 1.0 } else { -1.0 };
                    let axis = Complex64::from_polar(1.0, direction * PI * axis_turns);
                    expected[input] = phase * half_angle.cos();
                    expected[input ^ target_bit] = -Complex64::I * phase * half_angle.sin() * axis;
                }
                check_column(&gate, wires, &params, input, &expected);
            }
        }
    }
}

#[test]
fn dense_diagonal_powers_preserve_the_relative_phase_on_the_all_one_branch() {
    for (gate, wires) in [
        (Gate::ZPow, &[0][..]),
        (Gate::CZPow, &[1, 0]),
        (Gate::CCZPow, &[1, 0, 2]),
    ] {
        let size = 1 << wires.len();
        for &(exponent, reduced) in EXPONENTS {
            for input in 0..size {
                let mut expected = vec![Complex64::ZERO; size];
                expected[input] = if input == size - 1 {
                    Complex64::from_polar(1.0, PI * reduced)
                } else {
                    Complex64::ONE
                };
                check_column(&gate, wires, &[exponent], input, &expected);
            }
        }
    }
}
