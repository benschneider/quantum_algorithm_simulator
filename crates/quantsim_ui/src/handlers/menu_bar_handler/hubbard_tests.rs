use crate::{messages::Message, QCSimApp};
use nalgebra::Complex;
use quantsim_core::circuit::Circuit;

#[test]
fn hubbard_template_shows_the_repulsion_signal_then_skips_the_joined_chain() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("hubbard_dimer_quench.json".into()));
    assert_eq!(app.state.ui_state.active_walkthrough_budget(), Some(1024));
    for step in [1, 5, 6, 10, 11, 14] {
        app.handle_message(Message::SelectTimestep(step));
        assert_eq!(app.state.ui_state.error_message, None);
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.wire_one.len(), 32);
        if step > 10 {
            assert_eq!(trace.first_skipped_step, Some(11));
            assert_eq!(trace.required_bytes, Some(128_u64 << 30));
            assert!(trace.wire_one.iter().all(Option::is_none));
        } else {
            for (wire, &value) in trace.wire_one.iter().enumerate() {
                let left = match step {
                    1 => 1.,
                    10 => 0.25,
                    _ => 0.5,
                };
                let expected = if wire % 2 == 0 { left } else { 1. - left };
                assert!(
                    (value.unwrap() - expected).abs() < 2e-6,
                    "step {step}, q{wire}"
                );
            }
        }
    }
    for wire in [0, 1] {
        app.handle_message(Message::DeleteGate(wire, 5));
    }
    app.handle_message(Message::SelectTimestep(10));
    let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
    for (wire, expected) in [(0, 0.), (1, 1.), (16, 0.), (17, 1.), (2, 0.25)] {
        assert!((trace.wire_one[wire].unwrap() - expected).abs() < 2e-6);
    }
}

#[test]
fn hubbard_pulses_match_four_site_occupation_basis_evolution() {
    // Restrict the actual template to its first four sites, ordered by spin.
    let full = quantsim_core::circuits::load_template("hubbard_dimer_quench").unwrap();
    let mut small = Circuit::new(8);
    for column in full.steps {
        let mut ops = Vec::new();
        for mut op in column {
            if op.qubits.iter().all(|q| q % 16 < 4) {
                for q in &mut op.qubits {
                    *q = (*q / 16) * 4 + *q % 16;
                }
                ops.push(op);
            }
        }
        small.steps.push(ops);
    }

    let mut psi = [Complex::<f64>::default(); 256];
    psi[0b0101_0101] = 1.0.into();
    for step in [1, 5, 6, 10, 14] {
        if step == 6 {
            // exp(-i U dt n_up n_down) at each occupied pair.
            for (s, amplitude) in psi.iter_mut().enumerate() {
                let pairs = ((s & 15) & (s >> 4)).count_ones();
                *amplitude *=
                    Complex::from_polar(1., -std::f64::consts::FRAC_PI_3 * f64::from(pairs));
            }
        } else if step != 1 {
            // exp(+i pi/4 (a†b + b†a)) on adjacent modes in each spin sector.
            let bonds: &[usize] = if step == 14 { &[1, 5] } else { &[0, 2, 4, 6] };
            for &a in bonds {
                let mask = 3 << a;
                for s in 0..psi.len() {
                    if (s & mask) == 1 << a {
                        let other = s ^ mask;
                        let (left, right) = (psi[s], psi[other]);
                        let i = Complex::<f64>::i();
                        psi[s] = (left + i * right) * std::f64::consts::FRAC_1_SQRT_2;
                        psi[other] = (right + i * left) * std::f64::consts::FRAC_1_SQRT_2;
                    }
                }
            }
        }
        let result = small.run_prefix(step, &Default::default());
        assert!(result.diagnostics.is_empty());
        for (s, (actual, expected)) in result
            .final_state_vector
            .unwrap()
            .iter()
            .zip(&psi)
            .enumerate()
        {
            let actual = Complex::new(f64::from(actual.re), f64::from(actual.im));
            assert!((actual - expected).norm() < 2e-6, "step {step}, basis {s}");
        }
    }
}
