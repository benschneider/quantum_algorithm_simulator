use crate::{messages::Message, QCSimApp};
use nalgebra::Complex;
use quantsim_core::circuit::Circuit;

// At a pulse boundary the two spins have equal site occupations. The first CX
// inside a hopping block puts the right wire into odd-parity coordinates.
fn expected_wire_one(step: usize, wire: usize) -> f64 {
    let site = wire % 16;
    let (left, right) = match step {
        0 => (0., 0.),
        1 => (1., 0.),
        2 => (1., 1.),
        3 | 4 | 7 => (0.5, 1.),
        5 | 6 => (0.5, 0.5),
        8 | 9 => (0.25, 1.),
        10 => (0.25, 0.75),
        11..=14 => {
            // End sites are outside the final pulse. On an interior link the
            // independent occupations before the pulse are 3/4 (odd site)
            // and 1/4 (even site), giving odd parity 5/8. The balanced hop
            // averages these occupations because the dimers share no coherence.
            return match (site, step) {
                (0, _) => 0.25,
                (15, _) => 0.75,
                (_, 14) => 0.5,
                _ if site % 2 == 0 => 0.625,
                (_, 11) => 0.75,
                _ => 0.5,
            };
        }
        _ => unreachable!(),
    };
    if site % 2 == 0 {
        left
    } else {
        right
    }
}

#[test]
fn hubbard_template_reads_all_steps_at_default_and_large_budgets() {
    let mut app = QCSimApp::default();
    app.handle_message(Message::LoadTemplate("hubbard_dimer_quench.json".into()));
    assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), Some(1024 * 1024));
    for kib in [1024, 10 * 1024 * 1024, 8, 1] {
        app.handle_message(Message::SetWalkthroughBudgetKiB(Some(kib)));
        for step in 0..=14 {
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(trace.wire_one.len(), 32);
            let known = trace.wire_one.iter().flatten().count();
            if step >= 11 {
                assert_eq!(trace.required_bytes, Some(8 * 1024));
                assert_eq!(trace.cone_wires, known);
            }
            if kib == 1 && step >= 11 {
                assert_eq!(known, if step == 11 { 18 } else { 4 });
                for q in [0, 15, 16, 31] {
                    assert!(
                        trace.wire_one[q].is_some(),
                        "missing endpoint q{q} at step {step}"
                    );
                }
            } else {
                assert_eq!(known, 32, "missing readouts at step {step} under {kib} KiB");
                assert_eq!(trace.first_skipped_step, None);
            }
            for (wire, &value) in trace.wire_one.iter().enumerate() {
                if let Some(p) = value {
                    let expected = expected_wire_one(step, wire);
                    assert!(
                        (p - expected).abs() < 2e-6,
                        "step {step}, q{wire}: {p} vs {expected}"
                    );
                }
            }
        }
    }
    app.handle_message(Message::SetWalkthroughBudgetKiB(Some(1024)));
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
    for step in 0..=14 {
        let result = small.run_prefix(step, &Default::default());
        assert!(result.diagnostics.is_empty());
        for wire in 0..8 {
            let site = wire % 4;
            let full_wire = if site == 3 { 15 } else { site } + (wire / 4) * 16;
            let p: f64 = result
                .final_probabilities
                .iter()
                .enumerate()
                .filter(|(index, _)| index & (1 << wire) != 0)
                .map(|(_, &p)| f64::from(p))
                .sum();
            assert!(
                (p - expected_wire_one(step, full_wire)).abs() < 2e-6,
                "step {step}, q{wire}"
            );
        }
        if !matches!(step, 1 | 5 | 6 | 10 | 14) {
            continue;
        }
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
