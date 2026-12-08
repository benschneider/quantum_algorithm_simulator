use super::{circuit, ANGLES};
use crate::{app::QCSimApp, messages::Message};
use quantsim_core::circuit::Circuit;

// Decimal angles from the source at f64 precision, before the gate API's f32 conversion.
fn published_bonds() -> Vec<(f64, f64)> {
    let mut bonds = vec![];
    for row in ANGLES.lines() {
        let values: Vec<f64> = row.split_whitespace().map(|v| v.parse().unwrap()).collect();
        assert_eq!(values[..2], [0.0, 0.0]); // both final Rz layers are identities
        if values.len() == 4 {
            bonds.push((values[2], values[3]));
        }
    }
    bonds
}

// CNOT · Rz(a) · CNOT adds a ZZ rotation of angle a. At the end of
// step 11 all terms commute and the population of each basis state is equal.
// The H at step 12 turns the measured Z into X. Flipping this spin in the
// diagonal state changes its phase by the on-site angle plus a signed angle
// from each neighbor. Averaging the signs yields the two cosine factors.
// The second H at step 14 undoes the first (the intervening Rz is zero).
fn reference(bonds: &[(f64, f64)], wire: usize, step: usize) -> f64 {
    match step {
        0 => 0.0,
        12 | 13 => {
            let (left, target) = wire
                .checked_sub(1)
                .and_then(|q| bonds.get(q).copied())
                .unwrap_or_default();
            let right = bonds.get(wire).map_or(0.0, |&(a, _)| a);
            (1.0 - (right + 2.0 * target).cos() * left.cos() * right.cos()) / 2.0
        }
        _ => 0.5,
    }
}

#[test]
fn closed_form_spin_probabilities_agree_with_dense_short_chains() {
    let source = circuit();
    let bonds = published_bonds();
    // For each test chain, keep complete bond blocks only, including their
    // single-wire rotations. This preserves even the exceptional last bond.
    for start in [0, 308, 994] {
        const N: usize = 6;
        let mut short = Circuit::new(N);
        short.steps = source
            .steps
            .iter()
            .enumerate()
            .map(|(col, ops)| {
                ops.iter()
                    .filter_map(|op| {
                        let q = op.qubits[0] as usize;
                        if !(start..start + N).contains(&q) {
                            return None;
                        }
                        if (1..=10).contains(&col) {
                            let parity = usize::from(col > 5);
                            let pair_start = if q % 2 == parity {
                                Some(q)
                            } else {
                                q.checked_sub(1)
                            };
                            if !pair_start.is_some_and(|q| q >= start && q + 1 < start + N) {
                                return None;
                            }
                        }
                        let mut op = op.clone();
                        for target in &mut op.qubits {
                            *target -= start as u32;
                        }
                        Some(op)
                    })
                    .collect()
            })
            .collect();
        for step in 0..=15 {
            let state = short.run_readout_prefix(step).final_state_vector.unwrap();
            for q in 0..N {
                let p: f64 = state
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| i & (1 << q) != 0)
                    .map(|(_, z)| f64::from(z.norm_sqr()))
                    .sum();
                let analytic = reference(&bonds[start..start + N - 1], q, step);
                assert!(
                    (p - analytic).abs() < 2e-6,
                    "q{q} step {step}: {p} vs {analytic}"
                );
            }
        }
    }
}

#[test]
fn walkthrough_compares_every_computed_wire_against_the_closed_form() {
    use quantsim_core::circuit::CircuitData;
    let bonds = published_bonds();
    let editor_bonds: Vec<_> = bonds
        .iter()
        .map(|&(a, b)| (f64::from(a as f32), f64::from(b as f32)))
        .collect();
    let mut app = QCSimApp::default();
    let data: CircuitData = circuit().into();
    app.handle_message(Message::UpdateCircuitFromJson(
        serde_json::to_string(&data).unwrap(),
    ));
    let mut at_180_kib = Vec::new();
    for kib in [1_u64, 180, 578] {
        app.handle_message(Message::SetWalkthroughBudgetKiB(Some(kib)));
        let mut largest: f64 = 0.0;
        let mut largest_connected: f64 = 0.0;
        let mut largest_connected_rounded: f64 = 0.0;
        let mut count = 0;
        let mut connected = 0;
        for step in 0..=15 {
            app.handle_message(Message::ReadInspectorStep(step));
            let readout = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(readout.wire_one.len(), 1000);
            let required = readout
                .required_bytes
                .expect("published nearest-neighbor circuit");
            let connected_group = step >= 9;
            let via_cone = connected_group && kib == 1;
            assert_eq!(readout.budget_bytes, kib * 1024);
            assert!(required <= kib * 1024, "step {step}: {required} bytes");
            assert_eq!(readout.first_skipped_step, None);
            assert_eq!(readout.cone_wires, if via_cone { 1000 } else { 0 });
            assert_eq!(
                readout.mps_wires,
                if connected_group && !via_cone {
                    1000
                } else {
                    0
                }
            );
            if matches!(step, 0 | 1 | 4 | 9 | 11 | 15) {
                println!(
                    "  step {step}: {required} workspace bytes, {} MPS wires, {} cone wires",
                    readout.mps_wires, readout.cone_wires
                );
            }
            for (wire, p) in readout.wire_one.iter().enumerate() {
                let p = p.unwrap_or_else(|| panic!("? at {kib} KiB, q{wire}, step {step}"));
                if kib == 180 {
                    at_180_kib.push(p.to_bits());
                } else if kib == 578 {
                    assert_eq!(p.to_bits(), at_180_kib[count], "q{wire} step {step}");
                }
                let error = (p - reference(&bonds, wire, step)).abs();
                assert!(
                    error < 2e-6,
                    "{kib} KiB, q{wire} step {step}: abs error {error}"
                );
                largest = largest.max(error);
                count += 1;
                if step >= 9 {
                    largest_connected = largest_connected.max(error);
                    let rounded_error = (p - reference(&editor_bonds, wire, step)).abs();
                    largest_connected_rounded = largest_connected_rounded.max(rounded_error);
                    let tolerance = if via_cone { 2e-6 } else { 1e-10 };
                    assert!(
                        rounded_error < tolerance,
                        "q{wire} step {step}: {rounded_error}"
                    );
                    connected += 1;
                }
            }
        }
        println!("{kib} KiB: {count}/16000 probabilities; max abs error {largest:.9e}. Steps 9–15: {connected}/7000; max against published angles {largest_connected:.9e}, max against editor angles {largest_connected_rounded:.9e}");
    }
}
