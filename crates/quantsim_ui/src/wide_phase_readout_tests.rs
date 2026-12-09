use crate::{messages::Message, QCSimApp};
use nalgebra::Complex;
use quantsim_core::BasisIndex;

const FIXTURE: &str = include_str!("../tests/data/phase-register-152.json");
const WIRES: usize = 152;
const MIB: u64 = 1 << 20;

fn editor(final_h_wires: &[usize]) -> QCSimApp {
    let mut input: serde_json::Value = serde_json::from_str(FIXTURE).unwrap();
    for &wire in final_h_wires {
        input["steps"]
            .as_array_mut()
            .unwrap()
            .push(serde_json::json!([{"id":"H","qubits":[wire]}]));
    }
    let mut app = QCSimApp::default();
    app.handle_message(Message::UpdateCircuitFromJson(input.to_string()));
    assert!(app.state.ui_state.error_message.is_none());
    assert_eq!(app.state.circuit_state.circuit.num_qubits, WIRES);
    assert_eq!(
        app.state.circuit_state.circuit.steps.len(),
        64 + final_h_wires.len()
    );
    app.handle_message(Message::SetGroupedBufferLimit(Some(1)));
    app
}

// Closed form from the authored gate sequence. After preparation, odd controls
// are zero. The three Toffoli targets are independent |+> spectators.
fn phase_amplitude(address: &BasisIndex, depth: usize) -> Complex<f64> {
    if (1..WIRES as u64).step_by(2).any(|q| address.bit(q)) {
        return Complex::ZERO;
    }
    let mut phase = 0.0;
    for i in 0..15 {
        let q = i as u64;
        if depth >= 2 + 2 * i && address.bit(4 * q) && address.bit(4 * q + 40) {
            phase += f64::from(0.35_f32);
        }
        if depth >= 32 + 2 * i && address.bit(2 * q) {
            phase += std::f64::consts::PI * f64::from(0.7_f32);
        }
        if depth >= 33 + 2 * i && address.bit(2 * q) && address.bit(2 * q + 2) {
            phase += 0.25;
        }
    }
    Complex::from_polar(2f64.powi(-38), phase)
}

fn reference_amplitude(address: &BasisIndex, depth: usize) -> Complex<f64> {
    if depth <= 64 {
        return phase_amplitude(address, depth);
    }
    let mut flipped = address.clone();
    flipped.set_bit(0, !address.bit(0));
    let sign = if address.bit(0) { -1.0 } else { 1.0 };
    (phase_amplitude(&flipped, 64) + phase_amplitude(address, 64) * sign)
        * std::f64::consts::FRAC_1_SQRT_2
}

fn wire_one(wire: usize, depth: usize) -> f64 {
    if depth == 65 && wire == 0 {
        // Average (1 − cos Δφ)/2 over the four equally likely q2,q40 assignments.
        let phase = std::f64::consts::PI * f64::from(0.7_f32);
        return [0.0, 0.25, f64::from(0.35_f32), 0.25 + f64::from(0.35_f32)]
            .iter()
            .map(|&offset| (1.0 - (phase + offset).cos()) / 8.)
            .sum();
    }
    if depth > 0 && wire % 2 == 0 {
        0.5
    } else {
        0.0
    }
}

fn addresses() -> Vec<BasisIndex> {
    let mut rng = 311_u64;
    let mut cases = Vec::new();
    for i in 0..128 {
        let mut address = BasisIndex::ZERO;
        for wire in (0..WIRES as u64).step_by(2) {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            address.set_bit(wire, i == 1 || (i > 1 && rng & 1 != 0));
        }
        cases.push(address.clone());
        address.set_bit(2 * (i % 76) + 1, true);
        cases.push(address);
    }
    cases
}

#[test]
fn wide_phase_editor_matches_complex_amplitudes_and_wire_marginals_through_interference() {
    let cases = addresses();
    let mut worst_scaled_error = 0.0_f64;
    for extra_h in [false, true] {
        let mut app = editor(if extra_h { &[0] } else { &[] });
        let depth = app.state.circuit_state.circuit.steps.len();
        let estimate = app.state.estimated_run_buffer_bytes().unwrap();
        assert!(
            estimate <= MIB,
            "Full Run estimate at step {depth}: {estimate} bytes"
        );
        // The ordinary Full Run has a 1 MiB grouped allocation limit as a safety net.
        // Exercise the original crossover while scrubbing, then use the actual Run control.
        let earlier = if extra_h {
            &[][..]
        } else {
            &[1, 31, 55, 56, 57, 61, 62, 63][..]
        };
        for step in earlier.iter().copied().chain([depth]) {
            app.handle_message(if step == depth {
                Message::RunSimulation
            } else {
                Message::SelectTimestep(step)
            });
            assert_eq!(app.state.ui_state.error_message, None, "step {step}");
            let readout = &app.state.simulation_state;
            assert_eq!(readout.wire_one_probabilities.len(), WIRES);
            for (wire, &observed) in readout.wire_one_probabilities.iter().enumerate() {
                assert!(
                    (observed - wire_one(wire, step)).abs() < 1e-12,
                    "step {step}, q{wire}"
                );
            }
            for address in &cases {
                let observed = readout.basis_amplitude_wide(address).unwrap();
                let expected = reference_amplitude(address, step);
                if expected == Complex::ZERO {
                    assert_eq!(observed, expected, "step {step}, address {address}");
                } else {
                    let scaled_error = (observed - expected).norm() * 2f64.powi(38);
                    assert!(
                        scaled_error < 1e-12,
                        "step {step}, address {address}: {scaled_error}"
                    );
                    worst_scaled_error = worst_scaled_error.max(scaled_error);
                }
            }
        }
        eprintln!("step {depth}, Full Run estimate {estimate} bytes, max amplitude error / 2^-38 {worst_scaled_error:e}");
    }
}

#[test]
fn inferred_routes_preserve_seeded_phase_register_readout() {
    use crate::state::simulation_state::SimulationState;

    let mut app = editor(&[]);
    // The 39-step prefix admits an inferred chain, and the 59-step prefix a
    // Clifford tableau with a diagonal suffix. Both already have a phase index.
    for step in [39, 59] {
        let index = app.state.circuit_state.circuit.monomial_readout_prefix(step).unwrap();
        let expected = SimulationState::from_monomial(index).compact_samples.unwrap();
        app.handle_message(Message::SelectTimestep(step));
        let actual = app.state.simulation_state.compact_samples.as_ref().unwrap();
        assert_eq!(actual.rows, expected.rows, "step {step}");
        assert_eq!(actual.distinct, expected.distinct, "step {step}");
    }
}

#[test]
fn wide_phase_walkthrough_reports_every_wire_at_every_step_with_one_mib() {
    let mut app = editor(&[0]);
    app.handle_message(Message::SetWalkthroughBudgetBytes(Some(MIB)));
    let mut worst_error = 0.0_f64;
    for step in 0..=65 {
        app.handle_message(if step == 65 {
            Message::RunSimulation
        } else {
            Message::SelectTimestep(step)
        });
        assert_eq!(app.state.ui_state.error_message, None, "step {step}");
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.wire_one.len(), WIRES);
        assert_eq!(trace.first_skipped_step, None, "step {step}");
        assert!(
            trace.required_bytes.unwrap() <= MIB,
            "step {step}, peak {:?}, known wires {}",
            trace.required_bytes,
            trace.wire_one.iter().flatten().count()
        );
        assert!(!app
            .state
            .circuit_state
            .walkthrough_steps
            .contains_key(&step));
        for (wire, value) in trace.wire_one.iter().enumerate() {
            let observed = value.expect("budgeted wire readout");
            let error = (observed - wire_one(wire, step)).abs();
            assert!(error < 2e-6, "step {step}, q{wire}: {observed}");
            worst_error = worst_error.max(error);
        }
        if step >= 64 {
            eprintln!("step {step}, walkthrough charge {:?} bytes, q0 {:?}, max wire error {worst_error:e}", trace.required_bytes, trace.wire_one[0]);
        }
    }
}

#[test]
fn every_reachable_phase_class_has_a_matching_full_run_amplitude() {
    use std::collections::{BTreeMap, BTreeSet};

    // With q0 held out, the phase depends only on counts of activated ZPow,
    // short CRz and long CRz gates. Keep q2 and q40 as well: they determine
    // the phase difference between the two amplitudes combined by the final H.
    let mut representatives = BTreeMap::new();
    for low in 0..1_u32 << 15 {
        // low encodes q2, q4, ..., q30. Only q2 through q28 have a ZPow.
        let local = (low & 0x3fff).count_ones();
        let short = (low & (low >> 1)).count_ones();
        let low_address = (0..15).fold(0_u128, |a, i| {
            a | (u128::from((low >> i) & 1) << (2 * i + 2))
        });
        for q40 in 0..=1_u32 {
            let mut address = low_address | (u128::from(q40) << 40);
            let mut long = 0;
            let mut save = |long, address| {
                representatives
                    .entry((local, short, long, low & 1, q40))
                    .or_insert(address);
            };
            save(long, address);
            // All other long-link endpoints are free. From all zero to all one,
            // flip them in ascending order. Each vertex has at most one earlier
            // neighbor, so the count visits every integer from zero to its maximum.
            for q in (32..=96).step_by(4).filter(|&q| q != 40) {
                if q >= 44 && (address >> (q - 40)) & 1 == 1 {
                    long += 1;
                }
                address |= 1_u128 << q;
                save(long, address);
            }
        }
    }
    for extra_h in [false, true] {
        let depth = 64 + usize::from(extra_h);
        let mut app = editor(if extra_h { &[0] } else { &[] });
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &app.state.simulation_state;
        let mut phase_counts = BTreeSet::new();
        let mut worst_error = 0.0_f64;
        for (&(local, short, long, q2, q40), &address) in &representatives {
            for q0 in 0..=1_u32 {
                let mut address = BasisIndex::from(address | u128::from(q0));
                // Exercise bits above u128 as well. Spectators preserve the phase.
                address.set_bit(150, (local + short + long) % 2 == 0);
                let expected = reference_amplitude(&address, depth);
                let observed = readout.basis_amplitude_wide(&address).unwrap();
                let error = (observed - expected).norm() * 2f64.powi(38);
                assert!(error < 1e-12, "step {depth}, address {address}: {error}");
                worst_error = worst_error.max(error);
                phase_counts.insert((local + q0, short + q0 * q2, long + q0 * q40));
            }
        }
        let classes = if extra_h {
            2 * representatives.len()
        } else {
            phase_counts.len()
        };
        assert_eq!(classes, if extra_h { 5924 } else { 1076 });
        eprintln!("step {depth}, {classes} reachable supported amplitude classes, {} representatives, max error / 2^-38 {worst_error:e}", 2 * representatives.len());
    }
}

/// Independent two-wire H⊗H matrix applied to the four input amplitudes.
fn two_h_reference(address: &BasisIndex, second: u64) -> Complex<f64> {
    let output = u8::from(address.bit(0)) | (u8::from(address.bit(second)) << 1);
    let mut input = address.clone();
    let mut amplitude = Complex::ZERO;
    for bits in 0_u8..4 {
        input.set_bit(0, bits & 1 != 0);
        input.set_bit(second, bits & 2 != 0);
        let source = phase_amplitude(&input, 64);
        if (output & bits).count_ones() % 2 == 0 {
            amplitude += source;
        } else {
            amplitude -= source;
        }
    }
    amplitude * 0.5
}

#[test]
fn two_final_h_gates_preserve_joint_interference_and_fit_one_mib() {
    // Only these spectators affect relative phase between the four predecessors.
    // All remaining phases are common factors within each interference sum.
    for (second, neighbors) in [(2, &[4, 40][..]), (6, &[2, 4, 8, 40][..])] {
        let mut app = editor(&[0, second]);
        let estimate = app.state.estimated_run_buffer_bytes().unwrap();
        assert!(estimate <= MIB, "q{second} Full Run estimate: {estimate}");
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);

        let readout = &app.state.simulation_state;
        let mut expected_joint = [0.0; 4];
        let mut observed_joint = [0.0; 4];
        let mut max_amp_error = 0.0_f64;
        let mut queries = 0;
        let spectator_cases = addresses();
        for (case, base) in spectator_cases.iter().enumerate() {
            let mut address = base.clone();
            for mask in 0..1 << neighbors.len() {
                for (i, &q) in neighbors.iter().enumerate() {
                    address.set_bit(q, mask & (1 << i) != 0);
                }
                for bits in 0..4 {
                    address.set_bit(0, bits & 1 != 0);
                    address.set_bit(second as u64, bits & 2 != 0);
                    let expected = two_h_reference(&address, second as u64);
                    let observed = readout.basis_amplitude_wide(&address).unwrap();
                    if expected == Complex::ZERO {
                        assert_eq!(
                            observed, expected,
                            "q{second}, unsupported address {address}"
                        );
                    }
                    let error = (observed - expected).norm();
                    assert!(
                        error * 2.0_f64.powi(38) < 1e-12,
                        "q{second}, {address}: {error:e}"
                    );
                    max_amp_error = max_amp_error.max(error);
                    queries += 1;
                    if case == 0 {
                        // Integrate out the other (74 - neighbors.len()) uniform
                        // spectator bits. They can affect only the common phase.
                        let multiplicity = 2.0_f64.powi(74 - neighbors.len() as i32);
                        expected_joint[bits] += expected.norm_sqr() * multiplicity;
                        observed_joint[bits] += observed.norm_sqr() * multiplicity;
                    }
                }
            }
        }
        assert!((expected_joint.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        for (expected, observed) in expected_joint.iter().zip(observed_joint) {
            assert!((expected - observed).abs() < 1e-12);
        }
        let first_p = expected_joint[1] + expected_joint[3];
        let second_p = expected_joint[2] + expected_joint[3];
        let connected = expected_joint[3] - first_p * second_p;
        if second == 2 {
            assert!(connected > 0.002);
        } else {
            assert!(connected.abs() < 1e-12);
        }
        let expected_wire = |q: usize| match q {
            0 => first_p,
            q if q == second => second_p,
            q => wire_one(q, 64),
        };
        assert_eq!(readout.wire_one_probabilities.len(), WIRES);
        let mut max_wire_error = 0.0_f64;
        let mut check_wire = |q, p: f64| {
            let error = (p - expected_wire(q)).abs();
            assert!(
                error < 1e-12,
                "second H on q{second}, measuring q{q}: {error:e}"
            );
            max_wire_error = max_wire_error.max(error);
        };
        for (q, &p) in readout.wire_one_probabilities.iter().enumerate() {
            check_wire(q, p);
        }
        app.handle_message(Message::SetWalkthroughBudgetBytes(Some(MIB)));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let trace = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(trace.wire_one.len(), WIRES);
        assert_eq!(trace.first_skipped_step, None);
        assert_eq!(trace.monomial_wires, WIRES);
        let charged = trace.required_bytes.unwrap();
        assert!(charged <= MIB);
        for (q, p) in trace.wire_one.iter().enumerate() {
            check_wire(q, p.unwrap());
        }
        eprintln!("q0/q{second} Full Run estimate {estimate} B, walkthrough {charged} B, P(1,1) {:.15}, independent {:.15}, amplitude queries {queries}, max amplitude error {max_amp_error:e}, max wire error {max_wire_error:e}", observed_joint[3], first_p * second_p);
    }
}
