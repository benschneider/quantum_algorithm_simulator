use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::{
        compact::{CompactMethod, CompactState},
        paired_site::{LocalExpectationPlan, LocalPauliTerm, PairedSiteState, Pauli},
    },
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

fn push(circuit: &mut Circuit, gate: Gate, wires: &[u32], params: &[f32]) {
    circuit
        .steps
        .push(vec![Operation::new(gate, wires.to_vec(), params.to_vec())]);
}

fn phase_sweep(circuit: &mut Circuit) {
    for wire in 1..circuit.num_qubits as u32 {
        push(circuit, Gate::CRz, &[wire - 1, wire], &[0.125]);
    }
}

fn run_mps(circuit: &Circuit) -> PairedSiteState {
    let plan = circuit.plan_compact_prefix(circuit.steps.len()).unwrap();
    // Fail on a routing regression before a wide grouped factor is allocated.
    assert_eq!(
        plan.method(),
        CompactMethod::PairedSite,
        "{} wires, {} timesteps",
        circuit.num_qubits,
        circuit.steps.len()
    );
    match plan.execute().unwrap() {
        CompactState::PairedSite(state) => state,
        _ => panic!("planned MPS fell back on a low-rank circuit"),
    }
}

#[test]
fn local_phase_chains_reach_mps_across_widths_depths_and_equivalent_inputs() {
    for n in [31, 32, 33] {
        for explicit_plus in [true, false] {
            let mut circuit = Circuit::new(n);
            if explicit_plus {
                circuit.initial_preps.fill(Some(QubitPrep::Plus));
            } else {
                circuit.steps.push(
                    (0..n as u32)
                        .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                        .collect(),
                );
            }
            for sweeps in 1..=8 {
                phase_sweep(&mut circuit);
                if sweeps != 1 && sweeps != 8 {
                    continue;
                }
                let state = run_mps(&circuit);
                // All edge phases commute. Every cut has a single distinct
                // crossing edge, so repeated sweeps still have rank two.
                assert_eq!(state.max_bond(), 2);
                let mask = (1u64 << n) - 1;
                let magnitude = 2f64.powf(-(n as f64) / 2.0);
                for bits in [0, 3, mask, mask & 0x1_adb6_9293] {
                    let occupied_edges = (bits & (bits >> 1)).count_ones();
                    let angle = f64::from(occupied_edges * sweeps) * 0.125;
                    let expected = Complex64::from_polar(magnitude, angle);
                    let actual = state.amplitude_wide(&bits.into()).unwrap();
                    assert!((actual - expected).norm() < magnitude * 1e-10);
                }
            }
        }
    }
}

#[test]
fn repeated_cx_sweeps_with_interleaved_rotations_reach_mps() {
    let n = 32;
    let mut circuit = Circuit::new(n);
    push(&mut circuit, Gate::H, &[0], &[]);
    // CX permutes the two occupied basis strings. Interleaved Rz gates
    // rotate their phases, keeping every intermediate Schmidt rank at most two.
    let mut branch = 1u32;
    let mut branch_phase = 0.0;
    for _ in 0..8 {
        for q in 1..n as u32 {
            push(&mut circuit, Gate::CX, &[q - 1, q], &[]);
            branch ^= (branch & (1 << (q - 1))) << 1;
        }
        push(&mut circuit, Gate::Rz, &[(n - 1) as u32], &[0.25]);
        branch_phase += if branch & (1 << (n - 1)) == 0 {
            -0.125
        } else {
            0.125
        };
    }
    let state = run_mps(&circuit);
    assert_eq!(state.max_bond(), 2);
    for (bits, angle) in [(0, -1.0), (branch, branch_phase)] {
        let expected = Complex64::from_polar(std::f64::consts::FRAC_1_SQRT_2, angle);
        let actual = state.amplitude_wide(&bits.into()).unwrap();
        assert!((actual - expected).norm() < 1e-12);
    }
    assert!(state.amplitude_wide(&(branch ^ 2).into()).unwrap().norm() < 1e-12);
}

#[test]
fn odd_register_preparations_preserve_phase_and_expose_only_physical_wires() {
    let n = 11;
    let last = n - 1;
    let mut circuit = Circuit::new(n);
    circuit.initial_preps.fill(Some(QubitPrep::Plus));
    circuit.initial_preps[0] = Some(QubitPrep::Minus);
    circuit.initial_preps[5] = Some(QubitPrep::Zero);
    circuit.initial_preps[last] = Some(QubitPrep::One);
    push(&mut circuit, Gate::Rz, &[last as u32], &[0.75]);
    phase_sweep(&mut circuit);
    let state = run_mps(&circuit);

    let dense = circuit.run(&Default::default());
    assert!(dense.diagnostics.is_empty());
    for (bits, expected) in dense.final_state_vector.unwrap().iter().enumerate() {
        let actual = state.amplitude_wide(&bits.into()).unwrap();
        let expected = Complex64::new(expected.re.into(), expected.im.into());
        assert!((actual - expected).norm() < 1e-7);
    }
    assert!(state
        .amplitude_wide(&(BasisIndex::from(1u8) << n))
        .is_none());
    let readout = state.computational_readout();
    assert_eq!(readout.probability_one.len(), n);
    for (q, actual) in readout.probability_one.iter().enumerate() {
        let expected = match q {
            5 => 0.0,
            q if q == last => 1.0,
            _ => 0.5,
        };
        assert!((actual - expected).abs() < 1e-6);
    }
    assert_eq!(readout.window, (BasisIndex::from(1u8) << last, 1u8.into()));
    assert!((readout.reference_phase - Complex64::from_polar(1.0, 0.375)).norm() < 1e-12);

    let shots = state.sample_wide(64, 195);
    assert_eq!(shots.len(), 64);
    assert_eq!(shots, state.sample_wide(64, 195));
    assert!(shots.iter().all(|s| s.bits() == n as u64 && !s.bit(5)));
    let terms = [
        LocalPauliTerm::Two(9, Pauli::Z, last, Pauli::Z),
        LocalPauliTerm::One(last, Pauli::Z),
    ];
    let values = state
        .local_expectations(&state.local_expectation_plan(&terms).unwrap())
        .unwrap();
    assert!(values[0].abs() < 1e-12 && (values[1] + 1.0).abs() < 1e-12);
    for invalid in [
        LocalPauliTerm::One(n, Pauli::Z),
        LocalPauliTerm::Two(last, Pauli::Z, n, Pauli::Z),
    ] {
        assert!(state.local_expectation_plan(&[invalid]).is_err());
    }
    let padded_layout: Vec<_> = (0..n.div_ceil(2))
        .map(|i| [2 * i + i % 2, 2 * i + 1 - i % 2])
        .collect();
    let padded_plan =
        LocalExpectationPlan::new(&padded_layout, &[LocalPauliTerm::One(n, Pauli::Z)]).unwrap();
    assert!(state.local_expectations(&padded_plan).is_err());
}

#[test]
fn bell_chain_matches_the_complex_analytic_state() {
    let pairs = 6;
    let mut circuit = Circuit::new(2 * pairs);
    for a in (0..circuit.num_qubits as u32).step_by(2) {
        push(&mut circuit, Gate::H, &[a], &[]);
        push(&mut circuit, Gate::CX, &[a, a + 1], &[]);
    }
    for a in (2..circuit.num_qubits as u32).step_by(2) {
        push(&mut circuit, Gate::CZPow, &[a - 2, a], &[0.25]);
    }
    let state = run_mps(&circuit);
    let magnitude = 2f64.powf(-(pairs as f64) / 2.0);
    for bits in 0u32..1 << circuit.num_qubits {
        let pair = |k: usize| (bits >> (2 * k)) & 3;
        let expected = if (0..pairs).all(|k| matches!(pair(k), 0 | 3)) {
            let edges = (1..pairs)
                .filter(|&k| pair(k - 1) == 3 && pair(k) == 3)
                .count();
            Complex64::from_polar(magnitude, std::f64::consts::FRAC_PI_4 * edges as f64)
        } else {
            Complex64::ZERO
        };
        let actual = state.amplitude_wide(&bits.into()).unwrap();
        assert!((actual - expected).norm() < 1e-12, "address {bits}");
    }
}

#[test]
fn thousand_wire_cuts_use_the_retained_chain() {
    use quantsim_core::mps_ladder::CutOrder;
    for wires in [999, 1000] {
        let mut circuit = Circuit::new(wires);
        circuit.initial_preps.fill(Some(QubitPrep::Plus));
        phase_sweep(&mut circuit);
        let state = run_mps(&circuit);
        let shots = state.sample_wide(8, 311);
        // Only one CRz crosses each wire-order cut. The smaller squared Schmidt value is
        // (1 - cos(theta / 2)) / 2. All other gates are local to one side.
        let p = (1. - (0.125_f64 / 2.).cos()) / 2.;
        let entropy = -p * p.log2() - (1. - p) * (1. - p).log2();
        for cut in [1, 2, 499, 500, wires - 1] {
            let actual = state
                .cut_readout(CutOrder::WireOrder, cut)
                .unwrap()
                .unwrap();
            assert_eq!(actual.rank, 2);
            assert!(
                (actual.entropy_bits - entropy).abs() < 1e-10,
                "{wires} wires, cut {cut}: {actual:?}"
            );
        }
        if wires % 2 == 0 {
            // q0 crosses one edge and q500 crosses two edges that share q500.
            // Tracing either neighbor multiplies the coherence by cos(theta/2).
            let q = (1. - (0.125_f64 / 2.).cos().powi(2)) / 2.;
            let two = state
                .cut_readout(CutOrder::PairedColumns, 1)
                .unwrap()
                .unwrap();
            assert_eq!(two.rank, 4);
            assert!(
                (two.entropy_bits - (entropy - q * q.log2() - (1. - q) * (1. - q).log2())).abs()
                    < 1e-10
            );
            // The middle half-register partition crosses three disjoint edges.
            let balanced = state
                .cut_readout(CutOrder::PairedColumns, 250)
                .unwrap()
                .unwrap();
            assert_eq!(balanced.rank, 8);
            assert!((balanced.entropy_bits - 3. * entropy).abs() < 1e-10);
        }
        assert_eq!(state.sample_wide(8, 311), shots);
    }
}

#[test]
#[ignore = "release timing of readout on already-prepared chain states"]
fn time_physical_cut_readouts() {
    use quantsim_core::{core::schmidt::cut_readout, mps_ladder::CutOrder};
    use std::{hint::black_box, time::Instant};

    for wires in [16, 1000] {
        let mut circuit = Circuit::new(wires);
        circuit.initial_preps.fill(Some(QubitPrep::Plus));
        phase_sweep(&mut circuit);
        let chain = run_mps(&circuit);
        let dense = (wires == 16).then(|| {
            circuit
                .run_prefix(circuit.steps.len(), &Default::default())
                .final_state_vector
                .unwrap()
        });
        for (order, cut) in [
            (CutOrder::WireOrder, wires / 2),
            (CutOrder::WireOrder, wires / 2 + 1),
            (CutOrder::PairedColumns, 1),
            (CutOrder::PairedColumns, wires / 4),
        ] {
            let mut mps_us = Vec::new();
            let mut dense_us = Vec::new();
            for round in 0..15 {
                for mps in [round % 2 == 0, round % 2 != 0] {
                    let start = Instant::now();
                    if mps {
                        for _ in 0..16 {
                            black_box(chain.cut_readout(order, cut).unwrap().unwrap());
                        }
                        mps_us.push(start.elapsed().as_secs_f64() * 1e6 / 16.0);
                    } else if let Some(dense) = &dense {
                        black_box(cut_readout(dense, wires, order, cut).unwrap());
                        dense_us.push(start.elapsed().as_secs_f64() * 1e6);
                    }
                }
            }
            mps_us.sort_by(f64::total_cmp);
            dense_us.sort_by(f64::total_cmp);
            eprintln!(
                "{wires} wires, {order:?} cut {cut}, MPS {:.2} us, dense {:?} us, retained {} bytes",
                mps_us[7],
                dense_us.get(7),
                chain.retained_bytes()
            );
        }
    }
}
