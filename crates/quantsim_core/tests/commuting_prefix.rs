use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::{CliffordDiagonalState, CompactMethod, CompactState},
    types::{Gate, Operation},
};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};

fn op(gate: Gate, wires: &[u32], params: &[f32]) -> Operation {
    Operation::new(gate, wires.to_vec(), params.to_vec())
}

fn fanout() -> Circuit {
    let mut c = Circuit::new(16);
    c.steps.push(vec![op(Gate::H, &[0], &[])]);
    for q in 1..16 {
        c.steps.push(vec![op(Gate::CX, &[0, q], &[])]);
    }
    c
}

fn compact(c: &Circuit) -> CliffordDiagonalState {
    let plan = c.plan_compact_prefix(c.steps.len()).unwrap();
    assert_eq!(plan.method(), CompactMethod::CliffordDiagonal);
    let CompactState::CliffordDiagonal(s) = plan.execute().unwrap() else {
        panic!("expected the Clifford and phase readout");
    };
    s
}

#[test]
fn disjoint_cliffords_cross_the_phase_tail_in_their_original_order() {
    let mut early = fanout();
    let mut late = fanout();
    let t = op(Gate::ZPow, &[0], &[0.25]);
    let h = op(Gate::H, &[0], &[]);
    let rz = op(Gate::Rz, &[2], &[-0.375]);
    // These gates overlap with each other and act on entangled leaves.
    // Moving them past T, H and Rz is valid only in their original order.
    let cx = op(Gate::CX, &[1, 15], &[]);
    let y = op(Gate::Y, &[15], &[]);
    let second_h = op(Gate::H, &[1], &[]);
    early.steps.extend([
        vec![cx.clone()],
        vec![y.clone()],
        vec![second_h.clone()],
        vec![t.clone()],
        vec![h.clone(), rz.clone()],
    ]);
    late.steps
        .extend([vec![t], vec![h, rz], vec![cx], vec![y, second_h]]);
    let reference = late.run(&Default::default());
    assert!(reference.diagnostics.is_empty());
    let early = compact(&early);
    let late = compact(&late);
    for (address, z) in reference
        .final_state_vector
        .unwrap()
        .into_iter()
        .enumerate()
    {
        let z = Complex64::new(z.re.into(), z.im.into());
        let address = address as u128;
        let a = early.amplitude(address).unwrap();
        assert_eq!(late.amplitude(address), Some(a), "moved gate at {address}");
        assert!((a - z).norm() < 1e-6, "dense comparison at {address}");
    }
    for seed in [1, 0x917] {
        assert_eq!(late.sample(512, seed), early.sample(512, seed));
    }
}

#[test]
fn entanglers_touching_a_mixer_or_earlier_phase_use_the_fallback() {
    for wires in [[0, 1], [1, 0], [1, 2], [1, 3]] {
        let mut c = fanout();
        c.steps.extend([
            vec![op(Gate::CCZPow, &[0, 2, 3], &[0.375])],
            vec![op(Gate::H, &[0], &[])],
            vec![op(Gate::CX, &wires, &[])],
        ]);
        assert_ne!(
            c.plan_compact_prefix(c.steps.len()).unwrap().method(),
            CompactMethod::CliffordDiagonal,
            "CX {wires:?}"
        );
    }
}

#[test]
fn a_disjoint_h_cannot_claim_the_mixer_needed_by_another_wire() {
    let mut early = fanout();
    early.steps.extend([
        vec![op(Gate::H, &[1], &[])],
        vec![op(Gate::ZPow, &[0], &[0.25])],
        vec![op(Gate::H, &[0], &[])],
    ]);
    let reference = compact(&early);
    let spectator = op(Gate::H, &[1], &[]);
    let target = op(Gate::H, &[0], &[]);
    for schedule in [
        vec![vec![spectator.clone()], vec![target.clone()]],
        vec![vec![spectator.clone(), target.clone()]],
        vec![vec![target, spectator]],
    ] {
        let mut c = fanout();
        c.steps.push(vec![op(Gate::ZPow, &[0], &[0.25])]);
        c.steps.extend(schedule);
        let state = compact(&c);
        for index in 0..1 << 16 {
            assert_eq!(state.amplitude(index), reference.amplitude(index));
        }
        assert_eq!(state.sample(256, 43), reference.sample(256, 43));
    }
}

#[test]
fn a_one_wire_rotation_can_start_the_tail_with_or_without_spectator_phases() {
    let ry = op(Gate::Ry, &[0], &[0.625]);
    let rz = op(Gate::Rz, &[1], &[-0.5]);
    let mut shots = None;
    for column in [vec![ry.clone()], vec![ry.clone(), rz.clone()], vec![rz, ry]] {
        let mut c = fanout();
        c.steps.push(column);
        let state = compact(&c);
        let dense = c.run(&Default::default());
        assert!(dense.diagnostics.is_empty());
        for (address, z) in dense.final_state_vector.unwrap().into_iter().enumerate() {
            let expected = Complex64::new(z.re.into(), z.im.into());
            assert!((state.amplitude(address as u128).unwrap() - expected).norm() < 1e-6);
        }
        let draws = state.sample(256, 671);
        if let Some(prior) = &shots {
            assert_eq!(
                &draws, prior,
                "a disjoint diagonal preserves joint probabilities"
            );
        }
        shots = Some(draws);
    }
}

#[test]
fn shuffled_entangled_wires_keep_their_readout_across_the_routing_boundary() {
    let mut rng = StdRng::seed_from_u64(0xc1055);
    for trial in 0..12 {
        let mut wires: Vec<u32> = (0..16).collect();
        wires.shuffle(&mut rng);
        let root = wires[0];
        let mut early = Circuit::new(16);
        early.steps.push(vec![op(Gate::H, &[root], &[])]);
        for &leaf in &wires[1..] {
            early.steps.push(vec![op(Gate::CX, &[root, leaf], &[])]);
        }
        let mut late = early.clone();
        // Toggling a second leaf with CX guarantees the late form needs a
        // scheduling decision. Other Cliffords vary the support and its phases.
        let mut leaves = Vec::new();
        for _ in 0..6 {
            let gate = [Gate::H, Gate::Y, Gate::SqrtZ][rng.gen_range(0..3)].clone();
            leaves.push(vec![op(gate, &[wires[rng.gen_range(1..16)]], &[])]);
        }
        leaves.push(vec![op(Gate::CX, &wires[1..3], &[])]);
        let readout = [
            vec![op(Gate::Rz, &[root], &[rng.gen_range(-1.0..1.0)])],
            vec![op(Gate::H, &[root], &[])],
        ];
        early.steps.extend(leaves.iter().cloned());
        early.steps.extend(readout.clone());
        late.steps.extend(readout);
        late.steps.extend(leaves);
        let reference = compact(&early);
        let reordered = compact(&late);
        assert_eq!(reference.sample(256, trial), reordered.sample(256, trial));

        // Change a single operand so the last gate now depends on the mixer.
        // Check physical amplitudes on both sides against independent dense runs.
        for conflict in [false, true] {
            if conflict {
                late.steps.last_mut().unwrap()[0].qubits[trial as usize % 2] = root;
            }
            let dense = late.run(&Default::default());
            assert!(dense.diagnostics.is_empty());
            let state = late.run_compact_prefix(late.steps.len()).unwrap();
            let amplitudes = dense.final_state_vector.unwrap();
            for (i, z) in amplitudes.iter().enumerate() {
                let actual = match &state {
                    CompactState::CliffordDiagonal(s) if !conflict => s.amplitude(i as u128),
                    CompactState::Grouped(s) if conflict => s.amplitude(i as u128),
                    _ => panic!("unexpected solver for trial {trial}, conflict={conflict}"),
                }
                .unwrap();
                assert!(
                    (actual - Complex64::new(z.re.into(), z.im.into())).norm() < 1e-6,
                    "trial {trial}, conflict={conflict}, address {i}"
                );
            }
        }
    }
}
