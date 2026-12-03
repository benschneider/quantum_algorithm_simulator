use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    grouped::GroupedState,
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};
use std::alloc::{GlobalAlloc, Layout, System};

struct BoundedAlloc;
#[global_allocator]
static ALLOC: BoundedAlloc = BoundedAlloc;

// The wide readout test should fail safely if routing accidentally requests
// an exponential amplitude vector. Our largest dense reference uses 2 MiB.
// SAFETY: Successful allocations and deallocations are forwarded to System.
unsafe impl GlobalAlloc for BoundedAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if layout.size() > 32 * 1024 * 1024 {
            return std::ptr::null_mut();
        }
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
}

fn h(wire: u32) -> Operation {
    Operation::new(Gate::H, vec![wire], vec![])
}

fn edge(c: &mut Circuit, a: u32, b: u32, turn: f32) {
    c.steps
        .push(vec![Operation::new(Gate::CZPow, vec![a, b], vec![turn])]);
}

fn grouped(c: &Circuit) -> GroupedState {
    let CompactState::Grouped(state) = c.run_compact_prefix(c.steps.len()).unwrap() else {
        panic!("expected a grouped long-range circuit")
    };
    state
}

fn fixture(cyclic: bool, first: u32) -> Circuit {
    let mut circuit = Circuit::new(18);
    for (q, prep) in circuit.initial_preps.iter_mut().enumerate() {
        *prep = Some(if q == 9 {
            QubitPrep::One
        } else if q % 3 == 0 {
            QubitPrep::Minus
        } else {
            QubitPrep::Plus
        });
    }
    // One fixed spectator and a wire order unrelated to factor-local order.
    let wires: Vec<u32> = (0..18)
        .map(|i| (first + i * 7) % 18)
        .filter(|&q| q != 9)
        .collect();
    for i in 1..wires.len() {
        let parent = if cyclic { (i - 1) / 2 } else { 0 };
        edge(
            &mut circuit,
            wires[i],
            wires[parent],
            if i % 3 == 0 { -0.5 } else { 0.5 },
        );
    }
    if cyclic {
        edge(&mut circuit, wires[7], wires[14], 0.5);
        edge(&mut circuit, wires[14], wires[8], -0.5);
    }
    circuit
}

fn check_metadata(a: &GroupedState, d: &GroupedState, n: usize) {
    assert_eq!(a.basis_slice(), d.basis_slice());
    assert_eq!(a.basis_slice_wide(), d.basis_slice_wide());
    assert!((a.reference_phase() - d.reference_phase()).norm() < 1e-12);
    for q in 0..n {
        assert_eq!(a.group_wires(q), d.group_wires(q));
        assert_eq!(a.probability_one(q), d.probability_one(q));
    }
}

fn check_terminal_layer(mut c: Circuit, targets: &[u32]) {
    c.steps.push(targets.iter().map(|&q| h(q)).collect());
    let a = grouped(&c);
    assert!(a.stored_amplitudes() < 100);
    let d = c.run_grouped_prefix(c.steps.len()).unwrap();
    check_metadata(&a, &d, c.num_qubits);
    for addr in 0..1u128 << c.num_qubits {
        let diff = (a.amplitude(addr).unwrap() - d.amplitude(addr).unwrap()).norm();
        assert!(
            diff * 512.0 < 1e-9,
            "targets {targets:?}, index {addr}, error {diff}"
        );
    }
    for seed in [41, 53, 8973] {
        let expected = d.sample(257, seed);
        assert_eq!(a.sample(257, seed), expected);
        assert_eq!(
            a.sample_wide(257, seed),
            expected
                .into_iter()
                .map(BasisIndex::from)
                .collect::<Vec<_>>()
        );
    }
}

#[test]
fn terminal_layers_match_dense_amplitudes_and_grouped_draw_order() {
    for (cyclic, targets) in [
        (false, &[0, 7][..]),
        (true, &[1, 3, 7][..]),
        (true, &[7, 15, 0, 1][..]),
        (true, &[7, 9, 15, 0, 1][..]),
    ] {
        check_terminal_layer(fixture(cyclic, 0), targets);
    }
}

#[test]
fn five_h_on_hub_or_only_leaves_match_dense_readout() {
    for targets in [[14, 3, 7, 1, 15], [14, 3, 0, 1, 15]] {
        let mut c = fixture(false, 7);
        // Make the hub negative and accumulate a full CZ on leaf 14.
        c.initial_preps[7] = Some(QubitPrep::Minus);
        edge(&mut c, 14, 7, 0.5);
        check_terminal_layer(c, &targets);
    }
}

#[test]
fn spectator_h_placement_preserves_the_product_factor_and_active_cutoff() {
    for (active, compact) in [
        (&[][..], true),
        (&[0][..], false),
        (&[0, 7, 1, 3][..], true),
    ] {
        let mut early = fixture(true, 0);
        let mut late = fixture(true, 0);
        // H twice on a spectator must preserve its prepared |1> state.
        for _ in 0..2 {
            early.steps.insert(0, vec![h(9)]);
            late.steps.push(vec![h(9)]);
        }
        if !active.is_empty() {
            let layer: Vec<_> = active.iter().copied().map(h).collect();
            early.steps.push(layer.clone());
            late.steps.push(layer);
        }
        let early = grouped(&early);
        let late = grouped(&late);
        assert_eq!(late.stored_amplitudes(), early.stored_amplitudes());
        assert_eq!(late.stored_amplitudes() == 2, compact);
        check_metadata(&early, &late, 18);
        for addr in [0, 1 << 9, 0x1ffff, 0x3ffff] {
            assert_eq!(early.amplitude(addr), late.amplitude(addr));
        }
        assert_eq!(early.sample(257, 53), late.sample(257, 53));
    }
}

#[test]
fn nonstar_excess_or_repeated_targets_and_later_gate_replay_grouped() {
    let five: Vec<_> = (0..5).map(h).collect();
    for (extra_edge, suffix) in [
        (true, vec![five.clone()]),
        (false, vec![(0..6).map(h).collect()]),
        (false, vec![five, vec![h(3)]]),
        (false, vec![vec![h(0), h(2)], vec![h(0)]]),
        (
            false,
            vec![
                vec![h(2), h(3)],
                vec![Operation::new(Gate::Ry, vec![2], vec![0.3])],
            ],
        ),
    ] {
        let mut c = fixture(false, 0);
        if extra_edge {
            edge(&mut c, 1, 2, -0.5);
        }
        c.steps.extend(suffix);
        let a = grouped(&c);
        let d = c.run_grouped_prefix(c.steps.len()).unwrap();
        assert_eq!(a.stored_amplitudes(), d.stored_amplitudes());
        check_metadata(&a, &d, c.num_qubits);
        assert_eq!(a.sample(257, 71), d.sample(257, 71));
        for addr in [0, 1 << 9, 0x1ffff, 0x3ffff] {
            assert_eq!(a.amplitude(addr), d.amplitude(addr));
        }
    }
}

#[test]
fn five_leaf_h_readout_tracks_a_high_word_hub() {
    const N: usize = 131;
    const HUB: u32 = 130;
    let targets = [129, 3, 112, 64, 2];
    let mut c = Circuit::new(N);
    c.initial_preps.fill(Some(QubitPrep::Plus));
    c.initial_preps[2] = Some(QubitPrep::Minus);
    for leaf in 0..HUB {
        edge(&mut c, HUB, leaf, 0.5);
        if targets.contains(&leaf) {
            edge(&mut c, HUB, leaf, 0.5);
        }
    }
    c.steps.push(targets.into_iter().map(h).collect());
    let state = grouped(&c);
    assert!(state.stored_amplitudes() < N);
    // A full CZ followed by H copies the hub to a plus leaf and its
    // complement to a minus leaf. The smallest occupied address has bit 2 set.
    let first = BasisIndex::from(4u8);
    assert_eq!(state.basis_slice_wide(), (first.clone(), 1u8.into()));
    let magnitude = 2f64.powf(-0.5 * (N - targets.len()) as f64);
    let amp = state.amplitude_wide(&first).unwrap();
    assert!((amp.re / magnitude - 1.0).abs() < 1e-12 && amp.im == 0.0);
    assert_eq!(state.amplitude_wide(&BasisIndex::ZERO).unwrap().norm(), 0.0);
    let shots = state.sample_wide(256, 41);
    assert_eq!(shots, state.sample_wide(256, 41));
    let ones = shots.iter().filter(|s| s.bit(HUB.into())).count();
    assert!((90..166).contains(&ones), "{ones}");
    for shot in shots {
        for leaf in targets {
            assert_eq!(shot.bit(leaf.into()), shot.bit(HUB.into()) ^ (leaf == 2));
        }
        assert!((state.amplitude_wide(&shot).unwrap().norm() / magnitude - 1.0).abs() < 1e-12);
    }
}

#[test]
fn wide_layer_respects_correlations_and_minimum_with_multiple_set_bits() {
    const N: usize = 131;
    let mut c = Circuit::new(N);
    c.initial_preps.fill(Some(QubitPrep::Plus));
    // Each marked minus-state target interacts only with its matched neighbor
    // via CZ (two +i turns). Its H makes target = 1 XOR neighbor exactly.
    let pairs = [(2u32, 110u32), (129, 3), (130, 114), (6, 7)];
    for &(q, _) in &pairs {
        c.initial_preps[q as usize] = Some(QubitPrep::Minus);
    }
    for q in 1..N as u32 {
        if !pairs.iter().any(|&(target, _)| target == q) {
            edge(&mut c, 0, q, 0.5);
        }
    }
    for &(q, neighbor) in &pairs {
        edge(&mut c, q, neighbor, 0.5);
        edge(&mut c, q, neighbor, 0.5);
    }
    c.steps.push(pairs.iter().map(|&(q, _)| h(q)).collect());
    let a = grouped(&c);
    assert!(a.stored_amplitudes() < N);
    let mut first = BasisIndex::ZERO;
    for &(p, q) in &pairs {
        first.set_bit(p.min(q) as u64, true);
    }
    assert_eq!(a.basis_slice_wide(), (first.clone(), BasisIndex::from(1u8)));
    assert_eq!(a.amplitude_wide(&BasisIndex::ZERO).unwrap().norm(), 0.0);
    let amp = a.amplitude_wide(&first).unwrap();
    assert!((amp.norm() / 2f64.powf(-(N as f64 - 4.0) / 2.0) - 1.0).abs() < 1e-12);
    assert!((a.reference_phase() - amp / amp.norm()).norm() < 1e-12);
    let shots = a.sample_wide(512, 53);
    assert_eq!(shots, a.sample_wide(512, 53));
    for shot in &shots {
        for &(q, neighbor) in &pairs {
            assert_ne!(shot.bit(q.into()), shot.bit(neighbor.into()));
        }
    }
    for q in 0..N {
        assert_eq!(a.probability_one(q), Some(0.5));
        let n = shots.iter().filter(|shot| shot.bit(q as u64)).count();
        assert!((180..332).contains(&n), "wire {q}: {n}");
    }
}
