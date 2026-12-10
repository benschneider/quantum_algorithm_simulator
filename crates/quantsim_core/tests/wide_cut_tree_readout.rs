use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::{AmplitudeBatchMethod, CompactState},
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

fn gate(kind: Gate, wires: &[u32]) -> Operation {
    Operation::new(kind, wires.to_vec(), vec![])
}

fn addresses(wires: &[u32]) -> BasisIndex {
    let mut address = BasisIndex::from(0u8);
    for &q in wires {
        address.set_bit(q.into(), true);
    }
    address
}

// K_{2,m} has a four-term independent oracle: fix the two hub assignments
// and every leaf is a separate one-qubit calculation.
fn two_hubs(n: u32, hubs: [u32; 2], leaves: &[u32], t: &[u32]) -> Circuit {
    let mut c = Circuit::new(n as usize);
    c.steps.push(
        hubs.iter()
            .chain(leaves)
            .map(|&q| gate(Gate::H, &[q]))
            .collect(),
    );
    c.steps.push(
        t.iter()
            .map(|&q| Operation::new(Gate::ZPow, vec![q], vec![0.25]))
            .collect(),
    );
    for &q in leaves {
        for hub in hubs {
            c.steps.push(vec![gate(Gate::CZ, &[q, hub])]);
        }
    }
    c
}

fn reference(
    hubs: [u32; 2],
    leaves: &[u32],
    t: &[u32],
    pinned: Option<u32>,
    y: &BasisIndex,
) -> Complex64 {
    let w = Complex64::from_polar(1., std::f64::consts::FRAC_PI_4);
    let mut sum = Complex64::ZERO;
    for assignment in 0u8..4 {
        let mut value = Complex64::new(0.25, 0.);
        for (j, q) in hubs.into_iter().enumerate() {
            if assignment >> j & 1 != 0 {
                if t.contains(&q) {
                    value *= w;
                }
                if y.bit(q.into()) {
                    value = -value;
                }
            }
        }
        let odd = assignment.count_ones() % 2 == 1;
        for &q in leaves {
            let phase = if t.contains(&q) { w } else { Complex64::ONE };
            let sign = if odd { -phase } else { phase };
            let one = y.bit(q.into());
            value *= if pinned == Some(q) {
                (if one { sign } else { Complex64::ONE }) * std::f64::consts::FRAC_1_SQRT_2
            } else {
                (Complex64::ONE + if one { -sign } else { sign }) * 0.5
            };
        }
        sum += value;
    }
    sum
}

#[test]
fn projected_hadamards_and_terminal_remaps_preserve_high_address_bits() {
    let n = 131;
    let hubs = [5, 130];
    let leaves: Vec<_> = (0..n).filter(|q| !hubs.contains(q)).collect();
    let t = [130, 128];
    let mut c = two_hubs(n + 1, hubs, &leaves, &t);
    // A spectator in |1> contributes a global i and must remain occupied.
    c.initial_preps[n as usize] = Some(QubitPrep::One);
    c.steps.push(vec![gate(Gate::SqrtZ, &[n])]);
    c.steps.push(
        (0..n)
            .filter(|&q| q != 64)
            .map(|q| gate(Gate::H, &[q]))
            .collect(),
    );
    for pinned in [Some(64), None] {
        if pinned.is_none() {
            c.steps.push(vec![gate(Gate::H, &[64])]);
        }
        let depth = c.steps.len();
        c.steps.push(vec![gate(Gate::SWAP, &[0, 130])]);
        c.steps
            .push(vec![gate(Gate::CX, &[0, 77]), gate(Gate::X, &[129])]);
        let mut all_leaves = addresses(&leaves);
        all_leaves.set_bit(128, false);
        let source = [
            addresses(&[]),
            addresses(&[128]),
            addresses(&[130, 128]),
            addresses(&[64, 130]),
            addresses(&[2]),
            all_leaves,
            addresses(&[128]),
        ];
        let mut queries: Vec<_> = source
            .iter()
            .map(|x| {
                let mut y = x.clone();
                y.set_bit(0, x.bit(130));
                y.set_bit(130, x.bit(0));
                y.set_bit(77, x.bit(77) ^ x.bit(130));
                y.set_bit(129, !x.bit(129));
                y.set_bit(n.into(), true);
                y
            })
            .collect();
        queries.push(addresses(&[]));
        let batch = c.amplitudes_prefix(usize::MAX, &queries).unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::CutRankTree);
        for (address, &got) in source.iter().zip(batch.amplitudes()) {
            let expected = Complex64::I * reference(hubs, &leaves, &t, pinned, address);
            assert!(
                (got - expected).norm() < 2e-15,
                "{address}: {got} vs {expected}"
            );
        }
        assert_eq!(batch.amplitudes()[4], Complex64::ZERO);
        assert_eq!(batch.amplitudes()[1], batch.amplitudes()[6]);
        assert_eq!(batch.amplitudes()[7], Complex64::ZERO);
        c.steps.truncate(depth);
    }
}

#[test]
fn deleting_one_edge_leaves_a_small_exact_frontier() {
    let hubs = [0, 136];
    let leaves: Vec<_> = (1..15).collect();
    let mut c = two_hubs(137, hubs, &leaves, &[3, 136]);
    c.steps.retain(|column| {
        !(column.len() == 1 && column[0].id == Gate::CZ && column[0].qubits.as_slice() == [1, 0])
    });
    c.steps.push(
        hubs.iter()
            .chain(&leaves)
            .map(|&q| gate(Gate::H, &[q]))
            .collect(),
    );
    let keys = [addresses(&[]), addresses(&[1]), addresses(&[136, 3])];
    let batch = c.amplitudes_prefix(usize::MAX, &keys).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::CutRankTree);
    let grouped = c.run_grouped_prefix(usize::MAX).unwrap();
    for (key, &z) in keys.iter().zip(batch.amplitudes()) {
        assert!((z - grouped.amplitude_wide(key).unwrap()).norm() < 2e-12);
    }
}

// The only external interaction of a complete join depends on the parity
// of the chosen path through the cycle. Physical wire order is arbitrary.
fn cycle_join(core_size: usize) -> (Circuit, [u32; 16]) {
    let active = [135, 5, 41, 1, 53, 18, 31, 0, 74, 99, 137, 22, 15, 24, 61, 3];
    let (core, exterior) = active.split_at(core_size);
    let mut c = Circuit::new(138);
    c.steps
        .push(active.iter().map(|q| gate(Gate::H, &[*q])).collect());
    c.steps.push(
        active
            .iter()
            .enumerate()
            .map(|(i, q)| Operation::new(Gate::ZPow, vec![*q], vec![(i % 8) as f32 * 0.25]))
            .collect(),
    );
    for (i, &q) in core.iter().enumerate() {
        c.steps
            .push(vec![gate(Gate::CZ, &[q, core[(i + 1) % core_size]])]);
        for &r in exterior {
            c.steps.push(vec![gate(Gate::CZ, &[q, r])]);
        }
    }
    c.steps
        .push(active.iter().map(|q| gate(Gate::H, &[*q])).collect());
    (c, active)
}

#[test]
fn joined_irreducible_cycles_match_grouped_amplitudes_and_seeded_shots() {
    let (mut c, active) = cycle_join(5);
    let mut final_h = c.steps.pop().unwrap();
    final_h.pop(); // Pin one exterior bit while both cycles stay free.
    for i in 5..10 {
        c.steps
            .push(vec![gate(Gate::CZ, &[active[i], active[5 + (i - 4) % 5]])]);
    }
    c.steps.push(final_h);
    let varied = [
        active[0], active[1], active[5], active[7], active[12], active[15],
    ];
    let keys: Vec<_> = (0usize..64)
        .map(|bits| {
            let wires: Vec<_> = varied
                .iter()
                .enumerate()
                .filter(|(i, _)| bits & (1 << i) != 0)
                .map(|(_, q)| *q)
                .collect();
            addresses(&wires)
        })
        .collect();
    let reference = c.run_grouped_prefix(usize::MAX).unwrap();
    let batch = c.amplitudes_prefix(usize::MAX, &keys).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::CutRankTree);
    assert!(batch.amplitudes().iter().any(|z| z.norm() > 1e-4));
    for (key, &value) in keys.iter().zip(batch.amplitudes()) {
        assert!((reference.amplitude_wide(key).unwrap() - value).norm() < 2e-13);
    }
    let CompactState::Grouped(automatic) = c.run_compact_prefix(usize::MAX).unwrap() else {
        panic!("expected grouped preparation for the independent sampling route");
    };
    assert_eq!(
        automatic.sample_wide(128, 137),
        reference.sample_wide(128, 137)
    );
}

#[test]
fn irreducible_region_size_and_total_query_work_are_bounded() {
    let (c, _) = cycle_join(10);
    let keys = [addresses(&[]), addresses(&[135]), addresses(&[135, 3])];
    let batch = c.amplitudes_prefix(usize::MAX, &keys).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::CutRankTree);
    let long: Vec<_> = keys.iter().cycle().take(128).cloned().collect();
    let prepared = c.amplitudes_prefix(usize::MAX, &long).unwrap();
    assert_eq!(prepared.method(), AmplitudeBatchMethod::CutRankTree);
    let longer: Vec<_> = keys.iter().cycle().take(4096).cloned().collect();
    let transformed = c.amplitudes_prefix(usize::MAX, &longer).unwrap();
    assert_eq!(transformed.method(), AmplitudeBatchMethod::GraphPhaseWalsh);
    assert!(transformed
        .amplitudes()
        .iter()
        .zip(batch.amplitudes().iter().cycle())
        .all(|(a, b)| a == b));
    for (&r, &z) in prepared
        .amplitudes()
        .iter()
        .zip(batch.amplitudes().iter().cycle())
    {
        assert!((r - z).norm() < 2e-13);
    }
    let (mut c, wires) = cycle_join(11);
    let mut mixed = c.steps.pop().unwrap();
    mixed.pop(); // A pinned exterior one adds a sign to the whole free core.
    c.steps.push(vec![gate(Gate::CZ, &[wires[1], wires[6]])]);
    c.steps.push(mixed);
    let probes = [
        addresses(&[]),
        addresses(&[wires[15]]),
        addresses(&[wires[8], wires[15]]),
        addresses(&[wires[0], wires[4], wires[10]]),
        addresses(&[wires[15]]),
    ];
    let batch = c.amplitudes_prefix(usize::MAX, &probes).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::CutRankTree);
    let grouped = c.run_grouped_prefix(usize::MAX).unwrap();
    for (address, &value) in probes.iter().zip(batch.amplitudes()) {
        assert!((grouped.amplitude_wide(address).unwrap() - value).norm() < 2e-13);
    }
    assert!(batch.amplitudes().iter().any(|z| z.norm() > 1e-4));
    let CompactState::Grouped(automatic) = c.run_compact_prefix(usize::MAX).unwrap() else {
        panic!("expected grouped preparation for seeded sampling");
    };
    assert_eq!(
        automatic.sample_wide(128, 137),
        grouped.sample_wide(128, 137)
    );
}

#[test]
fn dense_irreducible_region_prices_the_frontier_and_full_transform() {
    let (mut c, wires) = cycle_join(16);
    let final_h = c.steps.pop().unwrap();
    for i in 0..16 {
        for distance in [2, 3] {
            c.steps.push(vec![gate(
                Gate::CZ,
                &[wires[i], wires[(i + distance) % 16]],
            )]);
        }
    }
    c.steps.push(final_h);
    let keys = [addresses(&[]), addresses(&[wires[8], wires[15]])];
    let short = c.amplitudes_prefix(usize::MAX, &keys).unwrap();
    assert_eq!(short.method(), AmplitudeBatchMethod::CutRankTree);
    let grouped = c.run_grouped_prefix(usize::MAX).unwrap();
    for (key, &value) in keys.iter().zip(short.amplitudes()) {
        assert!((grouped.amplitude_wide(key).unwrap() - value).norm() < 2e-13);
    }
    // Query work grows with the number of frontier assignments. At this
    // batch size the full transform can pay for its construction.
    let longer: Vec<_> = keys.iter().cycle().take(255).cloned().collect();
    let transformed = c.amplitudes_prefix(usize::MAX, &longer).unwrap();
    assert_eq!(transformed.method(), AmplitudeBatchMethod::GraphPhaseWalsh);
    assert!(transformed
        .amplitudes()
        .iter()
        .zip(short.amplitudes().iter().cycle())
        .all(|(a, b)| a == b));
}

#[test]
fn huge_coefficients_recover_a_finite_peak_and_a_nonzero_subnormal() {
    let n = 1190;
    let hubs = [n - 2, n - 1];
    let leaves: Vec<_> = (0..n - 2).collect();
    let t = &leaves[..752];
    let mut c = two_hubs(n, hubs, &leaves, t);
    c.steps.push((0..n).map(|q| gate(Gate::H, &[q])).collect());
    let batch = c
        .amplitudes_prefix(
            usize::MAX,
            &[addresses(&[]), addresses(t), addresses(&[800])],
        )
        .unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::CutRankTree);

    // The unchanged leaves select even hub parity. Since 752 is a multiple
    // of 16, ((1 ± exp(iπ/4))/2)^752 has exactly zero imaginary part.
    let theta = std::f64::consts::PI / 8.;
    let peak = 0.5 * theta.cos().powi(752);
    let tail = 0.5 * theta.sin().powi(752);
    assert!(tail.is_subnormal());
    let [p, s, zero] = batch.amplitudes() else {
        unreachable!()
    };
    assert!((p.re / peak - 1.).abs() < 1e-12, "{p} vs {peak}");
    assert_eq!(p.im, 0.);
    assert!(s.re > 0. && s.re.is_subnormal());
    assert!(
        s.re.to_bits().abs_diff(tail.to_bits()) <= 2,
        "{s} vs {tail}"
    );
    assert_eq!(s.im, 0.);
    assert_eq!(*zero, Complex64::ZERO);
}

#[test]
fn tractable_high_wire_edit_and_seeded_samples_follow_the_authored_circuit() {
    let hubs = [0, 136];
    let leaves: Vec<_> = (1..15).collect();
    let mut c = two_hubs(137, hubs, &leaves, &[3, 136]);
    let queries = [addresses(&[]), addresses(&[2]), addresses(&[136])];
    let seed = 407;
    let shallow = c.amplitudes_prefix(1, &queries).unwrap();
    assert_ne!(shallow.method(), AmplitudeBatchMethod::CutRankTree);
    c.steps.push(
        hubs.iter()
            .chain(&leaves)
            .map(|&q| gate(Gate::H, &[q]))
            .collect(),
    );
    let grouped = c.run_grouped_prefix(usize::MAX).unwrap();
    let shots = grouped.sample_wide(128, seed);
    let batch = c.amplitudes_prefix(usize::MAX, &queries).unwrap();
    for (q, &z) in queries.iter().zip(batch.amplitudes()) {
        assert!((z - grouped.amplitude_wide(q).unwrap()).norm() < 2e-12);
    }
    assert_eq!(
        c.run_grouped_prefix(usize::MAX)
            .unwrap()
            .sample_wide(128, seed),
        shots
    );

    // A real rotation after interference exits the graph-phase gate family.
    c.steps
        .push(vec![Operation::new(Gate::Ry, vec![136], vec![0.3])]);
    let edited = c.amplitudes_prefix(usize::MAX, &queries).unwrap();
    assert_ne!(edited.method(), AmplitudeBatchMethod::CutRankTree);
    let grouped = c.run_grouped_prefix(usize::MAX).unwrap();
    for (q, &z) in queries.iter().zip(edited.amplitudes()) {
        // Apply the final Ry to two entries of the independent four-term
        // graph oracle. Grouped evaluates this gate at lower precision.
        let mut partner = q.clone();
        partner.set_bit(136, !q.bit(136));
        let (sin, cos) = (f64::from(0.3f32) * 0.5).sin_cos();
        let expected = reference(hubs, &leaves, &[3, 136], None, q) * cos
            + reference(hubs, &leaves, &[3, 136], None, &partner)
                * if q.bit(136) { sin } else { -sin };
        assert!((z - expected).norm() < 2e-12);
        assert!((grouped.amplitude_wide(q).unwrap() - expected).norm() < 2e-8);
    }
    assert!(c
        .amplitudes_prefix(usize::MAX, &[addresses(&[137])])
        .is_err());
    c.steps.last_mut().unwrap().push(gate(Gate::Z, &[136]));
    let err = c.amplitudes_prefix(usize::MAX, &queries).unwrap_err();
    assert_eq!((err.step, err.op_index), (c.steps.len() - 1, 1));
}
