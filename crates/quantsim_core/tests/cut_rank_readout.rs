use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::AmplitudeBatchMethod,
    types::{Gate, Operation},
    BasisIndex,
};

fn op(gate: Gate, wires: &[u32], params: &[f32]) -> Operation {
    Operation::new(gate, wires.to_vec(), params.to_vec())
}

// Every left spin couples to every right spin. Odd wires receive one T.
fn phase_circuit(n: u32) -> Circuit {
    let mut c = Circuit::new(n as usize);
    c.steps
        .push((0..n).map(|q| op(Gate::H, &[q], &[])).collect());
    for l in 0..n / 2 {
        for r in n / 2..n {
            c.steps.push(vec![op(Gate::CZ, &[l, r], &[])]);
        }
    }
    c.steps.push(
        (1..n)
            .step_by(2)
            .map(|q| op(Gate::ZPow, &[q], &[0.25]))
            .collect(),
    );
    c
}

// Expand (-1)^(p*q) into four characters of the left and right parities.
// Each character then factors into independent one-wire sums.
fn bipartite_reference(n: u32, mixed: u128, y: u128) -> Complex64 {
    let omega = Complex64::from_polar(1.0, std::f64::consts::FRAC_PI_4);
    let mut sum = Complex64::ZERO;
    for character in 0..4 {
        let mut product = Complex64::ONE;
        for q in 0..n {
            let sign = character >> u32::from(q >= n / 2) & 1;
            let z = if q % 2 == 1 { omega } else { Complex64::ONE };
            let z = if sign == 0 { z } else { -z };
            let one = y >> q & 1 != 0;
            product *= if mixed >> q & 1 != 0 {
                if one {
                    Complex64::ONE - z
                } else {
                    Complex64::ONE + z
                }
            } else if one {
                z
            } else {
                Complex64::ONE
            };
        }
        sum += if character == 3 { -product } else { product };
    }
    sum * 2.0_f64.powf(-1.0 - f64::from(n + mixed.count_ones()) / 2.0)
}

#[test]
fn partial_interference_and_high_wire_remapping_match_factored_sum() {
    let n = 128;
    let mut c = phase_circuit(n);
    // Noncontiguous final H wires straddle the bipartition.
    let mut mixed = 0u128;
    let authored = [0, 1, 1 << 126, 1 << 127, 5, u128::MAX, 1];
    for wires in [
        vec![0, 2, 65, 127],
        (0..n).filter(|q| ![0, 2, 65, 127].contains(q)).collect(),
    ] {
        c.steps
            .push(wires.iter().map(|&q| op(Gate::H, &[q], &[])).collect());
        for q in wires {
            mixed |= 1 << q;
        }
        let depth = c.steps.len();
        c.steps.push(vec![op(Gate::SWAP, &[1, 127], &[])]);
        c.steps.push(vec![op(Gate::CX, &[127, 7], &[])]);
        c.steps.push(vec![op(Gate::X, &[63], &[])]);
        let mapped: Vec<BasisIndex> = authored
            .iter()
            .map(|&x| {
                let swap = (x >> 1 ^ x >> 127) & 1;
                let y = x ^ (swap << 1) ^ (swap << 127);
                (y ^ (((y >> 127) & 1) << 7) ^ (1u128 << 63)).into()
            })
            .collect();
        let output = c.amplitudes_prefix(usize::MAX, &mapped).unwrap();
        assert_eq!(output.method(), AmplitudeBatchMethod::CutRank);
        for (&y, &actual) in authored.iter().zip(output.amplitudes()) {
            let expected = bipartite_reference(n, mixed, y);
            assert!(
                (actual - expected).norm() < 5e-13 * expected.norm() + 1e-32,
                "{y}: {actual} vs {expected}"
            );
        }
        // Wires 0 and 2 are identical unphased neighbors. Opposite X
        // outcomes cancel pairwise, regardless of any other measured wire.
        assert_eq!(output.amplitudes()[1], Complex64::ZERO);
        assert_eq!(output.amplitudes()[1], output.amplitudes()[6]);
        c.steps.truncate(depth);
    }
}

#[test]
fn malformed_column_and_explicit_input_keep_their_normal_semantics() {
    let mut c = phase_circuit(6);
    c.steps
        .push(vec![op(Gate::H, &[0], &[]), op(Gate::H, &[0], &[])]);
    let err = c.amplitudes_prefix(usize::MAX, &[1u8.into()]).unwrap_err();
    assert_eq!((err.step, err.op_index), (c.steps.len() - 1, 1));
    c.steps.pop();
    c.initial_state = Some(vec![num_complex::Complex32::ZERO; 64]);
    c.initial_state.as_mut().unwrap()[17] = num_complex::Complex32::I;
    let dense = c.run_prefix(c.steps.len(), &Default::default());
    let values = dense.final_state_vector.unwrap();
    let batch = c
        .amplitudes_prefix(usize::MAX, &[3u8.into(), 4u8.into()])
        .unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::Dense);
    for (&value, expected) in batch.amplitudes().iter().zip(&values[3..5]) {
        assert_eq!(
            value,
            Complex64::new(expected.re.into(), expected.im.into())
        );
    }
}

#[test]
fn cut_rank_admission_prices_batches_beyond_the_block_planners_limit() {
    let mut c = phase_circuit(32);
    let mixed = 0b1111u128;
    c.steps
        .push((0..4).map(|q| op(Gate::H, &[q], &[])).collect());
    let queries: Vec<BasisIndex> = (0..4097u32).map(Into::into).collect();
    let result = c.amplitudes_prefix(c.steps.len(), &queries).unwrap();
    assert_eq!(result.method(), AmplitudeBatchMethod::GraphPhaseWalsh);
    for (i, &value) in result.amplitudes().iter().enumerate() {
        assert!((value - bipartite_reference(32, mixed, i as u128)).norm() < 1e-16);
    }
}

#[test]
fn amplitude_lookup_preserves_ordered_grouped_shots() {
    let n = 16;
    let mut c = phase_circuit(n);
    c.steps
        .push((0..n).map(|q| op(Gate::H, &[q], &[])).collect());
    let depth = c.steps.len();
    let reference = c.run_grouped_prefix(depth).unwrap();
    let queries: Vec<_> = [0u32, 1, 7, 512, 32768, 65535]
        .into_iter()
        .map(BasisIndex::from)
        .collect();
    let before = reference.sample(128, 1027);
    let batch = c.amplitudes_prefix(depth, &queries).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::CutRank);
    for (q, &value) in queries.iter().zip(batch.amplitudes()) {
        let expected = reference.amplitude_wide(q).unwrap();
        assert!((expected - value).norm() < 1e-13);
    }
    let replay = c.run_grouped_prefix(depth).unwrap();
    assert_eq!(before, replay.sample(128, 1027));
}

#[test]
fn every_five_wire_graph_in_a_join_matches_direct_path_summation() {
    // Eleven independent |+> wires couple to every core wire. After their
    // final H they read either all zero or all one, exactly the core parity.
    // This leaves at most 16 compatible paths for an independent oracle.
    let core = [150u32, 41, 7, 82, 1];
    let outside = [3u32, 8, 21, 22, 23, 50, 51, 80, 81, 111, 130];
    let edges: Vec<_> = (0usize..5)
        .flat_map(|b| (0..b).map(move |a| (a, b)))
        .collect();
    let mut base = Circuit::new(151);
    let hadamards: Vec<_> = core
        .iter()
        .chain(&outside)
        .map(|&q| op(Gate::H, &[q], &[]))
        .collect();
    base.steps.push(hadamards.clone());
    for &q in &core {
        for &r in &outside {
            base.steps.push(vec![op(Gate::CZ, &[q, r], &[])]);
        }
    }
    let phases = [1u8, 3, 2, 5, 7];
    base.steps.push(
        core.iter()
            .zip(phases)
            .map(|(&q, k)| op(Gate::ZPow, &[q], &[f32::from(k) / 4.0]))
            .collect(),
    );
    let omega: [Complex64; 8] =
        std::array::from_fn(|k| Complex64::from_polar(1., k as f64 * std::f64::consts::FRAC_PI_4));
    let base_depth = base.steps.len();
    for graph in 0..1usize << edges.len() {
        base.steps.truncate(base_depth);
        for (i, &(a, b)) in edges.iter().enumerate() {
            if graph & (1 << i) != 0 {
                base.steps
                    .push(vec![op(Gate::CZ, &[core[a], core[b]], &[])]);
            }
        }
        base.steps.push(hadamards.clone());
        let y = (graph ^ (graph >> 5)) & 31;
        let mut address = BasisIndex::from(0u8);
        for (i, &q) in core.iter().enumerate() {
            address.set_bit(q.into(), y & (1 << i) != 0);
        }
        let mut odd = address.clone();
        for &q in &outside {
            odd.set_bit(q.into(), true);
        }
        let mut impossible = address.clone();
        impossible.set_bit(outside[0].into(), true);
        let batch = base
            .amplitudes_prefix(usize::MAX, &[address, odd, impossible])
            .unwrap();
        assert_eq!(
            batch.method(),
            AmplitudeBatchMethod::CutRankTree,
            "graph {graph}"
        );
        let mut expected = [Complex64::ZERO; 3];
        for x in 0usize..32 {
            let mut phase = (4 * (x & y).count_ones()) as usize;
            for (i, &k) in phases.iter().enumerate() {
                phase += ((x >> i) & 1) * usize::from(k);
            }
            for (i, &(a, b)) in edges.iter().enumerate() {
                phase += 4 * ((graph >> i) & (x >> a) & (x >> b) & 1);
            }
            expected[(x.count_ones() % 2) as usize] += omega[phase % 8] / 32.0;
        }
        for (value, reference) in batch.amplitudes().iter().zip(expected) {
            assert!((*value - reference).norm() < 3e-15, "graph {graph}");
        }
        assert_eq!(batch.amplitudes()[2], Complex64::ZERO);
    }
}

#[test]
fn projected_walsh_batch_preserves_pinned_phases_and_physical_addresses() {
    use quantsim_core::types::QubitPrep;

    // Eight free wires, nine pinned graph variables, and a spectator in |1>.
    // Test the same logical program on both physical graph representations.
    let edges: Vec<_> = (0usize..17)
        .flat_map(|b| {
            (0..b)
                .filter(move |&a| b == a + 1 || (7 * a + 11 * b) % 13 < 4)
                .map(move |a| (a, b))
        })
        .collect();
    let phases: Vec<_> = (0..17).map(|q| (5 * q + 1) % 8).collect();
    for n in [32usize, 160] {
        let wires = [
            n as u32 - 1,
            8,
            13,
            2,
            3,
            22,
            11,
            12,
            14,
            1,
            5,
            24,
            23,
            19,
            17,
            7,
            4,
        ];
        let mut c = Circuit::new(n);
        c.initial_preps[0] = Some(QubitPrep::One);
        c.steps
            .push(wires.iter().map(|&q| op(Gate::H, &[q], &[])).collect());
        c.steps.push(vec![op(Gate::ZPow, &[0], &[-0.25])]);
        for &(a, b) in &edges {
            c.steps.push(vec![op(Gate::CZ, &[wires[a], wires[b]], &[])]);
        }
        c.steps.push(
            wires
                .iter()
                .zip(&phases)
                .map(|(&q, &p)| op(Gate::ZPow, &[q], &[p as f32 / 4.]))
                .collect(),
        );
        c.steps
            .push(wires[..8].iter().map(|&q| op(Gate::H, &[q], &[])).collect());
        c.steps
            .push(vec![op(Gate::CX, &[wires[0], wires[11]], &[])]);
        let mut keys = Vec::new();
        let mut expected = Vec::new();
        let roots: [Complex64; 8] = std::array::from_fn(|k| {
            Complex64::from_polar(1., k as f64 * std::f64::consts::FRAC_PI_4)
        });
        for i in 0..128usize {
            let y = i * 13007 % (1 << 17);
            let mut address = BasisIndex::from(1u8);
            for (bit, &q) in wires.iter().enumerate() {
                address.set_bit(q.into(), (y >> bit) & 1 != 0);
            }
            address.set_bit(wires[11].into(), ((y >> 11) ^ y) & 1 != 0);
            keys.push(address);
            let sum: Complex64 = (0..256)
                .map(|free| {
                    let path = (y & !255) | free;
                    let local_phase: usize = phases
                        .iter()
                        .enumerate()
                        .map(|(q, &p)| ((path >> q) & 1) * p)
                        .sum();
                    let edges_on = edges
                        .iter()
                        .filter(|&&(a, b)| (path >> a) & (path >> b) & 1 != 0)
                        .count();
                    let sign = ((free & y).count_ones() as usize) + edges_on;
                    roots[(7 + local_phase + 4 * sign) % 8]
                })
                .sum();
            expected.push(sum * 2f64.powf(-12.5));
        }
        keys.push(keys[37].clone());
        keys.push(BasisIndex::from(0u8)); // Impossible spectator outcome.
        expected.extend_from_within(37..38);
        expected.push(Complex64::ZERO);
        let batch = c.amplitudes_prefix(usize::MAX, &keys).unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::GraphPhaseWalsh);
        assert_eq!(batch.amplitudes().len(), expected.len());
        for (actual, reference) in batch.amplitudes().iter().zip(expected) {
            assert!((*actual - reference).norm() < 1e-14);
        }
    }
}
