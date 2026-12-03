use super::{edge, grouped, h, Circuit, QubitPrep};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};

const CORE: usize = 12;
const WIDTH: usize = 54;
const UNITS: [Complex64; 4] = [
    Complex64::ONE,
    Complex64::I,
    Complex64::new(-1., 0.),
    Complex64::new(0., -1.),
];

// Direct dense evolution on the core wires. Each intermediate amplitude is a
// Gaussian integer until we apply the common normalization at readout.
fn dense_core(minus: usize, edges: &[(usize, usize, usize)], targets: &[usize]) -> Vec<Complex64> {
    let mut vector: Vec<_> = (0..1usize << CORE)
        .map(|bits| {
            let mut turns = 2 * (bits & minus).count_ones() as usize;
            for &(a, b, weight) in edges {
                turns += weight * (bits >> a & 1) * (bits >> b & 1);
            }
            UNITS[turns % 4]
        })
        .collect();
    for &q in targets {
        let stride = 1 << q;
        for block in vector.chunks_exact_mut(2 * stride) {
            let (low, high) = block.split_at_mut(stride);
            for (a, b) in low.iter_mut().zip(high) {
                (*a, *b) = (*a + *b, *a - *b);
            }
        }
    }
    vector
}

fn verify(order: [usize; CORE], chords: &[(usize, usize)]) {
    let mut circuit = Circuit::new(WIDTH);
    circuit.initial_preps.fill(Some(QubitPrep::Plus));
    let mut minus = 0;
    for q in [order[1], order[4], order[7]] {
        circuit.initial_preps[q] = Some(QubitPrep::Minus);
        minus |= 1 << q;
    }
    let mut edges = Vec::new();
    for i in 0..CORE - 1 {
        let (a, b) = (order[i], order[i + 1]);
        let weight = [3, 1, 2, 1, 3][i % 5];
        edges.push((a, b, weight));
        let turn = if weight == 3 { -0.5 } else { 0.5 };
        edge(&mut circuit, a as u32, b as u32, turn);
        if weight == 2 {
            edge(&mut circuit, a as u32, b as u32, turn);
        }
    }

    for &(a, b) in chords {
        edges.push((order[a], order[b], 1));
        edge(&mut circuit, order[a] as u32, order[b] as u32, 0.5);
    }

    // Exterior-only edges bring the connected factor above 53 wires. For fixed
    // exterior bits they change only the phase of each dense core amplitude.
    let hub = order[0];
    for q in CORE..WIDTH {
        edge(&mut circuit, hub as u32, q as u32, 0.5);
    }
    let targets = [7, 3, 11, 1, 9, 5].map(|i| order[i]);
    circuit
        .steps
        .push(targets.iter().map(|&q| h(q as u32)).collect());
    let state = grouped(&circuit);
    assert_eq!(
        state.stored_amplitudes(),
        0,
        "expected conditional phase readout"
    );
    let dense = dense_core(minus, &edges, &targets);
    let scale = 2.0_f64.powi(-((WIDTH + targets.len()) as i32 / 2));
    let first = dense.iter().position(|&a| a != Complex64::ZERO).unwrap();
    assert_ne!(first, 0, "fixture must exercise minimum-support search");
    assert_eq!(state.basis_slice(), (first as u128, 1));
    assert!((state.reference_phase() - dense[first] / dense[first].norm()).norm() < 1e-15);

    // Check a complete slice of the wide state for each possible extra phase.
    for count in 0..4 {
        let high = ((1usize << count) - 1) << CORE;
        for (low, &z) in dense.iter().enumerate() {
            let expected = z * UNITS[count * (low >> hub & 1)] * scale;
            let got = state.amplitude((low | high) as u128).unwrap();
            assert_eq!(got, expected, "address {}", low | high);
        }
    }

    // Successive edges append one wire to the factor. The first join places
    // the higher of the original singleton wires first.
    let mut grouped_order: Vec<_> = order.into_iter().chain(CORE..WIDTH).collect();
    grouped_order[..2].sort_unstable_by(|a, b| b.cmp(a));
    let target_mask = targets.iter().fold(0usize, |mask, &q| mask | 1 << q);
    let outputs: Vec<_> = (0..1 << CORE).filter(|x| x & !target_mask == 0).collect();
    for seed in [53, 2026] {
        let mut rng = StdRng::seed_from_u64(seed);
        for shot in state.sample(128, seed) {
            let mut bits = 0u64;
            for &q in &grouped_order {
                if (target_mask as u64) & (1 << q) == 0 && rng.gen::<bool>() {
                    bits |= 1 << q;
                }
            }
            // Sum exact dense masses over all completions after each observed
            // output. Consume a shared random bit only on a 50:50 branch.
            let exterior = bits as usize & ((1 << CORE) - 1);
            let mut fixed = 0;
            for q in targets {
                let mut mass = [0.0; 2];
                for &output in &outputs {
                    if (output ^ bits as usize) & fixed == 0 {
                        mass[output >> q & 1] += dense[exterior | output].norm_sqr();
                    }
                }
                let one = if mass[0] == mass[1] {
                    assert!(mass[0] > 0.0);
                    rng.gen()
                } else {
                    assert!(mass.contains(&0.0));
                    mass[1] > 0.0
                };
                bits |= u64::from(one) << q;
                fixed |= 1 << q;
            }
            assert_eq!(shot, u128::from(bits));
        }
    }
}

const ORDERS: [[usize; CORE]; 2] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
    [9, 3, 4, 2, 5, 10, 1, 11, 8, 6, 0, 7],
];

#[test]
fn open_and_closed_incidence_chains_match_dense_readout_in_both_orders() {
    for order in ORDERS {
        verify(order, &[]);
        verify(order, &[(11, 0)]);
    }
}

#[test]
fn shared_control_cycles_match_dense_readout_in_both_orders() {
    for order in ORDERS {
        // Both cycles meet at control 6.
        verify(order, &[(1, 6), (6, 11)]);
        // Three distinct paths connect control 0 and target 5.
        verify(order, &[(11, 0), (0, 5)]);
    }
}
