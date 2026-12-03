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

// Sum a periodic dense probability vector in address order. Within a single
// binary exponent, translating by an even number of ULPs preserves every
// addition's rounding. Two whole periods give an even advance after at most
// one transient period; omit the repeated scans while this exponent holds.
fn sum_periods(weights: &[f64], mut periods: u64) -> f64 {
    let mut sum = 0.0f64;
    while periods != 0 {
        let start = sum.to_bits();
        let stride = periods.min(2);
        for _ in 0..stride {
            sum = weights.iter().fold(sum, |s, &w| s + w);
        }
        periods -= stride;
        let end = sum.to_bits();
        if end == start {
            break;
        }
        let step = end - start;
        if start >> 52 == end >> 52 && step % 2 == 0 {
            let ceiling = (((end >> 52) + 1) << 52) - 1;
            let skip = (periods / stride).min((ceiling - end) / step);
            sum = f64::from_bits(end + skip * step);
            periods -= skip * stride;
        }
    }
    sum
}

fn verify(width: usize, order: [usize; CORE], chords: &[(usize, usize)]) {
    let mut circuit = Circuit::new(width);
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

    // For fixed exterior bits these edges change only the phase of each
    // dense core amplitude.
    let hub = order[0];
    for q in CORE..width {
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
    let exact_scale = 2.0_f64.powf(-0.5 * (width + targets.len()) as f64);
    let first = dense.iter().position(|&a| a != Complex64::ZERO).unwrap();
    assert_ne!(first, 0, "fixture must exercise minimum-support search");
    assert_eq!(state.basis_slice(), (first as u128, 1));
    assert!((state.reference_phase() - dense[first] / dense[first].norm()).norm() < 1e-15);
    // Successive joins append a wire. The first join puts the higher of the
    // original singleton wires first, which fixes the dense factor address order.
    let mut grouped_order: Vec<_> = order.into_iter().chain(CORE..width).collect();
    grouped_order[..2].sort_unstable_by(|a, b| b.cmp(a));
    let basis: Vec<usize> = (0..1usize << CORE)
        .map(|local| {
            grouped_order[..CORE]
                .iter()
                .enumerate()
                .fold(0, |bits, (i, &q)| bits | ((local >> i & 1) << q))
        })
        .collect();
    let periods = 1u64 << (width - CORE);
    let dense_scale = (width <= f64::MANTISSA_DIGITS as usize).then(|| {
        // Replay the authored H gates and their dense normalizations. Every
        // exterior block repeats the same 4096 masses up to quarter turns.
        let mut scalar = (0..width).fold(1.0, |s, _| s * std::f64::consts::FRAC_1_SQRT_2);
        for k in 1..=targets.len() {
            scalar *= f64::from(std::f32::consts::FRAC_1_SQRT_2);
            let core = dense_core(minus, &edges, &targets[..k]);
            let weights: Vec<_> = basis
                .iter()
                .map(|&q| (core[q] * scalar).norm_sqr())
                .collect();
            scalar /= sum_periods(&weights, periods).sqrt();
        }
        scalar
    });
    let amplitude_scale = if width <= 27 {
        dense_scale.unwrap()
    } else {
        exact_scale
    };
    // Check a complete slice of the wide state for each possible extra phase.
    for count in 0..4 {
        let high = ((1usize << count) - 1) << CORE;
        for (low, &z) in dense.iter().enumerate() {
            let expected = z * UNITS[count * (low >> hub & 1)] * amplitude_scale;
            let got = state.amplitude((low | high) as u128).unwrap();
            assert_eq!(got, expected, "address {}", low | high);
            let scaled = state
                .scaled_amplitude_wide(&((low | high) as u64).into())
                .unwrap();
            assert_eq!(
                scaled.to_complex64(),
                expected,
                "scaled address {}",
                low | high
            );
        }
    }

    if let Some(scalar) = dense_scale {
        let weights: Vec<_> = basis
            .iter()
            .map(|&q| (dense[q] * scalar).norm_sqr())
            .collect();
        let total = sum_periods(&weights, periods);
        for seed in [53, 2026] {
            let mut rng = StdRng::seed_from_u64(seed);
            for shot in state.sample(16, seed) {
                let draw = rng.gen::<f64>() * total;
                let address = shot as u64;
                let low = basis
                    .iter()
                    .position(|&physical| physical as u64 == address % basis.len() as u64)
                    .unwrap();
                let block_start = sum_periods(&weights, address >> CORE);
                let before = weights[..low].iter().fold(block_start, |sum, &w| sum + w);
                assert!(
                    before <= draw && draw < before + weights[low],
                    "address {address}"
                );
            }
        }
        return;
    }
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
        verify(WIDTH, order, &[]);
        verify(WIDTH, order, &[(11, 0)]);
    }
}

#[test]
fn shared_control_cycles_match_dense_readout_in_both_orders() {
    for order in ORDERS {
        // Both cycles meet at control 6.
        verify(WIDTH, order, &[(1, 6), (6, 11)]);
        // Three distinct paths connect control 0 and target 5.
        verify(WIDTH, order, &[(11, 0), (0, 5)]);
    }
}

#[test]
fn narrow_shared_control_cycles_match_factor_order_quantiles() {
    for order in ORDERS {
        for width in [27, 28, 32, 48, 52, 53] {
            verify(width, order, &[(1, 6), (6, 11)]);
        }
    }
}
