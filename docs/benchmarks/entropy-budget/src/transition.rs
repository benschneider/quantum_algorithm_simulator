//! Matched public readout on a prepared 100-wire signed star.
use super::{star_shots, Circuit, CompactState, Complex64, N};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{hint::black_box, time::Instant};

pub(super) fn measure(circuit: &Circuit, edges: usize, bit: &impl Fn(usize) -> bool) {
    let mut rng = StdRng::seed_from_u64(13);
    let addresses = (0..256)
        .map(|_| rng.gen::<u128>() & ((1 << N) - 1))
        .collect::<Vec<_>>();
    let exact_shots = star_shots::reference(edges, &[0, 1], bit, 42);
    let exact_amplitudes = addresses
        .iter()
        .map(|&addr| {
            let mut sum = Complex64::ZERO;
            for xy in 0..4 {
                let input = (addr & !3) | xy;
                let mut turns = 2 * (addr & xy).count_ones() as i32;
                for q in 0..N {
                    if input & (1 << q) != 0 {
                        turns += 2 * i32::from(bit(q));
                        if q > 0 && q <= edges && input & 1 != 0 {
                            turns += if bit(N + q - 1) { -1 } else { 1 };
                        }
                    }
                }
                sum += [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I]
                    [turns.rem_euclid(4) as usize];
            }
            sum * 0.5
        })
        .collect::<Vec<_>>();

    for rep in 0..5 {
        let start = Instant::now();
        let CompactState::Grouped(state) = circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("expected grouped state at {edges} edges")
        };
        let build_ns = start.elapsed().as_nanos();
        let slots = state.stored_amplitudes();
        let compact = slots == 2 * (N - edges - 1);
        assert!(compact || slots >= 1 << (edges + 1));
        let mut amplitudes = Vec::with_capacity(addresses.len());
        let start = Instant::now();
        for &addr in &addresses {
            amplitudes.push(state.amplitude(black_box(addr)).unwrap());
        }
        let lookup_ns = start.elapsed().as_nanos();
        let start = Instant::now();
        let first = state.sample(256, 42);
        let first_ns = start.elapsed().as_nanos();
        let start = Instant::now();
        let repeat = state.sample(256, 42);
        let repeat_ns = start.elapsed().as_nanos();
        assert_eq!(first, repeat);
        let missed = first
            .iter()
            .zip(&exact_shots)
            .filter(|(a, b)| a != b)
            .count();
        let error = amplitudes
            .iter()
            .zip(&exact_amplitudes)
            .map(|(a, b)| (a * 2f64.powi(50) - b).norm())
            .fold(0.0, f64::max);
        assert!(error < 1e-10);
        println!(
            "{rep},{compact},{build_ns},{lookup_ns},{first_ns},{repeat_ns},{missed},{error:e}"
        );
    }
}
