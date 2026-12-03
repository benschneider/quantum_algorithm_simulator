//! One guarded 100-wire star with a terminal H on its first k leaves.
#[path = "../../../gate-dominance/src/heap.rs"]
mod heap;
#[path = "../leaf_reference.rs"]
mod leaf_reference;

use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
use std::time::Instant;

const WIDTH: usize = 100;
const ALL: u128 = (1u128 << WIDTH) - 1;

fn memory_budget() -> usize {
    5_000_000_000
}

fn circuit(width: usize, k: usize, bit: &impl Fn(usize) -> bool) -> Circuit {
    let mut circuit = Circuit::new(width);
    circuit.steps.push(
        (0..width as u32)
            .map(|q| Operation::new(Gate::H, vec![q], vec![]))
            .collect(),
    );
    circuit.steps.push(
        (0..width as u32)
            .filter(|&q| bit(q as usize))
            .map(|q| Operation::new(Gate::Z, vec![q], vec![]))
            .collect(),
    );
    for leaf in 1..width as u32 {
        let sign = if bit(width + leaf as usize - 1) {
            -0.5
        } else {
            0.5
        };
        circuit
            .steps
            .push(vec![Operation::new(Gate::CZPow, vec![0, leaf], vec![sign])]);
    }
    circuit.steps.push(
        (1..=k as u32)
            .map(|leaf| Operation::new(Gate::H, vec![leaf], vec![]))
            .collect(),
    );
    circuit
}

fn probes(k: usize, bit: &impl Fn(usize) -> bool) -> Vec<u128> {
    let mixed = (1u128 << (k + 1)) - 2;
    let signs = (1..=k)
        .filter(|&q| bit(q))
        .fold(0u128, |bits, q| bits | (1 << q));
    let mut addresses = Vec::new();
    for pattern in [0, ALL, ALL / 3, ALL / 7, ALL / 11, (ALL / 5) << 1] {
        let occupied = (pattern & !(mixed | 1)) | signs;
        addresses.extend([occupied, occupied ^ (1 << k), pattern | 1]);
    }
    addresses.sort_unstable();
    addresses.dedup();
    addresses
}

fn main() {
    let mut args = std::env::args().skip(1);
    let k: usize = args.next().unwrap().parse().unwrap();
    assert!((5..WIDTH).contains(&k));
    let mask = args.next().unwrap();
    let bytes: Vec<_> = mask
        .as_bytes()
        .chunks_exact(2)
        .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
        .collect();
    assert!(bytes.len() * 8 >= 2 * WIDTH - 1);
    let bit = |q: usize| bytes[q / 8] & (1 << (q % 8)) != 0;
    let circuit = circuit(WIDTH, k, &bit);
    let gate_count = circuit.steps.iter().map(Vec::len).sum::<usize>();
    let start_heap = heap::start();
    let start = Instant::now();
    let state = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
    let evolution_ns = start.elapsed().as_nanos();
    let peak_heap = heap::peak() - start_heap;
    let retained = heap::start() - start_heap;
    let CompactState::Grouped(state) = state else {
        panic!("expected grouped star")
    };
    assert_eq!(state.largest_group_size(), WIDTH);
    let probes = probes(k, &bit);
    let start = Instant::now();
    let amplitudes = probes
        .iter()
        .map(|&address| state.amplitude(address).unwrap())
        .collect::<Vec<_>>();
    let lookup_ns = start.elapsed().as_nanos();
    let mut max_error = 0.0f64;
    let mut zeros = 0;
    for (&address, actual) in probes.iter().zip(amplitudes) {
        let exact = leaf_reference::amplitude(k, &bit, address);
        if exact.norm_sqr() == 0.0 {
            assert_eq!(actual, exact, "forbidden amplitude at {address:x}");
            zeros += 1;
        } else {
            let error = (actual - exact).norm() / exact.norm();
            assert!(
                error < 1e-12,
                "k={k}, address {address:x}, relative error {error:e}"
            );
            max_error = max_error.max(error);
        }
    }
    assert!(zeros > 0 && zeros < probes.len());
    let mut sampling_ns = 0;
    for seed in [42, 53, 314159] {
        let start = Instant::now();
        let actual = state.sample(256, seed);
        sampling_ns += start.elapsed().as_nanos();
        let exact = leaf_reference::shots(k, &bit, seed, 256);
        assert_eq!(actual.len(), 256);
        assert_eq!(exact.len(), 256);
        if let Some(i) = actual.iter().zip(&exact).position(|(a, b)| a != b) {
            panic!(
                "k={k}, seed={seed}, shot {i}: {:x} != {:x}",
                actual[i], exact[i]
            );
        }
    }
    println!("{gate_count},{retained},{peak_heap},{evolution_ns},{},{zeros},{max_error:e},{lookup_ns},768,{sampling_ns}", probes.len());
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    // The initial join orders leaf 1 before the hub in the factor-local address.
    fn local(address: u64) -> u64 {
        (address & !3) | ((address & 1) << 1) | ((address & 2) >> 1)
    }

    #[test]
    fn narrow_draws_land_in_their_exact_cdf_intervals() {
        for width in [17, 32, 53] {
            for k in [6, width - 1] {
                let bit = |q: usize| matches!(q % 7, 0 | 2 | 5);
                let circuit = circuit(width, k, &bit);
                let CompactState::Grouped(state) =
                    circuit.run_compact_prefix(circuit.steps.len()).unwrap()
                else {
                    panic!("expected a grouped star");
                };
                let signs = (1..=k).filter(|&q| bit(q)).fold(0, |v, q| v | 1u64 << q);
                // In each block of 2^(k+1) addresses, all hub-one words have
                // unit mass. Exactly one hub-zero word has mass 2^k.
                let period = 1u64 << (k + 1);
                let mass_before = |end: u64| {
                    let ones = end / 4 * 2 + (end % 4).saturating_sub(2);
                    let zeros = end / period + u64::from(end % period > local(signs));
                    ones + (zeros << k)
                };
                let total = 1u64 << width;
                assert_eq!(mass_before(total), total);
                for seed in [42, 53, 314159] {
                    let mut rng = StdRng::seed_from_u64(seed);
                    for shot in state.sample(256, seed) {
                        let address = local(shot as u64);
                        let draw = (rng.gen::<f64>() * total as f64) as u64;
                        assert!(
                            (mass_before(address)..mass_before(address + 1)).contains(&draw),
                            "width={width}, k={k}, seed={seed}, shot={shot:x}, draw={draw}"
                        );
                    }
                }
                for address in [0, signs, signs ^ 2, signs | 1, total - 1] {
                    let exact = leaf_reference::analytic(width, k, &bit, address.into());
                    let actual = state.amplitude(address.into()).unwrap();
                    assert!((actual - exact).norm() <= 1e-12 * exact.norm());
                }
            }
        }
    }
}
