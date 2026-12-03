//! Signed-phase replay through the experimental forest-order QDD.
use super::{apply_edge, heap, remap, Fixture, Instant, MEMORY_BUDGET};
use std::sync::atomic::Ordering::Relaxed;

pub(super) fn run(args: &[String]) {
    const N: usize = 100;
    let family = args[0].as_str();
    assert!(matches!(family, "star" | "chain"));
    let edge_count: usize = args[1].parse().unwrap();
    let entropy: usize = args[2].parse().unwrap();
    assert!(edge_count < N && (entropy == 0 || entropy == N + edge_count));
    MEMORY_BUDGET.store(args[4].parse().unwrap(), Relaxed);
    let mask = args[3].as_bytes();
    let bit = |i: usize| -> bool {
        if i >= entropy {
            return false;
        }
        let start = 2 * (i / 8);
        let byte =
            u8::from_str_radix(std::str::from_utf8(&mask[start..start + 2]).unwrap(), 16).unwrap();
        byte >> (i % 8) & 1 != 0
    };
    let circuit = Fixture {
        n: N,
        signs: (0..N).map(bit).collect(),
        edges: (0..edge_count)
            .map(|i| {
                (
                    if family == "star" { 0 } else { i },
                    i + 1,
                    if bit(N + i) { -1 } else { 1 },
                )
            })
            .collect(),
        hub: 0,
        final_h: false,
    };
    let gate_count = N + circuit.signs.iter().filter(|s| **s).count() + edge_count;
    let baseline = heap::start();
    let start = Instant::now();
    let (order, levels) = circuit.frontier_order("forest");
    let mut dd = circuit.prepare(&levels);
    for &edge in &circuit.edges {
        apply_edge(&mut dd, &levels, edge);
    }
    let ns = start.elapsed().as_nanos();
    let peak = heap::peak() - baseline;
    let retained = heap::start() - baseline;
    let all = (1u128 << N) - 1;
    let mut error = 0f64;
    for addr in [
        0,
        1,
        all,
        all / 3,
        (all / 3) << 1,
        all / 5,
        all >> 1,
        (1 << 99) | 1,
    ] {
        let actual = dd.amplitude_wide(&remap(addr, &levels).into()).unwrap() * 2f64.powi(50);
        let diff = (actual - circuit.scaled_amplitude(addr)).norm();
        assert!(diff.is_finite() && diff < 1e-10);
        error = error.max(diff);
    }
    let nodes = dd.node_count();
    println!("{order},{gate_count},{retained},{peak},{error:e},{ns},{nodes}");
}
