#[cfg(target_arch = "wasm32")]
use super::Instant;
use quantsim_core::core::pauli_response::{LinearParityPlan, ParityLookupCost};
#[cfg(not(target_arch = "wasm32"))]
use std::time::Instant;

fn features(c: ParityLookupCost) -> [f64; 10] {
    [
        c.packed_sources as f64,
        c.alias_bins as f64,
        c.alias_tables as f64,
        c.convolution_work as f64,
        if c.convolution_work > 0 {
            c.packed_sources as f64
        } else {
            0.
        },
        1.,
        c.alias_tables as f64,
        c.scalar_factors as f64,
        c.scalar_bits.saturating_sub(c.scalar_factors) as f64,
        c.scalar_flips as f64,
    ]
}
fn score(c: ParityLookupCost, shots: usize, weights: &[f64], scale: f64) -> f64 {
    let scale = if c.convolution_work > 0 { scale } else { 1. };
    features(c)
        .iter()
        .zip(weights)
        .enumerate()
        .map(|(i, (v, w))| v * w * if i < 5 { scale } else { shots as f64 })
        .sum()
}
pub(super) fn run(
    plan: &LinearParityPlan,
    p: &[f64],
    rate: f64,
    shots: usize,
    bytes: usize,
    spec: &str,
    build: u128,
) {
    let weights: Vec<f64> = spec
        .split(',')
        .skip(1)
        .map(|x| x.parse().unwrap())
        .collect();
    assert!(weights.is_empty() || matches!(weights.len(), 10 | 11));
    let make = || plan.sampler(p, rate, 37640).unwrap();
    let options = make().lookup_costs(bytes, 1 << 26).unwrap();
    let n = options.len() + usize::from(!weights.is_empty()) + usize::from(weights.len() == 11);
    let mut buf = vec![0; make().words()];
    println!("{build}");
    for repeat in 0..9 {
        for idx in 0..n {
            let method = (repeat + if repeat % 2 == 0 { idx } else { n - 1 - idx }) % n;
            let start = Instant::now();
            let s = make();
            let source = start.elapsed().as_nanos();
            let start = Instant::now();
            let (choice, c) = if method >= options.len() {
                let scale = if method == options.len() {
                    1.
                } else {
                    weights[10]
                };
                choose(
                    s.lookup_costs(bytes, 1 << 26).unwrap(),
                    shots,
                    &weights,
                    scale,
                )
            } else {
                (method, options[method])
            };
            let decision = start.elapsed().as_nanos();
            let start = Instant::now();
            let mut s = s.with_sampling_lookup(bytes, c.convolution_work, c.group_bits);
            let prep = start.elapsed().as_nanos();
            assert_eq!(s.lookup_bytes(), c.payload_bytes);
            let mut digest = 0u64;
            let start = Instant::now();
            for _ in 0..shots {
                s.draw(&mut buf).unwrap();
                for &x in &buf {
                    digest = digest.rotate_left(7) ^ x;
                }
            }
            let draw = start.elapsed().as_nanos();
            if repeat >= 2 {
                print!(
                    "{} {choice} {source} {decision} {prep} {draw} {digest} {}",
                    if method >= options.len() {
                        5 + (method - options.len())
                    } else {
                        method
                    },
                    c.payload_bytes
                );
                for x in features(c) {
                    print!(" {x}");
                }
                println!();
            }
        }
    }
}

pub(super) fn choose(
    options: Vec<ParityLookupCost>,
    shots: usize,
    weights: &[f64],
    scale: f64,
) -> (usize, ParityLookupCost) {
    options
        .into_iter()
        .enumerate()
        .min_by(|(_, x), (_, y)| {
            score(*x, shots, weights, scale).total_cmp(&score(*y, shots, weights, scale))
        })
        .unwrap()
}
