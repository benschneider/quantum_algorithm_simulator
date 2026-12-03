//! Matched benchmark on an authored, signed chain with terminal H on odd wires.
#[path = "../alternating_chain.rs"]
mod alternating_chain;
#[path = "../alternating_reference.rs"]
mod alternating_reference;
#[path = "../../../gate-dominance/src/heap.rs"]
mod heap;

use alternating_chain::AlternatingChain;
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{env, fs, time::Instant};

const SEEDS: [u64; 3] = [42, 53, 314159];
const SHOTS: u32 = 256;

fn memory_budget() -> usize {
    5_000_000_000
}

fn fixture(signs: &[bool], edges: &[u8]) -> Circuit {
    let mut c = Circuit::new(signs.len());
    let single = |g, q| Operation::new(g, vec![q as u32], vec![]);
    c.steps
        .push((0..signs.len()).map(|q| single(Gate::H, q)).collect());
    c.steps.push(
        (0..signs.len())
            .filter(|&q| signs[q])
            .map(|q| single(Gate::Z, q))
            .collect(),
    );
    for (q, &w) in edges.iter().enumerate() {
        for _ in 0..if w == 2 { 2 } else { 1 } {
            c.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![q as u32, q as u32 + 1],
                vec![if w == 3 { -0.5 } else { 0.5 }],
            )]);
        }
    }
    c.steps.push(
        (1..signs.len())
            .step_by(2)
            .map(|q| single(Gate::H, q))
            .collect(),
    );
    c
}

fn queries(signs: &[bool], edges: &[u8]) -> Vec<u128> {
    let n = signs.len();
    let mask = (1u128 << n) - 1;
    let mut rng = StdRng::seed_from_u64(9013);
    let mut queries = Vec::new();
    for j in 0..16 {
        let raw = rng.gen::<u128>() & mask;
        let mut occupied = raw;
        let mut signed = 0;
        for q in (1..n).step_by(2) {
            let turn = 2 * u8::from(signs[q])
                + edges[q - 1] * ((raw >> (q - 1)) as u8 & 1)
                + edges.get(q).copied().unwrap_or(0) * ((raw >> (q + 1)) as u8 & 1);
            if turn % 2 == 0 {
                occupied = (occupied & !(1 << q)) | (u128::from(turn % 4 == 2) << q);
            }
            signed |= u128::from(signs[q]) << q;
        }
        queries.extend([
            occupied,
            raw,
            signed ^ (1 << (1 + 2 * (j % (n / 2)))),
            occupied ^ (1 << (j % n)),
        ]);
    }
    queries
}

enum Solver {
    Auto(CompactState),
    Chain(AlternatingChain),
}

impl Solver {
    fn route(&self) -> &'static str {
        match self {
            #[cfg(feature = "report-alternating-route")]
            Self::Auto(CompactState::PairedSite(s)) if s.uses_two_weight_readout() => {
                "mps-two-weight"
            }
            Self::Auto(CompactState::PairedSite(_)) => "mps",
            Self::Auto(CompactState::Grouped(_)) => "grouped",
            Self::Chain(_) => "two-weight",
            _ => panic!("unexpected route for a connected non-Clifford chain"),
        }
    }
    fn amplitude(&self, word: u128) -> Complex64 {
        match self {
            Self::Auto(CompactState::PairedSite(s)) => s.amplitude_wide(&word.into()).unwrap(),
            Self::Auto(CompactState::Grouped(s)) => s.amplitude(word).unwrap(),
            Self::Chain(s) => s.amplitude(word),
            _ => unreachable!(),
        }
    }
    fn sample(&self, count: u32, seed: u64, paired: bool) -> Vec<u128> {
        match self {
            Self::Auto(CompactState::PairedSite(s)) => s
                .sample_wide(count, seed)
                .into_iter()
                .map(|v: BasisIndex| u128::try_from(v).unwrap())
                .collect(),
            Self::Auto(CompactState::Grouped(s)) => s.sample(count, seed),
            Self::Chain(s) if paired => s.sample_pairs(count, seed),
            Self::Chain(s) => s.sample(count, seed),
            _ => unreachable!(),
        }
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: usize = args[2].parse().unwrap();
    assert!((10..=100).contains(&n) && n % 2 == 0);
    let seed: u64 = args[3].parse().unwrap();
    let mut rng = StdRng::seed_from_u64(seed);
    let signs: Vec<bool> = (0..n).map(|_| rng.gen()).collect();
    let edges: Vec<u8> = (1..n).map(|_| rng.gen_range(1..=3)).collect();
    assert!(edges.iter().any(|&e| e != 2));
    let queries = queries(&signs, &edges);
    let path = &args[5];
    let count = args.get(6).map_or(SHOTS, |s| s.parse().unwrap());
    if args[1] == "check" {
        let bytes = fs::read(path).unwrap();
        let mut chunks = bytes.chunks_exact(16);
        let (mut zeros, mut zero_exact, mut nonzero_error, mut zero_abs) = (0, 0, 0.0f64, 0.0f64);
        for &word in &queries {
            let raw = chunks.next().unwrap();
            let value = Complex64::new(
                f64::from_le_bytes(raw[..8].try_into().unwrap()),
                f64::from_le_bytes(raw[8..].try_into().unwrap()),
            );
            let exact = alternating_reference::amplitude(&signs, &edges, word);
            assert!(value.re.is_finite() && value.im.is_finite());
            if exact == Complex64::ZERO {
                zeros += 1;
                zero_exact += usize::from(value == exact);
                zero_abs = zero_abs.max(value.norm());
            } else {
                nonzero_error = nonzero_error.max((value - exact).norm() / exact.norm());
            }
        }
        let mut matches = 0;
        for seed in SEEDS {
            let words: Vec<_> = chunks
                .by_ref()
                .take(count as usize)
                .map(|s| u128::from_le_bytes(s.try_into().unwrap()))
                .collect();
            assert_eq!(words.len(), count as usize);
            matches += alternating_reference::check_shots(&signs, &edges, &args[4], seed, &words);
        }
        assert!(chunks.next().is_none() && chunks.remainder().is_empty());
        println!("{zeros},{zero_exact},{zero_abs:e},{nonzero_error:e},{matches}");
        return;
    }
    let heap_baseline = heap::start();
    let start = Instant::now();
    let circuit = fixture(&signs, &edges);
    let authored = start.elapsed();
    let state = match args[1].as_str() {
        "auto" => Solver::Auto(circuit.run_compact_prefix(circuit.steps.len()).unwrap()),
        "two-weight" => Solver::Chain(
            AlternatingChain::from_circuit(&circuit).expect("eligible signed alternating chain"),
        ),
        _ => panic!("unknown solver"),
    };
    let prepared = start.elapsed();
    let amplitudes: Vec<_> = queries.iter().map(|&word| state.amplitude(word)).collect();
    let looked_up = start.elapsed();
    let shots: Vec<_> = SEEDS
        .into_iter()
        .map(|seed| state.sample(count, seed, args[4] == "mps"))
        .collect();
    let elapsed = start.elapsed();
    let heap_bytes = heap::peak() - heap_baseline;
    let route = state.route();
    let gates: usize = circuit.steps.iter().map(Vec::len).sum();
    // Write only after timing. Check separately so the exact oracle never contributes to solver peak RSS.
    let mut evidence = Vec::new();
    for z in amplitudes {
        evidence.extend(z.re.to_le_bytes());
        evidence.extend(z.im.to_le_bytes());
    }
    for word in shots.into_iter().flatten() {
        evidence.extend(word.to_le_bytes());
    }
    fs::write(path, evidence).unwrap();
    println!(
        "{route},{gates},{},{},{},{},{},{heap_bytes}",
        authored.as_nanos(),
        (prepared - authored).as_nanos(),
        (looked_up - prepared).as_nanos(),
        (elapsed - looked_up).as_nanos(),
        elapsed.as_nanos()
    );
}
