//! Guarded production readout on signed phase trees and matched controls.
#[path = "../../../gate-dominance/src/heap.rs"]
mod heap;
#[path = "../tree_source.rs"]
mod tree_source;

use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
    BasisIndex,
};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
use std::{env, fmt::Write, fs, time::Instant};

fn memory_budget() -> usize {
    5_000_000_000
}

struct Fixture {
    wires: Vec<usize>,
    signs: Vec<bool>,
    edges: Vec<(usize, usize, u8)>,
    targets: Vec<usize>,
}

impl Fixture {
    fn new(n: usize, family: &str, layout: &str, mask: &[u8], k: usize) -> Self {
        assert!((2..=500).contains(&n) && k <= 2 * n - 1 && mask.len() * 8 >= k);
        let bit = |i: usize| i < k && mask[i / 8] & (1 << (i % 8)) != 0;
        let mut wires: Vec<_> = (0..n).collect();
        if layout == "shuffled" {
            wires.shuffle(&mut StdRng::seed_from_u64(4517));
        } else {
            assert_eq!(layout, "natural");
        }
        let mut signs = vec![false; n];
        let mut edges = Vec::new();
        let mut targets = Vec::new();
        let mut depth = vec![0; n];
        for i in 0..n {
            signs[wires[i]] = bit(i);
            if i == 0 {
                continue;
            }
            let parent = match family {
                "tree" => (i - 1) / 2,
                "star" => 0,
                "chain" | "ring" | "shared" | "disjoint" => i - 1,
                _ => panic!("unknown graph"),
            };
            depth[i] = depth[parent] + 1;
            edges.push((wires[parent], wires[i], if bit(n + i - 1) { 3 } else { 1 }));
            if depth[i] % 2 == 1 {
                targets.push(wires[i]);
            }
        }
        if family == "ring" {
            assert!(n >= 4 && n.is_multiple_of(2));
            edges.push((wires[n - 1], wires[0], 1));
        } else if matches!(family, "shared" | "disjoint") {
            assert!(n >= 12 && n.is_multiple_of(2));
            let span = 2 * (n / 6) + 1;
            let control = span + 1;
            let (a, b) = if family == "shared" {
                (1, control)
            } else {
                (0, control - 1)
            };
            edges.push((wires[a], wires[b], 1));
            edges.push((wires[control], wires[control + span], 1));
        }
        Self {
            wires,
            signs,
            edges,
            targets,
        }
    }
    fn circuit(&self) -> Circuit {
        let n = self.signs.len();
        let single = |g, q| Operation::new(g, vec![q as u32], vec![]);
        let mut c = Circuit::new(n);
        c.steps.push((0..n).map(|q| single(Gate::H, q)).collect());
        c.steps.push(
            (0..n)
                .filter(|&q| self.signs[q])
                .map(|q| single(Gate::Z, q))
                .collect(),
        );
        for &(a, b, t) in &self.edges {
            c.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![a as u32, b as u32],
                vec![if t == 3 { -0.5 } else { 0.5 }],
            )]);
        }
        c.steps
            .push(self.targets.iter().map(|&q| single(Gate::H, q)).collect());
        c
    }

    fn probes(&self) -> Vec<BasisIndex> {
        let n = self.signs.len();
        if n <= 12 {
            return (0..1usize << n).map(BasisIndex::from).collect();
        }
        let mut rng = StdRng::seed_from_u64(1841);
        (0..64)
            .map(|i| {
                let mut x = BasisIndex::ZERO;
                for &q in &self.wires {
                    x.set_bit(q as u64, rng.gen());
                }
                if i % 2 == 0 {
                    // Half the probes satisfy every forced target bit.
                    for &t in &self.targets {
                        let mut phase = 2 * u8::from(self.signs[t]);
                        for &(a, b, w) in &self.edges {
                            if a == t || b == t {
                                let neighbor = if a == t { b } else { a };
                                phase = phase.wrapping_add(w * u8::from(x.bit(neighbor as u64)));
                            }
                        }
                        if phase % 2 == 0 {
                            x.set_bit(t as u64, phase % 4 == 2);
                        }
                    }
                }
                x
            })
            .collect()
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: usize = args[1].parse().unwrap();
    let count: u32 = args[6].parse().unwrap();
    let seed: u64 = args[7].parse().unwrap();
    let mask: Vec<_> = args[5]
        .as_bytes()
        .chunks_exact(2)
        .map(|c| u8::from_str_radix(std::str::from_utf8(c).unwrap(), 16).unwrap())
        .collect();
    let fixture = Fixture::new(n, &args[2], &args[3], &mask, args[4].parse().unwrap());
    if args.get(9).is_some_and(|arg| arg == "check-source") {
        tree_source::check(
            &fixture.circuit(),
            &fixture.wires,
            &fixture.edges,
            &mask,
            args[4].parse().unwrap(),
        );
        return;
    }
    let queries = fixture.probes();
    println!("starting");
    let base = heap::start();
    let start = Instant::now();
    let circuit = fixture.circuit();
    let authored = start.elapsed();
    let input = heap::start();
    let gates: usize = circuit.steps.iter().map(Vec::len).sum();
    println!("prepared,{gates},{}", input - base);
    let evolution = Instant::now();
    let state = circuit.run_compact_prefix(circuit.steps.len()).unwrap();
    let evolved = evolution.elapsed();
    let peak_build = heap::peak();
    let after_state = heap::start();
    if env::var_os("TREE_TRACE_STAGES").is_some() {
        println!("evolved");
    }
    let measure_support = args.get(9).is_some_and(|arg| arg == "measure-support");
    let support = if measure_support {
        if let CompactState::Grouped(s) = &state {
            let start = Instant::now();
            let (first, stride) = s.basis_slice_wide();
            Some((first, stride, start.elapsed()))
        } else {
            None
        }
    } else {
        None
    };
    let lookup = Instant::now();
    let amplitudes: Vec<_> = queries
        .iter()
        .map(|x| match &state {
            CompactState::PairedSite(s) => s.amplitude_wide(x).unwrap(),
            CompactState::Grouped(s) => s.amplitude_wide(x).unwrap(),
            _ => panic!("unexpected backend"),
        })
        .collect();
    let looked = lookup.elapsed();
    if env::var_os("TREE_TRACE_STAGES").is_some() {
        println!("looked_up");
    }
    let sample = Instant::now();
    let shots = match &state {
        CompactState::PairedSite(s) => s.sample_wide(count, seed),
        CompactState::Grouped(s) => s.sample_wide(count, seed),
        _ => unreachable!(),
    };
    let sampled = sample.elapsed();
    let elapsed =
        authored + evolved + looked + sampled + support.as_ref().map(|s| s.2).unwrap_or_default();
    let peak = heap::peak().max(peak_build) - base;
    let (route, wires) = match &state {
        CompactState::PairedSite(s) => (
            if s.uses_two_weight_readout() {
                "mps-two-weight"
            } else {
                "mps"
            },
            (0..n as u32).collect::<Vec<_>>(),
        ),
        CompactState::Grouped(s) => ("grouped", s.group_wires(0).unwrap().to_vec()),
        _ => unreachable!(),
    };
    let mut evidence = format!("fixture {n} {route} {count} {seed}\n");
    for (q, &v) in fixture.signs.iter().enumerate() {
        writeln!(evidence, "sign {q} {}", u8::from(v)).unwrap();
    }
    for (a, b, t) in fixture.edges {
        writeln!(evidence, "edge {a} {b} {t}").unwrap();
    }
    for t in fixture.targets {
        writeln!(evidence, "target {t}").unwrap();
    }
    write!(evidence, "wires").unwrap();
    for wire in wires {
        write!(evidence, " {wire}").unwrap();
    }
    writeln!(evidence).unwrap();
    for (x, v) in queries.into_iter().zip(amplitudes) {
        writeln!(evidence, "amp {x:x} {:.17e} {:.17e}", v.re, v.im).unwrap();
    }
    for x in shots {
        writeln!(evidence, "shot {x:x}").unwrap();
    }
    fs::write(&args[8], evidence).unwrap();
    if let Some((first, stride, duration)) = support {
        println!("support,{first:x},{stride:x},{}", duration.as_nanos());
    }
    println!(
        "done,{route},{},{},{},{},{},{},{}",
        after_state - input,
        peak,
        authored.as_nanos(),
        evolved.as_nanos(),
        looked.as_nanos(),
        sampled.as_nanos(),
        elapsed.as_nanos()
    );
}
