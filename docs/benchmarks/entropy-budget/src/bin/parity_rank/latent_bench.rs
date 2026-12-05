//! Change-of-basis experiment for terminal sign-phase readout.
use super::{
    automatic, decode, elapsed, factored, latent, latent_draw, latent_prefix, prepared, rss_bytes,
    Op, SHOTS,
};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
use std::time::Instant;

struct Fixture {
    wires: Vec<usize>,
    ops: Vec<Op>,
    cx: Vec<(usize, usize)>,
    offset: u64,
    queries: Vec<u64>,
}
impl Fixture {
    fn new(n: usize, layout: u64, family: &str) -> Self {
        let mut wires: Vec<_> = (0..n).collect();
        if layout != 0 {
            wires.shuffle(&mut StdRng::seed_from_u64(layout));
        }
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        for q in wires.chunks_exact(3) {
            ops.push(Op::Ccz(q[0], q[1], q[2]));
        }
        for b in 0..n / 3 - 1 {
            let i = 3 * b;
            if family.ends_with("coupled") {
                ops.push(Op::Cz(wires[i + 2], wires[i + 3]));
            } else {
                ops.push(Op::Cz(wires[i], wires[i + 1]));
            }
        }
        let mut cx = Vec::new();
        for i in 0..n - 1 {
            let (a, b) = if family == "visible" {
                let base = 3 * (i / 3);
                (base + i % 3, base + (i + 1) % 3)
            } else {
                (i, i + 1)
            };
            cx.push((wires[a], wires[b]));
        }
        if family.starts_with("scrambled") {
            let mut rng = StdRng::seed_from_u64(3917);
            let mut permutation: Vec<_> = (0..n).collect();
            for _ in 0..6 {
                permutation.shuffle(&mut rng);
                cx.extend(
                    permutation
                        .chunks_exact(2)
                        .map(|p| (wires[p[0]], wires[p[1]])),
                );
            }
        }
        ops.extend(cx.iter().map(|&(a, b)| Op::Cx(a, b)));
        ops.push(Op::Z(wires[n - 1]));
        ops.extend((0..n).map(Op::H));
        let offset = 1 << wires[n - 1];
        let mut queries = vec![0, offset, (1 << n) - 1];
        let mut rng = StdRng::seed_from_u64(771);
        queries.extend((3..64).map(|_| rng.gen_range(0..1u64 << n)));
        Self {
            wires,
            ops,
            cx,
            offset,
            queries,
        }
    }
    // Propagate the output label back through the known CX network, then
    // independently sum eight signs in each original physical input triple.
    fn exact(&self, out: u64) -> f64 {
        let mut label = out ^ self.offset;
        for &(c, t) in self.cx.iter().rev() {
            label ^= ((label >> t) & 1) << c;
        }
        let mut numerator = 1i128;
        for (b, w) in self.wires.chunks_exact(3).enumerate() {
            let local =
                ((label >> w[0]) & 1) | (((label >> w[1]) & 1) << 1) | (((label >> w[2]) & 1) << 2);
            let local_sum: i128 = (0..8u64)
                .map(|x| {
                    let neg = (x == 7)
                        ^ (b + 1 < self.wires.len() / 3 && x & 3 == 3)
                        ^ ((x & local).count_ones() % 2 == 1);
                    if neg {
                        -1
                    } else {
                        1
                    }
                })
                .sum();
            numerator *= local_sum;
        }
        numerator as f64 / (1u64 << self.wires.len()) as f64
    }
    fn oracle_shots(&self, index: &latent::Index, seed: u64) -> Vec<u64> {
        // Each triple flips one sign out of eight, even with its optional CZ.
        // Zero has weight nine, each of the remaining seven labels weight one.
        let mut rng = StdRng::seed_from_u64(seed);
        let mut out = vec![self.offset; SHOTS];
        for block in &index.blocks {
            assert_eq!(block.masks.len(), 3);
            for shot in &mut out {
                let digit = ((rng.gen::<f64>() * 16.) as u64).saturating_sub(8);
                for (i, &mask) in block.masks.iter().enumerate() {
                    if digit & (1 << i) != 0 {
                        *shot ^= mask;
                    }
                }
            }
        }
        out
    }
}

fn verify(f: &Fixture, c: &super::Circuit, family: &str, layout: u64) -> Result<(), String> {
    let n = c.num_qubits;
    let ops = decode(c)?;
    let wire = factored::compile(n, &ops, 16);
    let indexed = latent::compile(n, &ops, 16);
    if family.ends_with("coupled") && n > 16 {
        assert!(indexed.err().is_some_and(|s| s.contains("limit")));
        assert!(wire.is_err());
        println!("{family},{n},{layout},declined,,,,,,,,,,,,,");
        return Ok(());
    }
    let index = indexed?;
    assert_eq!(
        index.ranks(),
        if family.ends_with("coupled") {
            vec![n]
        } else {
            vec![3; n / 3]
        }
    );
    assert_eq!(wire.is_ok(), family == "visible" || n <= 16);
    let queries = if n <= 15 {
        (0..1u64 << n).collect()
    } else {
        f.queries.clone()
    };
    let dense = if n <= 15 {
        Some(automatic::run(c, &queries, 0, 42, true)?)
    } else {
        None
    };
    let auto = if n <= 18 {
        Some(automatic::run(c, &queries, SHOTS, 42, false)?)
    } else {
        None
    };
    let mut dense_err = 0f64;
    let mut auto_err = 0f64;
    for (i, &x) in queries.iter().enumerate() {
        let a = index.amplitude(x);
        if !family.ends_with("coupled") {
            assert_eq!(a, f.exact(x));
        }
        if let Ok(w) = &wire {
            assert_eq!(w.amplitude(x), a);
        }
        if let Some(r) = &dense {
            let (re, im) = r.amplitudes[i];
            let e = (a - re).hypot(im);
            assert!(e < 1e-6);
            dense_err = dense_err.max(e);
        }
        if let Some(r) = &auto {
            let (re, im) = r.amplitudes[i];
            let e = (a - re).hypot(im);
            assert!(e < 1e-10);
            auto_err = auto_err.max(e);
        }
    }
    let plan = latent_draw::Plan::new(&index);
    let prefix = latent_prefix::Plan::new(n, &ops, &index);
    let (
        mut oracle_shots,
        mut grouped_shots,
        mut prefix_shots,
        mut latent_native,
        mut native_checked,
    ) = (0, 0, 0, 0, 0);
    for seed in [42, 117, 9124] {
        let shots = plan.sample(SHOTS, seed);
        if !family.ends_with("coupled") {
            assert_eq!(shots, f.oracle_shots(&index, seed));
            oracle_shots += SHOTS;
        }
        assert!(shots.iter().all(|&x| index.amplitude(x) != 0.));
        if let Some(r) = &auto {
            let reference = if seed == 42 {
                r.shots.clone()
            } else {
                automatic::run(c, &[], SHOTS, seed, false)?.shots
            };
            latent_native += reference.iter().zip(&shots).filter(|(a, b)| a == b).count();
            native_checked += SHOTS;
            if let Some(compat) = latent_draw::grouped_sample(n, &ops, &index, SHOTS, seed)? {
                assert_eq!(compat, reference);
                grouped_shots += SHOTS;
            }
            if let Some(p) = &prefix {
                assert_eq!(p.sample(SHOTS, seed), reference);
                prefix_shots += SHOTS;
            }
        }
    }
    println!("{family},{n},{layout},ok,{},{},{},{},{},{},{},{oracle_shots},{grouped_shots},{prefix_shots},{latent_native},{native_checked},{}",
        index.blocks.len(),index.entries(),wire.map(|w|w.entries().to_string()).unwrap_or_default(),queries.len(),
        dense.map_or(String::new(),|_|format!("{dense_err:.6e}")),auto.as_ref().map_or(String::new(),|_|format!("{auto_err:.6e}")),
        auto.map_or(String::new(),|r|r.backend),prefix.as_ref().map_or(String::new(),|p|p.edges().to_string()));
    Ok(())
}

pub fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 4 {
        return Err(
            "basis WIDTH LAYOUT hidden|visible|coupled|scrambled|scrambled-coupled auto|wire|latent|grouped|prefix|verify"
                .into(),
        );
    }
    let n: usize = args[0].parse().map_err(|_| "width")?;
    let layout = args[1].parse().map_err(|_| "layout")?;
    let (family, mode) = (args[2].as_str(), args[3].as_str());
    if !(6..=60).contains(&n)
        || n % 3 != 0
        || !matches!(
            family,
            "hidden" | "visible" | "coupled" | "scrambled" | "scrambled-coupled"
        )
    {
        return Err("invalid fixture".into());
    }
    let f = Fixture::new(n, layout, family);
    let start = Instant::now();
    let c = automatic::author(n, &f.ops);
    if mode == "verify" {
        return verify(&f, &c, family, layout);
    }
    let mut entries = String::new();
    let (build, lookup, draw, backend) = match mode {
        "auto" => {
            if n > 18 {
                return Err("reference width outside measured range".into());
            }
            let r = automatic::run(&c, &f.queries, SHOTS, 42, false)?;
            std::hint::black_box((r.amplitudes, r.shots));
            (r.build_ms, r.lookup_ms, r.sample_ms, r.backend)
        }
        "wire" => {
            let t = Instant::now();
            let idx = prepared::Readout::new(&c)?;
            let build = elapsed(t);
            entries = idx.entries().to_string();
            let t = Instant::now();
            for &x in &f.queries {
                std::hint::black_box(idx.amplitude(x));
            }
            let lookup = elapsed(t);
            let t = Instant::now();
            std::hint::black_box(idx.sample(SHOTS, 42)?);
            (build, lookup, elapsed(t), "wire".into())
        }
        "latent" | "grouped" | "prefix" => {
            let t = Instant::now();
            let ops = decode(&c)?;
            let idx = latent::compile(n, &ops, 16)?;
            let build = elapsed(t);
            entries = idx.entries().to_string();
            let t = Instant::now();
            for &x in &f.queries {
                std::hint::black_box(idx.amplitude(x));
            }
            let lookup = elapsed(t);
            let t = Instant::now();
            let shots = match mode {
                "latent" => latent_draw::Plan::new(&idx).sample(SHOTS, 42),
                "grouped" => latent_draw::grouped_sample(n, &ops, &idx, SHOTS, 42)?
                    .ok_or("joint support exceeds budget")?,
                _ => latent_prefix::Plan::new(n, &ops, &idx)
                    .ok_or("prefix plan exceeds budget")?
                    .sample(SHOTS, 42),
            };
            std::hint::black_box(shots);
            (build, lookup, elapsed(t), mode.into())
        }
        _ => return Err("unknown method".into()),
    };
    println!("{family},{n},{layout},{mode},{backend},{},{entries},{build:.6},{lookup:.6},{draw:.6},{:.6},{}",f.ops.len(),elapsed(start),rss_bytes());
    Ok(())
}
