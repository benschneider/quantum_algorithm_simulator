//! Measure repeated public reads of the same immutable state in a fresh process.
use super::{
    automatic, clifford, decode, elapsed, fixture, kernel, order, prepared::Readout, rss_bytes, Op,
    SHOTS,
};
use quantsim_core::core::compact::CompactState;
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
use std::time::Instant;

const BATCHES: usize = 16;
fn seed(i: usize) -> u64 {
    42 + 117 * i as u64
}

fn triples(n: usize, layout: u64) -> (Vec<Op>, Vec<u64>) {
    let mut wires: Vec<_> = (0..n).collect();
    if layout != 0 {
        wires.shuffle(&mut StdRng::seed_from_u64(layout));
    }
    let mut ops: Vec<_> = (0..n).map(Op::H).collect();
    ops.extend(wires.chunks_exact(3).map(|q| Op::Ccz(q[0], q[1], q[2])));
    ops.extend((0..n).map(Op::H));
    let mut rng = StdRng::seed_from_u64(904);
    let mut queries = vec![0, (1u64 << n) - 1];
    queries.extend((0..62).map(|_| rng.gen_range(0..1u64 << n)));
    (ops, queries)
}

struct Timings {
    cold: f64,
    first: f64,
    remaining: f64,
    total: f64,
}
fn measure(
    start: Instant,
    mut draw: impl FnMut(u64) -> Result<Vec<u64>, String>,
) -> Result<Timings, String> {
    let first = Instant::now();
    std::hint::black_box(draw(seed(0))?);
    let first = elapsed(first);
    let cold = elapsed(start);
    let rest = Instant::now();
    for i in 1..BATCHES {
        std::hint::black_box(draw(seed(i))?);
    }
    Ok(Timings {
        cold,
        first,
        remaining: elapsed(rest),
        total: elapsed(start),
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    if args.len() != 5 {
        return Err("cdf WIDTH RANK LAYOUT FAMILY auto|flat|rebuild|reuse|verify".into());
    }
    let n: usize = args[0].parse().map_err(|_| "width")?;
    let r: usize = args[1].parse().map_err(|_| "rank")?;
    let layout = args[2].parse().map_err(|_| "layout")?;
    let family = &args[3];
    let mode = &args[4];
    if !(3..=63).contains(&n) {
        return Err("unsupported width".into());
    }
    let (ops, queries) = match family.as_str() {
        "triples" if n % 3 == 0 && r == n => triples(n, layout),
        "hybrid" | "local" | "quadratic"
            if (3..=n.min(16)).contains(&r) && (family != "local" || r % 3 == 0) =>
        {
            fixture(n, r, layout, family)
        }
        _ => return Err("unsupported case".into()),
    };
    let start = Instant::now();
    let c = automatic::author(n, &ops);
    if mode == "verify" {
        let index = Readout::new(&c)?;
        let probes = if n <= 16 {
            (0..1u64 << n).collect()
        } else {
            queries
        };
        let auto = automatic::run(&c, &probes, 0, 0, false)?;
        let mut err = 0f64;
        let mut relative = 0f64;
        for (&x, &(re, im)) in probes.iter().zip(&auto.amplitudes) {
            let a = index.amplitude(x);
            let e = (a - re).hypot(im);
            assert!(e.is_finite());
            err = err.max(e);
            if a != 0. {
                relative = relative.max(e / a.abs());
            }
            if family == "triples" {
                let expected = ops
                    .iter()
                    .filter_map(|op| {
                        if let Op::Ccz(i, j, k) = *op {
                            let bits = (x & ((1 << i) | (1 << j) | (1 << k))).count_ones();
                            Some(match bits {
                                0 => 0.75,
                                2 => -0.25,
                                _ => 0.25,
                            })
                        } else {
                            None
                        }
                    })
                    .product::<f64>();
                assert_eq!(a, expected);
            }
        }
        assert!(err < 1e-10 && relative < 1e-10);
        let dense_err = if n <= 16 {
            let dense = automatic::run(&c, &probes, 0, 0, true)?;
            let sign = if auto.backend == "stabilizer" {
                let physical = kernel::compile(n, &decode(&c)?, 16)?;
                physical.support()[0].1.signum() as f64
            } else {
                1.0
            };
            let mut max = 0f64;
            for (&x, &(re, im)) in probes.iter().zip(&dense.amplitudes) {
                let e = (sign * index.amplitude(x) - re).hypot(im);
                assert!(e < 1e-6);
                max = max.max(e);
            }
            format!("{max:.8e}")
        } else {
            String::new()
        };
        let state = c.run_compact_prefix(c.steps.len()).map_err(|e| e.message)?;
        for i in 0..BATCHES {
            let expected = match &state {
                CompactState::Grouped(s) => s.sample(SHOTS as u32, seed(i)),
                CompactState::Stabilizer(s) => s.sample(SHOTS as u32, seed(i)),
                _ => return Err("unexpected automatic backend".into()),
            };
            let got = index.sample(SHOTS, seed(i))?;
            assert_eq!(got, index.sample_rebuilt(SHOTS, seed(i))?);
            assert!(got.iter().copied().map(u128::from).eq(expected));
        }
        println!(
            "{family},{n},{r},{layout},{},{},{},{},{err:.8e},{relative:.8e},{dense_err},{}",
            auto.backend,
            index.entries(),
            index.cdf_entries(),
            probes.len(),
            SHOTS * BATCHES
        );
        return Ok(());
    }
    let mut entries = None;
    let mut cdf = None;
    let t = match mode.as_str() {
        "auto" => {
            let state = c.run_compact_prefix(c.steps.len()).map_err(|e| e.message)?;
            match state {
                CompactState::Grouped(s) => {
                    for &x in &queries {
                        std::hint::black_box(s.amplitude(x.into()).unwrap());
                    }
                    measure(start, |seed| {
                        Ok(s.sample(SHOTS as u32, seed)
                            .into_iter()
                            .map(|x| x as u64)
                            .collect())
                    })?
                }
                CompactState::Stabilizer(s) => {
                    let index = s.amplitude_view();
                    for &x in &queries {
                        std::hint::black_box(index.amplitude(x.into()).unwrap());
                    }
                    measure(start, |seed| {
                        Ok(index
                            .sample(SHOTS as u32, seed)
                            .into_iter()
                            .map(|x| x as u64)
                            .collect())
                    })?
                }
                _ => return Err("unexpected automatic backend".into()),
            }
        }
        "flat" => {
            let ops = decode(&c)?;
            let index = kernel::compile(n, &ops, 16)?;
            let is_clifford = !ops.iter().any(|op| matches!(op, Op::Ccz(..)));
            let sign = if is_clifford {
                index.support()[0].1.signum() as f64
            } else {
                1.
            };
            for &x in &queries {
                std::hint::black_box(sign * index.amplitude(x));
            }
            entries = Some(index.support().len());
            measure(start, |seed| {
                if is_clifford {
                    clifford::sample(index.support(), SHOTS, seed)
                } else {
                    order::sample(n, &ops, index.support(), SHOTS, seed)?
                        .ok_or("group order exceeds flat limits".into())
                }
            })?
        }
        "rebuild" | "reuse" => {
            let state = Readout::new(&c)?;
            for &x in &queries {
                std::hint::black_box(state.amplitude(x));
            }
            entries = Some(state.entries());
            let t = measure(start, |seed| {
                if mode == "reuse" {
                    state.sample(SHOTS, seed)
                } else {
                    state.sample_rebuilt(SHOTS, seed)
                }
            })?;
            cdf = Some(state.cdf_entries());
            t
        }
        _ => return Err("unknown CDF benchmark mode".into()),
    };
    let show = |n: Option<usize>| n.map(|x| x.to_string()).unwrap_or_default();
    println!(
        "{family},{n},{r},{layout},{mode},{},{},{},{:.6},{:.6},{:.6},{:.6},{}",
        ops.len(),
        show(entries),
        show(cdf),
        t.first,
        t.cold,
        t.remaining,
        t.total,
        rss_bytes()
    );
    Ok(())
}
