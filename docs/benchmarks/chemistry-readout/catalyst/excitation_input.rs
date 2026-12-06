//! Sparse and dense encodings of the same projected ring operator.
use quantsim_core::core::pauli_response::{
    Gate, LocalTransition, NumberProjectedPlan, Pauli, WeightedResponsePlan,
};
use std::{hint::black_box, time::Instant};
#[allow(dead_code)]
mod trace_helpers;

fn addresses(n: usize, k: usize, x: u64, out: &mut Vec<u64>) {
    if k == 0 {
        out.push(x);
        return;
    }
    for i in k - 1..n {
        addresses(i, k - 1, x | (1 << i), out);
    }
}

fn entries(n: usize, addr: &[u64]) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
    addr.iter().enumerate().flat_map(move |(i, &x)| {
        // Every site contributes its occupation energy. Every occupied
        // site can hop clockwise into an empty neighbor. The coefficient
        // includes the reverse matrix element of this unordered pair.
        let mut bits = x;
        let mut diag = 0.;
        let mut done = false;
        std::iter::from_fn(move || {
            while bits != 0 {
                let w = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                diag += ((w % 7) + 1) as f64 / 8.;
                let b = 1u64 << ((w + 1) % n);
                if x & b == 0 {
                    let j = addr.binary_search(&(x ^ (1 << w) ^ b)).unwrap();
                    let t = -((1 + w % 5) as f64) / 16.;
                    return Some((i, j, 2. * t));
                }
            }
            if done {
                return None;
            }
            done = true;
            Some((i, i, diag))
        })
    })
}
fn terms(n: usize) -> Vec<LocalTransition> {
    let mut ts = Vec::new();
    for i in 0..n {
        let a = 1 << i;
        let b = 1 << ((i + 1) % n);
        ts.push(LocalTransition {
            mask: a,
            row: a,
            column: a,
            weight: ((i % 7) + 1) as f64 / 8.,
        });
        ts.push(LocalTransition {
            mask: a | b,
            row: b,
            column: a,
            weight: -((i % 5 + 1) as f64) / 8.,
        });
    }
    ts
}

fn count(n: usize, k: usize, gs: &[Gate], ps: &[&[f64]], start: Instant) {
    let ts = terms(n);
    let plan = NumberProjectedPlan::new(n, n, gs, k, &ts, 1 << 20).unwrap();
    let setup = start.elapsed().as_secs_f64() * 1e3;
    let info = serde_json::json!({"values":plan.polynomial_values(),"terms":ts.len(),"local":plan.local_amplitudes()});
    measure(setup, ps, info, |p| plan.evaluate(p).unwrap());
}

fn measure(
    setup: f64,
    ps: &[&[f64]],
    mut info: serde_json::Value,
    eval: impl Fn(&[f64]) -> (f64, Vec<f64>),
) {
    let single = || ps.iter().map(|p| eval(p)).collect::<Vec<_>>();
    let results = single();
    let t = Instant::now();
    for _ in 0..12 {
        black_box(single());
    }
    let us = t.elapsed().as_secs_f64() * 1e6 / (12 * ps.len()) as f64;
    info["single_us"] = us.into();
    info["setup_ms"] = setup.into();
    info["rss_MiB"] = trace_helpers::peak().into();
    println!("{}", serde_json::json!([info, results]));
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let n: usize = args[1].parse().unwrap();
    let k: usize = args[2].parse().unwrap();
    let mode = &args[3];
    assert!((4..=64).contains(&n) && k <= n);
    let raw = std::fs::read(&args[4]).unwrap();
    let frames = raw
        .chunks_exact(8)
        .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
        .collect::<Vec<_>>();
    let ps = frames.chunks_exact(n).collect::<Vec<_>>();
    assert_eq!(frames.len(), 32 * n);
    type Input = (Vec<(usize, usize)>, Vec<(u64, u64, u64, f64)>);
    let input: Option<Input> = args
        .get(6)
        .map(|path| serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap());
    let t = Instant::now();
    let mut gs = (0..n)
        .map(|w| Gate::Rotate {
            string: vec![(w, Pauli::Y)],
            slot: w,
            scale: 1.,
        })
        .collect::<Vec<_>>();
    if args.get(5).map(String::as_str) == Some("pairs") {
        assert_eq!(n % 2, 0);
        gs.extend((0..n).step_by(2).map(|i| Gate::Cx(i, i + 1)));
    }
    if let Some((edges, entries)) = input {
        gs.extend(
            edges
                .into_iter()
                .map(|(a, b)| if a == b { Gate::Z(a) } else { Gate::Cz(a, b) }),
        );
        if mode == "normalized" {
            let ts = entries
                .into_iter()
                .map(|(mask, row, column, weight)| LocalTransition {
                    mask,
                    row,
                    column,
                    weight,
                })
                .collect::<Vec<_>>();
            let id = LocalTransition {
                mask: 0,
                row: 0,
                column: 0,
                weight: 1.,
            };
            let h = NumberProjectedPlan::new(n, n, &gs, k, &ts, 1 << 20).unwrap();
            let prob = NumberProjectedPlan::new(n, n, &gs, k, &[id], 1 << 20).unwrap();
            let setup = t.elapsed().as_secs_f64() * 1e3;
            let info = serde_json::json!({"values":h.polynomial_values()+prob.polynomial_values(),"local":h.local_amplitudes()});
            measure(setup, &ps, info, |x| {
                let (v, mut g) = h.evaluate(x).unwrap();
                let (p, dp) = prob.evaluate(x).unwrap();
                assert!(p > 0.);
                let energy = v / p;
                for (a, b) in g.iter_mut().zip(dp) {
                    *a = (*a - energy * b) / p;
                }
                (energy, g)
            });
            return;
        }
        assert!(entries.is_empty());
    }
    if mode == "count" {
        count(n, k, &gs, &ps, t);
        return;
    }
    assert!((1..=3).contains(&k.min(n - k)));
    let mut addr = Vec::new();
    addresses(n, k, 0, &mut addr);
    let d = addr.len();
    let terms = entries(n, &addr);
    let cap = 1 << 20;
    let plan = if mode == "dense" {
        assert!(d <= 5000);
        let mut m = vec![0.; d * d];
        for (i, j, x) in terms {
            m[i * d + j] += x * 0.5;
            m[j * d + i] += x * 0.5;
        }
        WeightedResponsePlan::new(n, n, &gs, &addr, &m, cap)
    } else {
        WeightedResponsePlan::new_sparse(n, n, &gs, &addr, terms, cap)
    }
    .unwrap();
    let setup = t.elapsed().as_secs_f64() * 1e3;
    assert!(plan.uses_selected_addresses());
    if args.get(5).is_some() {
        let info = serde_json::json!({"coefficients":plan.coefficients()});
        measure(setup, &ps, info, |p| plan.evaluate(p).unwrap());
        return;
    }
    let peak_setup = trace_helpers::peak();
    let results = plan.evaluate_batch(&ps).unwrap();
    let single = || {
        ps.iter()
            .map(|p| plan.evaluate(p).unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(single(), results);
    let passes = if d > 5000 { 3 } else { 12 };
    let time = |batch| {
        let start = Instant::now();
        for _ in 0..passes {
            black_box(if batch {
                plan.evaluate_batch(black_box(&ps)).unwrap()
            } else {
                single()
            });
        }
        start.elapsed().as_secs_f64() * 1e6 / (ps.len() * passes) as f64
    };
    let (one, many) = (time(false), time(true));
    println!(
        "{}",
        serde_json::json!([{
       "n":n,"k":k,"layout":mode,"d":d,"coefficients":plan.coefficients(),"products":plan.shared_product_count(),
       "setup_ms":setup,"single_us":one,"batch_us":many,"setup_rss_MiB":peak_setup,"rss_MiB":trace_helpers::peak()
    },results])
    );
}
