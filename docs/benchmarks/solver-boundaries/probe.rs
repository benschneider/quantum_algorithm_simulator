mod fixtures;

use quantsim_core::{
    circuit::{Circuit, RunOptions},
    core::compact::CompactState,
};
use std::time::Instant;

fn observe(
    state: &CompactState,
    addresses: &[u128],
    count: u32,
    seed: u64,
) -> (&'static str, Vec<(f64, f64)>, Vec<u128>) {
    let (route, amplitudes, shots) = match state {
        CompactState::Stabilizer(s) => {
            let view = s.amplitude_view();
            (
                "tableau",
                addresses
                    .iter()
                    .map(|&i| view.amplitude(i).unwrap())
                    .collect::<Vec<_>>(),
                view.sample(count, seed),
            )
        }
        CompactState::PairedSite(s) => (
            "mps",
            addresses
                .iter()
                .map(|&i| s.amplitude_wide(&i.into()).unwrap())
                .collect(),
            s.sample_wide(count, seed)
                .iter()
                .map(|v| v.try_into().unwrap())
                .collect(),
        ),
        CompactState::Grouped(s) => (
            "grouped",
            addresses.iter().map(|&i| s.amplitude(i).unwrap()).collect(),
            s.sample(count, seed),
        ),
        CompactState::Product(s) => (
            "product",
            addresses.iter().map(|&i| s.amplitude(i).unwrap()).collect(),
            s.sample(count, seed),
        ),
        #[cfg(feature = "updated")]
        CompactState::CliffordDiagonal(s) => (
            "clifford-diagonal",
            addresses.iter().map(|&i| s.amplitude(i).unwrap()).collect(),
            s.sample(count, seed),
        ),
    };
    (
        route,
        amplitudes.into_iter().map(|z| (z.re, z.im)).collect(),
        shots,
    )
}

fn ghz_expected(n: u32, address: u128, tail: usize) -> (f64, f64) {
    let ones = (1u128 << n) - 1;
    let high = 1u128 << (n - 1);
    let r = std::f64::consts::FRAC_1_SQRT_2;
    if tail == n as usize + 1 {
        return match address {
            0 => ((1.0 + r) / 2., r / 2.),
            1 => ((1.0 - r) / 2., -r / 2.),
            _ => (0., 0.),
        };
    }
    match tail {
        0 if address == 0 || address == ones => (r, 0.),
        1 if address == 0 => (r, 0.),
        1 if address == ones => (0.5, 0.5),
        2 if address == 0 || address == high => (0.5, 0.),
        2 if address == ones ^ high => (r / 2., r / 2.),
        2 if address == ones => (-r / 2., -r / 2.),
        _ => (0., 0.),
    }
}

fn dense(c: &Circuit) -> Vec<(f64, f64)> {
    let result = c.run(&RunOptions {
        shots: None,
        snapshot_state_per_step: false,
        rng_seed: None,
    });
    assert!(result.diagnostics.is_empty());
    result
        .final_state_vector
        .unwrap()
        .iter()
        .map(|z| (z.re.into(), z.im.into()))
        .collect()
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let (name, n, seed, mode) = (
        &args[1],
        args[2].parse::<u32>().unwrap(),
        args[3].parse::<u64>().unwrap(),
        args[4].as_str(),
    );
    let verify = mode == "verify";
    let crossing = name.starts_with("crossing");
    assert!(if crossing { n == 32 } else { n <= 24 });
    let (c, clifford) = fixtures::make(name, n, seed);
    let end = c.steps.len();
    let depths = if name == "steps" {
        vec![clifford, clifford + 1, end, clifford + 1, clifford, end]
    } else {
        vec![end]
    };
    let random = name.starts_with("random");
    let addresses: Vec<u128> = if random {
        if n <= 16 {
            (0..1 << n).collect()
        } else {
            // Keep wide random checks affordable. Include observed outcomes below.
            assert_eq!(n, 22);
            (0..512).map(|i| i * 8191 % (1 << n)).collect()
        }
    } else if crossing {
        (0..256)
            .flat_map(|q| {
                let a = q | (q << 8);
                [a, a ^ 1]
            })
            .collect()
    } else {
        let all = (1u128 << n) - 1;
        vec![0, 1, all, 1 << (n - 1), all ^ (1 << (n - 1))]
    };
    let reference = random.then(|| dense(&c));
    let mut elapsed = 0.;
    let mut planned = Vec::new();
    let mut actual = Vec::new();
    let mut error: f64 = 0.;
    let mut shots = Vec::new();
    for depth in depths {
        let start = Instant::now();
        let (method, state) = if mode == "direct" {
            (
                "Grouped".to_string(),
                CompactState::Grouped(c.run_grouped_prefix(depth).unwrap()),
            )
        } else {
            let plan = c.plan_compact_prefix(depth).unwrap();
            (format!("{:?}", plan.method()), plan.execute().unwrap())
        };
        let (route, values, draws) =
            observe(&state, &addresses, if verify { 128 } else { 0 }, seed);
        elapsed += start.elapsed().as_secs_f64() * 1000.;
        planned.push(method);
        actual.push(route);
        for (&a, &(re, im)) in addresses.iter().zip(&values) {
            let (x, y) = if let Some(ref vector) = reference {
                vector[a as usize]
            } else if crossing {
                (
                    if a as u8 == (a >> 8) as u8 {
                        0.0625
                    } else {
                        0.
                    },
                    0.,
                )
            } else {
                ghz_expected(n, a, depth - clifford)
            };
            error = error.max((re - x).hypot(im - y));
        }
        assert!(error < 2e-6, "{name} error {error:e}");
        if verify {
            assert_eq!(draws, observe(&state, &[], 128, seed).2);
            for &s in &draws {
                let probability = if let Some(ref vector) = reference {
                    let (x, y) = vector[s as usize];
                    x * x + y * y
                } else if crossing {
                    f64::from(s < 65536 && s as u8 == (s >> 8) as u8)
                } else {
                    let (x, y) = ghz_expected(n, s, depth - clifford);
                    x * x + y * y
                };
                assert!(probability > 1e-12, "unsupported shot {s} in {name}");
            }
            if random && n > 16 {
                let vector = reference.as_ref().unwrap();
                let (_, measured, _) = observe(&state, &draws, 0, seed);
                for (&index, (re, im)) in draws.iter().zip(measured) {
                    let (x, y) = vector[index as usize];
                    error = error.max((re - x).hypot(im - y));
                }
                assert!(error < 2e-6, "{name} supported amplitude error {error:e}");
            }
            shots.extend(draws);
        }
    }
    let prefix_matches = if verify && (name == "fanout-t" || name == "random-t") {
        let prefix = c.run_stabilizer_prefix(clifford).unwrap();
        let reference = prefix.amplitude_view().sample(128, seed);
        shots
            .iter()
            .zip(reference)
            .filter(|(x, y)| **x == *y)
            .count()
            .to_string()
    } else {
        String::new()
    };
    let trace = shots
        .iter()
        .map(u128::to_string)
        .collect::<Vec<_>>()
        .join(" ");
    println!(
        "{},{},{elapsed:.6},{error:.4e},{prefix_matches},{trace}",
        planned.join(">"),
        actual.join(">")
    );
}
