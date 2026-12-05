//! Inspect the public compact plan and a 64-address query for the phase fixture.
#[allow(dead_code)]
mod phase {
    include!("small_factors.rs");
    pub fn make(n: u32, seed: u64) -> Circuit {
        fixture(n, seed, "phase")
    }
}
#[allow(dead_code)]
mod schedule_prefix;
use quantsim_core::BasisIndex;

fn main() {
    let sequences = std::env::args().nth(1).as_deref() == Some("--sequences");
    let mut cases = Vec::new();
    if sequences {
        println!("wires,tail,plan,batch,bitwise_equal,max_abs_error");
        for tail in ["0", "1", "2", "8"] {
            cases.push((
                16,
                tail.to_string(),
                schedule_prefix::phase_sequence(16, tail),
            ));
        }
        for n in [15, 16, 18, 20] {
            for tail in ["128", "undo", "tilted"] {
                cases.push((
                    n,
                    tail.to_string(),
                    schedule_prefix::phase_sequence(n, tail),
                ));
            }
        }
    } else {
        println!("wires,seed,plan,batch,bitwise_equal,max_abs_error");
        for n in [8, 9, 12, 16, 18, 20] {
            for seed in [53, 197, 311] {
                cases.push((n, seed.to_string(), phase::make(n, seed)));
            }
        }
    }
    for (n, label, c) in cases {
        let end = (1usize << n) - 1;
        let indices: Vec<_> = (0..64).map(|i| (i * end) / 63).collect();
        let addresses: Vec<_> = indices.iter().copied().map(BasisIndex::from).collect();
        let depth = c.steps.len();
        let plan = c.plan_compact_prefix(depth).unwrap();
        let batch = c.amplitudes_prefix(depth, &addresses).unwrap();
        let grouped = c.run_grouped_prefix(depth).unwrap();
        let mut error = 0.0f64;
        let mut equal = 0;
        assert_eq!(batch.amplitudes().len(), indices.len());
        for (&i, &actual) in indices.iter().zip(batch.amplitudes()) {
            let expected = grouped.amplitude(i as u128).unwrap();
            let diff = (actual - expected).norm();
            assert!(diff.is_finite());
            error = error.max(diff);
            if actual.re.to_bits() == expected.re.to_bits()
                && actual.im.to_bits() == expected.im.to_bits()
            {
                equal += 1;
            }
        }
        println!(
            "{n},{label},{:?},{:?},{equal},{error:e}",
            plan.method(),
            batch.method()
        );
    }
}
