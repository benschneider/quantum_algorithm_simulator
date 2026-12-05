//! Time automatic amplitude queries and independently inspect the compact state.
#[allow(dead_code)]
mod schedule_prefix;
use quantsim_core::{core::compact::CompactState, BasisIndex};
use std::{env, fmt::Write, time::Instant};

fn main() {
    let args: Vec<_> = env::args().collect();
    let n: u32 = args[1].parse().unwrap();
    let tail = args[2].as_str();
    let mut c = schedule_prefix::phase_sequence(
        n,
        if matches!(tail, "cancel" | "mix") {
            "tilted"
        } else {
            tail
        },
    );
    use quantsim_core::types::{Gate, Operation};
    if tail == "cancel" {
        c.steps.insert(
            (2 * n - 1) as usize,
            vec![Operation::new(Gate::CZ, vec![0, 1], vec![])],
        );
    }
    if tail == "mix" {
        c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
    }
    let depth = c.steps.len();
    let end = u128::MAX >> (128 - n);
    let count: u128 = args.get(4).map_or(64, |s| s.parse().unwrap());
    let div = (count - 1).max(1);
    let addresses: Vec<_> = (0..count)
        .map(|i| BasisIndex::from(end / div * i + (end % div) * i / div))
        .collect();
    let mut samples = Vec::new();
    for _ in 0..5 {
        let start = Instant::now();
        let batch = c.amplitudes_prefix(depth, &addresses).unwrap();
        let elapsed = start.elapsed().as_secs_f64();
        assert_eq!(batch.amplitudes().len(), addresses.len());
        let mut bits = String::with_capacity(2048);
        for z in batch.amplitudes() {
            write!(&mut bits, "{:016x}{:016x}", z.re.to_bits(), z.im.to_bits()).unwrap();
        }
        samples.push((elapsed, batch.method(), bits));
    }
    if args.get(3).is_some_and(|arg| arg == "--query-only") {
        for (time, batch, bits) in samples {
            println!("{time},{batch:?},{bits}");
        }
        return;
    }
    let plan = c.plan_compact_prefix(depth).unwrap();
    let method = plan.method();
    let (kind, storage) = match plan.execute().unwrap() {
        CompactState::Grouped(s) => ("Grouped", s.stored_amplitudes().to_string()),
        CompactState::Product(_) => ("Product", String::new()),
        CompactState::Stabilizer(_) => ("Stabilizer", String::new()),
        CompactState::CliffordDiagonal(_) => ("CliffordDiagonal", String::new()),
        CompactState::PairedSite(_) => ("PairedSite", String::new()),
    };
    for (time, batch, bits) in samples {
        println!("{time},{method:?},{kind},{storage},{batch:?},{bits}");
    }
}
