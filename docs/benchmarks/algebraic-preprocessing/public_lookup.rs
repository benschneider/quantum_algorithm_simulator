#[path = "../gate-dominance/src/heap.rs"]
#[allow(dead_code)]
mod heap;
mod public_candidate;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::{env, fs, time::Instant};

fn memory_budget() -> usize {
    256 * 1024 * 1024
}

fn main() {
    let a: Vec<_> = env::args().collect();
    let n = a[1].parse().unwrap();
    let mut circuit = Circuit::new(n);
    for line in fs::read_to_string(&a[2]).unwrap().lines() {
        let mut fields = line.split_whitespace();
        let gate = match fields.next().unwrap() {
            "H" => Gate::H,
            "CX" => Gate::CX,
            "CCX" => Gate::CCNOT,
            _ => panic!("gate"),
        };
        let q: Vec<_> = fields.map(|w| w.parse().unwrap()).collect();
        circuit.steps.push(vec![Operation::new(gate, q, vec![])]);
    }
    let addresses: Vec<u64> = fs::read_to_string(&a[3])
        .unwrap()
        .lines()
        .map(|x| x.parse().unwrap())
        .collect();
    let wide: Vec<_> = addresses.iter().copied().map(Into::into).collect();
    // Report the initial planner prediction even for guard-stopped evolutions.
    let planning_start = Instant::now();
    let plan = circuit.plan_compact_prefix(usize::MAX).unwrap().method();
    let planning = planning_start.elapsed();
    eprintln!("{plan:?}");
    let start = Instant::now();
    let use_candidate = match a[5].as_str() {
        "public" => false,
        "hybrid" => matches!(
            plan,
            quantsim_core::core::compact::CompactMethod::Grouped
                | quantsim_core::core::compact::CompactMethod::ProductOrGrouped
        ),
        "affine" | "implication" => true,
        _ => panic!("method"),
    };
    let candidate = if use_candidate {
        public_candidate::batch(&circuit, &addresses, a[5] != "affine", a[5] == "hybrid")
    } else {
        None
    };
    let (route, data) = if let Some((d, values)) = candidate {
        (
            if a[5] == "affine" {
                "affine"
            } else {
                "implication"
            }
            .to_owned(),
            values
                .into_iter()
                .map(|v| (f64::from(v) / (1u64 << d) as f64, 0.))
                .collect::<Vec<_>>(),
        )
    } else {
        assert!(a[5] == "public" || a[5] == "hybrid");
        let batch = circuit.amplitudes_prefix(usize::MAX, &wide).unwrap();
        (
            format!("{:?}", batch.method()),
            batch.amplitudes().iter().map(|v| (v.re, v.im)).collect(),
        )
    };
    // The public API performs its own planning inside its measured call.
    // Charge all other routes the plan used for admission, even on fallback.
    let ms = (start.elapsed()
        + if a[5] == "public" {
            std::time::Duration::ZERO
        } else {
            planning
        })
    .as_secs_f64()
        * 1e3;
    fs::write(
        &a[4],
        data.into_iter()
            .flat_map(|(r, i)| [r, i])
            .flat_map(f64::to_le_bytes)
            .collect::<Vec<_>>(),
    )
    .unwrap();
    println!("{route},{ms:.6}");
}
