//! Query different circuits on the same calling thread.
#[allow(dead_code)]
mod schedule_prefix;
use quantsim_core::{
    types::{Gate, Operation},
    BasisIndex,
};
use std::{fmt::Write, time::Instant};
fn main() {
    for (i, kind) in [
        "first",
        "angle",
        "addresses",
        "shorter",
        "plain",
        "restored",
        "changed",
        "back",
        "more",
        "again",
    ]
    .into_iter()
    .enumerate()
    {
        let mut c = schedule_prefix::phase_sequence(
            22,
            if kind == "plain" {
                "unequal"
            } else {
                "real-tail"
            },
        );
        if kind == "changed" {
            c.steps
                .push(vec![Operation::new(Gate::CZPow, vec![2, 19], vec![0.19])]);
        }
        if kind == "angle" {
            let op = c.steps.last_mut().unwrap().first_mut().unwrap();
            *op = Operation::new(Gate::CZPow, op.qubits.to_vec(), vec![0.731]);
        }
        let count = match kind {
            "shorter" => 33,
            "more" | "again" => 65,
            _ => 64,
        };
        let end = (1usize << 22) - 1;
        let addresses: Vec<_> = (0..count)
            .map(|x| {
                let value = x * end / (count - 1);
                BasisIndex::from(if kind == "addresses" {
                    value ^ 0x59f
                } else {
                    value
                })
            })
            .collect();
        let start = Instant::now();
        let batch = c.amplitudes_prefix(c.steps.len(), &addresses).unwrap();
        let elapsed = start.elapsed().as_secs_f64() * 1e3;
        let mut bytes = String::new();
        for z in batch.amplitudes() {
            write!(bytes, "{:016x}{:016x}", z.re.to_bits(), z.im.to_bits()).unwrap();
        }
        println!("{i},{kind},{elapsed},{:?},{bytes}", batch.method());
    }
}
