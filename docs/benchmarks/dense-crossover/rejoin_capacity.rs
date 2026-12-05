//! Reattach a leaf after a budget-limited split retained its allocation.
#[allow(dead_code)]
#[path = "release_position.rs"]
mod position;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};
pub(crate) fn fixture(n: u32, kind: &str, extra: usize) -> Circuit {
    let three = kind == "three";
    let initial = match kind {
        "three" => "zero",
        "rotated" => "plus",
        _ => kind,
    };
    let mut c = position::fixture(n, n - 1, initial);
    if kind == "rotated" {
        // Populate the ordinary leaves before building the two trees.
        // Keep the H preparation on the released leaf and both roots.
        let leaves = (0..n)
            .filter(|&q| q != 0 && q != n / 2 && q != n / 2 - 1)
            .map(|q| {
                Operation::new(
                    if q % 3 == 1 { Gate::Rx } else { Gate::Ry },
                    vec![q],
                    vec![0.45 + q as f32 * 0.022],
                )
            })
            .collect();
        c.steps.insert(0, leaves);
    }
    let step = if three {
        let a = n / 2 - 1;
        let b = n / 2 - 2;
        c.steps
            .push(vec![Operation::new(Gate::CX, vec![0, b], vec![])]);
        for q in [a, b] {
            c.steps.push(vec![Operation::new(Gate::H, vec![q], vec![])]);
        }
        vec![Operation::new(Gate::CCNOT, vec![a, b, 0], vec![])]
    } else {
        c.steps.last().unwrap().clone()
    };
    for _ in 0..extra {
        c.steps.push(step.clone());
    }
    c
}
fn main() {
    let mut args = env::args().skip(1);
    let n: u32 = args.next().unwrap().parse().unwrap();
    let kind = args.next().unwrap();
    let extra: usize = args.next().unwrap().parse().unwrap();
    let policy = args.next().unwrap();
    let path = args.next();
    let c = fixture(n, &kind, extra);
    let limit = 16 * ((1u64 << n) + (2u64 << (n / 2)));
    let budget = match &*policy {
        "tight" => Some(limit),
        "fresh" => None,
        "legacy" => Some(24u64 << n),
        "legacy-short" => Some((24u64 << n) - 1),
        "short" => Some(limit - 1),
        _ => panic!("unknown policy"),
    };
    let start = Instant::now();
    match c.run_grouped_prefix_with_budget(c.steps.len(), budget) {
        Err(e) => {
            assert!(e.message.contains("grouped dense-buffer limit"));
            let begin = c.steps.len() - extra;
            let expected = if policy == "short" {
                begin - 2 - if kind == "three" { 3 } else { 0 }
            } else {
                begin
            };
            assert_eq!(e.step, expected);
            println!("denied,{},{}", e.step, e.message);
        }
        Ok(state) => {
            let time = start.elapsed().as_secs_f64();
            assert_eq!(
                state.largest_group_size(),
                n as usize - (1 - extra % 2) * (1 + usize::from(kind == "three"))
            );
            println!("ok,{time}");
            if let Some(path) = path {
                let mut out = BufWriter::new(File::create(path).unwrap());
                for i in 0..1u128 << n {
                    let z = state.amplitude(i).unwrap();
                    if kind == "rotated" {
                        assert!(z.re != 0. || z.im != 0.);
                    }
                    out.write_all(&z.re.to_le_bytes()).unwrap();
                    out.write_all(&z.im.to_le_bytes()).unwrap();
                }
                writeln!(out, "{:?}", state.sample_wide(256, 42)).unwrap();
            }
        }
    }
}
