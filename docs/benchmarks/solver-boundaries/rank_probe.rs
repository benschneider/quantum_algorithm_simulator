//! Observe the speculative MPS boundary on increasingly separated Bell pairs.
include!("../dense-crossover/batch_usage.rs");
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
use std::{hint::black_box, io::Write, time::Instant};
fn layer(c: &mut Circuit, g: Gate, p: &[f32]) {
    c.steps.push(
        (0..32)
            .map(|q| Operation::new(g.clone(), vec![q], p.into()))
            .collect(),
    );
}
fn make(name: &str, pairs: u32) -> (Circuit, Vec<u128>) {
    let mut c = Circuit::new(32);
    if name != "visible" {
        layer(&mut c, Gate::H, &[]);
        match name {
            "phase" => {
                for _ in 0..4 {
                    layer(&mut c, Gate::SqrtZ, &[]);
                }
            }
            "tilt" => layer(&mut c, Gate::Rz, &[0.01]),
            "masked" => c.steps.push(
                (0..32)
                    .step_by(2)
                    .map(|i| Operation::new(Gate::CX, vec![i, i + 1], vec![]))
                    .collect(),
            ),
            "hidden" => (),
            _ => panic!(),
        }
        layer(&mut c, Gate::H, &[]);
    }
    for q in 1..32 {
        c.steps
            .push(vec![Operation::new(Gate::CRz, vec![q - 1, q], vec![0.125])]);
    }
    for q in (0..16).step_by(2) {
        c.steps.push(vec![Operation::new(Gate::H, vec![q], vec![])]);
        c.steps
            .push(vec![Operation::new(Gate::CX, vec![q, q + 1], vec![])]);
    }
    let mut wires: Vec<_> = (0..16).map(|i| i / 2).collect();
    for pair in 1..pairs {
        for q in (pair..2 * pair).rev() {
            c.steps
                .push(vec![Operation::new(Gate::SWAP, vec![q, q + 1], vec![])]);
            wires.swap(q as usize, q as usize + 1);
        }
    }
    let mut indices = Vec::new();
    for bits in 0..256 {
        let mut addr = 0u128;
        for (j, k) in wires.iter().enumerate() {
            if bits & (1 << k) != 0 {
                addr |= 1 << j;
            }
        }
        indices.extend([addr, addr ^ 1, addr ^ (1 << 31)]);
    }
    (c, indices)
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let (c, addresses) = make(&a[1], a[2].parse().unwrap());
    let direct = a[3] == "direct";
    let count: usize = a[4].parse().unwrap();
    let run = || {
        if direct {
            c.run_grouped_prefix_with_budget(c.steps.len(), Some(1 << 22))
                .map(|s| ("Grouped".to_string(), CompactState::Grouped(s)))
        } else {
            c.run_compact_prefix_with_budget(c.steps.len(), Some(1 << 22))
                .map(|(m, s)| (format!("{m:?}"), s))
        }
    };
    let mut v = run();
    let cpu = cpu_time();
    let start = Instant::now();
    for _ in 0..count {
        v = black_box(run());
    }
    let ms = start.elapsed().as_secs_f64() * 1000. / count.max(1) as f64;
    print!(
        "{ms},{},{},",
        rss(),
        (cpu_time() - cpu) * 1000. / count.max(1) as f64
    );
    let mut bytes = Vec::new();
    match v {
        Ok((method, state)) => {
            macro_rules! emit {
                ($route:literal,$get:expr,$s:expr) => {{
                    println!("{method},{}", $route);
                    if a.len() > 5 {
                        for i in addresses {
                            let z = ($get)(i).unwrap();
                            bytes.extend_from_slice(&z.re.to_le_bytes());
                            bytes.extend_from_slice(&z.im.to_le_bytes());
                        }
                        for seed in [42, 159, 1027] {
                            writeln!(&mut bytes, "{:?}", $s.sample_wide(256, seed)).unwrap();
                        }
                    }
                }};
            }
            match state {
                CompactState::Grouped(s) => emit!("grouped", |i| s.amplitude(i), s),
                CompactState::PairedSite(s) => {
                    emit!("mps", |i: u128| s.amplitude_wide(&i.into()), s)
                }
                _ => panic!("unexpected route"),
            }
        }
        Err(e) => {
            println!("error,error");
            write!(&mut bytes, "{} {} {}", e.step, e.op_index, e.message).unwrap();
        }
    }
    if let Some(file) = a.get(5) {
        std::fs::write(file, bytes).unwrap();
    }
}
