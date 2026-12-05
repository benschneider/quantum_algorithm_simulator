use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
use std::{env, hint::black_box, time::Instant};

fn fixture(n: u32, order: &str) -> Circuit {
    let mut c = Circuit::new(n as usize);
    let mut gate = |id, wires: &[u32], params: &[f32]| {
        c.steps
            .push(vec![Operation::new(id, wires.into(), params.into())]);
    };
    gate(Gate::H, &[0], &[]);
    for q in 1..n {
        gate(Gate::CX, &[0, q], &[]);
    }
    if order == "early" {
        gate(Gate::CX, &[1, n - 1], &[]);
    }
    gate(Gate::ZPow, &[0], &[0.25]);
    gate(Gate::H, &[0], &[]);
    match order {
        "early" => (),
        "late" => gate(Gate::CX, &[1, n - 1], &[]),
        "conflict" => gate(Gate::CX, &[0, n - 1], &[]),
        _ => panic!("expected early, late or conflict"),
    }
    c
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[1].parse::<u32>().unwrap();
    let order = &args[2];
    let c = fixture(n, order);
    let depth = c.steps.len();
    let high = 1 << (n - 1);
    let leaves = (1u128 << n) - 2;
    let r = std::f64::consts::FRAC_1_SQRT_2 / 2.0;
    let support = if order == "conflict" {
        [0, 1 | high, leaves, (leaves | 1) ^ high]
    } else {
        [0, 1, leaves ^ high, (leaves | 1) ^ high]
    };
    let reference = [(0.5, 0.0), (0.5, 0.0), (r, r), (-r, -r)];
    let probes = support
        .into_iter()
        .chain(support.map(|s| s ^ 2))
        .collect::<Vec<_>>();
    let started = Instant::now();
    let state = c.run_compact_prefix(depth).unwrap();
    let (route, amplitudes, shots) = match &state {
        CompactState::CliffordDiagonal(s) => (
            "tableau-phase",
            probes
                .iter()
                .map(|&i| s.amplitude(i).unwrap())
                .collect::<Vec<_>>(),
            s.sample(128, 42),
        ),
        CompactState::Grouped(s) => (
            "grouped",
            probes.iter().map(|&i| s.amplitude(i).unwrap()).collect(),
            s.sample(128, 42),
        ),
        _ => panic!("unexpected compact state"),
    };
    black_box((&amplitudes, &shots));
    let run_ms = started.elapsed().as_secs_f64() * 1e3;
    let mut max_error = 0.0_f64;
    for (z, (re, im)) in amplitudes
        .iter()
        .zip(reference.into_iter().chain([(0.0, 0.0); 4]))
    {
        max_error = max_error.max((z.re - re).hypot(z.im - im));
    }
    assert!(max_error < 1e-12);
    let mut trace = String::new();
    for s in shots {
        let branch = support
            .iter()
            .position(|&a| a == s)
            .expect("shot outside support");
        trace.push(char::from(b'0' + branch as u8));
    }
    assert_eq!(trace.len(), 128);
    let started = Instant::now();
    for _ in 0..256 {
        black_box(black_box(&c).plan_compact_prefix(black_box(depth)).unwrap());
    }
    let plan_us = started.elapsed().as_secs_f64() * 1e6 / 256.0;
    println!("{n},{order},{route},{plan_us:.6},{run_ms:.6},{max_error:e},{trace}");
}
