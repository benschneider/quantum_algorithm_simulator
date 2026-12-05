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
fn next(v: &mut u64) -> u32 {
    *v = v.wrapping_mul(6364136223846793005).wrapping_add(1);
    (*v >> 32) as u32
}
fn fixture(n: u32, seed: u64, family: &str) -> Circuit {
    let mut rng = seed;
    let mut circuit = Circuit::new(n as usize);
    for q in 0..n {
        circuit.steps.push(vec![Operation::new(
            Gate::Ry,
            vec![q],
            vec![0.21 + q as f32 * 0.09],
        )]);
        if q > 0 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![q, q - 1], vec![])]);
        }
    }
    for _ in 0..150 {
        let a = next(&mut rng) % n;
        let b = (a + 1 + next(&mut rng) % (n - 1)) % n;
        let angle = next(&mut rng) as i32 as f32 * 5e-10;
        let kind = next(&mut rng);
        let op = if family == "exchange" {
            match kind % 4 {
                0 => Operation::new(Gate::Rx, vec![a], vec![angle]),
                1 => Operation::new(Gate::MOVE, vec![b, a], vec![]),
                _ => Operation::new(Gate::SYC, vec![a, b], vec![]),
            }
        } else if family == "phase" {
            let mut c = (a + 1) % n;
            if c == b {
                c = (c + 1) % n;
            }
            match kind % 8 {
                0 => Operation::new(Gate::ZPow, vec![a], vec![angle]),
                1 => Operation::new(Gate::CZPow, vec![a, b], vec![angle]),
                2 => Operation::new(Gate::CCZPow, vec![a, b, c], vec![angle]),
                3 => Operation::new(Gate::CZ, vec![a, b], vec![]),
                4 => Operation::new(Gate::CCZ, vec![a, b, c], vec![]),
                5 => Operation::new(Gate::CRz, vec![a, b], vec![angle]),
                6 => Operation::new(Gate::Ry, vec![a], vec![angle]),
                _ => Operation::new(Gate::CX, vec![a, b], vec![]),
            }
        } else if family == "coupled" {
            let mut c = (a + 1) % n;
            if c == b {
                c = (c + 1) % n;
            }
            match kind % 8 {
                0 => Operation::new(Gate::SYC, vec![a, b], vec![]),
                1 => Operation::new(Gate::MOVE, vec![b, a], vec![]),
                2 => Operation::new(Gate::CCNOT, vec![c, a, b], vec![]),
                3 => Operation::new(Gate::CY, vec![a, b], vec![]),
                4 => Operation::new(Gate::SqrtX, vec![a], vec![]),
                5 => Operation::new(Gate::SqrtY, vec![b], vec![]),
                6 => Operation::new(Gate::SqrtZ, vec![a], vec![]),
                _ => Operation::new(Gate::Ry, vec![b], vec![angle]),
            }
        } else if family == "matrix" {
            match kind % 4 {
                0 => Operation::new(Gate::XPow, vec![a], vec![angle]),
                1 => Operation::new(Gate::YPow, vec![a], vec![angle]),
                2 => Operation::new(Gate::CXPow, vec![a, b], vec![angle]),
                _ => Operation::new(Gate::CYPow, vec![a, b], vec![angle]),
            }
        } else {
            match kind % 8 {
                0 => Operation::new(Gate::H, vec![a], vec![]),
                1 => Operation::new(Gate::Rx, vec![a], vec![angle]),
                2 => Operation::new(Gate::Ry, vec![a], vec![angle]),
                3 => Operation::new(Gate::Rz, vec![a], vec![angle]),
                4 => Operation::new(Gate::CZ, vec![a, b], vec![]),
                5 => Operation::new(Gate::SWAP, vec![a, b], vec![]),
                _ => Operation::new(Gate::CX, vec![a, b], vec![]),
            }
        };
        circuit.steps.push(vec![op]);
    }
    circuit
}
fn main() {
    let mode = env::args().nth(2).unwrap_or_default();
    let family = mode.as_str();
    let time_only = env::args().nth(3).as_deref() == Some("time-only");
    let mut out =
        (!time_only).then(|| BufWriter::new(File::create(env::args().nth(1).unwrap()).unwrap()));
    let widths: &[u32] = match family {
        "phase" => &[8, 9, 12, 16, 18, 20],
        "matrix" => &[10, 12, 15, 16],
        "boundary" => &[12, 15, 16, 17, 18, 20],
        "coupled" => &[4, 10, 16, 18],
        "exchange" => &[10, 12, 16, 18, 20],
        "" => &[2, 4, 8, 10, 12, 15, 16],
        _ => panic!("expected phase, matrix, boundary, coupled or exchange"),
    };
    for &n in widths {
        for seed in [53, 197, 311] {
            let c = fixture(n, seed, family);
            for depth in [2 * n as usize - 1, 2 * n as usize + 20, c.steps.len()] {
                if !family.is_empty() && depth != c.steps.len() {
                    continue;
                }
                let start = Instant::now();
                let s = c.run_grouped_prefix(depth).unwrap();
                println!("{n},{seed},{depth},{}", start.elapsed().as_secs_f64());
                let Some(out) = out.as_mut() else {
                    std::hint::black_box(&s);
                    continue;
                };
                for i in 0..1u128 << n {
                    let z = s.amplitude(i).unwrap();
                    out.write_all(&z.re.to_le_bytes()).unwrap();
                    out.write_all(&z.im.to_le_bytes()).unwrap();
                }
                writeln!(out, "{:?}", s.sample_wide(256, 42)).unwrap();
            }
        }
    }
}
