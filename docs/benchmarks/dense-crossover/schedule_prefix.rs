//! Fresh-process and warm grouped timings, including short parallel tails.
#[allow(dead_code)]
mod controls {
    include!("small_factors.rs");
    pub fn mixed(n: u32) -> Circuit {
        fixture(n, 311, "boundary")
    }
}
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::{env, hint::black_box, time::Instant};
// Grow a single factor through phase gates alone. Tail lengths cover
// the first handoff boundary and repeated work on the resulting factor.
pub(crate) fn phase_sequence(n: u32, tail: &str) -> Circuit {
    if tail == "real-triple" || tail == "real-tail" {
        let mut c = phase_sequence(n, "unequal");
        if tail == "real-triple" {
            c.steps
                .push(vec![Operation::new(Gate::CCZ, vec![0, 1, n - 1], vec![])]);
        } else {
            c.steps.extend(
                phase_sequence(n, "tilted")
                    .steps
                    .into_iter()
                    .skip(2 * n as usize - 1),
            );
        }
        return c;
    }
    if matches!(
        tail,
        "real-forward" | "real-chain" | "real-tree" | "real-shuffle" | "real-mixed"
    ) {
        let mut c = phase_sequence(n, "unequal");
        c.steps.truncate(n as usize);
        let mut seed = 311u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as u32
        };
        let mut edges = Vec::new();
        for q in 1..n {
            let parent = match tail {
                "real-chain" => q - 1,
                "real-tree" | "real-shuffle" => next() % q,
                _ => 0,
            };
            edges.push(vec![Operation::new(Gate::CZ, vec![parent, q], vec![])]);
        }
        if tail == "real-shuffle" {
            for i in (1..edges.len()).rev() {
                edges.swap(i, next() as usize % (i + 1));
            }
        }
        if tail == "real-mixed" {
            c.steps[n as usize - 1][0] = Operation::new(Gate::H, vec![n - 1], vec![]);
        }
        c.steps.extend(edges.clone());
        if tail != "real-forward" {
            edges.reverse();
        }
        c.steps.extend(edges);
        return c;
    }
    if matches!(tail, "forward" | "shuffle" | "imaginary" | "unequal") {
        let mut c = phase_sequence(n, "0");
        if tail == "imaginary" {
            let phases = (1..n).map(|q| vec![Operation::new(Gate::ZPow, vec![q], vec![0.5])]);
            c.steps.splice(n as usize..n as usize, phases);
        }
        if tail == "unequal" {
            for q in 0..n {
                c.steps[q as usize][0] =
                    Operation::new(Gate::Ry, vec![q], vec![0.21 + q as f32 * 0.09]);
            }
        }
        let mut leaves: Vec<_> = (1..n).collect();
        if tail == "shuffle" {
            let mut seed = 311u64;
            for i in (1..leaves.len()).rev() {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                leaves.swap(i, (seed >> 32) as usize % (i + 1));
            }
        } else if tail != "forward" {
            leaves.reverse();
        }
        for q in leaves {
            c.steps
                .push(vec![Operation::new(Gate::CZ, vec![q, 0], vec![])]);
        }
        return c;
    }
    if tail == "interleaved" {
        let mut c = phase_sequence(n, "tilted");
        let mut prefix = c.steps.drain(..(2 * n - 1) as usize).collect::<Vec<_>>();
        let edges = prefix.split_off(n as usize);
        let mut init = prefix.into_iter();
        let mut columns = vec![init.next().unwrap()];
        for (local, edge) in init.zip(edges) {
            columns.push(local);
            columns.push(edge);
        }
        c.steps.splice(..0, columns);
        return c;
    }
    if matches!(tail, "spectator" | "zero" | "one" | "latejoin" | "hub") {
        let wire = n - 1;
        let mut c = Circuit::new(n as usize);
        c.steps = phase_sequence(wire, "tilted").steps;
        let mut op = |g, q: Vec<u32>, x: Vec<f32>| c.steps.push(vec![Operation::new(g, q, x)]);
        match tail {
            "zero" => op(Gate::CCZPow, vec![wire, 0, 1], vec![0.37]),
            "one" => {
                // X is earlier than the first phase so this isolates fixed-input reduction.
                op(Gate::CCZPow, vec![wire, 0, 1], vec![0.37]);
                c.steps
                    .insert(0, vec![Operation::new(Gate::X, vec![wire], vec![])]);
            }
            "hub" => op(Gate::H, vec![0], vec![]),
            _ => {
                op(Gate::H, vec![wire], vec![]);
                if tail == "latejoin" {
                    op(Gate::CRz, vec![0, wire], vec![-0.41]);
                }
            }
        }
        return c;
    }
    if matches!(tail, "reroute" | "third" | "ring" | "triple" | "detach") {
        let mut c = phase_sequence(n, "tilted");
        let mut middle = Vec::new();
        let mut edge = |a, b| middle.push(vec![Operation::new(Gate::CZ, vec![a, b], vec![])]);
        match tail {
            "ring" => {
                for q in 1..n {
                    edge(q, q % (n - 1) + 1);
                }
                for q in 1..n - 1 {
                    edge(0, q);
                }
            }
            "triple" => {
                middle.push(vec![Operation::new(
                    Gate::CCZPow,
                    vec![1, 2, 3],
                    vec![0.37],
                )]);
                middle.push(vec![Operation::new(Gate::CZ, vec![0, 1], vec![])]);
            }
            _ => {
                edge(1, 2);
                if tail == "third" {
                    edge(1, 3);
                }
                edge(0, 1);
                if tail != "reroute" {
                    edge(1, 2);
                }
            }
        }
        let i = (2 * n - 1) as usize;
        c.steps.splice(i..i, middle);
        return c;
    }
    let mut c = Circuit::new(n as usize);
    for wire in 0..n {
        let prep = if tail == "tilted" {
            Operation::new(Gate::Ry, vec![wire], vec![0.21 + wire as f32 * 0.09])
        } else {
            Operation::new(Gate::H, vec![wire], vec![])
        };
        c.steps.push(vec![prep]);
    }
    for wire in 1..n {
        c.steps
            .push(vec![Operation::new(Gate::CZ, vec![0, wire], vec![])]);
    }
    if tail == "undo" {
        for wire in (1..n).rev() {
            c.steps
                .push(vec![Operation::new(Gate::CZ, vec![wire, 0], vec![])]);
        }
    } else {
        let mut rng = 311u64;
        let mut next = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            (rng >> 32) as u32
        };
        let count = if tail == "tilted" {
            128
        } else {
            tail.parse::<usize>().unwrap()
        };
        for _ in 0..count {
            let a = next() % n;
            let b = (a + 1 + next() % (n - 1)) % n;
            let angle = next() as i32 as f32 * 5e-10;
            c.steps
                .push(vec![Operation::new(Gate::CZPow, vec![a, b], vec![angle])]);
        }
    }
    c
}

fn make(n: u32, kind: &str) -> Circuit {
    if let Some(tail) = kind.strip_prefix("phase-") {
        return phase_sequence(n, tail);
    }
    if kind == "mixed" {
        return controls::mixed(n);
    }
    let mut c = Circuit::new(n as usize);
    let mut gate = |g, q: Vec<u32>| c.steps.push(vec![Operation::new(g, q, vec![])]);
    if kind == "pairs" {
        for q in (0..n).step_by(2) {
            gate(Gate::H, vec![q]);
            gate(Gate::CX, vec![q, q + 1]);
        }
    } else {
        gate(Gate::H, vec![0]);
        for q in 1..n {
            gate(Gate::CX, vec![0, q]);
        }
        for _ in 0..kind.parse::<usize>().unwrap() {
            gate(Gate::CX, vec![0, n - 1]);
        }
    }
    c
}
fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[1].parse().unwrap();
    let c = make(n, &args[2]);
    for i in 0..=args[3].parse::<usize>().unwrap() {
        let start = Instant::now();
        let s = black_box(c.run_grouped_prefix(c.steps.len()).unwrap());
        let elapsed = start.elapsed().as_secs_f64();
        println!("{i},{elapsed}");
        if let Some(path) = args.get(4) {
            use std::io::Write;
            let mut out = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
            let full = n <= 22;
            let count = if full { 1u128 << n } else { 256 };
            for address in 0..count {
                let z = if full {
                    s.amplitude(address).unwrap()
                } else {
                    let index = quantsim_core::BasisIndex::from(address);
                    s.amplitude_wide(&index).unwrap()
                };
                out.write_all(&z.re.to_le_bytes()).unwrap();
                out.write_all(&z.im.to_le_bytes()).unwrap();
            }
            writeln!(out, "{:?}", s.sample_wide(128, 53)).unwrap();
            out.flush().unwrap();
        }
    }
}
