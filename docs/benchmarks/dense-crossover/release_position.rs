//! Detach a selected leaf from two joined trees with a fresh or retained buffer.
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

pub(crate) fn fixture(n: u32, bit: u32, kind: &str) -> Circuit {
    let h = n / 2;
    // The newer tree occupies the low bits of the join. Within a tree
    // the first two local wires are [leaf,root], followed by later leaves.
    let root = if bit < h { h } else { 0 };
    let local = bit % h;
    let leaf = root + if local == 0 { 1 } else { local };
    let coupling = if kind == "plus" { Gate::CZ } else { Gate::CX };
    let mut c = Circuit::new(n as usize);
    let mut gate = |id, wires: &[u32]| c.steps.push(vec![Operation::new(id, wires.into(), vec![])]);
    match kind {
        "zero" => (),
        "one" => gate(Gate::X, &[leaf]),
        "plus" => gate(Gate::H, &[leaf]),
        _ => unreachable!(),
    }
    for start in [0, h] {
        gate(Gate::H, &[start]);
        for q in start + 1..start + h {
            gate(
                if q == leaf {
                    coupling.clone()
                } else {
                    Gate::CX
                },
                &[start, q],
            );
        }
    }
    gate(Gate::CX, &[0, if leaf == h + 1 { h + 2 } else { h + 1 }]);
    gate(coupling, &[root, leaf]);
    c
}

fn run(n: u32, bit: u32, kind: &str, tight: bool, out: &mut Option<BufWriter<File>>) -> f64 {
    let c = fixture(n, bit, kind);
    let limit = 16 * ((1u64 << n) + (2u64 << (n / 2)));
    if tight && out.is_some() {
        let err = c
            .run_grouped_prefix_with_budget(c.steps.len(), Some(limit - 1))
            .unwrap_err();
        assert_eq!(err.step, c.steps.len() - 2);
    }
    let start = Instant::now();
    let state = c
        .run_grouped_prefix_with_budget(c.steps.len(), tight.then_some(limit))
        .unwrap();
    let elapsed = start.elapsed().as_secs_f64();
    assert_eq!(state.largest_group_size(), (n - 1) as usize);
    if let Some(out) = out.as_mut() {
        for i in 0..1u128 << n {
            let z = state.amplitude(i).unwrap();
            out.write_all(&z.re.to_le_bytes()).unwrap();
            out.write_all(&z.im.to_le_bytes()).unwrap();
        }
        writeln!(out, "{:?}", state.sample_wide(256, 42)).unwrap();
    }
    elapsed
}

fn main() {
    let open = |pos| {
        env::args()
            .nth(pos)
            .map(|p| BufWriter::new(File::create(p).unwrap()))
    };
    if env::args().nth(1).as_deref() == Some("--memory") {
        let tight = match env::args().nth(2).as_deref() {
            Some("tight") => true,
            Some("fresh") => false,
            _ => panic!("expected --memory tight or --memory fresh"),
        };
        println!("{}", run(22, 21, "zero", tight, &mut open(3)));
        return;
    }
    let mut out = open(1);
    for n in [12u32, 16, 18] {
        for bit in [0, 2, n / 2, n - 1] {
            for kind in ["zero", "one", "plus"] {
                for tight in [false, true] {
                    let elapsed = run(n, bit, kind, tight, &mut out);
                    println!("{n},{bit},{kind},{tight},{elapsed}");
                }
            }
        }
    }
}
