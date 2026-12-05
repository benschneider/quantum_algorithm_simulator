use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};

fn push(c: &mut Circuit, gate: Gate, wires: &[u32], params: &[f32]) {
    c.steps
        .push(vec![Operation::new(gate, wires.into(), params.into())]);
}

fn shuffled(n: u32, seed: u64) -> Vec<u32> {
    let mut state = seed;
    let mut wires: Vec<_> = (0..n).collect();
    for i in (1..wires.len()).rev() {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        wires.swap(i, (state >> 32) as usize % (i + 1));
    }
    wires
}

pub fn make(name: &str, n: u32, seed: u64) -> (Circuit, usize) {
    let mut c = Circuit::new(n as usize);
    if name.starts_with("crossing") {
        assert_eq!(n, 32);
        // Canceling H layers hide the basis input from a conservative basis tracker.
        if name == "crossing-hidden" {
            for _ in 0..2 {
                c.steps.push(
                    (0..n)
                        .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                        .collect(),
                );
            }
        }
        for q in 1..32 {
            push(&mut c, Gate::CRz, &[q - 1, q], &[0.125]);
        }
        for q in (0..16).step_by(2) {
            push(&mut c, Gate::H, &[q], &[]);
            push(&mut c, Gate::CX, &[q, q + 1], &[]);
        }
        for pair in 1..8 {
            for q in (pair..2 * pair).rev() {
                push(&mut c, Gate::SWAP, &[q, q + 1], &[]);
            }
        }
        return (c, 0);
    }
    let mut wires: Vec<_> = (0..n).collect();
    let random = name.starts_with("random");
    if random {
        wires = shuffled(n, seed);
    }
    push(&mut c, Gate::H, &[wires[0]], &[]);
    for i in 1..wires.len() {
        let control = if name.starts_with("chain") {
            wires[i - 1]
        } else {
            wires[0]
        };
        push(&mut c, Gate::CX, &[control, wires[i]], &[]);
    }
    if random {
        // X/S/H produce nonuniform support, complex amplitudes and interference.
        for (i, &q) in wires.iter().enumerate() {
            if i % 3 == 0 {
                push(&mut c, Gate::X, &[q], &[]);
            }
            if i % 4 == 0 {
                push(&mut c, Gate::SqrtZ, &[q], &[]);
            }
            if i % 2 == 1 {
                push(&mut c, Gate::H, &[q], &[]);
            }
        }
    }
    let clifford = c.steps.len();
    if name != "fanout-clifford" {
        let target = *wires.last().unwrap();
        push(&mut c, Gate::ZPow, &[target], &[0.25]);
        if random {
            let theta = (seed % 17 + 1) as f32 / 32.;
            push(&mut c, Gate::CZPow, &[wires[0], wires[3]], &[theta]);
            push(&mut c, Gate::Rz, &[wires[2]], &[-theta]);
        }
        if name == "fanout-echo" {
            for &q in wires[1..].iter().rev() {
                push(&mut c, Gate::CX, &[wires[0], q], &[]);
            }
            push(&mut c, Gate::H, &[wires[0]], &[]);
        }
        if name.ends_with("-h") || name == "random-h-cx" || name == "steps" {
            push(&mut c, Gate::H, &[target], &[]);
        }
        if name == "random-ry" {
            push(&mut c, Gate::Ry, &[target], &[0.4375]);
        }
        if name == "random-h-cx" {
            push(&mut c, Gate::CX, &[target, wires[0]], &[]);
        }
    }
    (c, clifford)
}
