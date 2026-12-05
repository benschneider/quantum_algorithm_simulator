//! Fresh-process public amplitude lookup and full-circuit dense readout control.
use num_complex::{Complex32, Complex64};
use quantsim_core::{
    circuit::{forward_qft_steps, Circuit},
    types::{Gate, Operation},
    BasisIndex,
};
use std::{
    env,
    fs::File,
    io::{BufWriter, Write},
    time::Instant,
};

fn main() {
    let args: Vec<_> = env::args().collect();
    let wires: usize = args[1].parse().unwrap();
    let windows: usize = args[2].parse().unwrap();
    let support: usize = args[3].parse().unwrap();
    let count: usize = args[4].parse().unwrap();
    let kind = &args[5];
    let top = args.get(8).map_or(wires - 1, |arg| arg.parse().unwrap());
    let n = 1usize << wires;
    let mut circuit = Circuit::new(wires);
    let mut state = vec![Complex32::ZERO; n];
    let scale = (support as f32).sqrt().recip();
    for i in 0..support {
        state[(193 * i + 7) % n] = [Complex32::ONE, Complex32::I, -Complex32::ONE, -Complex32::I]
            [(i ^ (i >> 2)) % 4]
            * scale;
    }
    circuit.initial_state = Some(state);
    let qft = forward_qft_steps(0, wires).unwrap();
    circuit.steps = qft.clone();
    circuit
        .steps
        .push(vec![Operation::new(Gate::Z, vec![top as u32], vec![])]);
    if windows == 8 {
        circuit.steps.push(vec![Operation::new(
            Gate::ZPow,
            vec![(top - 2) as u32],
            vec![0.25],
        )]);
    }
    if kind == "middle-mix" {
        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
    }
    let mid = circuit.steps.len();
    circuit.steps.extend(qft);
    match kind.as_str() {
        "edited" => {
            let op = circuit.steps[mid..]
                .iter_mut()
                .flatten()
                .rev()
                .find(|op| op.id == Gate::H)
                .unwrap();
            *op = Operation::new(Gate::X, op.qubits.to_vec(), vec![]);
        }
        "remap" => {
            for (gate, qs) in [
                (Gate::X, vec![0]),
                (Gate::SWAP, vec![0, (wires - 1) as u32]),
                (Gate::CX, vec![1, 0]),
            ] {
                circuit.steps.push(vec![Operation::new(gate, qs, vec![])]);
            }
        }
        "partial" | "complete" | "middle-mix" => {}
        _ => panic!("invalid case"),
    }
    let depth = if kind == "partial" {
        mid + wires
    } else {
        circuit.steps.len()
    };
    let mut query: Vec<usize> = (0..count).map(|i| (16381 * i + 17) % n).collect();
    if count < n {
        query[..4].copy_from_slice(&[n - 7, n - 6, n - 8, n - 7]);
    }
    let addresses: Vec<BasisIndex> = query.iter().copied().map(Into::into).collect();
    let start = Instant::now();
    let (route, values): (String, Vec<Complex64>) = match args[6].as_str() {
        "public" => {
            let batch = circuit.amplitudes_prefix(depth, &addresses).unwrap();
            (format!("{:?}", batch.method()), batch.amplitudes().to_vec())
        }
        "dense" => {
            let result = circuit.run_readout_prefix(depth);
            assert!(result.diagnostics.is_empty(), "{:?}", result.diagnostics);
            let state = result.final_state_vector.unwrap();
            (
                "DenseReadout".into(),
                query
                    .iter()
                    .map(|&i| Complex64::new(state[i].re.into(), state[i].im.into()))
                    .collect(),
            )
        }
        _ => panic!("unknown route"),
    };
    let ms = start.elapsed().as_secs_f64() * 1e3;
    let mut out = BufWriter::new(File::create(&args[7]).unwrap());
    for z in values {
        out.write_all(&z.re.to_le_bytes()).unwrap();
        out.write_all(&z.im.to_le_bytes()).unwrap();
    }
    out.flush().unwrap();
    println!("{route},{ms:.6}");
}
