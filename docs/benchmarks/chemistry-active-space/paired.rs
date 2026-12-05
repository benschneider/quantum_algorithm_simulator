//! Reuse an authored pair-exchange circuit and its fixed-number readout addresses.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation, Param, QubitPrep},
    BasisIndex,
};
use std::io::{self, BufRead, Write};
use std::time::Instant;

fn main() {
    let n: usize = std::env::args().nth(1).unwrap().parse().unwrap();
    let k = n / 2;
    let mut circuit = Circuit::new(n);
    circuit.initial_preps[..k].fill(Some(QubitPrep::One));
    let mut angles = Vec::new();
    // One logical bit denotes a doubly occupied spatial orbital. Controlled Ry on
    // the odd subspace rotates |01> and |10> and leaves both even states unchanged.
    for i in 0..k as u32 {
        for a in k as u32..n as u32 {
            let cx = |c, t| vec![Operation::new(Gate::CX, vec![c, t], vec![])];
            let half = || vec![Operation::new(Gate::Ry, vec![i], vec![0.])];
            let start = circuit.steps.len();
            circuit
                .steps
                .extend([cx(i, a), half(), cx(a, i), half(), cx(a, i), cx(i, a)]);
            angles.push((start + 1, start + 3));
        }
    }
    let indices: Vec<BasisIndex> = (0usize..1 << n)
        .filter(|bits| bits.count_ones() as usize == k)
        .map(BasisIndex::from)
        .collect();
    let mut output = io::BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let theta: Vec<f32> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(theta.len(), angles.len());
        for (&angle, &(pos, neg)) in theta.iter().zip(&angles) {
            circuit.steps[pos][0].params[0] = Param::Scalar(angle / 2.);
            circuit.steps[neg][0].params[0] = Param::Scalar(-angle / 2.);
        }
        let start = Instant::now();
        let result = circuit
            .amplitudes_prefix(circuit.steps.len(), &indices)
            .unwrap();
        write!(
            output,
            "{:?} {:.6}",
            result.method(),
            start.elapsed().as_secs_f64() * 1e3
        )
        .unwrap();
        for z in result.amplitudes() {
            assert!(z.im.abs() < 1e-12);
            write!(output, " {:.17e}", z.re).unwrap();
        }
        writeln!(output).unwrap();
        output.flush().unwrap();
    }
}
