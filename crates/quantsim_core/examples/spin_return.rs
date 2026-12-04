//! Return and symmetry-forbidden probabilities of a 128-spin commuting Ising quench.
//! Run with cargo run --release --example spin_return from the core crate.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
    BasisIndex,
};

const SPINS: u32 = 128;

fn field(q: u32) -> Operation {
    Operation::new(Gate::ZPow, vec![q], vec![0.25])
}

fn hadamard(q: u32) -> Operation {
    Operation::new(Gate::H, vec![q], vec![])
}

fn label(q: u32) -> u32 {
    // Spins 0 and 2 have identical couplings to every other spin.
    if q == 2 {
        1
    } else {
        1 + (7 * q + q / 7) % 15
    }
}

fn evolution() -> (Circuit, usize) {
    let mut circuit = Circuit::new(SPINS as usize);
    circuit.steps.push((0..SPINS).map(hadamard).collect());
    let mut bonds = 0;
    for left in 0..SPINS / 2 {
        for right in SPINS / 2..SPINS {
            if (label(left) & label(right)).count_ones() % 2 == 1 {
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::CZ, vec![left, right], vec![])]);
                bonds += 1;
            }
        }
    }
    circuit
        .steps
        .push((1..SPINS).step_by(2).map(field).collect());
    (circuit, bonds)
}

fn main() {
    let (mut circuit, bonds) = evolution();
    let boundary = circuit.steps.len();
    let addresses: [BasisIndex; 2] = [0u8.into(), 1u8.into()];
    println!("{SPINS} spins, {bonds} interacting pairs");
    println!("Local field on spin 0  Readout basis       P(address 0)     P(address 1)  Method");
    let mut reference = 0.;
    for perturb in [false, true] {
        circuit.steps.truncate(boundary);
        if perturb {
            circuit.steps.push(vec![field(0)]);
        }
        for wires in [
            vec![0, 2],
            (0..SPINS).filter(|q| ![0, 2].contains(q)).collect(),
        ] {
            let partial = wires.len() == 2;
            circuit
                .steps
                .push(wires.into_iter().map(hadamard).collect());
            let batch = circuit
                .amplitudes_prefix(circuit.steps.len(), &addresses)
                .unwrap();
            let p = batch.amplitudes()[0].norm_sqr();
            let flipped = batch.amplitudes()[1].norm_sqr();
            println!(
                "{:<21} {:<17} {:>14.7e} {:>16.7e}  {:?}",
                if perturb { "π/4" } else { "0" },
                if partial {
                    "X on 0,2; rest Z"
                } else {
                    "X on every spin"
                },
                p,
                flipped,
                batch.method()
            );
            if !perturb {
                assert_eq!(flipped, 0.0);
                if !partial {
                    reference = p;
                }
            } else if !partial {
                // T on spin 0 mixes two amplitudes. One of the original pair
                // vanishes by symmetry, leaving cos² and sin² weights.
                let angle = std::f64::consts::FRAC_PI_8;
                assert!(reference > 0.0);
                assert!((p / reference - angle.cos().powi(2)).abs() < 1e-13);
                assert!((flipped / reference - angle.sin().powi(2)).abs() < 1e-13);
            }
        }
    }
}
