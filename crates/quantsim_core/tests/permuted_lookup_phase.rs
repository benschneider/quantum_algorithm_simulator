use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation, QubitPrep},
};
use rand::{rngs::StdRng, Rng, SeedableRng};

#[test]
fn permuted_lookups_track_physical_phase_while_stepping() {
    // Include input signs, Clifford interference, and a non-Clifford source.
    // Compare physical components directly, with no reference-phase alignment.
    let mut rng = StdRng::seed_from_u64(18371);
    for case in 0..24 {
        let mut c = Circuit::new(5);
        c.initial_preps[0] = Some(QubitPrep::Minus);
        c.initial_preps[3] = Some(QubitPrep::One);
        for round in 0..4 {
            let q = rng.gen_range(0..5);
            let r = (q + rng.gen_range(1..5)) % 5;
            let phase = match case % 3 {
                0 => Operation::new(Gate::Y, vec![q], vec![]),
                1 => Operation::new(Gate::SqrtZ, vec![q], vec![]),
                _ => Operation::new(Gate::Rz, vec![q], vec![0.37]),
            };
            for op in [
                phase,
                Operation::new(Gate::H, vec![r], vec![]),
                Operation::new(Gate::CX, vec![r, q], vec![]),
                Operation::new(Gate::X, vec![q], vec![]),
                Operation::new(Gate::SWAP, vec![q, r], vec![]),
            ] {
                c.steps.push(vec![op]);
            }
            for depth in c.steps.len() - 3..=c.steps.len() {
                let expected = c
                    .run_prefix(depth, &Default::default())
                    .final_state_vector
                    .unwrap();
                let readout = c.prepare_amplitude_prefix(depth).unwrap();
                for (address, z) in expected.iter().enumerate() {
                    let actual = readout.amplitude(address as u128).unwrap();
                    let reference = Complex64::new(f64::from(z.re), f64::from(z.im));
                    assert!(
                        (actual - reference).norm() < 2e-6,
                        "case {case}, round {round}, depth {depth}, address {address}: {actual} vs {reference}"
                    );
                }
            }
        }
    }
}
