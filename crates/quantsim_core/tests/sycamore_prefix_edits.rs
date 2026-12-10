use num_complex::Complex64;
use quantsim_core::{
    circuits::load_template,
    types::{Gate, Operation, Param},
    BasisIndex,
};

// Independent Cirq component wavefunctions contracted across a temporal cut.
// See https://github.com/benschneider/quantum_algorithm_simulator/blob/699a6fb78ee39ffbc8fe538e5e4c6b184b49bbb3/docs/benchmarks/sycamore-sampling/edited_prefix_reference.py.
#[test]
fn automatic_amplitudes_after_sycamore_gate_and_topology_edits() {
    let cases = [
        ("original", -2.3645856933019805e-9, -1.0571924201625348e-9),
        ("angle", -3.1770660934295576e-9, -1.716360175834184e-9),
        ("directed", -6.631934557323526e-9, -4.041705537431555e-9),
        ("link", -6.554548732026188e-09, -1.6131985783305455e-09),
    ];
    for (case, re, im) in cases {
        let mut circuit = load_template("sycamore_sampling_53").unwrap();
        match case {
            "angle" => {
                let Param::Scalar(theta) = &mut circuit.steps[2][0].params[0];
                *theta += 0.19;
            }
            "directed" => circuit.steps[10][0] = Operation::new(Gate::CX, vec![1, 0], vec![]),
            "link" => circuit.steps[10][0].qubits[1] = 52,
            _ => {}
        }
        let result = circuit.amplitudes_prefix(24, &[BasisIndex::ZERO]).unwrap();
        let expected = Complex64::new(re, im);
        let relative = (result.amplitudes()[0] - expected).norm() / expected.norm();
        assert!(
            relative < 2e-5,
            "{case} {:?}: {relative:e}",
            result.method()
        );
    }
}
