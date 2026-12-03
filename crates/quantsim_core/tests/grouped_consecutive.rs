#![cfg(not(target_arch = "wasm32"))]

use quantsim_core::circuit::Circuit;
use quantsim_core::types::{Gate, Operation};
use rayon::ThreadPoolBuilder;

#[test]
fn consecutive_large_group_updates_preserve_prefixes_and_factor_changes() {
    let mut circuit = Circuit::new(19);
    // A dense, entangled 18-wire factor with nonuniform complex amplitudes.
    for (gate, offset) in [(Gate::Ry, 0.71), (Gate::Rx, -0.56)] {
        circuit.steps.push(
            (0..18)
                .map(|q| Operation::new(gate.clone(), vec![q], vec![offset + q as f32 * 0.017]))
                .collect(),
        );
    }
    for q in 1..18 {
        circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])]);
    }
    let start = circuit.steps.len();
    for gate in [
        Operation::new(Gate::Rx, vec![0], vec![0.713]),
        Operation::new(Gate::Ry, vec![17], vec![-0.419]),
        Operation::new(Gate::CZPow, vec![0, 10], vec![0.25]),
        Operation::new(Gate::Ry, vec![7], vec![0.817]),
        Operation::new(Gate::SWAP, vec![17, 18], vec![]),
        Operation::new(Gate::Rx, vec![18], vec![-0.631]),
        Operation::new(Gate::CX, vec![0, 17], vec![]),
        Operation::new(Gate::Ry, vec![3], vec![0.589]),
        // The intervening rotation acts on another wire, so undoing the CX
        // restores wire 17 to zero and it must leave the factor.
        Operation::new(Gate::CX, vec![0, 17], vec![]),
    ] {
        circuit.steps.push(vec![gate]);
    }
    let serial = ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let parallel = ThreadPoolBuilder::new().num_threads(8).build().unwrap();
    for (offset, width) in [(2, 18), (3, 18), (5, 18), (7, 19), (9, 18)] {
        let prefix = start + offset;
        let run = || circuit.run_grouped_prefix(prefix).unwrap();
        let expected = serial.install(run);
        let actual = parallel.install(run);
        assert_eq!(expected.largest_group_size(), width);
        assert_eq!(actual.largest_group_size(), width);
        for wire in 0..19 {
            assert_eq!(actual.group_wires(wire), expected.group_wires(wire));
        }
        if offset == 9 {
            assert_eq!(actual.group_wires(17), Some([17].as_slice()));
        }
        let shots = expected.sample(128, 53);
        assert_eq!(actual.sample(128, 53), shots, "prefix {prefix}");
        for index in shots.into_iter().chain([0, 1, (1 << 19) - 1]) {
            let a = actual.amplitude(index).unwrap();
            let b = expected.amplitude(index).unwrap();
            assert_eq!(
                (a.re.to_bits(), a.im.to_bits()),
                (b.re.to_bits(), b.im.to_bits()),
                "prefix {prefix}, basis {index}"
            );
        }
        for wire in [0, 17, 18] {
            assert_eq!(
                actual.probability_one(wire).unwrap().to_bits(),
                expected.probability_one(wire).unwrap().to_bits()
            );
        }
    }
}
