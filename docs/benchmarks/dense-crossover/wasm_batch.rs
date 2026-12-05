//! Verify the portable batch interface against direct calls on the same target.
use quantsim_core::{
    circuit::{evaluate_batch, Circuit},
    types::{Gate, Operation},
};
use std::{
    num::NonZeroUsize,
    sync::atomic::{AtomicUsize, Ordering::SeqCst},
};
#[no_mangle]
pub extern "C" fn verify_batch() -> usize {
    let mut circuit = Circuit::new(4);
    for op in [
        Operation::new(Gate::H, vec![0], vec![]),
        Operation::new(Gate::CX, vec![0, 1], vec![]),
        Operation::new(Gate::Ry, vec![0], vec![0.21]),
        Operation::new(Gate::Rz, vec![1], vec![0.43]),
        Operation::new(Gate::X, vec![4], vec![]),
    ] {
        circuit.steps.push(vec![op]);
    }
    let depths = [5, 3, 1, 4, 2, 0, 5];
    let eval = |i: usize, c: &Circuit| {
        c.run_grouped_prefix(depths[i])
            .map(|s| {
                let amps: Vec<_> = (0..16)
                    .map(|a| {
                        let z = s.amplitude(a).unwrap();
                        (z.re.to_bits(), z.im.to_bits())
                    })
                    .collect();
                (amps, s.sample_wide(128, i as u64))
            })
            .map_err(|e| (e.step, e.op_index, e.message))
    };
    let expected: Vec<_> = (0..7).map(|i| eval(i, &circuit)).collect();
    assert!(matches!(expected[0], Err((4, 0, _))));
    let mut checked = 0;
    for n in [1, 2, 4, 8] {
        let next = AtomicUsize::new(0);
        let result = evaluate_batch(&[&circuit; 7], NonZeroUsize::new(n).unwrap(), |i, c| {
            assert_eq!(i, next.fetch_add(1, SeqCst));
            eval(i, c)
        });
        assert_eq!(result, expected);
        checked += result.len();
    }
    checked
}

#[no_mangle]
pub extern "C" fn verify_angle_batch() -> usize {
    use quantsim_core::ry_preparation::RyPreparation;
    let frames: &[&[f64]] = &[
        &[0.; 3],
        &[0.8, 0.4, -0.1],
        &[f64::NAN; 3],
        &[0.3; 3],
        &[0.7],
        &[],
    ];
    let read = |i: usize, c: &Circuit| {
        let s = c.run_grouped_prefix(c.steps.len()).unwrap();
        let amps: Vec<_> = (0..1u128 << c.num_qubits)
            .map(|a| {
                let z = s.amplitude(a).unwrap();
                (z.re.to_bits(), z.im.to_bits())
            })
            .collect();
        (amps, s.sample_wide(128, i as u64))
    };
    let expected: Vec<_> = frames
        .iter()
        .enumerate()
        .map(|(i, f)| RyPreparation::new(f).map(|p| read(i, p.circuit())))
        .collect();
    let mut checked = 0;
    for cap in [1, 2, 4, 8] {
        let results = RyPreparation::evaluate_batch(frames, NonZeroUsize::new(cap).unwrap(), read);
        assert_eq!(results, expected);
        checked += results.len();
    }
    checked
}
