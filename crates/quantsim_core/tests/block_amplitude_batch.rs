use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::AmplitudeBatchMethod,
    types::{Gate, Operation},
    BasisIndex,
};

#[test]
fn mixed_connected_batch_selects_blocks_and_returns_authored_amplitudes() {
    // Each output is a sum of two product amplitudes after rotating a phased GHZ state.
    let n = 18;
    let mut c = Circuit::new(n);
    let mut push = |gate, wires, params| c.steps.push(vec![Operation::new(gate, wires, params)]);
    push(Gate::H, vec![0], vec![]);
    for q in 1..n {
        push(Gate::CX, vec![0, q as u32], vec![]);
    }
    push(Gate::ZPow, vec![0], vec![0.25]);
    let angles: Vec<_> = (0..n).map(|q| 0.12 + q as f32 * 0.046).collect();
    for (q, &angle) in angles.iter().enumerate() {
        push(Gate::Ry, vec![q as u32], vec![angle]);
    }
    push(Gate::CX, vec![0, 17], vec![]);
    push(Gate::SWAP, vec![1, 16], vec![]);
    push(Gate::X, vec![4], vec![]);
    let outputs = [0u32, 16, 1, 0x2a551, 0x1ffee, 0x3ffff, 16];
    let indices: Vec<_> = outputs.into_iter().map(BasisIndex::from).collect();
    let batch = c.amplitudes_prefix(usize::MAX, &indices).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::Blocks);
    assert_eq!(batch.amplitudes().len(), outputs.len());
    for (i, &value) in outputs.iter().zip(batch.amplitudes()) {
        let mut addr = i ^ 16;
        if ((addr >> 1) ^ (addr >> 16)) & 1 == 1 {
            addr ^= (1 << 1) | (1 << 16);
        }
        addr ^= (addr & 1) << 17;
        let (mut zero, mut one) = (1.0, 1.0);
        for (q, &a) in angles.iter().enumerate() {
            let (sin, cos) = (0.5 * f64::from(a)).sin_cos();
            if addr & (1 << q) == 0 {
                zero *= cos;
                one *= -sin;
            } else {
                zero *= sin;
                one *= cos;
            }
        }
        let expected = (zero + Complex64::from_polar(one, std::f64::consts::FRAC_PI_4))
            * std::f64::consts::FRAC_1_SQRT_2;
        assert!((value - expected).norm() < 2e-14, "output {i}");
    }
}

#[test]
fn batch_fallback_preserves_wide_addresses_explicit_input_and_diagnostics() {
    let mut wide = Circuit::new(145);
    wide.steps
        .push(vec![Operation::new(Gate::X, vec![141], vec![])]);
    let supported = BasisIndex::from(1u8) << 141;
    let result = wide
        .amplitudes_prefix(1, &[supported, BasisIndex::ZERO])
        .unwrap();
    assert_eq!(result.method(), AmplitudeBatchMethod::Compact);
    assert_eq!(result.amplitudes(), &[Complex64::ONE, Complex64::ZERO]);
    assert!(wide
        .amplitudes_prefix(1, &[BasisIndex::from(1u8) << 145])
        .is_err());
    assert!(wide
        .amplitudes_prefix(1, &[])
        .unwrap()
        .amplitudes()
        .is_empty());

    let mut c = Circuit::new(1);
    c.initial_state = Some(vec![
        num_complex::Complex32::ZERO,
        num_complex::Complex32::I,
    ]);
    let result = c.amplitudes_prefix(0, &[1u8.into()]).unwrap();
    assert_eq!(result.method(), AmplitudeBatchMethod::Dense);
    assert_eq!(result.amplitudes(), &[Complex64::I]);
    c.steps
        .push(vec![Operation::new(Gate::CX, vec![0, 1], vec![])]);
    assert!(c.amplitudes_prefix(1, &[0u8.into()]).is_err());
}

#[test]
fn idle_wires_do_not_turn_a_small_factor_into_a_block_workload() {
    let mut c = Circuit::new(100);
    for (gate, wires, params) in [
        (Gate::H, vec![2], vec![]),
        (Gate::CX, vec![2, 91], vec![]),
        (Gate::Ry, vec![91], vec![0.75]),
        (Gate::Rx, vec![2], vec![-0.5]),
        (Gate::CX, vec![91, 2], vec![]),
    ] {
        c.steps.push(vec![Operation::new(gate, wires, params)]);
    }
    let addresses = [BasisIndex::from(1u8) << 91, 0u8.into(), 4u8.into()];
    let batch = c.amplitudes_prefix(5, &addresses).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::Compact);
    let original = c.prepare_amplitude_prefix(5).unwrap();
    for (a, &z) in addresses.iter().zip(batch.amplitudes()) {
        assert_eq!(Some(z), original.amplitude_wide(a));
    }
}
