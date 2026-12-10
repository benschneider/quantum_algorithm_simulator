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

#[test]
fn calibrated_grid_amplitude_uses_native_blocks_with_its_physical_phase() {
    let c = quantsim_core::circuits::load_template("sycamore_sampling_53").unwrap();
    let depth = 32;
    assert!(matches!(
        c.plan_compact_prefix(depth).unwrap().method(),
        quantsim_core::core::compact::CompactMethod::Grouped
            | quantsim_core::core::compact::CompactMethod::ProductOrGrouped
    ));
    let result = c.amplitudes_prefix(depth, &[BasisIndex::ZERO]).unwrap();
    assert_eq!(result.method(), AmplitudeBatchMethod::Blocks);
    // Independent complex128 contraction of the published gates, with their
    // parameters rounded once to the editor's f32 input precision.
    let reference = Complex64::new(6.910979202561113e-9, 4.691452506700493e-9);
    assert!((result.amplitudes()[0] - reference).norm() / reference.norm() < 1e-11);
}

#[test]
#[ignore = "measure one 53-wire scalar in a fresh process using QUANTSIM_BENCH_STEP"]
fn native_sliced_sycamore_amplitude() {
    let step = std::env::var("QUANTSIM_BENCH_STEP")
        .unwrap_or_else(|_| "36".into())
        .parse()
        .unwrap();
    // Independent complex128 contractions at the stored f32 input angles.
    let (re, im) = match step {
        16 => (1.049053081734941e-08, -2.9892431337818335e-10),
        24 => (-2.3645876295245837e-09, -1.0571905903349191e-09),
        32 => (6.910979202561113e-09, 4.691452506700493e-09),
        36 => (-1.2331894451825117e-08, -1.3483932186176834e-09),
        40 => (-3.4364072607881587e-09, 7.999040751234787e-09),
        44 => (7.362171150588313e-09, 4.820350349188861e-09),
        _ => panic!("No independently verified amplitude at step {step}"),
    };
    let circuit = quantsim_core::circuits::load_template("sycamore_sampling_53").unwrap();
    let start = std::time::Instant::now();
    let batch = circuit
        .amplitudes_prefix(step, &[BasisIndex::ZERO])
        .unwrap();
    let elapsed = start.elapsed();
    let z = batch.amplitudes()[0];
    let reference = Complex64::new(re, im);
    let relative = (z - reference).norm() / reference.norm();
    eprintln!(
        "step={step} seconds={:.9} re={} im={} relative={relative:e}",
        elapsed.as_secs_f64(),
        z.re,
        z.im
    );
    assert_eq!(batch.method(), AmplitudeBatchMethod::Blocks);
    assert!(relative < 1e-11);
}

#[test]
#[ignore = "independent Cirq check for a nonzero 53-wire output at step 36"]
fn native_sliced_sycamore_all_ones() {
    let circuit = quantsim_core::circuits::load_template("sycamore_sampling_53").unwrap();
    let address = BasisIndex::from((1u128 << 53) - 1);
    let batch = circuit.amplitudes_prefix(36, &[address]).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::Blocks);
    let reference = Complex64::new(-6.79055270923576e-9, 1.1660752610530831e-8);
    let relative = (batch.amplitudes()[0] - reference).norm() / reference.norm();
    eprintln!("all ones at step 36: {relative:e} relative error");
    assert!(relative < 1e-11);
}

#[test]
#[ignore = "multi-second release check against an independent Cirq contraction"]
fn sliced_batch_preserves_requested_output_order() {
    let mut circuit = quantsim_core::circuits::load_template("sycamore_sampling_53").unwrap();
    let outputs = [3u8, 1, 0, 2, 3];
    let addresses = outputs.map(BasisIndex::from);
    let batch = circuit.amplitudes_prefix(33, &addresses).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::Blocks);
    // native_batch_reference.py 33 0 1 --base 0 --partition, indexed by word.
    let reference = [
        Complex64::new(-1.1715691678002139e-8, 4.078768631457656e-9),
        Complex64::new(3.5688677247705393e-9, 4.687274353599509e-9),
        Complex64::new(-6.094336649168109e-9, -7.4237399951442065e-9),
        Complex64::new(-8.876311213480911e-9, 7.78181730447244e-9),
    ];
    assert_eq!(batch.amplitudes().len(), addresses.len());
    for (&value, index) in batch.amplitudes().iter().zip(outputs) {
        let expected = reference[usize::from(index)];
        assert!((value - expected).norm() < 1e-11 * expected.norm());
    }

    // Editing the output basis mixes pairs of independently referenced rows.
    circuit.steps.truncate(33);
    circuit
        .steps
        .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
    let edited = circuit.amplitudes_prefix(34, &addresses).unwrap();
    assert_eq!(edited.method(), AmplitudeBatchMethod::Blocks);
    assert_eq!(edited.amplitudes().len(), outputs.len());
    for (&value, index) in edited.amplitudes().iter().zip(outputs) {
        let i = usize::from(index);
        let (low, high) = (reference[i & !1], reference[i | 1]);
        let expected =
            (if i & 1 == 0 { low + high } else { low - high }) * std::f64::consts::FRAC_1_SQRT_2;
        assert!((value - expected).norm() < 1e-11 * expected.norm());
    }
}

#[test]
#[ignore = "wide sparse batch compared with Cirq at the stored gate precision"]
fn two_distant_output_pairs_share_one_public_query_budget() {
    let circuit = quantsim_core::circuits::load_template("sycamore_sampling_53").unwrap();
    let ones = (1u64 << 53) - 1;
    let addresses = [ones, 0, ones ^ 1, 1, 0].map(BasisIndex::from);
    let batch = circuit.amplitudes_prefix(36, &addresses).unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::Blocks);
    // Independent Cirq/Quimb runs with q0 open at the all-zero and all-one bases.
    let zero = Complex64::new(-1.233189445182523e-8, -1.34839321861781e-9);
    let expected = [
        Complex64::new(-6.790552709235903e-9, 1.1660752610530806e-8),
        zero,
        Complex64::new(-6.5437000696451525e-9, 1.1039088826190171e-9),
        Complex64::new(1.2097865182794536e-9, 5.765741433936266e-9),
        zero,
    ];
    assert_eq!(batch.amplitudes().len(), expected.len());
    for (&value, reference) in batch.amplitudes().iter().zip(expected) {
        assert!((value - reference).norm() < 1e-11 * reference.norm());
    }
}
