use num_complex::{Complex32, Complex64};
use quantsim_core::{
    circuit::{forward_qft_steps, Circuit, RunOptions},
    core::compact::AmplitudeBatchMethod,
    types::{Gate, Operation},
    BasisIndex,
};

fn op(id: Gate, wires: &[u32], params: &[f32]) -> Operation {
    Operation::new(id, wires.to_vec(), params.to_vec())
}

fn fixture(width: usize, dense: bool) -> Circuit {
    let n = 1usize << width;
    let mut c = Circuit::new(width);
    let mut state = vec![Complex32::ZERO; n];
    if dense {
        for (i, z) in state.iter_mut().enumerate() {
            *z = Complex32::from_polar((n as f32).sqrt().recip(), (i as f32 * 0.11).sin());
        }
    } else {
        state[3] = Complex32::new(0.5, 0.5);
        state[n - 1] = Complex32::new(-0.5, 0.5);
    }
    c.initial_state = Some(state);
    let qft = forward_qft_steps(0, width).unwrap();
    c.steps = qft.clone();
    c.steps.push(vec![
        op(Gate::Z, &[(width - 1) as u32], &[]),
        op(Gate::ZPow, &[(width - 2) as u32], &[0.25]),
    ]);
    c.steps.extend(qft);
    c
}

fn compare(c: &Circuit, depth: usize, qs: &[usize]) -> AmplitudeBatchMethod {
    // Disable Fourier fusion in the independent gate-by-gate reference.
    let dense = c.run_prefix(
        depth,
        &RunOptions {
            snapshot_state_per_step: true,
            ..Default::default()
        },
    );
    assert!(dense.diagnostics.is_empty());
    let state = dense.final_state_vector.unwrap();
    let queries: Vec<BasisIndex> = qs.iter().copied().map(Into::into).collect();
    let actual = c.amplitudes_prefix(depth, &queries).unwrap();
    for (&q, &value) in qs.iter().zip(actual.amplitudes()) {
        let reference = Complex64::new(state[q].re.into(), state[q].im.into());
        assert!(
            (value - reference).norm() < 3e-6,
            "{q}: {value} vs {reference}"
        );
    }
    actual.method()
}

#[test]
fn sparse_and_dense_paths_preserve_trailing_permutations_and_query_order() {
    let mut c = fixture(8, false);
    let original = c.steps.len();
    c.steps
        .push(vec![op(Gate::CX, &[1, 4], &[]), op(Gate::X, &[6], &[])]);
    c.steps.push(vec![op(Gate::SWAP, &[0, 7], &[])]);
    for end in original..=c.steps.len() {
        assert_eq!(
            compare(&c, end, &[0, 255, 253, 254, 1, 9, 255]),
            AmplitudeBatchMethod::FourierWindow
        );
    }
    // Removing the final built-in swap changes the physical ordering.
    assert_ne!(
        compare(&c, original - 1, &[1, 9, 127]),
        AmplitudeBatchMethod::FourierWindow
    );
    let dense = fixture(8, true);
    assert_eq!(
        compare(&dense, dense.steps.len(), &(0..256).collect::<Vec<_>>()),
        AmplitudeBatchMethod::FourierFft
    );
}

#[test]
fn edited_blocks_collisions_and_invalid_inputs_preserve_diagnostics() {
    let mut c = fixture(5, false);
    let window = 2 * c.num_qubits;
    c.steps[window].push(op(Gate::Z, &[4], &[]));
    let err = c
        .amplitudes_prefix(usize::MAX, &[1usize.into()])
        .unwrap_err();
    assert_eq!((err.step, err.op_index), (window, 2));
    c.steps[window].pop();
    c.steps[0][0] = op(Gate::X, &[4], &[]);
    assert_eq!(
        compare(&c, c.steps.len(), &[0, 1, 8, 31]),
        AmplitudeBatchMethod::Dense
    );
    c = fixture(5, false);
    c.initial_state.as_mut().unwrap().truncate(7);
    assert!(c.amplitudes_prefix(usize::MAX, &[0usize.into()]).is_err());
    c = fixture(5, false);
    c.initial_state.as_mut().unwrap()[0] = Complex32::new(f32::NAN, 0.);
    assert!(c.amplitudes_prefix(usize::MAX, &[0usize.into()]).is_err());
}

#[test]
fn standalone_fft_survives_amplitude_remapping_and_future_edits() {
    let width = 6;
    let mut c = fixture(width, true);
    c.steps = forward_qft_steps(0, width).unwrap();
    let end = c.steps.len();
    c.steps.push(vec![op(Gate::X, &[2], &[])]);
    c.steps.push(vec![op(Gate::CX, &[2, 3], &[])]);
    // The public inverse-permutation utility still exposes the full suffix.
    assert_eq!(
        c.terminal_basis_remap(end + 2).unwrap().source_depth(),
        end - 1
    );
    let view = c.prepare_amplitude_prefix(end + 2).unwrap();
    assert_eq!(view.source_depth(), end);
    let expected = c
        .run_prefix(end + 2, &Default::default())
        .final_state_vector
        .unwrap();
    for (q, z) in expected.into_iter().enumerate() {
        let actual = view.amplitude(q as u128).unwrap();
        assert!((actual - Complex64::new(z.re.into(), z.im.into())).norm() < 5e-7);
    }
    // Out-of-range diagnostics retain the authored permutation boundary.
    let invalid = c.amplitudes_prefix(end + 2, &[64usize.into()]).unwrap_err();
    assert_eq!(invalid.step, end - 1);
}

#[test]
fn diagonal_rotation_keeps_its_global_phase_at_the_singular_node() {
    // For an impulse at x and address y=-x mod N, the Fourier kernel is
    // the mean diagonal entry. This includes the phase of the zero leg of Rz.
    let w = 9usize;
    let n = 1usize << w;
    let x = 11;
    let mut c = Circuit::new(w);
    let mut state = vec![Complex32::ZERO; n];
    state[x] = Complex32::I;
    c.initial_state = Some(state);
    let qft = forward_qft_steps(0, w).unwrap();
    c.steps = qft.clone();
    let rz = op(Gate::Rz, &[(w - 1) as u32], &[0.73]);
    c.steps.push(vec![rz]);
    c.steps.extend(qft);
    let y = n - x;
    let batch = c
        .amplitudes_prefix(
            usize::MAX,
            &[y.into(), (y + 1).into(), (y - 1).into(), y.into()],
        )
        .unwrap();
    assert_eq!(batch.method(), AmplitudeBatchMethod::FourierWindow);
    let mean = (0.73f32 / 2.).cos();
    assert!((batch.amplitudes()[0] - Complex64::new(0., mean.into())).norm() < 1e-15);
    assert_eq!(batch.amplitudes()[0], batch.amplitudes()[3]);
}

#[test]
fn sparse_full_export_uses_the_same_work_rule_as_a_partial_batch() {
    let c = fixture(7, false);
    let all: Vec<_> = (0..128).collect();
    assert_eq!(
        compare(&c, c.steps.len(), &all),
        AmplitudeBatchMethod::FourierWindow
    );
}

#[test]
fn periodic_middle_matches_gate_evolution_on_low_and_internal_bands() {
    let width = 9;
    let queries: Vec<_> = (0..1usize << width).collect();
    for (top, dense, count, route) in [
        (3, true, 19, AmplitudeBatchMethod::FourierWindow),
        (5, true, 19, AmplitudeBatchMethod::FourierWindow),
        (6, false, 512, AmplitudeBatchMethod::FourierWindow),
        (6, true, 512, AmplitudeBatchMethod::FourierFft),
    ] {
        let mut c = fixture(width, dense);
        c.steps[2 * width] = vec![
            op(Gate::Rz, &[top - 2], &[-0.53]),
            op(Gate::ZPow, &[top], &[0.37]),
        ];
        assert_eq!(compare(&c, c.steps.len(), &queries[..count]), route);
    }
    // Each occupied input only reaches its reflected residue class.
    let mut c = fixture(width, false);
    c.steps[2 * width] = vec![op(Gate::ZPow, &[1], &[0.25])];
    let batch = c
        .amplitudes_prefix(usize::MAX, &[0usize.into(), 128usize.into()])
        .unwrap();
    assert_eq!(batch.amplitudes(), &[Complex64::ZERO; 2]);
    let options = RunOptions {
        shots: Some(128),
        rng_seed: Some(118),
        ..Default::default()
    };
    let shots = c.run_prefix(c.steps.len(), &options).measurements.unwrap();
    let gate_by_gate = RunOptions {
        snapshot_state_per_step: true,
        ..options
    };
    assert_eq!(shots.len(), 128);
    assert_eq!(
        shots,
        c.run_prefix(c.steps.len(), &gate_by_gate)
            .measurements
            .unwrap()
    );
}
