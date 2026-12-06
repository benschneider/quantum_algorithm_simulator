use num_complex::Complex64 as C;
use quantsim_core::{
    core::{
        circuit::Circuit,
        compact::AmplitudeBatchMethod as Method,
        types::{Gate, Operation, QubitPrep},
    },
    BasisIndex as B,
};
fn op(g: Gate, w: &[u32], p: &[f32]) -> Operation {
    Operation::new(g, w.to_vec(), p.to_vec())
}
fn add(c: &mut Circuit, g: Gate, w: &[u32], p: &[f32]) {
    c.steps.push(vec![op(g, w, p)]);
}
fn fixture() -> Circuit {
    use Gate::*;
    let mut c = Circuit::new(5);
    c.initial_preps = vec![
        Some(QubitPrep::One),
        Some(QubitPrep::Minus),
        Some(QubitPrep::Plus),
    ];
    c.steps.push(vec![
        op(Ry, &[0], &[0.51]),
        op(H, &[3], &[]),
        op(Rx, &[4], &[1.2]),
    ]);
    for (g, w, p) in [
        (Y, vec![0], vec![]),
        (CX, vec![0, 2], vec![]),
        (CY, vec![1, 3], vec![]),
        (CRz, vec![3, 0], vec![0.9]),
        (CCNOT, vec![4, 3, 2], vec![]),
        (ZPow, vec![2], vec![0.25]),
        (CZPow, vec![4, 1], vec![-0.2]),
        (CCZPow, vec![4, 3, 0], vec![0.75]),
        (Rz, vec![1], vec![-0.7]),
        (X, vec![0], vec![]),
        (Z, vec![3], vec![]),
        (CZ, vec![2, 1], vec![]),
        (CCZ, vec![4, 1, 0], vec![]),
        (SWAP, vec![0, 3], vec![]),
    ] {
        add(&mut c, g, &w, &p);
    }
    c
}

#[test]
fn forward_phase_and_inverse_address_match_all_outputs() {
    let c = fixture();
    let addresses = (0..32u32)
        .rev()
        .chain([7, 3, 7])
        .map(B::from)
        .collect::<Vec<_>>();
    let source = c.run_pauli_sector_prefix(1, 32).unwrap();
    for end in 2..=c.steps.len() {
        let map = c.terminal_monomial_remap(end).unwrap();
        assert_eq!(map.source_depth(), 1);
        let entire = c.run_pauli_sector_prefix(end, 32).unwrap();
        let batch = c.amplitudes_monomial_prefix(end, &addresses).unwrap();
        assert_eq!(batch.method(), Method::TerminalMonomial);
        for (a, v) in addresses.iter().zip(batch.amplitudes()) {
            let (b, p) = map.source_index_and_phase(a).unwrap();
            let expected = entire.amplitude(a).unwrap();
            assert!((source.amplitude(&b).unwrap() * p - expected).norm() < 1e-14);
            assert!((*v - expected).norm() < 1e-14);
        }
        assert!(map.source_index_and_phase(&B::from(32u8)).is_none());
    }
    assert_eq!(
        c.terminal_basis_remap(usize::MAX).unwrap().source_depth(),
        c.steps.len() - 1
    );
}

#[test]
fn wide_y_convention_and_zero_inputs() {
    for width in [1, 64, 128, 129, 257] {
        let q = (width - 1) as u32;
        let mut c = Circuit::new(width);
        add(&mut c, Gate::Y, &[q], &[]);
        let top = B::from(1u8) << q;
        let zero = B::default();
        let map = c.terminal_monomial_remap(1).unwrap();
        assert_eq!(map.source_index_and_phase(&top), Some((zero.clone(), C::I)));
        assert_eq!(
            map.source_index_and_phase(&zero),
            Some((top.clone(), -C::I))
        );
        assert_eq!(
            c.amplitudes_monomial_prefix(1, &[zero, top])
                .unwrap()
                .amplitudes(),
            &[C::ZERO, C::I]
        );
    }
}

#[test]
fn mixed_column_and_overrides_stay_in_prefix() {
    let mut c = fixture();
    c.steps
        .push(vec![op(Gate::Z, &[0], &[]), op(Gate::H, &[1], &[])]);
    add(&mut c, Gate::CY, &[0, 2], &[]);
    let end = c.steps.len();
    assert_eq!(
        c.terminal_monomial_remap(end).unwrap().source_depth(),
        end - 1
    );
    let all = (0..32u32).map(B::from).collect::<Vec<_>>();
    let s = c.run_pauli_sector_prefix(end, 32).unwrap();
    for (a, v) in all.iter().zip(
        c.amplitudes_monomial_prefix(end, &all)
            .unwrap()
            .amplitudes(),
    ) {
        assert!((*v - s.amplitude(a).unwrap()).norm() < 1e-6);
    }
    let matrix = c.registry.eval(&Gate::H, &[], &[0]).unwrap();
    let mut op = op(Gate::Y, &[0], &[]);
    op.matrix = Some(Box::new(matrix));
    c.steps.push(vec![op]);
    assert_eq!(
        c.terminal_monomial_remap(end + 1).unwrap().source_depth(),
        end + 1
    );
}

#[test]
fn invalid_wire_overlap_query_and_empty_batch() {
    let mut c = fixture();
    let d = c.steps.len();
    assert!(c.amplitudes_monomial_prefix(d, &[B::from(32u8)]).is_err());
    c.steps
        .push(vec![op(Gate::Rz, &[0], &[0.3]), op(Gate::Y, &[0], &[])]);
    assert_eq!(c.terminal_monomial_remap(d + 1).err().unwrap().op_index, 1);
    c.steps[d] = vec![op(Gate::CCNOT, &[0, 1, 5], &[])];
    assert_eq!(c.terminal_monomial_remap(d + 1).err().unwrap().step, d);
    assert_eq!(
        c.amplitudes_monomial_prefix(d + 1, &[]).unwrap().method(),
        Method::Empty
    );
}

#[test]
fn parity_tables_match_scalar_walk_across_thresholds() {
    use rand::{rngs::StdRng, Rng, SeedableRng};
    let mut rng = StdRng::seed_from_u64(913);
    for width in [3, 9, 17, 32, 64] {
        let mut c = Circuit::new(width);
        c.initial_preps = vec![Some(QubitPrep::Plus); width];
        for k in 0..75 {
            let a = rng.gen_range(0..width as u32);
            let b = (a + 1) % width as u32;
            let d = (a + 2) % width as u32;
            match k % 9 {
                0 => add(&mut c, Gate::CCZPow, &[a, b, d], &[0.79]),
                1 => add(&mut c, Gate::CY, &[a, d], &[]),
                2 => add(&mut c, Gate::SWAP, &[a, b], &[]),
                3 => add(&mut c, Gate::X, &[a], &[]),
                4 => add(&mut c, Gate::CX, &[d, b], &[]),
                5 => add(&mut c, Gate::Rz, &[a], &[-0.79]),
                6 => add(&mut c, Gate::Y, &[a], &[]),
                7 => add(&mut c, Gate::CRz, &[d, a], &[1.1]),
                _ => add(&mut c, Gate::CZ, &[a, b], &[]),
            }
        }
        add(&mut c, Gate::CY, &[width as u32 - 1, 0], &[]);
        let map = c.terminal_monomial_remap(usize::MAX).unwrap();
        let addr = (0..1025)
            .map(|_| B::from(rng.gen::<u64>() >> (64 - width)))
            .collect::<Vec<_>>();
        let base = std::f64::consts::FRAC_1_SQRT_2.powi(width as i32);
        for n in [63, 64, 127, 256, 1023, 1024, 1025] {
            let values = c
                .amplitudes_monomial_prefix(usize::MAX, &addr[..n])
                .unwrap();
            for (a, v) in addr.iter().zip(values.amplitudes()) {
                let (_, p) = map.source_index_and_phase(a).unwrap();
                assert!((*v / base - p).norm() < 5e-14);
            }
        }
    }
}

#[test]
fn automatic_product_then_controlled_phases_uses_terminal_lookup() {
    let mut c = Circuit::new(18);
    for q in 0..18 {
        add(&mut c, Gate::Ry, &[q], &[0.39 + 0.017 * q as f32]);
    }
    for i in 0..54 {
        let a = i % 18;
        let b = (i + 7) % 18;
        let d = (i + 3) % 18;
        add(&mut c, Gate::CY, &[a, b], &[]);
        add(&mut c, Gate::CCZPow, &[a, b, d], &[0.33]);
    }
    let addr = (0..256u32).map(|i| B::from(i * 791)).collect::<Vec<_>>();
    let auto = c.amplitudes_prefix(usize::MAX, &addr).unwrap();
    assert_eq!(auto.method(), Method::TerminalMonomial);
    let forced = c.amplitudes_monomial_prefix(usize::MAX, &addr).unwrap();
    assert_eq!(auto.amplitudes(), forced.amplitudes());
    add(&mut c, Gate::H, &[0], &[]);
    assert_eq!(
        c.terminal_monomial_remap(usize::MAX)
            .unwrap()
            .source_depth(),
        c.steps.len()
    );
}

#[test]
fn automatic_constrained_paths_after_interleaved_mixing() {
    let mut c = Circuit::new(18);
    for q in 0..6 {
        add(&mut c, Gate::Ry, &[q], &[0.31]);
    }
    for i in 0..54 {
        let a = i % 18;
        let b = (i + 7) % 18;
        let d = (i + 3) % 18;
        add(&mut c, Gate::CY, &[a, b], &[]);
        add(&mut c, Gate::CCZPow, &[a, b, d], &[0.33]);
        if i % 13 == 0 {
            add(&mut c, Gate::H, &[d], &[]);
        }
    }
    add(&mut c, Gate::CX, &[1, 2], &[]);
    add(&mut c, Gate::X, &[0], &[]);
    let addr = (0..32769u32).map(B::from).collect::<Vec<_>>();
    let batch = c.amplitudes_prefix(usize::MAX, &addr).unwrap();
    assert_eq!(batch.method(), Method::ConstrainedPaths);
    let reference = c.run_pauli_sector_prefix(usize::MAX, 1 << 18).unwrap();
    assert!(batch.amplitudes().iter().any(|v| v.norm() > 1e-6));
    for (v, a) in batch.amplitudes().iter().zip(&addr) {
        assert!((*v - reference.amplitude(a).unwrap()).norm() < 1e-13);
    }
}
