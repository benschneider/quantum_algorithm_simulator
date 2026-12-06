use quantsim_core::{
    core::{
        circuit::Circuit,
        types::{Gate, Operation, QubitPrep},
    },
    BasisIndex as B,
};
fn add(c: &mut Circuit, g: Gate, w: &[u32], p: &[f32]) {
    c.steps
        .push(vec![Operation::new(g, w.to_vec(), p.to_vec())]);
}

#[test]
fn builtins_and_preparations_agree_with_grouped_at_every_prefix() {
    use Gate::*;
    let mut c = Circuit::new(6);
    c.initial_preps = vec![
        Some(QubitPrep::One),
        Some(QubitPrep::Plus),
        Some(QubitPrep::Minus),
        None,
        Some(QubitPrep::Zero),
    ];
    for j in 0..3 {
        let a = (j + 2) % 6;
        let b = (j + 4) % 6;
        let d = (j + 1) % 6;
        for (g, w, p) in [
            (CX, vec![a, b], vec![]),
            (SWAP, vec![b, d], vec![]),
            (H, vec![b], vec![]),
            (CY, vec![b, d], vec![]),
            (Y, vec![a], vec![]),
            (Ry, vec![a], vec![0.51]),
            (Z, vec![b], vec![]),
            (X, vec![d], vec![]),
            (Rz, vec![b], vec![-0.3]),
            (CCNOT, vec![d, a, b], vec![]),
            (CCZ, vec![a, d, b], vec![]),
            (ZPow, vec![d], vec![0.25]),
            (Rx, vec![b], vec![1.1]),
            (CRz, vec![a, b], vec![0.71]),
            (CZ, vec![d, b], vec![]),
            (CZPow, vec![a, b], vec![0.23]),
            (CCZPow, vec![b, d, a], vec![-0.5]),
        ] {
            add(&mut c, g, &w, &p);
        }
    }
    for k in 0..=c.steps.len() {
        let g = c.run_grouped_prefix(k).unwrap();
        let s = c.run_pauli_sector_prefix(k, 64).unwrap();
        for j in 0..64u32 {
            let idx = B::from(j);
            let delta = s.amplitude(&idx).unwrap() - g.amplitude_wide(&idx).unwrap();
            assert!(delta.norm() < 2e-6, "step {k} address {j} delta {delta}");
        }
    }
}

#[test]
fn controls_can_be_equal_opposite_fixed_or_independent() {
    use Gate::*;
    let mut c = Circuit::new(257);
    add(&mut c, H, &[256], &[]);
    add(&mut c, CX, &[256, 2], &[]);
    add(&mut c, CCNOT, &[256, 2, 4], &[]); // equal controls
    add(&mut c, X, &[2], &[]);
    add(&mut c, CCNOT, &[256, 2, 5], &[]); // opposite
    add(&mut c, X, &[6], &[]);
    add(&mut c, CCNOT, &[6, 4, 0], &[]); // fixed one
    add(&mut c, CCNOT, &[256, 5, 7], &[]); // fixed zero
    add(&mut c, SWAP, &[256, 1], &[]);
    let mut s = c.run_pauli_sector_prefix(99, 2).unwrap();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for i in [68u32, 83] {
        assert_eq!(s.amplitude(&B::from(i)).unwrap().re, h);
    }
    let x = B::from(68u32 ^ 83);
    let z = B::from(4u32);
    s.rotate(&x, &z, 1.).unwrap();
    assert_eq!(s.sector().rank(), 1);
    add(&mut c, H, &[256], &[]);
    add(&mut c, CCNOT, &[1, 256, 8], &[]);
    assert!(c.run_pauli_sector_prefix(99, 4).is_err());
    assert_eq!(c.run_pauli_sector_prefix(99, 8).unwrap().sector().rank(), 3);
}

#[test]
fn invalid_and_unsupported_steps_are_located() {
    for (g, w, p) in [
        (Gate::SYC, vec![0, 1], vec![]),
        (Gate::H, vec![4], vec![]),
        (Gate::CX, vec![1, 1], vec![]),
        (Gate::Rx, vec![1], vec![f32::NAN]),
        (Gate::Ry, vec![1], vec![]),
    ] {
        let mut c = Circuit::new(3);
        add(&mut c, Gate::H, &[0], &[]);
        add(&mut c, g, &w, &p);
        assert!(c.run_pauli_sector_prefix(1, 2).is_ok());
        assert_eq!(c.run_pauli_sector_prefix(2, 8).unwrap_err().step, 1);
    }
    let mut c = Circuit::new(1);
    c.initial_state = Some(vec![]);
    assert!(c.run_pauli_sector_prefix(0, 1).is_err());
}
