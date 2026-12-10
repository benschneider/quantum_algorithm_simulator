use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::AmplitudeBatchMethod,
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

const WIRES: usize = 13;
const MASK: usize = (1 << WIRES) - 1;

fn circuit(width: usize) -> Circuit {
    // Relabel the last wire to cross a word boundary in the wide variant.
    let wire = |q: usize| if q == WIRES - 1 { width - 1 } else { q };
    let mut c = Circuit::new(width);
    c.initial_preps.fill(Some(QubitPrep::One));
    c.initial_preps[0] = None;
    let mut gate = |kind, wires: &[usize], angles: &[f32]| {
        c.steps.push(vec![Operation::new(
            kind,
            wires.iter().map(|&q| wire(q) as u32).collect(),
            angles.to_vec(),
        )]);
    };
    // Spread one hole around the register. Long-range chords keep the compact
    // planner from dispatching a one-dimensional paired-site circuit.
    for round in 0..3 {
        for i in 0..WIRES {
            let a = (5 * i) % WIRES;
            let b = (a + 5 + usize::from(round == 1)) % WIRES;
            gate(Gate::FSim, &[a, b], &[0.81 + i as f32 * 0.017, -0.23]);
        }
    }

    gate(Gate::H, &[1], &[]);
    // The diagonal chain connects thirteen touching wires but only q1 and q7
    // can change their basis labels. q12 appears both before and after q1
    // in the operand list. Both values of q12 occur in the superposition.
    for i in 0..WIRES - 1 {
        gate(Gate::CRz, &[i, i + 1], &[0.31 + i as f32 * 0.07]);
    }
    gate(Gate::Rz, &[4], &[0.41]);
    gate(Gate::CRz, &[1, 12], &[0.62]);
    gate(Gate::CY, &[12, 1], &[]);
    gate(Gate::Ry, &[7], &[-0.47]);
    gate(Gate::CX, &[12, 7], &[]);
    gate(Gate::CRz, &[12, 1], &[-0.72]);
    c
}

fn remap_word(word: usize, width: usize) -> u128 {
    let low = (1u128 << (WIRES - 1)) - 1;
    let high = 1u128 << (width - 1);
    let fixed_ones = high - 1 - low;
    (word as u128 & low) | fixed_ones | if word > low as usize { high } else { 0 }
}

fn check_against_dense(c: &Circuit, dense: &Circuit, fixed_charge: bool) {
    let run = dense.run(&Default::default());
    assert!(run.diagnostics.is_empty(), "{:?}", run.diagnostics);
    let expected = run.final_state_vector.unwrap();
    let view = c.prepare_amplitude_prefix(c.steps.len()).unwrap();
    assert_eq!(
        view.method() == AmplitudeBatchMethod::FixedCharge,
        fixed_charge,
        "prepared {:?}",
        view.method()
    );

    let address = |x| remap_word(x, c.num_qubits);
    // Include high-probability states on both control branches, a duplicate
    // and a zero or small amplitude. Preserve their complex phase and order.
    let queries = [MASK ^ (1 << 12), MASK, 0, MASK ^ 2, MASK ^ (1 << 7), MASK];
    let batch = c
        .amplitudes_prefix(
            c.steps.len(),
            &queries.map(|x| BasisIndex::from(address(x))),
        )
        .unwrap();
    assert_eq!(
        batch.method() == AmplitudeBatchMethod::FixedCharge,
        fixed_charge,
        "batch {:?}",
        batch.method()
    );
    for (x, got) in queries.into_iter().zip(batch.amplitudes()) {
        let reference = Complex64::new(expected[x].re.into(), expected[x].im.into());
        assert!(
            (got - reference).norm() < 1e-6,
            "batch {x:#x}: {got} vs {reference}"
        );
    }
    let mut branch_weight = [0.; 2];
    for (x, z) in expected.into_iter().enumerate() {
        let got = view.amplitude(address(x)).unwrap();
        let reference = Complex64::new(z.re.into(), z.im.into());
        assert!(
            (got - reference).norm() < 1e-6,
            "prepared {x:#x}: {got} vs {reference}"
        );
        branch_weight[x >> 12] += reference.norm_sqr();
    }
    assert!(branch_weight.iter().all(|&p| p > 1e-5));
    if c.num_qubits > WIRES {
        assert_eq!(
            view.amplitude(address(MASK) ^ (1 << 32)),
            Some(Complex64::ZERO)
        );
    }
}

#[test]
fn fixed_suffix_bits_select_controlled_rows_and_keep_relative_phases() {
    let dense = circuit(WIRES);
    check_against_dense(&dense, &dense, true);
    check_against_dense(&circuit(66), &dense, true);
}

#[test]
fn later_mixing_rejoins_a_previous_control() {
    let mut c = circuit(WIRES);
    c.steps
        .push(vec![Operation::new(Gate::H, vec![12], vec![])]);
    check_against_dense(&c, &c, true);
}

#[test]
fn all_mixing_falls_back_to_a_safe_thirteen_wire_readout() {
    let mut c = circuit(WIRES);
    // Now every diagonal bond couples two live wires. This genuinely needs
    // a thirteen-wire row under this factorization, above its twelve-bit cap.
    c.steps.push(
        (0..WIRES as u32)
            .map(|q| Operation::new(Gate::Ry, vec![q], vec![0.35]))
            .collect(),
    );
    check_against_dense(&c, &c, false);
}
