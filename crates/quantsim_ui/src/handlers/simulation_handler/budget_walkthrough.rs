//! A selected prefix factors across the connected components of its gate operands,
//! for product input and unitary gates. We run affordable components sequentially.
//! A missing state is never substituted for the input to another gate.
use crate::state::simulation_state::WalkthroughReadout;
use quantsim_core::{
    circuit::Circuit,
    circuits::ModularBlock,
    core::endian_utils::is_unitary,
    types::{Gate, GateMatrix, Operation, Param, QubitPrep},
};

/// A conservative dense working-set allowance per component (amplitude vector,
/// output, and gate application scratch). Gate definitions and circuit metadata
/// are outside this model. This is not a limit on process RSS.
fn fits(width: usize, max_bytes: u64) -> bool {
    // Divide first: shifting a byte count left could overflow even with a valid shift.
    width < usize::BITS as usize && (1_u64 << width) <= max_bytes / 32
}

struct Components {
    parent: Vec<usize>,
    width: Vec<usize>,
}

impl Components {
    fn new(wires: usize) -> Self {
        Self {
            parent: (0..wires).collect(),
            width: vec![1; wires],
        }
    }

    fn root(&mut self, mut q: usize) -> usize {
        while self.parent[q] != q {
            self.parent[q] = self.parent[self.parent[q]];
            q = self.parent[q];
        }
        q
    }

    fn join(&mut self, a: usize, b: usize) -> usize {
        let (mut a, mut b) = (self.root(a), self.root(b));
        if a != b {
            if self.width[a] < self.width[b] {
                std::mem::swap(&mut a, &mut b);
            }
            self.parent[b] = a;
            self.width[a] += self.width[b];
        }
        a
    }
}

// Certify explicit matrices before allowing an unrelated wire's probability to
// survive a skipped block. An unnormalised map could change its total mass.
fn check_gate(circuit: &Circuit, op: &Operation) -> Result<(), String> {
    if let Some(matrix) = op.matrix.as_deref() {
        let (rows, cols) = match matrix {
            GateMatrix::BigEndian(m) => m.shape(),
            GateMatrix::LittleEndian(m) => (m.nrows(), m.ncols()),
        };
        if rows != cols || !rows.is_power_of_two() || rows.ilog2() as usize != op.qubits.len() {
            return Err("matrix dimensions do not match the operands".into());
        }
        if let GateMatrix::LittleEndian(m) = matrix {
            // Full residue permutations cost one visit per stored entry, even if
            // the controlled multiplication itself exceeds the simulation budget.
            if m.nnz() == rows && m.row_offsets().iter().copied().eq(0..=rows) {
                let mut seen = vec![false; cols];
                if m.col_indices().iter().zip(m.values()).all(|(&col, z)| {
                    !std::mem::replace(&mut seen[col], true) && (z.norm_sqr() - 1.).abs() <= 1e-6
                }) {
                    return Ok(());
                }
            }
        }
        if rows > 16 {
            return Err("Walkthrough supports explicit matrices up to 16 × 16 and larger sparse phase permutations.".into());
        }
        if !is_unitary(&matrix.to_dmatrix()).0 {
            return Err("Walkthrough requires unitary gates.".into());
        }
    } else {
        let meta = circuit.registry.get_meta(&op.id).ok_or("unknown gate")?;
        if op.id == Gate::Custom || op.qubits.len() != meta.arity.as_usize() {
            return Err("missing gate matrix or incorrect operand count".into());
        }
        if op.params.len() != usize::from(meta.is_parametric)
            || op.params.iter().any(|Param::Scalar(v)| !v.is_finite())
        {
            return Err("incorrect or nonfinite gate parameters".into());
        }
    }
    Ok(())
}

/// For each requested (count, residue), sum this component's Born probabilities
/// over every assignment of its other wires. Independent components multiply.
fn accumulate_joint(
    joint: &mut [f64],
    block: &ModularBlock,
    wires: &[usize],
    probabilities: &[f32],
) {
    let local_bits = |register: &[usize]| -> Vec<(usize, usize)> {
        register
            .iter()
            .enumerate()
            .filter_map(|(bit, q)| wires.binary_search(q).ok().map(|local| (bit, local)))
            .collect()
    };
    let count_bits = local_bits(&block.count_wires);
    let residue_bits = local_bits(&block.work_wires);
    if count_bits.is_empty() && residue_bits.is_empty() {
        return;
    }
    let mask = count_bits
        .iter()
        .chain(&residue_bits)
        .fold(0, |mask, &(_, local)| mask | (1 << local));
    let free = (probabilities.len() - 1) ^ mask;
    let scatter = |value, bits: &[(usize, usize)]| {
        bits.iter()
            .fold(0, |v, &(src, dst)| v | (((value >> src) & 1usize) << dst))
    };
    for (x, (p, &residue)) in joint.iter_mut().zip(&block.remainders).enumerate() {
        let fixed = scatter(x, &count_bits) | scatter(residue, &residue_bits);
        let mut mass = 0.;
        let mut extra = free;
        loop {
            mass += f64::from(probabilities[fixed | extra]);
            if extra == 0 {
                break;
            }
            extra = (extra - 1) & free;
        }
        *p *= mass;
    }
}

pub(super) fn run(
    circuit: &Circuit,
    steps: usize,
    max_bytes: u64,
    block: Option<&ModularBlock>,
) -> Result<(WalkthroughReadout, Option<Vec<f64>>), String> {
    let n = circuit.num_qubits;
    if n == 0 || circuit.initial_preps.len() > n {
        return Err("Invalid input register or preparation width.".into());
    }
    let mut components = Components::new(n);
    let mut first_skipped_step = None;
    if let Some(input) = &circuit.initial_state {
        if n >= usize::BITS as usize || input.len() != 1usize << n {
            return Err("Invalid input state vector dimension.".into());
        }
        let norm: f64 = input
            .iter()
            .map(|a| f64::from(a.re).powi(2) + f64::from(a.im).powi(2))
            .sum();
        if !norm.is_finite() || (norm - 1.).abs() > 1e-6 {
            return Err("Input state vector is not normalized.".into());
        }
        // A supplied vector can already entangle any pair of wires.
        for q in 1..n {
            components.join(0, q);
        }
        if !fits(n, max_bytes) {
            first_skipped_step = Some(0);
        }
    }
    let columns = &circuit.steps[..steps.min(circuit.steps.len())];
    let mut last_seen = vec![0; n];
    for (i, ops) in columns.iter().enumerate() {
        let step = i + 1;
        for (j, op) in ops.iter().enumerate() {
            let location = || format!("Step {step}, gate {}", j + 1);
            let Some((&first, others)) = op.qubits.split_first() else {
                return Err(format!("{}: missing wire", location()));
            };
            for &q in &op.qubits {
                let q = q as usize;
                if q >= n || last_seen[q] == step {
                    return Err(format!("{}: invalid or repeated wire q{q}", location()));
                }
                last_seen[q] = step;
            }
            check_gate(circuit, op).map_err(|e| format!("{}: {e}", location()))?;
            let mut root = components.root(first as usize);
            for &q in others {
                root = components.join(root, q as usize);
            }
            if !fits(components.width[root], max_bytes) {
                first_skipped_step.get_or_insert(step);
            }
        }
    }

    let mut wire_one = vec![None; n];
    let mut wires = vec![Vec::new(); n];
    let mut gates = vec![Vec::new(); n];
    for (q, slot) in wire_one.iter_mut().enumerate() {
        if last_seen[q] == 0 && circuit.initial_state.is_none() {
            *slot = Some(match circuit.initial_preps.get(q).copied().flatten() {
                None | Some(QubitPrep::Zero) => 0.,
                Some(QubitPrep::One) => 1.,
                Some(QubitPrep::Plus | QubitPrep::Minus) => 0.5,
            });
            continue;
        }
        let root = components.root(q);
        if fits(components.width[root], max_bytes) {
            wires[root].push(q);
        }
    }
    let available_block = block.filter(|block| {
        block
            .count_wires
            .iter()
            .chain(&block.work_wires)
            .all(|&q| wire_one[q].is_some() || !wires[components.root(q)].is_empty())
    });
    let mut joint = available_block.map(|block| {
        let mut joint = vec![1.; block.remainders.len()];
        for &q in block.count_wires.iter().chain(&block.work_wires) {
            if let Some(one) = wire_one[q] {
                // Untouched product wire: its prepared marginal is its entire distribution.
                accumulate_joint(&mut joint, block, &[q], &[(1. - one) as f32, one as f32]);
            }
        }
        joint
    });
    for op in columns.iter().flatten() {
        let root = components.root(op.qubits[0] as usize);
        if !wires[root].is_empty() {
            gates[root].push(op);
        }
    }
    for (wires, gates) in wires.iter().zip(gates).filter(|(w, _)| !w.is_empty()) {
        let mut local = Circuit::new(wires.len());
        if let Some(input) = &circuit.initial_state {
            local.initial_state = Some(input.clone());
        } else {
            local.initial_preps = wires
                .iter()
                .map(|&q| circuit.initial_preps.get(q).copied().flatten())
                .collect();
        }
        // Global ascending wire order preserves the engine's local endianness.
        // Distinct operations in a column commute, as verified during the scan.
        for op in gates {
            let mut op = op.clone();
            for q in &mut op.qubits {
                *q = wires
                    .binary_search(&(*q as usize))
                    .expect("component contains operand") as u32;
            }
            local.steps.push(vec![op]);
        }
        let result = local.run(&Default::default());
        if let Some(error) = result.diagnostics.first() {
            return Err(error.message.clone());
        }
        if let (Some(block), Some(joint)) = (available_block, &mut joint) {
            accumulate_joint(joint, block, wires, &result.final_probabilities);
        }
        let mut p1 = vec![0.; wires.len()];
        for (index, p) in result.final_probabilities.into_iter().enumerate() {
            let mut bits = index;
            while bits != 0 {
                p1[bits.trailing_zeros() as usize] += f64::from(p);
                bits &= bits - 1;
            }
        }
        for (&q, p) in wires.iter().zip(p1) {
            wire_one[q] = Some(p);
        }
    }
    Ok((
        WalkthroughReadout {
            wire_one,
            first_skipped_step,
        },
        joint,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::{Complex, DMatrix};

    fn gate(id: Gate, wires: &[u32]) -> Operation {
        Operation::new(id, wires.to_vec(), vec![])
    }

    #[test]
    fn tracks_skips_through_entangled_and_later_partners() {
        let mut circuit = Circuit::new(6);
        circuit.initial_preps[5] = Some(QubitPrep::Plus);
        circuit.steps = vec![
            vec![gate(Gate::H, &[2]), gate(Gate::X, &[4])],
            vec![gate(Gate::CX, &[2, 0])],
            vec![gate(Gate::CX, &[0, 1]), gate(Gate::H, &[4])],
            vec![gate(Gate::CZ, &[1, 3])],
        ];
        for step in 0..=4 {
            let trace = run(&circuit, step, 128, None).unwrap().0;
            let exact = circuit.run_prefix(step, &Default::default());
            let exact_p = exact.final_probabilities;
            for (q, value) in trace.wire_one.iter().enumerate() {
                let unknown = (step >= 3 && q < 3) || (step >= 4 && q == 3);
                assert_eq!(value.is_none(), unknown, "step {step}, q{q}");
                if let Some(p) = value {
                    let reference: f64 = exact_p
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| (i >> q) & 1 == 1)
                        .map(|(_, &p)| f64::from(p))
                        .sum();
                    assert!((p - reference).abs() < 1e-6, "step {step}, q{q}");
                }
            }
            assert_eq!(trace.first_skipped_step, (step >= 3).then_some(3));
        }
        assert!(run(&circuit, 4, 512, None)
            .unwrap()
            .0
            .wire_one
            .iter()
            .all(Option::is_some));
    }

    #[test]
    fn joint_events_use_simulated_correlations_and_only_depend_on_their_own_components() {
        let block = ModularBlock {
            elementary_step: None,
            count_wires: vec![0, 1],
            work_wires: vec![4, 6],
            control: 0,
            multiplier: 2,
            modulus: 3,
            incoming_remainders: vec![0, 2, 1, 0],
            // Deliberately request two outcomes with zero joint probability.
            remainders: vec![0, 1, 1, 0],
        };
        let mut circuit = Circuit::new(9);
        circuit.initial_preps[1] = Some(QubitPrep::Plus);
        circuit.steps = vec![
            vec![gate(Gate::H, &[0]), gate(Gate::CX, &[3, 5])],
            vec![gate(Gate::CX, &[0, 4]), gate(Gate::CX, &[5, 7])],
            vec![gate(Gate::CX, &[0, 2]), gate(Gate::CX, &[7, 8])],
        ];
        let (trace, joint) = run(&circuit, 3, 256, Some(&block)).unwrap();
        assert_eq!(trace.first_skipped_step, Some(3));
        assert_eq!(trace.wire_one[3], None);
        let joint = joint.unwrap();
        for (actual, expected) in joint.iter().zip([0.25, 0.25, 0., 0.]) {
            assert!((actual - expected).abs() < 1e-6);
        }
        circuit.steps.push(vec![gate(Gate::CZ, &[0, 3])]);
        let (trace, joint) = run(&circuit, 4, 256, Some(&block)).unwrap();
        assert!(joint.is_none());
        assert_eq!(trace.wire_one[1], Some(0.5));
    }

    #[test]
    fn every_lesson_multiplication_matches_full_joint_events_and_known_marginals() {
        use quantsim_core::circuits::{inspect_modular_block, load_template};
        for (name, count_width, work_width, blocks) in [
            ("period_finding_15", 4, 4, 2),
            ("period_finding_221", 6, 8, 6),
        ] {
            let circuit = load_template(name).unwrap();
            let bins = 1 << count_width;
            let witness_bit = 1 << (count_width + work_width);
            for column in 1..=blocks {
                let block = inspect_modular_block(&circuit, column).unwrap();
                let steps = column + 1;
                let full = circuit.run_prefix(steps, &Default::default());
                assert!(full.diagnostics.is_empty());
                let mut marginals = vec![0.; circuit.num_qubits];
                for (address, &p) in full.final_probabilities.iter().enumerate() {
                    for (q, marginal) in marginals.iter_mut().enumerate() {
                        if address & (1 << q) != 0 {
                            *marginal += f64::from(p);
                        }
                    }
                }
                for bytes in [1024, 16384, 524288] {
                    let (trace, joint) = run(&circuit, steps, bytes, Some(&block)).unwrap();
                    assert_eq!(joint.is_some(), bytes >= 32 << (work_width + column));
                    if let Some(events) = joint {
                        assert_eq!(events.len(), bins);
                        for (x, &p) in events.iter().enumerate() {
                            let address = x | (block.remainders[x] << count_width);
                            let expected = f64::from(full.final_probabilities[address])
                                + f64::from(full.final_probabilities[address | witness_bit]);
                            assert!((p - expected).abs() < 1e-6, "{name} t{steps} x={x}");
                        }
                    }
                    assert!(trace.wire_one[count_width + work_width].is_some());
                    for (q, p) in trace.wire_one.iter().enumerate() {
                        if let Some(p) = p {
                            assert!((p - marginals[q]).abs() < 1e-6, "{name} t{steps} q{q}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn validates_skipped_columns_and_honours_a_supplied_joint_input() {
        let mut circuit = Circuit::new(2);
        let t = std::f32::consts::FRAC_1_SQRT_2;
        circuit.initial_state = Some(vec![t.into(), 0f32.into(), 0f32.into(), t.into()]);
        circuit.initial_preps[0] = Some(QubitPrep::One);
        let known = run(&circuit, 0, 128, None).unwrap().0;
        assert!(known
            .wire_one
            .into_iter()
            .all(|x| (x.unwrap() - 0.5).abs() < 1e-6));
        let skipped = run(&circuit, 0, 64, None).unwrap().0;
        assert_eq!(skipped.first_skipped_step, Some(0));
        assert_eq!(skipped.wire_one, [None, None]);
        circuit.steps = vec![vec![gate(Gate::CX, &[0, 1]), gate(Gate::X, &[1])]];
        assert!(run(&circuit, 1, 0, None)
            .unwrap_err()
            .contains("repeated wire"));
        circuit.initial_state.as_mut().unwrap().pop();
        assert!(run(&circuit, 0, 0, None).unwrap_err().contains("dimension"));
    }

    #[test]
    fn unnormalised_maps_cannot_leave_a_false_known_probability() {
        let mut circuit = Circuit::new(2);
        circuit.initial_preps[1] = Some(QubitPrep::One);
        let mut bad = gate(Gate::Custom, &[0]);
        bad.matrix = Some(Box::new(GateMatrix::BigEndian(DMatrix::from_element(
            2,
            2,
            Complex::new(0., 0.),
        ))));
        circuit.steps = vec![vec![bad]];
        assert!(run(&circuit, 1, 0, None).unwrap_err().contains("unitary"));
    }
}
