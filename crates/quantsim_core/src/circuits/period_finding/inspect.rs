//! Arithmetic explanations for the gates that are actually present in a lesson.
use super::rotation::Rotation;
use crate::{
    circuit::{Circuit, QubitRole},
    types::{Gate, GateMatrix, Operation, QubitPrep},
};
use std::collections::BTreeMap;

/// Classical basis map through the selected multiplication, independent of any readout.
#[derive(Debug, PartialEq, Eq)]
pub struct ModularBlock {
    /// One-based gate number and total gates within a verified native expansion.
    pub elementary_step: Option<(usize, usize)>,
    pub control: usize,
    pub multiplier: usize,
    pub modulus: usize,
    /// Wires in least-significant-bit order.
    pub count_wires: Vec<usize>,
    pub work_wires: Vec<usize>,
    /// Work register value for each count immediately before the selected gate.
    pub incoming_remainders: Vec<usize>,
    /// Work register value for every counting-register address after this column.
    pub remainders: Vec<usize>,
}

impl ModularBlock {
    pub fn groups(&self) -> BTreeMap<usize, Vec<usize>> {
        let mut groups = BTreeMap::new();
        for (count, &remainder) in self.remainders.iter().enumerate() {
            groups.entry(remainder).or_insert_with(Vec::new).push(count);
        }
        groups
    }
}

/// Identify an exact controlled multiplication from its sparse permutation. The
/// dense engine gathers local bits in ascending wire order, control bit first here.
/// For a nonidentity multiplier the last valid residue, N−1, must move.
fn multiplication(op: &Operation) -> Option<(usize, usize)> {
    if op.id != Gate::Custom || !op.params.is_empty() {
        return None;
    }
    let GateMatrix::LittleEndian(matrix) = op.matrix.as_deref()? else {
        return None;
    };
    let dim = 1usize.checked_shl(u32::try_from(op.qubits.len()).ok()?)?;
    if dim < 4
        || matrix.nrows() != dim
        || matrix.ncols() != dim
        || matrix.nnz() != dim
        || !matrix.row_offsets().iter().copied().eq(0..=dim)
    {
        return None;
    }
    if matrix.values().iter().any(|v| v.re != 1. || v.im != 0.) {
        return None;
    }
    let inputs = matrix.col_indices();
    let last_moved = inputs
        .iter()
        .enumerate()
        .rfind(|&(out, &input)| out != input)?
        .0;
    let modulus = (last_moved >> 1) + 1;
    // Input 3 encodes the active control and residue 1, so its output reveals the factor.
    let multiplier = inputs.iter().position(|&input| input == 3)? >> 1;
    if !(2..modulus).contains(&multiplier) {
        return None;
    }
    inputs
        .iter()
        .enumerate()
        .all(|(out, &input)| {
            let y = input >> 1;
            let expected = if input & 1 != 0 && y < modulus {
                let result = (y as u128 * multiplier as u128) % modulus as u128;
                (result as usize) << 1 | 1
            } else {
                input
            };
            out == expected
        })
        .then_some((multiplier, modulus))
}

/// Inspect a zero-based multiplication column in a period-finding lesson.
/// Derive the arithmetic from its gates so imports, renames and supported edits
/// use the same path. Unrecognized inputs or register operations have no lesson map.
pub fn inspect_modular_block(circuit: &Circuit, column: usize) -> Option<ModularBlock> {
    let ops = circuit.steps.get(column)?;
    if column == 0 || circuit.initial_state.is_some() {
        return None;
    }
    let mut custom = ops.iter().filter(|op| op.id == Gate::Custom);
    let selected = custom.next();
    if selected.is_none() && !Rotation::candidate(circuit, column) {
        return None;
    }
    let count_wires: Vec<_> = circuit
        .qubit_roles
        .iter()
        .enumerate()
        .filter_map(|(q, role)| (*role == Some(QubitRole::Ancilla)).then_some(q))
        .take(9)
        .collect();
    // As in the editor's register histogram, keep the enumerated table to 256 addresses.
    if !(1..=8).contains(&count_wires.len()) {
        return None;
    }
    let (control, work_wires, multiplier, modulus, elementary_step) = if let Some(op) = selected {
        let (&control, work) = op.qubits.split_first()?;
        if custom.next().is_some()
            || !count_wires.contains(&(control as usize))
            || !op.qubits.windows(2).all(|pair| pair[0] < pair[1])
            || work
                .iter()
                .any(|&q| circuit.qubit_roles.get(q as usize) != Some(&Some(QubitRole::Data)))
        {
            return None;
        }
        let (factor, modulus) = multiplication(op)?;
        (
            control as usize,
            work.iter().map(|&w| w as usize).collect(),
            factor,
            modulus,
            None,
        )
    } else {
        let (start, rotation) = (column.saturating_sub(8).max(1)..=column).find_map(|s| {
            let r = Rotation::at_start(circuit, s, &count_wires)?;
            (column < s + r.len).then_some((s, r))
        })?;
        (
            rotation.control,
            rotation.work,
            rotation.factor,
            15,
            Some((column - start + 1, rotation.len)),
        )
    };
    let prep = |q| {
        circuit
            .initial_preps
            .get(q)
            .copied()
            .flatten()
            .unwrap_or(QubitPrep::Zero)
    };
    let mut seed = 0;
    for (bit, &q) in work_wires.iter().enumerate() {
        match prep(q) {
            QubitPrep::One => seed |= 1 << bit,
            QubitPrep::Zero => {}
            _ => return None,
        }
    }
    let mut count_prepared = vec![false; count_wires.len()];
    let mut work_toggled = 0usize;
    for op in &circuit.steps[0] {
        for &wire in &op.qubits {
            let q = wire as usize;
            if let Ok(bit) = count_wires.binary_search(&q) {
                if std::mem::replace(&mut count_prepared[bit], true)
                    || op.id != Gate::H
                    || op.qubits.len() != 1
                    || op.matrix.is_some()
                    || !op.params.is_empty()
                    || !matches!(prep(q), QubitPrep::Zero | QubitPrep::One)
                {
                    return None;
                }
            }
            if let Ok(bit) = work_wires.binary_search(&q) {
                let mask = 1 << bit;
                if work_toggled & mask != 0
                    || op.id != Gate::X
                    || op.qubits.len() != 1
                    || op.matrix.is_some()
                    || !op.params.is_empty()
                {
                    return None;
                }
                work_toggled |= mask;
            }
        }
    }
    if !count_prepared.iter().all(|&yes| yes) {
        return None;
    }
    let mut remainders = vec![seed ^ work_toggled; 1 << count_wires.len()];
    let mut incoming_remainders = Vec::new();
    let mut step = 1;
    while step <= column {
        let mut touched = circuit.steps[step].iter().filter(|op| {
            op.qubits
                .iter()
                .any(|&q| count_wires.contains(&(q as usize)) || work_wires.contains(&(q as usize)))
        });
        let Some(op) = touched.next() else {
            step += 1;
            continue;
        };
        if touched.next().is_some() {
            return None;
        }
        if op.id == Gate::Custom {
            let (&c, targets) = op.qubits.split_first()?;
            let bit = count_wires.binary_search(&(c as usize)).ok()?;
            if !targets
                .iter()
                .map(|&w| w as usize)
                .eq(work_wires.iter().copied())
                || !op.qubits.is_sorted()
            {
                return None;
            }
            let (factor, n) = multiplication(op)?;
            if n != modulus {
                return None;
            }
            if step == column {
                incoming_remainders.clone_from(&remainders);
            }
            for (x, y) in remainders.iter_mut().enumerate() {
                if x & (1 << bit) != 0 && *y < n {
                    *y = ((*y as u128 * factor as u128) % n as u128) as usize;
                }
            }
            step += 1;
        } else {
            let r = Rotation::at_start(circuit, step, &count_wires)?;
            if modulus != 15 || r.work != work_wires {
                return None;
            }
            for offset in 0..r.len.min(column - step + 1) {
                if step + offset == column {
                    incoming_remainders.clone_from(&remainders);
                }
                r.update(offset, &count_wires, &mut remainders);
            }
            step += r.len;
        }
    }
    Some(ModularBlock {
        elementary_step,
        control,
        multiplier,
        modulus,
        count_wires,
        work_wires,
        incoming_remainders,
        remainders,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{circuit::CircuitData, circuits::load_template};

    fn compare_with_evolution(circuit: &Circuit, column: usize, block: &ModularBlock) {
        let run = circuit.run_readout_prefix(column + 1);
        assert!(run.diagnostics.is_empty(), "{:?}", run.diagnostics);
        let state = run.final_state_vector.unwrap();
        let register = |addr: usize, wires: &[usize]| {
            wires
                .iter()
                .enumerate()
                .fold(0, |v, (bit, q)| v | (((addr >> q) & 1) << bit))
        };
        let mut per_count = vec![0.; block.remainders.len()];
        for (address, amplitude) in state.iter().enumerate() {
            let count = register(address, &block.count_wires);
            let work = register(address, &block.work_wires);
            if work == block.remainders[count] {
                per_count[count] += amplitude.norm_sqr();
            } else {
                assert_eq!(amplitude.norm_sqr(), 0., "count {count}, work {work}");
            }
        }
        assert!(per_count
            .iter()
            .all(|p| (p - 1. / per_count.len() as f32).abs() < 1e-6));
    }

    #[test]
    fn every_modular_prefix_matches_register_probabilities_and_arithmetic() {
        for (name, modulus, bits, powers, period) in [
            ("period_finding_15", 15usize, 4, 2, 4),
            ("period_finding_221", 221usize, 6, 6, 24),
        ] {
            let circuit = load_template(name).unwrap();
            let mut previous = vec![1; 1 << bits];
            assert!(inspect_modular_block(&circuit, 0).is_none());
            for column in 1..=powers {
                let block = inspect_modular_block(&circuit, column).unwrap();
                assert_eq!(block.modulus, modulus);
                assert_eq!(block.control, column - 1);
                assert_eq!(block.incoming_remainders, previous);
                for (count, &y) in block.remainders.iter().enumerate() {
                    let exponent = count % (1 << column);
                    assert_eq!(y, (0..exponent).fold(1, |v, _| v * 2 % modulus));
                }
                compare_with_evolution(&circuit, column, &block);
                if column == powers {
                    let groups = block.groups();
                    assert_eq!(groups.len(), period);
                    assert_eq!(
                        groups[&1],
                        (0..1 << bits).step_by(period).collect::<Vec<_>>()
                    );
                }
                previous = block.remainders;
            }
            assert!(inspect_modular_block(&circuit, powers + 1).is_none());
        }
    }

    #[test]
    fn imports_and_edited_inputs_use_the_actual_prefix() {
        let mut circuit = load_template("period_finding_15").unwrap();
        circuit.sections.clear();
        circuit.steps[1].clear(); // Only the second controlled power remains.
        circuit.steps[2][0].name = Some("renamed".into());
        circuit.initial_preps[4] = Some(QubitPrep::One); // initial X resets this low bit
        circuit.initial_preps[5] = Some(QubitPrep::One);
        let json = serde_json::to_string(&CircuitData::from(circuit)).unwrap();
        let mut restored = Circuit::new(1);
        restored
            .update_from_data(serde_json::from_str(&json).unwrap())
            .unwrap();
        let block = inspect_modular_block(&restored, 2).unwrap();
        assert_eq!(block.incoming_remainders, vec![2; 16]);
        assert_eq!(block.groups()[&8], [2, 3, 6, 7, 10, 11, 14, 15]);
        compare_with_evolution(&restored, 2, &block);
    }

    #[test]
    fn a_gate_name_cannot_override_changed_matrices_wires_or_preparations() {
        let fresh = || load_template("period_finding_15").unwrap();
        let mut c = fresh();
        let GateMatrix::LittleEndian(m) = c.steps[1][0].matrix.as_deref_mut().unwrap() else {
            unreachable!()
        };
        m.values_mut()[0].re = -1.;
        assert!(inspect_modular_block(&c, 2).is_none());
        let mut c = fresh();
        c.steps[0][0].matrix = c.steps[1][0].matrix.clone();
        assert!(inspect_modular_block(&c, 1).is_none());
        let mut c = fresh();
        c.initial_preps[1] = Some(QubitPrep::Plus);
        assert!(inspect_modular_block(&c, 1).is_none());
        let mut c = fresh();
        c.initial_state = Some(vec![nalgebra::Complex::new(1., 0.); 512]);
        assert!(inspect_modular_block(&c, 1).is_none());
        let mut c = fresh();
        c.steps[1][0].qubits[1] = 8;
        assert!(inspect_modular_block(&c, 2).is_none());
        let mut c = fresh();
        c.steps[1][0].qubits[0] = 2;
        let block = inspect_modular_block(&c, 2).unwrap();
        assert_eq!(block.remainders[1], 1);
        assert_eq!(block.remainders[4], 2);
        compare_with_evolution(&c, 2, &block);
    }

    #[test]
    fn expansion_is_the_same_permutation_on_all_basis_inputs() {
        let c = load_template("period_finding_15").unwrap();
        for col in 1..=2 {
            let block = inspect_modular_block(&c, col).unwrap();
            let mut expanded = Circuit::new(c.num_qubits);
            expanded.steps = block.expansion().unwrap();
            let mut packed = Circuit::new(c.num_qubits);
            packed.steps = vec![c.steps[col].clone()];
            for input in 0..32usize {
                for circuit in [&mut expanded, &mut packed] {
                    circuit.initial_preps[block.control] = Some(if input & 1 != 0 {
                        QubitPrep::One
                    } else {
                        QubitPrep::Zero
                    });
                    for (i, &q) in block.work_wires.iter().enumerate() {
                        circuit.initial_preps[q] = Some(if input >> (i + 1) & 1 != 0 {
                            QubitPrep::One
                        } else {
                            QubitPrep::Zero
                        });
                    }
                }
                let a = expanded
                    .run_readout_prefix(expanded.steps.len())
                    .final_state_vector
                    .unwrap();
                let b = packed.run_readout_prefix(1).final_state_vector.unwrap();
                assert_eq!(a, b, "factor {}, local input {input}", block.multiplier);
            }
        }
    }

    #[test]
    fn both_expansions_round_trip_and_every_microstep_tracks_simulation() {
        let mut c = load_template("period_finding_15").unwrap();
        let reference = c
            .run_readout_prefix(c.steps.len())
            .final_state_vector
            .unwrap();
        for (col, len) in [(1, 9), (10, 6)] {
            let b = inspect_modular_block(&c, col).unwrap();
            assert_eq!(b.expansion_len(), Some(len));
            c.steps.splice(col..=col, b.expansion().unwrap());
            for i in 0..len {
                let b = inspect_modular_block(&c, col + i).unwrap();
                assert_eq!(b.elementary_step, Some((i + 1, len)));
                assert_eq!(b.expansion_len(), None);
                compare_with_evolution(&c, col + i, &b);
            }
        }
        let json = serde_json::to_string(&CircuitData::from(c)).unwrap();
        let mut restored = Circuit::new(1);
        restored
            .update_from_data(serde_json::from_str(&json).unwrap())
            .unwrap();
        let last = inspect_modular_block(&restored, 15).unwrap();
        assert_eq!(last.groups()[&1], [0, 4, 8, 12]);
        let evolved = restored
            .run_readout_prefix(restored.steps.len())
            .final_state_vector
            .unwrap();
        for (a, b) in evolved.iter().zip(reference) {
            assert!((*a - b).norm() < 1e-6);
        }
        // A break at the end invalidates the advertised decomposition even at its first column.
        restored.steps[9][0].qubits.swap(0, 1);
        assert!(inspect_modular_block(&restored, 1).is_none());
        assert!(inspect_modular_block(&restored, 15).is_none());
    }
}
