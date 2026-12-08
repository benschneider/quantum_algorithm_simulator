use super::{CheckBasis, CheckRegion, Circuit, Gate, Operation, QubitPrep, QubitRole};

type Event<'a> = (usize, &'a Operation);

/// A known local Pauli that commutes through this gate on the given wire.
/// An explicit matrix overrides the gate ID, so it provides no such guarantee.
fn preserved_basis(op: &Operation, wire: u32) -> Option<CheckBasis> {
    use CheckBasis::{X, Y, Z};
    if op.matrix.is_some() || !op.params.is_empty() {
        return None;
    }
    match (&op.id, op.qubits.as_slice()) {
        (Gate::X, [_]) => Some(X),
        (Gate::Y, [_]) => Some(Y),
        (Gate::Z, [_]) | (Gate::CZ, [_, _]) | (Gate::CCZ, [_, _, _]) => Some(Z),
        (Gate::CX, [_, target]) | (Gate::CCNOT, [_, _, target]) if wire == *target => Some(X),
        (Gate::CY, [_, target]) if wire == *target => Some(Y),
        (Gate::CX | Gate::CY, [_, _]) | (Gate::CCNOT, [_, _, _]) => Some(Z),
        _ => None,
    }
}

fn hadamard(op: &Operation, wire: u32) -> bool {
    op.id == Gate::H
        && op.qubits.as_slice() == [wire]
        && op.matrix.is_none()
        && op.params.is_empty()
}

fn extraction(
    ancilla: u32,
    events: &[Event<'_>],
    roles: &[Option<QubitRole>],
) -> Option<CheckRegion> {
    let &(start, first) = events.first()?;
    let wrapped = hadamard(first, ancilla);
    let mut basis = None;
    let mut wires = Vec::new();
    let mut end = start;
    let mut events = events[usize::from(wrapped)..].iter().copied().peekable();
    while let Some(&(step, op)) = events.peek() {
        if op.matrix.is_some() || !op.params.is_empty() {
            break;
        }
        let (axis, wire) = match (wrapped, &op.id, op.qubits.as_slice()) {
            (false, Gate::CX, [data, a]) if *a == ancilla => (CheckBasis::Z, *data),
            (true, Gate::CX, [a, data]) if *a == ancilla => (CheckBasis::X, *data),
            (true, Gate::CY, [a, data]) if *a == ancilla => (CheckBasis::Y, *data),
            (true, Gate::CZ, [a, data]) if *a == ancilla => (CheckBasis::Z, *data),
            (true, Gate::CZ, [data, a]) if *a == ancilla => (CheckBasis::Z, *data),
            _ => break,
        };
        if basis.is_some_and(|prior| prior != axis) || roles[wire as usize] != Some(QubitRole::Data)
        {
            return None;
        }
        basis = Some(axis);
        wires.push(wire as usize);
        end = step;
        events.next();
    }
    if wrapped {
        let (step, closing) = events.next()?;
        if !hadamard(closing, ancilla) {
            return None;
        }
        end = step;
    } else if events
        .next()
        .is_some_and(|(_, op)| preserved_basis(op, ancilla) != Some(CheckBasis::Z))
    {
        // An unbracketed Z accumulator has no closing gate. Require its first
        // later use to preserve the recorded bit, or the wire to remain idle.
        return None;
    }
    wires.sort_unstable();
    if wires.len() < 2 || wires.windows(2).any(|pair| pair[0] == pair[1]) {
        return None;
    }
    Some(CheckRegion {
        basis: basis?,
        wires,
        start,
        end,
    })
}

impl Circuit {
    /// Find same-basis parity extractions into fresh, zero-initialized ancillas.
    /// Uses explicit data/ancilla roles and bare gates. A region describes
    /// what the circuit records, independently of whether its parity is +1.
    /// Authored annotations are separate and the circuit is never modified.
    pub fn infer_check_regions(&self) -> Vec<CheckRegion> {
        let roles = &self.qubit_roles;
        if self.initial_state.is_some()
            || roles.len() != self.num_qubits
            || !roles.contains(&Some(QubitRole::Ancilla))
            || !roles.contains(&Some(QubitRole::Data))
        {
            return Vec::new();
        }
        let mut events = vec![Vec::new(); self.num_qubits];
        let mut last_use = vec![0; self.num_qubits];
        for (index, ops) in self.steps.iter().enumerate() {
            let step = index + 1;
            for op in ops {
                for &wire in &op.qubits {
                    let wire = wire as usize;
                    if wire >= self.num_qubits || last_use[wire] == step {
                        // The editor can briefly contain an invalid gate or column.
                        return Vec::new();
                    }
                    last_use[wire] = step;
                    if roles[wire] == Some(QubitRole::Ancilla) {
                        events[wire].push((step, op));
                    }
                }
            }
        }
        let mut candidates: Vec<_> = events
            .into_iter()
            .enumerate()
            .filter_map(|(wire, events)| {
                if !matches!(
                    self.initial_preps.get(wire).copied().flatten(),
                    None | Some(QubitPrep::Zero)
                ) {
                    return None;
                }
                extraction(wire as u32, &events, roles)
            })
            .collect();
        if candidates.is_empty() {
            return candidates;
        }
        candidates.sort_by_key(|r| r.end);
        let mut candidates = candidates.into_iter().peekable();
        let mut regions = Vec::new();
        let mut last_change = vec![[0; 3]; self.num_qubits];
        // As each extraction closes, all its data observables must have
        // commuted through every intervening gate. Shared checks thus cost a
        // single extra scan, even when many ancillas use the same data wires.
        let axes = [CheckBasis::X, CheckBasis::Y, CheckBasis::Z];
        for (index, ops) in self.steps.iter().enumerate() {
            if candidates.peek().is_none() {
                break;
            }
            let step = index + 1;
            for op in ops {
                for &wire in &op.qubits {
                    if roles[wire as usize] != Some(QubitRole::Data) {
                        continue;
                    }
                    let preserved = preserved_basis(op, wire);
                    for axis in axes {
                        if Some(axis) != preserved {
                            last_change[wire as usize][axis as usize] = step;
                        }
                    }
                }
            }
            while let Some(region) = candidates.next_if(|r| r.end == step) {
                if region
                    .wires
                    .iter()
                    .all(|&w| last_change[w][region.basis as usize] < region.start)
                {
                    regions.push(region);
                }
            }
        }
        regions
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuits::load_template;
    use crate::types::GateMatrix;
    use nalgebra::DMatrix;

    fn gate(id: Gate, wires: &[u32]) -> Operation {
        Operation::new(id, wires.to_vec(), vec![])
    }

    fn parity(id: Gate) -> Circuit {
        let mut circuit = Circuit::new(3);
        circuit.qubit_roles = vec![
            Some(QubitRole::Data),
            Some(QubitRole::Data),
            Some(QubitRole::Ancilla),
        ];
        circuit.steps = vec![
            vec![gate(Gate::H, &[2])],
            vec![gate(id.clone(), &[2, 0])],
            vec![gate(id, &[2, 1])],
            vec![gate(Gate::H, &[2])],
        ];
        circuit
    }

    #[test]
    fn gate_patterns_recognize_overlapping_real_checks_without_sections_or_layout() {
        use CheckBasis::{X, Z};
        for (name, expected) in [
            (
                "error_correction_steane",
                vec![
                    (Z, 9, 12, vec![0, 2, 4, 6]),
                    (Z, 9, 12, vec![1, 2, 5, 6]),
                    (Z, 9, 12, vec![3, 4, 5, 6]),
                    (X, 13, 18, vec![0, 2, 4, 6]),
                    (X, 13, 18, vec![1, 2, 5, 6]),
                    (X, 13, 18, vec![3, 4, 5, 6]),
                ],
            ),
            (
                "error_correction_bit_flip",
                vec![(Z, 6, 7, vec![0, 1]), (Z, 6, 7, vec![1, 2])],
            ),
            (
                "error_correction_phase_flip",
                vec![(X, 7, 10, vec![0, 1]), (X, 7, 10, vec![1, 2])],
            ),
            ("plaquette_z_check", vec![(Z, 2, 5, vec![0, 1, 2, 3])]),
            (
                "error_correction_lattice_surgery",
                vec![
                    (Z, 4, 5, vec![1, 4]),
                    (Z, 4, 5, vec![3, 6]),
                    (X, 6, 11, vec![1, 3, 4, 6]),
                    (X, 14, 17, vec![1, 3]),
                    (X, 14, 17, vec![4, 6]),
                ],
            ),
        ] {
            let mut circuit = load_template(name).unwrap();
            circuit.sections.clear();
            circuit.layout = None;
            for op in circuit.steps.iter_mut().flatten() {
                op.name = None;
            }
            let actual: Vec<_> = circuit
                .infer_check_regions()
                .into_iter()
                .map(|r| (r.basis, r.start, r.end, r.wires))
                .collect();
            assert_eq!(actual, expected, "{name}");
        }
    }

    #[test]
    fn controlled_paulis_report_the_measured_axis_including_y() {
        for (id, basis) in [
            (Gate::CX, CheckBasis::X),
            (Gate::CY, CheckBasis::Y),
            (Gate::CZ, CheckBasis::Z),
        ] {
            let mut circuit = parity(id);
            if basis == CheckBasis::Z {
                circuit.steps[1][0].qubits.reverse();
            }
            assert_eq!(
                circuit.infer_check_regions(),
                [CheckRegion {
                    basis,
                    wires: vec![0, 1],
                    start: 1,
                    end: 4
                }]
            );
        }
    }

    #[test]
    fn yy_extraction_records_the_eigenvalue_and_preserves_the_data_state() {
        use nalgebra::Complex;
        for negative in [false, true] {
            let mut circuit = parity(Gate::CY);
            circuit.initial_preps[0] = Some(if negative {
                QubitPrep::Minus
            } else {
                QubitPrep::Plus
            });
            circuit.initial_preps[1] = Some(QubitPrep::Plus);
            // S|+> and S|-> are the +1 and -1 eigenstates of Y.
            circuit
                .steps
                .insert(0, vec![gate(Gate::SqrtZ, &[0]), gate(Gate::SqrtZ, &[1])]);
            let regions = circuit.infer_check_regions();
            assert_eq!(
                regions,
                [CheckRegion {
                    basis: CheckBasis::Y,
                    wires: vec![0, 1],
                    start: 2,
                    end: 5,
                }]
            );
            let state = circuit.run(&Default::default()).final_state_vector.unwrap();
            let branch = usize::from(negative) << 2;
            let phase = state[branch] / state[branch].norm();
            for (i, actual) in state.iter().enumerate() {
                let expected = if i & 4 == branch {
                    let sign = if negative && i & 1 != 0 { -0.5 } else { 0.5 };
                    phase * sign * Complex::<f32>::i().powu((i & 3).count_ones())
                } else {
                    Complex::default()
                };
                assert!(
                    (*actual - expected).norm() < 1e-6,
                    "{negative} at {i}: {actual} vs {expected}"
                );
            }
        }
    }

    #[test]
    fn near_misses_and_unknown_inputs_are_not_checks() {
        let reject = |edit: fn(&mut Circuit)| {
            let mut circuit = parity(Gate::CY);
            edit(&mut circuit);
            assert!(circuit.infer_check_regions().is_empty());
        };
        reject(|c| c.qubit_roles.fill(None));
        reject(|c| c.qubit_roles[0] = None);
        reject(|c| c.initial_preps[2] = Some(QubitPrep::Plus));
        reject(|c| c.initial_state = Some(vec![Default::default(); 8]));
        reject(|c| c.steps[3].clear());
        reject(|c| c.steps[2][0].id = Gate::CX);
        reject(|c| c.steps[2][0].qubits[1] = 0);
        reject(|c| {
            c.steps[2][0].matrix = Some(Box::new(GateMatrix::BigEndian(DMatrix::identity(4, 4))))
        });
        reject(|c| c.steps[2][0] = gate(Gate::CCNOT, &[2, 0, 1]));
        reject(|c| c.steps[2].push(gate(Gate::H, &[1])));
        reject(|c| c.steps[2].push(gate(Gate::Z, &[0])));
        reject(|c| c.steps[2][0].qubits[1] = 3);
        reject(|c| c.steps.insert(0, vec![gate(Gate::X, &[2])]));
        reject(|c| c.steps[1].clear());
    }
}
