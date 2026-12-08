//! A left rotation of four bits multiplies residues by two modulo 15.
//! Both encodings of zero (0000 and 1111) stay fixed.
use super::inspect::ModularBlock;
use crate::{
    circuit::{Circuit, QubitRole},
    types::{Gate, Operation},
};

fn swaps(factor: usize) -> Option<&'static [(usize, usize)]> {
    match factor {
        2 => Some(&[(0, 1), (0, 2), (0, 3)]),
        4 => Some(&[(0, 2), (1, 3)]),
        _ => None,
    }
}

impl ModularBlock {
    pub fn expansion_len(&self) -> Option<usize> {
        if self.elementary_step.is_some() || self.modulus != 15 || self.work_wires.len() != 4 {
            return None;
        }
        Some(3 * swaps(self.multiplier)?.len())
    }

    /// Native gates in execution order. No additional wires or measurements.
    pub fn expansion(&self) -> Option<Vec<Vec<Operation>>> {
        let mut columns = Vec::with_capacity(self.expansion_len()?);
        for &(a, b) in swaps(self.multiplier)? {
            let (a, b) = (self.work_wires[a] as u32, self.work_wires[b] as u32);
            let cx = Operation::new(Gate::CX, vec![a, b], vec![]);
            columns.push(vec![cx.clone()]);
            columns.push(vec![Operation::new(
                Gate::CCNOT,
                vec![self.control as u32, b, a],
                vec![],
            )]);
            columns.push(vec![cx]);
        }
        Some(columns)
    }
}

/// Verify the full rotation before describing even its first CNOT. Editing a
/// wire/gate invalidates the recognition, while names and section labels are irrelevant.
pub(super) struct Rotation {
    pub factor: usize,
    pub control: usize,
    pub work: Vec<usize>,
    pub len: usize,
}

impl Rotation {
    /// Rule out ordinary CX circuits with only local gate/role lookups.
    pub fn candidate(c: &Circuit, col: usize) -> bool {
        if !c.steps[col].iter().any(|op| {
            matches!(op.id, Gate::CCNOT | Gate::CX)
                && op
                    .qubits
                    .last()
                    .is_some_and(|&q| c.qubit_roles.get(q as usize) == Some(&Some(QubitRole::Data)))
        }) {
            return false;
        }
        c.steps[col.saturating_sub(1)..(col + 2).min(c.steps.len())].iter().flatten().any(|op| {
            op.id == Gate::CCNOT && matches!(op.qubits.as_slice(), &[ctrl,b,a]
                if c.qubit_roles.get(ctrl as usize) == Some(&Some(QubitRole::Ancilla))
                && [a,b].iter().all(|&q| c.qubit_roles.get(q as usize) == Some(&Some(QubitRole::Data))))
        })
    }

    pub fn at_start(c: &Circuit, start: usize, counts: &[usize]) -> Option<Self> {
        // The middle Toffoli identifies the count control and two work wires,
        // even when a separate operation also uses a spectator data register.
        let controlled_pair = |offset: usize| {
            c.steps.get(start + offset)?.iter().find_map(|op| {
                let &[ctrl, b, a] = op.qubits.as_slice() else {
                    return None;
                };
                (op.id == Gate::CCNOT
                    && counts.contains(&(ctrl as usize))
                    && [a, b]
                        .iter()
                        .all(|&q| c.qubit_roles.get(q as usize) == Some(&Some(QubitRole::Data))))
                .then_some((ctrl as usize, a as usize, b as usize))
            })
        };
        let (control, first_a, first_b) = controlled_pair(1)?;
        let (_, second_a, second_b) = controlled_pair(4)?;
        let (factor, work) = if first_a == second_a {
            let (_, _, third_b) = controlled_pair(7)?;
            (2, vec![first_a, first_b, second_b, third_b])
        } else {
            (4, vec![first_a, second_a, first_b, second_b])
        };
        // Wire order is also the significance order of the original permutation.
        if !work.windows(2).all(|p| p[0] < p[1]) {
            return None;
        }
        let pairs = swaps(factor)?;
        let len = 3 * pairs.len();
        let (triples, _) = c.steps.get(start..start + len)?.as_chunks::<3>();
        for (ops, &(i, j)) in triples.iter().zip(pairs) {
            let (a, b) = (work[i] as u32, work[j] as u32);
            for (column, gate, wires) in [
                (&ops[0], Gate::CX, &[a, b][..]),
                (&ops[1], Gate::CCNOT, &[control as u32, b, a][..]),
                (&ops[2], Gate::CX, &[a, b][..]),
            ] {
                let mut touched = column.iter().filter(|op| {
                    op.qubits
                        .iter()
                        .any(|&q| work.contains(&(q as usize)) || counts.contains(&(q as usize)))
                });
                let op = touched.next()?;
                if touched.next().is_some()
                    || op.id != gate
                    || op.qubits.as_slice() != wires
                    || op.matrix.is_some()
                    || !op.params.is_empty()
                {
                    return None;
                }
            }
        }
        Some(Self {
            factor,
            control,
            work,
            len,
        })
    }

    /// Each row tracks the actual XOR at this microstep, including temporary
    /// values on the control-off branch between the two cancelling CNOTs.
    pub fn update(&self, offset: usize, counts: &[usize], values: &mut [usize]) {
        let (a, b) = swaps(self.factor).unwrap()[offset / 3];
        let count_bit = counts.binary_search(&self.control).unwrap();
        for (x, y) in values.iter_mut().enumerate() {
            if offset % 3 == 1 {
                if x & (1 << count_bit) != 0 {
                    *y ^= ((*y >> b) & 1) << a;
                }
            } else {
                *y ^= ((*y >> a) & 1) << b;
            }
        }
    }
}
