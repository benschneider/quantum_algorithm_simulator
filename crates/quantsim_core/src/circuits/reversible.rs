//! Small reversible truth tables. The first wire holds the least significant bit.
use crate::types::{Gate, GateMatrix, Operation};
use nalgebra::Complex;
use nalgebra_sparse::CsrMatrix;
use std::collections::{hash_map::Entry, HashMap};

pub const BLOCK_NAME: &str = "Reversible function";
const IDENTITY: Permutation = [0, 1, 2, 3, 4, 5, 6, 7];
type Permutation = [u8; 8];

/// A permutation of all basis values of one, two or three wires.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReversibleTable {
    outputs: Vec<usize>,
}

impl ReversibleTable {
    /// Entry x is the basis value that replaces x. Every output must occur once.
    pub fn new(outputs: Vec<usize>) -> Result<Self, String> {
        let n = outputs.len();
        if !matches!(n, 2 | 4 | 8) {
            return Err("Use 2, 4 or 8 rows for 1, 2 or 3 wires.".into());
        }
        let mut seen = [false; 8];
        for &y in &outputs {
            if y >= n {
                return Err(format!("Output {y} is outside the range 0–{}.", n - 1));
            }
            if std::mem::replace(&mut seen[y], true) {
                return Err(format!(
                    "Output {y} appears more than once. Each output must occur once."
                ));
            }
        }
        Ok(Self { outputs })
    }

    pub fn outputs(&self) -> &[usize] {
        &self.outputs
    }

    fn check_wires(&self, wires: &[u32]) -> Result<(), String> {
        if wires.len() != self.outputs.len().ilog2() as usize
            || !wires.windows(2).all(|pair| pair[0] < pair[1])
        {
            return Err("Choose one distinct wire per bit in ascending order.".into());
        }
        Ok(())
    }

    /// Build the sparse matrix with one unit coefficient at (output, input).
    pub fn operation(&self, wires: &[u32]) -> Result<Operation, String> {
        self.check_wires(wires)?;
        let n = self.outputs.len();
        let mut inputs = vec![0; n];
        for (x, &y) in self.outputs.iter().enumerate() {
            inputs[y] = x;
        }
        let matrix = CsrMatrix::try_from_csr_data(
            n,
            n,
            (0..=n).collect(),
            inputs,
            vec![Complex::new(1., 0.); n],
        )
        .expect("a validated permutation has one entry per row and column");
        let mut op = Operation::new(Gate::Custom, wires.to_vec(), vec![]);
        op.name = Some(BLOCK_NAME.into());
        op.matrix = Some(Box::new(GateMatrix::LittleEndian(matrix)));
        Ok(op)
    }

    /// Recover the table from an authored block. The name identifies a candidate;
    /// the gate's actual dimensions, permutation and phases determine eligibility.
    pub fn from_operation(op: &Operation) -> Option<Self> {
        if op.id != Gate::Custom
            || op.name.as_deref() != Some(BLOCK_NAME)
            || !op.params.is_empty()
            || !(1..=3).contains(&op.qubits.len())
        {
            return None;
        }
        let GateMatrix::LittleEndian(m) = op.matrix.as_deref()? else {
            return None;
        };
        let n = 1 << op.qubits.len();
        if m.nrows() != n || m.ncols() != n || !m.row_offsets().iter().copied().eq(0..=n) {
            return None;
        }
        let mut outputs = vec![n; n];
        for (y, x, value) in m.triplet_iter() {
            if *value != Complex::new(1., 0.) {
                return None;
            }
            outputs[x] = y;
        }
        let table = Self::new(outputs).ok()?;
        table.check_wires(&op.qubits).ok()?;
        Some(table)
    }

    /// Shortest sequential circuit over X, CNOT and Toffoli with no extra wires.
    /// Identity occupies one empty timestep, preserving a place to step through.
    pub fn expand(&self, wires: &[u32]) -> Result<Vec<Vec<Operation>>, String> {
        self.check_wires(wires)?;
        let mut target = IDENTITY;
        for (i, &y) in self.outputs.iter().enumerate() {
            target[i] = y as u8;
        }
        if target == IDENTITY {
            return Ok(vec![vec![]]);
        }
        let gates = native_gates(wires);
        let mut forward = Search::from(IDENTITY);
        let mut backward = Search::from(target);
        loop {
            let meet = if forward.frontier.len() <= backward.frontier.len() {
                forward.advance(&gates, &backward)
            } else {
                backward.advance(&gates, &forward)
            };
            if let Some(meet) = meet {
                // Every native gate is its own inverse.
                let mut path = forward.backtrack(meet, &gates);
                path.reverse();
                path.extend(backward.backtrack(meet, &gates));
                return Ok(path.into_iter().map(|g| vec![gates[g].0.clone()]).collect());
            }
        }
    }
}

/// Precompute the action of each positive-control gate on local basis values.
fn native_gates(wires: &[u32]) -> Vec<(Operation, Permutation)> {
    let size = 1 << wires.len();
    let mut gates = Vec::new();
    for target in 0..wires.len() {
        for controls in 0usize..size {
            if controls & (1 << target) != 0 {
                continue;
            }
            let mut operands: Vec<_> = wires
                .iter()
                .enumerate()
                .filter_map(|(i, &q)| (controls & (1 << i) != 0).then_some(q))
                .collect();
            let gate = [Gate::X, Gate::CX, Gate::CCNOT][operands.len()].clone();
            operands.push(wires[target]);
            let mut map = IDENTITY;
            for (x, y) in map[..size].iter_mut().enumerate() {
                if x & controls == controls {
                    *y ^= 1 << target;
                }
            }
            gates.push((Operation::new(gate, operands, vec![]), map));
        }
    }
    gates
}

/// Bidirectional breadth-first search over at most 8! permutations. Each visited
/// state stores only its last gate; applying that gate recovers its predecessor.
struct Search {
    frontier: Vec<Permutation>,
    via: HashMap<Permutation, Option<usize>>,
}

impl Search {
    fn from(root: Permutation) -> Self {
        Self {
            frontier: vec![root],
            via: HashMap::from([(root, None)]),
        }
    }

    fn advance(&mut self, gates: &[(Operation, Permutation)], other: &Self) -> Option<Permutation> {
        for state in std::mem::take(&mut self.frontier) {
            for (index, (_, map)) in gates.iter().enumerate() {
                let next = state.map(|y| map[y as usize]);
                if let Entry::Vacant(e) = self.via.entry(next) {
                    e.insert(Some(index));
                    if other.via.contains_key(&next) {
                        return Some(next);
                    }
                    self.frontier.push(next);
                }
            }
        }
        None
    }

    fn backtrack(&self, mut state: Permutation, gates: &[(Operation, Permutation)]) -> Vec<usize> {
        let mut path = Vec::new();
        while let Some(index) = self.via[&state] {
            path.push(index);
            state = state.map(|y| gates[index].1[y as usize]);
        }
        path
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::{Circuit, CircuitData};

    fn apply(steps: &[Vec<Operation>], mut address: usize) -> usize {
        for op in steps.iter().flatten() {
            assert!(op.matrix.is_none() && op.params.is_empty());
            let (target, controls) = op.qubits.split_last().unwrap();
            assert!(matches!(
                (&op.id, controls.len()),
                (Gate::X, 0) | (Gate::CX, 1) | (Gate::CCNOT, 2)
            ));
            if controls.iter().all(|q| address & (1 << q) != 0) {
                address ^= 1 << target;
            }
        }
        address
    }

    #[test]
    fn legal_tables_expand_to_each_listed_output() {
        // Every two-wire permutation, including cycles that need multiple gates.
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    for d in 0..4 {
                        let outputs = vec![a, b, c, d];
                        let Ok(table) = ReversibleTable::new(outputs.clone()) else {
                            continue;
                        };
                        let steps = table.expand(&[0, 1]).unwrap();
                        for (x, &y) in outputs.iter().enumerate() {
                            assert_eq!(apply(&steps, x), y);
                        }
                    }
                }
            }
        }
        let table = ReversibleTable::new(vec![1, 0]).unwrap();
        assert_eq!(
            table.expand(&[4]).unwrap(),
            vec![vec![Operation::new(Gate::X, vec![4], vec![])]]
        );
        let identity = ReversibleTable::new(vec![0, 1]).unwrap();
        assert_eq!(
            identity.expand(&[3]).unwrap(),
            vec![Vec::<Operation>::new()]
        );
        let and = ReversibleTable::new(vec![0, 1, 2, 7, 4, 5, 6, 3]).unwrap();
        assert_eq!(
            and.expand(&[1, 3, 4]).unwrap(),
            vec![vec![Operation::new(Gate::CCNOT, vec![1, 3, 4], vec![])]]
        );
    }

    #[test]
    fn serialized_sparse_table_and_elementary_gates_preserve_complex_amplitudes() {
        let table = ReversibleTable::new(vec![5, 2, 7, 4, 1, 6, 3, 0]).unwrap();
        let wires = [0, 2, 4];
        let mut circuit = Circuit::new(5);
        circuit.steps.push(vec![table.operation(&wires).unwrap()]);
        let json = serde_json::to_string(&CircuitData::from(circuit)).unwrap();
        let mut circuit = Circuit::new(1);
        circuit
            .update_from_data(serde_json::from_str(&json).unwrap())
            .unwrap();
        let imported = ReversibleTable::from_operation(&circuit.steps[0][0]).unwrap();
        assert_eq!(table, imported);

        let mut input: Vec<_> = (0..32)
            .map(|i| Complex::new(i as f32 - 15., (i * i % 17) as f32))
            .collect();
        let norm = input.iter().map(Complex::norm_sqr).sum::<f32>().sqrt();
        input.iter_mut().for_each(|z| *z /= norm);
        circuit.initial_state = Some(input.clone());
        let packed = circuit.run_readout_prefix(1).final_state_vector.unwrap();
        circuit.steps = imported.expand(&wires).unwrap();
        let expanded = circuit
            .run_readout_prefix(circuit.steps.len())
            .final_state_vector
            .unwrap();
        // Nonadjacent wires and spectators; the lowest wire is the low bit.
        for (address, z) in input.into_iter().enumerate() {
            let x = (address & 1) | ((address >> 1) & 2) | ((address >> 2) & 4);
            let y = table.outputs[x];
            let output = (address & 0b01010) | (y & 1) | ((y & 2) << 1) | ((y & 4) << 2);
            assert_eq!(apply(&circuit.steps, address), output);
            assert!((packed[output] - z).norm() < 1e-6);
            assert_eq!(expanded[output], packed[output]);
        }
    }

    #[test]
    fn rejects_invalid_tables_wires_and_impostor_operations() {
        for bad in [
            vec![],
            vec![0, 1, 2],
            vec![1, 1],
            vec![1, 2],
            (0..16).collect(),
        ] {
            assert!(ReversibleTable::new(bad).is_err());
        }
        let table = ReversibleTable::new(vec![2, 3, 0, 1]).unwrap();
        for wires in [vec![1], vec![1, 1], vec![3, 0]] {
            assert!(table.operation(&wires).is_err());
            assert!(table.expand(&wires).is_err());
        }
        let mut op = table.operation(&[2, 5]).unwrap();
        op.name = None;
        assert!(ReversibleTable::from_operation(&op).is_none());
        op.name = Some(BLOCK_NAME.into());
        if let Some(GateMatrix::LittleEndian(m)) = op.matrix.as_deref_mut() {
            m.values_mut()[0] = Complex::new(0., 1.);
        }
        assert!(ReversibleTable::from_operation(&op).is_none());
    }
}
