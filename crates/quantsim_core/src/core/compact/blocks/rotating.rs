//! Hold the compiled prefix fixed while local gates rotate its output rows.
use super::{evaluate::RowTree, network, plan, Circuit, Complex64, Leaf};

pub(in crate::core::compact) struct RotatingReadout {
    leaves: Vec<Leaf>,
    original: Vec<Vec<Complex64>>,
    tree: RowTree,
    start: usize,
    cursor: usize,
    changed: u128,
}

impl RotatingReadout {
    pub(in crate::core::compact) fn new(
        circuit: &Circuit,
        start: usize,
        addresses: &[u128],
    ) -> Option<Self> {
        let leaves = network::compile(circuit, start)?;
        // The compiler emits one physical output leaf per wire, in wire order.
        let first = leaves.len().checked_sub(circuit.num_qubits)?;
        if !leaves[first..]
            .iter()
            .enumerate()
            .all(|(q, l)| l.mask == 1u128 << q)
        {
            return None;
        }
        let (order, peak) = plan::search(
            &leaves,
            addresses,
            2_000_000.,
            plan::Pass::Original { spent_ns: 0. },
        )
        .ok()?;
        if peak.saturating_add(RowTree::CACHE_BYTES) > plan::MAX_LIVE_BYTES {
            return None;
        }
        let original = leaves[first..].iter().map(|l| l.values.clone()).collect();
        let tree = RowTree::new(&leaves, &order);
        Some(Self {
            leaves,
            original,
            tree,
            start,
            cursor: start,
            changed: 0,
        })
    }

    pub(in crate::core::compact) fn read(
        &mut self,
        circuit: &Circuit,
        end: usize,
        words: &[u128],
    ) -> Option<Vec<Complex64>> {
        if end < self.start || end > circuit.steps.len() {
            return None;
        }
        let first = self.leaves.len() - self.original.len();
        let outputs = &mut self.leaves[first..];
        if end < self.cursor {
            for (leaf, initial) in outputs.iter_mut().zip(&self.original) {
                leaf.values.copy_from_slice(initial);
            }
            self.changed = u128::MAX;
            self.cursor = self.start;
        }
        while self.cursor < end {
            let [op] = circuit.steps[self.cursor].as_slice() else {
                return None;
            };
            let [q] = op.qubits.as_slice() else {
                return None;
            };
            if op.matrix.is_some() {
                return None;
            }
            let matrix = network::one_wire(circuit, op)?;
            let values = &mut outputs[*q as usize].values;
            let half = values.len() / 2;
            let (zero, one) = values.split_at_mut(half);
            for (a, b) in zero.iter_mut().zip(one) {
                (*a, *b) = (
                    matrix[(0, 0)] * *a + matrix[(0, 1)] * *b,
                    matrix[(1, 0)] * *a + matrix[(1, 1)] * *b,
                );
            }
            self.changed |= 1u128 << q;
            self.cursor += 1;
        }
        let values = self.tree.batch(&self.leaves, words, self.changed)?;
        self.changed = 0;
        Some(values)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Gate, Operation, QubitPrep};

    #[test]
    fn changed_rows_rewinds_and_multiwire_boundaries_preserve_complex_amplitudes() {
        let mut c = Circuit::new(4);
        c.initial_preps = vec![Some(QubitPrep::Minus), None, Some(QubitPrep::One), None];
        for (gate, wires, params) in [
            (Gate::H, vec![3], vec![]),
            (Gate::CX, vec![3, 1], vec![]),
            (Gate::FSim, vec![1, 0], vec![0.63, -0.21]),
            (Gate::SWAP, vec![2, 3], vec![]),
            (Gate::Ry, vec![0], vec![0.38]),
            (Gate::Rz, vec![2], vec![-0.63]),
            (Gate::Rx, vec![0], vec![0.84]),
            (Gate::CX, vec![1, 2], vec![]),
        ] {
            c.steps.push(vec![Operation::new(gate, wires, params)]);
        }
        let words: Vec<_> = (0..16).rev().chain([0, 11, 0]).collect();
        let mut reader = RotatingReadout::new(&c, 4, &[0, 1]).unwrap();
        // Include a failed advance after a valid rotation, then read that
        // prefix again. Its changed rows must still invalidate cached values.
        for end in [4, 5, 7, 4, 8, 7, 6, 5, 7, 3] {
            let result = reader.read(&c, end, &words);
            if !(4..=7).contains(&end) {
                assert!(result.is_none());
                continue;
            }
            let expected = c.run_readout_prefix(end).final_state_vector.unwrap();
            for (&w, z) in words.iter().zip(result.unwrap()) {
                let a = expected[w as usize];
                assert!((z - Complex64::new(a.re.into(), a.im.into())).norm() < 3e-7);
            }
        }
    }
}
