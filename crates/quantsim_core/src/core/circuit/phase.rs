use super::Circuit;
use crate::core::types::{Gate, Param, QubitPrep};
use num_complex::Complex32;

/// A uniform-magnitude phase index in final wire coordinates for full editor readout.
pub struct PhaseIndex {
    // In each group of at most 64 T gates, bit j is the parity controlling T_j.
    // A byte of the address contributes a precomputed XOR to these parities.
    groups: Vec<Vec<[u64; 256]>>,
    phases: [Complex32; 8],
    dimension: usize,
}

impl PhaseIndex {
    /// Recognize a uniform H preparation and the following complete T/CX columns.
    /// Returns the exclusive end of the indexed prefix. Examines only selected steps.
    pub fn prefix(c: &Circuit, step_count: usize) -> Option<(Self, usize)> {
        let n = c.num_qubits;
        let steps = &c.steps[..step_count.min(c.steps.len())];
        if !(1..=21).contains(&n)
            || c.initial_state.is_some()
            || c.initial_preps
                .iter()
                .flatten()
                .any(|p| !matches!(p, QubitPrep::Zero))
        {
            return None;
        }
        let mut prepared = 0u32;
        let mut start = 0;
        while prepared.count_ones() < n as u32 {
            for op in steps.get(start)? {
                let &[q] = op.qubits.as_slice() else {
                    return None;
                };
                if op.id != Gate::H
                    || !op.params.is_empty()
                    || op.matrix.is_some()
                    || q as usize >= n
                    || prepared & (1 << q) != 0
                {
                    return None;
                }
                prepared |= 1 << q;
            }
            start += 1;
        }
        let mut end = start;
        for column in &steps[start..] {
            let mut used = 0u32;
            let eligible = column.iter().all(|op| {
                if op.matrix.is_some() {
                    return false;
                }
                match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
                    (Gate::CX, [_, _], []) | (Gate::ZPow, [_], [Param::Scalar(0.25)]) => {}
                    _ => return false,
                }
                op.qubits.iter().all(|&q| {
                    if q as usize >= n || used & (1 << q) != 0 {
                        return false;
                    }
                    used |= 1 << q;
                    true
                })
            });
            if !eligible {
                break;
            }
            end += 1;
        }
        // A bare preparation followed by an unrelated block can overlap another
        // recognized sequence, such as the first H of a complete QFT.
        if end == start && end < steps.len() {
            return None;
        }
        let mut wires: Vec<_> = (0..n).map(|q| 1usize << q).collect();
        let mut terms = Vec::new();
        for op in steps[start..end].iter().rev().flat_map(|s| s.iter().rev()) {
            let q = op.qubits[0] as usize;
            match op.id {
                Gate::CX => wires[op.qubits[1] as usize] ^= wires[q],
                Gate::ZPow => terms.push(wires[q]),
                _ => unreachable!("validated phase operation"),
            }
        }
        let groups = terms
            .chunks(64)
            .map(|group| {
                (0..n.div_ceil(8))
                    .map(|byte| {
                        let masks: [u64; 8] = std::array::from_fn(|b| {
                            group.iter().enumerate().fold(0, |acc, (j, &m)| {
                                acc | ((((m >> (8 * byte + b)) & 1) as u64) << j)
                            })
                        });
                        let mut table = [0; 256];
                        for v in 1usize..256 {
                            table[v] = table[v & (v - 1)] ^ masks[v.trailing_zeros() as usize];
                        }
                        table
                    })
                    .collect()
            })
            .collect();
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let scale = 2f64.powf(-(n as f64) / 2.);
        let phases = [
            (1., 0.),
            (h, h),
            (0., 1.),
            (-h, h),
            (-1., 0.),
            (-h, -h),
            (0., -1.),
            (h, -h),
        ]
        .map(|(a, b)| Complex32::new((a * scale) as f32, (b * scale) as f32));
        Some((
            Self {
                groups,
                phases,
                dimension: 1 << n,
            },
            end,
        ))
    }

    /// Export all complex amplitudes in basis order.
    pub fn materialize(&self) -> Vec<Complex32> {
        let [tables] = self.groups.as_slice() else {
            return (0..self.dimension).map(|i| self.at(i)).collect();
        };
        let mut values = Vec::with_capacity(self.dimension);
        for base in (0..self.dimension).step_by(256) {
            let mut high = base >> 8;
            let mut fixed = 0;
            for table in &tables[1..] {
                fixed ^= table[high & 255];
                high >>= 8;
            }
            for &low in &tables[0][..256.min(self.dimension - base)] {
                values.push(self.phases[((fixed ^ low).count_ones() & 7) as usize]);
            }
        }
        values
    }

    /// Query a basis address within the register.
    pub fn amplitude(&self, index: usize) -> Option<Complex32> {
        (index < self.dimension).then(|| self.at(index))
    }

    fn at(&self, index: usize) -> Complex32 {
        debug_assert!(index < self.dimension);
        let exponent: usize = self
            .groups
            .iter()
            .map(|tables| {
                let mut address = index;
                let mut parities = 0;
                for table in tables {
                    parities ^= table[address & 255];
                    address >>= 8;
                }
                parities.count_ones() as usize
            })
            .sum();
        self.phases[exponent & 7]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::types::Operation;

    fn fixture() -> Circuit {
        let mut c = Circuit::new(3);
        c.steps = vec![
            vec![Operation::new(Gate::H, vec![2], vec![])],
            vec![
                Operation::new(Gate::H, vec![1], vec![]),
                Operation::new(Gate::H, vec![0], vec![]),
            ],
            vec![Operation::new(Gate::ZPow, vec![0], vec![0.25])],
            vec![Operation::new(Gate::CX, vec![2, 0], vec![])],
            vec![
                Operation::new(Gate::H, vec![1], vec![]),
                Operation::new(Gate::CX, vec![0, 2], vec![]),
            ],
        ];
        c
    }

    #[test]
    fn handoff_preserves_dense_columns_and_reports_authored_error_location() {
        let mut c = fixture();
        assert!(PhaseIndex::prefix(&c, 1).is_none());
        let (index, stop) = PhaseIndex::prefix(&c, 5).unwrap();
        assert_eq!(stop, 4);
        assert!(index.amplitude(8).is_none());
        for step in 0..=6 {
            let ref_vec = c
                .run_prefix(step, &Default::default())
                .final_state_vector
                .unwrap();
            let got = c.run_readout_prefix(step).final_state_vector.unwrap();
            assert!(got.iter().zip(ref_vec).all(|(a, b)| (*a - b).norm() < 2e-7));
        }
        c.steps[4].push(Operation::new(Gate::CX, vec![0, 1], vec![]));
        assert!(c.run_readout_prefix(4).diagnostics.is_empty());
        let result = c.run_readout_prefix(5);
        assert_eq!(
            (result.diagnostics[0].step, result.diagnostics[0].op_index),
            (4, 2)
        );
        assert!(result.final_state_vector.is_none());
    }

    #[test]
    fn authored_input_and_matrix_overrides_are_respected() {
        let mut c = fixture();
        c.initial_preps[0] = Some(QubitPrep::One);
        assert!(PhaseIndex::prefix(&c, 5).is_none());
        c.initial_preps[0] = None;
        c.steps[3][0].matrix = c.registry.eval(&Gate::CZ, &[], &[2, 0]);
        assert_eq!(PhaseIndex::prefix(&c, 5).unwrap().1, 3);
        let a = c.run_readout_prefix(5).final_state_vector.unwrap();
        let b = c
            .run_prefix(5, &Default::default())
            .final_state_vector
            .unwrap();
        assert!(a.iter().zip(b).all(|(a, b)| (*a - b).norm() < 2e-7));
        c.steps[0][0].qubits[0] = 3;
        assert!(PhaseIndex::prefix(&c, 5).is_none());
    }
}
