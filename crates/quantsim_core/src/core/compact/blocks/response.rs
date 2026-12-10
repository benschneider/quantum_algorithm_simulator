//! The amplitude is linear in the operator inserted at a local circuit window.
use super::{evaluate, network, plan, sliced, Circuit, Complex64, MAX_QUERIES};
use crate::BasisIndex;
use std::ops::Range;
mod terminal;

/// Coefficients for replacing all operations on selected wires in a fixed
/// window. The requested output words and the circuit outside the window are
/// fixed at construction. This object owns its coefficients.
pub struct LocalAmplitudeResponse {
    dimension: usize,
    coefficients: Vec<Complex64>,
}

impl LocalAmplitudeResponse {
    /// Contract an operator with the prepared circuit. Supply its square matrix
    /// in row-major order (output row, input column). The first selected wire
    /// occupies bit zero of each row and column. Returns one complex amplitude
    /// per original request, preserving order and duplicates.
    pub fn apply(&self, operator: &[Complex64]) -> Option<Vec<Complex64>> {
        let entries = self.dimension * self.dimension;
        if operator.len() != entries || operator.iter().any(|z| !z.is_finite()) {
            return None;
        }
        Some(
            self.coefficients
                .chunks_exact(entries)
                .map(|row| row.iter().zip(operator).map(|(e, u)| e * u).sum())
                .collect(),
        )
    }
}

impl Circuit {
    /// Prepare a reusable amplitude response for repeated local gate edits.
    /// Steps are zero-based and the window is half-open. Disjoint gates in the
    /// window still run. Any gate crossing the region boundary inside the
    /// window makes this plan ineligible. After the window, wires may interact
    /// arbitrarily. Use the ordinary amplitude solver when this returns None.
    ///
    /// A terminal window with every local output row requested can reuse one
    /// ordinary amplitude batch. Otherwise the bounded Blocks planner prices
    /// open input and output indices against the expected number of settings.
    /// The query limit applies to the combined output words and local matrix
    /// entries. Both routes preserve the precision of their underlying solver.
    pub fn try_local_amplitude_response(
        &self,
        depth: usize,
        window: Range<usize>,
        wires: &[u32],
        addresses: &[BasisIndex],
        expected_settings: usize,
    ) -> Option<LocalAmplitudeResponse> {
        let depth = depth.min(self.steps.len());
        let k = wires.len();
        if k == 0
            || k > MAX_QUERIES.ilog2() as usize / 2
            || self.num_qubits > 128
            || window.is_empty()
            || window.end > depth
            || addresses.is_empty()
            || expected_settings == 0
        {
            return None;
        }
        let mut mask = 0u128;
        for &wire in wires {
            if wire as usize >= self.num_qubits || mask & (1u128 << wire) != 0 {
                return None;
            }
            mask |= 1u128 << wire;
        }
        let dimension = 1usize << k;
        let entries = dimension * dimension;
        let count = addresses.len().checked_mul(entries)?;
        if count > MAX_QUERIES || addresses.iter().any(|a| a.bits() > self.num_qubits as u64) {
            return None;
        }
        if expected_settings > 1 {
            if let Some(response) = terminal::prepare(self, depth, &window, wires, addresses, mask)
            {
                return Some(response);
            }
        }
        if self.num_qubits > 128 - 2 * k {
            return None;
        }
        let mut queries = Vec::with_capacity(count);
        for address in addresses {
            let word = u128::try_from(address).ok()?;
            queries.extend((0..entries).map(|oi| word | ((oi as u128) << self.num_qubits)));
        }
        let leaves =
            network::compile_skipping(self, depth, &mut Vec::new(), Some((&window, wires, mask)))?;
        let cost = (1.15 * super::estimated_factor_visits(self, depth) * expected_settings as f64)
            .min(sliced::MAX_RETRY_WORK);
        let coefficients = match plan::search(
            &leaves,
            &queries,
            cost,
            plan::Pass::Original { spent_ns: 0. },
        ) {
            Ok((merges, peak)) => evaluate::evaluate(&leaves, &merges, &queries, peak),
            Err(plan::Decline::Structure) => return None,
            Err(plan::Decline::Cost { spent_ns } | plan::Decline::NoOrder { spent_ns }) => {
                sliced::try_value(leaves, &queries, cost, spent_ns)?
            }
        };
        Some(LocalAmplitudeResponse {
            dimension,
            coefficients,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Gate, Operation, QubitPrep};

    #[test]
    fn interior_matrix_units_preserve_wire_order_phase_and_spectators() {
        let mut c = Circuit::new(4);
        c.initial_preps[2] = Some(QubitPrep::Plus);
        let op = |id, qs: &[u32], p: &[f32]| Operation::new(id, qs.to_vec(), p.to_vec());
        c.steps = vec![
            vec![op(Gate::Ry, &[0], &[0.63]), op(Gate::Rx, &[1], &[-0.81])],
            vec![op(Gate::CX, &[2, 3], &[]), op(Gate::CX, &[0, 1], &[])],
            vec![op(Gate::CY, &[2, 0], &[]), op(Gate::Ry, &[3], &[0.91])],
            vec![op(Gate::SWAP, &[2, 1], &[])],
            vec![op(Gate::FSim, &[1, 0], &[0.71, 0.35])],
        ];
        let keys: Vec<_> = (0u32..16)
            .rev()
            .chain([5, 5])
            .map(BasisIndex::from)
            .collect();
        let plan = c
            .try_local_amplitude_response(5, 2..3, &[2, 0], &keys, 1_000_000)
            .unwrap();
        for id in [Gate::CY, Gate::CX] {
            c.steps[2][0].id = id.clone();
            let mut matrix = [Complex64::ZERO; 16];
            for col in 0..4 {
                let row = if col & 1 != 0 { col ^ 2 } else { col };
                matrix[row * 4 + col] = if id == Gate::CY && col & 1 != 0 {
                    if col & 2 == 0 {
                        Complex64::I
                    } else {
                        -Complex64::I
                    }
                } else {
                    Complex64::ONE
                };
            }
            let got = plan.apply(&matrix).unwrap();
            let reference = c.run_readout_prefix(5).final_state_vector.unwrap();
            for (z, key) in got.iter().zip(&keys) {
                let want = reference[usize::try_from(key).unwrap()];
                assert!((*z - Complex64::new(want.re.into(), want.im.into())).norm() < 2e-6);
            }
        }
        assert!(plan.apply(&[Complex64::ONE]).is_none());
        assert!(plan.apply(&[Complex64::new(f64::NAN, 0.0); 16]).is_none());
        assert!(c
            .try_local_amplitude_response(5, 2..4, &[2, 0], &keys, 1000)
            .is_none());
        assert!(c
            .try_local_amplitude_response(5, 2..3, &[2, 2], &keys, 1000)
            .is_none());
    }

    #[test]
    fn terminal_response_unwinds_ordered_gates_on_complete_output_groups() {
        let mut c = Circuit::new(3);
        let op = |id, qs: &[u32], p: &[f32]| Operation::new(id, qs.to_vec(), p.to_vec());
        c.steps = vec![
            vec![op(Gate::H, &[1], &[]), op(Gate::Rx, &[0], &[0.42])],
            vec![op(Gate::CX, &[1, 2], &[])],
            vec![op(Gate::CY, &[0, 2], &[])],
            vec![op(Gate::SWAP, &[2, 0], &[])],
            vec![op(Gate::Rz, &[2], &[0.75])],
            vec![op(Gate::H, &[1], &[])],
        ];
        let keys: Vec<_> = [6u32, 2, 7, 3, 2]
            .into_iter()
            .map(BasisIndex::from)
            .collect();
        let response = terminal::prepare(&c, 6, &(2..5), &[2, 0], &keys, 5).unwrap();
        assert!(terminal::prepare(&c, 6, &(2..5), &[2, 0], &keys[..3], 5).is_none());
        assert!(terminal::prepare(&c, 6, &(2..4), &[2, 0], &keys, 5).is_none());
        c.steps[2] = vec![op(Gate::Y, &[2], &[])];
        c.steps[3].clear();
        c.steps[4].clear();
        let mut replacement = [Complex64::ZERO; 16];
        for col in 0..4 {
            replacement[(col ^ 1) * 4 + col] = if col & 1 == 0 {
                Complex64::I
            } else {
                -Complex64::I
            };
        }
        let reference = c.run_readout_prefix(6).final_state_vector.unwrap();
        for (got, key) in response.apply(&replacement).unwrap().into_iter().zip(keys) {
            let want = reference[usize::try_from(&key).unwrap()];
            assert!((got - Complex64::new(want.re.into(), want.im.into())).norm() < 2e-6);
        }
    }

    #[test]
    fn first_column_exposes_product_input_and_complex_output_phase() {
        let mut c = Circuit::new(1);
        c.initial_preps[0] = Some(QubitPrep::One);
        c.steps = vec![vec![Operation::new(Gate::H, vec![0], vec![])]];
        let keys = [BasisIndex::from(0u32), BasisIndex::from(1u32)];
        let response = c
            .try_local_amplitude_response(1, 0..1, &[0], &keys, 1_000_000)
            .unwrap();
        let a = [
            Complex64::ZERO,
            -Complex64::I,
            Complex64::I,
            Complex64::ZERO,
        ];
        let got = response.apply(&a).unwrap();
        assert!((got[0] + Complex64::I).norm() < 1e-14 && got[1].norm() < 1e-14);
        assert!(c
            .try_local_amplitude_response(1, 0..1, &[0], &[BasisIndex::from(2u32)], 1000)
            .is_none());
    }
}
