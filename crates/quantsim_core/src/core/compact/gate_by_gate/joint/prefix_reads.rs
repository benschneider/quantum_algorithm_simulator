use super::{GateByGateSampler, ValidationError};
use crate::{
    core::compact::{blocks::RotatingReadout, AmplitudeBatch, AmplitudeBatchMethod},
    BasisIndex,
};
use std::ops::RangeInclusive;

struct Window {
    range: RangeInclusive<usize>,
    readout: WindowState,
}

enum WindowState {
    Pending,
    Ready(Box<RotatingReadout>),
    Declined,
}

#[derive(Default)]
pub(super) struct PrefixReads {
    window: Option<Window>,
    addresses: Vec<BasisIndex>,
}

impl PrefixReads {
    pub(super) fn read(
        &mut self,
        sampler: &GateByGateSampler,
        end: usize,
        words: &[u128],
    ) -> Result<AmplitudeBatch, ValidationError> {
        let circuit = &sampler.prefix;
        if let Some(window) = self.window.as_mut().filter(|w| w.range.contains(&end)) {
            // Only pay for a tree when another lookup actually arrives.
            if matches!(window.readout, WindowState::Pending) {
                window.readout = match RotatingReadout::new(circuit, *window.range.start(), words) {
                    Some(tree) => WindowState::Ready(Box::new(tree)),
                    None => WindowState::Declined,
                };
            }
            if let WindowState::Ready(readout) = &mut window.readout {
                if let Some(values) = readout.read(circuit, end, words) {
                    return Ok(AmplitudeBatch::new(AmplitudeBatchMethod::Blocks, values));
                }
                // A later batch can exceed the retained tree's work bound.
                window.readout = WindowState::Declined;
            }
        } else {
            self.window = None;
        }
        self.addresses.clear();
        self.addresses
            .extend(words.iter().copied().map(BasisIndex::from));
        let batch = circuit
            .amplitudes_prefix(end, &self.addresses)
            .map_err(|e| sampler.authored_error(e.step, e.message))?;
        if self.window.is_none() && batch.method() == AmplitudeBatchMethod::Blocks {
            let rotations = circuit.steps[end..]
                .iter()
                .take_while(
                    |s| matches!(s.as_slice(), [op] if op.qubits.len()==1 && op.matrix.is_none()),
                )
                .count();
            if rotations > 0 {
                self.window = Some(Window {
                    range: end..=end + rotations,
                    readout: WindowState::Pending,
                });
            }
        }
        Ok(batch)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        circuit::Circuit,
        types::{Gate, Operation},
    };
    use std::num::NonZeroUsize;

    #[test]
    fn coupled_chains_share_rotations_and_handoff_to_a_new_entangling_gate() {
        let mut circuit = Circuit::new(20);
        let rotations = |gate: Gate, angle: f32| {
            (0..20)
                .map(|q| Operation::new(gate.clone(), vec![q], vec![angle + 0.011 * q as f32]))
                .collect()
        };
        circuit.steps.push(rotations(Gate::Ry, 0.33));
        for i in 0..4 {
            circuit.steps.push(
                (0..20)
                    .step_by(5)
                    .map(|q| Operation::new(Gate::CX, vec![q + i, q + i + 1], vec![]))
                    .collect(),
            );
            circuit.steps.push(rotations(Gate::Rx, 0.72));
        }
        circuit.steps.push(
            [(0, 5), (6, 10), (11, 15), (1, 16)]
                .into_iter()
                .map(|(a, b)| Operation::new(Gate::FSim, vec![a, b], vec![0.47, -0.28]))
                .collect(),
        );
        circuit.steps.push(rotations(Gate::Ry, -0.4));
        circuit.steps.push(rotations(Gate::Rx, 0.81));
        circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![3, 13], vec![])]);
        let sampler = circuit
            .prepare_gate_by_gate_sampler(circuit.steps.len())
            .unwrap();
        let start = sampler.column_ends[9] + 2;
        let words = [0, 1, 2, 3];
        let mut reads = PrefixReads::default();
        let physical: Vec<_> = words.iter().copied().map(BasisIndex::from).collect();
        for end in [
            start,
            start + 2,
            start + 4,
            start + 2,
            sampler.prefix.steps.len(),
        ] {
            let observed = reads.read(&sampler, end, &words).unwrap();
            if end == start + 2 {
                assert!(matches!(
                    reads.window.as_ref().map(|w| &w.readout),
                    Some(WindowState::Ready(_))
                ));
            }
            let expected = sampler.prefix.amplitudes_prefix(end, &physical).unwrap();
            for (a, b) in observed.amplitudes().iter().zip(expected.amplitudes()) {
                assert!((a - b).norm() < 1e-12);
            }
        }
        assert!(reads.window.is_none());
        let limit = NonZeroUsize::new(2).unwrap();
        let seeds: Vec<_> = (41..60).collect();
        let batch = sampler
            .sample_joint_seeds(&seeds, limit, NonZeroUsize::new(3).unwrap())
            .unwrap();
        let serial: Vec<_> = seeds
            .iter()
            .map(|&s| sampler.sample_joint(1, s, limit).unwrap()[0])
            .collect();
        assert_eq!(serial, batch);
    }
}
