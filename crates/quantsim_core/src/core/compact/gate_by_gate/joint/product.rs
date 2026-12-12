//! Local Born probabilities for mixing gates on certified product wires.
use super::{conditional, GateSectors};
use crate::circuit::Circuit;
use crate::core::product_state::{ProductState, Wire};
use crate::types::{Gate, QubitPrep};
use smallvec::{smallvec, SmallVec};
use std::ops::Range;

pub(super) struct JointGroup {
    pub join: Option<std::rc::Rc<super::join::Join>>,
    pub fragments: Option<crate::core::grouped::fragments::Snapshot>,
    pub gates: Range<usize>,
    pub probabilities: Option<Box<[f64]>>,
}

pub(super) fn prepare(
    circuit: &Circuit,
    sectors: &[GateSectors],
    ranges: Vec<Range<usize>>,
) -> Vec<JointGroup> {
    let mut product = ProductState {
        wires: (0..circuit.num_qubits)
            .map(|q| Wire::new(circuit.initial_preps[q].unwrap_or(QubitPrep::Zero)))
            .collect(),
    };
    let mut unknown = 0u128;
    ranges
        .into_iter()
        .map(|gates| {
            let mut weights: SmallVec<[f64; 16]> = smallvec![1.];
            for i in gates.clone() {
                let sector = &sectors[i];
                let op = &circuit.steps[i][0];
                let mask = sector.wire_mask;
                if op.id == Gate::SWAP {
                    let [a, b] = [op.qubits[0] as usize, op.qubits[1] as usize];
                    product.wires.swap(a, b);
                    if ((unknown >> a) ^ (unknown >> b)) & 1 != 0 {
                        unknown ^= mask;
                    }
                } else if unknown & mask != 0
                    || product.apply_on(op, &op.qubits, &circuit.registry).is_err()
                {
                    unknown |= mask;
                }
                // A singleton sector just relabels bits. It adds no relative weight
                // among candidates for disjoint mixing gates in this update.
                if sector.max_rows == 1 || weights.is_empty() {
                    continue;
                }
                let [q] = sector.wires.as_slice() else {
                    weights.clear();
                    continue;
                };
                if unknown & mask != 0 {
                    weights.clear();
                    continue;
                }
                let Some(p) = conditional(&product.wires[*q as usize].amplitudes) else {
                    weights.clear();
                    continue;
                };
                // extend_words emits the block for output 0, then that for 1.
                let width = weights.len();
                for j in 0..width {
                    weights.push(weights[j] * p[1]);
                    weights[j] *= p[0];
                }
            }
            let probabilities = (weights.len() > 1).then(|| weights.into_vec().into_boxed_slice());
            JointGroup {
                join: None,
                fragments: None,
                gates,
                probabilities,
            }
        })
        .collect()
}
