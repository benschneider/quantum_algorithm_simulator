//! A parity at an earlier cut can have a much smaller causal cone than the
//! measured wire. Preserve its correlations by summing joint probabilities.
use super::{dense_bytes, dense_probabilities, Circuit, Group, QubitPrep};
use quantsim_core::z_parity::SignedZParity;

pub(super) struct Plan<'a> {
    source: Source<'a>,
    pub(super) bytes: u64,
    pub(super) work: usize,
}

enum Source<'a> {
    Preparation(f64),
    Dense {
        cone: Group<'a>,
        mask: usize,
        complemented: bool,
    },
}

impl<'a> Plan<'a> {
    // The caller validates the entire component and charges its structural scans.
    pub(super) fn new(
        circuit: &Circuit,
        group: &Group<'a>,
        output: usize,
        budget: u64,
        mut scan: impl FnMut(usize) -> bool,
    ) -> Option<Self> {
        let capacity = group.wires.len().min((budget / 4) as usize);
        let mut parity = SignedZParity::try_single_with_capacity(output as u32, capacity)?;
        let bytes = parity.heap_bytes() as u64;
        if bytes > budget {
            return None;
        }
        let mut cut = group.ops.len();
        let mut crossed_interaction = false;
        for op in group.ops.iter().rev() {
            if !scan(op.qubits.len().saturating_mul(parity.support().len() + 1)) {
                return None;
            }
            let relevant =
                op.qubits.len() > 1 && op.qubits.iter().any(|q| parity.support().contains(q));
            if !parity.pull_operation(op) {
                break;
            }
            crossed_interaction |= relevant;
            cut -= 1;
        }
        if !crossed_interaction {
            return None;
        }
        if cut == 0 {
            let mut odd = parity.complemented();
            let mut balanced = false;
            for &q in parity.support() {
                match circuit.initial_preps.get(q as usize).copied().flatten() {
                    Some(QubitPrep::Plus | QubitPrep::Minus) => balanced = true,
                    Some(QubitPrep::One) => odd = !odd,
                    None | Some(QubitPrep::Zero) => {}
                }
            }
            let p = if balanced { 0.5 } else { f64::from(odd) };
            return Some(Self {
                source: Source::Preparation(p),
                bytes,
                work: parity.support().len().max(1),
            });
        }

        // Grow the cone from every factor of Z together. A reduced wire
        // marginal alone does not give the expectation of their product.
        let mut wires: Vec<_> = parity.support().iter().map(|&q| q as usize).collect();
        wires.sort_unstable();
        if dense_bytes(wires.len())? > budget {
            return None;
        }
        let mut ops = Vec::new();
        for &op in group.ops[..cut].iter().rev() {
            if !scan(op.qubits.len().saturating_mul(wires.len() + 1)) {
                return None;
            }
            if op
                .qubits
                .iter()
                .any(|&q| wires.binary_search(&(q as usize)).is_ok())
            {
                for &q in &op.qubits {
                    if let Err(pos) = wires.binary_search(&(q as usize)) {
                        wires.insert(pos, q as usize);
                        if dense_bytes(wires.len())? > budget {
                            return None;
                        }
                    }
                }
                ops.push(op);
            }
        }
        ops.reverse();
        let mask = parity.support().iter().fold(0, |mask, &q| {
            mask | (1usize << wires.binary_search(&(q as usize)).unwrap())
        });
        let dense = dense_bytes(wires.len())?;
        let work = (dense as usize / 32).saturating_mul(ops.len() + 1);
        Some(Self {
            source: Source::Dense {
                cone: Group { wires, ops },
                mask,
                complemented: parity.complemented(),
            },
            // The signed support is dropped before the dense prefix executes.
            bytes: bytes.max(dense),
            work,
        })
    }

    pub(super) fn probability(
        &self,
        circuit: &Circuit,
        workspace: &mut Option<Circuit>,
    ) -> Result<f64, String> {
        match &self.source {
            Source::Preparation(p) => Ok(*p),
            Source::Dense {
                cone,
                mask,
                complemented,
            } => {
                let probs = dense_probabilities(circuit, cone, workspace)?;
                Ok(probs
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| (((i & mask).count_ones() % 2) != 0) ^ complemented)
                    .map(|(_, p)| f64::from(*p))
                    .sum())
            }
        }
    }
}
