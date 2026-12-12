//! Exact conditional readout from factors isolated by the circuit's gate history.
use super::{Circuit, EvolutionScratch, GroupedState, Operation};
use smallvec::SmallVec;

// 64 KiB of Complex64 amplitudes (two f64 components each) per live factor. Copies of
// readout weights have a separate cumulative payload allowance per call.
const MAX_WIRES: u32 = 12;
const SNAPSHOT_BYTES: usize = 1 << 20;

pub(in crate::core) struct Tracker {
    state: GroupedState,
    scratch: EvolutionScratch,
    // The entire connected component of each wire. Zero marks a component
    // whose evolution moved beyond the local limit.
    components: Vec<u128>,
    active: u128,
    remaining: usize,
}

pub(in crate::core) struct Input {
    pub wires: Box<[u32]>,
    pub values: Box<[num_complex::Complex64]>,
}

struct Weights {
    wires: Box<[u32]>,
    log2_mass: Box<[f64]>,
}

pub(in crate::core) struct Snapshot(Box<[Weights]>);

impl Tracker {
    pub(in crate::core) fn new(c: &Circuit) -> Option<Self> {
        let state = c
            .execute_grouped_once(0, true, None, &mut Default::default())
            .ok()?;
        let components: Vec<_> = (0..c.num_qubits).map(|q| 1u128 << q).collect();
        let active = components.iter().copied().fold(0, |a, b| a | b);
        Some(Self {
            state,
            scratch: Default::default(),
            components,
            active,
            remaining: SNAPSHOT_BYTES,
        })
    }

    pub(in crate::core) fn finished(&self) -> bool {
        self.active == 0
            || self.remaining < size_of::<Weights>() + size_of::<u32>() + 2 * size_of::<f64>()
    }

    pub(in crate::core) fn crossing(&self, c: &Circuit, op: &Operation) -> bool {
        op.qubits.len() > 1
            && self.active.count_ones() as usize == c.num_qubits
            && op
                .qubits
                .iter()
                .fold(0, |m, &q| m | self.components[q as usize])
                .count_ones()
                > MAX_WIRES
    }

    pub(in crate::core) fn join_inputs(&mut self) -> Option<Vec<Input>> {
        if self.state.phase.is_some() {
            return None;
        }
        let bytes: usize = self
            .state
            .factors
            .iter()
            .map(|f| {
                size_of::<Input>() + size_of_val(f.wires.as_slice()) + size_of_val(f.amplitudes())
            })
            .sum();
        self.remaining = self.remaining.checked_sub(bytes)?;
        let inputs = self
            .state
            .factors
            .iter()
            .map(|f| Input {
                wires: f.wires.to_vec().into_boxed_slice(),
                values: f.amplitudes().into(),
            })
            .collect();
        Some(inputs)
    }

    pub(in crate::core) fn advance(
        &mut self,
        circuit: &Circuit,
        op: &Operation,
        touched: u128,
    ) -> bool {
        if self.active & touched == 0 {
            return true;
        }
        let mask = op
            .qubits
            .iter()
            .fold(0, |m, &q| m | self.components[q as usize]);
        let keep = touched & !self.active == 0 && mask.count_ones() <= MAX_WIRES;
        if !keep {
            self.active &= !mask;
        }
        // Once an unknown factor touches a known one, retire both. The
        // remaining disconnected factors still have their exact evolution.
        if op.qubits.len() > 1 {
            let mut bits = mask;
            while bits != 0 {
                self.components[bits.trailing_zeros() as usize] = if keep { mask } else { 0 };
                bits &= bits - 1;
            }
        }
        if keep {
            if self
                .state
                .apply(op, &circuit.registry, &mut self.scratch)
                .is_err()
            {
                return false;
            }
            #[cfg(not(target_arch = "wasm32"))]
            self.scratch.real.finish(&mut self.state);
            self.state.take_input_norm(&mut self.scratch.division, None);
        }
        true
    }

    pub(in crate::core) fn capture(&mut self, mut varying_wires: u128) -> Option<Snapshot> {
        if varying_wires == 0 || varying_wires & !self.active != 0 {
            return None;
        }
        let mut slots = SmallVec::<[usize; 8]>::new();
        while varying_wires != 0 {
            let slot = self.state.factor_index(varying_wires.trailing_zeros());
            if !slots.contains(&slot) {
                slots.push(slot);
            }
            varying_wires &= varying_wires - 1;
        }
        let bytes = slots
            .iter()
            .map(|&i| {
                let f = &self.state.factors[i];
                size_of::<Weights>()
                    + size_of_val(f.wires.as_slice())
                    + f.amplitudes().len() * size_of::<f64>()
            })
            .sum();
        self.remaining = self.remaining.checked_sub(bytes)?;
        Some(Snapshot(
            slots
                .iter()
                .map(|&i| {
                    let f = &self.state.factors[i];
                    Weights {
                        wires: f.wires.to_vec().into_boxed_slice(),
                        log2_mass: f
                            .amplitudes()
                            .iter()
                            .map(|z| 2. * z.norm().log2())
                            .collect(),
                    }
                })
                .collect(),
        ))
    }
}

impl Snapshot {
    pub(in crate::core) fn probabilities(&self, words: &[u128]) -> Option<SmallVec<[f64; 16]>> {
        // All unlisted factors contribute the same mass to every candidate.
        // Sum log masses before normalization so tiny common scales cancel.
        let mut p: SmallVec<[f64; 16]> = words
            .iter()
            .map(|w| {
                self.0
                    .iter()
                    .map(|factor| {
                        let i = factor
                            .wires
                            .iter()
                            .enumerate()
                            .fold(0, |v, (bit, &q)| v | ((((w >> q) & 1) as usize) << bit));
                        factor.log2_mass[i]
                    })
                    .sum::<f64>()
            })
            .collect();
        let max = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if !max.is_finite() {
            return None;
        }
        let mut total = 0.;
        for x in &mut p {
            *x = (*x - max).exp2();
            total += *x;
        }
        if !total.is_finite() {
            return None;
        }
        for x in &mut p {
            *x /= total;
        }
        Some(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejected_snapshot_preserves_budget_for_a_smaller_one() {
        let circuit = Circuit::new(2);
        let mut tracker = Tracker::new(&circuit).unwrap();
        tracker.remaining = size_of::<Weights>() + size_of::<u32>() + 2 * size_of::<f64>();
        assert!(tracker.capture(3).is_none());
        assert!(tracker.capture(1).is_some());
        assert!(tracker.finished());
        assert!(tracker.capture(2).is_none());
    }

    #[test]
    fn conditional_cancels_tiny_shared_scale_and_declines_zero_mass() {
        let weights = |wire, masses: [f64; 2]| Weights {
            wires: Box::new([wire]),
            log2_mass: Box::new(masses),
        };
        let snap = Snapshot(Box::new([
            weights(3, [-1500., -1502.]),
            weights(1, [-1600., f64::NEG_INFINITY]),
        ]));
        let p = snap.probabilities(&[0, 8]).unwrap();
        assert!((p[0] - 0.8).abs() < 1e-14 && (p[1] - 0.2).abs() < 1e-14);
        assert!(snap.probabilities(&[2, 10]).is_none());
    }
}
