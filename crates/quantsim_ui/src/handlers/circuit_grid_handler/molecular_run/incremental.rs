//! Prefix execution for the native gates in an expanded catalyst power. Wires
//! that have interacted share a dense factor. The normal walkthrough handles
//! any prefix that needs a different representation.
#[cfg(not(target_arch = "wasm32"))]
mod observable;
#[cfg(not(target_arch = "wasm32"))]
pub(super) use observable::Fallback;

use crate::handlers::simulation_handler::budget_walkthrough::dense_bytes;
use crate::state::simulation_state::WalkthroughReadout;
use nalgebra::Complex;
use quantsim_core::{
    circuit::Circuit,
    gates::parametric::z_eigenvalue,
    types::{Gate, Operation, Param, QubitPrep},
};
use std::f64::consts::FRAC_1_SQRT_2;

#[derive(Debug, Default)]
struct Factor {
    wires: Vec<usize>,
    amplitudes: Vec<Complex<f64>>,
}

#[derive(Debug)]
pub(super) struct Factors {
    banks: Vec<Factor>,
    // A wire's bank index and its little-endian bit position within the bank.
    locations: Vec<(usize, usize)>,
    probabilities: Vec<Option<f64>>,
    used_column: Vec<usize>,
    column: usize,
    budget: u64,
    peak_bytes: u64,
    applied_before_decline: usize,
}

impl Factors {
    pub(super) fn new(circuit: &Circuit, budget: u64) -> Option<Self> {
        if circuit.initial_state.is_some()
            || circuit.initial_preps.len() > circuit.num_qubits
            || budget < dense_bytes(1)?
        {
            return None;
        }
        let mut banks = Vec::with_capacity(circuit.num_qubits);
        let mut probabilities = Vec::with_capacity(circuit.num_qubits);
        for wire in 0..circuit.num_qubits {
            let prep = circuit
                .initial_preps
                .get(wire)
                .copied()
                .flatten()
                .unwrap_or(QubitPrep::Zero);
            let (zero, one) = match prep {
                QubitPrep::Zero => (1.0, 0.0),
                QubitPrep::One => (0.0, 1.0),
                QubitPrep::Plus => (FRAC_1_SQRT_2, FRAC_1_SQRT_2),
                QubitPrep::Minus => (FRAC_1_SQRT_2, -FRAC_1_SQRT_2),
            };
            banks.push(Factor {
                wires: vec![wire],
                amplitudes: vec![Complex::new(zero, 0.), Complex::new(one, 0.)],
            });
            probabilities.push(Some(one * one));
        }
        Some(Self {
            banks,
            probabilities,
            locations: (0..circuit.num_qubits).map(|q| (q, 0)).collect(),
            used_column: vec![0; circuit.num_qubits],
            column: 0,
            budget,
            peak_bytes: dense_bytes(1)?,
            applied_before_decline: 0,
        })
    }

    fn join(&mut self, a: usize, b: usize) -> Option<()> {
        let left = &self.banks[a];
        let right = &self.banks[b];
        let charge = dense_bytes(left.wires.len() + right.wires.len())?;
        if charge > self.budget {
            return None;
        }
        let count = left.amplitudes.len().checked_mul(right.amplitudes.len())?;
        let mut amplitudes = Vec::new();
        amplitudes.try_reserve_exact(count).ok()?;
        for high in &right.amplitudes {
            amplitudes.extend(left.amplitudes.iter().map(|low| low * high));
        }
        let right = std::mem::take(&mut self.banks[b]);
        let left = &mut self.banks[a];
        for wire in right.wires {
            self.locations[wire] = (a, left.wires.len());
            left.wires.push(wire);
        }
        left.amplitudes = amplitudes;
        self.peak_bytes = self.peak_bytes.max(charge);
        Some(())
    }

    /// Keep the exact checkpoint before the first declined gate, including any
    /// successfully executed gates on disjoint wires in this column.
    pub(super) fn advance(&mut self, operations: &[Operation]) -> bool {
        self.column += 1;
        for (index, op) in operations.iter().enumerate() {
            if self.apply(op).is_none() {
                self.applied_before_decline = index;
                return false;
            }
        }
        true
    }

    fn apply(&mut self, op: &Operation) -> Option<()> {
        let phase = match (&op.id, op.qubits.len(), op.params.as_slice()) {
            (Gate::ZPow, 1, [Param::Scalar(t)]) | (Gate::CZPow, 2, [Param::Scalar(t)])
                if t.is_finite() =>
            {
                Some(z_eigenvalue(f64::from(*t)))
            }
            (Gate::X | Gate::H, 1, []) | (Gate::CX | Gate::SWAP, 2, []) => None,
            _ => return None,
        };
        if op.evolution.is_some() || op.matrix.is_some() {
            return None;
        }
        for &wire in &op.qubits {
            let stamp = self.used_column.get_mut(wire as usize)?;
            if *stamp == self.column {
                return None;
            }
            *stamp = self.column;
        }

        let first = op.qubits[0] as usize;
        let (bank, first_bit) = self.locations[first];
        let other = op.qubits.last().copied()? as usize;
        if op.id == Gate::SWAP {
            // Rename the bits inside their factors, including between two banks.
            let (other_bank, other_bit) = self.locations[other];
            self.banks[bank].wires[first_bit] = other;
            self.banks[other_bank].wires[other_bit] = first;
            self.locations.swap(first, other);
            self.probabilities.swap(first, other);
            return Some(());
        }
        let other_bank = self.locations[other].0;
        if bank != other_bank {
            self.join(bank, other_bank)?;
        }

        let state = &mut self.banks[bank].amplitudes;
        let target = 1 << self.locations[other].1;
        let control = 1 << first_bit;
        let mut one = 0.;
        // Only a gate on the target can change its Z probability. Diagonal
        // gates preserve every Z marginal, including for entangled factors.
        for (block, chunk) in state.chunks_exact_mut(2 * target).enumerate() {
            let (zero, ones) = chunk.split_at_mut(target);
            for (i, (lo, hi)) in zero.iter_mut().zip(ones).enumerate() {
                let address = block * (2 * target) + target + i;
                match op.id {
                    Gate::X => std::mem::swap(lo, hi),
                    Gate::H => {
                        let a = *lo;
                        *lo = (a + *hi) * FRAC_1_SQRT_2;
                        *hi = (a - *hi) * FRAC_1_SQRT_2;
                    }
                    Gate::CX if address & control != 0 => std::mem::swap(lo, hi),
                    Gate::ZPow | Gate::CZPow if address & control != 0 => {
                        *hi *= phase?;
                    }
                    _ => {}
                }
                if phase.is_none() {
                    one += hi.norm_sqr();
                }
            }
        }
        if phase.is_none() {
            self.probabilities[other] = Some(one.clamp(0.0, 1.0));
        }
        Some(())
    }

    pub(super) fn readout(&self) -> WalkthroughReadout {
        WalkthroughReadout {
            wire_one: self.probabilities.clone(),
            required_bytes: Some(self.peak_bytes),
            budget_bytes: self.budget,
            ..Default::default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::handlers::simulation_handler::budget_walkthrough;

    fn compare(c: &Circuit, steps: usize, budget: u64) {
        let mut factors = Factors::new(c, budget).unwrap();
        for (i, col) in c.steps.iter().enumerate().take(steps) {
            assert!(factors.advance(col), "column {}", i + 1);
            let (ordinary, _) = budget_walkthrough::run(c, i + 1, budget, None).unwrap();
            for (q, (&incremental, &expected)) in factors
                .probabilities
                .iter()
                .zip(&ordinary.wire_one)
                .enumerate()
            {
                assert!(
                    (incremental.unwrap() - expected.unwrap()).abs() < 2e-6,
                    "column {}, q{q}: {incremental:?} versus {expected:?}",
                    i + 1
                );
            }
        }
    }

    #[test]
    fn tracks_direction_phase_interference_and_swapped_factor_membership() {
        let mut c = Circuit::new(4);
        c.initial_preps = vec![
            Some(QubitPrep::Plus),
            Some(QubitPrep::Minus),
            Some(QubitPrep::One),
            None,
        ];
        for (id, wires, params) in [
            (Gate::CX, vec![2, 1], vec![]),
            (Gate::CZPow, vec![1, 0], vec![-0.36]),
            (Gate::SWAP, vec![0, 3], vec![]),
            (Gate::H, vec![3], vec![]),
            (Gate::ZPow, vec![1], vec![0.71]),
            (Gate::H, vec![1], vec![]),
            (Gate::SWAP, vec![2, 3], vec![]),
            (Gate::CX, vec![2, 3], vec![]),
            (Gate::X, vec![2], vec![]),
        ] {
            c.steps.push(vec![Operation::new(id, wires, params)]);
        }
        compare(&c, c.steps.len(), 512);
    }

    #[test]
    fn follows_both_molecules_until_dense_admission_needs_a_fallback() {
        let c = quantsim_core::circuits::load_template("ruthenium_barrier_full.qpe").unwrap();
        compare(&c, 50, 512);
        let mut factors = Factors::new(&c, 256).unwrap();
        assert!(c.steps[..25].iter().all(|col| factors.advance(col)));
        assert!(!factors.advance(&c.steps[25]));
    }

    #[test]
    fn unsupported_or_overlapping_gates_require_normal_walkthrough() {
        let c = Circuit::new(2);
        let h = Operation::new(Gate::H, vec![0], vec![]);
        for bad in [
            vec![h.clone(), h],
            vec![Operation::new(Gate::CZPow, vec![0, 1], vec![f32::NAN])],
            vec![Operation::new(Gate::H, vec![2], vec![])],
            vec![Operation::new(Gate::CX, vec![1, 1], vec![])],
            vec![Operation::new(Gate::SYC, vec![0, 1], vec![])],
        ] {
            assert!(!Factors::new(&c, 512).unwrap().advance(&bad));
        }
    }
}
