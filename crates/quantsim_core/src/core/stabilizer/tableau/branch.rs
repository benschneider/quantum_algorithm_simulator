//! Keep the phase of one occupied basis address through interfering Hadamards.
//! The X projections of the translation generators have independent pivot
//! columns forming an identity matrix. Thus a one-bit neighbor exists exactly
//! when that wire's pivot row flips no other bit.
use super::{index, parity, Pauli, StabilizerState};
use crate::{
    core::types::{Gate, Operation},
    BasisIndex,
};

struct Translation {
    pivot: u64,
    pauli: Pauli,
}

pub(in crate::core::stabilizer) struct Branch {
    rows: Vec<Translation>,
}

impl Branch {
    pub(in crate::core::stabilizer) fn new(state: &StabilizerState) -> Self {
        let (_, generators) = index::build_from_columns(state);
        let rows = generators
            .into_iter()
            .map(|pauli| Translation {
                pivot: pauli.x.bits() - 1,
                pauli,
            })
            .collect();
        let mut result = Self { rows };
        // The existing index supplies descending X-echelon rows. Clear the
        // lower pivot bits once, then update just a changed pivot after a gate.
        for i in (0..result.rows.len()).rev() {
            result.clear_pivot(i);
        }
        result
    }

    fn clear_pivot(&mut self, i: usize) {
        let (before, rest) = self.rows.split_at_mut(i);
        let (pivot, after) = rest.split_first_mut().unwrap();
        for row in before.iter_mut().chain(after) {
            if row.pauli.x.bit(pivot.pivot) {
                row.pauli.multiply(&pivot.pauli);
            }
        }
    }

    // All these gates permute computational basis states or attach phases.
    pub(in crate::core::stabilizer) fn monomial(&mut self, op: &Operation) {
        let q = u64::from(op.qubits[0]);
        let t = op.qubits.get(1).copied().map(u64::from).unwrap_or(q);
        for row in &mut self.rows {
            let p = &mut row.pauli;
            let (x, z) = (p.x.bit(q), p.z.bit(q));
            match op.id {
                Gate::X => p.phase += 2 * u8::from(z),
                Gate::Y => p.phase += 2 * u8::from(x ^ z),
                Gate::Z => p.phase += 2 * u8::from(x),
                Gate::SqrtZ => {
                    p.phase += u8::from(x);
                    p.z.set_bit(q, z ^ x);
                }
                Gate::CZ => {
                    let xt = p.x.bit(t);
                    p.phase += 2 * u8::from(x && xt);
                    p.z.set_bit(q, z ^ xt);
                    p.z.set_bit(t, p.z.bit(t) ^ x);
                }
                Gate::CX => {
                    p.x.set_bit(t, p.x.bit(t) ^ x);
                    p.z.set_bit(q, z ^ p.z.bit(t));
                }
                _ => unreachable!("validated monomial Clifford"),
            }
            p.phase %= 4;
        }
        if op.id == Gate::CX {
            if let Some(i) = self.rows.iter().position(|r| r.pivot == t) {
                // Only the target's X column changed. If its old pivot
                // canceled, the control is an available replacement.
                if !self.rows[i].pauli.x.bit(t) {
                    self.rows[i].pivot = q;
                }
                self.clear_pivot(i);
            }
        }
    }

    /// Update the affine support and return the witness's extra eighth-turns.
    pub(in crate::core::stabilizer) fn hadamard(&mut self, q: u64, witness: &mut BasisIndex) -> u8 {
        let mut pivot = self.rows.iter().position(|r| r.pivot == q);
        if let Some(i) = pivot {
            let x = &self.rows[i].pauli.x;
            if x.count_ones() > 1 {
                // Reassign this pivot to a different flipped wire. Other
                // pivots form identity columns, so every such wire is free.
                let mut other = x.clone();
                other.set_bit(q, false);
                self.rows[i].pivot = other.trailing_zeros().unwrap();
                self.clear_pivot(i);
                pivot = None;
            }
        }

        let mut eighths = 0;
        let mut high = false;
        if let Some(i) = pivot {
            let partner = &self.rows[i].pauli;
            // g|w> = i^p (-1)^(z.w) |w xor (1<<q)>.
            match (partner.phase + 2 * parity(&partner.z, witness)) % 4 {
                0 => {}
                1 => eighths = 1,
                3 => eighths = 7,
                _ => {
                    high = true;
                    eighths = 4 * u8::from(witness.bit(q));
                }
            }
        } else {
            // The old wire was an affine function of the pivot bits. Its
            // signed Z constraint becomes the new one-bit translation after H.
            let mut z = BasisIndex::ZERO;
            z.set_bit(q, true);
            for r in &self.rows {
                if r.pauli.x.bit(q) {
                    z.set_bit(r.pivot, true);
                }
            }
            let phase = 2 * parity(&z, witness);
            pivot = Some(self.rows.len());
            self.rows.push(Translation {
                pivot: q,
                pauli: Pauli {
                    x: BasisIndex::ZERO,
                    z,
                    phase,
                },
            });
        }
        for r in &mut self.rows {
            let p = &mut r.pauli;
            let (x, z) = (p.x.bit(q), p.z.bit(q));
            if x && z {
                p.phase ^= 2;
            }
            p.x.set_bit(q, z);
            p.z.set_bit(q, x);
        }
        let i = pivot.unwrap();
        if self.rows[i].pauli.x.bit(q) {
            self.clear_pivot(i);
        } else {
            self.rows.swap_remove(i);
        }
        witness.set_bit(q, high);
        eighths
    }
}
