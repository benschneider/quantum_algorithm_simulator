//! With diagonal fixed gates, zero-angle wires remain in |0⟩. Differentiating
//! one such wire creates a separate sector with just that spectator flipped.
use super::super::expectations::VacuumTerm;
use super::diagonal::{phases, Phases};
use super::{Complex64 as C, MpsReversePlan, Step};

// The spectator rows have one complex amplitude per active basis state.
// Each nonzero rotation mixes every row once. The 512-wire sweep measured
// the crossover in this work; the byte bound also limits growth with width.
const MAX_ACTIVE_WIRES: usize = 10;
const MAX_SPECTATOR_ENTRIES: usize = (8 << 20) / std::mem::size_of::<C>();
const MAX_ROTATION_WORK: usize = 16_384;

pub(super) fn fits(wires: usize, distinct: usize, rotations: usize) -> bool {
    if distinct > MAX_ACTIVE_WIRES {
        return false;
    }
    let dimension = 1 << distinct;
    // Preserve the previously supported one- and two-rotation evaluations.
    rotations <= 2
        || (wires <= MAX_SPECTATOR_ENTRIES / dimension
            && rotations <= MAX_ROTATION_WORK / dimension)
}

pub(super) struct ActiveSpace {
    masks: Vec<usize>,
    distinct: usize,
    rotations: usize,
}

impl ActiveSpace {
    pub(super) fn discover(plan: &MpsReversePlan, params: &[f64]) -> Option<Self> {
        let mut masks = vec![0; 2 * plan.sites];
        let mut count = 0;
        let mut rotations = 0;
        for step in &plan.steps {
            if let Step::Rotations(gates) = step {
                for &(index, wire) in gates {
                    if params[index] == 0. {
                        continue;
                    }
                    rotations += 1;
                    if masks[wire.index()] == 0 {
                        if count == MAX_ACTIVE_WIRES {
                            return None;
                        }
                        masks[wire.index()] = 1 << count;
                        count += 1;
                    }
                    if !fits(masks.len(), count, rotations) {
                        return None;
                    }
                }
            }
        }
        Some(Self {
            masks,
            distinct: count,
            rotations,
        })
    }

    // Scalar amplitudes visited by the main reverse sweeps and rotation updates.
    pub(super) fn work(&self, parameters: usize, gates: usize) -> usize {
        let rotation_rows = self.masks.len().saturating_mul(self.rotations);
        rotation_rows
            .saturating_add(parameters)
            .saturating_add(gates)
            .saturating_mul(1 << self.distinct)
    }

    pub(super) fn evaluate(
        &self,
        plan: &MpsReversePlan,
        terms: &[VacuumTerm],
        vacuum_energy: f64,
        params: &[f64],
    ) -> (f64, Vec<f64>) {
        match self.distinct {
            1 => contract::<2>(plan, terms, vacuum_energy, params, &self.masks),
            2 => contract::<4>(plan, terms, vacuum_energy, params, &self.masks),
            3 => contract::<8>(plan, terms, vacuum_energy, params, &self.masks),
            4 => contract::<16>(plan, terms, vacuum_energy, params, &self.masks),
            5 => contract::<32>(plan, terms, vacuum_energy, params, &self.masks),
            6 => contract::<64>(plan, terms, vacuum_energy, params, &self.masks),
            7 => contract::<128>(plan, terms, vacuum_energy, params, &self.masks),
            8 => contract::<256>(plan, terms, vacuum_energy, params, &self.masks),
            9 => contract::<512>(plan, terms, vacuum_energy, params, &self.masks),
            10 => contract::<1024>(plan, terms, vacuum_energy, params, &self.masks),
            _ => unreachable!("at least two nonzero rotations were selected"),
        }
    }
}

fn rotate<const D: usize>(v: &mut [C; D], bit: usize, sin: f64, cos: f64) {
    for low in 0..D {
        if low & bit == 0 {
            let high = low | bit;
            (v[low], v[high]) = (cos * v[low] - sin * v[high], sin * v[low] + cos * v[high]);
        }
    }
}

fn active_phases<const D: usize>(v: &mut [C; D], gate: &Phases, masks: &[usize]) {
    let a = masks[gate.wire];
    let b = gate.pair.map_or(0, |(wire, _, _)| masks[wire]);
    if a | b == 0 {
        return;
    }
    for (i, x) in v.iter_mut().enumerate() {
        if i & a != 0 {
            *x *= gate.single;
        }
        if i & b != 0 {
            let (_, single, joint) = gate.pair.unwrap();
            *x *= single;
            if i & a != 0 {
                *x *= joint;
            }
        }
    }
}

// The last row is ⟨ψ|(H−H00) restricted to the active space. Each earlier
// row is the same bra restricted to one extra occupied spectator wire.
fn observable_rows<const D: usize>(
    terms: &[VacuumTerm],
    ket: &[C; D],
    masks: &[usize],
) -> Vec<[C; D]> {
    let mut rows = vec![[C::ZERO; D]; masks.len() + 1];
    'term: for term in terms {
        let mut flip = 0;
        let mut sign = 0;
        let mut row = masks.len();
        let mut bits = term.flip | term.sign;
        while bits != 0 {
            let offset = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let wire = term.first_wire + offset;
            let mask = masks[wire];
            if term.sign & (1 << offset) != 0 {
                sign |= mask;
            }
            if term.flip & (1 << offset) != 0 {
                if mask == 0 {
                    if row != masks.len() {
                        continue 'term;
                    }
                    row = wire;
                }
                flip |= mask;
            }
        }
        if term.flip == 0 && sign == 0 {
            continue;
        }
        for (i, x) in ket.iter().enumerate() {
            let negative = (i & sign).count_ones() % 2 != 0;
            let value = x.conj() * term.element;
            if term.flip == 0 {
                if negative {
                    rows[row][i] -= 2. * value;
                }
            } else {
                rows[row][i ^ flip] += if negative { -value } else { value };
            }
        }
    }
    rows
}

fn spectator_phase<const D: usize>(row: &mut [C; D], single: C, active_neighbor: usize, joint: C) {
    for (i, value) in row.iter_mut().enumerate() {
        *value *= single;
        if i & active_neighbor != 0 {
            *value *= joint;
        }
    }
}

// Larger active spaces can accumulate hundreds of signed energy contributions.
// Keep the short sums from the one- and two-wire kernels in their original order.
fn sum<const D: usize>(values: impl Iterator<Item = f64>) -> f64 {
    if D <= 4 {
        return values.sum();
    }
    let mut total: f64 = 0.;
    let mut correction = 0.;
    for value in values {
        let next = total + value;
        correction += if total.abs() >= value.abs() {
            (total - next) + value
        } else {
            (value - next) + total
        };
        total = next;
    }
    total + correction
}

fn contract<const D: usize>(
    plan: &MpsReversePlan,
    terms: &[VacuumTerm],
    vacuum_energy: f64,
    params: &[f64],
    masks: &[usize],
) -> (f64, Vec<f64>) {
    let mut ket = [C::ZERO; D];
    ket[0] = C::ONE;
    for step in &plan.steps {
        if let Step::Rotations(gates) = step {
            for &(slot, wire) in gates {
                if params[slot] != 0. {
                    let (s, c) = (0.5 * params[slot]).sin_cos();
                    rotate(&mut ket, masks[wire.index()], s, c);
                }
            }
        } else {
            active_phases(&mut ket, &phases(step), masks);
        }
    }
    let norm = sum::<D>(ket.iter().map(C::norm_sqr));
    let mut rows = observable_rows(terms, &ket, masks);
    let base = masks.len();
    let shift = sum::<D>(rows[base].iter().zip(&ket).map(|(b, k)| (b * k).re)) / norm;
    for (b, k) in rows[base].iter_mut().zip(&ket) {
        *b -= shift * k.conj();
    }

    // All rows share the diagonal phase on the active wires. Keep it factored
    // until a nonzero rotation mixes those amplitudes. The stored ket includes
    // this phase, so it cancels from every spectator derivative.
    let mut phase = [C::ONE; D];
    let mut gradient = vec![0.; params.len()];
    for step in plan.steps.iter().rev() {
        if let Step::Rotations(gates) = step {
            for &(slot, wire) in gates.iter().rev() {
                let wire = wire.index();
                let bit = masks[wire];
                let mut overlap = C::ZERO;
                if bit == 0 {
                    for (r, k) in rows[wire].iter().zip(&ket) {
                        overlap += r * k;
                    }
                } else {
                    // Twice Ry'(θ) is the real skew generator applied after Ry(θ).
                    for i in 0..D {
                        let out = i ^ bit;
                        let value = rows[base][out] * phase[out] * (ket[i] / phase[i]);
                        overlap += if i & bit == 0 { value } else { -value };
                    }
                }
                gradient[slot] = overlap.re / norm;
                if params[slot] != 0. {
                    let (s, c) = (0.5 * params[slot]).sin_cos();
                    for i in 0..D {
                        ket[i] /= phase[i];
                    }
                    rotate(&mut ket, bit, -s, c);
                    for row in &mut rows {
                        for i in 0..D {
                            row[i] *= phase[i];
                        }
                        rotate(row, bit, -s, c);
                    }
                    phase = [C::ONE; D];
                }
            }
        } else {
            let gate = phases(step);
            active_phases(&mut phase, &gate, masks);
            if masks[gate.wire] == 0 {
                let (neighbor, joint) = gate.pair.map_or((0, C::ONE), |(w, _, p)| (masks[w], p));
                spectator_phase(&mut rows[gate.wire], gate.single, neighbor, joint);
            }
            if let Some((w, single, joint)) = gate.pair {
                if masks[w] == 0 {
                    spectator_phase(&mut rows[w], single, masks[gate.wire], joint);
                }
            }
        }
    }
    (plan.constant + vacuum_energy + shift, gradient)
}
