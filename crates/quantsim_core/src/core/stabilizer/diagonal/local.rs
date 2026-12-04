//! A one-wire unitary preserves the probability of every assignment to the
//! other wires. Within such a pair, only the input occupancy and relative
//! phase affect the output probabilities.
use super::{
    eighth_root, quarter, Angle, Circuit, ExactStabilizerAmplitude, Operation, Phase,
    StabilizerAmplitudes,
};
use crate::{
    types::{Gate, Param},
    BasisIndex,
};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::collections::BTreeMap;

const MAX_CONTROLS: usize = 8;

// Neumaier summation retains a small rotation between large opposite ones.
// Apply both parts as phases: adding the correction back in floating point
// can discard it again at an integer turn.
#[derive(Default, Clone, Copy)]
struct Sum {
    main: f64,
    correction: f64,
}

impl Sum {
    fn add(&mut self, x: f64) {
        let next = self.main + x;
        self.correction += if self.main.abs() >= x.abs() {
            (self.main - next) + x
        } else {
            (x - next) + self.main
        };
        self.main = next;
    }

    fn parts(self) -> [f64; 2] {
        if self.correction == 0.0 {
            return [self.main, 0.0];
        }
        // The two accumulated parts may themselves cancel. Consolidate them
        // before taking trigonometric functions, retaining their rounding error.
        let mut combined = Self {
            main: self.main,
            correction: 0.0,
        };
        combined.add(self.correction);
        [combined.main, combined.correction]
    }
}

#[derive(Default, Clone, Copy)]
pub(super) struct PhaseSum {
    turns: Sum,
    radians: Sum,
}

impl PhaseSum {
    fn add(&mut self, angle: Angle) {
        match angle {
            Angle::Pi(t) => {
                self.turns.add(t % 2.0);
                self.turns.main %= 2.0;
            }
            Angle::Radians(r) => self.radians.add(r),
        }
    }

    fn unit(self) -> Complex64 {
        let [turns, turns_error] = self.turns.parts();
        let [radians, radians_error] = self.radians.parts();
        let mut z = Angle::Pi(turns).unit();
        for a in [
            Angle::Pi(turns_error),
            Angle::Radians(radians),
            Angle::Radians(radians_error),
        ] {
            if !matches!(a, Angle::Pi(0.0) | Angle::Radians(0.0)) {
                z *= a.unit();
            }
        }
        z
    }
}

#[derive(Debug, Clone)]
pub(super) struct LocalGate {
    pub(super) wire: u32,
    matrix: [Complex64; 4],
    controls: smallvec::SmallVec<[u32; MAX_CONTROLS]>,
}

impl LocalGate {
    pub(super) fn recognizes(op: &Operation) -> bool {
        op.qubits.len() == 1
            && match (&op.id, op.params.as_slice()) {
                (Gate::H | Gate::X | Gate::Y | Gate::SqrtX | Gate::SqrtY, []) => true,
                (Gate::Rx | Gate::Ry | Gate::XPow | Gate::YPow, [Param::Scalar(x)]) => {
                    x.is_finite()
                }
                _ => false,
            }
    }

    pub(super) fn decode(circuit: &Circuit, op: &Operation, suffix: &[Phase]) -> Option<Self> {
        if !Self::recognizes(op) {
            return None;
        }
        let wire = op.qubits[0];
        let mut controls = smallvec::SmallVec::new();
        for phase in suffix {
            if let Phase::All(wires, _, _) = phase {
                if wires.contains(&wire) {
                    for &q in wires {
                        if q != wire && !controls.contains(&q) {
                            if controls.len() == MAX_CONTROLS {
                                return None;
                            }
                            controls.push(q);
                        }
                    }
                }
            }
        }
        Some(Self {
            wire,
            matrix: Self::matrix(circuit, op)?,
            controls,
        })
    }

    fn matrix(circuit: &Circuit, op: &Operation) -> Option<[Complex64; 4]> {
        let mut matrix = circuit
            .registry
            .single_qubit_coefficients(op)?
            .map(|z| Complex64::new(z.re.into(), z.im.into()));
        // The registry stores standard unitary entries in f32. Restore the
        // unit length of each column when promoting it to the compact readout.
        for j in 0..2 {
            let norm = (matrix[j].norm_sqr() + matrix[2 + j].norm_sqr()).sqrt();
            if !norm.is_finite() || norm == 0.0 {
                return None;
            }
            matrix[j] /= norm;
            matrix[2 + j] /= norm;
        }
        Some(matrix)
    }

    pub(super) fn append(
        &mut self,
        circuit: &Circuit,
        op: &Operation,
        phase: Option<Phase>,
        pending: &mut [PhaseSum; 2],
    ) -> Option<()> {
        if op.qubits.as_slice() != [self.wire] {
            return None;
        }
        if let Some(phase) = phase {
            match phase {
                Phase::All(_, _, a) => pending[1].add(a),
                Phase::Rz(_, _, a) => {
                    pending[0].add(Angle::Radians(-0.5 * a));
                    pending[1].add(Angle::Radians(0.5 * a));
                }
            }
            return Some(());
        }
        if !Self::recognizes(op) {
            return None;
        }
        self.flush(pending);
        let [a, b, c, d] = Self::matrix(circuit, op)?;
        let [e, f, g, h] = self.matrix;
        self.matrix = [a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h];
        Some(())
    }

    pub(super) fn flush(&mut self, pending: &mut [PhaseSum; 2]) {
        for (row, sum) in self.matrix.chunks_exact_mut(2).zip(pending) {
            let z = std::mem::take(sum).unit();
            row[0] *= z;
            row[1] *= z;
        }
    }

    pub(super) fn working_bytes(&self, wires: usize) -> usize {
        let packed = wires.div_ceil(64) * 8;
        // Cloned support rows, echelon rows (including tree entries), and
        // up to 2^(controls+2) minimum addresses. Rank is at most the width.
        let classes = 1usize << (self.controls.len() + 2).min(wires);
        let row = packed + size_of::<BasisIndex>();
        (2 * row + 64)
            .saturating_mul(wires)
            .saturating_add(row.saturating_mul(classes))
            .saturating_add(size_of::<LocalReadout>() + 2 * packed)
    }

    fn pair(
        &self,
        prefix: &StabilizerAmplitudes,
        suffix: &[Phase],
        index: &BasisIndex,
    ) -> Option<Pair> {
        let q = u64::from(self.wire);
        let mut lo = index.clone();
        lo.set_bit(q, false);
        let mut hi = lo.clone();
        hi.set_bit(q, true);
        let phase = |address| match prefix.exact_amplitude_wide(address) {
            Some(ExactStabilizerAmplitude::Nonzero { phase_quarters, .. }) => {
                Some(Some(phase_quarters))
            }
            Some(ExactStabilizerAmplitude::Zero) => Some(None),
            None => None,
        };
        let [a, b, c, d] = self.matrix;
        let (anchor, quarter, relative_output) = match (phase(&lo)?, phase(&hi)?) {
            (None, None) => (lo, 0, [Complex64::ZERO; 2]),
            (Some(k), None) => (lo, k, [a, c]),
            (None, Some(k)) => (hi, k, [b, d]),
            (Some(k), Some(j)) => {
                // Remove the common phase before adding amplitudes. In
                // particular, unrelated rotations cannot spoil exact H cancellation.
                // Keep authored powers of Z in half turns until after summing.
                // Eight T gates then have phase exactly one. Radians remain
                // independent so tiny physical rotations around that identity survive.
                let mut sum = PhaseSum::default();
                for term in suffix {
                    let angle = match term {
                        Phase::All(wires, _, angle)
                            if wires.contains(&self.wire)
                                && wires.iter().all(|&w| hi.bit(w.into())) =>
                        {
                            *angle
                        }
                        Phase::Rz(w, _, angle) if *w == self.wire => Angle::Radians(*angle),
                        _ => continue,
                    };
                    sum.add(angle);
                }
                let ratio = eighth_root(2 * ((4 + j - k) % 4)) * sum.unit();
                (lo, k, [a + b * ratio, c + d * ratio])
            }
        };
        Some(Pair {
            anchor,
            quarter,
            relative_output,
        })
    }
}

pub(super) struct Pair {
    pub(super) anchor: BasisIndex,
    pub(super) quarter: u8,
    pub(super) relative_output: [Complex64; 2],
}

impl Pair {
    fn probability_one(&self) -> f64 {
        let [p0, p1] = self.relative_output.map(|z| z.norm_sqr());
        p1 / (p0 + p1)
    }
}

#[derive(Debug, Clone)]
pub(super) struct LocalReadout {
    pub(super) gate: LocalGate,
    pub(super) probability_one: f64,
    pub(super) slice: (BasisIndex, BasisIndex),
}

impl LocalReadout {
    pub(super) fn retained_bytes(&self) -> usize {
        size_of::<Self>()
            + (self.slice.0.bits().div_ceil(64) + self.slice.1.bits().div_ceil(64)) as usize * 8
    }

    pub(super) fn input(
        &self,
        prefix: &StabilizerAmplitudes,
        suffix: &[Phase],
        index: &BasisIndex,
    ) -> Option<Pair> {
        self.gate.pair(prefix, suffix, index)
    }

    pub(super) fn resample(
        &self,
        prefix: &StabilizerAmplitudes,
        suffix: &[Phase],
        samples: &mut [BasisIndex],
        seed: u64,
    ) {
        // Draw the exterior with the historical tableau stream. Use a separate
        // stream to draw the conditional result, keeping shot prefixes stable.
        let mut rng = StdRng::seed_from_u64(seed ^ 0xf436_9ce5_cc31_b2a9);
        for address in samples {
            let p1 = self
                .input(prefix, suffix, address)
                .unwrap()
                .probability_one();
            address.set_bit(self.gate.wire.into(), rng.gen::<f64>() < p1);
        }
    }

    pub(super) fn build(gate: LocalGate, prefix: &StabilizerAmplitudes, suffix: &[Phase]) -> Self {
        let q = u64::from(gate.wire);
        let origin = prefix.reference_index_wide();
        // In affine support a one-bit neighbour exists everywhere or nowhere.
        // If it exists, its stabilizer translator is i^k X_q Z^z, so the
        // quarter-phase difference (high minus low) varies by one parity bit.
        let neighbor_phase = |address: &BasisIndex, phase: u8| {
            let high = address.bit(q);
            let mut other = address.clone();
            other.set_bit(q, !high);
            let partner = quarter(prefix, &other)?;
            Some(if high {
                (4 + phase - partner) % 4
            } else {
                (4 + partner - phase) % 4
            })
        };
        let origin_ratio = neighbor_phase(&origin, 0);
        // Split translations by their image on the target bit, diagonal
        // controls, and the stabilizer sign. Null-image translations preserve
        // the probabilities. Store their descending pivots to find the
        // smallest supported address in each equally weighted class.
        let mut image: BTreeMap<u16, (u16, BasisIndex)> = BTreeMap::new();
        let mut kernel: BTreeMap<u64, BasisIndex> = BTreeMap::new();
        let mut least_varied = None;
        for mut row in prefix.support_translations().into_iter().rev() {
            let mut signature = u16::from(row.bit(q));
            for (bit, &w) in gate.controls.iter().enumerate() {
                signature |= u16::from(row.bit(w.into())) << (1 + bit);
            }
            if let Some(base) = origin_ratio {
                let at = &origin ^ &row;
                let ratio = neighbor_phase(&at, quarter(prefix, &at).unwrap()).unwrap();
                signature |= u16::from(ratio != base) << (1 + gate.controls.len());
            }
            while signature != 0 {
                let pivot = signature.ilog2() as u16;
                if let Some((s, x)) = image.get(&pivot) {
                    signature ^= s;
                    row ^= x;
                } else {
                    image.insert(pivot, (signature, row.clone()));
                    break;
                }
            }
            if signature == 0 {
                while row.bits() > 0 {
                    let pivot = row.bits() - 1;
                    if let Some(existing) = kernel.get(&pivot) {
                        row ^= existing;
                    } else {
                        let low = row.trailing_zeros().unwrap();
                        least_varied = Some(least_varied.map_or(low, |v: u64| v.min(low)));
                        kernel.insert(pivot, row);
                        break;
                    }
                }
            }
        }
        // Reduce each image generator once. Their XORs now already have
        // all kernel pivots clear, hence enumerate minimum representatives.
        let reduce = |mut address: BasisIndex| {
            for (&pivot, translation) in kernel.iter().rev() {
                if address.bit(pivot) {
                    address ^= translation;
                }
            }
            address
        };
        let mut reps = vec![reduce(origin)];
        for (_, x) in image.into_values() {
            let x = reduce(x);
            for i in 0..reps.len() {
                reps.push(&reps[i] ^ &x);
            }
        }
        let mut smallest: Option<BasisIndex> = None;
        let mut probability_sum = 0.0;
        for addr in &reps {
            let pair = gate.pair(prefix, suffix, addr).unwrap();
            probability_sum += pair.probability_one();
            for (bit, amplitude) in pair.relative_output.iter().enumerate() {
                if *amplitude == Complex64::ZERO {
                    continue;
                }
                let mut out = addr.clone();
                out.set_bit(q, bit != 0);
                if let Some(first) = &smallest {
                    if let Some(low) = (first ^ &out).trailing_zeros() {
                        least_varied = Some(least_varied.map_or(low, |v| v.min(low)));
                    }
                }
                if smallest.as_ref().is_none_or(|v| out < *v) {
                    smallest = Some(out);
                }
            }
        }
        Self {
            gate,
            probability_one: probability_sum / reps.len() as f64,
            slice: (
                smallest.expect("unitary has supported output"),
                BasisIndex::from(1u8) << least_varied.unwrap_or(0),
            ),
        }
    }
}
