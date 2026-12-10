//! A diagonal suffix changes each supported amplitude's phase while preserving
//! the Clifford prefix's affine support and computational-basis probabilities.
//! A final one-wire unitary mixes just two amplitudes per exterior address.
mod export;
mod local;
mod near_clifford;
pub(in crate::core) use near_clifford::NearClifford;
use super::{
    Circuit, CliffordOperation, ExactStabilizerAmplitude, StabilizerAmplitudes, StabilizerState,
    ValidationError,
};
use crate::core::{
    product_state::z_eigenvalue,
    types::{Gate, Operation, Param, QubitPrep},
};
use crate::{BasisIndex, ScaledAmplitude};
use local::{LocalGate, LocalReadout, PhaseSum};
use num_complex::Complex64;
use std::f64::consts::FRAC_1_SQRT_2;

#[derive(Clone, Copy, Debug)]
enum Angle {
    Pi(f64),
    Radians(f64),
}

impl Angle {
    fn unit(self) -> Complex64 {
        match self {
            Self::Pi(turns) => z_eigenvalue(turns),
            Self::Radians(angle) => Complex64::from_polar(1.0, angle),
        }
    }
}

#[derive(Clone, Debug)]
enum Phase {
    // Multiply only when every listed operand is one.
    All(smallvec::SmallVec<[u32; 3]>, Complex64, Angle),
    // Physical Rz has conjugate half-angle phases on zero and one.
    Rz(u32, Complex64, f64),
}

impl Phase {
    fn decode(op: &Operation) -> Option<Self> {
        // With zero exchange an fSim applies exp(-i phi) only to |11>.
        if let (Gate::FSim, [_, _], [Param::Scalar(0.0), Param::Scalar(phi)]) =
            (&op.id, op.qubits.as_slice(), op.params.as_slice())
        {
            if !phi.is_finite() {
                return None;
            }
            let angle = Angle::Radians(-f64::from(*phi));
            return Some(Self::All(
                op.qubits.iter().copied().collect(),
                angle.unit(),
                angle,
            ));
        }
        let angle = match op.params.as_slice() {
            [] => None,
            [Param::Scalar(x)] if x.is_finite() => Some(f64::from(*x)),
            _ => return None,
        };
        let angle = match (&op.id, op.qubits.as_slice(), angle) {
            (Gate::Z, [_], None) | (Gate::CZ, [_, _], None) | (Gate::CCZ, [_, _, _], None) => {
                Angle::Pi(1.)
            }
            (Gate::SqrtZ, [_], None) => Angle::Pi(0.5),
            (Gate::ZPow, [_], Some(a))
            | (Gate::CZPow, [_, _], Some(a))
            | (Gate::CCZPow, [_, _, _], Some(a)) => Angle::Pi(a),
            (Gate::CRz, [_, _], Some(a)) => Angle::Radians(a),
            (Gate::Rz, [q], Some(a)) => {
                return Some(Self::Rz(*q, Complex64::from_polar(1.0, a / 2.0), a))
            }
            _ => return None,
        };
        Some(Self::All(
            op.qubits.iter().copied().collect(),
            angle.unit(),
            angle,
        ))
    }

    fn at(&self, address: &BasisIndex) -> Complex64 {
        self.at_bits(|q| address.bit(q.into()))
    }

    fn at_bits(&self, bit: impl Fn(u32) -> bool) -> Complex64 {
        match self {
            Self::All(wires, factor, _) if wires.iter().copied().all(&bit) => *factor,
            Self::All(..) => Complex64::ONE,
            Self::Rz(q, high, _) if bit(*q) => *high,
            Self::Rz(_, high, _) => high.conj(),
        }
    }
}

/// Gate diagonal in operand order, first operand in bit zero.
pub(in crate::core) fn gate_diagonal(op: &Operation) -> Option<[Complex64; 8]> {
    let phase = Phase::decode(op)?;
    Some(std::array::from_fn(|word| {
        phase.at_bits(|q| {
            let bit = op.qubits.iter().position(|&wire| wire == q).unwrap();
            word & (1 << bit) != 0
        })
    }))
}

pub(in crate::core) struct DiagonalPlan {
    split_step: usize,
    /// The diagonal suffix, rather than the Clifford prefix, paid for this tableau.
    pub(in crate::core) priced_suffix_join: bool,
    // Clifford operations after the split that commute past the retained suffix.
    moved: Vec<(usize, usize)>,
    suffix: Vec<Phase>,
    local: Option<LocalGate>,
    local_working_bytes: usize,
}

fn plain_clifford(op: &Operation) -> bool {
    op.params.is_empty() && CliffordOperation::decode(op).is_ok()
}

impl DiagonalPlan {
    pub(in crate::core) fn coupler_outside_grouped_phase(op: &Operation) -> bool {
        crate::core::circuit::phase::controlled_quarters(op).is_none()
            && Phase::decode(op).is_some()
    }

    pub(in crate::core) fn candidate(
        circuit: &Circuit,
        depth: usize,
        price_phase_joins: bool,
    ) -> Option<Self> {
        use crate::core::grouped::{may_form_large_group, DENSE_COMPAT_MAX_WIRES};

        let n = circuit.num_qubits;
        if n < 16 {
            return None;
        }
        let columns = &circuit.steps[..depth.min(circuit.steps.len())];
        let split_step = Self::split(columns)?;
        let tableau_bytes = 2 * StabilizerState::packed_payload_bytes(n);
        let min_wires = Self::dense_width(tableau_bytes);
        let (priced_depth, admitted_width) = if may_form_large_group(circuit, split_step, min_wires)
        {
            (split_step, min_wires)
        } else {
            // A later diagonal join can be the first expensive operation. Keep
            // legacy grouped sampling on its supported quarter-turn graphs and
            // on the widths where the dense grouped route is retained.
            let width = min_wires.max(DENSE_COMPAT_MAX_WIRES as u32 + 1);
            if !price_phase_joins
                || n < width as usize
                || !may_form_large_group(circuit, columns.len(), width)
            {
                return None;
            }
            (columns.len(), width)
        };
        let mut plan = Self::compile(circuit, columns, split_step)?;
        plan.priced_suffix_join = priced_depth != split_step;
        let with_suffix = Self::dense_width(tableau_bytes + plan.phase_bytes() as u128);
        (with_suffix <= admitted_width || may_form_large_group(circuit, priced_depth, with_suffix))
            .then_some(plan)
    }

    fn dense_width(bytes: u128) -> u32 {
        // A dense Complex64 factor at this width pays for the compact
        // working storage. Keep the same 1 MiB floor as the observed MPS trial.
        (bytes.max(1 << 20).div_ceil(16) - 1).ilog2() + 1
    }

    fn split(columns: &[Vec<Operation>]) -> Option<usize> {
        if !columns
            .iter()
            .rev()
            .find(|c| !c.is_empty())?
            .iter()
            .any(|op| {
                Phase::decode(op).is_some() || LocalGate::recognizes(op) || plain_clifford(op)
            })
        {
            return None;
        }
        columns
            .iter()
            .position(|c| c.iter().any(|op| !plain_clifford(op)))
    }

    fn compile(circuit: &Circuit, columns: &[Vec<Operation>], split_step: usize) -> Option<Self> {
        // Preserve the representation and seeded stream of an already eligible
        // section. Only look for another legal ordering when that parse fails.
        Self::schedule(circuit, columns, split_step, false)
            .or_else(|| Self::schedule(circuit, columns, split_step, true))
    }

    fn schedule(
        circuit: &Circuit,
        columns: &[Vec<Operation>],
        split_step: usize,
        reorder: bool,
    ) -> Option<Self> {
        let mut suffix = Vec::new();
        let mut moved = Vec::new();
        let mut retained_wires = BasisIndex::ZERO;
        let mut local: Option<LocalGate> = None;
        let mut pending = [PhaseSum::default(); 2];
        // A validated column has disjoint operands. Its remaining Clifford
        // gates can move before the first diagonal without changing the state.
        for (step, i, op) in columns
            .iter()
            .enumerate()
            .skip(split_step)
            .flat_map(|(step, column)| column.iter().enumerate().map(move |(i, op)| (step, i, op)))
        {
            if step == split_step && plain_clifford(op) {
                continue;
            }
            if reorder
                && plain_clifford(op)
                && op.qubits.iter().all(|&q| !retained_wires.bit(q.into()))
            {
                // Operators on disjoint wires commute even if the wires are
                // entangled. Keep moved operations in authored order.
                moved.push((step, i));
                continue;
            }
            let phase = Phase::decode(op);
            if let Some(gate) = &mut local {
                if op.qubits.contains(&gate.wire) {
                    gate.append(circuit, op, phase, &mut pending)?;
                    continue;
                }
            }
            if let Some(phase) = phase {
                suffix.push(phase);
            } else if local.is_none() && (!suffix.is_empty() || reorder) {
                local = Some(LocalGate::decode(circuit, op, &suffix)?);
            } else {
                return None;
            }
            if reorder {
                for &q in &op.qubits {
                    retained_wires.set_bit(q.into(), true);
                }
            }
        }
        if let Some(gate) = &mut local {
            gate.flush(&mut pending);
        }
        Some(Self {
            split_step,
            priced_suffix_join: false,
            moved,
            suffix,
            local_working_bytes: local
                .as_ref()
                .map_or(0, |g| g.working_bytes(circuit.num_qubits)),
            local,
        })
    }

    pub(in crate::core) fn phase_bytes(&self) -> usize {
        (self.suffix.capacity() * size_of::<Phase>())
            .saturating_add(self.moved.capacity() * size_of::<(usize, usize)>())
            .saturating_add(self.local_working_bytes)
    }

    pub(in crate::core) fn execute(
        self,
        circuit: &Circuit,
    ) -> Result<CliffordDiagonalState, ValidationError> {
        let prefix_ops = circuit.steps[..self.split_step]
            .iter()
            .flatten()
            .chain(
                circuit.steps[self.split_step]
                    .iter()
                    .filter(|op| plain_clifford(op)),
            )
            .chain(self.moved.iter().map(|&(step, i)| &circuit.steps[step][i]));
        let (prefix, reference_phase) = physical_clifford(circuit, prefix_ops)?;
        let local = self
            .local
            .map(|gate| Box::new(LocalReadout::build(gate, &prefix, &self.suffix)));
        Ok(CliffordDiagonalState {
            prefix,
            reference_phase,
            suffix: self.suffix,
            local,
        })
    }
}

fn physical_clifford<'a>(
    circuit: &Circuit,
    prefix_ops: impl Iterator<Item = &'a Operation> + Clone,
) -> Result<(StabilizerAmplitudes, Complex64), ValidationError> {
    let mut state = circuit.execute_clifford_prefix(0)?;
    let mut witness = BasisIndex::ZERO;
    // For Plus and Minus preparations, choose the positive |0> branch.
    for (q, prep) in circuit.initial_preps.iter().enumerate() {
        if *prep == Some(QubitPrep::One) {
            witness.set_bit(q as u64, true);
        }
    }
    // Track the physical phase of one occupied address in eighth turns.
    // The tableau alone fixes its smallest supported amplitude to positive real.
    let mut eighths = 0u8;
    let mut remaining_h = prefix_ops.clone().filter(|op| op.id == Gate::H).count();
    let mut branch = None;
    for op in prefix_ops {
        let q = u64::from(op.qubits[0]);
        let b = witness.bit(q);
        if op.id == Gate::H {
            // Construct translated support once at the first H that
            // can interfere. Release it after the last H in the prefix.
            if branch.is_none() && state.z_measurement_varies(q as usize) {
                branch = Some(super::tableau::Branch::new(&state));
            }
            if let Some(branch) = &mut branch {
                eighths += branch.hadamard(q, &mut witness);
            } else {
                witness.set_bit(q, false);
            }
            remaining_h -= 1;
            if remaining_h == 0 {
                branch = None;
            }
        } else if let Some(branch) = &mut branch {
            branch.monomial(op);
        }
        match op.id {
            Gate::X | Gate::Y => {
                if op.id == Gate::Y {
                    eighths += if b { 6 } else { 2 };
                }
                witness.set_bit(q, !b);
            }
            Gate::Z if b => eighths += 4,
            Gate::SqrtZ if b => eighths += 2,
            Gate::CZ if b && witness.bit(op.qubits[1].into()) => eighths += 4,
            Gate::CX if b => {
                let t = u64::from(op.qubits[1]);
                witness.set_bit(t, !witness.bit(t));
            }
            _ => {}
        }
        eighths %= 8;
        CliffordOperation::decode(op).unwrap().apply(&mut state);
    }
    let prefix = state.into_amplitude_view();
    let reference_phase = eighth_root(eighths + 8 - 2 * quarter(&prefix, &witness).unwrap());
    Ok((prefix, reference_phase))
}

fn quarter(view: &StabilizerAmplitudes, index: &BasisIndex) -> Option<u8> {
    match view.exact_amplitude_wide(index)? {
        ExactStabilizerAmplitude::Zero => None,
        ExactStabilizerAmplitude::Nonzero { phase_quarters, .. } => Some(phase_quarters),
    }
}

fn eighth_root(eighths: u8) -> Complex64 {
    let quarter = match eighths / 2 % 4 {
        0 => Complex64::ONE,
        1 => Complex64::I,
        2 => -Complex64::ONE,
        _ => -Complex64::I,
    };
    if eighths & 1 == 0 {
        quarter
    } else {
        quarter * Complex64::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2)
    }
}

/// Computational-basis readout of a Clifford preparation and a terminal
/// diagonal unitary, optionally followed by a one-wire change of basis.
/// Amplitudes include the authored global phase.
#[derive(Debug, Clone)]
pub struct CliffordDiagonalState {
    prefix: StabilizerAmplitudes,
    reference_phase: Complex64,
    suffix: Vec<Phase>,
    local: Option<Box<LocalReadout>>,
}

impl CliffordDiagonalState {
    /// Physical-phase index for an already validated, entirely Clifford prefix.
    pub(in crate::core) fn from_clifford(
        circuit: &Circuit,
        depth: usize,
    ) -> Result<Self, ValidationError> {
        let (prefix, reference_phase) =
            physical_clifford(circuit, circuit.steps.iter().take(depth).flatten())?;
        Ok(Self {
            prefix,
            reference_phase,
            suffix: Vec::new(),
            local: None,
        })
    }

    /// Whether the final readout mixes pairs of amplitudes on one wire.
    pub fn has_terminal_basis_change(&self) -> bool {
        self.local.is_some()
    }
    /// Retained storage for the diagonal operators and local readout, excluding the index.
    pub fn diagonal_phase_bytes(&self) -> usize {
        self.suffix.capacity() * size_of::<Phase>()
            + self.local.as_ref().map_or(0, |gate| gate.retained_bytes())
    }
    fn phase(&self, index: &BasisIndex) -> Complex64 {
        self.suffix
            .iter()
            .fold(self.reference_phase, |phase, op| phase * op.at(index))
    }
    pub fn scaled_amplitude_wide(&self, index: &BasisIndex) -> Option<ScaledAmplitude> {
        if let Some(local) = &self.local {
            let input = local.input(&self.prefix, &self.suffix, index)?;
            let numerator = input.relative_output[usize::from(index.bit(local.gate.wire.into()))];
            return Some(ScaledAmplitude::from_half_power(
                numerator * eighth_root(input.quarter * 2) * self.phase(&input.anchor),
                self.prefix.support_rank(),
            ));
        }
        Some(match self.prefix.exact_amplitude_wide(index)? {
            ExactStabilizerAmplitude::Zero => ScaledAmplitude::ZERO,
            ExactStabilizerAmplitude::Nonzero {
                phase_quarters,
                support_rank,
            } => ScaledAmplitude::from_half_power(
                eighth_root(phase_quarters * 2) * self.phase(index),
                support_rank,
            ),
        })
    }
    pub fn amplitude_wide(&self, index: &BasisIndex) -> Option<Complex64> {
        self.scaled_amplitude_wide(index)
            .map(ScaledAmplitude::to_complex64)
    }
    pub fn amplitude(&self, index: u128) -> Option<Complex64> {
        self.amplitude_wide(&index.into())
    }
    pub fn probability_one(&self, wire: usize) -> Option<f32> {
        if let Some(local) = &self.local {
            if wire == local.gate.wire as usize {
                return Some(local.probability_one as f32);
            }
        }
        self.prefix.probability_one(wire)
    }
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        let mut samples = self.prefix.sample_wide(shots, seed);
        if let Some(local) = &self.local {
            local.resample(&self.prefix, &self.suffix, &mut samples, seed);
        }
        samples
    }
    pub fn sample(&self, shots: u32, seed: u64) -> Vec<u128> {
        if self.local.is_none() {
            return self.prefix.sample(shots, seed);
        }
        assert!(
            self.prefix.probability_one(128).is_none(),
            "use sample_wide for registers wider than 128 wires"
        );
        self.sample_wide(shots, seed)
            .into_iter()
            .map(|x| u128::try_from(x).unwrap())
            .collect()
    }
    pub fn basis_slice_wide(&self) -> (BasisIndex, BasisIndex) {
        self.local.as_ref().map_or_else(
            || self.prefix.basis_slice_wide(),
            |local| local.slice.clone(),
        )
    }
    pub fn reference_phase(&self) -> Complex64 {
        if let Some(local) = &self.local {
            let z = self
                .scaled_amplitude_wide(&local.slice.0)
                .unwrap()
                .mantissa();
            return z / z.norm();
        }
        self.phase(&self.prefix.reference_index_wide())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::compact::{CompactMethod, CompactState};
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn gate(id: Gate, wires: &[u32], params: &[f32]) -> Operation {
        Operation::new(id, wires.to_vec(), params.to_vec())
    }

    fn assert_bulk_matches_scalar(view: &CliffordDiagonalState, wires: usize) {
        let bytes = (1 << wires) * size_of::<num_complex::Complex32>();
        assert!(view.export_dense_f32(bytes - 1).is_err());
        let exported = view.export_dense_f32(bytes).unwrap();
        assert_eq!(exported.len(), 1 << wires);
        for (address, actual) in exported.into_iter().enumerate() {
            let z = view.amplitude(address as u128).unwrap();
            assert_eq!(
                actual.re.to_bits(),
                (z.re as f32).to_bits(),
                "real[{address}]"
            );
            assert_eq!(
                actual.im.to_bits(),
                (z.im as f32).to_bits(),
                "imag[{address}]"
            );
        }
    }

    #[test]
    fn bulk_export_covers_singleton_support_and_a_terminal_mixer() {
        let mut c = Circuit::new(4);
        c.steps.push(vec![gate(Gate::X, &[2], &[])]);
        c.steps.push(vec![gate(Gate::ZPow, &[2], &[0.25])]);
        for mix in [false, true] {
            if mix {
                c.steps.push(vec![gate(Gate::H, &[2], &[])]);
            }
            let view = DiagonalPlan::compile(&c, &c.steps, 1)
                .unwrap()
                .execute(&c)
                .unwrap();
            assert_bulk_matches_scalar(&view, 4);
        }
    }

    #[test]
    fn uncached_bulk_export_preserves_authored_phase_order() {
        let mut c = Circuit::new(9);
        c.steps
            .push((0..9).map(|wire| gate(Gate::H, &[wire], &[])).collect());
        c.steps.push(vec![gate(Gate::CZ, &[0, 8], &[])]);
        for wire in 0..9 {
            c.steps.push(vec![gate(Gate::ZPow, &[wire], &[0.25])]);
        }
        let view = DiagonalPlan::compile(&c, &c.steps, 2)
            .unwrap()
            .execute(&c)
            .unwrap();
        assert_bulk_matches_scalar(&view, 9);
    }

    #[test]
    fn same_wire_diagonal_run_preserves_exact_and_near_cancellation() {
        for power in [0.0, 1e-24] {
            let mut c = Circuit::new(2);
            c.steps.push(vec![gate(Gate::ZPow, &[1], &[0.25])]);
            c.steps.push(vec![gate(Gate::H, &[0], &[])]);
            for _ in 0..4 {
                c.steps.push(vec![gate(Gate::ZPow, &[0], &[0.25])]);
            }
            c.steps.push(vec![gate(Gate::ZPow, &[0], &[power])]);
            for _ in 0..4 {
                c.steps.push(vec![gate(Gate::ZPow, &[0], &[0.25])]);
            }
            c.steps.push(vec![gate(Gate::H, &[0], &[])]);
            let view = DiagonalPlan::compile(&c, &c.steps, 0)
                .unwrap()
                .execute(&c)
                .unwrap();
            let amplitude = view.amplitude(1).unwrap();
            if power == 0.0 {
                assert_eq!(amplitude, Complex64::ZERO);
            } else {
                let expected = -std::f64::consts::PI * f64::from(power) / 2.0;
                assert!((amplitude.im / expected - 1.0).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn scrambled_cliffords_and_mixed_suffix_preserve_physical_amplitudes() {
        let mut rng = StdRng::seed_from_u64(0xecc0);
        for _ in 0..64 {
            let n = 5;
            let mut c = Circuit::new(n);
            for q in 0..n {
                c.initial_preps[q] = Some(
                    [
                        QubitPrep::One,
                        QubitPrep::Zero,
                        QubitPrep::Plus,
                        QubitPrep::Minus,
                    ][rng.gen_range(0..4)],
                );
            }
            for _ in 0..40 {
                let q = rng.gen_range(0..5);
                let r = (q + rng.gen_range(1..5)) % 5;
                let op = match rng.gen_range(0..8) {
                    0 | 1 => gate(Gate::H, &[q], &[]),
                    2 => gate(Gate::X, &[q], &[]),
                    3 => gate(Gate::Y, &[q], &[]),
                    4 => gate(Gate::Z, &[q], &[]),
                    5 => gate(Gate::SqrtZ, &[q], &[]),
                    6 => gate(Gate::CX, &[q, r], &[]),
                    _ => gate(Gate::CZ, &[q, r], &[]),
                };
                c.steps.push(vec![op]);
            }
            // The H may move before the diagonal in the same checked column.
            c.steps.push(vec![
                gate(Gate::ZPow, &[0], &[0.25]),
                gate(Gate::H, &[1], &[]),
            ]);
            for op in [
                gate(Gate::Rz, &[1], &[-1.3]),
                gate(Gate::CRz, &[3, 4], &[0.23]),
                gate(Gate::CZPow, &[2, 0], &[-0.125]),
                gate(Gate::CCZPow, &[0, 1, 4], &[0.7]),
                gate(Gate::CCZ, &[2, 3, 4], &[]),
                gate(Gate::SqrtZ, &[1], &[]),
                gate(Gate::Z, &[3], &[]),
                gate(Gate::CZ, &[4, 1], &[]),
            ] {
                c.steps.push(vec![op]);
            }
            let view = DiagonalPlan::compile(&c, &c.steps, DiagonalPlan::split(&c.steps).unwrap())
                .unwrap()
                .execute(&c)
                .unwrap();
            let dense = c.run(&Default::default());
            assert_bulk_matches_scalar(&view, n);
            assert!(dense.diagnostics.is_empty());
            let amplitudes = dense.final_state_vector.unwrap();
            for (i, z) in amplitudes.iter().enumerate() {
                let expected = Complex64::new(z.re.into(), z.im.into());
                assert!((view.amplitude(i as u128).unwrap() - expected).norm() < 2e-6);
            }
            for q in 0..n {
                let want: f32 = amplitudes
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| i & (1 << q) != 0)
                    .map(|(_, z)| z.norm_sqr())
                    .sum();
                assert!((view.probability_one(q).unwrap() - want).abs() < 3e-6);
            }
            let origin = view.basis_slice_wide().0;
            let z = view.amplitude_wide(&origin).unwrap();
            assert!((view.reference_phase() - z / z.norm()).norm() < 1e-12);
        }
    }

    #[test]
    fn supported_wide_phases_survive_binary64_underflow() {
        let n = 2160;
        let mut c = Circuit::new(n);
        c.initial_preps.fill(Some(QubitPrep::Plus));
        for q in 1..n as u32 {
            c.steps.push(vec![gate(Gate::CZ, &[0, q], &[])]);
        }
        c.steps.push(vec![gate(Gate::ZPow, &[0], &[0.25])]);
        let CompactState::CliffordDiagonal(view) = c.run_compact_prefix(c.steps.len()).unwrap()
        else {
            panic!("expected a diagonal suffix on the wide Clifford star")
        };
        let ones = (BasisIndex::from(1u8) << n) - 1u8;
        assert_eq!(view.amplitude_wide(&ones), Some(Complex64::ZERO));
        let scaled = view.scaled_amplitude_wide(&ones).unwrap();
        assert!((scaled.log2_probability() + n as f64).abs() < 1e-12);
        let phase = scaled.mantissa() / scaled.mantissa().norm();
        assert!((phase + Complex64::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2)).norm() < 1e-14);
    }

    #[test]
    fn edited_phase_couplings_price_the_entire_connected_suffix() {
        let n = 29;
        let phi = 0.61_f32;
        let mut c = Circuit::new(n);
        c.steps
            .push((0..n as u32).map(|q| gate(Gate::H, &[q], &[])).collect());
        c.steps.push(vec![gate(Gate::ZPow, &[0], &[0.25])]);
        c.steps.push(vec![gate(Gate::FSim, &[0, 1], &[-0.0, phi])]);
        for q in 2..n as u32 {
            c.steps.push(vec![gate(Gate::CZ, &[1, q], &[])]);
        }
        c.steps.push(vec![gate(Gate::H, &[0], &[])]);
        let run = |c: &Circuit| {
            let plan = c.plan_compact_prefix(c.steps.len()).unwrap();
            assert_eq!(plan.method(), CompactMethod::CliffordDiagonal);
            let CompactState::CliffordDiagonal(state) =
                plan.execute_with_budget(Some(8 << 20)).unwrap()
            else {
                panic!("expected certified phase evolution")
            };
            state
        };
        let state = run(&c);
        c.steps[2][0] = gate(Gate::CRz, &[1, 0], &[-phi]);
        let equivalent = run(&c);
        for x in [0u128, 1, 2, 3, 0x123456, (1 << n) - 1] {
            let neighbor = x & 2 != 0;
            let sign = if neighbor && (x >> 2).count_ones() % 2 == 1 {
                -1.
            } else {
                1.
            };
            let angle = std::f64::consts::FRAC_PI_4 - if neighbor { f64::from(phi) } else { 0. };
            let mix = Complex64::from_polar(if x & 1 == 0 { 1. } else { -1. }, angle);
            let scale = 2_f64.powf(-0.5 * (n + 1) as f64);
            let expected = (Complex64::ONE + mix) * (sign * scale);
            for candidate in [&state, &equivalent] {
                assert!((candidate.amplitude(x).unwrap() - expected).norm() < 1e-12 * scale);
            }
        }
        let expected =
            0.5 - 0.25 * (FRAC_1_SQRT_2 + (std::f64::consts::FRAC_PI_4 - f64::from(phi)).cos());
        for q in 0..n {
            let p = if q == 0 { expected } else { 0.5 };
            assert!((f64::from(state.probability_one(q).unwrap()) - p).abs() < 1e-7);
        }
        assert_eq!(state.sample(512, 311), equivalent.sample(512, 311));
        c.steps[2][0] = gate(Gate::FSim, &[0, 1], &[1e-10, phi]);
        assert_ne!(
            c.plan_compact_prefix(c.steps.len()).unwrap().method(),
            CompactMethod::CliffordDiagonal
        );
    }

    #[test]
    fn spectator_wires_do_not_justify_a_large_tableau() {
        // Sixteen active long-range wires make a 1 MiB dense factor. Adding
        // idle wires makes a full 4,096-wire tableau substantially larger.
        for (n, allowed) in [(16, true), (4096, false)] {
            let mut c = Circuit::new(n);
            c.steps.push(vec![gate(Gate::H, &[0], &[])]);
            for q in 1..16 {
                c.steps.push(vec![gate(Gate::CX, &[0, q], &[])]);
            }
            c.steps.push(vec![gate(Gate::ZPow, &[1], &[0.25])]);
            let plan = c.plan_compact_prefix(c.steps.len()).unwrap();
            assert_eq!(plan.method() == CompactMethod::CliffordDiagonal, allowed);
        }
    }

    #[test]
    fn wide_route_is_prefix_local_and_preserves_the_clifford_seed_stream() {
        let mut c = Circuit::new(141);
        c.steps.push(vec![gate(Gate::H, &[140], &[])]);
        for q in 0..140 {
            c.steps.push(vec![gate(Gate::CX, &[140, q], &[])]);
        }
        let prefix = c.steps.len();
        c.steps.push(vec![gate(Gate::ZPow, &[137], &[0.25])]);
        assert_eq!(
            c.plan_compact_prefix(prefix).unwrap().method(),
            CompactMethod::Stabilizer
        );
        let CompactState::CliffordDiagonal(view) = c.run_compact_prefix(prefix + 1).unwrap() else {
            panic!("expected diagonal suffix")
        };
        let cliff = c
            .run_stabilizer_prefix(prefix)
            .unwrap()
            .into_amplitude_view();
        assert!(view.export_dense_f32(usize::MAX).is_err());
        for seed in [0, 1, 27, 98] {
            assert_eq!(view.sample_wide(67, seed), cliff.sample_wide(67, seed));
        }
        let ones = (BasisIndex::from(1u8) << 141) - 1u8;
        assert!((view.amplitude_wide(&ones).unwrap() - Complex64::new(0.5, 0.5)).norm() < 1e-14);
        assert_eq!(view.amplitude(1).unwrap(), Complex64::ZERO);
        assert!(view
            .amplitude_wide(&(BasisIndex::from(1u8) << 141))
            .is_none());
        c.steps.push(vec![gate(Gate::H, &[0], &[])]);
        assert_eq!(
            c.plan_compact_prefix(prefix + 2).unwrap().method(),
            CompactMethod::CliffordDiagonal
        );
        let mut invalid = gate(Gate::ZPow, &[0], &[0.25]);
        invalid.matrix = c.registry.eval(&Gate::X, &[], &[0]).map(Box::new);
        c.steps[prefix] = vec![invalid];
        assert!(c.plan_compact_prefix(prefix + 1).is_err());
    }
}
