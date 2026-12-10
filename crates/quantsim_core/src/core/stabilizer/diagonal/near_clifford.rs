//! A Clifford backbone transports each intervening Pauli rotation to an
//! output Pauli. All branches then share one physical-phase tableau index.
use super::{
    eighth_root, physical_clifford, quarter, Circuit, Complex64, Gate, Operation, Param,
    ScaledAmplitude, StabilizerAmplitudes, StabilizerState,
};
use crate::{
    core::{
        grouped::may_form_large_group,
        pauli_response::{output_paulis, Gate as FrameGate, Pauli},
        product_state::z_eigenvalue,
    },
    BasisIndex,
};

struct Term {
    flip: BasisIndex,
    sign: BasisIndex,
    weight: Complex64,
}

pub(in crate::core) struct NearClifford {
    state: StabilizerAmplitudes,
    terms: Vec<Term>,
}

// Each accepted non-Clifford rotation can double the number of readout terms.
const MAX_ROTATIONS: usize = 8;
const MAX_GATES: usize = 1 << 16;

#[derive(Default)]
struct Expansion {
    gates: Vec<FrameGate>,
    weights: Vec<(Complex64, Complex64)>,
}

impl Expansion {
    fn accept(&mut self, op: &Operation) -> Option<()> {
        use FrameGate as F;
        if op.matrix.is_some() || self.gates.len() + 8 > MAX_GATES {
            return None;
        }
        match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
            (id, &[a, b], []) => {
                let (a, b) = (a as usize, b as usize);
                match id {
                    Gate::CX => self.gates.push(F::Cx(a, b)),
                    Gate::CZ => self.gates.push(F::Cz(a, b)),
                    Gate::SWAP => self.gates.extend([F::Cx(a, b), F::Cx(b, a), F::Cx(a, b)]),
                    _ => return None,
                }
            }
            (id, &[wire], params) => {
                let q = wire as usize;
                let (axis, power, radians) = match (id, params) {
                    (Gate::H, []) => {
                        self.gates.push(F::H(q));
                        return Some(());
                    }
                    (Gate::X, []) => (Pauli::X, 1., false),
                    (Gate::Y, []) => (Pauli::Y, 1., false),
                    (Gate::Z, []) => (Pauli::Z, 1., false),
                    (Gate::SqrtX, []) => (Pauli::X, 0.5, false),
                    (Gate::SqrtY, []) => (Pauli::Y, 0.5, false),
                    (Gate::SqrtZ, []) => (Pauli::Z, 0.5, false),
                    (
                        Gate::XPow | Gate::YPow | Gate::ZPow | Gate::Rx | Gate::Ry | Gate::Rz,
                        [Param::Scalar(p)],
                    ) if p.is_finite() => (
                        match id {
                            Gate::Rx | Gate::XPow => Pauli::X,
                            Gate::Ry | Gate::YPow => Pauli::Y,
                            _ => Pauli::Z,
                        },
                        f64::from(*p),
                        matches!(id, Gate::Rx | Gate::Ry | Gate::Rz),
                    ),
                    _ => return None,
                };
                if power == 0. {
                    return Some(());
                }
                if !radians && (2. * power).fract() == 0. {
                    self.quarter_turn(q, axis, (2. * power).rem_euclid(4.) as u8);
                } else {
                    if self.weights.len() >= MAX_ROTATIONS {
                        return None;
                    }
                    let weights = if radians {
                        let (s, c) = (power * 0.5).sin_cos();
                        (Complex64::new(c, 0.), Complex64::new(0., -s))
                    } else {
                        let z = z_eigenvalue(power);
                        ((Complex64::ONE + z) * 0.5, (Complex64::ONE - z) * 0.5)
                    };
                    self.gates.push(F::Rotate {
                        string: vec![(q, axis)],
                        slot: self.weights.len(),
                        scale: 1.,
                    });
                    self.weights.push(weights);
                }
            }
            _ => return None,
        }
        Some(())
    }

    fn quarter_turn(&mut self, q: usize, axis: Pauli, turns: u8) {
        use FrameGate as F;
        if turns == 0 {
            return;
        }
        if turns == 2 {
            self.gates.push(match axis {
                Pauli::X => F::X(q),
                Pauli::Y => F::Y(q),
                Pauli::Z => F::Z(q),
            });
            return;
        }
        // S H conjugates Z to Y. S† is represented by Z S.
        if axis == Pauli::Y {
            self.gates.extend([F::Z(q), F::S(q)]);
        }
        if axis != Pauli::Z {
            self.gates.push(F::H(q));
        }
        if turns == 3 {
            self.gates.push(F::Z(q));
        }
        self.gates.push(F::S(q));
        if axis != Pauli::Z {
            self.gates.push(F::H(q));
        }
        if axis == Pauli::Y {
            self.gates.push(F::S(q));
        }
    }
}

impl NearClifford {
    /// Called after input and columns have passed compact validation.
    pub(in crate::core) fn candidate(c: &Circuit, depth: usize) -> Option<Self> {
        let n = c.num_qubits;
        if n < 16 || StabilizerState::packed_payload_bytes(n) * 4 > 32 << 20 {
            return None;
        }
        let mut plan = Expansion::default();
        for op in c.steps.iter().take(depth).flatten() {
            plan.accept(op)?;
        }
        if !may_form_large_group(c, depth, 16) {
            return None;
        }
        Self::build(c, plan)
    }

    fn build(c: &Circuit, mut plan: Expansion) -> Option<Self> {
        use FrameGate as F;
        let bones: Vec<_> = plan
            .gates
            .iter()
            .filter_map(|gate| {
                let (id, qubits) = match *gate {
                    F::H(q) => (Gate::H, vec![q as u32]),
                    F::X(q) => (Gate::X, vec![q as u32]),
                    F::Y(q) => (Gate::Y, vec![q as u32]),
                    F::Z(q) => (Gate::Z, vec![q as u32]),
                    F::S(q) => (Gate::SqrtZ, vec![q as u32]),
                    F::Cx(a, b) => (Gate::CX, vec![a as u32, b as u32]),
                    F::Cz(a, b) => (Gate::CZ, vec![a as u32, b as u32]),
                    F::Rotate { .. } => return None,
                    _ => unreachable!("normalized backbone"),
                };
                Some(Operation::new(id, qubits, vec![]))
            })
            .collect();
        let (state, phase) = physical_clifford(c, bones.iter()).ok()?;
        let mut terms = vec![Term {
            flip: BasisIndex::ZERO,
            sign: BasisIndex::ZERO,
            weight: phase,
        }];
        if !plan.weights.is_empty() {
            plan.gates.reverse();
            for gate in &mut plan.gates {
                if let F::S(q) = *gate {
                    *gate = F::Sdg(q);
                }
            }
            let masks = output_paulis(c.num_qubits, &plan.gates, plan.weights.len())?;
            for ((x, z, p), (a, b)) in masks.into_iter().zip(plan.weights) {
                for i in 0..terms.len() {
                    let t = &terms[i];
                    let negative = (&z & &t.flip).count_ones() & 1 != 0;
                    let w = t.weight * b * eighth_root((2 * p) as u8);
                    let branch = Term {
                        flip: &x ^ &t.flip,
                        sign: &z ^ &t.sign,
                        weight: if negative { -w } else { w },
                    };
                    terms[i].weight *= a;
                    terms.push(branch);
                }
            }
        }
        Some(Self { state, terms })
    }

    pub(in crate::core) fn scaled(&self, output: &BasisIndex) -> ScaledAmplitude {
        let mut sum = Complex64::ZERO;
        for t in &self.terms {
            let input = output ^ &t.flip;
            if let Some(p) = quarter(&self.state, &input) {
                let negative = (&input & &t.sign).count_ones() & 1 != 0;
                sum += t.weight * eighth_root(2 * p + u8::from(negative) * 4);
            }
        }
        ScaledAmplitude::from_half_power(sum, self.state.support_rank())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::types::QubitPrep;

    #[test]
    fn complex_amplitudes_match_dense_after_each_rotation_and_clifford() {
        let mut circuit = Circuit::new(4);
        circuit.initial_preps = vec![
            Some(QubitPrep::Minus),
            Some(QubitPrep::One),
            None,
            Some(QubitPrep::Plus),
        ];
        use Gate::*;
        let gates: &[(Gate, &[u32], Option<f32>)] = &[
            (Y, &[0], None),
            (CX, &[0, 2], None),
            (Ry, &[1], Some(-0.49)),
            (SWAP, &[1, 2], None),
            (Rx, &[2], Some(0.71)),
            (SqrtY, &[0], None),
            (CZ, &[0, 2], None),
            (YPow, &[0], Some(-0.5)),
            (ZPow, &[2], Some(0.28)),
            (H, &[2], None),
            (XPow, &[2], Some(-0.31)),
            (SqrtX, &[1], None),
            (CX, &[3, 1], None),
            (Rz, &[3], Some(0.23)),
            (YPow, &[3], Some(0.43)),
        ];
        for (id, wires, value) in gates {
            circuit.steps.push(vec![Operation::new(
                id.clone(),
                wires.to_vec(),
                value.iter().copied().collect(),
            )]);
            let mut expansion = Expansion::default();
            for op in circuit.steps.iter().flatten() {
                expansion.accept(op).unwrap();
            }
            let view = NearClifford::build(&circuit, expansion).unwrap();
            let dense = circuit
                .run_readout_prefix(circuit.steps.len())
                .final_state_vector
                .unwrap();
            for (i, amp) in dense.iter().enumerate() {
                let expected = Complex64::new(amp.re as f64, amp.im as f64);
                let actual = view.scaled(&BasisIndex::from(i)).to_complex64();
                assert!(
                    (actual - expected).norm() < 2e-6,
                    "step {} word {i}: {actual} vs {expected}",
                    circuit.steps.len()
                );
            }
        }
    }

    #[test]
    fn scaled_readout_preserves_phase_below_binary64_range() {
        let mut circuit = Circuit::new(2160);
        circuit.initial_preps.fill(Some(QubitPrep::Plus));
        let angle = 0.5_f32;
        let mut expansion = Expansion::default();
        expansion
            .accept(&Operation::new(Gate::Rz, vec![2159], vec![angle]))
            .unwrap();
        let view = NearClifford::build(&circuit, expansion).unwrap();
        for high in [false, true] {
            let mut word = BasisIndex::ZERO;
            word.set_bit(2159, high);
            let value = view.scaled(&word);
            let phase = if high { 0.25 } else { -0.25 };
            let expected = Complex64::from_polar(1., phase);
            let normalized = value.mantissa() * 2f64.powi((value.exponent2() + 1080) as i32);
            assert!((normalized - expected).norm() < 1e-14);
            assert_eq!(value.to_complex64(), Complex64::ZERO);
        }
    }

    #[test]
    fn rounded_radian_angles_count_towards_the_expansion_limit() {
        let op = Operation::new(Gate::Rz, vec![0], vec![std::f32::consts::FRAC_PI_2]);
        let mut expansion = Expansion::default();
        for _ in 0..MAX_ROTATIONS {
            expansion.accept(&op).unwrap();
        }
        assert_eq!(expansion.weights.len(), MAX_ROTATIONS);
        assert!(expansion.accept(&op).is_none());
        assert!(expansion
            .accept(&Operation::new(
                Gate::FSim,
                vec![0, 1],
                vec![0., std::f32::consts::PI]
            ))
            .is_none());
    }
}
