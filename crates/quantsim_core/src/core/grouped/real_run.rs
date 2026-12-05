//! Temporary contiguous real values within a joined factor's allocation.
//! Only the active run owns the packed interpretation. Its slot cannot be
//! moved or split until finish restores the ordinary complex layout.
//! Watching and Complex use append order, which survives slot movement.
use super::dense;
use super::{
    dense_pair_operands, mass, split, Complex64, FactorState, Gate, GateMatrix, GateRegistry,
    GroupedState, Operation, DENSE_FACTOR_WIRES, MIN_PROBE_WIRES,
};
use crate::core::engine::QuantumState;

// Wait for a sustained run to amortize the scan, pack and expansion.
const WARMUP: usize = 8;

#[derive(Default)]
pub(super) enum Run {
    #[default]
    Idle,
    Watching(usize, usize),
    Complex(usize),
    Packed(usize),
}

// num_complex::Complex<f64> is repr(C) with two adjacent f64 fields.
fn components(values: &mut [Complex64]) -> &mut [f64] {
    const {
        assert!(size_of::<Complex64>() == 2 * size_of::<f64>());
        assert!(align_of::<Complex64>() == align_of::<f64>());
        assert!(std::mem::offset_of!(Complex64, re) == 0);
        assert!(std::mem::offset_of!(Complex64, im) == size_of::<f64>());
    }
    // SAFETY: Both fields have f64 size and alignment, with no padding.
    // The input slice is initialized, exclusive, and covers exactly twice
    // as many f64s. The borrow cannot outlive it. Every f64 bit pattern
    // remains valid in either field when the original borrow resumes.
    unsafe { std::slice::from_raw_parts_mut(values.as_mut_ptr().cast(), values.len() * 2) }
}

// Small factors restore +0 after each gate. Within a packed H/Ry/CX
// run, changing a zero sign can only affect other zero signs: coefficients
// are finite and pending divisors are positive. Squared magnitudes agree.
// Restore the original bits on observation, before dividing by a pending
// norm (which can itself underflow to a signed zero). Large factors retain
// signed zeros throughout.
#[inline]
fn observed(value: f64, len: usize) -> f64 {
    if len < 1 << DENSE_FACTOR_WIRES {
        value + 0.
    } else {
        value
    }
}

impl Run {
    pub(super) fn finish(&mut self, state: &mut GroupedState) {
        if let Self::Packed(slot) = *self {
            let FactorState::Group(v) = &mut state.factors[slot].state else {
                unreachable!()
            };
            let x = components(v);
            for i in (0..x.len() / 2).rev() {
                x[2 * i] = observed(x[i], x.len() / 2);
                x[2 * i + 1] = 0.0;
            }
        }
        *self = Self::Idle;
    }

    pub(super) fn apply(
        &mut self,
        state: &mut GroupedState,
        op: &Operation,
        registry: &GateRegistry,
        pending: &mut Option<(usize, f64)>,
        tiles: &mut dense::GateTiles,
    ) -> Result<bool, String> {
        // SWAP only relabels wires in place. It neither changes the
        // buffers nor consumes the pending divisor.
        if op.id == Gate::SWAP {
            return Ok(false);
        }
        let Some((t, ctrl)) =
            dense_pair_operands(op).filter(|_| matches!(op.id, Gate::H | Gate::Ry | Gate::CX))
        else {
            self.finish(state);
            return Ok(false);
        };
        let slot = state.factor_index(t);
        let f = &state.factors[slot];
        let width = f.wires.len();
        if width < MIN_PROBE_WIRES || ctrl.is_some_and(|q| state.factor_index(q) != slot) {
            self.finish(state);
            return Ok(false);
        }
        let order = f.order;
        match *self {
            Self::Packed(s) if s == slot => {}
            Self::Complex(o) if o == order => return Ok(false),
            Self::Watching(o, n) if o == order && n < WARMUP => {
                *self = Self::Watching(o, n + 1);
                return Ok(false);
            }
            Self::Watching(o, _) if o == order => {
                let FactorState::Group(v) = &mut state.factors[slot].state else {
                    unreachable!()
                };
                // Require positive zero in every imaginary component. H,
                // Ry and CX preserve reality. Check the Ry coefficient
                // below where normalization preserves signed zeros.
                if v.iter().any(|z| z.im.to_bits() != 0) {
                    *self = Self::Complex(order);
                    return Ok(false);
                }
            }
            _ => {
                self.finish(state);
                *self = Self::Watching(order, 1);
                return Ok(false);
            }
        }
        let Some(GateMatrix::BigEndian(m)) = registry.eval(&op.id, &op.params, &op.qubits) else {
            return Err(format!("Could not evaluate built-in gate {}.", op.id));
        };
        // Above the tiled cutoff the ordinary kernel preserves zero
        // signs. With +0 imaginary inputs a negative cosine in Ry can
        // produce -0 in one output. Expand before that gate, preserving
        // the pending divisor for the ordinary kernel.
        if width >= DENSE_FACTOR_WIRES && op.id == Gate::Ry && m[(0, 0)].re.is_sign_negative() {
            self.finish(state);
            return Ok(false);
        }
        let d = state.take_input_norm(pending, Some(op));
        let f = &mut state.factors[slot];
        let stride = 1 << f.local_bit(t);
        let mask = ctrl.map(|q| 1 << f.local_bit(q));
        let FactorState::Group(v) = &mut f.state else {
            unreachable!()
        };
        let n = v.len();
        let all = components(v);
        if !matches!(self, Self::Packed(_)) {
            for i in 0..n {
                all[i] = all[2 * i];
            }
            *self = Self::Packed(slot);
        }
        let x = &mut all[..n];

        let c = f64::from(m[(0, 0)].re);
        let s = f64::from(m[(1, 0)].re);
        let norm = if let Some(mask) = mask {
            update(x, stride, tiles, dense::cx(mask, d))
        } else if op.id == Gate::H {
            update(x, stride, tiles, dense::hadamard(c, d))
        } else {
            update(x, stride, tiles, dense::ry(c, s, d))
        }
        .sqrt();
        if norm == 0.0 || !norm.is_finite() {
            return Err(format!("Gate {} produced invalid amplitudes.", op.id));
        }
        if mask.is_some()
            && !split::probe_rows(n, width, |i| Complex64::from(observed(x[i], n) / norm))
        {
            self.finish(state);
            // Preserve the ordinary large-factor division and pivot policy.
            let pivot = state.factors[slot].prepare_split(norm);
            state.split_singletons(slot, pivot)?;
        } else if norm != 1.0 {
            *pending = Some((slot, norm));
        }
        Ok(true)
    }
}

fn update(
    x: &mut [f64],
    stride: usize,
    tiles: &mut dense::GateTiles,
    op: impl Fn(usize, &mut [f64], &mut [f64]) + Sync,
) -> f64 {
    if tiles.use_ordered_pairs(x.len()) {
        super::ordered_norm::update_pairs(x, stride, 1, tiles, false, op)
    } else {
        QuantumState::visit_pair_spans(x, stride, 1, op);
        mass::real_sum(x)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Circuit, EvolutionScratch};
    use super::*;

    fn compare(start: &Circuit, ops: &[Operation]) -> Vec<bool> {
        let mut state = start.run_grouped_prefix(start.steps.len()).unwrap();
        let mut ordinary = state.clone();
        let mut scratch = EvolutionScratch::default();
        let mut baseline = EvolutionScratch::default();
        let mut packed = vec![];
        for op in ops {
            state.apply(op, &start.registry, &mut scratch).unwrap();
            baseline.real = Run::Idle; // keep ordinary pair updates and the same division schedule
            ordinary.apply(op, &start.registry, &mut baseline).unwrap();
            let mut copy = state.clone();
            if let Run::Packed(slot) = scratch.real {
                packed.push(true);
                Run::Packed(slot).finish(&mut copy);
            } else {
                packed.push(false)
            }
            assert_eq!(scratch.division, baseline.division);
            assert_eq!(copy.factors.len(), ordinary.factors.len());
            for (a, b) in copy.factors.iter().zip(&ordinary.factors) {
                assert_eq!(a.wires, b.wires);
                assert_eq!(a.order, b.order);
                for (u, v) in a.amplitudes().iter().zip(b.amplitudes()) {
                    assert_eq!(
                        (u.re.to_bits(), u.im.to_bits()),
                        (v.re.to_bits(), v.im.to_bits())
                    );
                }
            }
        }
        packed
    }

    fn cx(a: u32, b: u32) -> Operation {
        Operation::new(Gate::CX, vec![a, b], vec![])
    }
    fn ry(a: u32, theta: f32) -> Operation {
        Operation::new(Gate::Ry, vec![a], vec![theta])
    }
    fn start() -> Circuit {
        let mut c = Circuit::new(11);
        c.steps.push(vec![ry(0, 0.87)]);
        for i in 1..10 {
            c.steps.push(vec![cx(0, i)])
        }
        c
    }

    #[test]
    fn restores_small_zero_signs_at_every_observation() {
        let mut ops = vec![ry(0, 0.); WARMUP];
        // Negative cosine can produce negative real zeros in a sparse
        // factor. Exercise a relabel, a probe, and a return to complex.
        ops.extend([
            ry(0, 4.25),
            Operation::new(Gate::SWAP, vec![0, 2], vec![]),
            ry(1, -4.25),
            cx(2, 3),
            Operation::new(Gate::H, vec![3], vec![]),
            Operation::new(Gate::Rz, vec![2], vec![0.37]),
        ]);
        let packed = compare(&start(), &ops);
        assert!(packed[WARMUP]);
        assert!(!packed[ops.len() - 1]);
        for x in [-0., 0., -f64::from_bits(1), f64::from_bits(1)] {
            assert_eq!(
                observed(x, 1 << (DENSE_FACTOR_WIRES - 1)).to_bits(),
                (x + 0.).to_bits()
            );
            assert_eq!(observed(x, 1 << DENSE_FACTOR_WIRES).to_bits(), x.to_bits());
        }
    }

    #[test]
    fn follows_relabels_joins_then_leaves_on_a_phase() {
        let mut ops = vec![ry(0, 0.123); WARMUP + 1];
        ops.extend([
            Operation::new(Gate::SWAP, vec![0, 10], vec![]),
            ry(10, -0.0),
            cx(10, 0),
        ]);
        ops.extend(vec![Operation::new(Gate::H, vec![3], vec![]); WARMUP + 1]);
        let phase = ops.len();
        ops.push(Operation::new(Gate::Rz, vec![3], vec![0.001]));
        ops.extend(vec![ry(3, -0.45); WARMUP + 4]);
        let flags = compare(&start(), &ops);
        assert!(!flags[WARMUP - 1]);
        assert!(flags[WARMUP..WARMUP + 3].iter().all(|&f| f));
        assert!(!flags[WARMUP + 3]);
        assert!(flags[phase - 1]);
        assert!(!flags[phase..].contains(&true));
    }

    #[test]
    fn unpacks_before_a_split_and_continues_on_smaller_factors() {
        let mut ops = vec![ry(3, 0.0); WARMUP + 1];
        for i in (1..10).rev() {
            ops.push(cx(0, i))
        }
        let flags = compare(&start(), &ops);
        assert!(flags[WARMUP]);
        assert!(!flags[WARMUP + 1]);
    }

    #[test]
    fn signed_zeros_and_tiny_imaginary_values_decline_before_packing() {
        let c = start();
        for im in [-0., f64::from_bits(1), -1e-200] {
            let mut state = c.run_grouped_prefix(c.steps.len()).unwrap();
            let slot = state.factor_index(0);
            let f = &mut state.factors[slot];
            let mut run = Run::Watching(f.order, WARMUP);
            let FactorState::Group(v) = &mut f.state else {
                panic!()
            };
            v[511].im = im;
            assert!(!run
                .apply(
                    &mut state,
                    &ry(0, 0.3),
                    &c.registry,
                    &mut None,
                    &mut Default::default()
                )
                .unwrap());
            assert!(matches!(run, Run::Complex(_)));
            assert_eq!(
                state.factors[slot].amplitudes()[511].im.to_bits(),
                im.to_bits()
            );
        }
    }

    #[test]
    fn tiled_runs_preserve_signed_zeros_and_restore_the_split_pivot() {
        for threads in [1, 2, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let mut start = Circuit::new(16);
                    start.steps.push(vec![ry(0, 0.88)]);
                    for q in 1..16 {
                        start.steps.push(vec![cx(0, q)])
                    }
                    let mut ops = vec![ry(3, -0.0); WARMUP + 1];
                    ops.push(cx(0, 15));
                    let flags = compare(&start, &ops);
                    assert!(flags[WARMUP]);
                    assert!(!flags[WARMUP + 1]);
                    ops.pop();
                    for theta in [-4.25, 4.25] {
                        let mut trial = ops.clone();
                        trial.push(ry(4, theta));
                        trial.extend(vec![ry(9, 0.312); WARMUP + 1]);
                        let flags = compare(&start, &trial);
                        assert!(flags[WARMUP]);
                        assert!(!flags[WARMUP + 1]);
                    }
                });
        }
    }
}
