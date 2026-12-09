//! Applying an all-ones phase to the active operands in a grouped state.
#[cfg(not(target_arch = "wasm32"))]
use super::schedule::parallel_update;
use super::{needs_split_check, z_eigenvalue, FactorState, Gate, GroupedState, Wire};
use num_complex::Complex64;
use smallvec::SmallVec;

pub(in crate::core) enum PhaseKind {
    Sign,
    Power,
    Radians,
}

impl PhaseKind {
    pub(in crate::core) fn of(gate: &Gate) -> Option<Self> {
        match gate {
            Gate::CZ | Gate::CCZ => Some(Self::Sign),
            Gate::ZPow | Gate::CZPow | Gate::CCZPow => Some(Self::Power),
            Gate::CRz => Some(Self::Radians),
            _ => None,
        }
    }

    pub(in crate::core) fn weight(self, param: f64) -> (Complex64, bool) {
        match self {
            Self::Sign => (z_eigenvalue(1.), true),
            Self::Power => (z_eigenvalue(param), param % 0.5 == 0.0),
            // The registry's CRz applies exp(i theta) only to |11>.
            Self::Radians => (Complex64::from_polar(1., param), false),
        }
    }
}

// None means a certified zero suppresses the phase. If all inputs
// are certified ones, attach the global phase to the first operand.
pub(super) fn active_operands<T: Default>(
    operands: &[u32],
    basis_bit: impl Fn(u32) -> Option<bool>,
    push: impl Fn(&mut T, u32),
) -> Option<T> {
    let mut active = T::default();
    let mut all_one = true;
    for &wire in operands {
        match basis_bit(wire) {
            Some(false) => return None,
            Some(true) => {}
            None => {
                push(&mut active, wire);
                all_one = false;
            }
        }
    }
    if all_one {
        push(&mut active, operands[0]);
    }
    Some(active)
}

fn multiply_phase(values: &mut [Complex64], mask: usize, phase: Complex64) {
    debug_assert!(values.len().is_power_of_two() && mask > 0 && mask < values.len());
    // Every run fixes the selected bits at one. All bits below the
    // lowest selected bit remain free and form a contiguous slice.
    let run = 1 << mask.trailing_zeros();
    // Chunk bases are aligned to power-of-two lengths. Setting the mask
    // in the base skips chunks with a missing required high bit. When a
    // run exceeds the chunk, all of the chunk is selected or none is.
    let visit = |base: usize, v: &mut [Complex64]| {
        let len = run.min(v.len());
        let mut idx = base | mask;
        while idx < base + v.len() {
            for x in &mut v[idx - base..idx - base + len] {
                *x *= phase;
            }
            idx = (idx + run) | mask;
        }
    };
    #[cfg(not(target_arch = "wasm32"))]
    if parallel_update(values.len()) {
        use rayon::prelude::*;
        const CHUNK: usize = 1024;
        values
            .par_chunks_mut(CHUNK)
            .enumerate()
            .for_each(|(i, v)| visit(i * CHUNK, v));
        return;
    }
    visit(0, values)
}

impl GroupedState {
    pub(super) fn apply_z_power(
        &mut self,
        operands: &[u32],
        exponent: f64,
        gate: &Gate,
    ) -> Result<(), String> {
        let (weight, clifford) = PhaseKind::Power.weight(exponent);
        self.apply_phase(operands, weight, clifford, gate)
    }

    pub(super) fn apply_phase(
        &mut self,
        operands: &[u32],
        phase: Complex64,
        is_clifford: bool,
        gate: &Gate,
    ) -> Result<(), String> {
        if phase == Complex64::ONE {
            return Ok(());
        }
        let Some(active) = active_operands(
            operands,
            |q| self.singleton(q).and_then(Wire::basis_bit),
            SmallVec::<[u32; 3]>::push,
        ) else {
            return Ok(());
        };
        let index = self.join(&active, gate)?;
        let factor = &mut self.factors[index];
        let mask = active
            .iter()
            .fold(0, |m, &q| m | (1 << factor.local_bit(q)));
        match &mut factor.state {
            FactorState::Single(wire) => wire.multiply_one_phase(phase, is_clifford),
            FactorState::Group(values) => {
                multiply_phase(values, mask, phase);
                if active.len() > 1 && needs_split_check(values, factor.wires.len(), 1.) {
                    self.split_singletons(index, None)?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::Circuit;
    use crate::types::{Gate, Operation};

    fn check_masks(len: usize, masks: impl Iterator<Item = usize>) {
        let bits = |z: Complex64| (z.re.to_bits(), z.im.to_bits());
        let source: Vec<_> = (0..len)
            .map(|i| match i % 17 {
                0 => Complex64::new(-0., 0.),
                1 => Complex64::new(f64::from_bits(1), -0.),
                _ => Complex64::new((i % 37) as f64, -((i % 23) as f64)),
            })
            .collect();
        for mask in masks {
            for phase in [Complex64::new(-1., 0.), Complex64::new(0.6, -0.8)] {
                let mut actual = source.clone();
                multiply_phase(&mut actual, mask, phase);
                for (i, &z) in source.iter().enumerate() {
                    assert_eq!(
                        bits(actual[i]),
                        bits(if i & mask == mask { z * phase } else { z }),
                        "{mask} at {i}"
                    );
                }
            }
        }
    }
    #[test]
    fn phase_runs_visit_only_selected_addresses() {
        check_masks(256, 1..256);
    }
    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn phase_runs_cross_worker_chunks() {
        for threads in [1, 2, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                check_masks(
                    1 << 18,
                    [1, 4095, 4096, 8192, 8193, 0x20800, 0x28000, 0x38000].into_iter(),
                )
            });
        }
    }
    #[test]
    fn inverse_phase_detaches_leaf_at_probe_boundary() {
        for n in [8, 9, 10, 16] {
            let mut c = Circuit::new(n);
            for wire in 0..n as u32 {
                c.steps
                    .push(vec![Operation::new(Gate::H, vec![wire], vec![])]);
            }
            for wire in 1..n as u32 {
                c.steps
                    .push(vec![Operation::new(Gate::CZ, vec![0, wire], vec![])]);
            }
            let before = c.run_grouped_prefix(c.steps.len()).unwrap();
            assert_eq!(before.largest_group_size(), n);
            // Undo the first edge in reverse operand order. Every other
            // wire remains entangled, so one missing witness must suffice.
            c.steps
                .push(vec![Operation::new(Gate::CZ, vec![1, 0], vec![])]);
            let after = c.run_grouped_prefix(c.steps.len()).unwrap();
            assert_eq!(after.largest_group_size(), n - 1);
            assert_eq!(after.group_wires(1).unwrap(), &[1]);
            for i in 0..1u128 << n {
                let sign = if i & 3 == 3 { -1. } else { 1. };
                assert!(
                    (after.amplitude(i).unwrap() - before.amplitude(i).unwrap() * sign).norm()
                        < 1e-15
                );
            }
        }
    }
}
