//! Keep successive native updates on large factors in the same Rayon pool.
#[cfg(not(target_arch = "wasm32"))]
use super::DENSE_FACTOR_WIRES;
use super::{Circuit, EvolutionScratch, GroupedState, ValidationError};

#[cfg(not(target_arch = "wasm32"))]
pub(super) const PARALLEL_MIN: usize = 1 << 18;

// Medium factors amortize task dispatch once the caller enters the pool.
// Larger factors can justify a parallel update on the first external call.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn parallel_update(len: usize) -> bool {
    len >= 1 << DENSE_FACTOR_WIRES
        && (len >= PARALLEL_MIN || rayon::current_thread_index().is_some())
        && rayon::current_num_threads() > 1
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) const PAIR_POOL_WIRES: usize = DENSE_FACTOR_WIRES - 1;

// At half the usual factor size, dispatch overhead limits useful concurrency.
#[cfg(not(target_arch = "wasm32"))]
fn small_pool() -> bool {
    matches!(rayon::current_num_threads(), 2..=4)
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn medium_pairs(len: usize) -> bool {
    len == 1 << PAIR_POOL_WIRES && rayon::current_thread_index().is_some() && small_pool()
}

impl Circuit {
    pub(super) fn evolve_grouped(
        &self,
        depth: usize,
        checked: bool,
        state: &mut GroupedState,
        scratch: &mut EvolutionScratch,
    ) -> Result<(), ValidationError> {
        #[cfg(not(target_arch = "wasm32"))]
        if self.num_qubits >= PAIR_POOL_WIRES {
            let mut columns = self.steps.iter().take(depth).enumerate();
            // Inspect only the factors touched by this operation after any
            // joins and splits. Finish its authored column before handing
            // off. One wire earlier, require repeated pair work and
            // enough remaining columns to amortize the handoff.
            scratch.tiles.medium_pairs_seen = 0;
            let handoff = std::cell::Cell::new(false);
            let has_tail = std::cell::Cell::new(false);
            let prefix = std::iter::from_fn(|| {
                if handoff.get() {
                    return None;
                }
                let column = columns.next();
                has_tail.set(columns.len() >= 6);
                column
            });
            self.execute_compact_columns(prefix, "Grouped", checked, |op| {
                state.apply(op, &self.registry, scratch)?;
                if op.qubits.iter().any(|&q| {
                    state.factors[state.factor_index(q)].wires.len() >= DENSE_FACTOR_WIRES
                }) || (scratch.tiles.medium_pairs_seen == 2 && has_tail.get() && small_pool())
                {
                    handoff.set(true);
                }
                Ok(())
            })?;
            if columns.len() == 0 {
                return Ok(());
            }
            let short = columns.len() == 1;
            let tail = || {
                self.execute_compact_columns(columns, "Grouped", checked, |op| {
                    state.apply(op, &self.registry, scratch)
                })
            };
            // Nested Rayon kernels can distribute work directly from a
            // pool worker. Keep using the caller's pool when already inside.
            return if short
                || rayon::current_thread_index().is_some()
                || rayon::current_num_threads() == 1
            {
                tail()
            } else {
                rayon::scope(|_| tail())
            };
        }
        self.execute_compact_operations(depth, "Grouped", checked, |op| {
            state.apply(op, &self.registry, scratch)
        })
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::types::{Gate, Operation};

    fn cx(wire: u32) -> Operation {
        Operation::new(Gate::CX, vec![0, wire], vec![])
    }
    fn example() -> Circuit {
        let mut c = Circuit::new(18);
        c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        for q in 1..=15 {
            c.steps.push(vec![cx(q)]);
        }
        // The first eligible column also has a disjoint operation that must
        // complete before the next column is dispatched.
        c.steps[15].push(Operation::new(Gate::X, vec![17], vec![]));
        c.steps.push(vec![]);
        c.steps
            .push(vec![Operation::new(Gate::Ry, vec![15], vec![0.27])]);
        c.steps.push(vec![cx(16)]);
        c
    }
    fn pool(n: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
    }

    #[test]
    fn nested_and_external_prefixes_preserve_column_boundaries() {
        let c = example();
        let serial = pool(1);
        let parallel = pool(4);
        for depth in [15, 16, 17, c.steps.len(), usize::MAX] {
            let run = || c.run_grouped_prefix(depth).unwrap();
            let expected = serial.install(run);
            for actual in [run(), parallel.install(run)] {
                let bits = |s: &GroupedState, i| {
                    let z = s.amplitude(i).unwrap();
                    (z.re.to_bits(), z.im.to_bits())
                };
                for i in 0..1u128 << 18 {
                    assert_eq!(bits(&actual, i), bits(&expected, i));
                }
                assert_eq!(actual.sample_wide(128, 53), expected.sample_wide(128, 53));
            }
        }
    }

    #[test]
    fn phase_handoff_uses_local_factors_and_preserves_authored_errors() {
        let mut c = Circuit::new(18);
        for q in 0..=16 {
            c.steps.push(vec![Operation::new(Gate::H, vec![q], vec![])]);
        }
        for q in 1..=15 {
            c.steps
                .push(vec![Operation::new(Gate::CZ, vec![q, 0], vec![])]);
        }
        // Remaining operands of this column must finish before handoff.
        let last = c.steps.len() - 1;
        c.steps[last].push(Operation::new(Gate::X, vec![17], vec![]));
        c.steps
            .push(vec![Operation::new(Gate::CZPow, vec![0, 1], vec![0.25])]);
        c.steps.push(vec![]);
        c.steps
            .push(vec![Operation::new(Gate::CZ, vec![0, 16], vec![])]);
        let serial = pool(1);
        let parallel = pool(2);
        for depth in [last, last + 1, last + 2, c.steps.len()] {
            let run = || c.run_grouped_prefix(depth).unwrap();
            let expected = serial.install(run);
            for actual in [run(), parallel.install(run)] {
                assert_eq!(expected.sample_wide(128, 197), actual.sample_wide(128, 197));
                for i in (0..1u128 << 18).step_by(13) {
                    let a = actual.amplitude(i).unwrap();
                    let b = expected.amplitude(i).unwrap();
                    assert_eq!(
                        (a.re.to_bits(), a.im.to_bits()),
                        (b.re.to_bits(), b.im.to_bits())
                    );
                }
            }
        }
        let end = c.steps.len() - 1;
        let error = c
            .run_grouped_prefix_with_budget(end + 1, Some(2 << 20))
            .unwrap_err();
        assert_eq!((error.step, error.op_index), (end, 0));
        assert!(error.message.contains("grouped dense-buffer limit"));
        for column in [last, end] {
            let mut c = c.clone();
            let slot = c.steps[column].len();
            c.steps[column].push(Operation::new(Gate::H, vec![0], vec![]));
            let error = c.run_grouped_prefix(end + 1).unwrap_err();
            assert_eq!((error.step, error.op_index), (column, slot));
            assert!(error.message.contains("more than once"));
        }
    }

    #[test]
    fn validation_and_budget_report_authored_indices_after_tiled_update() {
        let c = example();
        let e = c
            .run_grouped_prefix_with_budget(19, Some(2 << 20))
            .unwrap_err();
        assert_eq!((e.step, e.op_index), (18, 0));
        assert!(e.message.contains("grouped dense-buffer limit"));
        for step in [15, 18] {
            let mut c = c.clone();
            let pos = c.steps[step].len();
            c.steps[step].push(Operation::new(Gate::H, vec![0], vec![]));
            let e = c.run_grouped_prefix(19).unwrap_err();
            assert_eq!((e.step, e.op_index), (step, pos));
            assert!(e.message.contains("more than once"));
        }
    }
}
