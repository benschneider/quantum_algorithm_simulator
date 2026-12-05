//! Bounded execution of independent circuit evaluations.
use super::Circuit;
use std::num::NonZeroUsize;

/// Evaluate independent circuits and collect the results in input order.
///
/// The callback receives the input index and circuit. It can use any solver,
/// choose a prefix or seed by index, and return either a full state or a
/// smaller readout. A returned `Result` is kept in its original slot, even
/// when another evaluation returns an error. Callbacks must be independent.
/// Their execution order is unspecified. Panics propagate to the caller.
///
/// On native targets, evaluations share the current Rayon pool (the default
/// pool for an external caller). At most `max_active` callbacks for this
/// invocation are in progress, including callbacks waiting on nested gate
/// tasks. Individual solvers can use other threads in the same pool. A cap
/// of one runs the callbacks sequentially. WebAssembly always runs them
/// sequentially. The cap is per invocation and does not bound the size of
/// returned results, which are all retained. To reduce peak memory, perform
/// the readout inside the callback and return only the required values.
///
/// ```
/// use quantsim_core::circuit::{Circuit, evaluate_batch};
/// use std::num::NonZeroUsize;
///
/// let circuits = [Circuit::new(4), Circuit::new(8)];
/// let results = evaluate_batch(
///     &[&circuits[0], &circuits[1]], NonZeroUsize::new(2).unwrap(),
///     |_, circuit| circuit.run_compact_prefix_with_method(circuit.steps.len()),
/// );
/// assert!(results.iter().all(Result::is_ok));
/// ```
pub fn evaluate_batch<'a, T: Send>(
    circuits: &[&'a Circuit],
    max_active: NonZeroUsize,
    evaluate: impl Fn(usize, &'a Circuit) -> T + Sync,
) -> Vec<T> {
    map_with_workspace(
        circuits.len(),
        max_active,
        || (),
        |_, i| evaluate(i, circuits[i]),
    )
}

// Workspaces are local to lanes and never shared or moved across threads.
pub(crate) fn map_with_workspace<W, T: Send>(
    len: usize,
    max_active: NonZeroUsize,
    init: impl Fn() -> W + Sync,
    evaluate: impl Fn(&mut W, usize) -> T + Sync,
) -> Vec<T> {
    if len == 0 {
        return Vec::new();
    }
    let serial = || {
        let mut workspace = init();
        (0..len).map(|i| evaluate(&mut workspace, i)).collect()
    };
    if len == 1 || max_active.get() == 1 {
        return serial();
    }
    #[cfg(target_arch = "wasm32")]
    {
        serial()
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        use rayon::prelude::*;
        use std::sync::Mutex;
        let lanes = max_active.get().min(rayon::current_num_threads());
        if lanes == 1 {
            return serial();
        }
        if lanes >= len {
            return (0..len)
                .into_par_iter()
                .map(|i| evaluate(&mut init(), i))
                .collect();
        }
        let mut results: Vec<_> = (0..len).map(|_| None).collect();
        // A lane borrows one unique slot at a time. Release the lock before
        // invoking user code, which can spawn nested tasks in the same pool.
        let queue = Mutex::new(results.iter_mut().enumerate());
        (0..lanes).into_par_iter().for_each(|_| {
            let mut workspace = init();
            loop {
                let Some((i, slot)) = queue.lock().unwrap().next() else {
                    break;
                };
                *slot = Some(evaluate(&mut workspace, i));
            }
        });
        results.into_iter().map(Option::unwrap).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Gate, Operation};
    fn cap(n: usize) -> NonZeroUsize {
        NonZeroUsize::new(n).unwrap()
    }

    #[test]
    fn workspaces_are_reused_and_bounded_per_batch() {
        use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
        for n in [1, 2, 4, 8] {
            let created = AtomicUsize::new(0);
            let result = map_with_workspace(
                101,
                cap(n),
                || (created.fetch_add(1, SeqCst), 0),
                |(lane, count), i| {
                    *count += 1;
                    (*lane, *count, i)
                },
            );
            let mut seen = vec![0; n];
            assert!(created.load(SeqCst) <= n);
            for (i, (lane, count, idx)) in result.into_iter().enumerate() {
                seen[lane] += 1;
                assert_eq!(idx, i);
                assert_eq!(seen[lane], count);
            }
            assert_eq!(seen.iter().sum::<usize>(), 101);
        }
    }

    #[test]
    fn independent_prefixes_keep_routes_and_authored_errors() {
        let mut c = Circuit::new(3);
        c.steps = vec![
            vec![Operation::new(Gate::H, vec![0], vec![])],
            vec![Operation::new(Gate::CX, vec![0, 1], vec![])],
            vec![Operation::new(Gate::Ry, vec![1], vec![0.37])],
            vec![
                Operation::new(Gate::X, vec![2], vec![]),
                Operation::new(Gate::X, vec![2], vec![]),
            ],
        ];
        let depths = [3, 4, 1, 2, 0, 4, 3];
        let eval = |i: usize, c: &Circuit| {
            c.run_compact_prefix_with_budget(depths[i], if i == 6 { Some(0) } else { None })
                .map(|(m, s)| (m, std::mem::discriminant(&s)))
                .map_err(|e| (e.step, e.op_index, e.message))
        };
        let expected: Vec<_> = (0..depths.len()).map(|i| eval(i, &c)).collect();
        assert!(expected[0].is_ok());
        assert!(matches!(expected[1], Err((3, 1, _))));
        for n in [1, 2, 3, usize::MAX] {
            assert_eq!(evaluate_batch(&[&c; 7], cap(n), eval), expected);
            assert!(evaluate_batch(&[], cap(n), eval).is_empty());
            assert_eq!(evaluate_batch(&[&c], cap(n), eval), expected[..1]);
        }
    }

    #[test]
    fn per_job_buffer_limits_and_seeds_are_independent() {
        let mut c = Circuit::new(4);
        c.steps = vec![
            vec![Operation::new(Gate::Ry, vec![0], vec![0.82])],
            vec![Operation::new(Gate::CX, vec![0, 1], vec![])],
        ];
        let eval = |i: usize, c: &Circuit| {
            c.run_grouped_prefix_with_budget(2, (i % 3 == 0).then_some(0))
                .map(|s| s.sample_wide(128, i as u64))
                .map_err(|e| (e.step, e.op_index, e.message))
        };
        let expected: Vec<_> = (0..13).map(|i| eval(i, &c)).collect();
        assert!(matches!(expected[0], Err((1, 0, _))));
        assert!(expected[1].is_ok() && expected[1] != expected[2]);
        for n in [1, 2, 4, 16] {
            assert_eq!(evaluate_batch(&[&c; 13], cap(n), eval), expected);
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn bounds_live_callbacks_with_nested_work_in_callers_pool() {
        use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let c = Circuit::new(1);
        pool.install(|| {
            for n in [1, 2, 3, 4, 8] {
                let live = AtomicUsize::new(0);
                let output = evaluate_batch(&[&c; 31], cap(n), |i, c| {
                    assert!(live.fetch_add(1, SeqCst) < n.min(4));
                    let v = evaluate_batch(&[c; 5], cap(2), |j, _| {
                        assert!(pool.current_thread_index().is_some());
                        i + j
                    });
                    live.fetch_sub(1, SeqCst);
                    v
                });
                assert_eq!(live.load(SeqCst), 0);
                for (i, v) in output.into_iter().enumerate() {
                    assert_eq!(v, (i..i + 5).collect::<Vec<_>>());
                }
            }
        });
    }
}
