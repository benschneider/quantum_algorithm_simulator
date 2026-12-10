//! Last-chance order search for one fixed output.
use super::{order, Merge, Network, Pass, Priority};

pub(super) fn search(
    network: &Network,
    priorities: &[Priority],
    attempts: usize,
    pass: Pass,
    ns_per_tree: f64,
    budget: f64,
) -> Option<(f64, Vec<Merge>, usize)> {
    let mut best = None;
    let mut cutoff = budget;
    let run = |i: usize, limit| {
        order(
            network,
            1,
            (i / priorities.len()) as u64,
            priorities[i % priorities.len()],
            |_| None,
            limit,
        )
    };
    #[cfg(not(target_arch = "wasm32"))]
    let lanes = rayon::current_num_threads().min(priorities.len());
    let mut i = 0;
    while i < attempts && !pass.exhausted(i, ns_per_tree, cutoff, best.is_some()) {
        #[cfg(not(target_arch = "wasm32"))]
        if lanes > 1 {
            use rayon::prelude::*;
            // Launch only attempts allowed by the incumbent budget. Replay
            // them in serial order if an earlier result tightens the cutoff.
            let end = (i + 1..(i + lanes).min(attempts))
                .find(|&j| pass.exhausted(j, ns_per_tree, cutoff, best.is_some()))
                .unwrap_or((i + lanes).min(attempts));
            if end > i + 1 {
                let trials: Vec<_> = (i..end).into_par_iter().map(|j| run(j, cutoff)).collect();
                for trial in trials {
                    if pass.exhausted(i, ns_per_tree, cutoff, best.is_some()) {
                        return best;
                    }
                    if let Some(result) = trial {
                        if result.0 < cutoff {
                            cutoff = result.0;
                            best = Some(result);
                        }
                    }
                    i += 1;
                }
                continue;
            }
        }
        if let Some(result) = run(i, cutoff) {
            cutoff = result.0;
            best = Some(result);
        }
        i += 1;
    }
    best
}
