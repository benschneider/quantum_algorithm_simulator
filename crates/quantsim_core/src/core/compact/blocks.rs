//! Local binary tensors for a known batch of output addresses.
mod evaluate;
mod network;
mod pin;
mod plan;

use super::Circuit;
use crate::core::grouped::estimated_factor_visits;
use num_complex::Complex64;

struct Leaf {
    axes: Vec<usize>,
    mask: u128,
    values: Vec<Complex64>,
}

pub(super) const MAX_QUERIES: usize = 4096;
const MAX_LEAVES: usize = 1024;

pub(super) fn try_batch(
    circuit: &Circuit,
    depth: usize,
    addresses: &[u128],
) -> Option<Vec<Complex64>> {
    // The reference selector prices one full amplitude sweep at 1.15 ns per
    // entry. Charge only participating factors, so idle wires do not inflate
    // the alternative. Tiny workloads cannot amortize the tree search.
    // Even a full-register sweep at every gate can sometimes rule it out.
    let gates: usize = circuit.steps[..depth].iter().map(Vec::len).sum();
    let minimum_visits = 1_000_000.0 / 1.15;
    if (gates as f64) * 2.0_f64.powi(circuit.num_qubits as i32) < minimum_visits {
        return None;
    }
    let leaves = network::compile(circuit, depth)?;
    let budget_ns = 1.15 * estimated_factor_visits(circuit, depth);
    if budget_ns < 1_000_000.0 {
        return None;
    }
    let spent_ns = match plan::search(&leaves, addresses, budget_ns, plan::Pass::Original) {
        Ok((merges, peak)) => return Some(evaluate::evaluate(&leaves, &merges, addresses, peak)),
        Err(plan::Decline::Structure) => return None,
        Err(plan::Decline::Cost { spent_ns }) => spent_ns,
    };
    let Some(boundary) =
        network::peel(circuit, depth, addresses).filter(|b| b.leaves.len() < leaves.len())
    else {
        return pinned(leaves, addresses, budget_ns, spent_ns);
    };
    drop(leaves);
    let mut values = match plan::search(
        &boundary.leaves,
        &boundary.addresses,
        budget_ns,
        plan::Pass::Reduced { spent_ns },
    ) {
        Ok((merges, peak)) => {
            evaluate::evaluate(&boundary.leaves, &merges, &boundary.addresses, peak)
        }
        Err(plan::Decline::Structure) => return None,
        Err(plan::Decline::Cost { spent_ns }) => {
            pinned(boundary.leaves, &boundary.addresses, budget_ns, spent_ns)?
        }
    };
    for (v, f) in values.iter_mut().zip(boundary.factors) {
        *v *= f;
    }
    Some(values)
}

fn pinned(
    mut leaves: Vec<Leaf>,
    addresses: &[u128],
    budget_ns: f64,
    spent_ns: f64,
) -> Option<Vec<Complex64>> {
    if spent_ns >= 0.04 * budget_ns || pin::simplify(&mut leaves) == 0 {
        return None;
    }
    let (merges, peak) = plan::search(
        &leaves,
        addresses,
        budget_ns,
        plan::Pass::Pinned { spent_ns },
    )
    .ok()?;
    Some(evaluate::evaluate(&leaves, &merges, addresses, peak))
}
