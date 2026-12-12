//! Exact contraction for bounded output batches when no unsliced block order fits.
use super::{evaluate, plan, Complex64, Leaf};
pub(super) use outputs::bounded_outputs;
mod outputs;
mod partition;

pub(super) fn clear_partition_cache() {
    partition::clear_memo();
}

fn project(leaves: &mut [Leaf], address: u128) {
    for l in leaves {
        if l.mask != 0 {
            let row = l.row_range(address);
            let n = row.len();
            if row.start != 0 {
                l.values.copy_within(row, 0);
            }
            l.values.truncate(n);
            l.mask = 0;
        }
    }
}

// Contract neighboring tensors if their result is no larger than the larger
// input. Projecting the outputs first makes terminal bras eligible for this.
fn fold_small(leaves: &mut Vec<Leaf>) {
    fold_small_with(leaves, evaluate::merge_scalar);
}

fn fold_small_with(leaves: &mut Vec<Leaf>, merge: fn(&Leaf, &Leaf) -> Leaf) {
    if leaves.len() < 2 {
        return;
    }
    let internal_end = outputs::OUTPUT_BASE;
    // Higher axes are dangling output indices. Only paired internal edges
    // have neighbors; the result can still carry the dangling indices.
    let internal_labels = leaves
        .iter()
        .flat_map(|leaf| &leaf.axes)
        .filter(|&&e| e < internal_end)
        .max()
        .map_or(0, |e| e + 1);
    let mut owners = vec![0usize; internal_labels];
    for (i, leaf) in leaves.iter().enumerate() {
        for &e in &leaf.axes {
            if e < internal_end {
                owners[e] ^= i;
            }
        }
    }
    let mut pending = (0..leaves.len()).collect::<Vec<_>>();
    while let Some(i) = pending.pop() {
        if leaves[i].mask != 0 {
            continue;
        }
        let a = &leaves[i].axes;
        let choice = a
            .iter()
            .filter(|&&e| e < internal_end)
            .map(|&e| owners[e] ^ i)
            .filter(|&j| leaves[j].mask == 0)
            .filter_map(|j| {
                let b = &leaves[j].axes;
                let common = a.iter().filter(|e| b.contains(e)).count();
                let rank = a.len() + b.len() - 2 * common;
                (rank <= a.len().max(b.len())).then_some((rank, j))
            })
            .min();
        if let Some((_, j)) = choice {
            let result = merge(&leaves[i], &leaves[j]);
            for &e in &leaves[j].axes {
                if e < internal_end {
                    owners[e] ^= j ^ i;
                }
            }
            leaves[j].axes.clear();
            leaves[j].values.clear();
            leaves[i] = result;
            pending.extend(
                leaves[i]
                    .axes
                    .iter()
                    .filter(|&&e| e < internal_end)
                    .map(|&e| owners[e] ^ i),
            );
            pending.push(i);
        }
    }
    leaves.retain(|l| !l.values.is_empty());
}

/// Contract fixed output bras and their constant neighbors once for the batch.
/// Varying bras retain their original row order and address masks.
pub(super) fn fixed_batch(leaves: &[Leaf], addresses: &[u128]) -> Option<Vec<Leaf>> {
    let &first = addresses.first()?;
    let varying = addresses.iter().fold(0, |bits, a| bits | (first ^ a));
    if varying == 0
        || !leaves
            .iter()
            .any(|l| l.mask != 0 && l.mask & varying == 0 && !l.axes.is_empty())
    {
        return None;
    }
    let mut reduced = leaves.to_vec();
    for leaf in &mut reduced {
        if leaf.mask & varying == 0 {
            project(std::slice::from_mut(leaf), first);
        }
    }
    fold_small(&mut reduced);
    (reduced.len() < leaves.len()).then_some(reduced)
}

// Turn a cut assignment into an ordinary batch address. Each leaf keeps
// only the bits for cuts touching it; its other axes stay in their old order.
fn pack_rows(leaf: &mut Leaf, cuts: &[usize]) {
    let mut bits = Vec::new();
    for (i, edge) in cuts.iter().enumerate() {
        if let Some(pos) = leaf.axes.iter().position(|e| e == edge) {
            bits.push(1 << (leaf.axes.len() - 1 - pos));
            leaf.mask |= 1 << i;
        }
    }
    if bits.is_empty() {
        return;
    }
    // Lay out the free axes within each row, then stack the rows by cut bits.
    let mut strides: Vec<_> = (0..leaf.axes.len())
        .map(|i| 1usize << i)
        .filter(|bit| !bits.contains(bit))
        .collect();
    strides.extend(bits);
    leaf.axes.retain(|edge| !cuts.contains(edge));
    if strides.iter().enumerate().all(|(i, &bit)| bit == 1 << i) {
        // The cut bits already index consecutive rows in assignment order.
        return;
    }
    let mut delta = 0;
    for bit in &mut strides {
        delta ^= *bit;
        *bit = delta;
    }
    leaf.values = evaluate::pack(&leaf.values, &strides, 1);
}

pub(super) fn try_region(
    leaves: Vec<Leaf>,
    addresses: &[u128],
    varying: u128,
    budget: f64,
) -> Option<Vec<Complex64>> {
    let setup = search_charge(&leaves);
    let workspace = plan::MAX_LIVE_BYTES.checked_sub(std::mem::size_of_val(addresses))?;
    if setup > 0.04 * budget {
        return None;
    }
    let active = leaves.iter().fold(0, |bits, leaf| bits | leaf.mask);
    outputs::read_region(
        leaves,
        addresses,
        varying & active,
        budget - setup,
        workspace,
    )
}

fn search_charge(leaves: &[Leaf]) -> f64 {
    48_000. * leaves.len() as f64
}

// After the ordinary order exceeds its cost limit, a known output can
// remove dimensions before another tree is priced. Charge earlier attempts.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn try_projected_order(
    mut leaves: Vec<Leaf>,
    address: u128,
    budget: f64,
    spent: f64,
) -> Option<Vec<Complex64>> {
    #[cfg(test)]
    if std::env::var_os("QUANTSIM_FOLDED_RETRY").as_deref() == Some(std::ffi::OsStr::new("off")) {
        return None;
    }
    let budget = budget.min(MAX_RETRY_WORK);
    let spent_ns = spent + plan::estimated_order_ns(leaves.len());
    if spent_ns >= 0.04 * budget {
        return None;
    }
    project(&mut leaves, address);
    fold_small(&mut leaves);
    let pass = plan::Pass::Projected { spent_ns };
    #[cfg(test)]
    let pass = if std::env::var_os("QUANTSIM_REFERENCE_ORDERS").is_some() {
        plan::Pass::Bounded { spent_ns }
    } else {
        pass
    };
    #[cfg(test)]
    let timer = std::env::var_os("QUANTSIM_TRACE_ORDERS").map(|_| std::time::Instant::now());
    let decision = plan::search(&leaves, &[0], budget - spent_ns, pass);
    #[cfg(test)]
    if let Some(t) = timer {
        eprintln!("projected_ns {}", t.elapsed().as_nanos());
    }
    let (merges, peak) = decision.ok()?;
    Some(evaluate::evaluate(&leaves, &merges, &[0], peak))
}

#[cfg(all(test, not(target_arch = "wasm32")))]
pub(super) fn probe_fixed(
    mut leaves: Vec<Leaf>,
    address: u128,
    budget: f64,
    peel_charge: f64,
    reserved_planning: Option<f64>,
    cache: bool,
) -> Result<Vec<Complex64>, f64> {
    let setup = peel_charge + plan::estimated_order_ns(leaves.len());
    project(&mut leaves, address);
    fold_small(&mut leaves);
    let (merges, peak) = plan::probe_projected(&leaves, budget, setup, reserved_planning, cache)?;
    Ok(evaluate::evaluate(&leaves, &merges, &[0], peak))
}

pub(super) const MAX_RETRY_WORK: f64 = 20e9;

pub(super) fn try_value(
    mut leaves: Vec<Leaf>,
    addresses: &[u128],
    budget: f64,
    spent: f64,
) -> Option<Vec<Complex64>> {
    let &address = addresses.first()?;
    // Price the entire sum against the fallback. Bound automatic retries even
    // when the dense alternative's estimated cost is astronomically large.
    let budget = (budget - spent).min(MAX_RETRY_WORK);
    let search_charge = search_charge(&leaves);
    if search_charge > 0.04 * budget {
        return None;
    }
    if addresses.len() > 1 {
        return outputs::try_batch(
            leaves,
            addresses,
            budget - search_charge,
            plan::MAX_LIVE_BYTES,
        );
    }
    project(&mut leaves, address);
    super::pin::simplify(&mut leaves);
    fold_small(&mut leaves);
    let plan = partition::search(&leaves, budget - search_charge, plan::MAX_LIVE_BYTES)?;
    Some(vec![contract(leaves, plan)])
}

fn contract(mut leaves: Vec<Leaf>, plan: partition::Plan) -> Complex64 {
    for leaf in &mut leaves {
        pack_rows(leaf, &plan.cuts);
    }
    #[cfg(test)]
    if let Some(m) = plan
        .merges
        .iter()
        .find(|m| m.cache == plan::Cache::CurrentKey)
    {
        eprintln!(
            "sliced contraction: {} assignments, {} retained keys, {} tree bytes, {} retained bytes, {:.3e} work after reuse",
            1usize << plan.cuts.len(), 1usize << m.mask.count_ones(), plan.peak,
            size_of::<Complex64>() << m.axes.len(), plan.work,
        );
    }
    let addresses: Vec<_> = (0..(1u128 << plan.cuts.len())).collect();
    sum_assignments(evaluate::slice_batch(&leaves, &plan.merges, &addresses))
}

fn sum_assignments(values: Vec<Complex64>) -> Complex64 {
    let mut sum = Complex64::ZERO;
    let mut correction = Complex64::ZERO;
    // The evaluator returns results in assignment order even when it visits
    // related keys together. This preserves the original compensated sum.
    for value in values {
        let y = value - correction;
        let next = sum + y;
        correction = (next - sum) - y;
        sum = next;
    }
    sum
}

#[cfg(test)]
mod tests;
