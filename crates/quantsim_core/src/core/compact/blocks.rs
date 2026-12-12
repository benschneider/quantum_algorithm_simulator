//! Local binary tensors for a known batch of output addresses.
pub(super) mod charge;
mod evaluate;
pub(super) use evaluate::try_pages;
mod folded;
pub use folded::FoldedMarginalPlan;
#[cfg(test)]
mod native_query_bench;
pub(in crate::core::compact) mod network;
mod response;
mod rotating;
pub use response::LocalAmplitudeResponse;
pub(super) use rotating::RotatingReadout;
mod pin;
mod plan;
mod sliced;
#[cfg(test)]
mod sparse_query_bench;
mod support;

use super::Circuit;
use crate::core::grouped::estimated_factor_visits;
use num_complex::Complex64;

#[derive(Clone)]
struct Leaf {
    axes: Vec<usize>,
    mask: u128,
    values: Vec<Complex64>,
}

impl Leaf {
    /// Rows are ordered by the selected address bits, least significant first.
    fn row_range_of_length(&self, address: u128, len: usize) -> std::ops::Range<usize> {
        let mut mask = self.mask;
        let mut row = usize::from(address & mask != 0);
        if mask.count_ones() > 1 {
            row = 0;
            let mut bit = 1;
            while mask != 0 {
                let next = mask & mask.wrapping_neg();
                if address & next != 0 {
                    row |= bit;
                }
                mask ^= next;
                bit <<= 1;
            }
        }
        row * len..(row + 1) * len
    }

    fn row_range(&self, address: u128) -> std::ops::Range<usize> {
        self.row_range_of_length(address, 1 << self.axes.len())
    }

    fn row(&self, address: u128) -> &[Complex64] {
        &self.values[self.row_range(address)]
    }

    // After the slice kernels compile, the mask and payload still describe
    // the full row table, even when its list of axis labels has been released.
    fn packed_row(&self, address: u128) -> &[Complex64] {
        let width = self.values.len() >> self.mask.count_ones();
        &self.values[self.row_range_of_length(address, width)]
    }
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
    #[cfg(all(test, not(target_arch = "wasm32")))]
    if let ([address], Some(rule)) = (addresses, std::env::var_os("QUANTSIM_PROJECT_FIRST")) {
        return native_query_bench::project_first(
            circuit, depth, leaves, *address, budget_ns, &rule,
        );
    }
    if addresses.len() > 1 {
        let checks = support::checks(circuit, depth);
        if !checks.is_empty() {
            let survives = |address: u128| {
                checks
                    .iter()
                    .all(|&(mask, odd)| ((address & mask).count_ones() % 2 != 0) == odd)
            };
            let keep: Vec<_> = addresses.iter().copied().filter(|&a| survives(a)).collect();
            if keep.is_empty() {
                return Some(vec![Complex64::ZERO; addresses.len()]);
            }
            if keep.len() < addresses.len() {
                if let Some(values) = contract_batch(circuit, depth, leaves, &keep, budget_ns) {
                    let mut values = values.into_iter();
                    return Some(
                        addresses
                            .iter()
                            .map(|&a| {
                                if survives(a) {
                                    values.next().expect("one value for each surviving query")
                                } else {
                                    Complex64::ZERO
                                }
                            })
                            .collect(),
                    );
                }
                // A different batch can select a different contraction tree.
                // Retry with the original batch if the smaller search declined.
                return contract_batch(
                    circuit,
                    depth,
                    network::compile(circuit, depth)?,
                    addresses,
                    budget_ns,
                );
            }
        }
    }
    contract_batch(circuit, depth, leaves, addresses, budget_ns)
}

/// Retry a declined lookup with one fewer varying output bit before building
/// a grouped factor that could exceed the block workspace.
pub(super) fn try_split_batch(
    circuit: &Circuit,
    depth: usize,
    words: impl Iterator<Item = u128>,
) -> Option<Vec<Complex64>> {
    let max_entries = plan::MAX_LIVE_BYTES / size_of::<Complex64>();
    let min_wires = max_entries.ilog2() + 1;
    if circuit.num_qubits < min_wires as usize
        || !crate::core::grouped::may_form_large_group(circuit, depth, min_wires)
    {
        return None;
    }
    let leaves = network::compile(circuit, depth)?;
    // Both contractions compete with one grouped evolution. Each gets half
    // that price and keeps the ordinary per-contraction retry ceiling.
    let per_group =
        (1.15 * estimated_factor_visits(circuit, depth) / 2.).min(sliced::MAX_RETRY_WORK);
    split_output_bit(words, |group| {
        contract_batch(circuit, depth, leaves.clone(), group, per_group)
    })
}

fn split_output_bit(
    words: impl Iterator<Item = u128>,
    mut contract: impl FnMut(&[u128]) -> Option<Vec<Complex64>>,
) -> Option<Vec<Complex64>> {
    let words: Vec<_> = words.collect();
    let first = words.first()?;
    let varying = words.iter().fold(0, |mask, w| mask | (first ^ w));
    let bit = varying.checked_ilog2()?;
    let mask = 1u128 << bit;
    let mut values = vec![Complex64::ZERO; words.len()];
    for fixed in [0, mask] {
        let group: Vec<_> = words
            .iter()
            .copied()
            .filter(|w| w & mask == fixed)
            .collect();
        let rows = contract(&group)?;
        for (slot, value) in words
            .iter()
            .zip(&mut values)
            .filter_map(|(w, slot)| (w & mask == fixed).then_some(slot))
            .zip(rows)
        {
            *slot = value;
        }
    }
    Some(values)
}

fn contract_batch(
    circuit: &Circuit,
    depth: usize,
    leaves: Vec<Leaf>,
    addresses: &[u128],
    budget_ns: f64,
) -> Option<Vec<Complex64>> {
    contract_after(circuit, depth, leaves, addresses, budget_ns, 0.)
}

fn contract_after(
    circuit: &Circuit,
    depth: usize,
    leaves: Vec<Leaf>,
    addresses: &[u128],
    budget_ns: f64,
    previous_search_ns: f64,
) -> Option<Vec<Complex64>> {
    let pass = plan::Pass::Original {
        spent_ns: previous_search_ns,
    };
    let (spent_ns, original_had_order) =
        match plan::search_priced(&leaves, addresses, budget_ns, pass) {
            Ok((merges, peak, work_ns)) => {
                if let Some(values) = try_fixed_outputs(&leaves, addresses, work_ns) {
                    return Some(values);
                }
                return Some(evaluate::evaluate(&leaves, &merges, addresses, peak));
            }
            Err(plan::Decline::Structure) => return None,
            Err(plan::Decline::Cost { spent_ns }) => (spent_ns, true),
            Err(plan::Decline::NoOrder { spent_ns }) => (spent_ns, false),
        };
    let Some(boundary) =
        network::peel(circuit, depth, addresses).filter(|b| b.leaves.len() < leaves.len())
    else {
        return if original_had_order {
            pinned(leaves, addresses, budget_ns, spent_ns)
        } else {
            sliced::try_value(leaves, addresses, budget_ns, spent_ns)
        };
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
        Err(plan::Decline::NoOrder { spent_ns }) => {
            sliced::try_value(boundary.leaves, &boundary.addresses, budget_ns, spent_ns)?
        }
        Err(plan::Decline::Cost { spent_ns }) => {
            pinned(boundary.leaves, &boundary.addresses, budget_ns, spent_ns)?
        }
    };
    for (v, f) in values.iter_mut().zip(boundary.factors) {
        *v *= f;
    }
    Some(values)
}

// Compete against the cost of the actual unsliced order. Even after folding
// constants a poor tree may repeat a large tensor for every varying address.
fn try_fixed_outputs(
    leaves: &[Leaf],
    addresses: &[u128],
    original_ns: f64,
) -> Option<Vec<Complex64>> {
    let setup_ns = plan::estimated_order_ns(leaves.len());
    let pass = plan::Pass::Bounded { spent_ns: setup_ns };
    if addresses.len() < 2 || setup_ns >= 0.04 * original_ns {
        return None;
    }
    let reduced = sliced::fixed_batch(leaves, addresses)?;
    let (merges, peak) = plan::search(&reduced, addresses, original_ns - setup_ns, pass).ok()?;
    Some(evaluate::evaluate(&reduced, &merges, addresses, peak))
}

fn pinned(
    mut leaves: Vec<Leaf>,
    addresses: &[u128],
    budget_ns: f64,
    spent_ns: f64,
) -> Option<Vec<Complex64>> {
    if spent_ns >= 0.04 * budget_ns {
        return None;
    }
    let _spent = if pin::simplify(&mut leaves) == 0 {
        spent_ns
    } else {
        match plan::search(
            &leaves,
            addresses,
            budget_ns,
            plan::Pass::Bounded { spent_ns },
        ) {
            Ok((merges, peak)) => {
                return Some(evaluate::evaluate(&leaves, &merges, addresses, peak))
            }
            Err(plan::Decline::Cost { spent_ns } | plan::Decline::NoOrder { spent_ns }) => spent_ns,
            Err(plan::Decline::Structure) => return None,
        }
    };
    #[cfg(not(target_arch = "wasm32"))]
    if let [address] = addresses {
        return sliced::try_projected_order(leaves, *address, budget_ns, _spent);
    }
    None
}

#[cfg(test)]
mod readout_probe {
    use super::*;

    #[test]
    fn split_output_lookup_restores_order_and_duplicates_across_the_top_wire() {
        let high = 1u128 << 127;
        let words = [high | 2, 1, high | 2, 3, high | 1];
        let mut groups = Vec::new();
        let amplitude = |w: u128| Complex64::new((w & 3) as f64, (w >> 127) as f64);
        let values = split_output_bit(words.into_iter(), |rows| {
            groups.push(rows.to_vec());
            Some(rows.iter().copied().map(amplitude).collect())
        });
        assert_eq!(groups, [vec![1, 3], vec![high | 2, high | 2, high | 1]]);
        assert_eq!(values.unwrap(), words.map(amplitude));
        assert!(split_output_bit(words.into_iter(), |rows| {
            (rows[0] < high).then(|| rows.iter().copied().map(amplitude).collect())
        })
        .is_none());
        assert!(split_output_bit([high; 2].into_iter(), |_| unreachable!()).is_none());
    }

    #[test]
    #[ignore = "bounded block probe; QUANTSIM_BENCH_STEP selects the prefix"]
    fn sycamore_bounded_prefix() {
        let depth: usize = std::env::var("QUANTSIM_BENCH_STEP")
            .unwrap()
            .parse()
            .unwrap();
        let c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let start = std::time::Instant::now();
        let value = try_batch(&c, depth, &[0]);
        eprintln!(
            "step={depth} seconds={:.9} result={value:?}",
            start.elapsed().as_secs_f64()
        );
    }

    #[test]
    #[ignore = "release measurement of the native block planner on the 53-wire template"]
    fn sycamore_indexed_prefix() {
        let c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let references = [
            (16, 1.049052859959821e-8, -2.9892007838906367e-10),
            (24, -2.3645856933019516e-9, -1.0571924201625507e-9),
            (32, 6.910973520410556e-9, 4.691452217512293e-9),
            (36, -1.2331893667154857e-8, -1.3484021631173242e-9),
            (40, -3.4364081194239055e-9, 7.999046951067237e-9),
            (44, 7.362167646531572e-9, 4.820346852519894e-9),
        ];
        for (depth, re, im) in references {
            let original = network::compile(&c, depth).unwrap();
            let reduced = network::peel(&c, depth, &[0]).unwrap();
            let begin = std::time::Instant::now();
            // A declined block plan must not start an unrestricted grouped fallback in this probe.
            let value = try_batch(&c, depth, &[0]);
            let elapsed = begin.elapsed();
            let error = value.map(|v| {
                let expected = Complex64::new(re, im);
                let error = (v[0] - expected).norm() / expected.norm();
                assert!(error < 2e-6, "step {depth}: {error:e}");
                error
            });
            // Compare the two topologies with the same search policy and cutoff.
            let cutoff = 1.15 * estimated_factor_visits(&c, depth);
            let candidate = |leaves: &[Leaf], address| {
                let (merges, peak) = plan::select(leaves, &[address], cutoff)?;
                let start = std::time::Instant::now();
                let value = evaluate::evaluate(leaves, &merges, &[address], peak)[0];
                Some((value, peak, start.elapsed()))
            };
            let full = candidate(&original, 0);
            let peeled = candidate(&reduced.leaves, reduced.addresses[0]);
            if let (Some((a, ..)), Some((b, ..))) = (full, peeled) {
                assert!((a - b * reduced.factors[0]).norm() < 2e-19);
            }
            eprintln!(
                "step {depth}: tensors {} -> {}, {:?}, relative error {error:?}, original {full:?}, reduced {peeled:?}",
                original.len(),
                reduced.leaves.len(),
                elapsed
            );
        }
    }
}
