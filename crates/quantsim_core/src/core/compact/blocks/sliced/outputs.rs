//! Keep varying terminal bras as output dimensions. Internal cuts still sum.
use super::super::{MAX_LEAVES, MAX_QUERIES};
use super::*;
mod sparse;

// The compiler assigns two internal axes per two-wire gate (one leaf).
pub(super) const OUTPUT_BASE: usize = 2 * MAX_LEAVES;

fn packed(mask: u128, word: u128) -> usize {
    let mut bits = mask;
    let mut result = 0;
    let mut place = 1;
    while bits != 0 {
        let bit = bits & bits.wrapping_neg();
        result |= place * usize::from(word & bit != 0);
        place <<= 1;
        bits ^= bit;
    }
    result
}

pub(super) fn try_batch(
    leaves: Vec<Leaf>,
    addresses: &[u128],
    budget: f64,
    workspace: usize,
) -> Option<Vec<Complex64>> {
    let &first = addresses.first()?;
    if addresses.len() > MAX_QUERIES {
        return None;
    }
    let active = leaves.iter().fold(0, |m, l| m | l.mask);
    let varying = addresses.iter().fold(0, |m, &v| m | (first ^ v)) & active;
    if varying.count_ones() > MAX_QUERIES.ilog2() {
        return sparse::try_groups(leaves, addresses, active, varying, budget, workspace);
    }
    read_region(leaves, addresses, varying, budget, workspace)
}

/// Contract the entire enclosing output cube, then gather the requested rows.
pub(super) fn read_region(
    leaves: Vec<Leaf>,
    addresses: &[u128],
    varying: u128,
    budget: f64,
    workspace: usize,
) -> Option<Vec<Complex64>> {
    let cube = prepare(
        leaves,
        *addresses.first()?,
        varying,
        addresses.len(),
        budget,
        workspace,
        None,
    )?;
    Some(cube.read(addresses))
}

fn leaf_bytes(l: &Leaf) -> usize {
    l.values.capacity() * size_of::<Complex64>() + l.axes.capacity() * size_of::<usize>()
}

fn resident(leaves: &Vec<Leaf>) -> usize {
    leaves.capacity() * size_of::<Leaf>() + leaves.iter().map(leaf_bytes).sum::<usize>()
}

// A terminal leaf with two rows is a free binary output axis. Every free
// axis must occur exactly once; the remaining leaves are projected in place.
fn open_outputs(leaves: &mut [Leaf], first: u128, varying: u128) -> Option<()> {
    let mut seen = 0;
    for leaf in leaves {
        if leaf.mask & varying == 0 {
            project(std::slice::from_mut(leaf), first);
        } else {
            if !leaf.mask.is_power_of_two() || seen & leaf.mask != 0 {
                return None;
            }
            seen |= leaf.mask;
            leaf.axes
                .insert(0, OUTPUT_BASE + leaf.mask.trailing_zeros() as usize);
            leaf.mask = 0;
        }
    }
    (seen == varying).then_some(())
}

fn output_reserve(count: usize, slices: usize) -> usize {
    count * (2 * size_of::<Complex64>() + size_of::<usize>())
        + slices * (size_of::<u128>() + 2 * size_of::<usize>())
}

pub(in crate::core::compact::blocks) struct BoundedOutputs {
    pub values: Vec<Complex64>,
    pub slices: usize,
}

/// Contract a small output cube with serial kernels and explicit operand storage.
pub(in crate::core::compact::blocks) fn bounded_outputs(
    mut leaves: Vec<Leaf>,
    addresses: &[u128],
    workspace: usize,
    budget: u64,
    spent: &mut u64,
    peak: &mut u64,
    tensor_target: &mut Option<usize>,
) -> Option<BoundedOutputs> {
    let proposed = tensor_target.take().unwrap_or(usize::MAX);
    let &first = addresses.first()?;
    let n = addresses.len();
    let varying = addresses
        .iter()
        .fold(0, |mask, &addr| mask | (addr ^ first));
    if n > MAX_QUERIES || varying.count_ones() > MAX_QUERIES.ilog2() {
        return None;
    }
    open_outputs(&mut leaves, first, varying)?;
    let largest = leaves.iter().map(leaf_bytes).max()?;
    let entries = leaves.iter().map(|l| l.values.len()).max()?;
    // Each preliminary merge emits at most the larger input. Vacated
    // slots can retain their old allocation until the final retain().
    let ranks = leaves.iter().map(|l| l.axes.len()).max()?;
    let internals = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .filter(|&&e| e < OUTPUT_BASE)
        .max()
        .map_or(0, |e| e + 1);
    // Neighbor owner slots and the pending fold queue. Every successful
    // merge enqueues its (nonexpanding) output axes and the surviving node.
    let fold_control = if leaves.len() > 1 {
        size_of::<usize>() * (internals + 2 * leaves.len() * (ranks + 2))
    } else {
        0
    };
    let fold_peak = resident(&leaves) + (leaves.len() + 3) * largest + fold_control;
    // Projecting the detectors and checking the input shapes precedes admission.
    // The fold fee charged below already covers these visits on success.
    *spent = (leaves.len() as u64 * (ranks as u64 + 2)).min(budget);
    *peak = resident(&leaves) as u64;
    let entries = entries as u64;
    let mut fold_work = entries
        .checked_mul(2 * entries + 4)?
        .checked_mul(leaves.len() as u64)?;
    if fold_peak > workspace || fold_work >= budget {
        return None;
    }
    *spent = fold_work;
    *peak = fold_peak as u64;
    fold_small_with(&mut leaves, evaluate::merge_scalar_bounded);
    // Retain() leaves a slot for each discarded tensor. Give that space back
    // before pricing the order and its numerical operands. If the allocator
    // moves the vector, both the old and new headers can briefly be live.
    if leaves.capacity() > leaves.len() {
        let headers = leaves.len() * size_of::<Leaf>();
        let moving_peak = resident(&leaves) + headers;
        let move_work = headers.div_ceil(size_of::<usize>()) as u64;
        if moving_peak <= workspace && move_work <= budget - fold_work {
            leaves.shrink_to_fit();
            fold_work += move_work;
            *spent = fold_work;
            *peak = (*peak).max(moving_peak as u64);
        }
    }
    // The partition search can cut at most eight binary axes. Reserve the
    // scatter arrays and space to reorder the largest leaf's cut rows.
    let count = 1 << varying.count_ones();
    let inputs =
        resident(&leaves) + leaves.iter().map(leaf_bytes).max()? + n * size_of::<Complex64>();
    let reserved = inputs + output_reserve(count, 256);
    let scratch = workspace.checked_sub(reserved)?;
    // Read the shape (including graph incidences) when reserving partition
    // control storage, even when this check declines before any trial.
    let shape_work = if leaves.len() > 1 {
        leaves.iter().map(|l| 16 + 12 * l.axes.len() as u64).sum()
    } else {
        0
    };
    let setup = fold_work + (16 * (256 * count + n)) as u64 + shape_work;
    let limit = budget.checked_sub(setup)?.min(1 << 53) as f64;
    *spent = setup;
    let (plan, planning_work) = if leaves.len() == 1 {
        (
            partition::Plan {
                cuts: Vec::new(),
                merges: Vec::new(),
                peak: 0,
                workspace_bytes: 0,
                planning_bytes: 0,
                work: 1.,
            },
            0.,
        )
    } else {
        let proposal_bytes = scratch.min(proposed);
        let planning_bytes = partition::planning_workspace(&leaves, limit, proposal_bytes);
        if planning_bytes > scratch {
            return None;
        }
        *peak = (*peak).max((reserved + planning_bytes) as u64);
        let mut planning = 0.;
        let decision = partition::attempt(&leaves, limit, proposal_bytes, &mut planning);
        *spent += planning.ceil() as u64;
        decision?
    };
    let mut plan = plan;
    let owned_axes = |m: &plan::Merge| {
        m.axes.capacity() * size_of::<usize>() + usize::from(m.axes.capacity() != 0) * 16
    };
    let tree = plan.merges.capacity() * size_of::<plan::Merge>()
        + plan.cuts.capacity() * size_of::<usize>()
        + plan.merges.iter().map(owned_axes).sum::<usize>();
    let inputs = resident(&leaves) + 32 * leaves.len() + tree;
    let packing = inputs + leaves.iter().map(leaf_bytes).max()? + 8192 + 64 * (ranks + 1);
    if packing > workspace {
        return None;
    }
    let (metadata, pricing_work) = evaluate::BoundedKernels::preparation(&leaves, &plan.merges);
    let pricing_peak = inputs + metadata + 8192;
    if pricing_peak > workspace || pricing_work > budget.checked_sub(*spent)? {
        return None;
    }
    *peak = (*peak).max(packing.max(pricing_peak) as u64);
    *spent += pricing_work;
    // Prepare the cut rows once. Kernel pricing can now use their actual
    // order and storage without allocating a duplicate of any input tensor.
    for leaf in &mut leaves {
        pack_rows(leaf, &plan.cuts);
    }
    let kernels = evaluate::BoundedKernels::new(&leaves, &plan.merges);
    // The numerical tree needs the matrix layouts and root output order.
    // Drop internal axis lists once the layouts own their permutations.
    let mut execution_inputs = inputs;
    if let Some((_, internal)) = plan.merges.split_last_mut() {
        for m in internal {
            execution_inputs -= owned_axes(m);
            m.axes = Vec::new();
        }
        for leaf in &mut leaves {
            if leaf.axes.capacity() != 0 {
                execution_inputs -= leaf.axes.capacity() * size_of::<usize>() + 16;
                leaf.axes = Vec::new();
            }
        }
    }
    let work = setup
        .checked_add((plan.work + planning_work).ceil() as u64)?
        .checked_add(pricing_work)?;
    if work > budget {
        return None;
    }
    let slices = 1 << plan.cuts.len();
    let workspace_bytes = execution_inputs
        // Only the sorted positions coexist with the numerical tree. Each
        // binary cut assignment is its own position in the enumeration.
        + output_reserve(count, 0) + slices * size_of::<usize>()
        + n * size_of::<Complex64>()
        + kernels.workspace(leaves.len(), &plan.merges)?;
    if workspace_bytes > workspace {
        // The search priced tensor payloads. The compiled order also needs
        // indices, pack buffers and cache controls. Subtract its measured
        // excess from this tree's payload quote to request a smaller order.
        *tensor_target = plan
            .workspace_bytes
            .checked_sub(workspace_bytes - workspace)
            .filter(|&bytes| bytes > 0 && bytes < scratch.min(proposed));
        return None;
    }
    *spent = work;
    *peak = (*peak).max(workspace_bytes as u64);
    let values = scatter_packed_outputs(leaves, &plan, varying, addresses, Some(kernels));
    Some(BoundedOutputs { values, slices })
}

struct Cube {
    leaves: Vec<Leaf>,
    plan: partition::Plan,
    varying: u128,
}

impl Cube {
    fn reusable_plan(
        &self,
        leaves: &[Leaf],
        budget: f64,
        workspace: usize,
    ) -> Option<&partition::Plan> {
        (self.leaves.len() == leaves.len()
            && self
                .leaves
                .iter()
                .zip(leaves)
                .all(|(a, b)| a.axes == b.axes)
            && self.plan.fits(budget, workspace))
        .then_some(&self.plan)
    }

    fn read(self, addresses: &[u128]) -> Vec<Complex64> {
        if self.varying == 0 {
            vec![contract(self.leaves, self.plan); addresses.len()]
        } else {
            read_outputs(self.leaves, &self.plan, self.varying, addresses)
        }
    }
}

fn prepare(
    mut leaves: Vec<Leaf>,
    first: u128,
    varying: u128,
    rows: usize,
    budget: f64,
    workspace: usize,
    previous: Option<&Cube>,
) -> Option<Cube> {
    // Allow space to repack the largest leaf when grouping cut assignments.
    let inputs = resident(&leaves) + leaves.iter().map(leaf_bytes).max().unwrap_or(0);
    let workspace = workspace.checked_sub(inputs + rows * size_of::<Complex64>())?;
    let (budget, workspace) = if varying == 0 {
        project(&mut leaves, first);
        super::super::pin::simplify(&mut leaves);
        (budget, workspace)
    } else {
        open_outputs(&mut leaves, first, varying)?;
        // Reserve output tables, compensated sums and scatter mappings.
        let count = 1usize << varying.count_ones();
        let reserve = output_reserve(count, 256);
        let readout_work = 16. * (256 * count + rows) as f64;
        (budget - readout_work, workspace.checked_sub(reserve)?)
    };
    fold_small(&mut leaves);
    // Check the actual projected axes after value-dependent pinning. Only
    // structural instructions are copied; every group has fresh tensor data.
    let reusable = previous.and_then(|c| c.reusable_plan(&leaves, budget, workspace));
    #[cfg(test)]
    if std::env::var_os("QUANTSIM_TRACE_SUBBATCH_PLAN").is_some() {
        eprintln!(
            "subbatch plan {} leaves={} open={varying:x}",
            if reusable.is_some() { "hit" } else { "build" },
            leaves.len()
        );
    }
    let plan = match reusable {
        Some(plan) => plan.clone(),
        None => partition::search(&leaves, budget, workspace)?,
    };
    #[cfg(test)]
    let plan = if varying != 0 && std::env::var_os("QUANTSIM_SECOND_SLOT").is_some() {
        partition::second_slot(&leaves, plan, workspace)
    } else {
        plan
    };
    Some(Cube {
        leaves,
        plan,
        varying,
    })
}

pub(super) fn read_outputs(
    mut leaves: Vec<Leaf>,
    plan: &partition::Plan,
    varying: u128,
    addresses: &[u128],
) -> Vec<Complex64> {
    for leaf in &mut leaves {
        pack_rows(leaf, &plan.cuts);
    }
    scatter_packed_outputs(leaves, plan, varying, addresses, None)
}

fn scatter_packed_outputs(
    leaves: Vec<Leaf>,
    plan: &partition::Plan,
    varying: u128,
    addresses: &[u128],
    bounded: Option<evaluate::BoundedKernels>,
) -> Vec<Complex64> {
    let root_axes = plan
        .merges
        .last()
        .map_or_else(|| &leaves[0].axes, |m| &m.axes);
    let output_bit = |edge: usize| packed(varying, 1u128 << (edge - OUTPUT_BASE));
    let free: Vec<_> = (0..1usize << root_axes.len())
        .map(|row| {
            root_axes
                .iter()
                .rev()
                .enumerate()
                .filter(|(j, _)| row & (1 << j) != 0)
                .map(|(_, &e)| output_bit(e))
                .sum::<usize>()
        })
        .collect();
    let mut sums = vec![Complex64::ZERO; 1usize << varying.count_ones()];
    let mut errors = vec![Complex64::ZERO; sums.len()];
    let accumulate = |i: usize, row: &[Complex64]| {
        let fixed = plan
            .cuts
            .iter()
            .enumerate()
            .filter(|(bit, e)| **e >= OUTPUT_BASE && i & (1 << bit) != 0)
            .map(|(_, &e)| output_bit(e))
            .sum::<usize>();
        for (&offset, &z) in free.iter().zip(row) {
            let k = fixed | offset;
            let y = z - errors[k];
            let next = sums[k] + y;
            errors[k] = (next - sums[k]) - y;
            sums[k] = next;
        }
    };
    if let Some(kernels) = bounded {
        kernels.read(
            &leaves,
            &plan.merges,
            1 << plan.cuts.len(),
            |i| i as u128,
            accumulate,
        );
    } else {
        let assignments: Vec<_> = (0..1u128 << plan.cuts.len()).collect();
        evaluate::slice_outputs(&leaves, &plan.merges, &assignments, accumulate);
    }
    addresses
        .iter()
        .map(|&word| sums[packed(varying, word)])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::compact::blocks;

    fn fixture() -> Vec<Leaf> {
        [[2, 0, 1], [4, 3, 0], [1, 5, 3], [5, 2, 4]]
            .into_iter()
            .enumerate()
            .map(|(i, axes)| {
                let mask = [1 << 127, 0, 1 << 3, 1 << 51][i];
                let values = (0..if mask == 0 { 8 } else { 16 })
                    .map(|j| {
                        Complex64::new(
                            ((7 * i + 5 * j) % 11) as f64 - 5.,
                            ((2 * i + 3 * j * j) % 7) as f64 - 3.,
                        )
                    })
                    .collect();
                Leaf {
                    axes: axes.to_vec(),
                    mask,
                    values,
                }
            })
            .collect()
    }

    #[test]
    fn open_outputs_keep_high_bits_fixed_rows_and_request_order() {
        let leaves = fixture();
        let base = 1u128 << 51;
        let queries = [base | 8, base, base | 1u128 << 127, base | 8];
        let expected: Vec<Complex64> = queries
            .iter()
            .map(|&addr| {
                (0..64)
                    .map(|e| {
                        leaves
                            .iter()
                            .map(|l| {
                                let k = l.axes.iter().fold(0, |acc, i| acc * 2 + ((e >> i) & 1));
                                l.row(addr)[k]
                            })
                            .product::<Complex64>()
                    })
                    .sum()
            })
            .collect();
        assert_eq!(
            try_batch(leaves.clone(), &queries, 20e9, 64 << 20).unwrap(),
            expected
        );
        assert_eq!(
            try_batch(leaves.clone(), &[base; 3], 20e9, 64 << 20).unwrap(),
            vec![expected[1]; 3]
        );
        assert!(try_batch(leaves.clone(), &queries, 20e9, 128).is_none());
        assert!(try_batch(leaves, &queries, 1., 64 << 20).is_none());
    }

    #[test]
    fn reuse_requires_ordered_axes_and_contracts_fresh_projected_rows() {
        let (budget, workspace) = (20e9, 1 << 20);
        let first = prepare(fixture(), 0, 8, 2, budget, workspace, None).unwrap();
        let base = 1 << 51;
        let fresh = prepare(fixture(), base, 8, 2, budget, workspace, None).unwrap();
        assert!(first
            .reusable_plan(&fresh.leaves, budget, workspace)
            .is_some());
        let mut different = fresh.leaves.clone();
        different[0].axes.reverse();
        assert_ne!(different[0].axes, fresh.leaves[0].axes);
        assert!(first.reusable_plan(&different, budget, workspace).is_none());
        different = fresh.leaves.clone();
        different.swap(0, 1);
        assert!(first.reusable_plan(&different, budget, workspace).is_none());
        let reused = prepare(fixture(), base, 8, 2, budget, workspace, Some(&first)).unwrap();
        let expected = fresh.read(&[base, base | 8]);
        assert_ne!(first.read(&[0, 8]), expected);
        assert_eq!(reused.read(&[base, base | 8]), expected);
    }

    #[test]
    fn projection_that_pins_an_axis_falls_back_to_a_fresh_plan() {
        let (budget, workspace) = (20e9, 1 << 20);
        let mut leaves = fixture();
        // Only the high output row fixes the first internal axis to zero.
        let row_bit = leaves[0].mask;
        leaves[0].values[12..16].fill(Complex64::ZERO);
        let first = prepare(leaves.clone(), 0, 0, 1, budget, workspace, None).unwrap();
        let fresh = prepare(leaves.clone(), row_bit, 0, 1, budget, workspace, None).unwrap();
        assert!(first
            .reusable_plan(&fresh.leaves, budget, workspace)
            .is_none());
        let next = prepare(leaves, row_bit, 0, 1, budget, workspace, Some(&first)).unwrap();
        assert_eq!(next.read(&[row_bit]), fresh.read(&[row_bit]));
    }

    #[test]
    fn two_distant_subcubes_match_the_exhaustive_complex_sum() {
        let mut leaves = fixture();
        let mut far = 0u128;
        for q in 64..77 {
            far |= 1u128 << q;
            leaves.push(Leaf {
                axes: vec![],
                mask: 1u128 << q,
                values: vec![Complex64::ONE, Complex64::I],
            });
        }
        let words = [far | 8, 0, far, 8, far | 8];
        let expected = words.map(|addr| {
            (0..64)
                .map(|assignment| {
                    leaves
                        .iter()
                        .map(|leaf| {
                            let i = leaf
                                .axes
                                .iter()
                                .fold(0, |i, edge| 2 * i + ((assignment >> edge) & 1));
                            leaf.row(addr)[i]
                        })
                        .product::<Complex64>()
                })
                .sum::<Complex64>()
        });
        assert_ne!(expected[0], expected[3]);
        assert_eq!(try_batch(leaves, &words, 20e9, 64 << 20).unwrap(), expected);
    }

    #[test]
    fn distant_requests_fit_separately_and_still_obey_the_total_budget() {
        for n in [13, 128] {
            let leaves: Vec<_> = (0..n)
                .map(|q| Leaf {
                    axes: vec![],
                    mask: 1u128 << q,
                    values: vec![Complex64::ONE; 2],
                })
                .collect();
            let words = [u128::MAX, 0, u128::MAX];
            if n == 13 {
                // Each scalar search can run separately on this allowance.
                // Together their charged setup alone exceeds its planning share.
                for fixed in [0, u128::MAX] {
                    assert!(try_value(leaves.clone(), &[fixed], 24e6, 0.).is_some());
                }
                assert!(try_value(leaves.clone(), &words, 24e6, 0.).is_none());
            }
            assert!(try_batch(leaves.clone(), &words, 1e6, 64 << 20).is_none());
            assert!(try_batch(leaves.clone(), &words, 20e9, 256).is_none());
            assert_eq!(
                try_batch(leaves, &words, 20e9, 64 << 20).unwrap(),
                [Complex64::ONE; 3]
            );
        }
    }

    #[test]
    fn a_cut_on_an_output_selects_its_destination_while_other_cuts_sum() {
        let (a, b) = (OUTPUT_BASE + 127, OUTPUT_BASE + 3);
        // Ax i is internal; cutting i and a leaves only b as root index.
        let mat = |axes, vals: [f64; 4]| Leaf {
            axes,
            mask: 0,
            values: vals.into_iter().map(Complex64::from).collect(),
        };
        let leaves = vec![
            mat(vec![a, 0], [1., 2., 3., 4.]),
            mat(vec![0, b], [-2., 5., 4., -3.]),
        ];
        let plan = partition::Plan {
            cuts: vec![a, 0],
            merges: vec![plan::Merge {
                left: 0,
                right: 1,
                axes: vec![b],
                mask: 3,
                cache: plan::Cache::None,
            }],
            peak: 256,
            workspace_bytes: 256,
            planning_bytes: 0,
            work: 0.,
        };
        let qs = [1u128 << 127, 8, (1u128 << 127) | 8, 0, 8];
        let z = read_outputs(leaves, &plan, (1u128 << 127) | 8, &qs);
        assert_eq!(z, [10., -1., 3., 6., -1.].map(Complex64::from));
    }

    #[test]
    #[ignore = "bounded production entry at a requested depth"]
    fn native_sliced_output_benchmark() {
        let c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let d = std::env::var("QUANTSIM_BENCH_STEP")
            .unwrap()
            .parse()
            .unwrap();
        let ws = std::env::var("QUANTSIM_QUERY_WIRES").unwrap_or_else(|_| "0,1".into());
        let bits: Vec<u32> = ws.split(',').map(|v| v.parse().unwrap()).collect();
        assert!(bits.len() <= 8 && bits.iter().all(|&q| (q as usize) < c.num_qubits));
        let qs: Vec<_> = (0..(1usize << bits.len()))
            .map(|i| {
                bits.iter()
                    .enumerate()
                    .fold(0u128, |acc, (j, w)| acc | (((i as u128 >> j) & 1) << w))
            })
            .collect();
        let mode = std::env::var("QUANTSIM_OUTPUT_MODE").unwrap_or_default();
        let now = std::time::Instant::now();
        let batch = if mode == "fixed" {
            None
        } else {
            blocks::try_batch(&c, d, &qs)
        };
        let batch_s = now.elapsed().as_secs_f64();
        let now = std::time::Instant::now();
        let individual: Option<Vec<_>> = if mode == "batch" {
            None
        } else {
            qs.iter()
                .map(|&q| blocks::try_batch(&c, d, &[q]).map(|v| v[0]))
                .collect()
        };
        eprintln!("output-batch step={d} bits={ws} batch_s={batch_s:.6} fixed_s={:.6} batch={batch:?} fixed={individual:?}",now.elapsed().as_secs_f64());
        if let (Some(batch), Some(fixed)) = (batch, individual) {
            for (a, b) in batch.into_iter().zip(fixed) {
                assert!((a - b).norm() <= 2e-11 * b.norm().max(1e-16));
            }
        }
    }
}
