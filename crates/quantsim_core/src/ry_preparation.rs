//! Repeated preparation with uniformly controlled Y rotations.
use crate::{
    circuit::Circuit,
    types::{Gate, Operation, Param},
};

/// A reusable Ry/CX circuit for a complete binary tree of conditional rotations.
///
/// Branch angles are in radians, in breadth-first order. Layer k has 2^k
/// angles indexed by the binary value of the k most significant wires and
/// rotates wire n-k-1. From the zero state, choosing branch angles from
/// subtree norms (signed components at the leaves) prepares real amplitudes.
/// Layout and scratch need O(2^n) storage. Rebinding uses a Walsh transform
/// and recomputes ambiguous f32 results with the original ordered sum.
/// Work is O(n 2^n) when every rounding is certified, O(4^n) in the worst case.
pub struct RyPreparation {
    circuit: Circuit,
    slots: Vec<usize>,
    sums: Vec<Estimate>,
}

impl RyPreparation {
    /// Differentiates the ideal real state from [Self::ideal_amplitudes_into].
    /// Given one weight per output amplitude, writes the angle derivatives of
    /// their weighted sum and returns that sum. For a differentiable objective
    /// of the state, supply its amplitude derivatives as the weights to obtain
    /// its angle gradient. The weights are held fixed during this contraction.
    ///
    /// Visits each branch once with one stack frame per level and no heap
    /// scratch. Zero parent amplitudes require no special case or division.
    /// Invalid dimensions or nonfinite inputs leave the gradient unchanged.
    pub fn ideal_pullback_into(
        angles: &[f64],
        weights: &[f64],
        gradient: &mut [f64],
    ) -> Result<f64, &'static str> {
        if !weights.len().is_power_of_two()
            || angles.len() != weights.len() - 1
            || gradient.len() != angles.len()
        {
            return Err("expected one weight per leaf and one derivative per branch");
        }
        if angles.iter().chain(weights).any(|x| !x.is_finite()) {
            return Err("expected finite branch angles and weights");
        }
        fn visit(i: usize, parent: f64, a: &[f64], w: &[f64], g: &mut [f64]) -> f64 {
            if i >= a.len() {
                return w[i - a.len()];
            }
            let (s, c) = (a[i] * 0.5).sin_cos();
            let l = visit(2 * i + 1, parent * c, a, w, g);
            let r = visit(2 * i + 2, parent * s, a, w, g);
            g[i] = (parent * 0.5) * (c * r - s * l);
            c * l + s * r
        }
        Ok(visit(0, 1., angles, weights, gradient))
    }

    /// Writes the ideal real amplitudes from a complete tree of conditional
    /// Ry angles acting on the zero state. Uses the branch order of [Self::new]
    /// and writes in ascending basis order. The output length must be a power
    /// of two and exactly one greater than the angle count. An empty tree
    /// prepares the scalar 1. Invalid input leaves the output unchanged.
    ///
    /// This evaluates the original f64 angles. [Self::circuit] exposes a
    /// decomposition with rounded f32 gate parameters, whose final amplitudes
    /// may differ. Use the circuit for stepping and gate-level results.
    /// Work is linear in the output length with constant auxiliary storage.
    pub fn ideal_amplitudes_into(angles: &[f64], out: &mut [f64]) -> Result<(), &'static str> {
        if !out.len().is_power_of_two() || angles.len() != out.len() - 1 {
            return Err("expected a complete branch tree and one output per leaf");
        }
        if angles.iter().any(|a| !a.is_finite()) {
            return Err("expected finite branch angles");
        }
        out[0] = 1.;
        let mut count = 1;
        while count < out.len() {
            // Expand backwards so children only overwrite consumed parents.
            for i in (0..count).rev() {
                let (s, c) = (0.5 * angles[count - 1 + i]).sin_cos();
                let parent = out[i];
                out[2 * i] = parent * c;
                out[2 * i + 1] = parent * s;
            }
            count *= 2;
        }
        Ok(())
    }

    /// Prepare independent branch-angle frames and evaluate each bound circuit.
    ///
    /// Each active lane retains one layout and its scratch arrays throughout
    /// this call. Consecutive frames of the same width on the lane reuse its
    /// layout. A width change releases the old layout. Frames use the same
    /// validation and angle order as [Self::new]. An invalid frame returns
    /// an error at its input index and skips its callback.
    ///
    /// The callback receives the frame index and a borrowed circuit. Return
    /// an owned state or readout before the lane rebinds the angles. The
    /// callback can return its own `Result` for execution errors. Results
    /// follow the input order. Scheduling, panic behavior and limits follow
    /// [crate::circuit::evaluate_batch]. The cap bounds concurrent layouts
    /// per invocation. Returned values can consume additional memory.
    ///
    /// ```
    /// use quantsim_core::ry_preparation::RyPreparation;
    /// use std::num::NonZeroUsize;
    ///
    /// let frames: &[&[f64]] = &[&[0.0], &[0.25], &[1.5]];
    /// let samples = RyPreparation::evaluate_batch(frames, NonZeroUsize::new(2).unwrap(),
    ///     |i, circuit| circuit.run_grouped_prefix(circuit.steps.len())
    ///         .map(|state| state.sample_wide(16, i as u64)));
    /// assert!(samples.iter().all(|s| matches!(s, Ok(Ok(v)) if v.len() == 16)));
    /// ```
    pub fn evaluate_batch<T: Send>(
        frames: &[&[f64]],
        max_active: std::num::NonZeroUsize,
        evaluate: impl Fn(usize, &Circuit) -> T + Sync,
    ) -> Vec<Result<T, &'static str>> {
        crate::circuit::map_with_workspace(
            frames.len(),
            max_active,
            || None::<Self>,
            |workspace, i| {
                let frame = frames[i];
                if let Some(plan) = workspace.as_mut().filter(|p| p.slots.len() == frame.len()) {
                    plan.update(frame)?;
                    return Ok(evaluate(i, plan.circuit()));
                }
                *workspace = None;
                let plan = workspace.insert(Self::new(frame)?);
                Ok(evaluate(i, plan.circuit()))
            },
        )
    }

    /// Builds the layout for 2^n - 1 branch angles, n >= 1.
    pub fn new(branch_angles: &[f64]) -> Result<Self, &'static str> {
        let size = branch_angles.len() + 1;
        if size < 2 || !size.is_power_of_two() {
            return Err("expected 2^n - 1 branch angles for n >= 1");
        }
        let n = size.trailing_zeros();
        let mut circuit = Circuit::new(n as usize);
        let mut slots = vec![0; size - 1];
        for layer in 0..n {
            let t = n - layer - 1;
            let count = 1usize << layer;
            for j in 0..count {
                let gray = j ^ (j >> 1);
                // Index the physical gates by Walsh row so updates can traverse
                // the transform in binary order.
                slots[count - 1 + gray] = circuit.steps.len();
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::Ry, vec![t], vec![0.])]);
                if count > 1 {
                    let next = (j + 1) % count;
                    let bit = (gray ^ (next ^ (next >> 1))).trailing_zeros();
                    circuit.steps.push(vec![Operation::new(
                        Gate::CX,
                        vec![t + 1 + bit, t],
                        vec![],
                    )]);
                }
            }
        }
        let mut plan = Self {
            circuit,
            slots,
            sums: vec![Estimate::default(); size / 2],
        };
        plan.update(branch_angles)?;
        Ok(plan)
    }

    pub fn circuit(&self) -> &Circuit {
        &self.circuit
    }

    /// Replaces every angle. Invalid input leaves the previous circuit intact.
    pub fn update(&mut self, angles: &[f64]) -> Result<(), &'static str> {
        if angles.len() != self.slots.len() {
            return Err("branch angle count differs from layout");
        }
        if angles
            .iter()
            .any(|a| !a.is_finite() || a.abs() > f32::MAX as f64)
        {
            return Err("branch angle outside finite f32 range");
        }
        let mut count = 1;
        while count <= angles.len() {
            let first = count - 1;
            let branch = &angles[first..first + count];
            let sums = &mut self.sums[..count];
            let slots = &self.slots[first..first + count];
            bind_layer(branch, sums, |index, angle| {
                self.circuit.steps[slots[index]][0].params[0] = Param::Scalar(angle);
            });
            count *= 2;
        }
        Ok(())
    }
}

fn bind_layer(branch: &[f64], scratch: &mut [Estimate], mut store: impl FnMut(usize, f32)) {
    let n = branch.len();
    if n < 4 {
        let a = 0. + branch[0];
        if n == 1 {
            store(0, a as f32);
        } else {
            store(0, ((a + branch[1]) / 2.) as f32);
            store(1, ((a - branch[1]) / 2.) as f32);
        }
        return;
    }

    let bound = estimate(branch, scratch);
    let check =
        |v: Estimate| bound.and_then(|(seq, trans)| certified(v.sum, seq * v.prefix + trans, n));
    // Short layers benefit little from packing rows and building sign tables.
    if n < 128 {
        for (group, values) in scratch.as_chunks::<4>().0.iter().enumerate() {
            let first = group * 4;
            let angles = match values.map(check) {
                [Some(a), Some(b), Some(c), Some(d)] => [a, b, c, d],
                _ => ordered_four(branch, first),
            };
            for (i, v) in angles.into_iter().enumerate() {
                store(first + i, v);
            }
        }
        return;
    }
    let mut masks = Vec::with_capacity(n / LANES);
    let mut count = 0;
    for (g, values) in scratch.as_chunks::<LANES>().0.iter().enumerate() {
        let mut mask = 0u16;
        for (i, v) in values.iter().enumerate() {
            if let Some(a) = check(*v) {
                store(g * LANES + i, a);
            } else {
                mask |= 1 << i;
            }
        }
        count += mask.count_ones() as usize;
        masks.push(mask);
    }
    if count == 0 {
        return;
    }
    // If most rows need ordered sums, aligned groups can also share
    // transfers across tiles. Otherwise pack only the uncertain rows.
    if n >= 4 * TILE && count > n - n / 4 {
        bind_tiles(branch, &masks, store);
    } else {
        let mut ids = [0; LANES];
        let mut used = 0;
        for (g, mut mask) in masks.into_iter().enumerate() {
            while mask != 0 {
                ids[used] = g * LANES + mask.trailing_zeros() as usize;
                mask &= mask - 1;
                used += 1;
                if used == LANES {
                    bind_batch(branch, ids, used, &mut store);
                    used = 0;
                }
            }
        }
        if used != 0 {
            bind_batch(branch, ids, used, &mut store);
        }
    }
}

const LANES: usize = u16::BITS as usize;
const BLOCK: usize = 32;
const TILE: usize = 256;
type Bits = [u64; LANES];
type Sums = [f64; LANES];
// Each Walsh sign factors into a sign for the block and a sign for
// the offset within it. XORing their sign bits negates even a signed
// zero exactly as in the scalar formula.
fn signs(ids: &[usize; LANES], b: usize) -> Bits {
    ids.map(|id| u64::from((id & b).count_ones() & 1) << 63)
}
#[inline]
fn accumulate<const SIZE: usize>(
    x: &[f64; SIZE],
    mask: &[Bits; SIZE],
    hi: Bits,
    mut sums: Sums,
) -> Sums {
    for (&v, lo) in x.iter().zip(mask) {
        for i in 0..LANES {
            sums[i] += f64::from_bits(v.to_bits() ^ hi[i] ^ lo[i]);
        }
    }
    sums
}
fn bind_batch(branch: &[f64], ids: [usize; LANES], used: usize, mut store: impl FnMut(usize, f32)) {
    let mask = std::array::from_fn(|i| signs(&ids, i));
    let mut sums = [0.; LANES];
    for (b, x) in branch.as_chunks::<BLOCK>().0.iter().enumerate() {
        sums = accumulate(x, &mask, signs(&ids, b * BLOCK), sums);
    }
    for i in 0..used {
        store(ids[i], (sums[i] / branch.len() as f64) as f32);
    }
}

#[derive(Clone, Copy, Default)]
struct Transfer {
    key: usize,
    input: Bits,
    output: Sums,
}

// At a fixed tile position, low row bits and high parity determine
// all the signs. Reuse the outgoing sums only for an identical sign
// pattern and bit-identical incoming sums in this immutable layer.
fn bind_tiles(branch: &[f64], masks: &[u16], mut store: impl FnMut(usize, f32)) {
    let ntiles = branch.len() / TILE;
    let mut transfers = vec![[Transfer::default(); 2]; ntiles];
    for low in (0..TILE).step_by(LANES) {
        let ids = std::array::from_fn(|i| low + i);
        let mask = std::array::from_fn(|i| signs(&ids, i));
        for k in 0..ntiles {
            // Bit reversal groups rows with shared sign prefixes.
            let high = k.reverse_bits() >> (usize::BITS - ntiles.trailing_zeros());
            let first = high * TILE + low;
            let mut pending = masks[first / LANES];
            if pending == 0 {
                continue;
            }
            let mut sums = [0.; LANES];
            for (idx, (tile, entries)) in branch
                .as_chunks::<TILE>()
                .0
                .iter()
                .zip(&mut transfers)
                .enumerate()
            {
                let parity = ((idx & high).count_ones() & 1) as usize;
                let entry = &mut entries[parity];
                let input = sums.map(f64::to_bits);
                // Zero marks an unused entry.
                if low + 1 != entry.key || input != entry.input {
                    entry.output = accumulate(tile, &mask, [(parity as u64) << 63; LANES], sums);
                    entry.key = low + 1;
                    entry.input = input;
                }
                sums = entry.output;
            }
            while pending != 0 {
                let i = pending.trailing_zeros() as usize;
                store(first + i, (sums[i] / branch.len() as f64) as f32);
                pending &= pending - 1;
            }
        }
    }
}
// Four consecutive Walsh rows share the same sign in the upper bits.
// The low two bits give the four sign patterns below. Every lane still
// accumulates in increasing branch order, including signed zeros.
fn ordered_four(branch: &[f64], start: usize) -> [f32; 4] {
    let (mut a, mut b, mut c, mut d) = (0., 0., 0., 0.);
    for (index, &block) in branch.as_chunks::<4>().0.iter().enumerate() {
        let [p, q, r, s] = if (index & (start >> 2)).count_ones().is_multiple_of(2) {
            block
        } else {
            block.map(|v| -v)
        };
        a = (((a + p) + q) + r) + s;
        b = (((b + p) - q) + r) - s;
        c = (((c + p) + q) - r) - s;
        d = (((d + p) - q) - r) + s;
    }
    [a, b, c, d].map(|sum| (sum / branch.len() as f64) as f32)
}

#[derive(Clone, Copy, Default)]
struct Estimate {
    sum: f64,
    prefix: f64,
}

// The error of sequential addition is controlled by the largest absolute
// prefix, since rounding acts on each partial sum. The tree's own error
// scales with depth times absolute input mass. See the bound derivation in
// https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/chemistry-readout/angle-updates.md.
fn estimate(branch: &[f64], sums: &mut [Estimate]) -> Option<(f64, f64)> {
    if branch.len() < 32 {
        return None;
    }
    let mut mass = 0.;
    let mut terms = 0usize;
    for (&theta, v) in branch.iter().zip(sums.iter_mut()) {
        *v = Estimate {
            sum: theta,
            prefix: theta.abs(),
        };
        mass += theta.abs();
        terms += usize::from(theta != 0.);
    }
    if terms == 0 {
        sums.fill(Estimate::default());
        return Some((0., 0.));
    }
    if terms as f64 * f64::EPSILON > 0.25 {
        return None;
    }
    crate::core::walsh::transform(sums, |a, b| {
        // A prefix either ends in the left half or contains the whole left
        // sum followed by a signed prefix of the right half.
        let prefix = a.prefix.max(a.sum.abs() + b.prefix);
        (a.sum, b.sum) = (a.sum + b.sum, a.sum - b.sum);
        a.prefix = prefix;
        b.prefix = prefix;
    });
    let levels = branch.len().trailing_zeros() as f64;
    Some((
        2. * terms as f64 * f64::EPSILON,
        (2. * levels * f64::EPSILON * mass).max(f64::MIN_POSITIVE),
    ))
}

fn certified(sum: f64, radius: f64, count: usize) -> Option<f32> {
    let low = ((sum - radius) / count as f64) as f32;
    let high = ((sum + radius) / count as f64) as f32;
    (low.to_bits() == high.to_bits()).then_some(low)
}

#[cfg(test)]
mod tests {
    #[test]
    fn ideal_pullback_matches_shifted_amplitudes() {
        use super::RyPreparation as Ry;
        for depth in 0..=7 {
            let n = 1 << depth;
            let w: Vec<_> = (0..n).map(|i| (i as f64 + 0.9).sin()).collect();
            let dot = |a: &[f64]| {
                let mut v = vec![0.; n];
                Ry::ideal_amplitudes_into(a, &mut v).unwrap();
                v.iter().zip(&w).map(|(x, y)| x * y).sum::<f64>()
            };
            for scale in [0., 1e-12, 7.] {
                let mut a: Vec<_> = (0..n - 1).map(|i| (i as f64).cos() * scale).collect();
                let mut g = vec![f64::NAN; n - 1];
                let value = Ry::ideal_pullback_into(&a, &w, &mut g).unwrap();
                assert!((value - dot(&a)).abs() < 2e-14);
                for i in 0..a.len() {
                    let old = a[i];
                    a[i] = old + std::f64::consts::PI;
                    let plus = dot(&a);
                    a[i] = old - std::f64::consts::PI;
                    let minus = dot(&a);
                    a[i] = old;
                    assert!((g[i] - (plus - minus) * 0.25).abs() < 2e-14);
                }
            }
        }
    }

    #[test]
    fn ideal_pullback_rejects_invalid_frames_before_writing() {
        for (angles, weights) in [
            (vec![], vec![]),
            (vec![], vec![1.]),
            (vec![1.], vec![0.; 3]),
            (vec![f64::NAN], vec![0.; 2]),
            (vec![1.], vec![0., f64::INFINITY]),
        ] {
            let mut g = [17.];
            assert!(super::RyPreparation::ideal_pullback_into(&angles, &weights, &mut g).is_err());
            assert_eq!(g, [17.]);
        }
    }

    #[test]
    fn ideal_tree_matches_individual_paths_and_reuses_output() {
        for depth in 0..=9 {
            let mut out = vec![f64::NAN; 1 << depth];
            for offset in [0., 1.25] {
                let angles: Vec<_> = (0..out.len() - 1)
                    .map(|i| (i as f64 * 1.71 + offset).cos() * 8.)
                    .collect();
                super::RyPreparation::ideal_amplitudes_into(&angles, &mut out).unwrap();
                for (i, value) in out.iter().enumerate() {
                    let mut node = 0;
                    let mut expected = 1.;
                    for bit in (0..depth).rev() {
                        let a = angles[node] / 2.;
                        let right = (i >> bit) & 1;
                        expected *= if right == 1 { a.sin() } else { a.cos() };
                        node = 2 * node + 1 + right;
                    }
                    assert!((expected - value).abs() < 2e-15);
                }
                assert!((out.iter().map(|x| x * x).sum::<f64>() - 1.).abs() < 3e-15);
            }
        }
    }

    #[test]
    fn ideal_tree_rejects_invalid_frames_before_writing() {
        for (len, angles) in [
            (0, vec![]),
            (3, vec![0.; 2]),
            (4, vec![0.; 2]),
            (4, vec![0., 0., f64::NAN]),
            (2, vec![f64::INFINITY]),
        ] {
            let mut out = vec![17.; len];
            assert!(super::RyPreparation::ideal_amplitudes_into(&angles, &mut out).is_err());
            assert_eq!(out, vec![17.; len]);
        }
    }

    use super::*;

    #[test]
    fn batch_rebinding_matches_independent_layouts_and_errors() {
        use std::num::NonZeroUsize;
        let frames: &[&[f64]] = &[
            &[0., -0.3, 0.7],
            &[0., f64::NAN, 0.],
            &[0.5, 0.3, -0.7],
            &[],
            &[1., 2.],
            &[0.75],
            &[1e90],
            &[-0.],
            &[0.1, -0.2, 0.3, -0.4, 0.5, 0.6, 0.7],
            &[0.3; 7],
        ];
        let read = |i: usize, c: &Circuit| {
            assert!(frames[i]
                .iter()
                .all(|z| z.is_finite() && z.abs() <= f32::MAX as f64));
            assert_eq!((1 << c.num_qubits) - 1, frames[i].len());
            let state = c.run_grouped_prefix(c.steps.len()).unwrap();
            let amps: Vec<_> = (0..1u128 << c.num_qubits)
                .map(|addr| {
                    let z = state.amplitude(addr).unwrap();
                    (z.re.to_bits(), z.im.to_bits())
                })
                .collect();
            (amps, state.sample_wide(128, i as u64))
        };
        let expected: Vec<_> = frames
            .iter()
            .enumerate()
            .map(|(i, frame)| RyPreparation::new(frame).map(|p| read(i, p.circuit())))
            .collect();
        for n in [1, 2, 3, 8, usize::MAX] {
            let cap = NonZeroUsize::new(n).unwrap();
            assert_eq!(RyPreparation::evaluate_batch(frames, cap, read), expected);
            assert!(RyPreparation::evaluate_batch(&[], cap, read).is_empty());
        }
    }

    fn ordered(branch: &[f64], gray: usize) -> f32 {
        let mut sum = 0.;
        for (b, &theta) in branch.iter().enumerate() {
            sum += if (gray & b).count_ones().is_multiple_of(2) {
                theta
            } else {
                -theta
            };
        }
        (sum / branch.len() as f64) as f32
    }

    #[test]
    fn packed_rows_preserve_individual_order_and_partial_batches() {
        let n = 256;
        let branch: Vec<_> = (0..n)
            .map(|i| [0.3, -0., f64::from_bits(1), 1.291, 0.77, -1.251, -0.011][i % 7])
            .collect();
        let ids = std::array::from_fn(|i| (i * 71 + 3) % n);
        for used in [1, 7, LANES - 1, LANES] {
            let mut output = Vec::new();
            bind_batch(&branch, ids, used, |i, v| output.push((i, v.to_bits())));
            let expected: Vec<_> = ids[..used]
                .iter()
                .map(|&i| (i, ordered(&branch, i).to_bits()))
                .collect();
            assert_eq!(output, expected);
        }
    }

    #[test]
    fn tiled_sums_match_each_ordered_row_after_perturbations() {
        let n = 4 * TILE;
        let mut scratch = vec![Estimate::default(); n];
        for pattern in [
            [0.003, 1.291, 0.77, -1.251],
            [
                f64::from(f32::MAX),
                -0.,
                -f64::from(f32::MAX),
                f64::from_bits(1),
            ],
        ] {
            let mut branch: Vec<_> = (0..n).map(|i| pattern[i % 4]).collect();
            for pos in [None, Some(TILE - 1), Some(2 * TILE), Some(n - 1)] {
                if let Some(i) = pos {
                    branch[i] = -1e-11;
                }
                let mut actual = vec![None; n];
                bind_layer(&branch, &mut scratch, |i, v| {
                    assert!(actual[i].replace(v.to_bits()).is_none())
                });
                for (i, bits) in actual.into_iter().enumerate() {
                    assert_eq!(bits, Some(ordered(&branch, i).to_bits()));
                }
            }
        }
    }

    #[test]
    fn transformed_angles_match_ordered_sums_at_rounding_boundaries() {
        let midpoint = 1. + 2f64.powi(-24);
        let large = f64::from(f32::MAX);
        let tiny = f64::from_bits(1);
        let mut scratch = [Estimate::default(); 128];
        for pattern in [
            [midpoint, midpoint.next_up(), midpoint.next_down(), midpoint],
            [large, 1., -large, 1.],
            [tiny, -tiny, -0., 0.],
            [2f64.powi(-150), -2f64.powi(-149), tiny, 0.],
            [0.3, 0.1, 0.7, -0.2],
            [-0.; 4],
        ] {
            for length in [1, 2, 4, 16, 32, 128] {
                let branch = (0..length).map(|i| pattern[i % 4]).collect::<Vec<_>>();
                bind_layer(&branch, &mut scratch[..length], |gray, angle| {
                    assert_eq!(angle.to_bits(), ordered(&branch, gray).to_bits());
                });
            }
        }
        assert_eq!(certified(midpoint, f64::EPSILON, 1), None);
        assert_eq!(certified(1., f64::EPSILON, 1), Some(1.));
    }

    #[test]
    fn updates_signed_branches_and_rejects_partial_updates() {
        let mut plan = RyPreparation::new(&[0.; 7]).unwrap();
        for a in [[0.7, -1., 2., 0., 0.2, -0.8, 4.2], [0.; 7]] {
            plan.update(&a).unwrap();
            assert!(plan.update(&[1.]).is_err());
            let mut invalid = [1.; 7];
            invalid[6] = f64::NAN;
            assert!(plan.update(&invalid).is_err());
            let mut expected = vec![1.];
            for k in 0..3 {
                let count = 1 << k;
                expected = expected
                    .iter()
                    .zip(&a[count - 1..])
                    .flat_map(|(c, theta)| {
                        let (s, b) = (theta / 2.).sin_cos();
                        [c * b, c * s]
                    })
                    .collect();
            }
            let addresses = (0..8u32).map(Into::into).collect::<Vec<_>>();
            let circuit = plan.circuit();
            let batch = circuit
                .amplitudes_prefix(circuit.steps.len(), &addresses)
                .unwrap();
            for (z, c) in batch.amplitudes().iter().zip(expected) {
                assert!((z.re - c).abs() < 2e-7 && z.im.abs() < 2e-7);
            }
        }
        assert!(RyPreparation::new(&[0.; 2]).is_err());
    }
}
