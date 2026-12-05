//! Pointwise evaluation of diagonal interactions with wire-local preparation.
//! Extra addresses witness that the full grouped solver cannot detach a wire.
use super::{
    grouped_gate_parameter,
    phase_update::{active_operands, PhaseKind},
    split::contradicts_product,
    Circuit, MIN_PROBE_WIRES,
};
use num_complex::Complex64;

struct Phase {
    mask: u128,
    weight: Complex64,
}

fn bits(mut mask: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let i = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(i)
    })
}

struct Factor {
    wires: u128,
    values: Vec<Complex64>,
}

// Factors stay in append order. For a join, take inputs in reverse order,
// including the leading ONE from the full grouped tensor product. If all
// operands share one factor, keep its slot and multiplication history.
fn join(factors: &mut Vec<Factor>, mask: u128) -> &mut Factor {
    let last = factors.iter().rposition(|f| f.wires & mask != 0).unwrap();
    if factors[last].wires & mask == mask {
        return &mut factors[last];
    }
    let mut combined = factors.remove(last);
    for v in &mut combined.values {
        *v = Complex64::ONE * *v;
    }
    for i in (0..last).rev() {
        if factors[i].wires & mask != 0 {
            let f = factors.remove(i);
            combined.wires |= f.wires;
            for (v, r) in combined.values.iter_mut().zip(f.values) {
                *v *= r;
            }
        }
    }
    factors.push(combined);
    factors.last_mut().unwrap()
}

pub(in crate::core) enum Attempt {
    Ready(Vec<Complex64>),
    Retry(RealRetry),
}

pub(in crate::core) struct RealRetry {
    wires: Vec<super::Wire>,
    phases: Vec<Phase>,
    points: Vec<u128>,
    columns: Vec<Vec<(usize, usize)>>,
    count: usize,
}

// Only called after successful compact validation, with the mapped addresses
// already checked. The estimate caps the initial projected factor buffers.
pub(in crate::core) fn plan_batch(
    circuit: &Circuit,
    depth: usize,
    addresses: impl ExactSizeIterator<Item = u128>,
) -> Option<Attempt> {
    let n = circuit.num_qubits;
    if !(MIN_PROBE_WIRES..=128).contains(&n) {
        return None;
    }
    // At most 8 MiB of complex slots across all the initial factors.
    // Apply the limit before consuming or allocating mapped addresses.
    const MAX_SLOTS: usize = (8 << 20) / size_of::<Complex64>();
    let queries = addresses.len();
    let size = queries.checked_add(1 + 3 * n)?;
    if size > MAX_SLOTS / n {
        return None;
    }
    let columns = circuit.steps.get(..depth)?;
    let start = columns
        .iter()
        .position(|c| c.iter().any(|op| op.qubits.len() > 1))?;
    let operations = columns[start..].iter().flatten();
    if operations
        .clone()
        .any(|op| op.qubits.len() != 1 && PhaseKind::of(&op.id).is_none())
    {
        return None;
    }
    let mut wires = circuit.execute_product_prefix(start, true).ok()?.wires;
    let mut anchors = vec![0u128; n];
    let mut groups: Vec<_> = (0..n).map(|j| 1u128 << j).collect();
    let mut phases = Vec::new();
    // A wire remains independent until the first phase with multiple
    // active operands. Freeze its prepared pair at that point. Subsequent
    // projections check that the wire never detaches from its factor.
    for op in operations {
        let param = grouped_gate_parameter(op, &circuit.registry).ok()?;
        let Some(kind) = PhaseKind::of(&op.id) else {
            let q = op.qubits[0] as usize;
            if anchors[q] != 0 {
                return None;
            }
            wires[q].apply_single(op, &circuit.registry, param).ok()?;
            continue;
        };
        let (weight, clifford) = kind.weight(param);
        if weight == Complex64::ONE {
            continue;
        }
        let Some(mask) = active_operands(
            &op.qubits,
            |q| {
                let q = q as usize;
                if anchors[q] == 0 {
                    wires[q].basis_bit()
                } else {
                    None
                }
            },
            |mask: &mut u128, q| *mask |= 1 << q,
        ) else {
            continue;
        };
        if mask.is_power_of_two() {
            let q = mask.trailing_zeros() as usize;
            if anchors[q] == 0 {
                wires[q].multiply_one_phase(weight, clifford);
                continue;
            }
        } else {
            for q in bits(mask) {
                if anchors[q] == 0 {
                    anchors[q] = mask;
                }
            }
            let union = bits(mask).fold(0, |m, q| m | groups[q]);
            for q in bits(union) {
                groups[q] = union;
            }
        }
        phases.push(Phase { mask, weight });
    }
    // Require the total projected slots to be smaller than the largest
    // dense factor that would arise if all the witnesses hold.
    let width = groups.iter().map(|g| g.count_ones()).max()?;
    if width < MIN_PROBE_WIRES as u32
        || 1usize.checked_shl(width).is_some_and(|len| len <= size * n)
    {
        return None;
    }
    let mut points = Vec::with_capacity(size);
    points.push(0);
    for (q, &m) in anchors.iter().enumerate() {
        let bit = 1u128 << q;
        points.extend([bit, m & !bit, m]);
    }
    let offset = points.len();
    points.extend(addresses);
    let initial = evaluate(&wires, &phases, &points, offset, |v, q| {
        let i = 1 + 3 * q;
        contradicts_product(v[0], v[i], v[i + 1], v[i + 2])
    });
    let (step, q) = match initial {
        Ok(result) => return Some(Attempt::Ready(result)),
        Err(failed) => failed,
    };
    let alternative = phases[..=step]
        .iter()
        .any(|p| p.mask & (1 << q) != 0 && p.mask != anchors[q] && p.mask.count_ones() > 1);
    let real = |q: usize| {
        let [a, b] = wires[q].amplitudes;
        a.im == 0. && b.im == 0. && a.re.abs() != b.re.abs()
    };
    if !alternative && !real(q) {
        return None;
    }
    let columns = repack(&mut points[..offset], &anchors, &phases);
    if alternative && columns[q].len() >= 2 {
        match evaluate(&wires, &phases, &points, offset, |v, q| {
            columns[q]
                .iter()
                .any(|&(lo, hi)| contradicts_product(v[0], v[1 + q], v[lo], v[hi]))
        }) {
            Ok(result) => return Some(Attempt::Ready(result)),
            Err((_, q)) if !real(q) => return None,
            _ => {}
        }
    } else if !real(q) {
        return None;
    }
    // Real rows may fail the exact split even when the phases cancel.
    // Add spread columns within the same storage and dense-size limits.
    let total_limit = MAX_SLOTS.min(1usize.checked_shl(width).unwrap_or(usize::MAX) - 1);
    let count = ((total_limit / n - size) / (n + 1)).min(16);
    Some(Attempt::Retry(RealRetry {
        wires,
        phases,
        points,
        columns,
        count,
    }))
}

impl RealRetry {
    pub(in crate::core) fn run(self) -> Option<Vec<Complex64>> {
        let Self {
            wires,
            phases,
            mut points,
            mut columns,
            count,
        } = self;
        let n = wires.len();
        let offset = 1 + 3 * n;
        let requests = points.split_off(offset);
        // Low-weight columns can stay real even after complex phases on
        // unrelated pairs. Each joint point serves both operand checks.
        let neighbors = (count / 2).min((n - 1) / 2);
        for distance in 1..=neighbors {
            for q in 0..n {
                let r = (q + distance) % n;
                let j = points.len();
                points.push((1 << q) | (1 << r));
                columns[q].push((1 + r, j));
                columns[r].push((1 + q, j));
            }
        }
        let end = u128::MAX >> (128 - n);
        for base in [end, end / 3, 2 * (end / 3)]
            .into_iter()
            .chain((1u128..).map(|i| i.wrapping_mul(0x9e3779b97f4a7c15d1b54a32d192ed03) & end))
            .take(count - neighbors)
        {
            let i = points.len();
            points.push(base);
            for (q, cols) in columns.iter_mut().enumerate() {
                let j = points.len();
                let bit = 1u128 << q;
                points.push(base ^ bit);
                cols.push(if base & bit == 0 { (i, j) } else { (j, i) });
            }
        }
        let offset = points.len();
        points.extend(requests);
        evaluate(&wires, &phases, &points, offset, |v, q| {
            let pairs = || columns[q].iter().map(|&(lo, hi)| (v[lo], v[hi]));
            pairs().any(|(c, d)| contradicts_product(v[0], v[1 + q], c, d))
                || super::real_rows::incompatible(v[0], v[1 + q], pairs())
        })
        .ok()
    }
}

// Reuse the original probe slots. Pair interactions share their singleton
// points and both operands can use the same joint point. Keep every original
// column, then fit as many distinct alternatives as the budget permits.
fn repack(probes: &mut [u128], anchors: &[u128], phases: &[Phase]) -> Vec<Vec<(usize, usize)>> {
    let n = anchors.len();
    for q in 0..n {
        probes[1 + q] = 1 << q;
    }
    let mut used = 1 + n;
    let mut columns = vec![Vec::new(); n];
    let mut insert = |q: usize, mask: u128| {
        let low = mask & !(1 << q);
        let lo = probes[..used].iter().position(|&x| x == low);
        let hi = probes[..used].iter().position(|&x| x == mask);
        if used + usize::from(lo.is_none()) + usize::from(hi.is_none()) > probes.len() {
            return;
        }
        let mut append = |x| {
            probes[used] = x;
            used += 1;
            used - 1
        };
        let pair = (
            lo.unwrap_or_else(|| append(low)),
            hi.unwrap_or_else(|| append(mask)),
        );
        if !columns[q].contains(&pair) {
            columns[q].push(pair);
        }
    };
    for (q, &mask) in anchors.iter().enumerate() {
        if mask != 0 {
            insert(q, mask);
        }
    }
    for phase in phases {
        if phase.mask.count_ones() > 1 {
            for q in bits(phase.mask) {
                insert(q, phase.mask);
            }
        }
    }
    columns
}

// Every column pair differs only at the tested wire. Projection to a
// factor preserves this property even before all mask operands have joined.
fn evaluate(
    wires: &[super::Wire],
    phases: &[Phase],
    points: &[u128],
    offset: usize,
    witnessed: impl Fn(&[Complex64], usize) -> bool,
) -> Result<Vec<Complex64>, (usize, usize)> {
    let mut factors = Vec::with_capacity(wires.len());
    for (q, wire) in wires.iter().enumerate() {
        let pair = wire.amplitudes;
        let bit = 1u128 << q;
        factors.push(Factor {
            wires: bit,
            values: points
                .iter()
                .map(|i| pair[usize::from(i & bit != 0)])
                .collect(),
        });
    }
    for (step, &Phase { mask, weight }) in phases.iter().enumerate() {
        let factor = join(&mut factors, mask);
        for (v, i) in factor.values.iter_mut().zip(points) {
            if i & mask == mask {
                *v *= weight;
            }
        }
        if mask.count_ones() > 1 {
            let v = &factor.values;
            for q in bits(factor.wires) {
                if !witnessed(v, q) {
                    return Err((step, q));
                }
            }
        }
    }
    let mut result = vec![Complex64::ONE; points.len() - offset];
    for f in factors {
        for (v, r) in result.iter_mut().zip(&f.values[offset..]) {
            *v *= r;
        }
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::super::{z_eigenvalue, Gate, Operation};
    use super::*;
    use crate::{core::compact::AmplitudeBatchMethod, BasisIndex};
    fn try_batch(c: &Circuit, depth: usize, points: &[u128]) -> Option<Vec<Complex64>> {
        match super::plan_batch(c, depth, points.iter().copied())? {
            Attempt::Ready(v) => Some(v),
            Attempt::Retry(r) => r.run(),
        }
    }

    fn gate(c: &mut Circuit, g: Gate, q: &[u32], x: &[f32]) {
        c.steps.push(vec![Operation::new(g, q.into(), x.into())]);
    }
    fn prep(n: usize) -> Circuit {
        let mut c = Circuit::new(n);
        for j in 0..n as u32 {
            gate(&mut c, Gate::Ry, &[j], &[0.21 + 0.09 * j as f32]);
        }
        c
    }
    fn star(n: usize) -> Circuit {
        let mut c = prep(n);
        for j in 1..n as u32 {
            gate(&mut c, Gate::CZ, &[0, j], &[]);
        }
        c
    }
    fn bits(z: Complex64) -> (u64, u64) {
        (z.re.to_bits(), z.im.to_bits())
    }

    #[test]
    fn multiple_components_triple_joins_and_spectators_match_full_export() {
        let mut c = prep(16);
        // Add complex amplitudes, an untouched spectator and two smaller
        // components. Join three components in a different order than labels.
        gate(&mut c, Gate::Rx, &[4], &[-0.4]);
        gate(&mut c, Gate::Rz, &[10], &[0.93]);
        gate(&mut c, Gate::CZ, &[12, 14], &[]);
        gate(&mut c, Gate::CCZPow, &[0, 3, 5], &[0.28]);
        gate(&mut c, Gate::CRz, &[1, 4], &[-0.7]);
        gate(&mut c, Gate::ZPow, &[2], &[-0.34]);
        gate(&mut c, Gate::CCZ, &[4, 2, 5], &[]);
        for q in [11, 10, 9, 8, 7, 6, 13] {
            gate(&mut c, Gate::CZPow, &[q, 2], &[0.37]);
        }
        gate(&mut c, Gate::ZPow, &[4], &[0.25]);
        gate(&mut c, Gate::CZPow, &[10, 2], &[2.]);
        let depth = c.steps.len();
        let expected = c.run_grouped_prefix(depth).unwrap();
        assert_eq!(expected.largest_group_size(), 13);
        for start in (0..1u128 << 16).step_by(256) {
            let points: Vec<_> = (start..start + 256).rev().collect();
            let actual = try_batch(&c, depth, &points).unwrap();
            for (i, z) in points.into_iter().zip(actual) {
                assert_eq!(bits(z), bits(expected.amplitude(i).unwrap()));
            }
        }
    }

    #[test]
    fn public_batch_remaps_addresses_in_order_and_does_not_change_sampling() {
        let mut c = star(16);
        gate(&mut c, Gate::CRz, &[5, 14], &[0.19]);
        let depth = c.steps.len();
        let expected = c.run_grouped_prefix(depth).unwrap();
        gate(&mut c, Gate::X, &[3], &[]);
        gate(&mut c, Gate::CX, &[3, 8], &[]);
        gate(&mut c, Gate::SWAP, &[5, 11], &[]);
        let depth = c.steps.len();
        let shots = || c.run_grouped_prefix(depth).unwrap().sample_wide(128, 311);
        let before = shots();
        let requested = [0u128, 0x3f0a, 0xffff, 0x3f0a, 0x200, 8];
        let batch = c
            .amplitudes_prefix(depth, &requested.map(BasisIndex::from))
            .unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::ProjectedPhase);
        for (mut i, z) in requested.into_iter().zip(batch.amplitudes()) {
            if ((i >> 5) ^ (i >> 11)) & 1 != 0 {
                i ^= (1 << 5) | (1 << 11);
            }
            if i & 8 != 0 {
                i ^= 1 << 8;
            }
            assert_eq!(bits(*z), bits(expected.amplitude(i ^ 8).unwrap()));
        }
        assert_eq!(shots(), before);
        assert!(c
            .amplitudes_prefix(depth, &[BasisIndex::from(1u128 << 16)])
            .is_err());
    }

    #[test]
    fn cancellations_tiny_phases_fixed_inputs_and_late_mixing_decline() {
        let mut c = star(16);
        c.steps[2][0] = Operation::new(Gate::H, vec![2], vec![]);
        let try_it = |c: &Circuit| try_batch(c, c.steps.len(), &[0, 3, 65535]);
        assert!(try_it(&c).is_some());
        for g in [Gate::CZ, Gate::H] {
            let wires: &[u32] = if g == Gate::CZ { &[0, 2] } else { &[3] };
            gate(&mut c, g, wires, &[]);
            assert!(try_it(&c).is_none());
            let b = c
                .amplitudes_prefix(c.steps.len(), &[BasisIndex::from(3u32)])
                .unwrap();
            assert_ne!(b.method(), AmplitudeBatchMethod::ProjectedPhase);
            c.steps.pop();
        }
        c.steps[16][0] = Operation::new(Gate::CRz, vec![0, 1], vec![1e-15]);
        assert!(try_it(&c).is_none());
        c.steps[16][0] = Operation::new(Gate::CZ, vec![0, 1], vec![]);
        c.steps[0].clear();
        assert!(try_it(&c).is_none());
        assert!(try_batch(&star(8), 15, &[0]).is_none());
        assert!(try_batch(&star(10), 19, &vec![0; 1024]).is_none());
        // Reject a huge projection before reading its iterator.
        assert!(super::plan_batch(
            &star(32),
            63,
            (0..1_000_000).map(|_| panic!("oversized projection"))
        )
        .is_none());
        assert!(try_batch(&star(129), 257, &[0]).is_none());
    }

    #[test]
    fn alternative_columns_survive_repeated_cancellations_and_triple_interactions() {
        let mut c = star(14);
        gate(&mut c, Gate::CZ, &[2, 1], &[]);
        gate(&mut c, Gate::CCZPow, &[4, 3, 1], &[0.28]);
        gate(&mut c, Gate::CZ, &[1, 0], &[]);
        gate(&mut c, Gate::CZ, &[1, 2], &[]);
        gate(&mut c, Gate::CRz, &[9, 7], &[-0.7]);
        gate(&mut c, Gate::ZPow, &[2], &[-0.34]);
        let depth = c.steps.len();
        let expected = c.run_grouped_prefix(depth).unwrap();
        assert_eq!(expected.largest_group_size(), 14);
        for start in (0..1u128 << 14).step_by(256) {
            let mut points: Vec<_> = (start..start + 256).rev().collect();
            points.push(start + 3);
            let requested: Vec<_> = points.iter().map(|&x| BasisIndex::from(x)).collect();
            let batch = c.amplitudes_prefix(depth, &requested).unwrap();
            assert_eq!(batch.method(), AmplitudeBatchMethod::ProjectedPhase);
            for (i, &z) in points.into_iter().zip(batch.amplitudes()) {
                assert_eq!(bits(z), bits(expected.amplitude(i).unwrap()));
            }
        }
    }

    #[test]
    fn true_detachment_after_successful_alternative_still_declines() {
        let mut c = star(16);
        c.steps[1][0] = Operation::new(Gate::H, vec![1], vec![]);
        gate(&mut c, Gate::CZ, &[1, 2], &[]);
        gate(&mut c, Gate::CZ, &[0, 1], &[]);
        assert!(try_batch(&c, c.steps.len(), &[3]).is_some());
        gate(&mut c, Gate::CZ, &[1, 2], &[]);
        assert_eq!(
            c.run_grouped_prefix(c.steps.len())
                .unwrap()
                .largest_group_size(),
            15
        );
        // Later reconnection cannot justify skipping the intermediate split check.
        gate(&mut c, Gate::CZ, &[1, 3], &[]);
        assert!(try_batch(&c, c.steps.len(), &[3]).is_none());
    }

    #[test]
    fn crowded_probe_budget_retains_original_columns_and_valid_alternatives() {
        let n = 16;
        let anchors: Vec<_> = (0..n).map(|q| 1 | (1 << q.max(1))).collect();
        let mut phases = Vec::new();
        for mask in 1u128..(1 << n) {
            if (2..=3).contains(&mask.count_ones()) {
                phases.push(Phase {
                    mask,
                    weight: -Complex64::ONE,
                });
            }
        }
        let mut points = vec![0; 1 + 3 * n];
        let columns = repack(&mut points, &anchors, &phases);
        for (q, cols) in columns.iter().enumerate() {
            assert_eq!(points[cols[0].1], anchors[q]);
            for &(lo, hi) in cols {
                assert_eq!(points[lo] & (1 << q), 0);
                assert_eq!(points[lo] ^ points[hi], 1 << q);
            }
        }
        assert_eq!(
            points
                .iter()
                .collect::<std::collections::HashSet<_>>()
                .len(),
            points.len()
        );
    }

    #[test]
    fn interleaved_preparation_and_reduced_phases_match_grouped_at_each_boundary() {
        let mut c = Circuit::new(14);
        gate(&mut c, Gate::Ry, &[0], &[0.37]);
        for q in 1..11 {
            gate(&mut c, Gate::Rx, &[q], &[0.41 + q as f32 * 0.08]);
            gate(&mut c, Gate::ZPow, &[q], &[-0.15]);
            gate(&mut c, Gate::CZ, &[q, 0], &[]);
        }
        let prefix = c.steps.len();
        // Wire 11 stays independent across a phase with a zero input.
        gate(&mut c, Gate::CCZPow, &[0, 1, 11], &[0.31]);
        gate(&mut c, Gate::X, &[11], &[]);
        gate(&mut c, Gate::X, &[12], &[]);
        // Two ones retain the global phase on the first operand.
        gate(&mut c, Gate::CRz, &[12, 11], &[-0.79]);
        gate(&mut c, Gate::CCZPow, &[1, 12, 11], &[0.82]);
        gate(&mut c, Gate::CCZPow, &[12, 0, 2], &[0.51]);
        // H on a wire previously used as a fixed phase input.
        gate(&mut c, Gate::H, &[12], &[]);
        gate(&mut c, Gate::CCZ, &[12, 8, 11], &[]);
        gate(&mut c, Gate::Ry, &[11], &[-1.23]);
        gate(&mut c, Gate::CZ, &[12, 11], &[]);
        // Independent gates in the same column.
        c.steps.push(vec![
            Operation::new(Gate::H, vec![13], vec![]),
            Operation::new(Gate::CRz, vec![9, 7], vec![0.29]),
        ]);
        for depth in prefix..=c.steps.len() {
            let expected = c.run_grouped_prefix(depth).unwrap();
            for start in (0..1u128 << 14).step_by(64) {
                let points: Vec<_> = (start..start + 64).collect();
                let actual = try_batch(&c, depth, &points).unwrap();
                for (i, z) in points.into_iter().zip(actual) {
                    assert_eq!(
                        bits(z),
                        bits(expected.amplitude(i).unwrap()),
                        "depth={depth} index={i}"
                    );
                }
            }
        }
        gate(&mut c, Gate::Ry, &[12], &[0.52]);
        assert!(try_batch(&c, c.steps.len(), &[3]).is_none());
    }

    #[test]
    fn tiny_uncertified_input_cannot_be_treated_as_fixed() {
        let mut c = star(16);
        c.steps[15][0] = Operation::new(Gate::Ry, vec![15], vec![1e-25]);
        gate(&mut c, Gate::H, &[15], &[]);
        assert!(try_batch(&c, c.steps.len(), &[0]).is_none());
    }

    #[test]
    fn real_retry_matches_every_grouped_value_and_retains_block_priority() {
        let mut c = star(16);
        for q in (1..16).rev() {
            gate(&mut c, Gate::CZ, &[q, 0], &[]);
        }
        let req: Vec<_> = (0..64u128)
            .map(|i| BasisIndex::from(i * 65535 / 63))
            .collect();
        assert_eq!(
            c.amplitudes_prefix(c.steps.len(), &req).unwrap().method(),
            AmplitudeBatchMethod::Blocks
        );
        gate(&mut c, Gate::CCZ, &[0, 1, 15], &[]);
        let depth = c.steps.len();
        let g = c.run_grouped_prefix(depth).unwrap();
        assert_eq!(g.largest_group_size(), 16);
        for start in (0..65536u128).step_by(256) {
            let r: Vec<_> = (start..start + 256).rev().map(BasisIndex::from).collect();
            let b = c.amplitudes_prefix(depth, &r).unwrap();
            assert_eq!(b.method(), AmplitudeBatchMethod::ProjectedPhase);
            for (address, z) in r.iter().zip(b.amplitudes()) {
                assert_eq!(bits(*z), bits(g.amplitude_wide(address).unwrap()));
            }
        }
    }

    #[test]
    fn wide_real_retry_matches_scalar_ordered_product() {
        for n in [32, 64, 100, 128] {
            let mut c = star(n);
            let p = c.run_grouped_prefix(n).unwrap();
            let end = n as u32 - 1;
            for q in (1..=end).rev() {
                gate(&mut c, Gate::CZ, &[q, 0], &[]);
            }
            gate(&mut c, Gate::CCZ, &[0, 1, end], &[]);
            let high = 1u128 << end;
            let last = high | (high - 1);
            let req: [u128; 64] =
                std::array::from_fn(|i| last / 63 * i as u128 + (last % 63) * i as u128 / 63);
            let expected = req.map(|x| {
                let v = |q: u32| p.singleton(q).unwrap().amplitudes[((x >> q) & 1) as usize];
                let sign = z_eigenvalue(1.);
                let mut z = Complex64::ONE * v(1) * v(0);
                if x & 3 == 3 {
                    z *= sign;
                }
                for q in 2..=end {
                    z = Complex64::ONE * z * v(q);
                    if x & 1 != 0 && (x >> q) & 1 != 0 {
                        z *= sign;
                    }
                }
                for q in (1..=end).rev() {
                    if x & 1 != 0 && (x >> q) & 1 != 0 {
                        z *= sign;
                    }
                }
                if x & (high | 3) == (high | 3) {
                    z *= sign;
                }
                Complex64::ONE * z
            });
            let direct =
                try_batch(&c, c.steps.len(), &req).unwrap_or_else(|| panic!("declined {n}"));
            assert!(direct.iter().map(|z| bits(*z)).eq(expected.map(bits)));
            let b = c
                .amplitudes_prefix(c.steps.len(), &req.map(BasisIndex::from))
                .unwrap();
            assert_eq!(b.method(), AmplitudeBatchMethod::ProjectedPhase);
            assert!(b
                .amplitudes()
                .iter()
                .map(|z| bits(*z))
                .eq(expected.map(bits)));
        }
    }

    #[test]
    fn wide_star_matches_independent_scalar_ordered_product() {
        for (n, ring) in [32, 64, 100, 128]
            .into_iter()
            .flat_map(|n| [(n, false), (n, true)])
        {
            let mut c = star(n);
            let end = n as u32 - 1;
            // Same 128 seeded interactions as the public timing fixture.
            let mut seed = 311u64;
            let mut next = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                (seed >> 32) as u32
            };
            let mut pairs = Vec::new();
            if ring {
                for (a, b) in (1..=end)
                    .map(|q| (q, q % end + 1))
                    .chain((1..end).map(|q| (0, q)))
                {
                    gate(&mut c, Gate::CZ, &[a, b], &[]);
                    pairs.push((a, b, z_eigenvalue(1.)));
                }
            }
            for _ in 0..128 {
                let a = next() % n as u32;
                let b = (a + 1 + next() % end) % n as u32;
                let angle = next() as i32 as f32 * 5e-10;
                gate(&mut c, Gate::CZPow, &[a, b], &[angle]);
                pairs.push((a, b, z_eigenvalue(f64::from(angle))));
            }
            let high = 1u128 << end;
            let last = high | (high - 1);
            let requested: [u128; 64] =
                std::array::from_fn(|i| last / 63 * i as u128 + (last % 63) * i as u128 / 63);
            let p = c.run_grouped_prefix(n).unwrap();
            let expected = requested.map(|x| {
                let v = |q: u32| p.singleton(q).unwrap().amplitudes[((x >> q) & 1) as usize];
                let mut z = Complex64::ONE * v(1) * v(0);
                let minus = z_eigenvalue(1.);
                if x & 3 == 3 {
                    z *= minus;
                }
                for j in 2..=end {
                    z = Complex64::ONE * z * v(j);
                    if x & 1 != 0 && (x >> j) & 1 != 0 {
                        z *= minus;
                    }
                }
                for &(a, b, phase) in &pairs {
                    if (x >> a) & 1 != 0 && (x >> b) & 1 != 0 {
                        z *= phase;
                    }
                }
                Complex64::ONE * z
            });
            for interleaved in [false, true] {
                if interleaved {
                    let mut prep = c.steps.drain(..2 * n - 1).collect::<Vec<_>>();
                    let edges = prep.split_off(n);
                    let mut prep = prep.into_iter();
                    let mut steps = vec![prep.next().unwrap()];
                    for (single, edge) in prep.zip(edges) {
                        steps.extend([single, edge]);
                    }
                    c.steps.splice(..0, steps);
                }
                // Guard the wide test before asking the automatic API to execute.
                let direct = try_batch(&c, c.steps.len(), &requested).unwrap();
                let batch = c
                    .amplitudes_prefix(c.steps.len(), &requested.map(BasisIndex::from))
                    .unwrap();
                assert_eq!(batch.method(), AmplitudeBatchMethod::ProjectedPhase);
                assert!(direct.iter().map(|z| bits(*z)).eq(expected.map(bits)));
                assert!(batch
                    .amplitudes()
                    .iter()
                    .map(|z| bits(*z))
                    .eq(expected.map(bits)));
            }
        }
    }
}
