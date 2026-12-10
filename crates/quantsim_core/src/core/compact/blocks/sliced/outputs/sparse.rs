//! Partition a sparse set of requested rows before opening output indices.
use super::*;

struct Cell {
    base: u128,
    free: u128,
    parent: usize,
}

// Two full cubes that differ on one fixed bit have a full cube as their union.
// Process the bits once; every row belongs to exactly one final cube.
fn group_rows(order: &mut [(u128, usize)], mut varying: u128) {
    order.sort_unstable();
    let mut cells = Vec::with_capacity(order.len());
    for rows in order.chunk_by(|a, b| a.0 == b.0) {
        cells.push(Cell {
            base: rows[0].0,
            free: 0,
            parent: cells.len(),
        });
    }
    while varying != 0 {
        let bit = varying & varying.wrapping_neg();
        varying ^= bit;
        for low in 0..cells.len() {
            if cells[low].parent != low || cells[low].base & bit != 0 {
                continue;
            }
            let target = cells[low].base | bit;
            if let Ok(high) = cells.binary_search_by_key(&target, |c| c.base) {
                if cells[high].parent == high && cells[low].free == cells[high].free {
                    cells[low].free |= bit;
                    cells[high].parent = low;
                }
            }
        }
    }
    // Parent indices always decrease, so one forward pass resolves all roots.
    for (i, rows) in order.chunk_by_mut(|a, b| a.0 == b.0).enumerate() {
        let root = cells[cells[i].parent].parent;
        cells[i].parent = root;
        for row in rows {
            row.0 = cells[root].base;
        }
    }
    order.sort_unstable();
}

pub(super) fn try_groups(
    leaves: Vec<Leaf>,
    addresses: &[u128],
    active: u128,
    varying: u128,
    budget: f64,
    workspace: usize,
) -> Option<Vec<Complex64>> {
    // Reserve the original network, sorted row mapping, group boundaries and
    // scattered result. Each group works on a private copy of the network.
    let rows = addresses.len();
    // The temporary cell table is dropped before the word/range/result tables.
    let row_storage = size_of::<(u128, usize)>()
        + size_of::<Cell>().max(size_of::<u128>() + size_of::<usize>() + size_of::<Complex64>());
    let workspace = workspace.checked_sub(resident(&leaves) + rows * row_storage)?;
    let mut order: Vec<_> = addresses
        .iter()
        .enumerate()
        .map(|(i, w)| (w & active, i))
        .collect();
    let one_search = search_charge(&leaves);
    // Each varying bit probes at most one neighbor per unique row by binary
    // search, plus two sorts for grouping and scattering.
    let group_charge =
        16. * rows as f64 * (1 + rows.ilog2()) as f64 * (2 + varying.count_ones()) as f64;
    if group_charge + one_search > 0.04 * (budget + one_search) {
        return None;
    }
    group_rows(&mut order, varying);
    let words: Vec<_> = order.iter().map(|&(_, i)| addresses[i] & active).collect();
    let mut ends = Vec::with_capacity(rows);
    let mut end = 0;
    for group in order.chunk_by(|a, b| a.0 == b.0) {
        end += group.len();
        ends.push(end);
    }

    // The caller already paid for the first search. Reserve that same
    // setup cost for every additional group and divide the remaining work.
    let setup = ends.len() as f64 * one_search + group_charge;
    if setup > 0.04 * (budget + one_search) {
        return None;
    }
    // partition::search charges its tree trials to each group's share before
    // accepting its numeric plan, so the sum also covers every internal search.
    let per_group = (budget + one_search - setup) / ends.len() as f64;
    let mut workspace = workspace.checked_sub(ends.len() * size_of::<Cube>())?;
    let source_bytes = resident(&leaves);
    // Merges carry at most MAX_RANK live axes. Allow for Vec capacity and
    // scalar cut assignment/result arrays while this group's plan is in use.
    let plan_bytes = leaves.len()
        * (size_of::<plan::Merge>() + 2 * plan::MAX_RANK * size_of::<usize>())
        + 8 * size_of::<usize>();
    let reserve =
        plan_bytes + 256 * (size_of::<u128>() + size_of::<Complex64>() + size_of::<usize>());

    let mut cubes = Vec::with_capacity(ends.len());
    let mut start = 0;
    for &end in &ends {
        let group = &words[start..end];
        let varying = group.iter().fold(0, |m, w| m | (w ^ group[0]));
        let available = workspace.checked_sub(reserve)?;
        if source_bytes > available {
            return None;
        }
        let cube = prepare(
            leaves.clone(),
            group[0],
            varying,
            group.len(),
            per_group,
            available,
            cubes.last(),
        )?;
        let retained = resident(&cube.leaves)
            + cube.plan.cuts.capacity() * size_of::<usize>()
            + cube.plan.merges.capacity() * size_of::<plan::Merge>()
            + cube
                .plan
                .merges
                .iter()
                .map(|m| m.axes.capacity() * size_of::<usize>())
                .sum::<usize>();
        workspace = workspace.checked_sub(retained)?;
        cubes.push(cube);
        start = end;
    }
    drop(leaves);
    // Plan every group before executing. Reading in reverse releases later
    // groups first, preserving the workspace allowance used for each search.
    let mut values = vec![Complex64::ZERO; rows];
    while let Some(cube) = cubes.pop() {
        let end = ends.pop().unwrap();
        let start = ends.last().copied().unwrap_or(0);
        for ((_, i), z) in order[start..end].iter().zip(cube.read(&words[start..end])) {
            values[*i] = z;
        }
    }
    Some(values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_group_of_an_irregular_query_set_contains_exactly_its_requested_rows() {
        let bits = [0, 6, 17, 126, 127];
        let mut words: Vec<u128> = (0u32..32)
            .filter(|i| i.count_ones() != 3)
            .map(|i| {
                bits.iter()
                    .enumerate()
                    .fold(0, |w, (j, &q)| w | (u128::from((i >> j) & 1) << q))
            })
            .collect();
        words.extend([0, 1, u128::from(1u8) << 127]);
        words.reverse();
        let mut rows: Vec<_> = words.iter().enumerate().map(|(i, &w)| (w, i)).collect();
        group_rows(&mut rows, bits.into_iter().fold(0, |m, q| m | 1u128 << q));
        let mut visited = vec![false; words.len()];
        for group in rows.chunk_by(|a, b| a.0 == b.0) {
            let mut unique = Vec::new();
            let mut varying = 0u128;
            for &(base, idx) in group {
                assert!(!std::mem::replace(&mut visited[idx], true));
                varying |= base ^ words[idx];
                unique.push(words[idx]);
            }
            unique.sort_unstable();
            unique.dedup();
            assert_eq!(unique.len(), 1usize << varying.count_ones());
        }
        assert!(visited.into_iter().all(|v| v));
    }

    #[test]
    fn complete_cubes_can_vary_on_either_end_of_a_word() {
        for bit in [1, 1u128 << 127] {
            let other = u128::MAX ^ bit;
            let words = [other, bit, u128::MAX, 0, other, bit];
            let mut rows: Vec<_> = words.iter().enumerate().map(|(i, &w)| (w, i)).collect();
            group_rows(&mut rows, u128::MAX);
            assert_eq!(
                rows,
                [(0, 1), (0, 3), (0, 5), (other, 0), (other, 2), (other, 4)]
            );
        }
    }
}
