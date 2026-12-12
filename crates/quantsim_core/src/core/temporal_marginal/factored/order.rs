//! Plan the charge contraction from the incidence graph alone. First absorb
//! neighbours whose product cannot increase rank. Search the remaining graph
//! with twelve deterministic randomized greedy starts, then improve local
//! subtrees and root the result on the two-observable detector.
use super::{heap_bytes as list_bytes, Meter, Order, Tensor};
mod greedy;
mod refine;
mod rng;
mod slice;

type Join = (usize, usize);

fn axes_bytes(axes: &[Vec<usize>]) -> u64 {
    list_bytes::<Vec<usize>>(axes.len())
        + axes
            .iter()
            .map(|a| list_bytes::<usize>(a.capacity()))
            .sum::<u64>()
}

struct Fold {
    axes: Vec<Vec<usize>>,
    ids: Vec<usize>,
    joins: Vec<Join>,
}

fn fold(axes: &[Vec<usize>], live: u64, meter: &mut Meter) -> Option<Fold> {
    let n = axes.len();
    let slots = n.checked_mul(2)?.checked_sub(1)?;
    let edges = axes.iter().map(Vec::len).sum::<usize>();
    meter.charge((8 * n + 4 * edges) as u64)?;
    // The sum of the live boundary ranks falls with every contraction. The
    // extra copy allows both old operands and the new boundary to coexist.
    meter.space(
        live + list_bytes::<Option<Vec<usize>>>(slots)
            + 2 * list_bytes::<usize>(edges)
            + list_bytes::<Join>(n)
            + list_bytes::<Vec<usize>>(n)
            + list_bytes::<usize>(n),
    )?;
    let mut terms = Vec::with_capacity(slots);
    terms.extend(axes.iter().cloned().map(Some));
    let mut joins = Vec::with_capacity(n - 1);
    loop {
        let mut best = None;
        for (i, term) in terms.iter().enumerate() {
            meter.charge(1)?;
            let Some(a) = term else { continue };
            meter.charge((terms.len() - i) as u64)?;
            for (j, term) in terms.iter().enumerate().skip(i + 1) {
                let Some(b) = term else { continue };
                meter.charge((8 + a.len() * (1 + b.len())) as u64)?;
                let shared = a.iter().filter(|axis| b.contains(axis)).count();
                let rank = a.len() + b.len() - 2 * shared;
                if shared > 0 && rank <= a.len().max(b.len()) {
                    let key = (rank, usize::MAX - shared, i, j);
                    if best.is_none_or(|old| key < old) {
                        best = Some(key);
                    }
                }
            }
        }
        let Some((rank, _, i, j)) = best else { break };
        let a = terms[i].take()?;
        let b = terms[j].take()?;
        meter.charge((4 + 2 * a.len() * b.len()) as u64)?;
        let mut merged = Vec::with_capacity(rank);
        merged.extend(a.iter().filter(|e| !b.contains(e)).copied());
        merged.extend(b.iter().filter(|e| !a.contains(e)).copied());
        terms.push(Some(merged));
        joins.push((i, j));
    }
    let remaining = n - joins.len();
    let mut ids = Vec::with_capacity(remaining);
    let mut axes = Vec::with_capacity(remaining);
    for (i, term) in terms.into_iter().enumerate() {
        if let Some(ax) = term {
            ids.push(i);
            axes.push(ax);
        }
    }
    Some(Fold { ids, axes, joins })
}

/// Reroot the unrooted binary tree at the last source. The non-Hermitian
/// detector is applied only at the scalar output, after every packed join.
fn root_at_detector(n: usize, joins: &[Join], live: u64, meter: &mut Meter) -> Option<Vec<Join>> {
    if n < 2 || joins.len() != n - 1 {
        return None;
    }
    let size = 2 * n - 2;
    let missing = usize::MAX;
    meter.space(
        live + list_bytes::<[usize; 3]>(size)
            + list_bytes::<usize>(size)
            + list_bytes::<(usize, usize, bool)>(2 * size)
            + list_bytes::<Join>(n),
    )?;
    meter.charge((80 * n) as u64)?;
    let mut graph = vec![[missing; 3]; size];
    let mut edge = |a: usize, b: usize| -> Option<()> {
        *graph.get_mut(a)?.iter_mut().find(|i| **i == missing)? = b;
        *graph.get_mut(b)?.iter_mut().find(|i| **i == missing)? = a;
        Some(())
    };
    for (i, &(a, b)) in joins[..n - 2].iter().enumerate() {
        edge(a, n + i)?;
        edge(b, n + i)?;
    }
    let &(a, b) = joins.last()?;
    edge(a, b)?;
    let detector = n - 1;
    let root = graph[detector][0];
    let mut stack = Vec::with_capacity(2 * size);
    stack.push((root, detector, false));
    let mut name = vec![missing; size];
    let mut out = Vec::with_capacity(n - 1);
    while let Some((node, parent, visited)) = stack.pop() {
        if node < n {
            name[node] = node;
        } else {
            let mut children = graph[node]
                .iter()
                .copied()
                .filter(|&id| id != parent && id != missing);
            let a = children.next()?;
            let b = children.next()?;
            if visited {
                name[node] = n + out.len();
                out.push((name[a], name[b]));
            } else {
                stack.push((node, parent, true));
                stack.push((b, node, false));
                stack.push((a, node, false));
            }
        }
    }
    out.push((name[root], detector));
    (out.len() == joins.len()).then_some(out)
}

pub(super) fn plan(sources: &[Tensor], meter: &mut Meter) -> Option<Order> {
    let n = sources.len();
    if n < 2 {
        return None;
    }
    // Include the input coefficients, fixed stack frames (including search
    // PRNGs), and the independent axis list used during shape-only search.
    meter.charge(16 * n as u64)?;
    let source_bytes = sources.iter().map(Tensor::heap_bytes).sum::<u64>()
        + 2 * list_bytes::<Tensor>(n)
        + 32 * 1024;
    let axis_cells: usize = sources.iter().map(|t| t.axes.len()).sum();
    let live = source_bytes
        + list_bytes::<Vec<usize>>(n)
        + sources
            .iter()
            .map(|t| list_bytes::<usize>(t.axes.len()))
            .sum::<u64>();
    meter.space(live)?;
    meter.charge((n + axis_cells) as u64)?;
    let axes: Vec<_> = sources.iter().map(|t| t.axes.clone()).collect();
    let joins = {
        let mut folded = fold(&axes, live, meter)?;
        let k = folded.ids.len();
        let folded_live = live
            + axes_bytes(&folded.axes)
            + list_bytes::<Join>(n)
            + list_bytes::<usize>(folded.ids.capacity() + 2 * k);
        let greedy = greedy::search(&folded.axes, folded_live, meter)?;
        let path = if k >= 3 {
            let extra = list_bytes::<Join>(greedy.capacity());
            refine::improve(&folded.axes, &greedy, folded_live + extra, meter)?
        } else {
            greedy
        };
        meter.charge((4 * k) as u64)?;
        folded.ids.reserve_exact(k);
        for (a, b) in path {
            folded
                .joins
                .push((*folded.ids.get(a)?, *folded.ids.get(b)?));
            folded.ids.push(n + folded.joins.len() - 1);
        }
        folded.joins
    };
    let rooted = root_at_detector(
        n,
        &joins,
        live + list_bytes::<Join>(joins.capacity()),
        meter,
    )?;
    drop(joins);
    let cuts = slice::cuts(
        &axes,
        &rooted,
        live + list_bytes::<Join>(rooted.capacity()),
        meter,
    )?;
    Some(Order {
        joins: rooted,
        cuts,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn labels_can_change_without_changing_the_detector_rooted_plan() {
        // Every pair of sites in this four-tensor cone shares a distinct bond.
        // No first join is rank neutral, so this also exercises tree search.
        let plan_for = |labels: [usize; 6]| {
            let axes = [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]];
            let sources: Vec<_> = axes
                .iter()
                .map(|a| Tensor {
                    axes: a.iter().map(|&i| labels[i]).collect(),
                    values: Vec::new(),
                    support: Vec::new(),
                })
                .collect();
            let mut meter = Meter::new(2 << 20, 5_000_000);
            let order = plan(&sources, &mut meter).unwrap();
            assert!(order.cuts.is_empty());
            assert_eq!(order.joins.len(), 3);
            assert_eq!(order.joins.last().unwrap().1, 3);
            let mut used = [false; 6];
            for (i, &(left, right)) in order.joins.iter().enumerate() {
                assert!(left < 4 + i && right < 4 + i && left != right);
                assert!(!used[left] && !used[right]);
                used[left] = true;
                used[right] = true;
            }
            assert!(used.into_iter().all(|v| v));
            order.joins
        };
        assert_eq!(
            plan_for([0, 1, 2, 3, 4, 5]),
            plan_for([54, 3, 700, 14, 5, 1])
        );
    }
}
