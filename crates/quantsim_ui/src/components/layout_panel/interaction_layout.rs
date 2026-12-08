//! A display-only embedding of the circuit's gate interactions.
mod shared_checks;

use quantsim_core::circuit::{CheckRegion, Circuit};
use std::cmp::Reverse;
use std::collections::BTreeMap;

type Site = [i64; 2];
type Neighbors = Vec<(usize, u64)>;

pub(super) fn positions(
    circuit: &Circuit,
    step: usize,
    checks: &[CheckRegion],
    links: &[[usize; 2]],
) -> Vec<Site> {
    let mut edges = BTreeMap::new();
    for (t, column) in circuit.steps.iter().enumerate() {
        let weight = if step == 0 {
            1
        } else {
            1 + 8 / (1 + step.abs_diff(t + 1)) as u64
        };
        for op in column {
            // Both viewers draw multi-wire gates as spokes to their final operand.
            // This keeps the controlled target central and takes linear work in arity.
            if let Some((&target, others)) = op.qubits.split_last() {
                for &wire in others {
                    let (a, b) = (target.min(wire) as usize, target.max(wire) as usize);
                    if a != b && b < circuit.num_qubits {
                        *edges.entry((a, b)).or_insert(0_u64) += weight;
                    }
                }
            }
        }
    }
    let n = circuit.num_qubits;
    let supports = shared_checks::Supports::new(circuit, checks, links);
    // An authored support can also connect sites without a direct gate between them.
    for support in &supports.groups {
        for &q in &support[1..] {
            edges.entry((support[0], q)).or_insert(1);
        }
    }
    let mut graph = vec![Neighbors::new(); n];
    for ((a, b), w) in edges {
        graph[a].push((b, w));
        graph[b].push((a, w));
    }
    for list in &mut graph {
        list.sort_unstable_by_key(|&(q, w)| (Reverse(w), q));
    }
    let mut sites = vec![[-1, -1]; n];
    let mut visited = vec![false; n];
    let mut idle = Vec::new();
    let row_width = side(n);
    let (mut left, mut top, mut row_height) = (0, 0, 0);
    for seed in 0..n {
        if graph[seed].is_empty() {
            idle.push(seed);
            continue;
        }
        if visited[seed] {
            continue;
        }
        let mut wires = vec![seed];
        visited[seed] = true;
        let mut cursor = 0;
        while cursor < wires.len() {
            for &(q, _) in &graph[wires[cursor]] {
                if !visited[q] {
                    visited[q] = true;
                    wires.push(q);
                }
            }
            cursor += 1;
        }
        if !supports.arrange(circuit, &graph, &wires, &mut sites) {
            arrange_component(&graph, &wires, &mut sites);
        }
        let (mut lo, mut hi) = ([i64::MAX; 2], [i64::MIN; 2]);
        for &q in &wires {
            for axis in 0..2 {
                lo[axis] = lo[axis].min(sites[q][axis]);
                hi[axis] = hi[axis].max(sites[q][axis]);
            }
        }
        let width = hi[0] - lo[0] + 1;
        if left > 0 && left + width > row_width {
            left = 0;
            top += row_height + 1;
            row_height = 0;
        }
        for q in wires {
            sites[q] = [sites[q][0] - lo[0] + left, sites[q][1] - lo[1] + top];
        }
        row_height = row_height.max(hi[1] - lo[1] + 1);
        left += width + 1;
    }
    let idle_top = if row_height == 0 {
        0
    } else {
        top + row_height + 1
    };
    for (i, q) in idle.into_iter().enumerate() {
        sites[q] = [i as i64 % row_width, idle_top + i as i64 / row_width];
    }
    sites
}

fn side(n: usize) -> i64 {
    (n.saturating_sub(1).isqrt() + 1) as i64
}

fn arrange_component(graph: &[Neighbors], wires: &[usize], sites: &mut [Site]) {
    let n = wires.len();
    let degree = |q: usize| graph[q].len();
    let cycle = wires.iter().all(|&q| degree(q) == 2);
    let chain = wires.iter().all(|&q| degree(q) <= 2);
    if chain {
        let mut q = if cycle {
            wires[0]
        } else {
            *wires.iter().filter(|&&q| degree(q) == 1).min().unwrap()
        };
        let mut previous = usize::MAX;
        let width = side(n);
        for i in 0..n {
            // A folded chain keeps successive gates one grid edge apart.
            let (x, y) = (i as i64 % width, i as i64 / width);
            sites[q] = if cycle {
                ring_site(i, n)
            } else {
                [if y % 2 == 0 { x } else { width - 1 - x }, y]
            };
            if let Some(&(next, _)) = graph[q].iter().find(|&&(a, _)| a != previous) {
                previous = q;
                q = next;
            }
        }
        return;
    }
    let root = *wires
        .iter()
        .max_by_key(|&&q| (graph[q].iter().map(|p| p.1).sum::<u64>(), Reverse(q)))
        .unwrap();
    if degree(root) == n - 1 && graph[root].iter().all(|&(q, _)| degree(q) == 1) {
        sites[root] = [0, 0];
        if n <= 9 {
            for (i, &(q, _)) in graph[root].iter().enumerate() {
                sites[q] = ring_site(i, n - 1);
            }
        } else {
            // Fill from the hub outward, with consecutive leaves on opposite sides.
            let r = side(n) / 2;
            let mut half = Vec::new();
            for y in 0..=r {
                for x in -r..=r {
                    if y != 0 || x > 0 {
                        half.push([x, y]);
                    }
                }
            }
            half.sort_unstable_by_key(|&[x, y]| (x * x + y * y, y, x));
            for (i, &(q, _)) in graph[root].iter().enumerate() {
                let [x, y] = half[i / 2];
                sites[q] = if i % 2 == 0 { [x, y] } else { [-x, -y] };
            }
        }
        return;
    }

    let width = side(n);
    let mut occupied = vec![false; (width * width) as usize];
    let mut fallback = 0;
    let mut queue = vec![root];
    // Queued but unplaced neighbors have a distinct sentinel from unseen wires.
    sites[root] = [-2, -2];
    let mut cursor = 0;
    while cursor < queue.len() {
        let q = queue[cursor];
        cursor += 1;
        let mut sum = [0.; 2];
        let mut weight = 0.;
        for &(neighbor, w) in &graph[q] {
            let [x, y] = sites[neighbor];
            if x == -1 {
                queue.push(neighbor);
                sites[neighbor] = [-2, -2];
            } else if x >= 0 {
                sum[0] += x as f64 * w as f64;
                sum[1] += y as f64 * w as f64;
                weight += w as f64;
            }
        }
        let center = sum.map(|v| {
            if weight > 0. {
                v / weight
            } else {
                (width / 2) as f64
            }
        });
        let [cx, cy] = center.map(|v| v.round() as i64);
        // Pick a nearby free site minimizing weighted squared distance to placed
        // neighbors. Bounded search keeps crowded components responsive.
        let mut best = None;
        let mut best_cost = f64::INFINITY;
        for y in (cy - 2).max(0)..=(cy + 2).min(width - 1) {
            for x in (cx - 2).max(0)..=(cx + 2).min(width - 1) {
                let i = (y * width + x) as usize;
                let cost = (x as f64 - center[0]).powi(2) + (y as f64 - center[1]).powi(2);
                if !occupied[i] && cost < best_cost {
                    best = Some(i);
                    best_cost = cost;
                }
            }
        }
        let i = best.unwrap_or_else(|| {
            while occupied[fallback] {
                fallback += 1;
            }
            fallback
        });
        occupied[i] = true;
        sites[q] = [i as i64 % width, i as i64 / width];
    }
}

fn ring_site(i: usize, count: usize) -> Site {
    // Radius gives neighboring points more than a lattice diagonal of separation.
    let angle = std::f64::consts::TAU * i as f64 / count as f64;
    let radius = (count as f64 / 3.).ceil();
    [
        (radius * angle.sin()).round() as i64,
        (-radius * angle.cos()).round() as i64,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use quantsim_core::types::{Gate, Operation};
    use std::collections::BTreeSet;

    fn circuit(n: usize, edges: &[(u32, u32)]) -> Circuit {
        let mut c = Circuit::new(n);
        for &(a, b) in edges {
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
        }
        c
    }

    fn distance(p: &[Site], a: usize, b: usize) -> i64 {
        (p[a][0] - p[b][0]).pow(2) + (p[a][1] - p[b][1]).pow(2)
    }

    #[test]
    fn bell_endpoints_are_adjacent_and_idle_wires_form_a_separate_grid() {
        let c = circuit(256, &[(0, 255)]);
        let p = positions(&c, 0, &[], &[]);
        assert_eq!(distance(&p, 0, 255), 1);
        assert!(p[1..255].iter().all(|v| v[1] > p[0][1]));
        assert!(p.iter().all(|v| v[0] < 16 && v[1] < 20));
        assert_eq!(p.iter().collect::<BTreeSet<_>>().len(), 256);
    }

    #[test]
    fn cycle_and_hub_keep_their_symmetry() {
        let cycle = circuit(4, &[(0, 3), (3, 1), (1, 2), (2, 0)]);
        let p = positions(&cycle, 0, &[], &[]);
        for (a, b) in [(0, 3), (3, 1), (1, 2), (2, 0)] {
            assert_eq!(distance(&p, a, b), distance(&p, 0, 3));
        }
        let star = circuit(5, &[(0, 1), (0, 2), (0, 3), (0, 4)]);
        let p = positions(&star, 0, &[], &[]);
        assert!((1..5).all(|i| distance(&p, 0, i) == distance(&p, 0, 1)));
        assert_eq!(p[1][0] + p[3][0], 2 * p[0][0]);
        assert_eq!(p[1][1] + p[3][1], 2 * p[0][1]);
    }

    #[test]
    fn recent_or_repeated_partners_take_nearer_positions_in_a_mixed_graph() {
        let mut c = circuit(7, &[(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (0, 5), (0, 6)]);
        let global = positions(&c, 0, &[], &[]);
        let recent = positions(&c, 7, &[], &[]);
        assert!(distance(&recent, 0, 6) < distance(&global, 0, 6));
        assert_eq!(recent, positions(&c, 7, &[], &[]));
        c.steps.push(c.steps.last().unwrap().clone());
        assert!(distance(&positions(&c, 0, &[], &[]), 0, 6) < distance(&global, 0, 6));
    }

    #[test]
    fn wide_star_centers_the_target_with_symmetric_compact_shells() {
        let mut c = circuit(257, &[]);
        c.steps.push(vec![Operation::new(
            Gate::Custom,
            (0..257).collect(),
            vec![],
        )]);
        let p = positions(&c, 0, &[], &[]);
        let hub = p[256];
        for pair in p[..256].chunks_exact(2) {
            assert_eq!(pair[0][0] + pair[1][0], 2 * hub[0]);
            assert_eq!(pair[0][1] + pair[1][1], 2 * hub[1]);
        }
        assert!(p.iter().all(|s| s[0] < 18 && s[1] < 18));
        assert_eq!(p.iter().collect::<BTreeSet<_>>().len(), 257);
    }

    #[test]
    fn mixed_components_and_large_gates_keep_all_sites_distinct() {
        let mut c = circuit(1024, &[(0, 7), (1, 4), (4, 8), (8, 1)]);
        c.steps.push(vec![Operation::new(
            Gate::Custom,
            (64..1000).collect(),
            vec![],
        )]);
        let p = positions(&c, 1, &[], &[]);
        assert_eq!(p.iter().collect::<BTreeSet<_>>().len(), 1024);
    }
}
