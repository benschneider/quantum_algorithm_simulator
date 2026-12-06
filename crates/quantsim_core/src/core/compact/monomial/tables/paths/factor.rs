//! Condition on the output. Factors linked by internal variables must
//! be summed together. Independent groups contribute multiplicatively.
use super::{assignments, evaluate, Plan, Table, Term, MAX_FREE};
const RANK: usize = 8;
const PREP: usize = 32768;
const MAX_TABLES: usize = 256;

fn forms(t: &Term) -> [u64; 3] {
    [
        t.controls[0].0,
        t.controls[1].0,
        if t.factors[0] != t.factors[1] {
            t.target.0
        } else {
            0
        },
    ]
}
fn support(t: &Term) -> u64 {
    forms(t).iter().fold(0, |a, b| a | b)
}

#[derive(Default)]
struct Basis {
    // Reduced rows, ordered by ascending pivot bit. The order must
    // match assignments(pivots), which enumerates low bits first.
    rows: Vec<u64>,
    pivots: u64,
}
impl Basis {
    fn reduce(&self, mut x: u64) -> u64 {
        for &row in &self.rows {
            if x & (1 << row.trailing_zeros()) != 0 {
                x ^= row
            }
        }
        x
    }
    fn insert(&mut self, x: u64) -> Option<()> {
        let x = self.reduce(x);
        if x == 0 {
            return Some(());
        }
        if self.rows.len() == RANK {
            return None;
        }
        let p = x.trailing_zeros();
        for row in &mut self.rows {
            if *row & (1 << p) != 0 {
                *row ^= x
            }
        }
        let pos = self.rows.partition_point(|r| r.trailing_zeros() < p);
        self.rows.insert(pos, x);
        self.pivots |= 1 << p;
        Some(())
    }
}

struct Group {
    free: u64,
    terms: Vec<Term>,
    basis: Basis,
}
// Greedily eliminate low-degree variables. A candidate merges all
// already-eliminated components it touches. Variables outside that
// merged component remain external parities when checking its rank.
fn partial(plan: &Plan) -> Option<u64> {
    let mut neighbors = [0u64; 64];
    for term in &plan.terms {
        let all = support(term) & plan.free;
        let mut mask = all;
        while mask != 0 {
            neighbors[mask.trailing_zeros() as usize] |= all;
            mask &= mask - 1;
        }
    }
    let mut order = (0..64)
        .filter(|i| (plan.free >> i) & 1 != 0)
        .collect::<Vec<_>>();
    order.sort_unstable_by_key(|&i| (neighbors[i].count_ones(), i));
    let mut parts = Vec::<u64>::new();
    let mut eliminated = 0;
    'candidate: for i in order {
        let bit = 1u64 << i;
        let mut part = bit;
        for &p in &parts {
            if p & neighbors[i] != 0 {
                part |= p
            }
        }
        if part.count_ones() as usize > MAX_FREE {
            continue;
        }
        let mut basis = Basis::default();
        for t in &plan.terms {
            if support(t) & part == 0 {
                continue;
            }
            for f in forms(t) {
                if basis.insert(f & !part).is_none() {
                    continue 'candidate;
                }
            }
        }
        parts.retain(|p| p & part == 0);
        parts.push(part);
        eliminated |= bit;
    }
    if eliminated.count_ones() < 2 || (plan.free ^ eliminated).count_ones() as usize > MAX_FREE {
        return None;
    }
    Some(eliminated)
}

fn groups(plan: &Plan, internal: u64) -> Option<(Vec<Group>, Vec<Term>)> {
    let mut parts = Vec::new();
    let mut bits = internal;
    while bits != 0 {
        parts.push(1u64 << bits.trailing_zeros());
        bits &= bits - 1;
    }
    for t in &plan.terms {
        let mut mask = support(t) & internal;
        if mask.count_ones() < 2 {
            continue;
        }
        parts.retain(|p| {
            if p & mask == 0 {
                true
            } else {
                mask |= p;
                false
            }
        });
        if mask.count_ones() as usize > MAX_FREE {
            return None;
        }
        parts.push(mask);
    }
    let mut groups = parts
        .into_iter()
        .map(|free| Group {
            free,
            terms: Vec::new(),
            basis: Basis::default(),
        })
        .collect::<Vec<_>>();
    for t in &plan.terms {
        let mask = support(t) & internal;
        if mask == 0 {
            continue;
        }
        let g = groups.iter_mut().find(|g| g.free & mask != 0)?;
        for x in forms(t) {
            g.basis.insert(x & !internal)?;
        }
        g.terms.push(*t);
    }
    let mut shared = Vec::new();
    for t in &plan.terms {
        if support(t) & internal != 0 {
            continue;
        }
        if let Some(g) = groups
            .iter_mut()
            .find(|g| forms(t).iter().all(|&x| g.basis.reduce(x) == 0))
        {
            g.terms.push(*t);
        } else {
            shared.push(*t);
        }
    }
    Some((groups, shared))
}

pub(super) fn prepare(plan: &Plan, n: usize, exact_count: bool) -> Option<(u64, Vec<Table>)> {
    if plan.free == 0 || n < 512 || n > 1 << 20 {
        return None;
    }
    let (remaining, (groups, shared)) = if let Some(g) = groups(plan, plan.free) {
        (0, g)
    } else {
        let internal = partial(plan)?;
        (plan.free ^ internal, groups(plan, internal)?)
    };
    let work: usize = groups
        .iter()
        .map(|g| 1usize << (g.basis.rows.len() + g.free.count_ones() as usize))
        .sum();
    if work > PREP || work > n * 4 {
        return None;
    }
    // Keep residual dependencies distinct. Packing unrelated terms
    // together would add edges to the contraction graph.
    let compact_fits = || {
        let mut masks = Vec::new();
        let mut record = |rows: &[u64]| {
            let support = rows.iter().fold(0, |a, b| a | b);
            let mut mask = 0;
            let mut rem = remaining;
            let mut i = 0;
            while rem != 0 {
                mask |= (((support >> rem.trailing_zeros()) & 1) as usize) << i;
                rem &= rem - 1;
                i += 1;
            }
            if mask != 0 {
                masks.push(mask);
            }
        };
        let mut table = Table::default();
        for t in &shared {
            if !table.push_mode::<false>(t, 8) {
                record(&table.masks);
                table = Table::default();
                table.push_mode::<false>(t, 8);
            }
        }
        record(&table.masks);
        for g in &groups {
            record(&g.basis.rows);
        }
        let count = 1usize << remaining.count_ones();
        super::ready::order(&masks, count, super::MAX_WORK / n)
            .is_some_and(|(work, _)| 2 * work <= count * masks.len())
    };
    let partition =
        exact_count && n > (super::MAX_WORK >> remaining.count_ones()) && !compact_fits();
    let scope = |t: &Term| if partition { support(t) & remaining } else { 0 };
    let mut shared = shared;
    if partition {
        shared.sort_by_key(scope);
    }
    let mut previous = shared.first().map_or(0, scope);
    let mut tables = vec![Table::default()];
    for t in shared {
        if scope(&t) != previous || !tables.last_mut()?.push(&t, 8) {
            previous = scope(&t);
            let mut next = Table::default();
            next.push(&t, 8);
            tables.push(next);
            if tables.len() + groups.len() > MAX_TABLES {
                return None;
            }
        }
    }
    for g in groups {
        let reps = assignments(g.basis.pivots);
        let n = reps.len();
        let part = Plan {
            compiled: Vec::new(),
            width: plan.width,
            terms: g.terms,
            free: g.free,
            checks: Vec::new(),
        };
        let values = evaluate(plan.width, part, n, n, reps.into_iter().enumerate())?;
        tables.push(Table {
            masks: g.basis.rows,
            values,
        });
    }
    Some((remaining, tables))
}

#[cfg(test)]
mod tests {
    use super::super::{plan, try_paths, AmplitudeBatchMethod, Circuit, Gate, B};
    use super::*;
    use crate::core::types::Operation;

    #[test]
    fn representatives_are_dual_to_parity_rows() {
        let mut b = Basis::default();
        let top = 1u64 << 63;
        for x in [top | 12, 3, top | 15, top | 5, 24] {
            b.insert(x).unwrap();
        }
        assert_eq!(b.reduce(top | 15), 0);
        assert_ne!(b.reduce(32), 0);
        for (i, a) in assignments(b.pivots).into_iter().enumerate() {
            for (j, row) in b.rows.iter().enumerate() {
                assert_eq!((a & row).count_ones() as usize % 2, (i >> j) & 1);
            }
        }
        let mut b = Basis::default();
        for i in 0..8 {
            b.insert((1 << i) | top).unwrap();
        }
        b.insert(3).unwrap();
        assert!(b.insert(top).is_none());
    }

    fn circuit(before: bool) -> Circuit {
        let mut c = Circuit::new(12);
        let mut gate = |g, w: &[u32], p: &[f32]| {
            c.steps
                .push(vec![Operation::new(g, w.to_vec(), p.to_vec())])
        };
        for q in 0..12 {
            gate(Gate::Ry, &[q], &[0.43 + 0.021 * q as f32]);
        }
        for a in [0, 4, 8] {
            gate(Gate::CY, &[a + 3, a], &[]);
            gate(Gate::CCZPow, &[a, a + 1, a + 2], &[0.23]);
        }
        if before {
            gate(Gate::CCZPow, &[0, 4, 8], &[0.17]);
        }
        for a in [0, 4, 8] {
            gate(Gate::H, &[a], &[]);
            gate(Gate::Rx, &[a + 1], &[-0.51]);
            gate(Gate::Ry, &[a + 2], &[0.76]);
        }
        if !before {
            gate(Gate::CCZPow, &[0, 4, 8], &[0.17]);
        }
        for i in 0..36 {
            gate(Gate::CX, &[i % 12, (i + 5) % 12], &[]);
        }
        c
    }
    #[test]
    fn conditioned_groups_survive_output_scrambling() {
        let c = circuit(false);
        let p = plan(&c, usize::MAX).unwrap();
        assert_eq!(p.count(), 512);
        let (g, _) = groups(&p, p.free).unwrap();
        assert_eq!(g.len(), 3);
        assert!(g.iter().all(|p| p.free.count_ones() == 3));
        let v = c.run_pauli_sector_prefix(usize::MAX, 4096).unwrap();
        for repeated in [false, true] {
            let addr = (0..4096u32)
                .rev()
                .map(|i| B::from(if repeated { i % 11 } else { i }))
                .collect::<Vec<_>>();
            let out = try_paths(&c, usize::MAX, &addr).unwrap();
            assert_eq!(out.method(), AmplitudeBatchMethod::FactoredPaths);
            for (a, x) in addr.iter().zip(out.amplitudes()) {
                assert!((*x - v.amplitude(a).unwrap()).norm() < 2e-14);
            }
        }
        let c = circuit(true);
        let p = plan(&c, usize::MAX).unwrap();
        assert!(groups(&p, p.free).is_none());
    }

    #[test]
    fn separator_tables_retain_complex_interference_after_scramble() {
        let mut c = circuit(true);
        // Extra non-affine target and controlled imaginary phase.
        for extra in [false, true] {
            if extra {
                c.steps
                    .insert(14, vec![Operation::new(Gate::CCNOT, vec![0, 1, 2], vec![])]);
                c.steps
                    .insert(17, vec![Operation::new(Gate::CY, vec![5, 6], vec![])]);
            }
            let p = plan(&c, usize::MAX).unwrap();
            assert!(groups(&p, p.free).is_none());
            let eliminated = partial(&p).unwrap();
            assert!(eliminated.count_ones() >= 2);
            let (rem, tables) = prepare(&p, 4096, true).unwrap();
            assert_eq!(rem, p.free ^ eliminated);
            assert!(rem != 0);
            assert!(tables.iter().any(|t| t.masks.iter().any(|m| m & rem != 0)));
            let state = c.run_pauli_sector_prefix(usize::MAX, 4096).unwrap();
            for repeats in [true, false] {
                let a = (0..4096u32)
                    .map(|i| B::from(i * 173 % if repeats { 31 } else { 4096 }))
                    .collect::<Vec<_>>();
                for chunk in a.chunks(1024) {
                    let b = try_paths(&c, usize::MAX, chunk).unwrap_or_else(|| {
                        panic!(
                            "extra={extra}, repeats={repeats}, bits={}",
                            rem.count_ones()
                        )
                    });
                    assert_eq!(b.method(), AmplitudeBatchMethod::PartialPaths);
                    for (x, v) in chunk.iter().zip(b.amplitudes()) {
                        assert!((state.amplitude(x).unwrap() - v).norm() < 2e-14);
                    }
                }
            }
        }
    }

    #[test]
    fn separator_declines_sixteen_mutually_dependent_bits() {
        let mut c = Circuit::new(16);
        for q in 0..16 {
            c.steps
                .push(vec![Operation::new(Gate::Ry, vec![q], vec![0.71])]);
        }
        for a in 0..16 {
            for b in 0..a {
                c.steps
                    .push(vec![Operation::new(Gate::CZPow, vec![a, b], vec![0.13])]);
            }
        }
        for q in 0..16 {
            c.steps.push(vec![Operation::new(Gate::H, vec![q], vec![])]);
        }
        let p = plan(&c, usize::MAX).unwrap();
        assert_eq!(p.free.count_ones(), 16);
        assert!(partial(&p).is_none());
        assert!(prepare(&p, 65536, true).is_none());
    }
}
