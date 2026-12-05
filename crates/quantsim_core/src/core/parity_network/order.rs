//! Candidate elimination orders costed before materializing table mappings.
use super::{Table, MAX_ENTRIES, MAX_VARIABLES};
// Small plans stop after the original degree order. Larger plans compare
// degree, fill (new edges between neighbors), and degree with fill as a tie
// breaker. Further deterministic restarts vary ties, then perturb priorities
// only if the first eight orders all exceed the storage limit.
const REGULAR_TRIALS: usize = 8;
const MAX_TRIALS: usize = 96;

fn iter<const WORDS: usize>(bits: &[u64; WORDS]) -> impl Iterator<Item = usize> + '_ {
    bits.iter().enumerate().flat_map(|(i, &word)| {
        let mut w = word;
        std::iter::from_fn(move || {
            if w == 0 {
                return None;
            }
            let j = w.trailing_zeros() as usize;
            w &= w - 1;
            Some(i * 64 + j)
        })
    })
}
fn clear<const WORDS: usize>(bits: &mut [u64; WORDS], i: usize) {
    bits[i / 64] &= !(1 << (i % 64));
}
fn degree<const WORDS: usize>(bits: &[u64; WORDS]) -> usize {
    bits.iter().map(|v| v.count_ones() as usize).sum()
}
fn fill<const WORDS: usize>(adj: &[[u64; WORDS]], i: usize) -> usize {
    let ns = &adj[i];
    let mut missing = 0;
    for j in iter(ns) {
        missing += ns
            .iter()
            .zip(adj[j])
            .map(|(a, b)| (a & !b).count_ones() as usize)
            .sum::<usize>()
            - 1;
    }
    missing / 2
}
fn run<const WORDS: usize>(
    mut adj: Vec<[u64; WORDS]>,
    method: usize,
    limit: usize,
    fixed: &[usize],
) -> Option<(usize, Vec<usize>)> {
    let n = adj.len();
    for &i in fixed {
        for bits in &mut adj {
            clear(bits, i);
        }
    }
    let mut state = method as u64;
    let tie: Vec<_> = (0..n)
        .map(|i| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            if method < 3 {
                i as u64
            } else {
                state
            }
        })
        .collect();
    let noisy = method >= REGULAR_TRIALS;
    let method = if method < 3 { method } else { 1 + (method % 2) };
    // Compress the tie order to a rank to make the minimum search a
    // contiguous integer reduction. Preserve all tie bits via the sort.
    let mut by_rank: Vec<_> = (0..n).collect();
    by_rank.sort_unstable_by_key(|&i| tie[i]);
    let mut ranks = vec![0; n];
    for (r, &i) in by_rank.iter().enumerate() {
        ranks[i] = r;
    }
    // At degree <20, fill <=171. The secondary key fits in 8 bits.
    // The largest key times 512 stays below the inactive sentinel.
    let priority = |graph: &[[u64; WORDS]], i: usize| {
        let d = degree(&graph[i]);
        let key = if d >= 20 {
            // Same last priority as before. Degree only affects orders
            // already too wide for the ordinary search.
            (1 << 20) + d
        } else {
            let (first, second) = match method {
                0 => (d, 0),
                1 => (fill(graph, i), d),
                _ => (d, fill(graph, i)),
            };
            if noisy {
                (first * 8 + second) * (32 + ((tie[i] >> 32) as usize & 31))
            } else {
                first * 256 + second
            }
        };
        (key * MAX_VARIABLES + ranks[i]) as u32
    };
    let mut order = Vec::with_capacity(n);
    let mut scores: Vec<_> = (0..n)
        .map(|i| {
            if fixed.contains(&i) {
                u32::MAX
            } else {
                priority(&adj, i)
            }
        })
        .collect();
    let mut cost = 0;
    for _ in 0..n - fixed.len() {
        let min = *scores.iter().min().unwrap();
        let i = by_rank[min as usize % MAX_VARIABLES];
        scores[i] = u32::MAX;
        let ns = adj[i];
        let d = degree(&ns);
        if d >= 28 {
            return None;
        }
        cost += 1 << d;
        if cost > limit {
            return None;
        }
        order.push(i);
        let mut dirty = ns;
        if method != 0 {
            // A fill edge can affect the score of an outside vertex only
            // if it is adjacent to both endpoints of that new edge.
            let mut seen = [0u64; WORDS];
            for j in iter(&ns) {
                for w in 0..WORDS {
                    dirty[w] |= seen[w] & adj[j][w];
                    seen[w] |= adj[j][w];
                }
            }
        }

        for j in iter(&ns) {
            for (s, b) in adj[j].iter_mut().zip(ns) {
                *s |= b;
            }
            clear(&mut adj[j], i);
            clear(&mut adj[j], j);
        }
        clear(&mut dirty, i);
        for j in iter(&dirty) {
            scores[j] = priority(&adj, j);
        }
    }
    Some((cost, order))
}

type Schedule = (Vec<usize>, Vec<usize>);
type Ranked = Vec<(usize, Schedule)>;

#[derive(Clone, Copy)]
pub(super) enum Attempt {
    Ordinary(usize),
    Replay(usize),
    Unpinned,
    Extended(usize),
}
impl Attempt {
    pub(super) fn slices(self) -> usize {
        match self {
            Self::Ordinary(n) | Self::Replay(n) | Self::Extended(n) => n,
            Self::Unpinned => 2,
        }
    }
}

fn retain_best(list: &mut Ranked, cost: usize, schedule: Schedule) {
    let pos = list.partition_point(|v| v.0 <= cost);
    if pos < REGULAR_TRIALS {
        list.insert(pos, (cost, schedule));
        list.truncate(REGULAR_TRIALS);
    }
}

pub(super) fn candidates(
    n: usize,
    tables: &[Table],
    base: usize,
    symmetric: bool,
    attempt: Attempt,
    misses: &mut Ranked,
) -> Vec<Schedule> {
    match n {
        0..=64 => search::<1>(n, tables, base, symmetric, attempt, misses),
        65..=128 => search::<2>(n, tables, base, symmetric, attempt, misses),
        129..=256 => search::<4>(n, tables, base, symmetric, attempt, misses),
        _ => search::<{ MAX_VARIABLES / 64 }>(n, tables, base, symmetric, attempt, misses),
    }
}

fn search<const WORDS: usize>(
    n: usize,
    tables: &[Table],
    base: usize,
    symmetric: bool,
    attempt: Attempt,
    misses: &mut Ranked,
) -> Vec<Schedule> {
    let mut adj = vec![[0; WORDS]; n];
    for t in tables {
        for &i in &t.scope {
            for &j in &t.scope {
                if i != j {
                    adj[i][j / 64] |= 1 << (j % 64);
                }
            }
        }
    }
    let mut orders = vec![];
    let Some(limit) = MAX_ENTRIES.checked_sub(base + 1) else {
        return vec![];
    };
    let slices = attempt.slices();
    if let Attempt::Ordinary(_) = attempt {
        let mut pins: Vec<_> = (0..n).collect();
        pins.sort_by_cached_key(|&i| {
            std::cmp::Reverse((
                degree(&adj[i]),
                iter(&adj[i]).map(|j| degree(&adj[j])).sum::<usize>(),
            ))
        });
        for m in 0usize..MAX_TRIALS {
            if m >= REGULAR_TRIALS && !orders.is_empty() {
                break;
            }
            let count = slices + usize::from(symmetric && (slices > 0 || m > 0) && n > 0);
            if count > n {
                break;
            }
            let off = m.saturating_sub(1) / 2;
            // Spread up to three choices among high-degree vertices. The
            // stride is at most n/4 for n>=4, so the indices stay distinct.
            let fixed: Vec<_> = (0..count)
                .map(|j| pins[(off + j * (n / 4).clamp(1, 8)) % n])
                .collect();
            let collect = slices == 0 && orders.is_empty();
            if let Some((cost, o)) = run(
                adj.clone(),
                m,
                if collect { limit * 4 } else { limit },
                &fixed,
            ) {
                if cost > limit {
                    retain_best(misses, cost, (o, fixed));
                    continue;
                }
                orders.push((cost, (o, fixed)));
                if cost < 8192 || (m >= 2 && cost < 65536) {
                    break;
                }
            }
        }
    }
    // The symmetry pin can itself be a poor separator. Start from an
    // unpinned schedule and choose all three bits by projected storage.
    // The larger limit applies only to integer cost estimates. No numeric
    // table is allocated until a schedule passes the actual budgets.
    let unpinned = matches!(attempt, Attempt::Unpinned);
    if unpinned {
        if !symmetric || n < 3 {
            return vec![];
        }
        misses.clear();
        for m in 0..MAX_TRIALS {
            if let Some((cost, o)) = run(adj.clone(), m, limit * 16, &[]) {
                retain_best(misses, cost, (o, vec![]));
            }
        }
    }
    // Generate wider starting schedules once, then replay them at
    // increasing slice counts. These are integer estimates only. Each
    // starting schedule costs at most 2^28 entries, so deleting vertices
    // cannot overflow the half-entry load scores even on 32-bit targets.
    let extended = matches!(attempt, Attempt::Extended(_));
    if extended && slices == 0 {
        misses.clear();
        for m in 0..MAX_TRIALS {
            if let Some((cost, o)) = run(adj.clone(), m, limit * 256, &[]) {
                retain_best(misses, cost, (o, vec![]));
            }
        }
    }
    let ordinary = matches!(attempt, Attempt::Ordinary(_));
    if !ordinary || (orders.is_empty() && slices == 2) {
        let extra = slices + usize::from(unpinned || (extended && symmetric && n > 0));
        for (_, (mut o, mut fixed)) in misses.iter().cloned() {
            if o.len() < extra {
                continue;
            }
            for _ in 0..extra {
                let (_, load) = loads(adj.clone(), &o, &fixed);
                let v = *o.iter().max_by_key(|&&i| load[i]).unwrap();
                o.retain(|&i| i != v);
                fixed.insert(0, v);
            }
            if !ordinary {
                // Changed pins can alter the best elimination order.
                for m in 0..REGULAR_TRIALS {
                    if let Some((cost, order)) = run(adj.clone(), m, limit, &fixed) {
                        orders.push((cost, (order, fixed.clone())));
                    }
                }
            }
            let (cost, _) = loads(adj.clone(), &o, &fixed);
            if cost <= limit {
                orders.push((cost, (o, fixed)));
            }
        }
    }
    orders.sort_by_key(|(cost, _)| *cost);
    orders.into_iter().map(|(_, o)| o).collect()
}

// Score in half-entries. Conditioning removes the variable's output
// table and halves each earlier output still containing it. The induced
// graph can shrink further, so replay after each choice. Deleting
// variables from a retained order cannot increase its width (at most 27).
fn loads<const WORDS: usize>(
    mut adj: Vec<[u64; WORDS]>,
    order: &[usize],
    fixed: &[usize],
) -> (usize, Vec<usize>) {
    let mut load = vec![0; adj.len()];
    for &i in fixed {
        for ns in &mut adj {
            clear(ns, i);
        }
    }
    let mut total = 0;
    for &i in order {
        let ns = adj[i];
        let size = 1 << degree(&ns);
        total += size;
        load[i] += 2 * size;
        for j in iter(&ns) {
            load[j] += size;
            for (s, b) in adj[j].iter_mut().zip(ns) {
                *s |= b;
            }
            clear(&mut adj[j], i);
            clear(&mut adj[j], j);
        }
    }
    (total, load)
}
