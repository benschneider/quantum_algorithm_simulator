//! Randomized greedy contraction on the reduced graph. An internal index
//! touches exactly two tensors, so its boundary can be stored as a bitset;
//! merging neighbours takes the symmetric difference of their boundaries.
use super::{list_bytes, rng::Rng, Join, Meter};
use std::cmp::Ordering;
use std::collections::BinaryHeap;

const TRIALS: usize = 12;
const SEARCH_SEED: u64 = 0x8c51_87c1;

struct Graph {
    n: usize,
    words: usize,
    masks: Vec<u64>,
    ends: Vec<Join>,
    degree: Vec<usize>,
}

impl Graph {
    fn new(axes: &[Vec<usize>], live: u64, meter: &mut Meter) -> Option<Self> {
        let n = axes.len();
        let cells: usize = axes.iter().map(Vec::len).sum();
        if !cells.is_multiple_of(2) {
            return None;
        }
        let bonds = cells / 2;
        let words = bonds.div_ceil(64);
        let nodes = 2 * n - 1;
        let slots = nodes.checked_mul(words)?;
        let fixed =
            list_bytes::<u64>(slots) + list_bytes::<Join>(bonds) + list_bytes::<usize>(nodes);
        meter.space(live + fixed + list_bytes::<usize>(2 * cells))?;
        let log = cells.max(1).ilog2() as usize + 1;
        meter.charge((cells * (4 * log + 12) + slots) as u64)?;
        let mut names = Vec::with_capacity(cells);
        names.extend(axes.iter().flatten().copied());
        names.sort_unstable();
        names.dedup();
        if names.len() != bonds {
            return None;
        }
        let mut ids = vec![usize::MAX; bonds];
        let mut ends = Vec::<Join>::with_capacity(bonds);
        let mut masks = vec![0_u64; slots];
        let mut degree = vec![0; nodes];
        for (i, ax) in axes.iter().enumerate() {
            degree[i] = ax.len();
            for e in ax {
                let name = names.binary_search(e).ok()?;
                let mut ix = ids[name];
                if ix == usize::MAX {
                    ix = ends.len();
                    ids[name] = ix;
                    ends.push((i, usize::MAX));
                } else if ends[ix].0 != i && ends[ix].1 == usize::MAX {
                    ends[ix].1 = i;
                } else {
                    return None;
                }
                masks[i * words + ix / 64] |= 1 << (ix % 64);
            }
        }
        if ends.iter().any(|&(_, b)| b == usize::MAX) {
            return None;
        }
        Some(Self {
            n,
            words,
            masks,
            ends,
            degree,
        })
    }

    fn heap_bytes(&self) -> u64 {
        list_bytes::<u64>(self.masks.capacity())
            + list_bytes::<Join>(self.ends.capacity())
            + list_bytes::<usize>(self.degree.capacity())
    }
}

#[derive(Clone, Copy)]
struct Candidate {
    score: f64,
    serial: usize,
    a: usize,
    b: usize,
}

// Reverse the comparison for a min heap. The insertion sequence resolves ties.
impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .score
            .total_cmp(&self.score)
            .then_with(|| other.serial.cmp(&self.serial))
    }
}
impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Candidate {
    fn eq(&self, other: &Self) -> bool {
        self.serial == other.serial
    }
}
impl Eq for Candidate {}

struct Trial {
    degree: Vec<usize>,
    masks: Vec<u64>,
    words: usize,
    active: Vec<bool>,
    ends: Vec<Join>,
    heap: BinaryHeap<Candidate>,
    serial: usize,
    scale: f64,
    temperature: f64,
}

impl Trial {
    fn push(&mut self, a: usize, b: usize, rng: &mut Rng, meter: &mut Meter) -> Option<()> {
        let depth = self.heap.capacity().max(1).ilog2() as u64 + 1;
        // Bitset intersections, PRNG, three size evaluations, the perturbed
        // score and the logarithmic comparison/copy cost in the heap.
        meter.charge(100 + 4 * self.words as u64 + 4 * depth)?;
        if self.heap.len() == self.heap.capacity() {
            meter.charge(self.heap.len() as u64 * (5 + 3 * depth))?;
            self.heap.retain(|x| self.active[x.a] && self.active[x.b]);
            // There is at most one live candidate per boundary edge.
            if self.heap.len() == self.heap.capacity() {
                return None;
            }
        }
        let shared: usize = (0..self.words)
            .map(|w| {
                (self.masks[a * self.words + w] & self.masks[b * self.words + w]).count_ones()
                    as usize
            })
            .sum();
        let (sa, sb) = (self.degree[a], self.degree[b]);
        let sab = sa + sb - 2 * shared;
        let size = |rank| (2.0 * rank as f64).exp2();
        let delta = size(sab) / self.scale - (size(sa) + size(sb)) * self.scale;
        let noise = (-rng.random().ln()).ln();
        let score = if delta == 0.0 {
            0.0
        } else {
            delta.signum() * delta.abs().ln()
        } + self.temperature * noise;
        if !score.is_finite() {
            return None;
        }
        self.heap.push(Candidate {
            score,
            serial: self.serial,
            a,
            b,
        });
        self.serial += 1;
        Some(())
    }

    fn path(
        graph: &Graph,
        max_cost: f64,
        rng: &mut Rng,
        meter: &mut Meter,
    ) -> Option<Option<(Vec<Join>, f64)>> {
        let n = graph.n;
        let nodes = 2 * n - 1;
        let capacity = 2 * (graph.ends.len() + graph.n) + 1;
        meter.charge((nodes + graph.ends.len() * 2 + graph.masks.len() + 30) as u64)?;
        let mut t = Self {
            degree: graph.degree.clone(),
            masks: graph.masks.clone(),
            words: graph.words,
            active: vec![true; nodes],
            ends: graph.ends.clone(),
            heap: BinaryHeap::with_capacity(capacity),
            serial: 0,
            scale: 0.1 + 3.9 * rng.random(),
            temperature: (0.001_f64.ln() * (1.0 - rng.random())).exp(),
        };
        for &(a, b) in &graph.ends {
            t.push(a, b, rng, meter)?;
        }
        let mut joins = Vec::with_capacity(n - 1);
        let mut cost = 0.0;
        let pop_price = 3 + 4 * (capacity.ilog2() as u64 + 1);
        while let Some(Candidate { a, b, .. }) = t.heap.pop() {
            meter.charge(pop_price)?;
            if !t.active[a] || !t.active[b] {
                continue;
            }
            t.active[a] = false;
            t.active[b] = false;
            let next = n + joins.len();
            joins.push((a, b));
            let mut union = 0;
            let mut degree = 0;
            for w in 0..t.words {
                let am = t.masks[a * t.words + w];
                let bm = t.masks[b * t.words + w];
                union += (am | bm).count_ones();
                let mask = am ^ bm;
                degree += mask.count_ones() as usize;
                t.masks[next * t.words + w] = mask;
            }
            meter.charge((12 * t.words + 12 + 8 * degree) as u64)?;
            cost += (2.0 * union as f64).exp2();
            if cost >= max_cost {
                return Some(None);
            }
            t.degree[next] = degree;
            for w in 0..t.words {
                let mut mask = t.masks[next * t.words + w];
                while mask != 0 {
                    let e = 64 * w + mask.trailing_zeros() as usize;
                    mask &= mask - 1;
                    let pair = &mut t.ends[e];
                    let peer = if pair.0 == a || pair.0 == b {
                        pair.0 = next;
                        pair.1
                    } else {
                        pair.1 = next;
                        pair.0
                    };
                    t.push(next, peer, rng, meter)?;
                }
            }
        }
        if joins.len() != n - 1 {
            return None;
        }
        Some(Some((joins, cost)))
    }
}

pub(super) fn search(axes: &[Vec<usize>], live: u64, meter: &mut Meter) -> Option<Vec<Join>> {
    match axes.len() {
        0 => return None,
        1 => return Some(Vec::new()),
        2 => return Some(vec![(0, 1)]),
        _ => {}
    }
    let graph = Graph::new(axes, live, meter)?;
    let heap_slots = 2 * (graph.ends.len() + graph.n) + 1;
    meter.space(
        live + 2 * graph.heap_bytes()
            + list_bytes::<bool>(graph.degree.len())
            + list_bytes::<Candidate>(heap_slots)
            + 2 * list_bytes::<Join>(graph.n),
    )?;
    meter.charge(24 * 624)?;
    let mut rng = Rng::new(SEARCH_SEED);
    let mut best = None;
    let mut limit = f64::INFINITY;
    for _ in 0..TRIALS {
        if let Some((joins, cost)) = Trial::path(&graph, limit, &mut rng, meter)? {
            limit = cost;
            best = Some(joins);
        }
    }
    best
}
