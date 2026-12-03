//! Benchmark-only readouts on the same recognized chain.
use super::*;
use crate::{alternating_reference, fixture};
use std::{hint::black_box, time::Instant};

#[derive(Clone, Copy, Default)]
struct Transition {
    output: u8,
    start: u8,
    consumed: u8,
}

struct OrderedPlan {
    width: usize,
    // Most significant pair first, indexed by boundary bit and rank quarter.
    pairs: Vec<[[Transition; 4]; 2]>,
}

impl OrderedPlan {
    fn new(chain: &AlternatingChain) -> Self {
        let pairs = chain
            .sites
            .iter()
            .enumerate()
            .rev()
            .map(|(i, site)| {
                std::array::from_fn(|next| {
                    let mut table = [Transition::default(); 4];
                    let mut start = 0;
                    for digit in 0..4 {
                        let (even, odd) = if i == 0 {
                            (digit >> 1, digit & 1)
                        } else {
                            (digit & 1, digit >> 1)
                        };
                        let weight = usize::from(site.weights[even][odd][next]);
                        table[start..start + weight].fill(Transition {
                            output: (even + 2 * odd) as u8,
                            start: start as u8,
                            consumed: if weight == 2 { 1 } else { 2 },
                        });
                        start += weight;
                    }
                    assert_eq!(start, 4);
                    table
                })
            })
            .collect();
        Self {
            width: chain.width,
            pairs,
        }
    }

    fn decode(&self, rank: u128) -> u128 {
        let mut bits = rank << (128 - self.width);
        let mut output = 0;
        let mut next = 0;
        for table in &self.pairs {
            let t = table[next][(bits >> 126) as usize];
            // Recenter the rank within the chosen interval, then scale it
            // back to a full word. A double quarter consumes one bit.
            bits = bits.wrapping_sub(u128::from(t.start) << 126) << t.consumed;
            next = usize::from(t.output & 1);
            output = (output << 2) | u128::from(t.output);
        }
        output
    }

    fn sample(&self, count: u32, seed: u64) -> Vec<u128> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                let rank = if self.width <= f64::MANTISSA_DIGITS as usize {
                    (rng.gen::<f64>() * (1u128 << self.width) as f64) as u128
                } else {
                    rng.gen::<u128>() >> (128 - self.width)
                };
                self.decode(rank)
            })
            .collect()
    }
}

// Two signs, four quarter turns per edge, and the special order of the lowest
// pair give 64 possible local tables. A chain only needs one key per pair.
static ORDERED_STEPS: [[[Transition; 4]; 2]; 64] = {
    let empty = Transition {
        output: 0,
        start: 0,
        consumed: 0,
    };
    let mut tables = [[[empty; 4]; 2]; 64];
    let mut key = 0;
    while key < 64 {
        let mut next = 0;
        while next < 2 {
            let mut start = 0;
            let mut digit = 0;
            while digit < 4 {
                let output = if key & 32 == 0 {
                    digit
                } else {
                    (digit >> 1) | ((digit & 1) << 1)
                };
                let phase = 2 * ((key >> 4) & 1)
                    + ((key >> 2) & 3) * (output & 1)
                    + (key & 3) * next
                    + 2 * (output >> 1);
                let weight = [2, 1, 0, 1][phase % 4];
                let mut quarter = start;
                while quarter < start + weight {
                    tables[key][next][quarter] = Transition {
                        output: output as u8,
                        start: start as u8,
                        consumed: if weight == 2 { 1 } else { 2 },
                    };
                    quarter += 1;
                }
                start += weight;
                digit += 1;
            }
            assert!(start == 4);
            next += 1;
        }
        key += 1;
    }
    tables
};

struct SharedOrderedPlan {
    width: usize,
    keys: Vec<u8>,
}

impl SharedOrderedPlan {
    fn new(chain: &AlternatingChain) -> Self {
        let keys = chain
            .sites
            .iter()
            .enumerate()
            .rev()
            .map(|(i, site)| {
                (usize::from(i == 0) * 32
                    + (site.odd_sign / 2) * 16
                    + site.left_edge * 4
                    + site.right_edge) as u8
            })
            .collect();
        Self {
            width: chain.width,
            keys,
        }
    }

    fn decode<const LANES: usize>(&self, mut aligned_ranks: [u128; LANES]) -> [u128; LANES] {
        let mut outputs = [0; LANES];
        for &key in &self.keys {
            let table = &ORDERED_STEPS[usize::from(key)];
            for (rank, output) in aligned_ranks.iter_mut().zip(&mut outputs) {
                let next = (*output & 1) as usize;
                let step = table[next][(*rank >> 126) as usize];
                *rank = rank.wrapping_sub(u128::from(step.start) << 126) << step.consumed;
                *output = (*output << 2) | u128::from(step.output);
            }
        }
        outputs
    }

    fn sample<const LANES: usize>(&self, count: u32, seed: u64) -> Vec<u128> {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut rank = || {
            if self.width <= f64::MANTISSA_DIGITS as usize {
                ((rng.gen::<f64>() * (1u128 << self.width) as f64) as u128) << (128 - self.width)
            } else {
                rng.gen::<u128>() & (u128::MAX << (128 - self.width))
            }
        };
        let mut result = Vec::with_capacity(count as usize);
        for _ in 0..count as usize / LANES {
            result.extend(self.decode(std::array::from_fn::<_, LANES, _>(|_| rank())));
        }
        for _ in 0..count as usize % LANES {
            result.extend(self.decode([rank()]));
        }
        result
    }
}

struct PairedTransition {
    total: u8,
    output: [u8; 16],
}

struct PairedPlan {
    pairs: Vec<[PairedTransition; 4]>,
}

impl PairedPlan {
    fn new(chain: &AlternatingChain) -> Self {
        let pairs = chain
            .sites
            .iter()
            .enumerate()
            .map(|(i, site)| {
                std::array::from_fn(|previous| {
                    let incoming = if i == 0 {
                        [1; 2]
                    } else {
                        chain.sites[i - 1].weights[previous & 1][previous >> 1]
                    };
                    let total = 4 * (incoming[0] + incoming[1]);
                    let mut output = [0; 16];
                    let mut start = 0;
                    for digit in 0..4 {
                        let (even, odd) = if i % 2 == 0 {
                            (digit & 1, digit >> 1)
                        } else {
                            (digit >> 1, digit & 1)
                        };
                        let outgoing = site.weights[even][odd];
                        let weight = usize::from(incoming[even] * (outgoing[0] + outgoing[1]));
                        output[start..start + weight].fill((even + 2 * odd) as u8);
                        start += weight;
                    }
                    assert_eq!(start, usize::from(total));
                    PairedTransition { total, output }
                })
            })
            .collect();
        Self { pairs }
    }

    fn sample(&self, count: u32, seed: u64) -> Vec<u128> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                let mut address = 0;
                let mut previous = 0;
                for (i, table) in self.pairs.iter().enumerate() {
                    let transition = &table[previous];
                    let draw = (rng.gen::<f64>() * f64::from(transition.total)) as usize;
                    let output = transition.output[draw];
                    address |= u128::from(output) << (2 * i);
                    previous = usize::from(output);
                }
                address
            })
            .collect()
    }
}

struct DirectPlan {
    width: usize,
    evens: u128,
    signs: u128,
    left: [u128; 2],
    right: [u128; 2],
}

impl DirectPlan {
    fn new(chain: &AlternatingChain) -> Self {
        let mut p = Self {
            width: chain.width,
            evens: ((1u128 << chain.width) - 1) / 3,
            signs: 0,
            left: [0; 2],
            right: [0; 2],
        };
        for (i, site) in chain.sites.iter().enumerate() {
            let odd = 2 * i + 1;
            p.signs |= ((site.odd_sign / 2) as u128) << odd;
            for bit in 0..2 {
                p.left[bit] |= (((site.left_edge >> bit) & 1) as u128) << odd;
                p.right[bit] |= (((site.right_edge >> bit) & 1) as u128) << odd;
            }
        }
        p
    }

    fn decode(&self, random: u128) -> u128 {
        let even = random & self.evens;
        let left = even << 1;
        let right = even >> 1;
        let a = left & self.left[0];
        let b = right & self.right[0];
        let fair = a ^ b;
        let forced = self.signs ^ (left & self.left[1]) ^ (right & self.right[1]) ^ (a & b);
        even | (fair & random) | (!fair & forced)
    }

    fn sample(&self, count: u32, seed: u64) -> Vec<u128> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| self.decode(rng.gen::<u128>() >> (128 - self.width)))
            .collect()
    }
}

fn circuit_data(n: usize, seed: u64) -> (Vec<bool>, Vec<u8>) {
    let mut rng = StdRng::seed_from_u64(seed);
    let signs = (0..n).map(|_| rng.gen()).collect();
    let edges = (1..n).map(|_| rng.gen_range(1..=3)).collect();
    (signs, edges)
}

#[test]
fn verify_readouts() {
    for n in [10, 16, 20, 24, 26, 28, 50, 52, 54, 100] {
        for seed in [17, 53, 119] {
            let (signs, edges) = circuit_data(n, seed);
            let c = AlternatingChain::from_circuit(&fixture(&signs, &edges)).unwrap();
            let ordered = OrderedPlan::new(&c);
            let direct = DirectPlan::new(&c);
            let shared = SharedOrderedPlan::new(&c);
            if n == 10 {
                let mut histogram = vec![0; 1 << n];
                let mut sorted = Vec::new();
                for r in 0..1u128 << n {
                    histogram[direct.decode(r) as usize] += 1;
                    sorted.push(ordered.decode(r));
                    assert_eq!(shared.decode([r << (128 - n)])[0], ordered.decode(r));
                }
                let mut offset = 0;
                for digit in 0..1usize << n {
                    let addr = digit & !3 | (digit & 1) << 1 | (digit & 2) >> 1;
                    let exact = alternating_reference::amplitude(&signs, &edges, addr as u128);
                    let mass = (exact.norm_sqr() * (1 << n) as f64).round() as usize;
                    assert_eq!(histogram[addr], mass);
                    assert!(sorted[offset..offset + mass]
                        .iter()
                        .all(|&v| v == addr as u128));
                    offset += mass;
                }
                assert_eq!(offset, sorted.len());
            }
            for s in [42, 53, 314159] {
                let paired = PairedPlan::new(&c).sample(256, s);
                assert_eq!(paired, c.sample_pairs(256, s));
                assert_eq!(
                    alternating_reference::check_shots(&signs, &edges, "mps", s, &paired),
                    256
                );
                let draws = ordered.sample(256, s);
                assert_eq!(draws, c.sample(256, s));
                assert_eq!(shared.sample::<1>(256, s), draws);
                assert_eq!(shared.sample::<4>(256, s), draws);
                for count in 0..9 {
                    assert_eq!(shared.sample::<4>(count, s), draws[..count as usize]);
                }
                assert_eq!(
                    alternating_reference::check_shots(&signs, &edges, "grouped", s, &draws),
                    256
                );
                let mut rng = StdRng::seed_from_u64(s);
                for word in direct.sample(256, s) {
                    let random = rng.gen::<u128>() >> (128 - n);
                    let bit = |i: usize| ((random >> i) & 1) as u8;
                    for q in (0..n).step_by(2) {
                        assert_eq!(((word >> q) & 1) as u8, bit(q));
                        let phase = (2 * u8::from(signs[q + 1])
                            + edges[q] * bit(q)
                            + edges.get(q + 1).copied().unwrap_or(0) * bit(q + 2))
                            % 4;
                        let odd = if phase % 2 == 1 {
                            bit(q + 1)
                        } else {
                            phase / 2
                        };
                        assert_eq!(((word >> (q + 1)) & 1) as u8, odd);
                    }
                }
            }
        }
    }
}

#[test]
#[ignore = "native readout timing sweep"]
fn time_readouts() {
    time_methods(false);
}

#[test]
#[ignore = "ordered CDF timing sweep"]
fn time_ordered_readouts() {
    time_methods(true);
}

fn time_methods(ordered_only: bool) {
    println!("width,circuit_seed,shots,repeat,method,prepare_and_sample_ns");
    for n in [10, 16, 20, 24, 26, 28, 50, 100] {
        for seed in [17, 53, 119] {
            let (signs, edges) = circuit_data(n, seed);
            let circuit = fixture(&signs, &edges);
            let counts: &[u32] = if ordered_only {
                &[1, 4, 16, 256, 768]
            } else {
                &[1, 16, 256, 768]
            };
            let methods: &[usize] = if ordered_only {
                &[1, 2, 5, 6]
            } else {
                &[0, 1, 2, 3, 4]
            };
            for &count in counts {
                let iterations = if count <= 16 { 128 } else { 16 };
                for rep in 0..methods.len() * 2 {
                    for offset in 0..methods.len() {
                        let method = methods[(offset + rep) % methods.len()];
                        let start = Instant::now();
                        for i in 0..iterations {
                            let chain =
                                AlternatingChain::from_circuit(black_box(&circuit)).unwrap();
                            let s = black_box(42 + i as u64);
                            let result = match method {
                                0 => chain.sample_pairs(count, s),
                                1 => chain.sample(count, s),
                                2 => OrderedPlan::new(&chain).sample(count, s),
                                5 => SharedOrderedPlan::new(&chain).sample::<1>(count, s),
                                6 => SharedOrderedPlan::new(&chain).sample::<4>(count, s),
                                4 => PairedPlan::new(&chain).sample(count, s),
                                _ => DirectPlan::new(&chain).sample(count, s),
                            };
                            black_box(result);
                        }
                        let nanos = start.elapsed().as_nanos() / iterations;
                        println!(
                            "{n},{seed},{count},{rep},{},{nanos}",
                            [
                                "mps-order",
                                "ordered-scan",
                                "ordered-table",
                                "direct",
                                "mps-table",
                                "ordered-shared",
                                "ordered-shared-four"
                            ][method]
                        );
                    }
                }
            }
        }
    }
}
