//! Independent replay of physical-wire evidence from the entropy tree benchmark.
#[cfg(target_os = "macos")]
#[allow(dead_code)]
#[path = "../../../gate-dominance/src/heap.rs"]
mod heap;

#[cfg(target_os = "macos")]
fn memory_budget() -> usize {
    5_000_000_000
}

use num_complex::Complex64;
use quantsim_core::BasisIndex;
use rand::{rngs::StdRng, Rng, SeedableRng};

fn unit(quarter_turns: usize) -> Complex64 {
    [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I][quarter_turns % 4]
}

#[derive(Default)]
struct Fixture {
    signs: Vec<bool>,
    // Endpoints are physical wire labels in authored gate order.
    edges: Vec<(usize, usize, usize)>,
    targets: Vec<usize>,
}

impl Fixture {
    fn target_mask(&self) -> Vec<bool> {
        let mut mask = vec![false; self.signs.len()];
        for &q in &self.targets {
            assert!(!mask[q], "duplicate terminal H on {q}");
            mask[q] = true;
        }
        mask
    }

    fn independent(&self) -> bool {
        let mask = self.target_mask();
        self.edges.iter().all(|&(q, r, _)| !mask[q] || !mask[r])
    }

    fn local_turns(&self, q: usize, value: impl Fn(usize) -> bool) -> usize {
        let mut turns = 2 * usize::from(self.signs[q]);
        for &(a, b, w) in &self.edges {
            if (a == q && value(b)) || (b == q && value(a)) {
                turns += w;
            }
        }
        turns
    }

    // Multiply Gaussian-integer numerators, then normalize once. On these
    // inputs the nonzero components are signed powers of two up to 2^500,
    // so the products are exactly representable even at the widest trial.
    fn amplitude(&self, address: &BasisIndex) -> Complex64 {
        let n = self.signs.len();
        assert!(n <= 500 && self.independent());
        let mask = self.target_mask();
        let exterior = |q: usize| !mask[q] && address.bit(q as u64);
        let mut turns = 0;
        for (q, &sign) in self.signs.iter().enumerate() {
            if exterior(q) && sign {
                turns += 2;
            }
        }
        for &(a, b, w) in &self.edges {
            if exterior(a) && exterior(b) {
                turns += w;
            }
        }
        let mut product = unit(turns);
        for &q in &self.targets {
            let phase = self.local_turns(q, exterior) + 2 * usize::from(address.bit(q as u64));
            product *= Complex64::ONE + unit(phase);
        }
        product * 2f64.powf(-0.5 * (n + self.targets.len()) as f64)
    }

    // Apply the final Hadamards as ordinary dense butterflies, even when
    // two transformed wires are linked. Used only at small widths.
    fn dense(&self) -> Vec<Complex64> {
        let n = self.signs.len();
        assert!(n <= 16);
        let mut values: Vec<_> = (0..1usize << n)
            .map(|word| {
                let occupied = |q| word & (1usize << q) != 0usize;
                let mut turns = 2 * self
                    .signs
                    .iter()
                    .enumerate()
                    .filter(|&(q, &signed)| occupied(q) && signed)
                    .count();
                for &(a, b, w) in &self.edges {
                    if occupied(a) && occupied(b) {
                        turns += w;
                    }
                }
                unit(turns)
            })
            .collect();
        for &q in &self.targets {
            let stride = 1 << q;
            for block in values.chunks_exact_mut(2 * stride) {
                let (lo, hi) = block.split_at_mut(stride);
                for (a, b) in lo.iter_mut().zip(hi) {
                    (*a, *b) = (*a + *b, *a - *b);
                }
            }
        }
        let scale = 2f64.powf(-0.5 * (n + self.targets.len()) as f64);
        for z in &mut values {
            *z *= scale;
        }
        values
    }

    fn marginal(&self, q: usize) -> f64 {
        if !self.targets.contains(&q) {
            return 0.5;
        }
        let mut characteristic = unit(2 * usize::from(self.signs[q]));
        for &(a, b, w) in &self.edges {
            if a == q || b == q {
                characteristic *= (Complex64::ONE + unit(w)) * 0.5;
            }
        }
        (1.0 - characteristic.re) * 0.5
    }

    // Rebuild only for an untimed public marginal check. The independent
    // expected value averages complex phases over the authored controls.
    fn check_grouped_marginals(&self) -> usize {
        use quantsim_core::{
            circuit::Circuit,
            core::compact::CompactState,
            types::{Gate, Operation},
        };
        let mut circuit = Circuit::new(self.signs.len());
        let single = |gate, q| Operation::new(gate, vec![q as u32], vec![]);
        circuit
            .steps
            .push((0..self.signs.len()).map(|q| single(Gate::H, q)).collect());
        circuit.steps.push(
            self.signs
                .iter()
                .enumerate()
                .filter(|(_, sign)| **sign)
                .map(|(q, _)| single(Gate::Z, q))
                .collect(),
        );
        for &(a, b, w) in &self.edges {
            let turn = match w {
                1 => 0.5,
                3 => -0.5,
                _ => panic!("unsupported benchmark turn"),
            };
            circuit.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![a as u32, b as u32],
                vec![turn],
            )]);
        }
        circuit
            .steps
            .push(self.targets.iter().map(|&q| single(Gate::H, q)).collect());
        let CompactState::Grouped(state) = circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("unexpected marginal replay backend")
        };
        for q in 0..self.signs.len() {
            let expected = self.marginal(q) as f32;
            assert_eq!(
                state.probability_one(q),
                Some(expected),
                "wide marginal {q}"
            );
        }
        self.signs.len()
    }

    // Reconstruct the local bit order from the authored joins. Keep explicit
    // factor vectors here instead of reusing the simulator's join tree.
    fn grouped_order(&self) -> Vec<usize> {
        let mut factors: Vec<Vec<_>> = (0..self.signs.len()).map(|q| vec![q]).collect();
        for &(a, b, _) in &self.edges {
            let l = factors.iter().position(|s| s.contains(&a)).unwrap();
            let r = factors.iter().position(|s| s.contains(&b)).unwrap();
            if l != r {
                let mut joined = factors.remove(l.max(r));
                joined.extend(factors.remove(l.min(r)));
                factors.push(joined);
            }
        }
        assert_eq!(factors.len(), 1, "benchmark requires a connected factor");
        factors.pop().unwrap()
    }

    fn grouped_shots(&self, count: usize, seed: u64) -> Vec<BasisIndex> {
        let order = self.grouped_order();
        let mut rng = StdRng::seed_from_u64(seed);
        if self.signs.len() <= 16 {
            // Invert a dense CDF in local factor order. Work in integer mass
            // units to avoid relying on the simulator's CDF implementation.
            let dense = self.dense();
            let total = dense.len() << self.targets.len();
            let mut sum = 0;
            let mut cdf = Vec::with_capacity(dense.len());
            for local in 0..dense.len() {
                let physical = order
                    .iter()
                    .enumerate()
                    .fold(0, |v, (i, &q)| v | ((local >> i) & 1) << q);
                sum += (dense[physical].norm_sqr() * total as f64).round() as usize;
                cdf.push((sum, physical));
            }
            assert_eq!(sum, total);
            return (0..count)
                .map(|_| {
                    let rank = (rng.gen::<f64>() * total as f64) as usize;
                    cdf[cdf.partition_point(|&(end, _)| end <= rank)].1.into()
                })
                .collect();
        }
        assert!(self.signs.len() > 53 && self.independent() && self.targets.len() > 5);
        let mask = self.target_mask();
        (0..count)
            .map(|_| {
                let mut word = BasisIndex::ZERO;
                for &q in &order {
                    if !mask[q] {
                        word.set_bit(q as u64, rng.gen());
                    }
                }
                for &q in &self.targets {
                    // Compare the two possible squared Gaussian numerators. A
                    // random bit is consumed only if they have identical mass.
                    let phase = unit(self.local_turns(q, |v| word.bit(v as u64)));
                    let zero = (Complex64::ONE + phase).norm_sqr();
                    let one = (Complex64::ONE - phase).norm_sqr();
                    let outcome = if zero == one { rng.gen() } else { one > zero };
                    word.set_bit(q as u64, outcome);
                }
                word
            })
            .collect()
    }

    fn paired_shots(&self, count: usize, seed: u64) -> Vec<BasisIndex> {
        let n = self.signs.len();
        assert_eq!(self.targets, (1..n).step_by(2).collect::<Vec<_>>());
        let mut edges = vec![0; n]; // last site has no right neighbor
        for &(a, b, w) in &self.edges {
            assert_eq!(a.abs_diff(b), 1);
            edges[a.min(b)] = w;
        }
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                let mut word = BasisIndex::ZERO;
                for i in 0..n / 2 {
                    let q = 2 * i;
                    let mass = |digit: usize| {
                        let even = (digit >> (i % 2)) & 1;
                        let odd = (digit >> (1 - i % 2)) & 1;
                        let conditional = |t: usize, l: usize, r: usize, y: usize| {
                            let phase = 2 * (usize::from(self.signs[t]) + y)
                                + l * edges[t - 1]
                                + r * edges[t];
                            (Complex64::ONE + unit(phase)).norm_sqr() as u64
                        };
                        // Only the previously observed odd output can distinguish
                        // the two current even values. Integrate the unobserved
                        // next even wire for the new pair's conditional mass.
                        let previous = if i == 0 {
                            1
                        } else {
                            conditional(
                                q - 1,
                                usize::from(word.bit((q - 2) as u64)),
                                even,
                                usize::from(word.bit((q - 1) as u64)),
                            )
                        };
                        previous
                            * (conditional(q + 1, even, 0, odd) + conditional(q + 1, even, 1, odd))
                    };
                    let weights: [u64; 4] = std::array::from_fn(mass);
                    let total: u64 = weights.iter().sum();
                    let random = (rng.gen::<f64>() * (1u64 << 53) as f64) as u64;
                    let mut rank = random * total >> 53;
                    let digit = weights
                        .into_iter()
                        .position(|weight| {
                            if rank < weight {
                                true
                            } else {
                                rank -= weight;
                                false
                            }
                        })
                        .unwrap();
                    word.set_bit((q + i % 2) as u64, digit & 1 != 0);
                    word.set_bit((q + 1 - i % 2) as u64, digit & 2 != 0);
                }
                word
            })
            .collect()
    }
}

fn word(s: &str) -> BasisIndex {
    BasisIndex::parse_bytes(s.trim_start_matches("0x").as_bytes(), 16).unwrap()
}

fn main() {
    let path = std::env::args().nth(1).expect("tree_verify evidence.txt");
    let evidence = std::fs::read_to_string(path).unwrap();
    let mut graph = Fixture::default();
    let mut lines = evidence.lines();
    let header: Vec<_> = lines.next().unwrap().split_whitespace().collect();
    assert_eq!(header.len(), 5);
    assert_eq!(header[0], "fixture");
    let n: usize = header[1].parse().unwrap();
    let route = header[2];
    let count: usize = header[3].parse().unwrap();
    let seed: u64 = header[4].parse().unwrap();
    let mut signs = vec![None; n];
    let mut wires = Vec::new();
    let mut probes = Vec::new();
    let mut shots = Vec::new();
    let mut marginal_count = 0;
    for line in lines {
        let f: Vec<_> = line.split_whitespace().collect();
        let index = |i: usize| f[i].parse::<usize>().unwrap();
        match f[0] {
            "sign" => {
                assert!(index(2) <= 1 && signs[index(1)].replace(index(2) != 0).is_none());
            }
            "edge" => graph.edges.push((index(1), index(2), index(3))),
            "target" => graph.targets.push(index(1)),
            "wires" => wires = f[1..].iter().map(|v| v.parse::<usize>().unwrap()).collect(),
            "amp" => probes.push((
                word(f[1]),
                Complex64::new(f[2].parse().unwrap(), f[3].parse().unwrap()),
            )),
            "shot" => shots.push(word(f[1])),
            other => panic!("unexpected evidence field {other}"),
        }
    }
    graph.signs = signs
        .into_iter()
        .collect::<Option<_>>()
        .expect("missing sign");
    if route == "grouped" && !wires.is_empty() {
        assert_eq!(graph.grouped_order(), wires);
    }
    let dense = (n <= 16).then(|| graph.dense());
    let mut max_relative = 0.0f64;
    let mut zeros = 0;
    let mut exact = 0;
    if n <= 12 {
        assert_eq!(probes.len(), 1usize << n);
        for (x, (addr, _)) in probes.iter().enumerate() {
            assert_eq!(addr, &BasisIndex::from(x));
        }
    } else {
        assert_eq!(probes.len(), 64);
    }
    for (addr, got) in &probes {
        assert!(addr.bits() <= n as u64 && got.re.is_finite() && got.im.is_finite());
        let expected = if let Some(dense) = &dense {
            dense[usize::try_from(addr.clone()).unwrap()]
        } else {
            graph.amplitude(addr)
        };
        if *got == expected {
            exact += 1;
        }
        if expected == Complex64::ZERO {
            zeros += 1;
            // Ordinary floating point MPS contractions may leave roundoff.
            let max = if route == "mps" {
                2f64.powf(-0.25 * n as f64) * 1e-10
            } else {
                0.0
            };
            assert!(got.norm() <= max, "spurious amplitude {addr:x}: {got}");
        } else {
            let error = ((*got - expected) / expected.norm()).norm();
            assert!(
                error < 1e-10,
                "amplitude mismatch {addr:x}: got {got} expected {expected}"
            );
            max_relative = max_relative.max(error);
        }
    }
    if std::env::args().nth(2).as_deref() == Some("--check-marginals") {
        marginal_count = graph.check_grouped_marginals();
    }
    assert_eq!(shots.len(), count);
    if count > 0 {
        let expected = match route {
            "grouped" => graph.grouped_shots(count, seed),
            "mps" | "mps-two-weight" => graph.paired_shots(count, seed),
            _ => panic!("unsupported shot protocol {route}"),
        };
        assert_eq!(shots, expected, "shot sequence mismatch");
    }
    println!("amps={} exact={} zeros={} max_relative={max_relative:e} ordered_shots={count} marginals={}",probes.len(),exact,zeros,marginal_count);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn branching_tree_product_masses_and_marginals_match_literal_walsh_transform() {
        let n = 10;
        for perm in [
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9],
            [9, 0, 4, 1, 8, 3, 6, 2, 5, 7],
        ] {
            let mut signs = vec![false; n];
            for i in [2, 4, 5, 8, 9] {
                signs[perm[i]] = true;
            }
            let mut graph = Fixture {
                signs,
                edges: (1..n)
                    .map(|child| {
                        (
                            perm[(child - 1) / 2],
                            perm[child],
                            if child % 3 == 1 { 3 } else { 1 },
                        )
                    })
                    .collect(),
                targets: [1, 2, 7, 8, 9].map(|i| perm[i]).to_vec(),
            };
            let dense = graph.dense();
            for (x, &z) in dense.iter().enumerate() {
                assert_eq!(graph.amplitude(&x.into()), z);
            }
            for q in 0..n {
                let probability: f64 = dense
                    .iter()
                    .enumerate()
                    .filter(|(x, _)| (x >> q) & 1 == 1)
                    .map(|(_, z)| z.norm_sqr())
                    .sum();
                assert!((graph.marginal(q) - probability).abs() < 1e-12);
            }
            // Exhaust the underlying independent fair bits. Forced outputs
            // have twice as many preimages as a fair output at the same site.
            let mask = graph.target_mask();
            let mut histogram = vec![0usize; 1 << n];
            for input in 0..1usize << n {
                let exterior = |q: usize| !mask[q] && input & (1 << q) != 0;
                let mut out = input;
                for &q in &graph.targets {
                    let p = unit(graph.local_turns(q, exterior));
                    let one = (Complex64::ONE - p).norm_sqr();
                    let zero = (Complex64::ONE + p).norm_sqr();
                    if one == zero {
                        continue;
                    }
                    out = (out & !(1 << q)) | (usize::from(one > zero) << q);
                }
                histogram[out] += 1;
            }
            for (x, &count) in histogram.iter().enumerate() {
                assert_eq!(
                    count,
                    (dense[x].norm_sqr() * (1 << n) as f64).round() as usize
                );
            }
            graph.edges.push((perm[1], perm[7], 1));
            assert!(!graph.independent());
            assert_ne!(graph.dense(), dense);
        }
    }

    #[test]
    fn paired_weights_agree_with_dense_conditional_masses_for_each_draw() {
        let n = 8;
        let graph = Fixture {
            signs: (0..n).map(|i| [1, 3, 6].contains(&i)).collect(),
            edges: (1..n)
                .map(|i| (i - 1, i, if i % 3 == 0 { 3 } else { 1 }))
                .collect(),
            targets: (1..n).step_by(2).collect(),
        };
        let dense = graph.dense();
        for seed in [42, 53, 314159] {
            let mut rng = StdRng::seed_from_u64(seed);
            for actual in graph.paired_shots(128, seed) {
                let mut observed = 0usize;
                for i in 0..n / 2 {
                    let done = (1usize << (2 * i)) - 1;
                    let mut weights = [0.0; 4];
                    for (x, z) in dense
                        .iter()
                        .enumerate()
                        .filter(|(x, _)| x & done == observed)
                    {
                        let a = 2 * i + i % 2;
                        let b = 2 * i + 1 - i % 2;
                        weights[((x >> a) & 1) | (((x >> b) & 1) << 1)] += z.norm_sqr();
                    }
                    let mut draw = rng.gen::<f64>() * weights.iter().sum::<f64>();
                    let digit = weights
                        .into_iter()
                        .position(|w| {
                            if draw < w {
                                true
                            } else {
                                draw -= w;
                                false
                            }
                        })
                        .unwrap();
                    observed |=
                        ((digit & 1) << (2 * i + i % 2)) | ((digit >> 1) << (2 * i + 1 - i % 2));
                }
                assert_eq!(actual, BasisIndex::from(observed));
            }
        }
    }
}
