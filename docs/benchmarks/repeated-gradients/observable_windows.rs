//! Dense adjoints on exact local windows of the three-layer open Ising benchmark.
use num_complex::Complex64 as C;
use std::{env, fs, hint::black_box, ops::Range, time::Instant};

const LAYERS: usize = 3;

struct Layer {
    wires: Range<usize>,
    edge_mask: usize,
}

struct Window {
    start: usize,
    width: usize,
    centers: Range<usize>,
    layers: [Layer; LAYERS],
}

impl Window {
    fn new(n: usize, centers: Range<usize>) -> Self {
        let start = centers.start.saturating_sub(LAYERS);
        let width = (centers.end + LAYERS).min(n) - start;
        let layers = std::array::from_fn(|layer| {
            // X acquires at most its nearest neighbors per commuting CZ layer.
            // The accompanying ZZ term commutes with the final CZ layer.
            let radius = LAYERS - layer;
            let lo = centers.start.saturating_sub(radius) - start;
            let hi = (centers.end + radius).min(n) - start;
            let edge_mask = (lo..hi - 1).fold(0, |mask, wire| mask | (1 << wire));
            Layer {
                wires: lo..hi,
                edge_mask,
            }
        });
        Self {
            start,
            width,
            centers,
            layers,
        }
    }
}

fn real_overlap(a: C, b: C) -> f64 {
    a.re * b.re + a.im * b.im
}

fn controlled_z(state: &mut [C], edge_mask: usize) {
    for (index, value) in state.iter_mut().enumerate() {
        if (index & (index >> 1) & edge_mask).count_ones() % 2 != 0 {
            *value = -*value;
        }
    }
}

fn forward(ket: &mut [C], wire: usize, (sin, cos): (f64, f64), phase: C) {
    let bit = 1 << wire;
    for block in ket.chunks_exact_mut(2 * bit) {
        let (low, high) = block.split_at_mut(bit);
        for (a, b) in low.iter_mut().zip(high) {
            (*a, *b) = (cos * *a - sin * *b, phase * (sin * *a + cos * *b));
        }
    }
}

fn reverse(ket: &mut [C], dual: &mut [C], wire: usize, (sin, cos): (f64, f64), phase: C) -> f64 {
    let bit = 1 << wire;
    let undo_phase = phase.conj();
    let mut derivative = 0.;
    for (state_block, dual_block) in ket
        .chunks_exact_mut(2 * bit)
        .zip(dual.chunks_exact_mut(2 * bit))
    {
        let (state_low, state_high) = state_block.split_at_mut(bit);
        let (dual_low, dual_high) = dual_block.split_at_mut(bit);
        for i in 0..bit {
            let a = state_low[i];
            let b = state_high[i] * undo_phase;
            let c = dual_low[i];
            let d = dual_high[i] * undo_phase;
            // Twice the Ry generator sends (a, b) to (-b, a).
            derivative += real_overlap(d, a) - real_overlap(c, b);
            (state_low[i], state_high[i]) = (cos * a + sin * b, cos * b - sin * a);
            (dual_low[i], dual_high[i]) = (cos * c + sin * d, cos * d - sin * c);
        }
    }
    derivative
}

struct Plan {
    n: usize,
    windows: Vec<Window>,
}

impl Plan {
    fn new(n: usize, group: usize) -> Self {
        assert!(n > 0 && (1..=2).contains(&group));
        let windows = (0..n)
            .step_by(group)
            .map(|q| Window::new(n, q..(q + group).min(n)))
            .collect();
        Self { n, windows }
    }

    fn evaluate(&self, params: &[f64], phases: &[C]) -> Vec<f64> {
        assert_eq!(params.len(), LAYERS * self.n);
        let rotations: Vec<_> = params.iter().map(|theta| (0.5 * theta).sin_cos()).collect();
        let mut result = vec![0.; params.len() + 1];
        let mut energy_correction = 0.;
        for window in &self.windows {
            let mut ket = vec![C::ZERO; 1 << window.width];
            ket[0] = C::ONE;
            for (layer, gates) in window.layers.iter().enumerate() {
                for wire in gates.wires.clone() {
                    let slot = layer * self.n + window.start + wire;
                    forward(&mut ket, wire, rotations[slot], phases[slot]);
                }
                controlled_z(&mut ket, gates.edge_mask);
            }
            let mut dual = vec![C::ZERO; ket.len()];
            for q in window.centers.clone() {
                let bit = 1 << (q - window.start);
                for (i, value) in dual.iter_mut().enumerate() {
                    *value -= 0.7 * ket[i ^ bit];
                    if q + 1 < self.n {
                        *value += if (i ^ (i >> 1)) & bit != 0 {
                            ket[i]
                        } else {
                            -ket[i]
                        };
                    }
                }
            }
            let norm = ket.iter().map(C::norm_sqr).sum::<f64>();
            let energy = ket
                .iter()
                .zip(&dual)
                .map(|(&k, &d)| real_overlap(k, d))
                .sum::<f64>()
                / norm;
            let increment = energy - energy_correction;
            let next_energy = result[0] + increment;
            energy_correction = (next_energy - result[0]) - increment;
            result[0] = next_energy;

            // Differentiate the normalized expectation in each window and add
            // overlapping contributions to the original parameter slot.
            for (b, k) in dual.iter_mut().zip(&ket) {
                *b = (*b - energy * k) / norm;
            }
            for (layer, gates) in window.layers.iter().enumerate().rev() {
                controlled_z(&mut ket, gates.edge_mask);
                controlled_z(&mut dual, gates.edge_mask);
                for wire in gates.wires.clone().rev() {
                    let slot = layer * self.n + window.start + wire;
                    result[1 + slot] +=
                        reverse(&mut ket, &mut dual, wire, rotations[slot], phases[slot]);
                }
            }
        }
        result
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let n = args[2].parse().unwrap();
    let group = args[4].parse().unwrap();
    let rows: Vec<Vec<f64>> = fs::read_to_string(&args[3])
        .unwrap()
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect()
        })
        .collect();
    // The common fixed phase coefficients are also set up before timing in mps.rs.
    let phases: Vec<_> = (0..LAYERS * n)
        .map(|i| C::from_polar(1., 0.27 + 0.07 * (i % n) as f64 + 0.11 * (i / n) as f64))
        .collect();
    let start = Instant::now();
    let plan = Plan::new(n, group);
    let start = match args[1].as_str() {
        "mps-first" => start,
        "mps-reverse" => {
            black_box(plan.evaluate(&rows[0], &phases));
            Instant::now()
        }
        _ => panic!("expected mps-first or mps-reverse"),
    };
    let result: Vec<_> = rows.iter().map(|r| plan.evaluate(r, &phases)).collect();
    println!("{}", start.elapsed().as_nanos());
    for row in result {
        println!(
            "{}",
            row.iter().map(f64::to_string).collect::<Vec<_>>().join(" ")
        );
    }
}
