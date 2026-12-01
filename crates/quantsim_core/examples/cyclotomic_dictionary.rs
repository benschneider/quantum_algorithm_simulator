//! Benchmark-only exact dictionary for H, T and CX from the all-zero input.
//! Usage: cyclotomic_dictionary ROUTE WIDTH ROUNDS FAMILY SEED [vector.bin]
#[path = "cyclotomic_dictionary/phase.rs"]
mod phase;

use num_bigint::BigInt;
use num_complex::Complex32;
use num_traits::ToPrimitive;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
use std::{collections::HashMap, io::Write, time::Instant};

// Coefficients of 1, w, w², w³, with w = exp(i*pi/4). Every entry at a
// given step has the same denominator sqrt(2)^number_of_H_gates.
type Value = [BigInt; 4];

#[derive(Default)]
struct Palette {
    values: Vec<Value>,
    ids: HashMap<Value, u32>,
}

impl Palette {
    fn intern(&mut self, value: Value) -> u32 {
        *self.ids.entry(value.clone()).or_insert_with(|| {
            let id = u32::try_from(self.values.len()).expect("palette exceeds u32");
            self.values.push(value);
            id
        })
    }
}

struct Dictionary {
    labels: Vec<u32>,
    palette: Palette,
    hadamards: i32,
}

impl Dictionary {
    fn new(n: usize) -> Self {
        let mut palette = Palette::default();
        let mut labels = vec![palette.intern(Default::default()); 1 << n];
        labels[0] = palette.intern([1, 0, 0, 0].map(BigInt::from));
        Self {
            labels,
            palette,
            hadamards: 0,
        }
    }

    fn build(circuit: &Circuit) -> Self {
        let mut d = Dictionary::new(circuit.num_qubits);
        for op in circuit.steps.iter().flatten() {
            let q = op.qubits[0] as usize;
            match op.id {
                Gate::H => d.h(q),
                Gate::ZPow => {
                    assert_eq!(
                        op.params.as_slice(),
                        &[quantsim_core::types::Param::Scalar(0.25)]
                    );
                    d.t(q);
                }
                Gate::CX => d.cx(q, op.qubits[1] as usize),
                _ => unreachable!(),
            }
        }
        d
    }

    fn h(&mut self, q: usize) {
        let width = self.palette.values.len();
        let mut next = Palette::default();
        let mut pairs = HashMap::new();
        // Small palettes permit direct indexing by the two input IDs.
        let mut table = if width <= 128 {
            vec![None; width * width]
        } else {
            vec![]
        };
        let stride = 1 << q;
        for block in self.labels.chunks_exact_mut(2 * stride) {
            let (low, high) = block.split_at_mut(stride);
            for (x, y) in low.iter_mut().zip(high) {
                let key = (*x, *y);
                let transform = || {
                    let a = &self.palette.values[key.0 as usize];
                    let b = &self.palette.values[key.1 as usize];
                    (
                        next.intern(std::array::from_fn(|i| &a[i] + &b[i])),
                        next.intern(std::array::from_fn(|i| &a[i] - &b[i])),
                    )
                };
                (*x, *y) = if table.is_empty() {
                    *pairs.entry(key).or_insert_with(transform)
                } else {
                    *table[key.0 as usize * width + key.1 as usize].get_or_insert_with(transform)
                };
            }
        }
        self.palette = next;
        self.hadamards += 1;
    }

    fn t(&mut self, q: usize) {
        let mut rotated = vec![None; self.palette.values.len()];
        let stride = 1 << q;
        for block in self.labels.chunks_exact_mut(2 * stride) {
            for label in &mut block[stride..] {
                *label = *rotated[*label as usize].get_or_insert_with(|| {
                    let [a, b, c, d] = &self.palette.values[*label as usize];
                    self.palette.intern([-d, a.clone(), b.clone(), c.clone()])
                });
            }
        }
    }

    fn cx(&mut self, control: usize, target: usize) {
        let stride = 1 << target;
        for (block_index, block) in self.labels.chunks_exact_mut(2 * stride).enumerate() {
            let base = block_index * 2 * stride;
            let (low, high) = block.split_at_mut(stride);
            for (i, (a, b)) in low.iter_mut().zip(high).enumerate() {
                if (base + i) & (1 << control) != 0 {
                    std::mem::swap(a, b);
                }
            }
        }
    }

    fn readout_palette(&self) -> Vec<Complex32> {
        let scale = 2.0f64.powf(-0.5 * f64::from(self.hadamards));
        let half = std::f64::consts::FRAC_1_SQRT_2;
        self.palette
            .values
            .iter()
            .map(|v| {
                let [a, b, c, d] = v.each_ref().map(|x| x.to_f64().unwrap());
                Complex32::new(
                    ((a + (b - d) * half) * scale) as f32,
                    ((c + (b + d) * half) * scale) as f32,
                )
            })
            .collect()
    }

    fn materialize(&self) -> Vec<Complex32> {
        let values = self.readout_palette();
        self.labels.iter().map(|&id| values[id as usize]).collect()
    }
}

fn fixture(n: usize, rounds: usize, family: &str, seed: u64) -> Circuit {
    let mut circuit = Circuit::new(n);
    let mut rng = StdRng::seed_from_u64(seed);
    let mut wires: Vec<u32> = (0..n as u32).collect();
    let h = |&q: &u32| Operation::new(Gate::H, vec![q], vec![]);
    circuit.steps.push(wires.iter().map(h).collect());
    for _ in 0..rounds {
        wires.shuffle(&mut rng);
        circuit.steps.push(
            wires
                .iter()
                .step_by(2)
                .map(|&q| Operation::new(Gate::ZPow, vec![q], vec![0.25]))
                .collect(),
        );
        circuit.steps.push(
            wires
                .chunks_exact(2)
                .map(|p| Operation::new(Gate::CX, p.to_vec(), vec![]))
                .collect(),
        );
        if family == "interference" {
            circuit.steps.push(wires.iter().step_by(2).map(h).collect());
        }
    }
    circuit
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n = args[2].parse().unwrap();
    let rounds = args[3].parse().unwrap();
    assert!((2..=21).contains(&n) && (1..=8).contains(&rounds));
    assert!(matches!(args[4].as_str(), "phase" | "interference"));
    let circuit = fixture(n, rounds, &args[4], args[5].parse().unwrap());
    if matches!(args[1].as_str(), "section" | "labels" | "transition") {
        assert_eq!(args[4], "phase");
        phase::probe(&args, &circuit);
        return;
    }
    if args[1] == "ops" {
        for op in circuit.steps.iter().flatten() {
            println!("{:?} {:?}", op.id, op.qubits);
        }
        return;
    }
    let start = Instant::now();
    let (vector, probabilities, entries) = match args[1].as_str() {
        "dense" => {
            let r = circuit.run(&Default::default());
            assert!(r.diagnostics.is_empty());
            (r.final_state_vector.unwrap(), r.final_probabilities, 0)
        }
        "dictionary" => {
            let d = Dictionary::build(&circuit);
            let v = d.materialize();
            let p = v.iter().map(|z| z.norm_sqr()).collect();
            (v, p, d.palette.values.len())
        }
        _ => panic!("expected dense, dictionary or ops"),
    };
    let ms = start.elapsed().as_secs_f64() * 1000.;
    assert!((probabilities.iter().map(|&p| f64::from(p)).sum::<f64>() - 1.).abs() < 1e-4);
    println!("{ms:.3},{entries}");
    if let Some(path) = args.get(6) {
        let mut file = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
        for z in vector {
            file.write_all(&z.re.to_le_bytes()).unwrap();
            file.write_all(&z.im.to_le_bytes()).unwrap();
        }
        file.flush().unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interference_keeps_exact_numerators_and_wire_order() {
        let mut d = Dictionary::new(3);
        d.h(2);
        d.t(2);
        d.h(2);
        d.cx(2, 0);
        assert_eq!(d.hadamards, 2);
        for (i, &id) in d.labels.iter().enumerate() {
            let expected = match i {
                0 => [1, 1, 0, 0],
                5 => [1, -1, 0, 0],
                _ => [0; 4],
            };
            assert_eq!(d.palette.values[id as usize], expected.map(BigInt::from));
        }
    }

    #[test]
    fn eight_phase_steps_restore_each_amplitude_exactly() {
        let mut d = Dictionary::new(3);
        d.h(0);
        d.h(1);
        d.t(1);
        let original = d.labels.clone();
        for _ in 0..8 {
            d.t(0);
        }
        assert_eq!(d.labels, original);
    }
}
