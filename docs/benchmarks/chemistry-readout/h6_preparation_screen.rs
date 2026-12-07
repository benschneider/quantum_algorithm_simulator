//! H6 preparation screen. Build and run instructions are in H6_PREPARATION_SCREEN.md.
#[path = "h6_screen_compiler.rs"]
mod compiler;
#[path = "h6_screen_exchange.rs"]
mod exchange;

use quantsim_core::{circuit::Circuit, types::Gate};
use std::{env, fs, hint::black_box, time::Instant};

struct Fixture {
    name: String,
    energy: f64,
    vector: Vec<f64>,
    h: Vec<f64>,
}

impl Fixture {
    fn read(path: &str) -> Self {
        let contents = fs::read_to_string(path).expect("fixture path");
        let mut entries = contents.split_whitespace();
        let name = entries.next().unwrap().to_owned();
        let numbers: Vec<f64> = entries
            .map(|n| n.parse().expect("fixture number"))
            .collect();
        assert_eq!(numbers.len(), 1 + 400 + 400 * 400);
        Self {
            name,
            energy: numbers[0],
            vector: numbers[1..401].to_vec(),
            h: numbers[401..].to_vec(),
        }
    }
}

#[derive(Clone, Copy)]
struct Cell {
    split: bool,
    sparse: bool,
    excitation_order: bool,
    exchange: bool,
}

impl Cell {
    fn prepare(self, source: &[f64]) -> (Circuit, Vec<usize>) {
        if self.exchange {
            return exchange::candidate(source).expect("spin-exchange symmetry");
        }
        let mut masks: Vec<usize> = (0usize..64).filter(|m| m.count_ones() == 3).collect();
        let natural = masks.clone();
        if self.excitation_order {
            masks.sort_by_key(|m| ((m & !7usize).count_ones(), *m));
        }
        let mut rank = [0; 64];
        for (i, m) in masks.into_iter().enumerate() {
            rank[m] = i;
        }
        let ranks: Vec<_> = natural.iter().map(|m| rank[*m]).collect();
        let stride = if self.split { 32 } else { 20 };
        let mut values = vec![0.; if self.split { 1024 } else { 512 }];
        let mut addresses = Vec::with_capacity(400);
        for (i, &v) in source.iter().enumerate() {
            let address = ranks[i % 20] + stride * ranks[i / 20];
            addresses.push(address);
            values[address] = v;
        }
        (compiler::compile(&values, self.sparse), addresses)
    }
    fn encoding(self) -> &'static str {
        if self.exchange {
            "exchange"
        } else if self.split {
            "split"
        } else {
            "packed"
        }
    }
}

fn check(c: &Circuit, map: &[usize], f: &Fixture) -> (f64, f64, f64, f64) {
    let readout = c.run_readout_prefix(c.steps.len());
    assert!(readout.diagnostics.is_empty());
    let v = readout.final_state_vector.unwrap();
    let mut assigned = vec![false; v.len()];
    let mut re = Vec::new();
    let mut im = Vec::new();
    for &j in map {
        assert!(!assigned[j]);
        assigned[j] = true;
        re.push(f64::from(v[j].re));
        im.push(f64::from(v[j].im));
    }
    let p = |i: usize| f64::from(v[i].re).powi(2) + f64::from(v[i].im).powi(2);
    let norm: f64 = (0..v.len()).map(p).sum();
    let leak: f64 = (0..v.len()).filter(|&i| !assigned[i]).map(p).sum::<f64>() / norm;
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let overlap = dot(&re, &f.vector);
    let error = re
        .iter()
        .zip(&im)
        .zip(&f.vector)
        .map(|((&x, &y), &z)| (x * overlap.signum() - z).hypot(y))
        .fold(0., f64::max);
    let infidelity = (1.
        - (overlap.powi(2) + dot(&im, &f.vector).powi(2)) / (norm * dot(&f.vector, &f.vector)))
    .max(0.);
    let energy =
        f.h.chunks_exact(400)
            .enumerate()
            .map(|(i, row)| re[i] * dot(row, &re) + im[i] * dot(row, &im))
            .sum::<f64>()
            / (dot(&re, &re) + dot(&im, &im));
    assert!(
        (norm - 1.).abs() < 1e-5
            && error < 5e-6
            && leak < 1e-10
            && infidelity < 1e-9
            && (energy - f.energy).abs() < 1e-8,
        "{} norm={norm} amp={error} leakage={leak} infidelity={infidelity} E={energy}",
        f.name
    );
    (error, leak, infidelity, (energy - f.energy).abs())
}

fn costs(c: &Circuit) -> (usize, usize, usize) {
    let mut ready = vec![0; c.num_qubits];
    let (mut ry, mut cx) = (0, 0);
    for op in c.steps.iter().flatten() {
        match op.id {
            Gate::Ry => ry += 1,
            Gate::CX => cx += 1,
            _ => panic!("unexpected primitive"),
        }
        let next = op.qubits.iter().map(|q| ready[*q as usize]).max().unwrap() + 1;
        for &q in &op.qubits {
            ready[q as usize] = next;
        }
    }
    (ry, cx, ready.into_iter().max().unwrap())
}

fn main() {
    let mut cells = Vec::new();
    for split in [false, true] {
        for sparse in [false, true] {
            for excitation_order in [false, true] {
                cells.push(Cell {
                    split,
                    sparse,
                    excitation_order,
                    exchange: false,
                });
            }
        }
    }
    cells.push(Cell {
        split: false,
        sparse: true,
        excitation_order: false,
        exchange: true,
    });
    let fixtures: Vec<_> = env::args().skip(1).map(|p| Fixture::read(&p)).collect();
    assert!(!fixtures.is_empty());
    // A normalized determinant with different alpha/beta occupations has no
    // matching transposed coefficient. It must stay on the general path.
    let mut asymmetric = vec![0.; 400];
    asymmetric[1] = 1.;
    assert!(exchange::candidate(&asymmetric).is_err());
    let variants: Vec<_> = fixtures
        .iter()
        .flat_map(|f| cells.iter().map(move |&cell| (f, cell)))
        .collect();
    let mut times = vec![Vec::new(); variants.len()];
    let mut results = Vec::new();
    for &(f, cell) in &variants {
        let (c, map) = cell.prepare(&f.vector);
        results.push((costs(&c), check(&c, &map, f), c.num_qubits));
    }
    // Warm once, then interleave implementation and geometry with a reproducible shuffle.
    let mut rng = 9111u64;
    for round in 0..22 {
        let mut order: Vec<_> = (0..variants.len()).collect();
        for i in (1..order.len()).rev() {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            order.swap(i, ((rng >> 32) as usize) % (i + 1));
        }
        for i in order {
            let (f, cell) = variants[i];
            let start = Instant::now();
            let (c, _map) = cell.prepare(black_box(&f.vector));
            let built = Instant::now();
            let out = c.run_readout_prefix(c.steps.len());
            black_box(&out);
            let end = Instant::now();
            if round > 0 {
                times[i].push([
                    built.duration_since(start).as_secs_f64() * 1e6,
                    end.duration_since(built).as_secs_f64() * 1e6,
                    end.duration_since(start).as_secs_f64() * 1e6,
                ]);
            }
        }
    }
    println!("geometry,encoding,compiler,ordering,qubits,ry,cx,gates,depth,build_us,replay_us,total_us,total_p25_us,total_p75_us,max_amp_err,leakage,infidelity,energy_err_Eh");
    for (i, (f, cell)) in variants.into_iter().enumerate() {
        let ((ry, cx, depth), (err, leak, infidelity, de), width) = results[i];
        let quantile = |k: usize, j: usize| {
            let mut x: Vec<_> = times[i].iter().map(|t| t[k]).collect();
            x.sort_by(f64::total_cmp);
            x[j]
        };
        let compiler = if cell.sparse { "pruned" } else { "full" };
        let ordering = if cell.exchange {
            "unordered-pairs"
        } else if cell.excitation_order {
            "excitation"
        } else {
            "natural"
        };
        println!("{},{},{compiler},{ordering},{width},{ry},{cx},{},{depth},{:.2},{:.2},{:.2},{:.2},{:.2},{err:.3e},{leak:.3e},{infidelity:.3e},{de:.3e}",f.name,cell.encoding(),ry+cx,quantile(0,10),quantile(1,10),quantile(2,10),quantile(2,5),quantile(2,15));
    }
}
