//! Exact MPS energy and gradients for the parameter-shift and reverse-pass workers.
use nalgebra::DMatrix;
use num_complex::Complex64 as C;
use quantsim_core::core::paired_site::{
    ColumnMps, LocalExpectationPlan, LocalPauliTerm, MpsReverseGate, MpsReversePlan, Pauli,
};
use std::{env, f64::consts::FRAC_PI_2, fs, time::Instant};

type Matrix = DMatrix<C>;

struct Objective {
    n: usize,
    layout: Vec<[usize; 2]>,
    terms: Vec<LocalPauliTerm>,
    constant: f64,
    weights: Vec<f64>,
    x: Matrix,
    entangler: Matrix,
    phases: Vec<C>,
}

impl Objective {
    fn new(n: usize, coeffs: &[f64]) -> Self {
        use LocalPauliTerm::{One, Two};
        use Pauli::{X, Y, Z};
        let layout: Vec<_> = (0..n / 2)
            .map(|i| {
                if i % 2 == 0 {
                    [2 * i, 2 * i + 1]
                } else {
                    [2 * i + 1, 2 * i]
                }
            })
            .collect();
        let mut gate = Matrix::identity(4, 4);
        let (terms, constant, weights) = if n == 2 {
            assert_eq!(coeffs.len(), 6);
            // Rung gate indices use |wire 0,wire 1>, with wire 1 controlling X.
            gate.swap_rows(1, 3);
            (
                vec![
                    One(0, Z),
                    One(1, Z),
                    Two(0, Z, 1, Z),
                    Two(0, X, 1, X),
                    Two(0, Y, 1, Y),
                ],
                coeffs[0],
                coeffs[1..].to_vec(),
            )
        } else {
            gate[(3, 3)] = -C::ONE;
            let mut terms = Vec::new();
            let mut weights = Vec::new();
            for q in 0..n {
                terms.push(One(q, X));
                weights.push(-0.7);
                if q + 1 < n {
                    terms.push(Two(q, Z, q + 1, Z));
                    weights.push(-1.);
                }
            }
            (terms, 0., weights)
        };
        Self {
            n,
            layout,
            terms,
            constant,
            weights,
            x: Matrix::from_row_slice(2, 2, &[C::ZERO, C::ONE, C::ONE, C::ZERO]),
            entangler: gate,
            phases: (0..3 * n)
                .map(|i| C::from_polar(1., 0.27 + 0.07 * (i % n) as f64 + 0.11 * (i / n) as f64))
                .collect(),
        }
    }

    fn reverse_plan(&self) -> MpsReversePlan {
        use MpsReverseGate::{Cz, One, Ry, Two};
        let mut gates = Vec::new();
        if self.n == 2 {
            gates.extend([
                One(0, self.x.clone()),
                Ry(1),
                Two(0, 1, self.entangler.clone()),
            ]);
        } else {
            for phases in self.phases.chunks_exact(self.n) {
                for (q, phase) in phases.iter().enumerate() {
                    gates.push(Ry(q));
                    let mut z = Matrix::identity(2, 2);
                    z[(1, 1)] = *phase;
                    gates.push(One(q, z));
                }
                gates.extend((0..self.n - 1).map(|q| Cz(q, q + 1)));
            }
        }
        MpsReversePlan::new(
            &self.layout,
            &gates,
            &self.terms,
            &self.weights,
            self.constant,
        )
        .unwrap()
    }

    fn energy(&self, plan: &LocalExpectationPlan, angles: &[f64]) -> f64 {
        let n = self.n;
        let mut state = ColumnMps::new(n / 2);
        let ry = |theta: f64, phase: C| {
            let (s, c) = (theta / 2.).sin_cos();
            Matrix::from_row_slice(2, 2, &[c.into(), (-s).into(), phase * s, phase * c])
        };
        if n == 2 {
            state.apply_one(0, 0, &self.x);
            state.apply_one(0, 1, &ry(angles[0], C::ONE));
            state.apply_rung(0, &self.entangler);
        } else {
            for (layer, row) in angles.chunks_exact(n).enumerate() {
                for (q, theta) in row.iter().enumerate() {
                    let bit = (q % 2) ^ ((q / 2) % 2);
                    state.apply_one(q / 2, bit, &ry(*theta, self.phases[layer * n + q]));
                }
                for q in 0..n - 1 {
                    if q % 2 == 0 {
                        state.apply_rung(q / 2, &self.entangler);
                    } else {
                        state
                            .apply_leg_cz_left(q / 2, (q % 2) ^ ((q / 2) % 2))
                            .unwrap();
                    }
                }
            }
        }
        self.constant
            + self
                .weights
                .iter()
                .zip(plan.evaluate(&state).unwrap())
                .map(|(w, v)| w * v)
                .sum::<f64>()
    }

    fn shifts(&self, plan: &LocalExpectationPlan, params: &mut [f64]) -> Vec<f64> {
        let mut result = vec![self.energy(plan, params)];
        for i in 0..params.len() {
            let theta = params[i];
            params[i] = theta + FRAC_PI_2;
            let plus = self.energy(plan, params);
            params[i] = theta - FRAC_PI_2;
            result.push((plus - self.energy(plan, params)) / 2.);
            params[i] = theta;
        }
        result
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let method = &args[1];
    let n: usize = args[2].parse().unwrap();
    let parse = |row: &str| {
        row.split_whitespace()
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut points: Vec<_> = fs::read_to_string(&args[3])
        .unwrap()
        .lines()
        .map(parse)
        .collect();
    assert!(points
        .iter()
        .all(|p| p.len() == if n == 2 { 1 } else { 3 * n }));
    let objective = Objective::new(n, &parse(&args[4]));
    match method.as_str() {
        "mps-shift" => {
            let plan = LocalExpectationPlan::new(&objective.layout, &objective.terms).unwrap();
            time_sweep(&mut points, |p| objective.shifts(&plan, p));
        }
        "mps-first" => {
            assert_eq!(points.len(), 1);
            let start = Instant::now();
            let plan = objective.reverse_plan();
            let (energy, mut gradient) = plan.evaluate(&points[0]).unwrap();
            gradient.insert(0, energy);
            println!("{}", start.elapsed().as_nanos());
            print_row(&gradient);
        }
        "mps-reverse" => {
            let plan = objective.reverse_plan();
            time_sweep(&mut points, |p| {
                let (energy, mut gradient) = plan.evaluate(p).unwrap();
                gradient.insert(0, energy);
                gradient
            });
        }
        _ => panic!("unknown MPS method: {method}"),
    }
}

fn time_sweep(points: &mut [Vec<f64>], mut evaluate: impl FnMut(&mut [f64]) -> Vec<f64>) {
    std::hint::black_box(evaluate(&mut points[0]));
    let start = Instant::now();
    let rows: Vec<_> = points.iter_mut().map(|p| evaluate(p)).collect();
    println!("{}", start.elapsed().as_nanos());
    for row in rows {
        print_row(&row);
    }
}

fn print_row(row: &[f64]) {
    println!(
        "{}",
        row.iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(" ")
    );
}
