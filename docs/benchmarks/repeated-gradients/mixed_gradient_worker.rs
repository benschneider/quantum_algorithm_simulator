//! Run the same serialized reverse-plan fixture on the pinned baseline or current library.
use nalgebra::DMatrix;
use num_complex::Complex64 as C;
use quantsim_core::core::paired_site::{LocalPauliTerm, MpsReverseGate, MpsReversePlan, Pauli};
use std::{env, fs, time::Instant};

fn pauli(s: &str) -> Pauli {
    match s {
        "X" => Pauli::X,
        "Y" => Pauli::Y,
        "Z" => Pauli::Z,
        _ => panic!("unknown Pauli"),
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    let text = fs::read_to_string(&args[2]).unwrap();
    let mut lines = text.lines();
    let header = lines.next().unwrap().split_whitespace().collect::<Vec<_>>();
    let n = header[0].parse::<usize>().unwrap();
    let constant = header[1].parse::<f64>().unwrap();
    let wires: Vec<usize> = lines
        .next()
        .unwrap()
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(wires.len(), n);
    let layout: Vec<_> = wires.chunks_exact(2).map(|w| [w[0], w[1]]).collect();
    let mut gates = Vec::new();
    let mut terms = Vec::new();
    let mut weights = Vec::new();
    for line in lines {
        let fields: Vec<_> = line.split_whitespace().collect();
        let q = |i: usize| fields[i].parse::<usize>().unwrap();
        let f = |i: usize| fields[i].parse::<f64>().unwrap();
        if fields[0] == "term" {
            weights.push(f(1));
            terms.push(match fields.len() {
                4 => LocalPauliTerm::One(q(2), pauli(fields[3])),
                6 => LocalPauliTerm::Two(q(2), pauli(fields[3]), q(4), pauli(fields[5])),
                _ => panic!("invalid term"),
            });
            continue;
        }
        gates.push(match fields[0] {
            "ry" => MpsReverseGate::Ry(q(1)),
            "h" => {
                let h = C::from(std::f64::consts::FRAC_1_SQRT_2);
                MpsReverseGate::One(q(1), DMatrix::from_row_slice(2, 2, &[h, h, h, -h]))
            }
            "s" | "phase" => {
                let mut u = DMatrix::identity(2, 2);
                u[(1, 1)] = if fields[0] == "s" {
                    C::I
                } else {
                    C::from_polar(1., f(2))
                };
                MpsReverseGate::One(q(1), u)
            }
            "cz" => MpsReverseGate::Cz(q(1), q(2)),
            "cx" => {
                let mut u = DMatrix::identity(4, 4);
                u.swap_rows(2, 3);
                MpsReverseGate::Two(q(1), q(2), u)
            }
            _ => panic!("unknown gate"),
        });
    }
    let points: Vec<Vec<f64>> = fs::read_to_string(&args[3])
        .unwrap()
        .lines()
        .map(|l| l.split_whitespace().map(|v| v.parse().unwrap()).collect())
        .collect();
    if let Some(groups) = args.get(4) {
        let count = groups.parse::<usize>().unwrap();
        assert!(count > 0 && count <= terms.len());
        let plans: Vec<_> = (0..count)
            .map(|i| {
                let batch: Vec<_> = terms.iter().copied().skip(i).step_by(count).collect();
                let coeffs: Vec<_> = weights.iter().copied().skip(i).step_by(count).collect();
                let offset = if i == 0 { constant } else { 0.0 };
                MpsReversePlan::new(&layout, &gates, &batch, &coeffs, offset).unwrap()
            })
            .collect();
        #[cfg(current)]
        if args[1] == "method" {
            for plan in plans {
                println!("{}", plan.evaluation_method(&points[0]).unwrap());
            }
            return;
        }
        assert_eq!(args[1], "reused");
        let evaluate = |p: &[f64]| {
            let (mut energy, mut gradient) = plans[0].evaluate(p).unwrap();
            for plan in &plans[1..] {
                let (term, partial) = plan.evaluate(p).unwrap();
                energy += term;
                for (sum, part) in gradient.iter_mut().zip(partial) {
                    *sum += part;
                }
            }
            (energy, gradient)
        };
        std::hint::black_box(evaluate(&points[0]));
        let start = Instant::now();
        let rows = points.iter().map(|p| evaluate(p)).collect();
        print_rows(start, rows);
        return;
    }
    let start = Instant::now();
    let plan = MpsReversePlan::new(&layout, &gates, &terms, &weights, constant).unwrap();
    // Route inspection runs in a separate, untimed process.
    #[cfg(current)]
    if args[1] == "method" {
        for p in &points {
            println!("{}", plan.evaluation_method(p).unwrap());
        }
        return;
    }
    let start = match args[1].as_str() {
        "first" => start,
        "reused" => {
            std::hint::black_box(plan.evaluate(&points[0]).unwrap());
            Instant::now()
        }
        _ => panic!("unknown mode"),
    };
    let rows: Vec<_> = points.iter().map(|p| plan.evaluate(p).unwrap()).collect();
    print_rows(start, rows);
}

fn print_rows(start: Instant, rows: Vec<(f64, Vec<f64>)>) {
    println!("{}", start.elapsed().as_nanos());
    for (e, g) in rows {
        print!("{e}");
        for v in g {
            print!(" {v}");
        }
        println!();
    }
}
