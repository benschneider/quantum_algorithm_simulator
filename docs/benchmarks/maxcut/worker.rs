//! Evaluate a list of rooted local circuits through the public reverse plan.
use nalgebra::DMatrix;
use num_complex::Complex64 as C;
use quantsim_core::core::paired_site::{
    LocalPauliTerm, MpsReverseGate as G, MpsReversePlan, Pauli,
};
use std::time::Instant;

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let p: Vec<f64> = args[2..].iter().map(|s| s.parse().unwrap()).collect();
    let h = C::from(std::f64::consts::FRAC_1_SQRT_2);
    let h = DMatrix::from_row_slice(2, 2, &[h, h, h, -h]);
    let mut s = DMatrix::identity(2, 2);
    s[(1, 1)] = C::I;
    let mut swap = DMatrix::<C>::identity(4, 4);
    swap.swap_rows(1, 2);
    let mut cx = DMatrix::<C>::identity(4, 4);
    cx.swap_rows(2, 3);
    let input = std::fs::read_to_string(&args[1]).unwrap();
    let start = Instant::now();
    let mut results = vec![];
    for line in input.lines() {
        let mut t = line.split_whitespace().map(|x| x.parse::<usize>().unwrap());
        let n = t.next().unwrap();
        assert!(n <= 30);
        let root = t.next().unwrap();
        // A snake along the paired-site ladder makes every consecutive pair reachable.
        let layout: Vec<_> = (0..n.div_ceil(2))
            .map(|i| {
                if i % 2 == 0 {
                    [2 * i, 2 * i + 1]
                } else {
                    [2 * i + 1, 2 * i]
                }
            })
            .collect();
        let mut gates: Vec<_> = (0..n).map(|i| G::One(i, h.clone())).collect();
        let mut slots = vec![];
        let rx = |g: &mut Vec<G>, i| {
            g.push(G::One(i, s.clone()));
            g.push(G::Ry(i));
            g.push(G::One(i, s.adjoint()));
        };
        for layer in 0..p.len() / 2 {
            let count = t.next().unwrap();
            for _ in 0..count {
                let a = t.next().unwrap();
                let b = t.next().unwrap();
                assert!(a < b && b < n);
                for j in (a + 1..b).rev() {
                    gates.push(G::Two(j, j + 1, swap.clone()));
                }
                gates.push(G::Two(a, a + 1, cx.clone()));
                gates.push(G::One(a + 1, h.clone()));
                rx(&mut gates, a + 1);
                gates.push(G::One(a + 1, h.clone()));
                slots.push((2 * layer, -1.));
                gates.push(G::Two(a, a + 1, cx.clone()));
                for j in a + 1..b {
                    gates.push(G::Two(j, j + 1, swap.clone()));
                }
            }
            let size = t.next().unwrap();
            for _ in 0..size {
                let i = t.next().unwrap();
                rx(&mut gates, i);
                slots.push((2 * layer + 1, 2.));
            }
        }
        assert!(t.next().is_none());
        let plan = MpsReversePlan::new(
            &layout,
            &gates,
            &[LocalPauliTerm::Two(root, Pauli::Z, root + 1, Pauli::Z)],
            &[-0.5],
            0.5,
        )
        .unwrap();
        let params: Vec<_> = slots.iter().map(|&(i, w)| w * p[i]).collect();
        let (e, g) = plan.evaluate(&params).unwrap();
        assert_eq!(slots.len(), g.len());
        let mut row = vec![0.; p.len() + 1];
        row[0] = e;
        for ((i, w), v) in slots.into_iter().zip(g) {
            row[1 + i] += w * v;
        }
        results.push(row);
    }
    println!("{}", start.elapsed().as_nanos());
    for r in results {
        for x in r {
            print!("{x} ");
        }
        println!();
    }
}
