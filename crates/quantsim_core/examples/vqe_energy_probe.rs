//! Single-threaded energy readout on a prepared MPS. Run without arguments for CSV.
//! Pass `optimize` to time full optimization runs with a shared variational angle.
//! Pass `adjoint` to compare reverse-mode and parameter-shift optimization.
//! Pass `windows` to compare serial and batched local circuits with full-chain adjoints.
//! Use `auto` for the energy and gradient, or `auto-state` to retain the final MPS as well.
//! Use `check-window-shifts` to verify every accepted angle against full-MPS parameter shifts.
//! Use `shot-batches` to compare sampled Ising energies with exact contractions.
//! H = -0.7 sum_i X_i - sum_i Z_i Z_(i+1), with open boundaries.
use nalgebra::DMatrix;
use num_complex::Complex64 as C;
use std::{hint::black_box, time::Instant};

use quantsim_core::core::paired_site::{ColumnMps, LocalExpectationPlan, LocalPauliTerm, Pauli};

#[path = "vqe_energy_probe/adjoint.rs"]
mod adjoint;
#[path = "vqe_energy_probe/optimize.rs"]
mod optimize;
#[path = "vqe_energy_probe/plan.rs"]
mod plan;
#[path = "vqe_energy_probe/shot_batches.rs"]
mod shot_batches;
#[path = "vqe_energy_probe/windows.rs"]
mod windows;

type Matrix = DMatrix<C>;
const LAYERS: usize = 3;
const X_COEFFICIENT: f64 = -0.7;
fn bit(q: usize) -> usize {
    (q % 2) ^ (q / 2 % 2)
}

#[derive(Clone, Copy, Default)]
struct Local {
    flip: usize,
    phase: usize,
}

#[derive(Clone, Copy)]
struct Term {
    site: usize,
    first: Local,
    second: Option<Local>,
    coefficient: f64,
}

fn hamiltonian(n: usize) -> Vec<Term> {
    let mut terms = Vec::new();
    for q in 0..n {
        let mask = 1 << bit(q);
        terms.push(Term {
            site: q / 2,
            first: Local {
                flip: mask,
                phase: 0,
            },
            second: None,
            coefficient: X_COEFFICIENT,
        });
        if q + 1 < n {
            let cross = q % 2 == 1;
            terms.push(Term {
                site: q / 2,
                first: Local {
                    flip: 0,
                    phase: if cross { mask } else { 3 },
                },
                second: cross.then_some(Local {
                    flip: 0,
                    phase: 1 << bit(q + 1),
                }),
                coefficient: -1.,
            });
        }
    }
    terms
}

fn transfer(site: &Matrix, left: &Matrix, op: Local) -> Matrix {
    let rows = site.nrows() / 4;
    let mut next = Matrix::zeros(site.ncols(), site.ncols());
    for p in 0..4 {
        let ket = site.rows(p * rows, rows);
        let bra = site.rows((p ^ op.flip) * rows, rows);
        let value = bra.adjoint() * (left * ket);
        if (p & op.phase).count_ones() % 2 == 0 {
            next += value;
        } else {
            next -= value;
        }
    }
    next
}

fn independent(sites: &[Matrix], terms: &[Term]) -> Vec<f64> {
    terms
        .iter()
        .map(|t| {
            let mut left = Matrix::identity(1, 1);
            for (i, site) in sites.iter().enumerate() {
                let op = if i == t.site {
                    t.first
                } else if i == t.site + 1 {
                    t.second.unwrap_or_default()
                } else {
                    Local::default()
                };
                left = transfer(site, &left, op);
            }
            left[(0, 0)].re
        })
        .collect()
}

// Three layers of nonuniform Rz(phi) Ry(theta) and nearest-neighbor CZ gates.
fn rotation_factors(q: usize, layer: usize, theta: f64) -> (f64, f64, C) {
    let (s, c) = ((theta + 0.09 * q as f64 + 0.17 * layer as f64) * 0.5).sin_cos();
    let phase = C::from_polar(1., 0.27 + 0.07 * q as f64 + 0.11 * layer as f64);
    (s, c, phase)
}

fn rotation(q: usize, layer: usize, theta: f64) -> Matrix {
    let (s, c, phase) = rotation_factors(q, layer, theta);
    Matrix::from_row_slice(2, 2, &[c.into(), (-s).into(), phase * s, phase * c])
}

fn prepare(n: usize, theta: f64) -> ColumnMps {
    prepare_shifted(n, theta, None)
}

fn prepare_shifted(n: usize, theta: f64, shift: Option<(usize, f64)>) -> ColumnMps {
    let mut state = ColumnMps::new(n / 2);
    let mut cz = Matrix::identity(4, 4);
    cz[(3, 3)] = -C::ONE;
    for layer in 0..LAYERS {
        for q in 0..n {
            let offset = shift
                .filter(|(gate, _)| *gate == layer * n + q)
                .map_or(0., |(_, x)| x);
            state.apply_one(q / 2, bit(q), &rotation(q, layer, theta + offset));
        }
        for q in 0..n - 1 {
            if q % 2 == 0 {
                state.apply_rung(q / 2, &cz);
            } else {
                state.apply_leg(q / 2, bit(q), &cz).unwrap();
            }
        }
    }
    state
}

fn dense_terms(n: usize, theta: f64) -> Vec<f64> {
    let mut a = vec![C::ZERO; 1 << n];
    a[0] = C::ONE;
    for layer in 0..LAYERS {
        for q in 0..n {
            let h = 1 << q;
            let u = rotation(q, layer, theta);
            for block in a.chunks_exact_mut(2 * h) {
                for k in 0..h {
                    let (x, y) = (block[k], block[k + h]);
                    block[k] = u[(0, 0)] * x + u[(0, 1)] * y;
                    block[k + h] = u[(1, 0)] * x + u[(1, 1)] * y;
                }
            }
        }
        for (bits, v) in a.iter_mut().enumerate() {
            if (bits & (bits >> 1)).count_ones() % 2 != 0 {
                *v = -*v;
            }
        }
    }
    let mut out = Vec::new();
    for q in 0..n {
        out.push(
            a.iter()
                .enumerate()
                .map(|(k, v)| (v.conj() * a[k ^ (1 << q)]).re)
                .sum(),
        );
        if q + 1 < n {
            out.push(
                a.iter()
                    .enumerate()
                    .map(|(k, v)| {
                        if ((k ^ (k >> 1)) >> q) & 1 == 0 {
                            v.norm_sqr()
                        } else {
                            -v.norm_sqr()
                        }
                    })
                    .sum(),
            );
        }
    }
    out
}

fn max_error(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            assert!(x.is_finite() && y.is_finite());
            (x - y).abs()
        })
        .fold(0., f64::max)
}

fn energy(terms: &[Term], values: &[f64]) -> f64 {
    assert_eq!(terms.len(), values.len());
    terms
        .iter()
        .zip(values)
        .map(|(t, v)| t.coefficient * v)
        .sum()
}

fn layout_and_terms(n: usize) -> (Vec<[usize; 2]>, Vec<LocalPauliTerm>) {
    let mut layout = vec![[0; 2]; n / 2];
    let mut observables = Vec::new();
    for q in 0..n {
        layout[q / 2][bit(q)] = q;
        observables.push(LocalPauliTerm::One(q, Pauli::X));
        if q + 1 < n {
            observables.push(LocalPauliTerm::Two(q, Pauli::Z, q + 1, Pauli::Z));
        }
    }
    (layout, observables)
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("optimize") => return optimize::run(false),
        Some("shot-batches") => return shot_batches::run(),
        Some("auto") => return optimize::run_auto(plan::Outputs::EnergyGradient),
        Some("auto-state") => return optimize::run_auto(plan::Outputs::EnergyGradientAndState),
        Some("check-window-shifts") => return optimize::check_window_shifts(),
        Some("windows") => return optimize::run_windows(),
        Some("adjoint") => return optimize::run(true),
        _ => {}
    }
    println!("wires,theta,terms,bond,trial,method,plan_build_ns,preparation_ns,energy_ns,energy,max_term_error,energy_error,dense_max_term_error,dense_energy_error");
    for n in [8, 64] {
        let all = hamiltonian(n);
        let (layout, observables) = layout_and_terms(n);
        // Index n in the interleaved term list is X_(n/2).
        let batches = [n..n + 1, 0..all.len()].map(|range| {
            let start = Instant::now();
            let plan = LocalExpectationPlan::new(&layout, &observables[range.clone()]).unwrap();
            (range, plan, start.elapsed().as_nanos())
        });
        for theta in [0.37, 0.91, 1.40] {
            let dense = (n == 8).then(|| dense_terms(n, theta));
            let start = Instant::now();
            let state = prepare(n, theta);
            let preparation = start.elapsed().as_nanos();
            let bond = state.bonds().into_iter().max().unwrap();
            for (range, plan, build_ns) in &batches {
                let terms = &all[range.clone()];
                let baseline = independent(state.tensors(), terms);
                let expected_energy = energy(terms, &baseline);
                for trial in 0..5 {
                    let order = if trial % 2 == 0 {
                        ["per-term", "planned"]
                    } else {
                        ["planned", "per-term"]
                    };
                    for method in order {
                        let tick = Instant::now();
                        let terms_out = if method == "planned" {
                            plan.evaluate(&state).unwrap()
                        } else {
                            independent(state.tensors(), terms)
                        };
                        let total = black_box(energy(terms, &terms_out));
                        let ns = tick.elapsed().as_nanos();
                        let error = max_error(&baseline, &terms_out);
                        let energy_error = (expected_energy - total).abs();
                        assert!(error < 1e-10 && energy_error < 1e-10);
                        let (dense_error, dense_energy_error) = dense
                            .as_ref()
                            .map(|ref_terms| {
                                let values = &ref_terms[range.clone()];
                                let err = max_error(values, &terms_out);
                                let energy_err = (energy(terms, values) - total).abs();
                                assert!(err < 1e-10 && energy_err < 1e-10);
                                (err.to_string(), energy_err.to_string())
                            })
                            .unwrap_or_default();
                        // Construction and preparation are each measured once at their
                        // loop level. The CSV repeats them for joining with individual trials.
                        let plan_build = if method == "planned" { *build_ns } else { 0 };
                        println!("{n},{theta},{},{bond},{trial},{method},{plan_build},{preparation},{ns},{total:.16},{error},{energy_error},{dense_error},{dense_energy_error}",terms.len());
                    }
                }
            }
        }
    }
}
