//! Dense normalized adjoint on the compact wire labels of each observable.
use super::super::{LocalPauliTerm, Matrix, Step};
use crate::core::paired_site::Pauli;
use num_complex::Complex64 as C;

#[derive(Debug, Clone, Copy)]
pub(super) enum Op {
    Ry {
        bit: usize,
        slot: usize,
    },
    One {
        bit: usize,
        matrix: usize,
    },
    Two {
        a: usize,
        b: usize,
        matrix: usize,
    },
    Cz {
        a: usize,
        b: usize,
    },
    Exchange {
        mask: usize,
        first: usize,
        toggle: usize,
    },
}

#[derive(Debug)]
pub(super) struct Window {
    pub(super) width: usize,
    pub(super) ops: Vec<Op>,
    pub(super) term: LocalPauliTerm,
    pub(super) weight: f64,
}

fn real_overlap(a: C, b: C) -> f64 {
    a.re * b.re + a.im * b.im
}

fn pairs(state: &mut [C], bit: usize, mut apply: impl FnMut(&mut C, &mut C)) {
    let stride = 1 << bit;
    for pair in state.chunks_exact_mut(2 * stride) {
        let (low, high) = pair.split_at_mut(stride);
        for (a, b) in low.iter_mut().zip(high) {
            apply(a, b);
        }
    }
}

// The following fixed gate, when diagonal on the rotation wire, can be
// applied in the same traversal. Both phases include any authored global phase.
fn following_diagonal(next: Option<&Op>, bit: usize, steps: &[Step]) -> Option<[C; 2]> {
    if let Some(&Op::One { bit: other, matrix }) = next {
        if bit == other {
            let m = fixed_matrix(steps, matrix, false);
            if m[(0, 1)] == C::ZERO && m[(1, 0)] == C::ZERO {
                return Some([m[(0, 0)], m[(1, 1)]]);
            }
        }
    }
    None
}

fn forward_ry(state: &mut [C], bit: usize, (s, c): (f64, f64), phases: Option<[C; 2]>) {
    if let Some([p, q]) = phases {
        pairs(state, bit, |a, b| {
            (*a, *b) = (p * (c * *a - s * *b), q * (s * *a + c * *b));
        });
    } else {
        pairs(state, bit, |a, b| {
            (*a, *b) = (c * *a - s * *b, s * *a + c * *b)
        });
    }
}

fn reverse_ry(
    ket: &mut [C],
    dual: &mut [C],
    bit: usize,
    (s, c): (f64, f64),
    phases: Option<[C; 2]>,
) -> f64 {
    let stride = 1 << bit;
    let undo = phases.map(|[p, q]| [p.conj(), q.conj()]);
    let mut grad = 0.;
    for (k, d) in ket
        .chunks_exact_mut(2 * stride)
        .zip(dual.chunks_exact_mut(2 * stride))
    {
        let (kl, kh) = k.split_at_mut(stride);
        let (dl, dh) = d.split_at_mut(stride);
        for i in 0..stride {
            let (mut a, mut b, mut x, mut y) = (kl[i], kh[i], dl[i], dh[i]);
            if let Some([p, q]) = undo {
                a *= p;
                b *= q;
                x *= p;
                y *= q;
            }
            // Twice the Ry generator sends (a,b) to (−b,a).
            grad += real_overlap(y, a) - real_overlap(x, b);
            (kl[i], kh[i]) = (c * a + s * b, c * b - s * a);
            (dl[i], dh[i]) = (c * x + s * y, c * y - s * x);
        }
    }
    grad
}

fn fixed_matrix(steps: &[Step], index: usize, inverse: bool) -> &Matrix {
    let Step::Unitary(_, forward, adjoint) = &steps[index] else {
        unreachable!("compiled matrix index refers to a fixed unitary");
    };
    if inverse {
        adjoint
    } else {
        forward
    }
}

fn apply_fixed(state: &mut [C], op: Op, steps: &[Step], inverse: bool) {
    match op {
        Op::One { bit, matrix } => {
            let m = fixed_matrix(steps, matrix, inverse);
            let a = m[(0, 0)];
            let b = m[(0, 1)];
            let c = m[(1, 0)];
            let d = m[(1, 1)];
            if b == C::ZERO && c == C::ZERO {
                pairs(state, bit, |lo, hi| {
                    *lo *= a;
                    *hi *= d;
                });
            } else {
                pairs(state, bit, |lo, hi| {
                    (*lo, *hi) = (a * *lo + b * *hi, c * *lo + d * *hi)
                });
            }
        }
        Op::Cz { a, b } => {
            let high = 1 << a.max(b);
            let low = 1 << a.min(b);
            for block in state.chunks_exact_mut(2 * high) {
                for pair in block[high..].chunks_exact_mut(2 * low) {
                    for val in &mut pair[low..] {
                        *val = -*val;
                    }
                }
            }
        }
        Op::Exchange {
            mask,
            first,
            toggle,
        } => {
            for i in 0..state.len() {
                if i & mask == first {
                    state.swap(i, i ^ toggle);
                }
            }
        }
        Op::Two { a, b, matrix } => {
            let high = 1 << a.max(b);
            let low = 1 << a.min(b);
            // Packed amplitudes are visited low-wire first. Matrix indices
            // use |first, second⟩ in authored order.
            let permutation = if a > b { [0, 1, 2, 3] } else { [0, 2, 1, 3] };
            let m = fixed_matrix(steps, matrix, inverse);
            let rows: [[C; 4]; 4] = std::array::from_fn(|i| {
                std::array::from_fn(|j| m[(permutation[i], permutation[j])])
            });
            for block in state.chunks_exact_mut(2 * high) {
                let (l, h) = block.split_at_mut(high);
                for (l, h) in l.chunks_exact_mut(2 * low).zip(h.chunks_exact_mut(2 * low)) {
                    for i in 0..low {
                        let (u, v, w, x) = (l[i], l[i + low], h[i], h[i + low]);
                        let dot = |row: &[C; 4]| row[0] * u + row[1] * v + row[2] * w + row[3] * x;
                        (l[i], l[i + low], h[i], h[i + low]) =
                            (dot(&rows[0]), dot(&rows[1]), dot(&rows[2]), dot(&rows[3]));
                    }
                }
            }
        }
        Op::Ry { .. } => unreachable!("rotation has its own derivative"),
    }
}

fn pauli_action(term: LocalPauliTerm, ket: &[C], dual: &mut [C]) {
    let mut flip = 0;
    let mut sign = 0;
    let mut phase = C::ONE;
    let mut insert = |bit: usize, p: Pauli| {
        let mask = 1 << bit;
        match p {
            Pauli::X => flip |= mask,
            Pauli::Y => {
                flip |= mask;
                sign |= mask;
                phase *= C::I;
            }
            Pauli::Z => sign |= mask,
        }
    };
    match term {
        LocalPauliTerm::One(a, p) => insert(a, p),
        LocalPauliTerm::Two(a, p, b, q) => {
            insert(a, p);
            insert(b, q);
        }
    }
    for (input, &x) in ket.iter().enumerate() {
        let val = phase * x;
        dual[input ^ flip] = if (input & sign).count_ones() % 2 == 0 {
            val
        } else {
            -val
        };
    }
}

// Independent terms can have very different weights, including nearly
// cancelling contributions to a single parameter or to the total energy.
fn accumulate(total: &mut f64, correction: &mut f64, addend: f64) {
    let result = *total + addend;
    *correction += if total.abs() >= addend.abs() {
        (*total - result) + addend
    } else {
        (addend - result) + *total
    };
    *total = result;
}

#[derive(Default)]
struct Workspace {
    ket: Vec<C>,
    dual: Vec<C>,
}

fn evaluate_window(
    window: &Window,
    steps: &[Step],
    rotations: &[(f64, f64)],
    scratch: &mut Workspace,
    mut add_derivative: impl FnMut(usize, f64),
) -> f64 {
    let Workspace { ket, dual } = scratch;
    let n = 1 << window.width;
    ket.resize(n, C::ZERO);
    ket.fill(C::ZERO);
    ket[0] = C::ONE;
    dual.resize(n, C::ZERO);
    let mut ops = window.ops.iter().peekable();
    while let Some(&op) = ops.next() {
        if let Op::Ry { bit, slot } = op {
            let phase = following_diagonal(ops.peek().copied(), bit, steps);
            if phase.is_some() {
                ops.next();
            }
            forward_ry(ket, bit, rotations[slot], phase);
        } else {
            apply_fixed(ket, op, steps, false);
        }
    }
    pauli_action(window.term, ket, dual);
    let norm = ket.iter().map(C::norm_sqr).sum::<f64>();
    let mean = ket
        .iter()
        .zip(dual.iter())
        .map(|(&k, &d)| real_overlap(k, d))
        .sum::<f64>()
        / norm;
    let scale = window.weight / norm;
    for (d, k) in dual.iter_mut().zip(ket.iter()) {
        *d = (*d - mean * k) * scale;
    }
    let mut ops = window.ops.iter().rev().peekable();
    while let Some(&op) = ops.next() {
        // Fuse an immediately following one-wire diagonal into the same
        // Ry sweep in both directions; the original slot remains intact.
        let rotation = match op {
            Op::Ry { bit, slot } => Some((bit, slot, None)),
            _ => match ops.peek() {
                Some(&&Op::Ry { bit, slot }) => {
                    following_diagonal(Some(&op), bit, steps).map(|phase| (bit, slot, Some(phase)))
                }
                _ => None,
            },
        };
        if let Some((bit, slot, phase)) = rotation {
            if phase.is_some() {
                ops.next();
            }
            let derivative = reverse_ry(ket, dual, bit, rotations[slot], phase);
            add_derivative(slot, derivative);
        } else {
            apply_fixed(ket, op, steps, true);
            apply_fixed(dual, op, steps, true);
        }
    }
    window.weight * mean
}

// Each task buffers only the derivatives present in its own windows. Replaying
// them in authored term order preserves the serial compensated sums exactly.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Default)]
struct Contributions {
    energies: Vec<f64>,
    derivatives: Vec<(usize, f64)>,
}

pub(super) fn evaluate(
    windows: &[Window],
    steps: &[Step],
    params: &[f64],
    constant: f64,
    work: usize,
) -> (f64, Vec<f64>) {
    let rotations: Vec<_> = params.iter().map(|v| (0.5 * v).sin_cos()).collect();
    let mut energy = constant;
    let mut correction = 0.;
    let mut gradient = vec![0.; params.len()];
    let mut grad_correction = vec![0.; params.len()];
    let mut add_derivative = |slot: usize, value| {
        accumulate(&mut gradient[slot], &mut grad_correction[slot], value);
    };

    #[cfg(not(target_arch = "wasm32"))]
    let workers = if windows.len() > 1 && work >= 32 * 1024 {
        rayon::current_num_threads().min(windows.len())
    } else {
        1
    };
    #[cfg(target_arch = "wasm32")]
    let workers = {
        let _ = work;
        1
    };

    if workers == 1 {
        let mut scratch = Workspace::default();
        for window in windows {
            let value =
                evaluate_window(window, steps, &rotations, &mut scratch, &mut add_derivative);
            accumulate(&mut energy, &mut correction, value);
        }
    } else {
        #[cfg(not(target_arch = "wasm32"))]
        {
            use rayon::prelude::*;

            // Keep the buffers bounded even when a plan has thousands of terms.
            let tasks = 4 * workers;
            let per_task = windows.len().div_ceil(tasks).min(32);
            let mut results: Vec<_> = (0..tasks.min(windows.len().div_ceil(per_task)))
                .map(|_| Contributions::default())
                .collect();
            for batch in windows.chunks(per_task * results.len()) {
                let used = batch.len().div_ceil(per_task);
                let results = &mut results[..used];
                results
                    .par_iter_mut()
                    .zip(batch.par_chunks(per_task))
                    .for_each_init(Workspace::default, |scratch, (out, chunk)| {
                        for window in chunk {
                            let value =
                                evaluate_window(window, steps, &rotations, scratch, |slot, g| {
                                    out.derivatives.push((slot, g));
                                });
                            out.energies.push(value);
                        }
                    });
                for out in results {
                    for value in out.energies.drain(..) {
                        accumulate(&mut energy, &mut correction, value);
                    }
                    for (slot, g) in out.derivatives.drain(..) {
                        add_derivative(slot, g);
                    }
                }
            }
        }
    }
    for (g, c) in gradient.iter_mut().zip(grad_correction) {
        *g += c;
    }
    (energy + correction, gradient)
}
