//! Reverse unitary evolution for the tied rotation/CZ ansatz.
use super::*;

/// Apply the open Ising Hamiltonian as a three-channel matrix product operator.
/// Channels carry an unfinished identity string, one pending inter-site ZZ,
/// or a completed term. Only the completed channel reaches the right boundary.
fn hamiltonian_state(state: &ColumnMps) -> ColumnMps {
    let sites = state.tensors();
    let mut tensors = Vec::with_capacity(sites.len());
    for (i, a) in sites.iter().enumerate() {
        let left = a.nrows() / 4;
        let right = a.ncols();
        let incoming = if i == 0 { 0..1 } else { 0..3 };
        let outgoing = if i + 1 == sites.len() { 2..3 } else { 0..3 };
        let rows = left * incoming.len();
        let mut b = Matrix::zeros(4 * rows, right * outgoing.len());
        for (lchan, from) in incoming.enumerate() {
            for (rchan, to) in outgoing.clone().enumerate() {
                for p in 0..4usize {
                    let z = |wire| {
                        if p & (1usize << bit(wire)) == 0usize {
                            1.
                        } else {
                            -1.
                        }
                    };
                    let mut add = |out: usize, scale: f64| {
                        let mut dest =
                            b.view_mut((rows * out + left * lchan, right * rchan), (left, right));
                        for (dst, &src) in dest.iter_mut().zip(a.rows(p * left, left).iter()) {
                            *dst += src * scale;
                        }
                    };
                    match (from, to) {
                        (0, 0) | (2, 2) => add(p, 1.),
                        (0, 1) => add(p, -z(2 * i + 1)),
                        (1, 2) => add(p, z(2 * i)),
                        (0, 2) => {
                            add(p, -z(2 * i) * z(2 * i + 1));
                            add(p ^ 1, X_COEFFICIENT);
                            add(p ^ 2, X_COEFFICIENT);
                        }
                        _ => {}
                    }
                }
            }
        }
        tensors.push(b);
    }
    ColumnMps::from_tensors(tensors).unwrap()
}

/// Mixed transfer with one derivative insertion, summed across all wires.
/// In the input frame of the rotation layer R† ∂R = -iY/2 on each wire.
fn layer_gradient(primal: &ColumnMps, adjoint: &ColumnMps) -> f64 {
    let mut overlap = Matrix::identity(1, 1);
    let mut tangent = Matrix::zeros(1, 1);
    for (a, b) in primal.tensors().iter().zip(adjoint.tensors()) {
        let left = a.nrows() / 4;
        let dual_left = b.nrows() / 4;
        let mut next = Matrix::zeros(b.ncols(), a.ncols());
        let mut derivative = Matrix::zeros(b.ncols(), a.ncols());
        // Each physical slice has the same bond dimensions at this site.
        let mut bra = Matrix::zeros(b.ncols(), dual_left);
        let mut inserted = Matrix::zeros(left, a.ncols());
        let mut product = Matrix::zeros(dual_left, a.ncols());
        let mut differentiated = Matrix::zeros(dual_left, a.ncols());
        let mut contribution = Matrix::zeros(b.ncols(), a.ncols());
        for p in 0..4 {
            let ket = a.rows(p * left, left);
            b.rows(p * dual_left, dual_left).adjoint_to(&mut bra);
            // -iY maps |0> to |1> and |1> to -|0>. The two factors
            // 1/2 and 2 from the generator and the real energy cancel.
            let sign = |mask| if p & mask != 0usize { C::ONE } else { -C::ONE };
            inserted.zip_zip_apply(
                &a.rows((p ^ 1) * left, left),
                &a.rows((p ^ 2) * left, left),
                |out, first, second| *out = first * sign(1) + second * sign(2),
            );
            overlap.mul_to(&ket, &mut product);
            // Finish each matrix product before adding it, preserving the sum order.
            bra.mul_to(&product, &mut contribution);
            next += &contribution;
            tangent.mul_to(&ket, &mut differentiated);
            overlap.mul_to(&inserted, &mut product);
            differentiated += &product;
            bra.mul_to(&differentiated, &mut contribution);
            derivative += &contribution;
        }
        overlap = next;
        tangent = derivative;
    }
    tangent[(0, 0)].re
}

pub(super) fn gradient(state: ColumnMps, n: usize, theta: f64) -> f64 {
    reverse_gradient(state, n, theta, false)
}

pub(super) fn gradient_fast(state: ColumnMps, n: usize, theta: f64) -> f64 {
    reverse_gradient(state, n, theta, true)
}

fn reverse_gradient(mut state: ColumnMps, n: usize, theta: f64, factored_cz: bool) -> f64 {
    let mut dual = hamiltonian_state(&state);
    let mut cz = Matrix::identity(4, 4);
    cz[(3, 3)] = -C::ONE;
    let mut sum = 0.;
    for layer in (0..LAYERS).rev() {
        for q in (0..n - 1).rev() {
            for s in [&mut state, &mut dual] {
                if q % 2 == 0 {
                    s.apply_rung(q / 2, &cz);
                } else if factored_cz {
                    s.apply_leg_cz_left(q / 2, bit(q)).unwrap();
                } else {
                    s.apply_leg(q / 2, bit(q), &cz).unwrap();
                }
            }
        }
        for q in 0..n {
            let inverse = rotation(q, layer, theta).adjoint();
            state.apply_one(q / 2, bit(q), &inverse);
            dual.apply_one(q / 2, bit(q), &inverse);
        }
        sum += layer_gradient(&state, &dual);
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hamiltonian_action_preserves_complex_scale_and_boundaries() {
        for n in [2, 4, 8] {
            let state = prepare(n, 0.71);
            let dual = hamiltonian_state(&state);
            let amplitude = |s: &ColumnMps, x: usize| {
                s.basis_amplitude((0..n / 2).map(|i| {
                    let bits = (x >> (2 * i)) & 3;
                    if bit(2 * i) == 0 {
                        bits
                    } else {
                        (bits >> 1) | ((bits & 1) << 1)
                    }
                }))
            };
            for x in 0..1usize << n {
                let mut expected = C::ZERO;
                for q in 0..n {
                    expected -= 0.7 * amplitude(&state, x ^ (1 << q));
                    if q + 1 < n {
                        let disagree = ((x ^ (x >> 1)) >> q) & 1 != 0;
                        expected += if disagree { C::ONE } else { -C::ONE } * amplitude(&state, x);
                    }
                }
                assert!((expected - amplitude(&dual, x)).norm() < 1e-12);
            }
        }
    }

    #[test]
    fn tied_adjoint_matches_dense_energy_derivative() {
        let terms = hamiltonian(8);
        for theta in [-0.4, 0.0, 1.31] {
            let h = 1e-5;
            let e = |x| energy(&terms, &dense_terms(8, x));
            let expected = (e(theta + h) - e(theta - h)) / (2. * h);
            let reference = gradient(prepare(8, theta), 8, theta);
            assert!((reference - expected).abs() < 2e-8);
            assert!((gradient_fast(prepare(8, theta), 8, theta) - reference).abs() < 1e-11);
        }
    }
}
