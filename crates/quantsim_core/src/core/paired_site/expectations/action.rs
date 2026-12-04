//! Compile a weighted sum of local Paulis into a nearest-neighbor matrix product operator.
use super::{ColumnMps, Complex64, LocalExpectationPlan, Mask, Matrix};

#[derive(Debug)]
struct Transition {
    from: usize,
    to: usize,
    op: Mask,
    scale: Complex64,
}

#[derive(Debug, Default)]
struct Site {
    incoming: usize,
    outgoing: usize,
    transitions: Vec<Transition>,
}

impl Site {
    fn add(&mut self, from: usize, to: usize, op: Mask, scale: Complex64) {
        if let Some(t) = self
            .transitions
            .iter_mut()
            .find(|t| t.from == from && t.to == to && t.op == op)
        {
            t.scale += scale;
        } else {
            self.transitions.push(Transition {
                from,
                to,
                op,
                scale,
            });
        }
    }
}

/// Compiled action of a real-weighted sum of local Pauli terms in a fixed site layout.
#[derive(Debug)]
pub struct LocalPauliAction {
    sites: Vec<Site>,
}

impl LocalExpectationPlan {
    /// Compile H|ψ⟩ for the terms in this plan. Weights follow the original input order.
    pub fn weighted_action(&self, weights: &[f64]) -> Result<LocalPauliAction, &'static str> {
        if weights.len() != self.entries.len() {
            return Err("expected one weight per Pauli term");
        }
        if !weights.iter().all(|x| x.is_finite()) {
            return Err("expected finite Pauli weights");
        }
        let n = self.layout.len();
        let mut sites: Vec<_> = (0..n).map(|_| Site::default()).collect();
        // Across each cut, 0 carries the unstarted term, 1 a completed term,
        // and one channel per distinct second Pauli carries an unfinished pair.
        // The left and right boundaries admit only the unstarted and completed channel.
        let mut pending = vec![Vec::<Mask>::new(); n - 1];
        for (i, site) in sites.iter_mut().enumerate() {
            site.incoming = if i == 0 { 1 } else { 2 };
            site.outgoing = if i + 1 == n { 1 } else { 2 };
            if i + 1 < n {
                site.add(0, 0, Mask::default(), Complex64::ONE);
            }
            if i > 0 {
                site.add(1, usize::from(i + 1 < n), Mask::default(), Complex64::ONE);
            }
        }
        for entry in &self.entries {
            let weight = weights[entry.output];
            if weight == 0. {
                continue;
            }
            let i = entry.site;
            let to = if let Some(right) = entry.second {
                let masks = &mut pending[i];
                if let Some(index) = masks.iter().position(|mask| *mask == right) {
                    2 + index
                } else {
                    let channel = masks.len() + 2;
                    masks.push(right);
                    sites[i].outgoing += 1;
                    sites[i + 1].incoming += 1;
                    sites[i + 1].add(channel, usize::from(i + 2 < n), right, Complex64::ONE);
                    channel
                }
            } else {
                usize::from(i + 1 < n)
            };
            sites[i].add(0, to, entry.first, entry.phase * weight);
        }
        for site in &mut sites {
            site.transitions.retain(|t| t.scale != Complex64::ZERO);
            if site.transitions.iter().any(|t| !t.scale.is_finite()) {
                return Err("combined Pauli weights overflow");
            }
        }
        Ok(LocalPauliAction { sites })
    }
}

impl LocalPauliAction {
    /// Apply the observable without normalization, preserving the scale of H|ψ⟩.
    /// The state must use the site and leg order supplied to the expectation plan.
    pub fn apply(&self, state: &ColumnMps) -> Result<ColumnMps, &'static str> {
        ColumnMps::from_tensors(self.apply_to_tensors(state.tensors())?)
    }

    /// Apply the operator in any MPS gauge. The resulting tensors are unnormalized.
    pub(in crate::core::paired_site) fn apply_to_tensors(
        &self,
        tensors: &[Matrix],
    ) -> Result<Vec<Matrix>, &'static str> {
        if self.sites.len() != tensors.len() {
            return Err("state width differs from Pauli action");
        }
        let mut result = Vec::with_capacity(self.sites.len());
        for (site, ket) in self.sites.iter().zip(tensors) {
            let left = ket.nrows() / 4;
            let right = ket.ncols();
            let rows = left * site.incoming;
            let mut tensor = Matrix::zeros(4 * rows, right * site.outgoing);
            for t in &site.transitions {
                for p in 0..4 {
                    let out = (p ^ t.op.flip) * rows + t.from * left;
                    let factor = if (p & t.op.sign).count_ones() % 2 == 0 {
                        t.scale
                    } else {
                        -t.scale
                    };
                    let mut dst = tensor.view_mut((out, t.to * right), (left, right));
                    for (x, y) in dst.iter_mut().zip(ket.rows(p * left, left).iter()) {
                        *x += factor * y;
                    }
                }
            }
            result.push(tensor);
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::paired_site::{LocalPauliTerm, Pauli};

    #[test]
    fn action_matches_every_dense_component_in_a_permuted_layout() {
        use LocalPauliTerm::{One, Two};
        use Pauli::{X, Y, Z};
        let layout = [[3, 0], [5, 1], [2, 4]];
        let bonds = [1, 2, 3, 1];
        let tensors = (0..3)
            .map(|i| {
                Matrix::from_fn(4 * bonds[i], bonds[i + 1], |row, col| {
                    let x = (1 + i * 13 + row * 5 + col * 17) as f64;
                    Complex64::new(x.cos(), (x * 0.13).sin()) / 3.
                })
            })
            .collect();
        let state = ColumnMps::from_tensors(tensors).unwrap();
        let terms = [
            One(2, Y),
            Two(0, Y, 3, Y),
            Two(1, X, 0, Y),
            Two(3, X, 1, X),
            Two(1, X, 3, X),
            Two(2, Y, 5, Y),
            Two(5, X, 2, Z),
            One(0, Z),
            One(4, X),
        ];
        let weights = [0.8, -1.4, 0.36, 2., -0.2, 0.4, 0.7, -0.9, 0.];
        let action = LocalExpectationPlan::new(&layout, &terms)
            .unwrap()
            .weighted_action(&weights)
            .unwrap();
        let result = action.apply(&state).unwrap();
        let amplitude = |s: &ColumnMps, x: usize| {
            s.basis_amplitude(
                layout
                    .iter()
                    .map(|[a, b]| ((x >> a) & 1) + 2 * ((x >> b) & 1)),
            )
        };
        let mut dense = [Complex64::ZERO; 64];
        for source in 0..64 {
            for (&term, &weight) in terms.iter().zip(&weights) {
                let mut dest = source;
                let mut value = amplitude(&state, source) * weight;
                let mut apply = |q: usize, p| {
                    let one = source & (1 << q) != 0;
                    match p {
                        X => dest ^= 1 << q,
                        Y => {
                            dest ^= 1 << q;
                            value *= if one { -Complex64::I } else { Complex64::I };
                        }
                        Z if one => value = -value,
                        Z => {}
                    }
                };
                match term {
                    One(q, p) => apply(q, p),
                    Two(q, p, r, s) => {
                        apply(q, p);
                        apply(r, s);
                    }
                }
                dense[dest] += value;
            }
        }
        for (i, expected) in dense.into_iter().enumerate() {
            assert!((amplitude(&result, i) - expected).norm() < 1e-13);
        }
    }

    #[test]
    fn zero_cancelled_and_invalid_weights() {
        use LocalPauliTerm::Two;
        use Pauli::{X, Y};
        let plan =
            LocalExpectationPlan::new(&[[0, 1], [2, 3]], &[Two(0, X, 2, Y), Two(2, Y, 0, X)])
                .unwrap();
        for weights in [[1., -1.], [0., 0.]] {
            let action = plan.weighted_action(&weights).unwrap();
            let result = action.apply(&ColumnMps::new(2)).unwrap();
            for i in 0..16 {
                assert_eq!(
                    result.basis_amplitude([i % 4, i / 4].into_iter()),
                    Complex64::ZERO
                );
            }
            assert!(action.apply(&ColumnMps::new(1)).is_err());
        }
        assert!(plan.weighted_action(&[]).is_err());
        assert!(plan.weighted_action(&[0., f64::NAN]).is_err());
    }
}
