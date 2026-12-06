//! Two-point moments of local features on a conditioned trace.
use super::{ConditionalParitySampler, Edge, Result};

fn visit(layer: &[Vec<Edge>], mass: &[f64], mut f: impl FnMut(usize, usize, f64)) {
    for (edges, p) in layer.iter().zip(mass) {
        let mut lo = 0.;
        for e in edges {
            f(e.from, e.choice, p * (e.weight - lo));
            lo = e.weight;
        }
    }
}

impl ConditionalParitySampler<'_> {
    /// Covariance of one bounded scalar feature per ideal latent factor.
    /// Features are in factor_marginals order, one value in [-1,1] per
    /// bin. Scale larger features before calling and rescale the result.
    /// Integrates modeled noise and leaves RNG state unchanged. This is
    /// a covariance of the conditional law, not in general a derivative
    /// with respect to gate angles.
    ///
    /// Returns a symmetric row-major n by n matrix. max_entries bounds
    /// the output length. Additional storage is linear in input bins
    /// and peak trace width. Work is O(bins + n² + (n+1)*edges).
    /// Uses the same binary64 probabilities as factor_marginals.
    pub fn factor_covariance(&self, features: &[Vec<f64>], max_entries: usize) -> Result<Vec<f64>> {
        let n = self.source.factors.len();
        let len = n
            .checked_mul(n)
            .filter(|&k| k <= max_entries)
            .ok_or("covariance output budget exhausted")?;
        let centered = self.center(features)?;
        let mut result = vec![0.; len];
        if n == 0 {
            return Ok(result);
        }
        let width = self.report.peak_states;
        let mut mass = vec![0.; width];
        let mut prev = mass.clone();
        let mut mark = mass.clone();
        let mut scratch = mass.clone();
        mass[0] = 1.;
        let size = |i: usize| if i == 0 { 1 } else { self.trace[i - 1].len() };
        for (i, layer) in self.trace.iter().enumerate().rev() {
            let end = size(i);
            prev[..end].fill(0.);
            if i >= n {
                visit(layer, &mass, |id, _, p| prev[id] += p);
            } else {
                mark[..end].fill(0.);
                // Inject centered feature i into posterior mass.
                visit(layer, &mass, |id, k, p| {
                    prev[id] += p;
                    let x = centered[i][k];
                    mark[id] += p * x;
                    result[i * n + i] += p * x * x;
                });
                for j in (0..i).rev() {
                    // Given the separator state, prefix and suffix are
                    // independent. A single state implies zero covariance.
                    if self.trace[j].len() == 1 {
                        break;
                    }
                    scratch[..size(j)].fill(0.);
                    let mut cov = 0.;
                    visit(&self.trace[j], &mark, |id, k, v| {
                        scratch[id] += v;
                        cov += v * centered[j][k];
                    });
                    result[i * n + j] = cov;
                    result[j * n + i] = cov;
                    std::mem::swap(&mut mark, &mut scratch);
                }
            }
            std::mem::swap(&mut prev, &mut mass);
        }
        Ok(result)
    }
    pub(super) fn center(&self, features: &[Vec<f64>]) -> Result<Vec<Vec<f64>>> {
        let n = self.source.factors.len();
        if features.len() != n
            || features
                .iter()
                .zip(&self.source.factors)
                .any(|(v, (_, cdf))| {
                    v.len() != cdf.len() || v.iter().any(|x| !(-1.0..=1.0).contains(x))
                })
        {
            return Err("invalid factor features");
        }
        let mut centered = self.factor_marginals();
        for (bins, v) in centered.iter_mut().zip(features) {
            // Center relative to a reference bin so constant features give exact zeros.
            let offset: f64 = bins.iter().zip(v).map(|(p, x)| p * (x - v[0])).sum();
            for (b, x) in bins.iter_mut().zip(v) {
                *b = (x - v[0]) - offset;
            }
        }
        Ok(centered)
    }
}
