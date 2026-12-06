//! Linear innovations for the covariance of features on a conditional trace.
use super::{ConditionalParitySampler, Result};

struct Step {
    // Omit the last state indicator, since all indicators sum to one.
    b: Vec<f64>, // conditional feature mean coefficients
    g: Vec<f64>, // regression of predecessor indicators on innovation
    a: Vec<f64>, // transition minus g*b^T
    inv: f64,    // reciprocal innovation variance
}

/// Implicit inverse of a conditional factor covariance. Owns the
/// coefficients, independent of the sampler lifetime. Order is the
/// same as factor_covariance. Finite pivots do not certify conditioning.
pub struct FactorPrecision {
    steps: Vec<Step>,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

// A S A^T, with A of shape m by n.
fn sandwich(a: &[f64], s: &[f64], m: usize, n: usize) -> Vec<f64> {
    let mut tmp = vec![0.; m * n];
    for i in 0..m {
        for k in 0..n {
            for j in 0..n {
                tmp[i * n + j] += a[i * n + k] * s[k * n + j];
            }
        }
    }
    let mut out = vec![0.; m * m];
    for i in 0..m {
        for j in 0..=i {
            let v = dot(&tmp[i * n..(i + 1) * n], &a[j * n..(j + 1) * n]);
            out[i * m + j] = v;
            out[j * m + i] = v;
        }
    }
    out
}

impl ConditionalParitySampler<'_> {
    /// Factor the inverse covariance for the same bounded features as
    /// factor_covariance. Requires positive independent innovation
    /// variances above the supplied absolute min_pivot (finite, positive).
    /// Rejects insufficient pivots without regularization. max_width
    /// bounds states per layer, including noise. For n features, width
    /// w and E trace edges, work O(bins + E + n*w³), extra storage
    /// O(bins + w + n*w²). Intended for narrow traces. Uses binary64,
    /// unpivoted elimination, and the sampler's rounded conditional law.
    pub fn factor_precision(
        &self,
        features: &[Vec<f64>],
        max_width: usize,
        min_pivot: f64,
    ) -> Result<FactorPrecision> {
        self.precision_impl(features, None, max_width, min_pivot)
    }

    /// Factor covariance + diag(shift). The explicit shift must have
    /// one finite nonnegative value per feature. To solve a principal
    /// subsystem, replace each excluded feature by a constant and set
    /// its shift to one, leaving the desired features unshifted.
    /// This changes the linear system only. The event law is unchanged.
    pub fn factor_shifted_precision(
        &self,
        features: &[Vec<f64>],
        shift: &[f64],
        max_width: usize,
        min_pivot: f64,
    ) -> Result<FactorPrecision> {
        if shift.len() != features.len() || shift.iter().any(|x| !x.is_finite() || *x < 0.) {
            return Err("invalid precision shift");
        }
        self.precision_impl(features, Some(shift), max_width, min_pivot)
    }
    fn precision_impl(
        &self,
        features: &[Vec<f64>],
        shift: Option<&[f64]>,
        max_width: usize,
        min_pivot: f64,
    ) -> Result<FactorPrecision> {
        let w = self.report.peak_states;
        if w > max_width || w.checked_mul(w).is_none() {
            return Err("precision width budget exhausted");
        }
        if !min_pivot.is_finite() || min_pivot <= 0. {
            return Err("invalid precision pivot threshold");
        }
        let f = self.center(features)?;
        let mut mass = vec![1.];
        let mut s = Vec::new();
        let mut steps = Vec::with_capacity(f.len());
        for (i, layer) in self.trace.iter().enumerate().rev() {
            let n = layer.len() - 1;
            let m = if i == 0 {
                0
            } else {
                self.trace[i - 1].len() - 1
            };
            let mut prior = vec![0.; m + 1];
            let feature = f.get(i);
            let mut b = vec![0.; n + 1];
            let mut a = vec![0.; if feature.is_some() { m * n } else { 0 }];
            let mut g = vec![0.; m];
            let mut last = vec![0.; m];
            let mut d = 0.;
            for (j, edges) in layer.iter().enumerate() {
                let mut lo = 0.;
                for e in edges {
                    let p = e.weight - lo;
                    lo = e.weight;
                    let q = p * mass[j];
                    prior[e.from] += q;
                    if let Some(row) = feature {
                        let y = row[e.choice];
                        b[j] += p * y;
                        d += q * y * y;
                        if e.from < m {
                            g[e.from] += q * y;
                            if j < n {
                                a[e.from * n + j] += p;
                            } else {
                                last[e.from] += p;
                            }
                        }
                    }
                }
            }
            mass = prior;
            if feature.is_none() {
                continue;
            }
            let base = b.pop().unwrap();
            for v in &mut b {
                *v -= base;
            }
            for j in 0..m {
                for v in &mut a[j * n..(j + 1) * n] {
                    *v -= last[j];
                }
            }
            if steps.is_empty() {
                s = vec![0.; n * n];
            }
            // S is covariance of the state predictor from later features.
            let sb: Vec<_> = (0..n).map(|j| dot(&s[j * n..(j + 1) * n], &b)).collect();
            d -= dot(&b, &sb);
            if let Some(shift) = shift {
                d += shift[i];
            }
            if !d.is_finite() || d <= min_pivot || !d.recip().is_finite() {
                return Err("insufficient precision pivot");
            }
            for j in 0..m {
                g[j] = (g[j] - dot(&a[j * n..(j + 1) * n], &sb)) / d;
            }
            s = sandwich(&a, &s, m, n);
            for j in 0..m {
                for k in 0..m {
                    s[j * m + k] += g[j] * g[k] * d;
                }
                for k in 0..n {
                    a[j * n + k] -= g[j] * b[k];
                }
            }
            steps.push(Step {
                a,
                b,
                g,
                inv: d.recip(),
            });
        }
        steps.reverse();
        Ok(FactorPrecision { steps })
    }
}

fn finite(v: Vec<f64>) -> Result<Vec<f64>> {
    if v.iter().all(|x| x.is_finite()) {
        Ok(v)
    } else {
        Err("nonfinite precision result")
    }
}
impl FactorPrecision {
    /// Number of stored binary64 coefficients, excluding vector headers.
    pub fn coefficients(&self) -> usize {
        self.steps
            .iter()
            .map(|s| s.a.len() + s.b.len() + s.g.len() + 1)
            .sum()
    }

    /// Inverse covariance diagonal in O(n*w³) work, O(n+w²) scratch.
    pub fn diagonal(&self) -> Result<Vec<f64>> {
        let mut p = vec![];
        let mut diag = Vec::with_capacity(self.steps.len());
        for step in &self.steps {
            let Step { a, b, g, inv } = step;
            let (m, n) = (g.len(), b.len());
            let mut v = *inv;
            let mut t = vec![0.; m * n];
            for j in 0..m {
                v += g[j] * dot(&p[j * m..(j + 1) * m], g);
                for k in 0..n {
                    t[k * m + j] = a[j * n + k];
                }
            }
            if v <= 0. {
                return Err("nonpositive precision diagonal");
            }
            diag.push(v);
            p = sandwich(&t, &p, n, m);
            for j in 0..n {
                for k in 0..n {
                    p[j * n + k] += b[j] * b[k] * inv;
                }
            }
        }
        finite(diag)
    }

    /// Solve covariance * x = rhs using the stored innovations and
    /// their transpose. O(n*w²) work, O(n+w) scratch.
    pub fn solve(&self, rhs: &[f64]) -> Result<Vec<f64>> {
        if rhs.len() != self.steps.len() || !rhs.iter().all(|x| x.is_finite()) {
            return Err("invalid precision rhs");
        }
        let mut z = vec![0.; rhs.len()];
        let width = self.steps.iter().map(|s| s.b.len()).max().unwrap_or(0);
        let mut h = vec![0.; width];
        let mut tmp = h.clone();
        for (i, step) in self.steps.iter().enumerate().rev() {
            let Step { a, b, g, inv } = step;
            let n = b.len();
            z[i] = (rhs[i] - dot(b, &h)) * inv;
            for j in 0..g.len() {
                tmp[j] = dot(&a[j * n..(j + 1) * n], &h) + g[j] * rhs[i];
            }
            std::mem::swap(&mut tmp, &mut h);
        }
        h.fill(0.);
        for (i, step) in self.steps.iter().enumerate() {
            let Step { a, b, g, .. } = step;
            let n = b.len();
            for k in 0..n {
                tmp[k] = -b[k] * z[i];
                for j in 0..g.len() {
                    tmp[k] += a[j * n + k] * h[j];
                }
            }
            z[i] += dot(g, &h);
            std::mem::swap(&mut tmp, &mut h);
        }
        finite(z)
    }
}

impl FactorPrecision {
    /// Multiply by the original covariance (including any explicit
    /// diagonal shift). Applies the inverse innovations transform and
    /// its transpose in O(n*w²) work and O(n+w) scratch.
    pub fn covariance_product(&self, rhs: &[f64]) -> Result<Vec<f64>> {
        if rhs.len() != self.steps.len() || !rhs.iter().all(|x| x.is_finite()) {
            return Err("invalid covariance rhs");
        }
        let width = self.steps.iter().map(|s| s.b.len()).max().unwrap_or(0);
        let mut h = vec![0.; width];
        let mut tmp = h.clone();
        let mut z = vec![0.; rhs.len()];
        // B^{-T} followed by D.
        for (i, s) in self.steps.iter().enumerate() {
            let n = s.b.len();
            let v = rhs[i] + dot(&s.g, &h);
            z[i] = v / s.inv;
            for (k, out) in tmp[..n].iter_mut().enumerate() {
                *out = s.b[k] * v;
                for (j, x) in h[..s.g.len()].iter().enumerate() {
                    *out += s.a[j * n + k] * x;
                }
            }
            std::mem::swap(&mut h, &mut tmp);
        }
        // B^{-1}.
        h.fill(0.);
        for (i, s) in self.steps.iter().enumerate().rev() {
            let n = s.b.len();
            z[i] += dot(&s.b, &h);
            for (j, out) in tmp[..s.g.len()].iter_mut().enumerate() {
                *out = dot(&s.a[j * n..(j + 1) * n], &h) + s.g[j] * z[i];
            }
            std::mem::swap(&mut h, &mut tmp);
        }
        finite(z)
    }
}
