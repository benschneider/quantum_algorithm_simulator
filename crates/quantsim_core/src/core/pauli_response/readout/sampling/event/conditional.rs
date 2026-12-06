//! Backward sampling through a retained event trellis.
mod covariance;
mod precision;
use super::{Basis, ParityEvent, ParitySampler, Result};
pub use precision::FactorPrecision;
use rand::{rngs::StdRng, Rng, SeedableRng};

pub(super) struct Edge {
    pub from: usize,
    pub choice: usize,
    pub weight: f64,
}
pub(super) type Trace = Vec<Vec<Vec<Edge>>>;

/// Reusable stream of full packed measurements conditioned on an
/// output pattern. Uses a separate seed and no rejection sampling.
/// Borrows the original factor masks. Source probabilities, conditional
/// weights and random draws have finite precision.
pub struct ConditionalParitySampler<'a> {
    source: &'a ParitySampler,
    report: ParityEvent,
    trace: Trace,
    rng: StdRng,
}

impl ParitySampler {
    /// Compile a stream conditioned on (shot & mask) == value.
    /// Ok(None) indicates zero event mass. The event limits apply,
    /// charging all layers including factors outside the mask. At
    /// most max_work edges are stored, plus node and layer headers.
    /// Call before preparing any lookup. This leaves the source
    /// sampler's random stream untouched.
    pub fn conditioned(
        &self,
        mask: &[u64],
        value: &[u64],
        max_states: usize,
        max_work: usize,
        seed: u64,
    ) -> Result<Option<ConditionalParitySampler<'_>>> {
        let mut trace = vec![];
        let report = self.contract(mask, value, max_states, max_work, Some(&mut trace))?;
        if report.log_probability == f64::NEG_INFINITY {
            return Ok(None);
        }
        for edges in trace.iter_mut().flatten() {
            let max = edges
                .iter()
                .map(|e| e.weight)
                .fold(f64::NEG_INFINITY, f64::max);
            let mut total = 0.;
            for e in edges.iter_mut() {
                total += (e.weight - max).exp();
                e.weight = total;
            }
            for e in edges {
                e.weight /= total;
            }
        }
        Ok(Some(ConditionalParitySampler {
            source: self,
            report,
            trace,
            rng: StdRng::seed_from_u64(seed),
        }))
    }
}

fn apply(group: &Basis, mut k: usize, out: &mut [u64]) {
    while k != 0 {
        group.apply(k.trailing_zeros() as usize, out);
        k &= k - 1;
    }
}
impl ConditionalParitySampler<'_> {
    pub fn event(&self) -> ParityEvent {
        self.report
    }
    pub fn words(&self) -> usize {
        self.source.words()
    }
    /// Number of stored predecessor edges, including unvisited nodes.
    pub fn edges(&self) -> usize {
        self.trace.iter().flatten().map(Vec::len).sum()
    }
    /// Conditional probabilities of each ideal source factor, in the
    /// original plan's factor and bin order. Modeled noise is integrated
    /// out. Uses the same finite-precision weights as draw, without
    /// sampling or advancing the RNG. The factors can now be correlated.
    pub fn factor_marginals(&self) -> Vec<Vec<f64>> {
        let mut bins: Vec<_> = self
            .source
            .factors
            .iter()
            .map(|(_, cdf)| vec![0.; cdf.len()])
            .collect();
        let mut mass = vec![1.];
        let mut prev = Vec::new();
        for (i, layer) in self.trace.iter().enumerate().rev() {
            prev.clear();
            prev.resize(if i == 0 { 1 } else { self.trace[i - 1].len() }, 0.);
            for (edges, p) in layer.iter().zip(&mass) {
                let mut lo = 0.;
                for e in edges {
                    let v = p * (e.weight - lo);
                    lo = e.weight;
                    prev[e.from] += v;
                    if let Some(b) = bins.get_mut(i) {
                        b[e.choice] += v;
                    }
                }
            }
            std::mem::swap(&mut mass, &mut prev);
        }
        bins
    }
    /// Draw from the full conditional distribution. Invalid buffer
    /// lengths leave both RNG and output unchanged.
    pub fn draw(&mut self, out: &mut [u64]) -> Result<()> {
        if out.len() != self.words() {
            return Err("invalid parity shot width");
        }
        out.copy_from_slice(&self.source.fixed);
        let mut id = 0;
        for (i, layer) in self.trace.iter().enumerate().rev() {
            let edges = &layer[id];
            let index = if edges.len() == 1 {
                0
            } else {
                let u = self.rng.gen::<f64>();
                edges.partition_point(|e| e.weight <= u)
            };
            let e = &edges[index];
            id = e.from;
            if e.choice != 0 {
                if let Some((group, _)) = self.source.factors.get(i) {
                    apply(group, e.choice, out);
                } else {
                    super::super::xor(out, &self.source.noise[i - self.source.factors.len()].0);
                }
            }
        }
        Ok(())
    }
}
