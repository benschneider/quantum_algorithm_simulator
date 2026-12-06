//! One output event via a trellis in a basis of the remaining masks.
use super::{super::Bits, Basis, ParitySampler, Result};
use std::collections::BTreeMap;
mod conditional;
pub use conditional::{ConditionalParitySampler, FactorPrecision};
use conditional::{Edge, Trace};

/// Probability of one masked output pattern, with contraction costs.
#[derive(Debug, Clone, Copy)]
pub struct ParityEvent {
    /// Natural logarithm, negative infinity for zero mass.
    pub log_probability: f64,
    /// Largest number of residual keys in one layer.
    pub peak_states: usize,
    /// Source bins times incoming states summed over processed layers.
    pub transitions: usize,
}

fn pack(words: &[u64]) -> Bits {
    let mut x = Bits::default();
    for (i, &w) in words.iter().enumerate() {
        let mut w = w;
        while w != 0 {
            x.set(64 * i + w.trailing_zeros() as usize);
            w &= w - 1;
        }
    }
    x
}

struct Layer<'a> {
    masks: Vec<Bits>,
    expires: Bits,
    source: Source<'a>,
}
enum Source<'a> {
    Cdf(&'a [f64]),
    Flip(f64),
}
impl Source<'_> {
    fn len(&self) -> usize {
        match self {
            Self::Cdf(c) => c.len(),
            Self::Flip(_) => 2,
        }
    }
    fn mass(&self, i: usize) -> f64 {
        match self {
            Self::Cdf(c) => {
                if i == 0 {
                    c[i]
                } else {
                    c[i] - c[i - 1]
                }
            }
            Self::Flip(q) => {
                if i == 0 {
                    1. - q
                } else {
                    *q
                }
            }
        }
    }
}

// Insert residual pivot vectors in reverse layer order. The suffix
// span is precisely the coordinate subspace of pivots inserted there.
fn coords(piv: &mut [Option<Bits>], mut x: Bits, add: &mut Bits) -> Bits {
    let mut v = Bits::default();
    while let Some(j) = x.high() {
        v.set(j);
        if let Some(p) = piv[j] {
            x.xor(p)
        } else {
            piv[j] = Some(x);
            add.set(j);
            break;
        }
    }
    v
}
fn logadd(a: f64, b: f64) -> f64 {
    a.max(b) + (-(a - b).abs()).exp().ln_1p()
}

impl ParitySampler {
    /// Compute Pr[(shot & mask) == value] without drawing or enumerating
    /// the full output distribution. Uses the original factors, before
    /// lookup preparation. Both packed inputs have words() entries.
    /// Unused padding bits in shots are zero. Includes modeled noise.
    /// max_states bounds keys per layer, max_work bounds transitions.
    /// Setup and two adjacent layers need additional storage. Log-domain
    /// accumulation avoids product underflow but the source probabilities
    /// still have the sampler's binary64 CDF precision. Cost depends on
    /// factor order. Budget exhaustion is an error, never a zero result.
    pub fn event(
        &self,
        mask: &[u64],
        value: &[u64],
        max_states: usize,
        max_work: usize,
    ) -> Result<ParityEvent> {
        self.contract(mask, value, max_states, max_work, None)
    }

    fn contract(
        &self,
        mask: &[u64],
        value: &[u64],
        max_states: usize,
        max_work: usize,
        mut trace: Option<&mut Trace>,
    ) -> Result<ParityEvent> {
        if mask.len() != self.words()
            || value.len() != self.words()
            || mask.iter().zip(value).any(|(m, v)| v & !m != 0)
        {
            return Err("invalid parity event");
        }
        if !self.lookup.is_empty() {
            return Err("parity event requires original factors");
        }
        if max_states == 0 {
            return Err("parity event state budget exhausted");
        }
        let mask = pack(mask);
        let mut target = pack(&self.fixed).and(mask);
        target.xor(pack(value));
        let mut layers = vec![];
        let mut push = |masks: Vec<Bits>, source| {
            if trace.is_some() || masks.iter().any(|x| !x.empty()) {
                layers.push(Layer {
                    masks,
                    expires: Bits::default(),
                    source,
                });
            }
        };
        for (b, cdf) in &self.factors {
            let masks = match b {
                Basis::Rows(rows) => rows.iter().map(|&j| Bits::unit(j).and(mask)).collect(),
                Basis::Masks(rows) => rows.iter().map(|r| pack(r).and(mask)).collect(),
            };
            push(masks, Source::Cdf(cdf));
        }
        for (m, p) in &self.noise {
            push(vec![pack(m).and(mask)], Source::Flip(*p));
        }
        let mut piv = vec![None; self.words() * 64];
        for l in layers.iter_mut().rev() {
            for x in &mut l.masks {
                *x = coords(&mut piv, *x, &mut l.expires);
            }
        }
        let mut extra = Bits::default();
        let target = coords(&mut piv, target, &mut extra);
        let mut report = ParityEvent {
            log_probability: f64::NEG_INFINITY,
            peak_states: 0,
            transitions: 0,
        };
        if !extra.empty() {
            return Ok(report);
        }
        let mut current = BTreeMap::from([(target, (0usize, 0.))]);
        report.peak_states = 1;
        for layer in layers {
            let n = layer.source.len();
            if n > (max_work - report.transitions) / current.len() {
                return Err("parity event work budget exhausted");
            }
            report.transitions += n * current.len();
            let mut next = BTreeMap::new();
            let mut nodes: Vec<Vec<Edge>> = vec![];
            let mut delta = Bits::default();
            for i in 0..n {
                if i > 0 {
                    for &m in &layer.masks[..=i.trailing_zeros() as usize] {
                        delta.xor(m);
                    }
                }
                let p = layer.source.mass(i);
                if p == 0. {
                    continue;
                }
                let lp = p.ln();
                for (&state, &(id, mass)) in &current {
                    let mut v = state;
                    v.xor(delta);
                    if !v.and(layer.expires).empty() {
                        continue;
                    }
                    let new_id = next.len();
                    let dest = match next.entry(v) {
                        std::collections::btree_map::Entry::Vacant(e) => {
                            if new_id == max_states {
                                return Err("parity event state budget exhausted");
                            }
                            e.insert((new_id, mass + lp));
                            if trace.is_some() {
                                nodes.push(vec![]);
                            }
                            new_id
                        }
                        std::collections::btree_map::Entry::Occupied(mut e) => {
                            let (dest, old) = e.get_mut();
                            *old = logadd(*old, mass + lp);
                            *dest
                        }
                    };
                    if trace.is_some() {
                        nodes[dest].push(Edge {
                            from: id,
                            choice: i,
                            weight: mass + lp,
                        });
                    }
                }
            }
            if next.is_empty() {
                return Ok(report);
            }
            report.peak_states = report.peak_states.max(next.len());
            if let Some(t) = trace.as_mut() {
                t.push(nodes);
            }
            current = next;
        }
        report.log_probability = current[&Bits::default()].1.min(0.);
        Ok(report)
    }
}
