//! Contract a sum of local matrix units, projected onto a fixed Hamming weight.
use super::*;
use crate::BasisIndex;
use std::collections::HashMap;

/// A term weight |row⟩⟨column| on the wires in mask, identity elsewhere.
/// The two patterns use their original bit positions and must fit the mask.
/// Supply both directions or their combined weight for symmetric pairs
/// on a real state. A zero mask specifies a scalar times identity.
#[derive(Clone, Copy, Debug)]
pub struct LocalTransition {
    pub mask: u64,
    pub row: u64,
    pub column: u64,
    pub weight: f64,
}
/// Expectation ⟨ψ|Πₖ H Πₖ|ψ⟩ and all parameter derivatives, without
/// renormalization. Πₖ selects addresses with k ones. The input is |0⟩
/// evolved by real gates on up to 64 wires, with at most eight independent
/// flips per connected component after optional extraction of commuting
/// Z, CZ and SWAP gates into the observable. Components can be internally entangled.
/// No global addresses are listed. The planner counts ones (or holes)
/// using polynomials truncated at degree min(k,n−k).
///
/// A two-wire example computes the probability of exactly one occupied
/// wire and its derivative. The identity restricted to the sector is
/// its projector.
///
/// ```
/// use quantsim_core::core::pauli_response::{Gate, Pauli, LocalTransition, NumberProjectedPlan};
/// let gates = [Gate::Rotate { string: vec![(0, Pauli::Y)], slot: 0, scale: 1.0 }];
/// let id = LocalTransition { mask: 0, row: 0, column: 0, weight: 1.0 };
/// let plan = NumberProjectedPlan::new(2, 1, &gates, 1, &[id], 64).unwrap();
/// let (p, g) = plan.evaluate(&[0.8]).unwrap();
/// assert!((p - 0.4_f64.sin().powi(2)).abs() < 1e-14);
/// assert!((g[0] - 0.5 * 0.8_f64.sin()).abs() < 1e-14);
/// ```
pub struct NumberProjectedPlan {
    params: usize,
    factors: Vec<Factor>,
    nodes: Vec<Node>,
    values: usize,
    output: Option<usize>,
}
#[derive(Clone, Copy)]
struct Span {
    at: usize,
    len: usize,
}
struct Node {
    span: Span,
    op: Op,
}
enum Op {
    // (bra, ket, degree, negative sign) within a factor.
    Local(usize, Vec<(u8, u8, u8, bool)>),
    Product(Span, Span),
    Sum(Vec<(Span, f64)>),
}
#[derive(Clone, Copy)]
struct Region {
    start: usize,
    end: usize,
    mask: u64,
}
struct Builder {
    domain: Vec<BTreeMap<u64, u8>>,
    masks: Vec<u64>,
    cache: HashMap<(u64, u64, u64, u64, u64), Span>,
    degree: usize,
    holes: bool,
    cap: usize,
    values: usize,
    nodes: Vec<Node>,
}
impl NumberProjectedPlan {
    /// The allowance counts f64 polynomial coefficients in one forward
    /// tape. Evaluation uses an equally sized reverse tape. Input, plan
    /// metadata, local states and results are outside the allowance.
    /// Terms changing total occupation vanish between equal projectors.
    pub fn new(
        n: usize,
        params: usize,
        gates: &[Gate],
        k: usize,
        terms: &[LocalTransition],
        max_values: usize,
    ) -> Result<Self> {
        if n == 0 || n > 64 || k > n {
            return Err("invalid excitation sector");
        }
        ResponsePlan::dimensions(n, params, gates, &[])?;
        let all = u64::MAX >> (64 - n);
        let mut valid = Vec::new();
        for t in terms {
            if !t.weight.is_finite() || t.mask & !all != 0 || (t.row | t.column) & !t.mask != 0 {
                return Err("invalid local transition");
            }
            let occupied = t.column.count_ones() as usize;
            if t.weight != 0.
                && t.row.count_ones() as usize == occupied
                && occupied <= k
                && k - occupied <= n - t.mask.count_ones() as usize
            {
                valid.push((*t, 0));
            }
        }
        let original = Self::compile(
            n,
            params,
            &gates.iter().collect::<Vec<_>>(),
            k,
            &valid,
            max_values,
        );
        if !matches!(original, Err(LIMIT)) {
            return original;
        }
        let (body, tail) = split_where(gates, |g| {
            matches!(g, Gate::Z(_) | Gate::Cz(..) | Gate::Swap(..))
        });
        if tail.is_empty() {
            return original;
        }
        phase::pull_back(all, k, &tail, &mut valid);
        Self::compile(n, params, &body, k, &valid, max_values)
    }
    fn compile(
        n: usize,
        params: usize,
        body: &[&Gate],
        k: usize,
        valid: &[(LocalTransition, u64)],
        max_values: usize,
    ) -> Result<Self> {
        let all = u64::MAX >> (64 - n);
        let (mut factors, mut masks, mut domain) = (Vec::new(), Vec::new(), Vec::new());
        for (ws, gs) in groups(n, body)? {
            masks.push(ws.iter().fold(0u64, |m, w| m | (1 << w)));
            let (f, sector) = Factor::with_sector(ws, &gs, &[])?;
            let mut coords = BTreeMap::new();
            for i in 0..f.size {
                coords.insert(
                    u64::try_from(sector.lift(&BasisIndex::from(i))?).unwrap(),
                    i as u8,
                );
            }
            domain.push(coords);
            factors.push(f);
        }
        let degree = k.min(n - k);
        let mut b = Builder {
            domain,
            masks,
            cache: HashMap::new(),
            degree,
            holes: k > n - k,
            cap: max_values,
            values: 0,
            nodes: Vec::new(),
        };
        let root = Region {
            start: 0,
            end: factors.len(),
            mask: all,
        };
        let output = b.sum(root, valid.to_vec())?.map(|s| s.at + degree);
        Ok(Self {
            params,
            factors,
            nodes: b.nodes,
            values: b.values,
            output,
        })
    }
    /// Number of scalar polynomial values in a forward tape.
    pub fn polynomial_values(&self) -> usize {
        self.values
    }
    /// Total number of sector amplitudes in the local forward states.
    pub fn local_amplitudes(&self) -> usize {
        self.factors.iter().map(|f| f.size).sum()
    }

    pub fn evaluate(&self, params: &[f64]) -> Result<(f64, Vec<f64>)> {
        if params.len() != self.params || params.iter().any(|x| !x.is_finite()) {
            return Err("invalid parameters");
        }
        let mut gradient = vec![0.; self.params];
        let states = self
            .factors
            .iter()
            .map(|f| f.state(params))
            .collect::<Result<Vec<_>>>()?;
        let Some(output) = self.output else {
            return Ok((0., gradient));
        };
        let mut v = vec![0.; self.values];
        for node in &self.nodes {
            let s = node.span;
            let (inputs, dst) = v.split_at_mut(s.at);
            match &node.op {
                Op::Local(f, pairs) => {
                    let state = &states[*f];
                    for &(a, b, d, neg) in pairs {
                        let v = state[a as usize] * state[b as usize];
                        dst[d as usize] += if neg { -v } else { v };
                    }
                }
                Op::Sum(terms) => {
                    for (x, c) in terms {
                        for (y, v) in dst.iter_mut().zip(&inputs[x.at..x.at + x.len]) {
                            *y += v * c;
                        }
                    }
                }
                Op::Product(x, y) => {
                    for i in 0..x.len {
                        let a = inputs[x.at + i];
                        let len = y.len.min(s.len - i);
                        for (v, b) in dst[i..i + len].iter_mut().zip(&inputs[y.at..y.at + len]) {
                            *v += a * b;
                        }
                    }
                }
            }
        }
        let mut dv = vec![0.; self.values];
        dv[output] = 1.;
        let mut ds = states.iter().map(|s| vec![0.; s.len()]).collect::<Vec<_>>();
        for node in self.nodes.iter().rev() {
            let s = node.span;
            let (adj, src) = dv.split_at_mut(s.at);
            match &node.op {
                Op::Local(f, pairs) => {
                    let state = &states[*f];
                    let delta = &mut ds[*f];
                    for &(a, b, d, neg) in pairs {
                        let (a, b) = (a as usize, b as usize);
                        let v = src[d as usize];
                        let v = if neg { -v } else { v };
                        delta[a] += v * state[b];
                        delta[b] += v * state[a];
                    }
                }
                Op::Sum(terms) => {
                    for (x, c) in terms {
                        for (a, b) in adj[x.at..x.at + x.len].iter_mut().zip(&*src) {
                            *a += b * c;
                        }
                    }
                }
                Op::Product(x, y) => {
                    for i in 0..x.len {
                        let len = y.len.min(s.len - i);
                        let a = v[x.at + i];
                        let mut sum = 0.;
                        for j in 0..len {
                            let w = src[i + j];
                            sum += v[y.at + j] * w;
                            adj[y.at + j] += a * w;
                        }
                        adj[x.at + i] += sum;
                    }
                }
            }
        }
        for ((f, mut state), mut ds) in self.factors.iter().zip(states).zip(ds) {
            f.reverse(&mut state, &mut ds, params, &mut gradient)?;
        }
        Ok((v[output], gradient))
    }
}

impl Builder {
    fn push(&mut self, r: Region, op: Op) -> Result<Span> {
        let len = 1 + self.degree.min(r.mask.count_ones() as usize);
        let span = Span {
            at: self.values,
            len,
        };
        self.values = self
            .values
            .checked_add(len)
            .filter(|&v| v <= self.cap && v <= isize::MAX as usize / 8)
            .ok_or(LIMIT)?;
        self.nodes.push(Node { span, op });
        Ok(span)
    }
    fn halves(&self, r: Region) -> Option<(Region, Region)> {
        if r.end - r.start == 1 {
            return None;
        }
        let mid = (r.start + r.end) / 2;
        let mask = self.masks[r.start..mid].iter().fold(0, |m, x| m | x);
        Some((
            Region {
                start: r.start,
                end: mid,
                mask,
            },
            Region {
                start: mid,
                end: r.end,
                mask: r.mask ^ mask,
            },
        ))
    }
    // Sum the transitions entirely contained in a child before
    // multiplying by the other child's occupation polynomial.
    fn sum(&mut self, r: Region, terms: Vec<(LocalTransition, u64)>) -> Result<Option<Span>> {
        if terms.is_empty() {
            return Ok(None);
        }
        let mut result = Vec::new();
        let (mut left, mut right) = (Vec::new(), Vec::new());
        let halves = self.halves(r);
        for (t, parity) in terms {
            if let Some((a, b)) = halves {
                if (t.mask | parity) & b.mask == 0 {
                    left.push((t, parity));
                    continue;
                }
                if (t.mask | parity) & a.mask == 0 {
                    right.push((t, parity));
                    continue;
                }
            }
            result.push((self.term(r, t.mask, t.row, t.column, parity)?, t.weight));
        }
        if let Some((a, b)) = halves {
            for (x, y, ts) in [(a, b, left), (b, a, right)] {
                if let Some(v) = self.sum(x, ts)? {
                    let id = self.term(y, 0, 0, 0, 0)?;
                    result.push((self.push(r, Op::Product(v, id))?, 1.));
                }
            }
        }
        if let [(v, 1.)] = result.as_slice() {
            return Ok(Some(*v));
        }
        self.push(r, Op::Sum(result)).map(Some)
    }
    fn term(&mut self, r: Region, mask: u64, row: u64, col: u64, parity: u64) -> Result<Span> {
        let (mask, row, col) = (mask & r.mask, row & r.mask, col & r.mask);
        let parity = parity & r.mask;
        let key = (r.mask, mask, row, col, parity);
        if let Some(&v) = self.cache.get(&key) {
            return Ok(v);
        }
        let op = if let Some((a, b)) = self.halves(r) {
            let x = self.term(a, mask, row, col, parity)?;
            let y = self.term(b, mask, row, col, parity)?;
            Op::Product(x, y)
        } else {
            let mut pairs = Vec::new();
            let coords = &self.domain[r.start];
            for (&x, &i) in coords {
                if x & mask != col {
                    continue;
                }
                if let Some(&j) = coords.get(&(x ^ col ^ row)) {
                    // Count the ket. The global transition preserves
                    // total number, even if a local piece changes it.
                    let d = if self.holes { r.mask ^ x } else { x }.count_ones() as usize;
                    if d <= self.degree {
                        pairs.push((j, i, d as u8, (x & parity).count_ones() & 1 != 0));
                    }
                }
            }
            Op::Local(r.start, pairs)
        };
        let v = self.push(r, op)?;
        self.cache.insert(key, v);
        Ok(v)
    }
}

#[cfg(test)]
mod tests;

mod phase;
