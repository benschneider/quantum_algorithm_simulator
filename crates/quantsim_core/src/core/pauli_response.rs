//! Exact (up to binary64 arithmetic) Pauli expectations on the all-zero input.
//! Clifford gates and parameterized rotations about arbitrary Pauli strings.
//! Backward propagation branches on rotations. Only paths ending in a
//! diagonal Pauli can contribute. Solve these linear constraints before
//! enumerating paths and checking which rotations actually anticommute.
//!
//! ```
//! use quantsim_core::core::pauli_response::{Gate,Pauli,ResponsePlan};
//! let gates = [Gate::H(0), Gate::Cx(0,1),
//!     Gate::Rotate{string:vec![(1,Pauli::Z)],slot:0,scale:1.}];
//! let plan = ResponsePlan::new(2,1,&gates,&[(0,Pauli::X),(1,Pauli::X)]).unwrap();
//! let (v,g) = plan.evaluate(&[0.73]).unwrap();
//! assert!((v-0.73f64.cos()).abs()<1e-12);
//! assert!((g[0]+0.73f64.sin()).abs()<1e-12);
//! ```

pub use super::paired_site::Pauli;
mod contract;
mod frame;
mod readout;
pub use readout::{
    BranchReadout, CalibrationPlan, CalibrationProbe, ConditionalParitySampler, FactorPrecision,
    JointParityPlan, LinearParityPlan, NuisanceClasses, ParityDiagnostic, ParityEvent,
    ParityLookupCost, ParityOutputTable, ParityPartition, ParityRecoveryPlan, ParitySampler,
    ParitySamplingPlan, ParityScore, ProbeSchedule, RealReadout, ReferenceDesign,
};
mod span;
mod temporal;
mod weighted;
use frame::{Bits, Frame};
pub use weighted::{LocalTransition, NumberProjectedPlan, WeightedResponsePlan};
type Result<T> = std::result::Result<T, &'static str>;
const LIMIT: &str = "Pauli response exceeds planning budget";
const MAX_FREE: usize = 16;
const MAX_VISITS: usize = 1 << 22;
const WORDS: usize = 8;
const MAX_LABELS: usize = 64 * WORDS;

#[derive(Clone, Debug, PartialEq)]
pub enum Gate {
    H(usize),
    S(usize),
    Sdg(usize),
    X(usize),
    Y(usize),
    Z(usize),
    Cx(usize, usize),
    Cz(usize, usize),
    Swap(usize, usize),
    /// exp(-i scale * params[slot] * P / 2). Wires must be distinct.
    Rotate {
        string: Vec<(usize, Pauli)>,
        slot: usize,
        scale: f64,
    },
}

/// Pull back each local Z through the Clifford circuit, in normal order i^p X^x Z^z.
pub(super) fn pull_back_z(
    n: usize,
    gates: &[Gate],
    wires: &[usize],
) -> Option<Vec<(crate::BasisIndex, crate::BasisIndex, usize)>> {
    let rows: Vec<_> = wires.iter().map(|&wire| vec![wire]).collect();
    let frame = Frame::parities(n, 0, gates, &rows).ok()?;
    Some(generator_masks(&frame, wires.len()))
}

/// Move marked Pauli insertions to the output of a Clifford circuit. The caller
/// supplies the adjoint timeline; the backward scan visits insertions in their
/// original order, including ones commuting with all earlier insertions.
pub(super) fn output_paulis(
    n: usize,
    adjoint: &[Gate],
    count: usize,
) -> Option<Vec<(crate::BasisIndex, crate::BasisIndex, usize)>> {
    let frame = Frame::generators(n, count, adjoint).ok()?;
    Some(generator_masks(&frame, count))
}

fn generator_masks(
    frame: &Frame,
    count: usize,
) -> Vec<(crate::BasisIndex, crate::BasisIndex, usize)> {
    let mut paulis = Vec::with_capacity(count);
    for label in 1..=count {
        let mut x = crate::BasisIndex::ZERO;
        let mut z = crate::BasisIndex::ZERO;
        for (q, (flip, sign)) in frame.flips().iter().zip(frame.signs()).enumerate() {
            if flip.has(label) {
                x.set_bit(q as u64, true);
            }
            if sign.has(label) {
                z.set_bit(q as u64, true);
            }
        }
        paulis.push((x, z, frame.phase(label)));
    }
    paulis
}

/// Dimensions of the binary system before checking anticommutation on each path.
#[derive(Clone, Copy, Debug)]
pub struct Dimensions {
    pub rotations: usize,
    pub active: usize,
    pub rank: usize,
    pub free: usize,
    pub consistent: bool,
}

struct Path {
    active: Bits,
    sine: Bits,
    negative: bool,
}

/// An immutable contraction or set of surviving paths for a single Pauli expectation.
pub struct ResponsePlan {
    dims: Dimensions,
    params: usize,
    angles: Vec<(usize, f64)>,
    paths: Vec<Path>,
    tape: Option<contract::Tape>,
}

impl ResponsePlan {
    /// Inspect the constraint system, including when enumeration would be too large.
    pub fn dimensions(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[(usize, Pauli)],
    ) -> Result<Dimensions> {
        let frame = Frame::new(n, params, gates, measured)?;
        Ok(frame.system().0)
    }

    /// Up to 65,536 wires, 2^20 gates, 2^16 parameter slots and 511
    /// active rotations. For consistent systems try bounded variable elimination
    /// from four free bits with up to three choices of basis (per attempt scope <=14,
    /// <=2^19 table visits weighted by factors). Try a minimal span basis
    /// only when earlier plans fail and enumeration exceeds its budget.
    /// If all three fail and enumeration is too large, try a sparse
    /// sweep using two buffers of up to 2^14 entries each. If a layer
    /// overflows, freeze its input and process disjoint batches through
    /// the next cut with at most 14 live bits. The join table and two
    /// smaller buffers share the released buffer's payload allowance.
    /// A shared 2^19 budget counts transitions, merges and batches.
    /// Explicit enumeration requires at most 16
    /// free bits and (active+1)*2^free <= 2^22. Inconsistent systems
    /// represent an identically zero expectation and gradient.
    pub fn new(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[(usize, Pauli)],
    ) -> Result<Self> {
        Self::build(n, params, gates, measured, true)
    }

    /// Explicit enumeration under the same enumeration limits, for comparison.
    pub fn enumerated(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[(usize, Pauli)],
    ) -> Result<Self> {
        Self::build(n, params, gates, measured, false)
    }

    fn build(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[(usize, Pauli)],
        contract: bool,
    ) -> Result<Self> {
        let frame = Frame::new(n, params, gates, measured)?;
        Self::from_frame(params, frame, contract)
    }

    fn from_frame(params: usize, frame: Frame, contract: bool) -> Result<Self> {
        let (dims, rows) = frame.system();
        let mut paths = vec![];
        if dims.consistent {
            // Bit zero is the constant. Each pivot is the highest bit of
            // its equation, so substitution proceeds from low to high.
            let solve = |j: usize| {
                let mut v = Bits::unit(j);
                for (i, row) in rows.iter().enumerate().skip(1) {
                    if row.dot(v) {
                        v.set(i);
                    }
                }
                v
            };
            let basis: Vec<_> = (1..=dims.active)
                .filter(|&i| rows[i].empty())
                .map(solve)
                .collect();
            let mut selected = solve(0);
            let mut possible = selected;
            for v in &basis {
                possible.union(*v);
            }
            let zx = frame.cross_terms(possible);
            let enumerable =
                dims.free <= MAX_FREE && (1 << dims.free) * (dims.active + 1) <= MAX_VISITS;
            let mut reason = LIMIT;
            if contract && dims.free >= 4 {
                let compile = |b: &[Bits]| contract::Tape::new(&frame, selected, b, &zx);
                let candidate = match temporal::localize(&frame, &basis) {
                    Some(local) => compile(&local).or_else(|e| compile(&basis).map_err(|_| e)),
                    None => compile(&basis),
                };
                let candidate = if enumerable {
                    candidate
                } else {
                    candidate
                        .or_else(|_| compile(&span::shorten(&frame, &basis, &zx)))
                        .or_else(|_| contract::Tape::reachable(&frame, selected, &basis, &zx))
                };
                match candidate {
                    Err(e) => reason = e,
                    Ok(tape) => {
                        return Ok(Self {
                            dims,
                            params,
                            angles: frame.angles,
                            paths,
                            tape: Some(tape),
                        });
                    }
                }
            }
            if !enumerable {
                return Err(reason);
            }
            'assign: for a in 0usize..1 << dims.free {
                if a != 0 {
                    selected.xor(basis[a.trailing_zeros() as usize]);
                }
                let mut past = Bits::unit(0);
                let mut phase = frame.phase(0);
                let mut active = Bits::default();
                for (k, row) in frame.anti.iter().enumerate() {
                    let j = k + 1;
                    if row.dot(selected) {
                        active.set(j);
                    } else if selected.has(j) {
                        continue 'assign;
                    }
                    if selected.has(j) {
                        // iP Q, in normal order i^phase X^x Z^z.
                        phase += 1 + frame.phase(j) + 2 * usize::from(zx[j].dot(past));
                        past.set(j);
                    }
                }
                debug_assert_eq!(phase & 1, 0);
                paths.push(Path {
                    active,
                    sine: selected,
                    negative: phase & 2 != 0,
                });
            }
        }
        Ok(Self {
            dims,
            params,
            angles: frame.angles,
            paths,
            tape: None,
        })
    }

    pub fn stats(&self) -> Dimensions {
        self.dims
    }
    pub fn contraction_nodes(&self) -> Option<usize> {
        self.tape.as_ref().map(|t| t.len())
    }
    pub fn paths(&self) -> Option<usize> {
        self.tape.is_none().then_some(self.paths.len())
    }

    /// Evaluate the expectation alone. Uses the same forward arithmetic
    /// as evaluate(), skipping gradient storage and reverse propagation.
    pub fn expectation(&self, params: &[f64]) -> Result<f64> {
        Ok(self.run::<false>(params)?.0)
    }

    /// Evaluate the expectation and its gradient, including shared slots.
    /// Uses products on both sides of each differentiated factor without division.
    pub fn evaluate(&self, params: &[f64]) -> Result<(f64, Vec<f64>)> {
        self.run::<true>(params)
    }

    fn run<const GRAD: bool>(&self, params: &[f64]) -> Result<(f64, Vec<f64>)> {
        if params.len() != self.params || params.iter().any(|x| !x.is_finite()) {
            return Err("invalid parameters");
        }
        let mut g = vec![0.; if GRAD { self.params } else { 0 }];
        let mut trig = Vec::with_capacity(self.angles.len());
        for &(slot, k) in &self.angles {
            let theta = params[slot] * k;
            if !theta.is_finite() {
                return Err("nonfinite angle");
            }
            trig.push(theta.sin_cos());
        }
        let mut terms = Vec::with_capacity(if GRAD && !self.paths.is_empty() {
            self.angles.len()
        } else {
            0
        });
        let mut value = self
            .tape
            .as_ref()
            .map_or(0., |t| t.eval(&trig, &self.angles, &mut g));
        for path in &self.paths {
            terms.clear();
            let mut prod = if path.negative { -1. } else { 1. };
            for j in path.active.ones() {
                let (s, c) = trig[j - 1];
                let (slot, k) = self.angles[j - 1];
                let (v, d) = if path.sine.has(j) { (s, c) } else { (c, -s) };
                if GRAD {
                    terms.push((slot, prod * d * k, v));
                }
                prod *= v;
            }
            value += prod;
            let mut tail = 1.;
            for &(slot, d, v) in terms.iter().rev() {
                g[slot] += d * tail;
                tail *= v;
            }
        }
        if !value.is_finite() || g.iter().any(|x| !x.is_finite()) {
            return Err("nonfinite response");
        }
        Ok((value, g))
    }
}
