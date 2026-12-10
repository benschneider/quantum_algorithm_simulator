//! Exact paired-site MPS readout for Bell pairs linked by a path of diagonal gates.
use super::{
    circuit::Circuit,
    compact::gate_parameter,
    types::{Gate, Operation, QubitPrep},
};
use crate::BasisIndex;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::collections::HashMap;

mod alternating;
mod batch;
#[allow(dead_code)]
#[path = "../../examples/sycamore_mps/chain.rs"]
mod chain;
mod expectations;
mod purity;
mod readout;
mod reverse;
pub mod workspace;
pub use purity::PurityEstimate;
pub use readout::PairedSiteReadout;
pub(super) mod linear;
mod linear_order;
mod sampling;
mod schmidt;
mod strip_output;
pub(in crate::core) mod strip_plan;
pub(in crate::core) mod strip_replay;
pub use chain::ColumnMps;
pub use expectations::{LocalExpectationPlan, LocalPauliAction, LocalPauliTerm, Pauli};
pub use reverse::{MpsReverseGate, MpsReversePlan};

#[derive(Debug)]
enum BasisReadout {
    General,
    BellPairs,
    Alternating(alternating::AlternatingChain),
}

#[derive(Debug)]
pub struct PairedSiteState {
    state: chain::ColumnMps,
    basis_readout: BasisReadout,
    sites: Vec<[usize; 2]>,
    // An odd linear register pads its final site with a zero leg numbered num_qubits.
    num_qubits: usize,
}

impl PairedSiteState {
    /// Compile wire-local observables using the circuit's inferred site order.
    pub fn local_expectation_plan(
        &self,
        terms: &[LocalPauliTerm],
    ) -> Result<LocalExpectationPlan, &'static str> {
        LocalExpectationPlan::for_register(&self.sites, self.num_qubits, terms)
    }

    /// Evaluate a previously compiled plan on this parameter setting.
    pub fn local_expectations(
        &self,
        plan: &LocalExpectationPlan,
    ) -> Result<Vec<f64>, &'static str> {
        if plan.num_qubits != self.num_qubits || plan.layout != self.sites {
            return Err("state layout differs from expectation plan");
        }
        plan.evaluate(&self.state)
    }

    pub fn amplitude_wide(&self, index: &BasisIndex) -> Option<Complex64> {
        if index.bits() > self.num_qubits as u64 {
            return None;
        }
        if let BasisReadout::Alternating(chain) = &self.basis_readout {
            return chain.amplitude_wide(index);
        }
        if matches!(self.basis_readout, BasisReadout::BellPairs) {
            // Diagonal gates preserve the equality established by each Bell pair.
            if self
                .sites
                .iter()
                .any(|&[a, b]| index.bit(a as u64) != index.bit(b as u64))
            {
                return Some(Complex64::ZERO);
            }
            return Some(
                self.state.basis_amplitude(
                    self.sites
                        .iter()
                        .map(|&[a, _]| 3 * usize::from(index.bit(a as u64))),
                ),
            );
        }
        Some(self.state.basis_amplitude(self.sites.iter().map(|&[a, b]| {
            usize::from(index.bit(a as u64)) + 2 * usize::from(index.bit(b as u64))
        })))
    }
    /// Whether basis amplitudes and shots use the alternating-chain two-weight readout.
    pub fn uses_two_weight_readout(&self) -> bool {
        matches!(self.basis_readout, BasisReadout::Alternating(_))
    }

    pub fn retained_bytes(&self) -> usize {
        self.state.state_bytes()
            + match &self.basis_readout {
                BasisReadout::Alternating(chain) => chain.retained_bytes(),
                _ => 0,
            }
    }
    pub fn max_bond(&self) -> usize {
        self.state.bonds().into_iter().max().unwrap_or(1)
    }

    /// Prepare repeated joint measurements from this completed state. General
    /// chains canonicalize only the prefix through the current center. Specialized
    /// readouts borrow their existing sampler directly.
    pub fn prepare_sampler(&self) -> PairedSiteSampler<'_> {
        let prefix = match self.basis_readout {
            BasisReadout::General => self.state.sampling_prefix(),
            _ => Vec::new(),
        };
        PairedSiteSampler {
            state: self,
            prefix,
        }
    }

    /// Seeded joint measurements in the original wire order.
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        if shots == 0 {
            return Vec::new();
        }
        self.prepare_sampler().sample_wide(shots, seed)
    }
}

/// A reusable sampler borrowing one immutable MPS. Dropping it releases its
/// canonical tensor prefix. Each batch starts a new stream from its seed.
pub struct PairedSiteSampler<'a> {
    state: &'a PairedSiteState,
    prefix: Vec<DMatrix<Complex64>>,
}

impl PairedSiteSampler<'_> {
    /// Additional bytes in retained complex tensor entries, excluding the borrowed state.
    pub fn retained_tensor_bytes(&self) -> usize {
        self.prefix
            .iter()
            .map(|t| t.len() * size_of::<Complex64>())
            .sum()
    }

    /// Seeded joint measurements in the original wire order.
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        match &self.state.basis_readout {
            BasisReadout::Alternating(chain) => return chain.sample_wide(shots, seed),
            BasisReadout::General => {
                return sampling::sample_chain(
                    &self.prefix,
                    &self.state.state.tensors()[self.prefix.len()..],
                    &self.state.sites,
                    self.state.num_qubits,
                    shots,
                    seed,
                )
            }
            BasisReadout::BellPairs => {}
        }
        // Diagonal phases preserve the uniform distribution on equal Bell pair bits.
        let mut rng = StdRng::seed_from_u64(seed);
        (0..shots)
            .map(|_| {
                let mut index = BasisIndex::ZERO;
                for &[a, b] in &self.state.sites {
                    if rng.gen::<bool>() {
                        index.set_bit(a as u64, true);
                        index.set_bit(b as u64, true);
                    }
                }
                index
            })
            .collect()
    }
}

// Only touched wires need scratch while the prefix is still a candidate.
pub(super) struct PairPath {
    // A touched wire is either awaiting its CX (None) or belongs to a pair.
    owner: HashMap<usize, Option<(usize, usize)>>,
    pairs: Vec<[usize; 2]>,
    neighbors: Vec<Vec<usize>>,
}

impl PairPath {
    pub(super) fn new(circuit: &Circuit) -> Option<Self> {
        (circuit.num_qubits % 2 == 0
            && circuit
                .initial_preps
                .iter()
                .flatten()
                .all(|p| *p == QubitPrep::Zero))
        .then(|| Self {
            owner: HashMap::new(),
            pairs: Vec::new(),
            neighbors: Vec::new(),
        })
    }

    pub(super) fn has_bell_pair(&self) -> bool {
        !self.pairs.is_empty()
    }

    pub(super) fn accept(&mut self, op: &Operation) -> Option<()> {
        let a = *op.qubits.first()? as usize;
        match (&op.id, op.qubits.as_slice()) {
            (Gate::H, [_]) if self.owner.insert(a, None).is_none() => {}
            (Gate::CX, [_, b])
                if self.owner.get(&a) == Some(&None)
                    && !self.owner.contains_key(&(*b as usize)) =>
            {
                let b = *b as usize;
                self.owner.insert(a, Some((self.pairs.len(), 0)));
                self.owner.insert(b, Some((self.pairs.len(), 1)));
                self.pairs.push([a, b]);
                self.neighbors.push(Vec::new());
            }
            (Gate::ZPow, [_]) if matches!(self.owner.get(&a), Some(Some(_))) => {}
            (Gate::CZPow, [_, b]) => {
                let (i, leg) = (*self.owner.get(&a)?)?;
                let (j, other) = (*self.owner.get(&(*b as usize))?)?;
                if i == j
                    || leg != other
                    || self.neighbors[i].contains(&j)
                    || self.neighbors[i].len() == 2
                    || self.neighbors[j].len() == 2
                {
                    return None;
                }
                self.neighbors[i].push(j);
                self.neighbors[j].push(i);
            }
            _ => return None,
        }
        Some(())
    }

    pub(super) fn finish(self, wires: usize) -> Option<PairLayout> {
        if self.pairs.len() * 2 != wires {
            return None;
        }
        let mut current = self.neighbors.iter().position(|n| n.len() == 1)?;
        let mut previous = None;
        let mut sites = Vec::new();
        let mut owner = vec![(0, 0); wires];
        loop {
            let pair = self.pairs[current];
            owner[pair[0]] = (sites.len(), 0);
            owner[pair[1]] = (sites.len(), 1);
            sites.push(pair);
            let Some(&next) = self.neighbors[current]
                .iter()
                .find(|&&n| Some(n) != previous)
            else {
                break;
            };
            previous = Some(current);
            current = next;
        }
        (sites.len() == self.pairs.len()).then_some(PairLayout { sites, owner })
    }
}

pub(super) struct PairLayout {
    sites: Vec<[usize; 2]>,
    owner: Vec<(usize, usize)>,
}

impl PairLayout {
    pub(super) fn execute(self, circuit: &Circuit, depth: usize) -> Option<PairedSiteState> {
        let Self { sites, owner } = self;
        let mut state = chain::ColumnMps::new(sites.len());
        for op in circuit.steps.iter().take(depth).flatten() {
            let (a, leg) = owner[op.qubits[0] as usize];
            match op.id {
                Gate::H => {
                    let h = Complex64::from(std::f64::consts::FRAC_1_SQRT_2);
                    state.apply_one(a, leg, &DMatrix::from_row_slice(2, 2, &[h, h, h, -h]));
                }
                Gate::CX => {
                    let mut m = DMatrix::identity(4, 4);
                    m.swap_rows(2, 3);
                    state.apply_rung(a, &m);
                }
                Gate::ZPow | Gate::CZPow => {
                    let exponent = gate_parameter(op, &circuit.registry).ok()?;
                    let size = 1 << op.qubits.len();
                    let mut m = DMatrix::identity(size, size);
                    m[(size - 1, size - 1)] = super::product_state::z_eigenvalue(exponent);
                    if op.id == Gate::ZPow {
                        state.apply_one(a, leg, &m);
                    } else {
                        let b = owner[op.qubits[1] as usize].0;
                        state.apply_leg(a.min(b), leg, &m).ok()?;
                    }
                }
                _ => unreachable!(),
            }
        }
        Some(PairedSiteState {
            state,
            sites,
            num_qubits: circuit.num_qubits,
            basis_readout: BasisReadout::BellPairs,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{compact::CompactState, types::Operation};

    #[test]
    fn bell_support_uses_inferred_pairs_and_preserves_supported_amplitudes() {
        let mut circuit = Circuit::new(6);
        let pairs = [[4, 1], [0, 5], [3, 2]];
        for [a, b] in pairs {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![a], vec![])]);
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
        }
        for wires in [[4, 0], [0, 3]] {
            circuit.steps.push(vec![Operation::new(
                Gate::CZPow,
                wires.to_vec(),
                vec![0.25],
            )]);
        }
        let CompactState::PairedSite(state) =
            circuit.run_compact_prefix(circuit.steps.len()).unwrap()
        else {
            panic!("expected paired-site MPS");
        };
        for address in 0u8..64 {
            let index = BasisIndex::from(address);
            let expected = if pairs
                .iter()
                .all(|&[a, b]| (address >> a) & 1 == (address >> b) & 1)
            {
                state
                    .state
                    .basis_amplitude(state.sites.iter().map(|&[a, b]| {
                        usize::from((address >> a) & 1) + 2 * usize::from((address >> b) & 1)
                    }))
            } else {
                Complex64::ZERO
            };
            assert_eq!(state.amplitude_wide(&index), Some(expected));
        }
        assert_eq!(state.amplitude_wide(&65u8.into()), None);
    }

    #[test]
    fn unsupported_extension_falls_back_only_after_selected_prefix() {
        let mut circuit = Circuit::new(4);
        for i in 0..2 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![i], vec![])]);
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![i, i + 2], vec![])]);
        }
        let bridge = Operation::new(Gate::CZPow, vec![0, 1], vec![0.25]);
        circuit.steps.push(vec![bridge.clone()]);
        circuit.steps.push(vec![bridge]);
        assert!(matches!(
            circuit.run_compact_prefix(5).unwrap(),
            CompactState::PairedSite(_)
        ));
        assert!(matches!(
            circuit.run_compact_prefix(6).unwrap(),
            CompactState::Grouped(_)
        ));
    }
}
