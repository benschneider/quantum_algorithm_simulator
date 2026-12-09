//! Computational-basis readout when a phase permutation preserves a product
//! distribution. Phases stay in the address map even when wires are entangled.
use super::{Action, Address, Circuit, Product, TerminalMonomialRemap, B, C};
use crate::core::types::Gate;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::{f64::consts::FRAC_1_SQRT_2, mem::size_of};

// One terminal Hadamard needs a pair of amplitudes per assignment of its
// neighboring phase bits. Larger neighborhoods go to the ordinary planner.
const MAX_NEIGHBORS: usize = 8;

pub struct MonomialReadout {
    source: Product,
    map: TerminalMonomialRemap,
    probabilities: Vec<f64>,
    fixed: Vec<Option<bool>>,
    interference: Option<Interference>,
    workspace: u64,
}

impl std::fmt::Debug for MonomialReadout {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MonomialReadout")
            .field("wires", &self.source.0.len())
            .field("actions", &self.map.actions.len())
            .field("terminal_h", &self.interference.as_ref().map(|h| h.wire))
            .finish()
    }
}

struct Interference {
    wire: u32,
    neighbors: Vec<u32>,
    pairs: Vec<[C; 2]>,
}

fn probability([zero, one]: [C; 2]) -> f64 {
    let p0 = zero.norm_sqr();
    let p1 = one.norm_sqr();
    p1 / (p0 + p1)
}

fn authored_depth(c: &Circuit, depth: usize) -> usize {
    c.steps[..depth.min(c.steps.len())]
        .iter()
        .rposition(|col| !col.is_empty())
        .map_or(0, |last| last + 1)
}

fn terminal_h(c: &Circuit, depth: usize) -> Option<u32> {
    let [op] = c.steps.get(depth.checked_sub(1)?)?.as_slice() else {
        return None;
    };
    let &[q] = op.qubits.as_slice() else {
        return None;
    };
    (op.id == Gate::H && op.matrix.is_none() && op.params.is_empty() && (q as usize) < c.num_qubits)
        .then_some(q)
}

impl Circuit {
    /// Conservative build and single-query workspace, excluding the already
    /// authored input and caller-owned batches of samples or amplitudes.
    pub fn monomial_readout_workspace_bound(&self, depth: usize) -> Option<u64> {
        let depth = authored_depth(self, depth);
        if self.num_qubits == 0 || self.initial_state.is_some() {
            return None;
        }
        let gates = self.steps[..depth]
            .iter()
            .try_fold(0u64, |n, column| n.checked_add(column.len() as u64))?;
        let mut bytes = 1024u64
            .checked_add((self.num_qubits as u64).checked_mul(128)?)?
            .checked_add(gates.checked_mul(4 * size_of::<Action>() as u64 + 64)?)?;
        if terminal_h(self, depth).is_some() {
            bytes = bytes.checked_add(((1 << MAX_NEIGHBORS) * size_of::<[C; 2]>()) as u64)?;
        }
        Some(bytes)
    }

    pub fn monomial_readout_prefix(&self, depth: usize) -> Option<MonomialReadout> {
        self.monomial_readout_with_budget(depth, u64::MAX)
    }

    /// Return a readout only after certifying independence of all output
    /// basis bits (or a bounded conditional table for one terminal H).
    pub fn monomial_readout_with_budget(
        &self,
        depth: usize,
        budget: u64,
    ) -> Option<MonomialReadout> {
        let depth = authored_depth(self, depth);
        let workspace = self.monomial_readout_workspace_bound(depth)?;
        if workspace > budget {
            return None;
        }
        let h = terminal_h(self, depth);
        let mut map = self
            .terminal_monomial_remap(depth - usize::from(h.is_some()))
            .ok()?;
        if !map.actions.iter().any(|a| {
            matches!(
                a,
                Action::Target {
                    controls: [Some(_), _],
                    phase: Some(_),
                    ..
                }
            )
        }) {
            return None;
        }
        let source = Product::build(self, map.depth)?;
        let mut probabilities = source
            .0
            .iter()
            .copied()
            .map(probability)
            .collect::<Vec<_>>();
        // A certified, unentangled |+> target makes controlled X an identity,
        // even when its controls already carry entanglement.
        let mut plus: Vec<_> = source.0.iter().map(|&[a, b]| a == b).collect();
        // Support certificates come from the amplitudes, not a rounded p=1.
        let mut fixed: Vec<_> = source
            .0
            .iter()
            .map(|&[a, b]| {
                if a == C::ZERO {
                    Some(true)
                } else if b == C::ZERO {
                    Some(false)
                } else {
                    None
                }
            })
            .collect();
        let mut fair: Vec<_> = source
            .0
            .iter()
            .map(|&[a, b]| {
                // Identical absolute components (possibly swapped) certify equal
                // magnitudes without comparing two rounded squared norms.
                let (ar, ai) = (a.re.abs(), a.im.abs());
                let (br, bi) = (b.re.abs(), b.im.abs());
                (ar == br && ai == bi) || (ar == bi && ai == br)
            })
            .collect();
        map.actions.reverse();
        let mut independent = true;
        map.actions.retain(|action| {
            match *action {
                Action::Swap(l, r) => {
                    let (l, r) = (l as usize, r as usize);
                    probabilities.swap(l, r);
                    plus.swap(l, r);
                    fixed.swap(l, r);
                    fair.swap(l, r);
                }
                Action::Target {
                    wire,
                    controls,
                    flip,
                    phase,
                } => {
                    if !flip && phase.is_none() {
                        return false;
                    }
                    let q = wire as usize;
                    let mut conditional = false;
                    for c in controls.iter().flatten() {
                        match fixed[*c as usize] {
                            Some(false) => return false,
                            Some(true) => (),
                            None => conditional = true,
                        }
                    }
                    if flip && phase.is_none() && plus[q] {
                        return false;
                    }
                    if flip {
                        if conditional {
                            // A controlled bit flip preserves independent bits
                            // precisely when its unfixed target is unbiased.
                            if !fair[q] {
                                independent = false;
                            }
                        } else {
                            probabilities[q] = 1. - probabilities[q];
                            fixed[q] = fixed[q].map(|b| !b);
                        }
                    }
                    plus[q] = false;
                    for c in controls.iter().flatten() {
                        plus[*c as usize] = false;
                    }
                }
            }
            true
        });
        if !independent {
            return None;
        }
        map.actions.reverse();
        let interference = match h {
            Some(wire) => Some(Interference::build(
                wire,
                &source,
                &mut map,
                &mut probabilities,
                &mut fixed,
            )?),
            None => None,
        };
        Some(MonomialReadout {
            source,
            map,
            probabilities,
            fixed,
            interference,
            workspace,
        })
    }
}

impl Interference {
    fn build(
        wire: u32,
        source: &Product,
        map: &mut TerminalMonomialRemap,
        p: &mut [f64],
        fixed: &mut [Option<bool>],
    ) -> Option<Self> {
        let mut neighbors = Vec::new();
        let mut incident = Vec::new();
        // Each diagonal factor touching the measured wire contributes to
        // its relative phase. All other phases factor out of the local H.
        for a in &map.actions {
            let Action::Target {
                wire: target,
                controls,
                flip: false,
                phase,
            } = *a
            else {
                return None;
            };
            if target == wire || controls.contains(&Some(wire)) {
                for q in controls.into_iter().flatten().chain([target]) {
                    if q != wire && fixed[q as usize].is_none() && !neighbors.contains(&q) {
                        if neighbors.len() == MAX_NEIGHBORS {
                            return None;
                        }
                        neighbors.push(q);
                    }
                }
                if let Some(phase) = phase {
                    incident.push((target, controls, phase));
                }
            }
        }
        map.actions.retain(|a| {
            !matches!(a, Action::Target { wire:target, controls, .. }
            if *target == wire || controls.contains(&Some(wire)))
        });
        let assignments = 1 << neighbors.len();
        let mut pairs = Vec::with_capacity(assignments);
        let mut marginal = 0.;
        let mut present = [false; 2];
        for mask in 0..assignments {
            let mut weight = 1.;
            let mut address = B::default();
            for (i, &q) in neighbors.iter().enumerate() {
                let bit = mask & (1 << i) != 0;
                address.set_bit(q.into(), bit);
                weight *= if bit {
                    p[q as usize]
                } else {
                    1. - p[q as usize]
                };
            }
            let mut pair = source.0[wire as usize];
            for (bit, value) in pair.iter_mut().enumerate() {
                let bit_value = |q: u32| {
                    if q == wire {
                        bit == 1
                    } else {
                        fixed[q as usize].unwrap_or_else(|| address.get(q))
                    }
                };
                for &(target, controls, phase) in &incident {
                    if controls.iter().flatten().all(|&q| bit_value(q)) {
                        *value *= phase[usize::from(bit_value(target))];
                    }
                }
            }
            let [a, b] = pair;
            let output = [(a + b) * FRAC_1_SQRT_2, (a - b) * FRAC_1_SQRT_2];
            marginal += weight * probability(output);
            for (seen, a) in present.iter_mut().zip(output) {
                *seen |= a != C::ZERO;
            }
            pairs.push(output);
        }
        fixed[wire as usize] = match present {
            [true, false] => Some(false),
            [false, true] => Some(true),
            [true, true] => None,
            _ => return None,
        };
        p[wire as usize] = fixed[wire as usize].map_or(marginal.clamp(0., 1.), f64::from);
        Some(Self {
            wire,
            neighbors,
            pairs,
        })
    }
    fn pair(&self, address: &B) -> [C; 2] {
        let mask = self
            .neighbors
            .iter()
            .enumerate()
            .fold(0usize, |m, (i, &q)| m | (usize::from(address.get(q)) << i));
        self.pairs[mask]
    }
}

impl MonomialReadout {
    pub fn workspace_bytes(&self) -> u64 {
        self.workspace
    }
    pub fn retained_bytes(&self) -> usize {
        size_of::<Self>()
            + self.source.0.capacity() * size_of::<[C; 2]>()
            + self.probabilities.capacity() * size_of::<f64>()
            + self.fixed.capacity() * size_of::<Option<bool>>()
            + self.map.actions.capacity() * size_of::<Action>()
            + self.interference.as_ref().map_or(0, |h| {
                h.neighbors.capacity() * size_of::<u32>() + h.pairs.capacity() * size_of::<[C; 2]>()
            })
    }
    pub fn wire_probabilities(&self) -> &[f64] {
        &self.probabilities
    }
    pub fn has_interference(&self) -> bool {
        self.interference.is_some()
    }

    fn value(&self, address: &B, phase_only: bool) -> Option<C> {
        let (source, mut value) = self.map.source_index_and_phase(address)?;
        let local = self
            .interference
            .as_ref()
            .map(|h| (h.wire as usize, h.pair(address)));
        for (q, &pair) in self.source.0.iter().enumerate() {
            let pair = local
                .filter(|(wire, _)| *wire == q)
                .map_or(pair, |(_, p)| p);
            let mut factor = pair[usize::from(source.bit(q as u64))];
            if phase_only && factor != C::ZERO {
                factor /= factor.re.abs().max(factor.im.abs());
                factor /= factor.norm();
            }
            value *= factor;
        }
        Some(value)
    }
    pub fn amplitude_wide(&self, address: &B) -> Option<C> {
        self.value(address, false)
    }
    pub fn reference_phase(&self) -> C {
        let phase = self.value(&self.basis_slice_wide().0, true).unwrap();
        phase / phase.norm()
    }

    pub fn basis_slice_wide(&self) -> (B, B) {
        let mut first = B::default();
        let mut varying = None;
        for (q, &bit) in self.fixed.iter().enumerate() {
            if bit == Some(true) {
                first.set_bit(q as u64, true);
            } else if bit.is_none() {
                varying.get_or_insert(q);
            }
        }
        if let Some(h) = &self.interference {
            let mut best = None;
            for (mask, &pair) in h.pairs.iter().enumerate() {
                let mut candidate = first.clone();
                for (i, &q) in h.neighbors.iter().enumerate() {
                    candidate.set_bit(q.into(), mask & (1 << i) != 0);
                }
                candidate.set_bit(h.wire.into(), pair[0] == C::ZERO);
                if best.as_ref().is_none_or(|a| &candidate < a) {
                    best = Some(candidate);
                }
            }
            first = best.unwrap();
        }
        (first, B::from(1u8) << varying.unwrap_or(0))
    }

    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<B> {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut samples = vec![B::default(); shots as usize];
        let mut draw = |address: &mut B, q: u32, p: f64| {
            if p == 1. || (p > 0. && rng.gen::<f64>() < p) {
                address.set_bit(q.into(), true);
            }
        };
        for (q, &p) in self.probabilities.iter().enumerate() {
            if self
                .interference
                .as_ref()
                .is_some_and(|h| h.wire as usize == q)
                || p == 0.
            {
                continue;
            }
            for address in &mut samples {
                draw(address, q as u32, p);
            }
        }
        if let Some(h) = &self.interference {
            for address in &mut samples {
                let p = probability(h.pair(address));
                draw(address, h.wire, p);
            }
        }
        samples
    }
}
