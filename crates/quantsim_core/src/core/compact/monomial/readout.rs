//! Computational-basis readout when a phase permutation preserves a product
//! distribution. Phases stay in the address map even when wires are entangled.
use super::{Action, Address, Circuit, Product, TerminalMonomialRemap, B, C};
use crate::core::types::Gate;
use rand::{rngs::StdRng, Rng, SeedableRng};
use smallvec::SmallVec;
use std::{f64::consts::FRAC_1_SQRT_2, mem::size_of};

// Store one local amplitude vector for each assignment of the neighboring
// phase bits. Both limits bound the cost of building a table during planning.
const MAX_H_WIRES: usize = 2;
type HadamardWires = SmallVec<[u32; MAX_H_WIRES]>;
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
            .field("terminal_h", &self.interference.as_ref().map(|h| &h.wires))
            .finish()
    }
}

struct Interference {
    wires: HadamardWires,
    neighbors: Vec<u32>,
    amplitudes: Vec<C>,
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

/// Collect complete, consecutive H-only columns, ignoring empty columns.
fn terminal_h(c: &Circuit, depth: usize) -> Option<(usize, HadamardWires)> {
    let mut wires = HadamardWires::new();
    let mut start = depth;
    for (i, column) in c.steps[..depth].iter().enumerate().rev() {
        if column.is_empty() {
            continue;
        }
        if column.len() > MAX_H_WIRES - wires.len()
            || !column
                .iter()
                .all(|op| op.id == Gate::H && op.matrix.is_none() && op.params.is_empty())
        {
            break;
        }
        for op in column {
            let &[q] = op.qubits.as_slice() else {
                return None;
            };
            if q as usize >= c.num_qubits || wires.contains(&q) {
                return None;
            }
            wires.push(q);
        }
        start = i;
        if wires.len() == MAX_H_WIRES {
            break;
        }
    }
    // Ascending order also makes the first nonzero local index the lowest
    // supported full-register address for each assignment of the neighbors.
    wires.sort_unstable();
    (!wires.is_empty()).then_some((start, wires))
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
        if let Some((_, wires)) = terminal_h(self, depth) {
            let entries = 1usize << (MAX_NEIGHBORS + wires.len());
            bytes = bytes.checked_add((entries * size_of::<C>()) as u64)?;
        }
        Some(bytes)
    }

    pub fn monomial_readout_prefix(&self, depth: usize) -> Option<MonomialReadout> {
        self.monomial_readout_with_budget(depth, u64::MAX)
    }

    /// Return a readout only after certifying independence of all output
    /// basis bits (or a bounded conditional table for terminal Hadamards).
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
            .terminal_monomial_remap(h.as_ref().map_or(depth, |(start, _)| *start))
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
            Some((_, wires)) => Some(Interference::build(
                wires,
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
        wires: HadamardWires,
        source: &Product,
        map: &mut TerminalMonomialRemap,
        p: &mut [f64],
        fixed: &mut [Option<bool>],
    ) -> Option<Self> {
        let mut neighbors = Vec::new();
        let mut incident = Vec::new();
        // Take each incident phase once, even if it touches both H wires.
        // All other diagonal factors multiply the transformed block unchanged.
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
            if controls
                .into_iter()
                .flatten()
                .chain([target])
                .any(|q| wires.contains(&q))
            {
                for q in controls.into_iter().flatten().chain([target]) {
                    if !wires.contains(&q) && fixed[q as usize].is_none() && !neighbors.contains(&q)
                    {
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
            !matches!(a, Action::Target { wire, controls, .. }
                if controls.iter().flatten().chain([wire]).any(|q| wires.contains(q)))
        });
        let width = 1 << wires.len();
        let mut amplitudes = vec![C::ONE; width << neighbors.len()];
        let mut marginals = [0.; MAX_H_WIRES];
        let mut present = [[false; 2]; MAX_H_WIRES];
        for (mask, row) in amplitudes.chunks_exact_mut(width).enumerate() {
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
            for (input, value) in row.iter_mut().enumerate() {
                for (i, &q) in wires.iter().enumerate() {
                    let bit = (input >> i) & 1;
                    address.set_bit(q.into(), bit == 1);
                    *value *= source.0[q as usize][bit];
                }
                let bit_value = |q: u32| fixed[q as usize].unwrap_or_else(|| address.get(q));
                for &(target, controls, phase) in &incident {
                    if controls.iter().flatten().all(|&q| bit_value(q)) {
                        *value *= phase[usize::from(bit_value(target))];
                    }
                }
            }
            for i in 0..wires.len() {
                let stride = 1 << i;
                for block in row.chunks_exact_mut(2 * stride) {
                    let (lo, hi) = block.split_at_mut(stride);
                    for (a, b) in lo.iter_mut().zip(hi) {
                        (*a, *b) = ((*a + *b) * FRAC_1_SQRT_2, (*a - *b) * FRAC_1_SQRT_2);
                    }
                }
            }
            let norm: f64 = row.iter().map(C::norm_sqr).sum();
            for (out, value) in row.iter().enumerate() {
                for i in 0..wires.len() {
                    let bit = (out >> i) & 1;
                    present[i][bit] |= *value != C::ZERO;
                    if bit == 1 {
                        marginals[i] += weight * (value.norm_sqr() / norm);
                    }
                }
            }
        }
        for (i, &q) in wires.iter().enumerate() {
            let bit = match present[i] {
                [true, false] => Some(false),
                [false, true] => Some(true),
                [true, true] => None,
                _ => return None,
            };
            fixed[q as usize] = bit;
            p[q as usize] = bit.map_or(marginals[i].clamp(0., 1.), f64::from);
        }
        Some(Self {
            wires,
            neighbors,
            amplitudes,
        })
    }

    fn mask(address: &B, wires: &[u32]) -> usize {
        wires
            .iter()
            .enumerate()
            .fold(0, |mask, (i, &q)| mask | (usize::from(address.get(q)) << i))
    }

    fn row(&self, address: &B) -> &[C] {
        let width = 1 << self.wires.len();
        let start = Self::mask(address, &self.neighbors) * width;
        &self.amplitudes[start..start + width]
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
                h.neighbors.capacity() * size_of::<u32>() + h.amplitudes.capacity() * size_of::<C>()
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
        for (q, &pair) in self.source.0.iter().enumerate() {
            let mut factor = if let Some(h) = self
                .interference
                .as_ref()
                .filter(|h| h.wires.contains(&(q as u32)))
            {
                if q as u32 != h.wires[0] {
                    continue;
                }
                h.row(address)[Interference::mask(address, &h.wires)]
            } else {
                pair[usize::from(source.bit(q as u64))]
            };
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
            for (mask, row) in h.amplitudes.chunks_exact(1 << h.wires.len()).enumerate() {
                let mut candidate = first.clone();
                for (i, &q) in h.neighbors.iter().enumerate() {
                    candidate.set_bit(q.into(), mask & (1 << i) != 0);
                }
                let out = row
                    .iter()
                    .position(|v| *v != C::ZERO)
                    .expect("normalized conditional state");
                for (i, &q) in h.wires.iter().enumerate() {
                    candidate.set_bit(q.into(), out & (1 << i) != 0);
                }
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
                .is_some_and(|h| h.wires.contains(&(q as u32)))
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
                // Condition each draw on the earlier measured H bits. Independent
                // draws from the two marginals would lose their correlations.
                let mut prefix = 0;
                for (i, &q) in h.wires.iter().enumerate() {
                    let mut masses = [0.; 2];
                    for (j, a) in h
                        .row(address)
                        .iter()
                        .skip(prefix)
                        .step_by(1 << i)
                        .enumerate()
                    {
                        masses[j & 1] += a.norm_sqr();
                    }
                    draw(address, q, masses[1] / (masses[0] + masses[1]));
                    prefix |= usize::from(address.get(q)) << i;
                }
            }
        }
        samples
    }
}
