//! After a dense join is declined, evolve the requested Z observable backward
//! through the subsequent gates and measure it on the last independent factors.
//! All nonzero Pauli coefficients are retained, including tiny molecular phases.
mod conserved;

use super::{z_eigenvalue, Factors, Gate, Operation, Param, WalkthroughReadout};
use quantsim_core::z_parity::{SignedZParity, ZParityGate};

#[derive(Clone, Copy, Debug)]
enum Action {
    X(u32),
    H(u32),
    CX(u32, u32),
    Swap(u32, u32),
    Phase(u32, f32),
    ControlledPhase(u32, u32, f32),
}

impl Action {
    fn from_op(op: &Operation, wires: usize) -> Option<Self> {
        if op.matrix.is_some()
            || op.evolution.is_some()
            || op.qubits.iter().any(|&q| q as usize >= wires)
            || (op.qubits.len() == 2 && op.qubits[0] == op.qubits[1])
        {
            return None;
        }
        match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
            (Gate::X, &[q], []) => Some(Self::X(q)),
            (Gate::H, &[q], []) => Some(Self::H(q)),
            (Gate::CX, &[a, b], []) => Some(Self::CX(a, b)),
            (Gate::SWAP, &[a, b], []) => Some(Self::Swap(a, b)),
            (Gate::ZPow, &[q], &[Param::Scalar(t)]) if t.is_finite() => Some(Self::Phase(q, t)),
            (Gate::CZPow, &[a, b], &[Param::Scalar(t)]) if t.is_finite() => {
                Some(Self::ControlledPhase(a, b, t))
            }
            _ => None,
        }
    }

    fn ends(self) -> (u32, u32) {
        match self {
            Self::X(q) | Self::H(q) | Self::Phase(q, _) => (q, q),
            Self::CX(a, b) | Self::Swap(a, b) | Self::ControlledPhase(a, b, _) => (a, b),
        }
    }
}

#[derive(Debug)]
pub(in super::super) struct Fallback {
    checkpoint: Factors,
    states: Vec<CheckpointState>,
    groups: Vec<Group>,
    owner: Vec<usize>,
    probabilities: Vec<Option<f64>>,
    skip_once: usize,
    invalid: bool,
}

#[derive(Debug, Default)]
struct Group {
    // Only the part after the last admitted dense checkpoint, for this group.
    suffix: Vec<Action>,
    touched: Vec<u32>,
    prefix: Option<Box<PrefixCache>>,
    previous: Option<Box<PrefixCache>>,
    sector: Option<Box<conserved::Cache>>,
    sector_declined: bool,
    has_controlled_phase: bool,
    checkpoint_bytes: usize,
}

// Every stored expectation is for this exact prefix of this group's gate log.
const PREFIX_STEPS: usize = 128;
#[derive(Debug)]
struct PrefixCache {
    steps: usize,
    entries: [(u64, f64); 128],
    probabilities: [f64; 32],
    // Target marginals immediately before the most recent primitive gates.
    before: [f64; 64],
    len: usize,
    next: usize,
    #[cfg(test)]
    hits: usize,
    #[cfg(test)]
    restored: usize,
}
impl PrefixCache {
    fn insert(&mut self, word: u64, expectation: f64) {
        self.entries[self.next] = (word, expectation);
        self.len = (self.len + 1).min(self.entries.len());
        self.next = (self.next + 1) % self.entries.len();
    }
    fn get(&mut self, word: u64) -> Option<f64> {
        let found = self.entries[..self.len]
            .iter()
            .find(|(key, _)| *key == word)?
            .1;
        #[cfg(test)]
        {
            self.hits += 1;
        }
        Some(found)
    }
}
impl Group {
    /// A CX maps a target Z to the product of the target and control Z.
    /// Pull this parity backward and reuse an earlier individual marginal
    /// only if its signed Z operator is identical on every possible input.
    fn reused_parity(&self, requested: u32, budget: u64) -> Option<(f64, u64)> {
        let cache = self.prefix.as_ref()?;
        let start = cache
            .steps
            .max(self.suffix.len().saturating_sub(cache.before.len()));
        // Each conjugation can add at most one control. Reserve that bound
        // once so the proof itself fits the same component workspace.
        let capacity = self.touched.len().min(1 + self.suffix.len() - start);
        let bytes = self.stored() + capacity * size_of::<u32>();
        if bytes as u64 > budget {
            return None;
        }
        let mut parity = SignedZParity::try_single_with_capacity(requested, capacity)?;
        for k in (start..self.suffix.len()).rev() {
            let gate = self.suffix[k];
            let action = match gate {
                Action::CX(c, t) => ZParityGate::ControlledFlip(c, t),
                Action::X(q) => ZParityGate::Flip(q),
                Action::Swap(a, b) => ZParityGate::Swap(a, b),
                Action::H(q) => ZParityGate::Mix(q),
                Action::Phase(..) | Action::ControlledPhase(..) => ZParityGate::Diagonal,
            };
            if !parity.pull(action) {
                break;
            }
            let (_, target) = gate.ends();
            let p = cache.before[k % cache.before.len()];
            if let Some((q, complement)) = parity.singleton() {
                if q == target && p.is_finite() {
                    return Some((if complement { 1. - p } else { p }, bytes as u64));
                }
            }
        }
        None
    }
    fn stored(&self) -> usize {
        self.checkpoint_bytes
            + self.sector.as_ref().map_or(0, |s| s.bytes())
            + self.suffix.capacity() * size_of::<Action>()
            + self.touched.capacity() * size_of::<u32>()
            + (usize::from(self.prefix.is_some()) + usize::from(self.previous.is_some()))
                * size_of::<PrefixCache>()
    }
}

impl Fallback {
    pub(in super::super) fn new(mut checkpoint: Factors) -> Self {
        let states: Vec<_> = std::mem::take(&mut checkpoint.banks)
            .into_iter()
            .map(|bank| CheckpointState::new(bank.amplitudes, checkpoint.budget))
            .collect();
        Self {
            skip_once: checkpoint.applied_before_decline,
            probabilities: checkpoint.probabilities.clone(),
            groups: states
                .iter()
                .map(|bank| Group {
                    checkpoint_bytes: bank.bytes(),
                    ..Default::default()
                })
                .collect(),
            owner: checkpoint.locations.iter().map(|&(bank, _)| bank).collect(),
            checkpoint,
            states,
            invalid: false,
        }
    }

    pub(in super::super) fn advance(&mut self, column: &[Operation]) -> WalkthroughReadout {
        let mut required = self.checkpoint.peak_bytes;
        let skip = std::mem::take(&mut self.skip_once);
        self.checkpoint.column += 1;
        for wire in column.iter().flat_map(|op| &op.qubits) {
            if let Some(stamp) = self.checkpoint.used_column.get_mut(*wire as usize) {
                if *stamp != self.checkpoint.column {
                    *stamp = self.checkpoint.column;
                    continue;
                }
            }
            self.invalid = true;
            break;
        }
        for op in column.iter().skip(skip) {
            if self.invalid {
                break;
            }
            let Some(gate) = Action::from_op(op, self.probabilities.len()) else {
                self.invalid = true;
                break;
            };
            match self.record(gate) {
                Ok(peak) => required = required.max(peak),
                Err(charge) => {
                    required = required.max(charge);
                    // Disjoint groups retain their probabilities when another fails.
                    let (a, b) = gate.ends();
                    let affected = [self.owner[a as usize], self.owner[b as usize]];
                    for (p, owner) in self.probabilities.iter_mut().zip(&self.owner) {
                        if affected.contains(owner) {
                            *p = None;
                        }
                    }
                    continue;
                }
            }
            // Local operations preserve every other wire's reduced state.
            match gate {
                Action::X(q) => {
                    self.probabilities[q as usize] = self.probabilities[q as usize].map(|v| 1. - v)
                }
                Action::Swap(a, b) => self.probabilities.swap(a as usize, b as usize),
                Action::H(q) | Action::CX(_, q) => match self.probability(q) {
                    Ok((p, charge)) => {
                        self.probabilities[q as usize] = Some(p);
                        required = required.max(charge);
                    }
                    Err(bytes) => {
                        self.probabilities[q as usize] = None;
                        required = required.max(bytes);
                    }
                },
                Action::Phase(..) | Action::ControlledPhase(..) => {}
            }
        }
        if self.invalid {
            self.probabilities.fill(None);
        }
        WalkthroughReadout {
            wire_one: self.probabilities.clone(),
            budget_bytes: self.checkpoint.budget,
            required_bytes: Some(required),
            ..Default::default()
        }
    }

    fn record(&mut self, gate: Action) -> Result<u64, u64> {
        let (a, b) = gate.ends();
        let (mut root, mut other) = (self.owner[a as usize], self.owner[b as usize]);
        if self.groups[root].suffix.len() < self.groups[other].suffix.len() {
            std::mem::swap(&mut root, &mut other);
        }
        if root != other {
            self.groups[root].sector = None;
            self.groups[other].sector = None;
            self.groups[root].sector_declined = false;
        }
        let base = &self.groups[root];
        let incoming = (root != other).then(|| &self.groups[other]);
        let extra = 1 + incoming.map_or(0, |g| g.suffix.len());
        let mut fixed = base.stored() + incoming.map_or(0, Group::stored);
        let len = base.suffix.len() + extra;
        let mut reserve = 0;
        // Reserve a small block of actions. Limit the temporary reallocation
        // (old and new storage) before allocating either buffer.
        if len > base.suffix.capacity() {
            let room =
                (self.checkpoint.budget as usize).saturating_sub(fixed) / size_of::<Action>();
            let preferred = (len + base.suffix.len().min(128)).min(room);
            let capacity = preferred.max(len);
            fixed += capacity * size_of::<Action>();
            reserve = capacity - base.suffix.len();
        }
        let mut touched = base.touched.len() + incoming.map_or(0, |g| g.touched.len());
        for (i, q) in [a, b].into_iter().enumerate() {
            if i == 1 && a == b {
                continue;
            }
            if !base.touched.contains(&q) && !incoming.is_some_and(|g| g.touched.contains(&q)) {
                touched += 1;
            }
        }
        if touched > base.touched.capacity() {
            fixed += touched * size_of::<u32>();
        }
        if fixed as u64 > self.checkpoint.budget {
            if self.groups[root].sector.take().is_some()
                || self.groups[root].previous.take().is_some()
                || self.groups[other].previous.take().is_some()
                || self.groups[root].prefix.take().is_some()
                || self.groups[other].prefix.take().is_some()
            {
                return self.record(gate);
            }
            return Err(fixed as u64);
        }
        let group = &mut self.groups[root];
        group
            .suffix
            .try_reserve_exact(reserve)
            .map_err(|_| fixed as u64)?;
        group
            .touched
            .try_reserve_exact(touched - group.touched.len())
            .map_err(|_| fixed as u64)?;
        let incoming = if root != other {
            std::mem::take(&mut self.groups[other])
        } else {
            Group::default()
        };
        let group = &mut self.groups[root];
        if root != other {
            // These histories preceded the first operation between disjoint groups.
            group.prefix = None;
            group.previous = None;
            group.suffix.extend(incoming.suffix);
            group.touched.extend(incoming.touched);
            group.checkpoint_bytes += incoming.checkpoint_bytes;
            group.has_controlled_phase |= incoming.has_controlled_phase;
            for owner in &mut self.owner {
                if *owner == other {
                    *owner = root;
                }
            }
        }
        for q in [a, b] {
            if !group.touched.contains(&q) {
                group.touched.push(q);
            }
        }
        if !group.suffix.is_empty() && group.suffix.len().is_multiple_of(PREFIX_STEPS) {
            group.previous = group.prefix.take();
            if group.stored() + size_of::<PrefixCache>() > self.checkpoint.budget as usize {
                group.previous = None;
            }
            if group.touched.len() <= 32
                && group.stored() + size_of::<PrefixCache>() <= self.checkpoint.budget as usize
            {
                let mut cache = Box::new(PrefixCache {
                    steps: group.suffix.len(),
                    entries: [(0, 0.); 128],
                    probabilities: [f64::NAN; 32],
                    before: [f64::NAN; 64],
                    len: 0,
                    next: 0,
                    #[cfg(test)]
                    hits: 0,
                    #[cfg(test)]
                    restored: 0,
                });
                for (i, &q) in group.touched.iter().enumerate() {
                    if let Some(p) = self.probabilities[q as usize] {
                        cache.probabilities[i] = p;
                    }
                }
                group.prefix = Some(cache);
            }
        }
        if let Some(cache) = group.prefix.as_mut() {
            cache.before[group.suffix.len() % cache.before.len()] =
                self.probabilities[b as usize].unwrap_or(f64::NAN);
        }
        group.suffix.push(gate);
        group.has_controlled_phase |= matches!(gate, Action::ControlledPhase(..));
        Ok(fixed.max(group.stored()) as u64)
    }

    fn probability(&mut self, requested: u32) -> Result<(f64, u64), u64> {
        let idx = self.owner[requested as usize];
        let group = &self.groups[idx];
        if matches!(group.suffix.last(),Some(Action::CX(_, target)) if *target==requested) {
            if let Some(readout) = group.reused_parity(requested, self.checkpoint.budget) {
                return Ok(readout);
            }
        }
        // The forward representation becomes worthwhile once reverse queries
        // span a retained interval. An ineligible cache never restricts the
        // ordinary planner's budget or discards its coherent checkpoint.
        if group.has_controlled_phase
            && !group.sector_declined
            && group.suffix.len() >= PREFIX_STEPS
        {
            let mut cache = self.groups[idx].sector.take();
            for _ in 0..2 {
                if cache.is_none() {
                    cache = conserved::Cache::build(self, idx);
                }
                let Some(mut candidate) = cache.take() else {
                    break;
                };
                let group = &mut self.groups[idx];
                if let Some(p) = candidate.probability(&group.suffix, requested) {
                    group.sector = Some(candidate);
                    return Ok((p, group.stored() as u64));
                }
                // A rotation can enlarge the affine span. Drop the old tensor
                // before attempting a freshly sized construction.
            }
            self.groups[idx].sector_declined = true;
        }
        let mut current = self.groups[idx].prefix.take();
        let mut result = self.probability_at(requested, current.as_deref_mut());
        if result.is_ok() {
            self.groups[idx].prefix = current;
            return result;
        }
        // A new boundary may expose a more expensive prefix observable.
        // An older successful decomposition remains valid on this same log.
        if let Some(mut older) = self.groups[idx].previous.take() {
            drop(current);
            result = self.probability_at(requested, Some(&mut older));
            if result.is_ok() {
                // Older cache has a different history of prior target probabilities.
                older.before.fill(f64::NAN);
                self.groups[idx].prefix = Some(older);
                return result;
            }
        } else if current.is_none() {
            return result;
        } else {
            drop(current);
        }
        self.probability_at(requested, None)
    }

    fn probability_at(
        &self,
        requested: u32,
        cache: Option<&mut PrefixCache>,
    ) -> Result<(f64, u64), u64> {
        let group = &self.groups[self.owner[requested as usize]];
        let wires = &group.touched;
        // Bound all arrays before construction; traversing the per-group log
        // in reverse requires no second copy of the causal circuit.
        let fixed = group.stored()
            + usize::from(cache.is_some()) * size_of::<PrefixCache>()
            + wires.len() * (size_of::<usize>() + size_of::<(usize, usize)>() * 2);
        let mut sum = PauliSum::z(wires.len(), fixed as u64, self.checkpoint.budget)?;
        let slot = |q| wires.iter().position(|&w| w == q).unwrap();
        sum.terms[0].word.swap(0, slot(requested));
        let mut banks = Vec::with_capacity(wires.len());
        for &q in wires {
            let (bank, _) = self.checkpoint.locations[q as usize];
            if !banks.contains(&bank) {
                banks.push(bank);
            }
        }
        // Contract the cheapest factors first. An exact zero then avoids a
        // larger dense contraction for the same product observable.
        banks.sort_unstable_by_key(|&bank| self.states[bank].amplitudes.len());
        let locations: Vec<_> = wires
            .iter()
            .map(|&q| {
                let (bank, bit) = self.checkpoint.locations[q as usize];
                let local = banks.iter().position(|&b| b == bank).unwrap();
                (local, 1usize << bit)
            })
            .collect();
        let contract = |sum: PauliSum| self.contract(sum, wires, &banks, &locations);
        let (expectation, peak) = if let Some(cache) = cache.filter(|_| wires.len() <= 32) {
            let (prefix, tail) = group.suffix.split_at(cache.steps);
            let unbranched = sum.pull(tail, wires)?;
            // If the whole intervening unitary restores ±Z, its original
            // marginal can be returned directly, preserving small P(1) too.
            if let [only] = sum.terms.as_slice() {
                let key = only.word.key();
                if unbranched
                    && key.count_ones() == 1
                    && key.trailing_zeros() % 2 == 1
                    && only.weight.abs() == 1.
                {
                    let p = cache.probabilities[key.trailing_zeros() as usize / 2];
                    if p.is_finite() {
                        #[cfg(test)]
                        {
                            cache.restored += 1;
                        }
                        return Ok((if only.weight == 1. { p } else { 1. - p }, sum.peak));
                    }
                }
            }
            let mut peak = sum.peak;
            let mut expectation = 0.;
            let resident = sum.terms.capacity() * size_of::<Term>()
                + sum.terms.len() * wires.len().div_ceil(4);
            let fixed = (fixed + resident) as u64;
            for t in &sum.terms {
                let key = t.word.key();
                let value = if let Some(v) = cache.get(key) {
                    v
                } else {
                    let mut inner = PauliSum::z(wires.len(), fixed, self.checkpoint.budget)?;
                    inner.terms[0].word.0.copy_from_slice(&t.word.0);
                    inner.pull(prefix, wires)?;
                    let (value, charge) = contract(inner);
                    peak = peak.max(charge);
                    cache.insert(key, value);
                    value
                };
                expectation += t.weight * value;
            }
            (expectation, peak)
        } else {
            sum.pull(&group.suffix, wires)?;
            contract(sum)
        };
        Ok((((1. - expectation) * 0.5).clamp(0., 1.), peak))
    }
    fn contract(
        &self,
        mut sum: PauliSum,
        wires: &[u32],
        banks: &[usize],
        locations: &[(usize, usize)],
    ) -> (f64, u64) {
        let mut expectation = 0.;
        let mut masks = vec![(0usize, 0usize); banks.len()];
        // The expansion is complete. Spend only unused contraction memory
        // on repeated dense factor expectations; an empty cache works too.
        let used = sum.fixed as usize
            + sum.terms.capacity() * size_of::<Term>()
            + sum.terms.len() * wires.len().div_ceil(4);
        let slots = ((self.checkpoint.budget as usize).saturating_sub(used)
            / size_of::<MemoEntry>())
        .min(sum.terms.len())
        .min(2048);
        let mut memo = vec![MemoEntry::default(); slots];
        sum.peak = sum.peak.max((used + slots * size_of::<MemoEntry>()) as u64);
        for term in sum.terms {
            masks.fill((0, 0));
            for (site, &(bank, bit)) in locations.iter().enumerate() {
                let p = term.word.get(site);
                if p & 1 != 0 {
                    masks[bank].0 |= bit;
                }
                if p & 2 != 0 {
                    masks[bank].1 |= bit;
                }
            }
            let mut contribution = term.weight;
            for (&idx, &(x, z)) in banks.iter().zip(&masks) {
                if x | z != 0 {
                    let factor = &self.states[idx];
                    contribution *= if factor.amplitudes.len() <= 32 || memo.is_empty() {
                        factor.pauli_expectation(x, z)
                    } else {
                        let key = (idx, x, z);
                        let hash = (x as u64).wrapping_mul(0x9e3779b97f4a7c15)
                            ^ (z as u64).wrapping_mul(0xd6e8feb86659fd93)
                            ^ idx as u64;
                        let slot = (hash ^ (hash >> 32)) as usize % memo.len();
                        let entry = &mut memo[slot];
                        if entry.key != key {
                            *entry = MemoEntry {
                                key,
                                value: factor.pauli_expectation(x, z),
                            };
                        }
                        entry.value
                    };
                    if contribution == 0. {
                        break;
                    }
                }
            }
            expectation += contribution;
        }
        (expectation, sum.peak)
    }
}

// The default identity key is never looked up.
#[derive(Default, Clone)]
struct MemoEntry {
    key: (usize, usize, usize),
    value: f64,
}

#[derive(Debug)]
struct CheckpointState {
    amplitudes: Vec<super::Complex<f64>>,
    // Empty for dense storage. A block indexes 64 original basis addresses.
    blocks: Vec<OccupiedBlock>,
}

#[derive(Debug)]
struct OccupiedBlock {
    mask: u64,
    first: usize,
}

impl CheckpointState {
    fn new(amplitudes: Vec<super::Complex<f64>>, budget: u64) -> Self {
        let dense = Self {
            amplitudes,
            blocks: Vec::new(),
        };
        let present = |v: &super::Complex<f64>| v.re != 0. || v.im != 0.;
        let count = dense.amplitudes.iter().filter(|a| present(a)).count();
        let blocks = dense.amplitudes.len().div_ceil(64);
        let bytes = count * size_of::<super::Complex<f64>>() + blocks * size_of::<OccupiedBlock>();
        // The dense input and sparse output coexist while encoding.
        if bytes >= dense.bytes() || (bytes + dense.bytes()) as u64 > budget {
            return dense;
        }
        let mut sparse = Self {
            amplitudes: Vec::new(),
            blocks: Vec::new(),
        };
        if sparse.amplitudes.try_reserve_exact(count).is_err()
            || sparse.blocks.try_reserve_exact(blocks).is_err()
        {
            return dense;
        }
        for chunk in dense.amplitudes.chunks(64) {
            let mut block = OccupiedBlock {
                mask: 0,
                first: sparse.amplitudes.len(),
            };
            for (bit, &amp) in chunk.iter().enumerate() {
                if present(&amp) {
                    sparse.amplitudes.push(amp);
                    block.mask |= 1 << bit;
                }
            }
            sparse.blocks.push(block);
        }
        sparse
    }

    fn bytes(&self) -> usize {
        self.amplitudes.capacity() * size_of::<super::Complex<f64>>()
            + self.blocks.capacity() * size_of::<OccupiedBlock>()
    }

    fn pauli_expectation(&self, x: usize, z: usize) -> f64 {
        let phase = (x & z).count_ones() % 4;
        let mut result = 0.;
        let mut add = |i: usize, a: super::Complex<f64>, b: super::Complex<f64>| {
            let product = b.conj() * a;
            let value = match phase {
                0 => product.re,
                1 => -product.im,
                2 => -product.re,
                _ => product.im,
            };
            result += if (i & z).count_ones().is_multiple_of(2) {
                value
            } else {
                -value
            };
        };
        if self.blocks.is_empty() {
            for (i, &a) in self.amplitudes.iter().enumerate() {
                add(i, a, self.amplitudes[i ^ x]);
            }
        } else {
            for (base, block) in self.blocks.iter().enumerate() {
                let mut mask = block.mask;
                let mut rank = block.first;
                while mask != 0 {
                    let i = base * 64 + mask.trailing_zeros() as usize;
                    let j = i ^ x;
                    let partner = &self.blocks[j / 64];
                    let bit = 1u64 << (j % 64);
                    if partner.mask & bit != 0 {
                        let other =
                            partner.first + (partner.mask & (bit - 1)).count_ones() as usize;
                        add(i, self.amplitudes[rank], self.amplitudes[other]);
                    }
                    mask &= mask - 1;
                    rank += 1;
                }
            }
        }
        result
    }
}

/// Each site stores its X and Z bits together; four Pauli letters fit in a byte.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
struct PauliWord(Box<[u8]>);

impl PauliWord {
    fn key(&self) -> u64 {
        let mut packed = [0; 8];
        packed[..self.0.len()].copy_from_slice(&self.0);
        u64::from_le_bytes(packed)
    }

    fn get(&self, site: usize) -> u8 {
        (self.0[site / 4] >> (2 * (site % 4))) & 3
    }

    fn set(&mut self, site: usize, letter: u8) {
        let shift = 2 * (site % 4);
        let byte = &mut self.0[site / 4];
        *byte = (*byte & !(3 << shift)) | (letter << shift);
    }

    fn swap(&mut self, a: usize, b: usize) {
        let (left, right) = (self.get(a), self.get(b));
        self.set(a, right);
        self.set(b, left);
    }
}

struct Term {
    word: PauliWord,
    weight: f64,
}

struct PauliSum {
    terms: Vec<Term>,
    fixed: u64,
    budget: u64,
    peak: u64,
}

impl PauliSum {
    fn pull(&mut self, gates: &[Action], wires: &[u32]) -> Result<bool, u64> {
        // A signed Pauli remains an algebraic identity only while no rotation
        // splits it. A later floating-point cancellation cannot certify reuse.
        let mut unbranched = self.terms.len() == 1;
        let slot = |q| wires.iter().position(|&w| w == q).unwrap();
        for &gate in gates.iter().rev() {
            match gate {
                Action::X(q) => {
                    let i = slot(q);
                    for t in &mut self.terms {
                        if t.word.get(i) & 2 != 0 {
                            t.weight = -t.weight;
                        }
                    }
                }
                Action::H(q) => {
                    let i = slot(q);
                    for t in &mut self.terms {
                        let next = match t.word.get(i) {
                            1 => 2,
                            2 => 1,
                            3 => {
                                t.weight = -t.weight;
                                3
                            }
                            other => other,
                        };
                        t.word.set(i, next);
                    }
                }
                Action::Swap(a, b) => {
                    let (i, j) = (slot(a), slot(b));
                    for t in &mut self.terms {
                        t.word.swap(i, j);
                    }
                }
                Action::CX(a, b) => {
                    let (i, j) = (slot(a), slot(b));
                    for t in &mut self.terms {
                        let (c, d) = (t.word.get(i), t.word.get(j));
                        if c & 1 != 0 && d & 2 != 0 && ((d & 1) == (c >> 1)) {
                            t.weight = -t.weight;
                        }
                        t.word.set(i, c ^ (d & 2));
                        t.word.set(j, d ^ (c & 1));
                    }
                }
                Action::Phase(a, t) => {
                    self.rotate(&[slot(a)], f64::from(t))?;
                    unbranched &= self.terms.len() == 1;
                }
                Action::ControlledPhase(a, b, t) => {
                    let (i, j) = (slot(a), slot(b));
                    // diag(1,1,1,e^it) is three commuting Z, Z and ZZ rotations
                    // with half angles, up to an unobservable scalar.
                    let half = f64::from(t) / 2.;
                    for sites in [&[i][..], &[j][..], &[i, j][..]] {
                        self.rotate(sites, if sites.len() == 1 { half } else { -half })?;
                        unbranched &= self.terms.len() == 1;
                    }
                }
            }
        }
        Ok(unbranched)
    }

    fn z(width: usize, fixed: u64, budget: u64) -> Result<Self, u64> {
        let bytes = width.div_ceil(4);
        let peak = fixed + (bytes + size_of::<Term>()) as u64;
        if peak > budget {
            return Err(peak);
        }
        let mut word = PauliWord(vec![0; bytes].into_boxed_slice());
        word.set(0, 2);
        Ok(Self {
            terms: vec![Term { word, weight: 1. }],
            fixed,
            budget,
            peak,
        })
    }

    fn rotate(&mut self, sites: &[usize], turns: f64) -> Result<(), u64> {
        let phase = z_eigenvalue(turns);
        let flipped = |t: &Term| sites.iter().filter(|&&s| t.word.get(s) & 1 != 0).count() % 2 == 1;
        let before = self.terms.len();
        let branches = if phase.re != 0. && phase.im != 0. {
            self.terms.iter().filter(|t| flipped(t)).count()
        } else {
            0
        };
        let after = before + branches;
        let capacity = self.terms.capacity();
        let new_capacity = capacity.max(after);
        let words = after * self.terms[0].word.0.len();
        // Count old and new vector headers during reallocation. Boxed words
        // remain in place until their own duplicate terms are merged.
        let headers = new_capacity + if after > capacity { capacity } else { 0 };
        let charge = self.fixed + (words + headers * size_of::<Term>()) as u64;
        if charge > self.budget {
            if branches > 0 {
                return self.rotate_pairs(sites, phase.re, phase.im);
            }
            return Err(charge);
        }
        self.peak = self.peak.max(charge);
        self.terms.try_reserve_exact(branches).map_err(|_| charge)?;
        for k in 0..before {
            if phase.im == 0. {
                if flipped(&self.terms[k]) {
                    self.terms[k].weight *= phase.re;
                }
                continue;
            }
            if !flipped(&self.terms[k]) {
                continue;
            }
            let t = &mut self.terms[k];
            // i P W, with P a Z string; exactly one site anticommutes.
            let sign = if sites.iter().any(|&s| t.word.get(s) == 1) {
                -1.
            } else {
                1.
            };
            let rotated = t.weight * phase.im * sign;
            if phase.re == 0. {
                for &s in sites {
                    t.word.set(s, t.word.get(s) ^ 2);
                }
                t.weight = rotated;
            } else {
                let mut word = t.word.clone();
                for &s in sites {
                    word.set(s, word.get(s) ^ 2);
                }
                t.weight *= phase.re;
                self.terms.push(Term {
                    word,
                    weight: rotated,
                });
            }
        }
        if branches != 0 {
            self.terms.sort_unstable_by(|a, b| a.word.cmp(&b.word));
            self.terms.dedup_by(|b, a| {
                if b.word == a.word {
                    a.weight += b.weight;
                    true
                } else {
                    false
                }
            });
            self.terms.retain(|t| t.weight != 0.);
        }
        Ok(())
    }
    /// When the temporary expansion will not fit, rotate each occupied pair
    /// directly. Every anticommuting word W has a unique partner Z_sites * W,
    /// up to phase, and their real weights form a two-dimensional rotation.
    fn rotate_pairs(&mut self, sites: &[usize], cos: f64, sin: f64) -> Result<(), u64> {
        use std::cmp::Ordering;

        // Choose the member with the pivot Z bit clear as the pair key.
        // This virtual canonicalization requires no copied words or index.
        let pivot = sites[0];
        let compare = |a: &PauliWord, b: &PauliWord| {
            let af = a.get(pivot) & 2 != 0;
            let bf = b.get(pivot) & 2 != 0;
            for (i, (&a, &b)) in a.0.iter().zip(&*b.0).enumerate() {
                let mut mask = 0;
                for &site in sites {
                    if site / 4 == i {
                        mask ^= 2 << (2 * (site % 4));
                    }
                }
                let order = (a ^ if af { mask } else { 0 }).cmp(&(b ^ if bf { mask } else { 0 }));
                if order != Ordering::Equal {
                    return order;
                }
            }
            Ordering::Equal
        };
        self.terms
            .sort_unstable_by(|a, b| compare(&a.word, &b.word));
        let before = self.terms.len();
        let anticommutes =
            |word: &PauliWord| sites.iter().filter(|&&s| word.get(s) & 1 != 0).count() % 2 == 1;
        let paired = |terms: &[Term], k: usize| {
            k + 1 < before && compare(&terms[k].word, &terms[k + 1].word) == Ordering::Equal
        };
        let mut missing = 0;
        let mut k = 0;
        while k < before {
            if paired(&self.terms, k) {
                k += 2;
            } else {
                missing += usize::from(anticommutes(&self.terms[k].word));
                k += 1;
            }
        }

        let after = before + missing;
        let old = self.terms.capacity();
        let capacity = old.max(after);
        let bytes = self.terms[0].word.0.len();
        let resident = capacity * size_of::<Term>() + after * bytes;
        // During reserve the old headers have not been released, but newly
        // cloned words do not exist yet. Either phase may be the actual peak.
        let growth = if after > old {
            (old + capacity) * size_of::<Term>() + before * bytes
        } else {
            0
        };
        let charge = self.fixed + resident.max(growth) as u64;
        if charge > self.budget {
            return Err(charge);
        }
        self.terms.try_reserve_exact(missing).map_err(|_| charge)?;
        self.peak = self.peak.max(charge);
        let mut k = 0;
        while k < before {
            if !anticommutes(&self.terms[k].word) {
                k += 1;
                continue;
            }
            let sign = if sites.iter().any(|&s| self.terms[k].word.get(s) == 1) {
                -1.
            } else {
                1.
            };
            let a = self.terms[k].weight;
            if paired(&self.terms, k) {
                let b = self.terms[k + 1].weight;
                self.terms[k].weight = cos * a - sign * sin * b;
                self.terms[k + 1].weight = cos * b + sign * sin * a;
                k += 2;
            } else {
                let mut word = self.terms[k].word.clone();
                for &s in sites {
                    word.set(s, word.get(s) ^ 2);
                }
                self.terms[k].weight = cos * a;
                self.terms.push(Term {
                    word,
                    weight: sign * sin * a,
                });
                k += 1;
            }
        }
        self.terms.retain(|t| t.weight != 0.);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::handlers::simulation_handler::budget_walkthrough;
    use quantsim_core::{circuit::Circuit, types::QubitPrep};

    #[test]
    fn pauli_suffix_matches_dense_with_non_clifford_phases_and_y_signs() {
        let mut c = Circuit::new(8);
        c.initial_preps = vec![
            Some(QubitPrep::Plus),
            Some(QubitPrep::One),
            Some(QubitPrep::Minus),
            None,
            Some(QubitPrep::Plus),
        ];
        let op =
            |id, wires: &[u32], par: &[f32]| vec![Operation::new(id, wires.to_vec(), par.to_vec())];
        c.steps = vec![
            op(Gate::CX, &[0, 5], &[]),
            op(Gate::CZPow, &[0, 6], &[0.21]),
            op(Gate::CX, &[0, 7], &[]),
            op(Gate::CX, &[1, 0], &[]),
            op(Gate::ZPow, &[0], &[0.25]),
            op(Gate::CZPow, &[0, 2], &[0.37]),
            op(Gate::H, &[0], &[]),
            op(Gate::CX, &[0, 4], &[]),
            op(Gate::H, &[1], &[]),
            op(Gate::SWAP, &[1, 3], &[]),
            op(Gate::CZPow, &[3, 0], &[-0.3]),
            op(Gate::CX, &[4, 0], &[]),
            op(Gate::ZPow, &[2], &[-0.5]),
            op(Gate::H, &[3], &[]),
            op(Gate::H, &[2], &[]),
            op(Gate::CZPow, &[2, 4], &[-0.32]),
            op(Gate::X, &[1], &[]),
            op(Gate::CX, &[4, 3], &[]),
            op(Gate::H, &[4], &[]),
        ];
        let mut checkpoint = Factors::new(&c, 1 << 20).unwrap();
        for ops in &c.steps[..7] {
            assert!(checkpoint.advance(ops));
        }
        let mut fallback = Fallback::new(checkpoint);
        for col in 7..c.steps.len() {
            let read = fallback.advance(&c.steps[col]);
            let (expected, _) = budget_walkthrough::run(&c, col + 1, 1 << 20, None).unwrap();
            for (p, e) in read.wire_one.iter().zip(expected.wire_one) {
                assert!(
                    (p.unwrap() - e.unwrap()).abs() < 2e-6,
                    "column {}: {:?} vs {:?}",
                    col + 1,
                    p,
                    e
                );
            }
        }
    }
    #[test]
    fn successful_gate_before_a_declined_join_is_not_applied_twice() {
        let mut circuit = Circuit::new(6);
        let mut factors = Factors::new(&circuit, 768).unwrap();
        for q in 1..4 {
            let col = vec![Operation::new(Gate::CX, vec![0, q], vec![])];
            assert!(factors.advance(&col));
            circuit.steps.push(col);
        }
        // The X on q5 succeeds before the two factors q0 and q4 decline their join.
        let boundary = vec![
            Operation::new(Gate::X, vec![5], vec![]),
            Operation::new(Gate::CX, vec![0, 4], vec![]),
        ];
        assert!(!factors.advance(&boundary));
        let mut fallback = Fallback::new(factors);
        let readout = fallback.advance(&boundary);
        assert_eq!(readout.wire_one[5], Some(1.));
        assert_eq!(readout.wire_one[4], Some(0.));
    }

    #[test]
    fn in_place_pairs_match_expansion_with_missing_and_commuting_partners() {
        let make_sum = || PauliSum {
            terms: (0..=255u8)
                .filter(|key| key % 3 != 0)
                .map(|key| Term {
                    word: PauliWord(vec![key].into_boxed_slice()),
                    weight: f64::from(key).sin(),
                })
                .collect(),
            budget: 1 << 20,
            fixed: 0,
            peak: 0,
        };
        for sites in [&[1usize][..], &[0, 3]] {
            let (mut ordinary, mut paired) = (make_sum(), make_sum());
            let phase = z_eigenvalue(0.37);
            ordinary.rotate(sites, 0.37).unwrap();
            paired.rotate_pairs(sites, phase.re, phase.im).unwrap();
            ordinary.terms.sort_unstable_by(|a, b| a.word.cmp(&b.word));
            paired.terms.sort_unstable_by(|a, b| a.word.cmp(&b.word));
            assert_eq!(ordinary.terms.len(), paired.terms.len());
            for (a, b) in ordinary.terms.iter().zip(paired.terms) {
                assert!(a.word == b.word && (a.weight - b.weight).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn dense_pair_and_sparse_partner_respect_exact_workspace() {
        // ZZ rotation: X⊗I and Y⊗Z form a pair, spanning two packed bytes.
        let word = |a, b| {
            let mut w = PauliWord(vec![0; 2].into_boxed_slice());
            w.set(0, a);
            w.set(5, b);
            w
        };
        let resident = 2 * (size_of::<Term>() + 2) as u64;
        let mut sum = PauliSum {
            terms: vec![
                Term {
                    word: word(1, 0),
                    weight: 2.,
                },
                Term {
                    word: word(3, 2),
                    weight: 3.,
                },
            ],
            fixed: 0,
            budget: resident,
            peak: 0,
        };
        sum.rotate(&[0, 5], 0.25).unwrap();
        assert_eq!(sum.terms.len(), 2);
        assert_eq!(sum.peak, resident);
        for t in &sum.terms {
            let expected = if t.word.get(0) == 1 { 5. } else { 1. };
            assert!((t.weight - expected * std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-14);
        }

        // A missing partner really needs space; refusal must preserve the word.
        let growth = (3 * size_of::<Term>() + 2) as u64;
        let mut sparse = PauliSum {
            terms: vec![Term {
                word: word(1, 0),
                weight: 1.,
            }],
            fixed: 0,
            budget: growth - 1,
            peak: 0,
        };
        assert_eq!(sparse.rotate(&[0, 5], 0.25), Err(growth));
        assert_eq!(sparse.terms.len(), 1);
        assert_eq!(sparse.terms[0].weight, 1.);
        sparse.budget = growth;
        sparse.rotate(&[0, 5], 0.25).unwrap();
        assert_eq!(sparse.peak, growth);
        assert_eq!(sparse.terms.len(), 2);
        assert!((sparse.terms[1].weight + std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-14);
    }

    #[test]
    fn cnot_parity_reuses_the_saved_marginal_only_after_a_proved_undo() {
        let op = |id, wires: &[u32], params: &[f32]| {
            vec![Operation::new(id, wires.to_vec(), params.to_vec())]
        };
        for (middle, last_control, expected, reusable) in [
            (op(Gate::CZPow, &[0, 1], &[0.37]), 0, 1., true),
            (op(Gate::X, &[1], &[]), 0, 0., true),
            (op(Gate::H, &[0], &[]), 0, 0.5, false),
            (op(Gate::CZPow, &[0, 1], &[0.37]), 2, 0.5, false),
        ] {
            let mut c = Circuit::new(3);
            c.initial_preps = vec![
                Some(QubitPrep::Plus),
                Some(QubitPrep::One),
                Some(QubitPrep::One),
            ];
            let mut f = Fallback::new(Factors::new(&c, 1 << 20).unwrap());
            for k in 0..PREFIX_STEPS {
                f.advance(&op(
                    Gate::CZPow,
                    &[if k % 2 == 0 { 0 } else { 2 }, 1],
                    &[0.],
                ));
            }
            f.advance(&op(Gate::CX, &[0, 1], &[]));
            f.advance(&middle);
            let readout = f.advance(&op(Gate::CX, &[last_control, 1], &[]));
            assert!((readout.wire_one[1].unwrap() - expected).abs() < 1e-14);
            assert_eq!(
                f.groups[f.owner[1]].reused_parity(1, 1 << 20).is_some(),
                reusable
            );
        }
    }

    #[test]
    fn repeated_observables_reuse_the_same_prefix_and_edits_change_the_result() {
        let column = |gate, params: Vec<f32>| vec![Operation::new(gate, vec![0], params)];
        for (phase, expected, restores) in [(0., 0., 1), (0.5, 0.5, 0), (1., 1., 1)] {
            let mut f = Fallback::new(Factors::new(&Circuit::new(1), 1 << 20).unwrap());
            for _ in 0..PREFIX_STEPS {
                f.advance(&column(Gate::ZPow, vec![0.125]));
            }
            f.advance(&column(Gate::H, vec![]));
            f.advance(&column(Gate::ZPow, vec![phase]));
            let p = f.advance(&column(Gate::H, vec![])).wire_one[0].unwrap();
            assert!((p - expected).abs() < 1e-14);
            assert_eq!(f.groups[0].prefix.as_ref().unwrap().restored, restores);
            // Repeating the same prefix query finds an already-solved word.
            f.advance(&column(Gate::H, vec![]));
            assert!(f.groups[0].prefix.as_ref().unwrap().hits > 0);
        }
    }

    #[test]
    fn sparse_checkpoint_preserves_small_amplitudes_and_pauli_expectations() {
        use super::super::Complex;
        let mut values = vec![Complex::new(0., 0.); 128];
        for (i, value) in [
            (0, Complex::new(0.3, 0.2)),
            (4, Complex::new(1e-25, -2e-24)),
            (67, Complex::new(-0.2, 0.25)),
            (127, Complex::new(0., 1e-100)),
        ] {
            values[i] = value;
        }
        let dense = CheckpointState::new(values.clone(), 2048);
        let sparse = CheckpointState::new(values, 4096);
        assert!(dense.blocks.is_empty());
        assert_eq!(sparse.amplitudes.len(), 4);
        assert_eq!(
            sparse.bytes(),
            4 * size_of::<Complex<f64>>() + 2 * size_of::<OccupiedBlock>()
        );
        for x in 0..128 {
            for z in 0..128 {
                assert_eq!(
                    dense.pauli_expectation(x, z),
                    sparse.pauli_expectation(x, z)
                );
            }
        }
    }

    #[test]
    fn small_molecular_phases_keep_both_pauli_terms() {
        let mut sum = PauliSum::z(1, 0, 256).unwrap();
        sum.terms[0].word.set(0, 1);
        sum.rotate(&[0], 1e-20).unwrap();
        let y = sum.terms.iter().find(|t| t.word.get(0) == 3).unwrap();
        assert!((y.weight / -std::f64::consts::PI - 1e-20).abs() < 1e-34);
    }

    #[test]
    fn packed_words_preserve_neighbors_and_charge_the_final_partial_byte() {
        let budget = (size_of::<Term>() + 2) as u64;
        assert!(PauliSum::z(5, 0, budget - 1).is_err());
        let mut sum = PauliSum::z(5, 0, budget).unwrap();
        let word = &mut sum.terms[0].word;
        for (site, letter) in [2, 1, 0, 3, 1].into_iter().enumerate() {
            word.set(site, letter);
        }
        word.swap(3, 4);
        assert_eq!(std::array::from_fn(|site| word.get(site)), [2, 1, 0, 1, 3]);
    }

    #[test]
    fn non_clifford_expansion_refuses_before_its_terms_exceed_the_budget() {
        let mut sum = PauliSum::z(2, 0, 70).unwrap();
        sum.terms[0].word.set(0, 1);
        let needed = sum.rotate(&[0], 0.3).unwrap_err();
        assert!(needed > 70);
        assert_eq!(sum.terms.len(), 1);
    }
}
