//! The X masks of the conjugated observables determine where each Walsh term
//! lands. Solving for a single endpoint leaves only the null space to enumerate.
mod kernel;
use kernel::KernelProduct;

use super::{walsh_table, Clifford, Generator, Phase, MAX_TABLE_WIRES, MAX_TERM_WORK};
use crate::{BasisIndex, ScaledAmplitude};
use num_complex::Complex64;
use std::collections::BTreeMap;

const MAX_BUCKET_BITS: usize = 12;
const MAX_WORD_WORK: usize = 1 << 25;
const MAX_WORKSPACE: usize = 32 << 20;
const MAX_TABLE_ENTRIES: usize = 1 << 17;

pub(super) fn remaining_workspace(
    n: usize,
    k: usize,
    gates: usize,
    phases: usize,
    queries: usize,
) -> Option<usize> {
    // A nearly complete batch on a small register amortizes the existing state's evolution.
    if n <= 20 && queries >= (1usize << n) / 2 {
        return None;
    }
    let words = n.div_ceil(64);
    let coord = k.div_ceil(64);
    // Cover the gate frame, validation scratch, physical and coordinate rows, both
    // the result and tables, and the component/phase records. Exclude the authored
    // circuit and query slice. Charge maximum-size tables before building the frame.
    let bytes = n * 160
        + gates * std::mem::size_of::<Clifford>()
        + k * (4 * words * 8 + 4 * coord * 8 + 512)
        + phases * (std::mem::size_of::<Phase>() + 32)
        + MAX_TABLE_ENTRIES * std::mem::size_of::<Complex64>();
    if n * k > MAX_WORD_WORK {
        return None;
    }
    MAX_WORKSPACE
        .checked_sub(bytes.saturating_add(queries.saturating_mul(std::mem::size_of::<Complex64>())))
}

fn parity(a: &BasisIndex, b: &BasisIndex) -> usize {
    (a.iter_u64_digits()
        .zip(b.iter_u64_digits())
        .fold(0, |v, (x, y)| v ^ (x & y))
        .count_ones()
        & 1) as usize
}

#[derive(Default)]
struct FlipSystem {
    // Highest set physical wire -> echelon X mask and its combination of generators.
    pivots: BTreeMap<u64, (BasisIndex, BasisIndex)>,
    kernel: Vec<BasisIndex>,
}
impl FlipSystem {
    fn reduce(&self, bits: &mut BasisIndex, coordinates: &mut BasisIndex) {
        while let Some(high) = bits.bits().checked_sub(1) {
            let Some((mask, row)) = self.pivots.get(&high) else {
                break;
            };
            *bits ^= mask;
            *coordinates ^= row;
        }
    }

    fn new(generators: &[Generator]) -> Self {
        let mut system = Self::default();
        for (j, (x, _, _)) in generators.iter().enumerate() {
            let mut mask = x.clone();
            let mut row = BasisIndex::from(1u8) << j;
            system.reduce(&mut mask, &mut row);
            if let Some(high) = mask.bits().checked_sub(1) {
                system.pivots.insert(high, (mask, row));
            } else {
                system.kernel.push(row);
            }
        }
        system
    }
}

struct Factor {
    wires: Vec<usize>,
    weights: Vec<Complex64>,
}

impl Factor {
    fn index(&self, mask: &BasisIndex) -> usize {
        self.wires.iter().enumerate().fold(0, |index, (j, &wire)| {
            index | (usize::from(mask.bit(wire as u64)) << j)
        })
    }
}

// Phase of the selected Pauli product acting on the basis input, in quarter turns.
fn pauli_phase(mask: &BasisIndex, active: &[Generator], input: &BasisIndex) -> usize {
    let mut word = input.clone();
    let mut phase = 0;
    for (j, (x, z, p)) in active.iter().enumerate() {
        if mask.bit(j as u64) {
            phase += p + 2 * parity(&word, z);
            word ^= x;
        }
    }
    phase & 3
}

fn merge_groups(groups: &mut [usize], a: usize, b: usize) {
    let (keep, old) = (groups[a], groups[b]);
    if old != keep {
        for id in groups {
            if *id == old {
                *id = keep;
            }
        }
    }
}

/// Fold fixed observables into their gate diagonals before finding the
/// connected components. A diagonal pulled-back Pauli has a fixed eigenvalue
/// on the basis input, and commutes with all remaining generators.
fn remove_constants(
    generators: Vec<Generator>,
    input: &BasisIndex,
    phases: &mut [Phase],
) -> Vec<Generator> {
    let mut active = Vec::new();
    let mut ids = Vec::with_capacity(generators.len());
    for (x, z, p) in generators {
        if x == BasisIndex::ZERO {
            debug_assert_eq!(p % 2, 0);
            ids.push((None, (p / 2) ^ parity(&z, input)));
        } else {
            ids.push((Some(active.len()), 0));
            active.push((x, z, p));
        }
    }
    for phase in phases {
        for (j, slot) in phase.wires.iter_mut().enumerate() {
            if let Some(wire) = *slot {
                let (id, bit) = ids[wire];
                *slot = id;
                phase.fixed |= bit << j;
            }
        }
    }
    active
}

fn factors(k: usize, phases: &[Phase]) -> Option<(Complex64, Vec<Factor>)> {
    // At most k-1 merges, with k <= 256. All gates sharing an unfixed wire
    // must occur in the same local Walsh transform.
    let mut groups: Vec<_> = (0..k).collect();
    for phase in phases {
        let mut wires = phase.wires.iter().flatten();
        if let Some(&a) = wires.next() {
            for &b in wires {
                merge_groups(&mut groups, a, b);
            }
        }
    }
    let mut group_wires = vec![vec![]; k];
    let mut local = vec![0; k];
    for (wire, &group) in groups.iter().enumerate() {
        local[wire] = group_wires[group].len();
        if local[wire] >= MAX_TABLE_WIRES {
            return None;
        }
        group_wires[group].push(wire);
    }
    let mut scalar = Complex64::ONE;
    let mut group_gates = vec![vec![]; k];
    for phase in phases {
        if let Some(&wire) = phase.wires.iter().flatten().next() {
            group_gates[groups[wire]].push(phase);
        } else {
            scalar *= phase.diagonal[phase.fixed];
        }
    }
    let mut entries = 0;
    let mut table_work = 0;
    let mut factors = Vec::new();
    for (wires, gates) in group_wires.into_iter().zip(group_gates) {
        if wires.is_empty() {
            continue;
        }
        let size = 1usize << wires.len();
        entries += size;
        table_work += size * (wires.len() + gates.len());
        if entries > MAX_TABLE_ENTRIES || table_work > MAX_TERM_WORK {
            return None;
        }
        let mut weights = walsh_table(wires.len(), gates.into_iter(), |q| local[q]);
        for w in &mut weights {
            *w /= size as f64;
        }
        factors.push(Factor { wires, weights });
    }
    Some((scalar, factors))
}

/// Both precisions use the same compiled signs, offsets and contraction order.
trait Weight: Copy {
    const ZERO: Self;
    const ONE: Self;
    fn from_complex(v: Complex64) -> Self;
    fn times(self, rhs: Self) -> Self;
    fn signed_sum(self, rhs: Self, subtract: bool) -> Self;
}

impl Weight for Complex64 {
    const ZERO: Self = Self::ZERO;
    const ONE: Self = Self::ONE;
    fn from_complex(v: Complex64) -> Self {
        v
    }
    fn times(self, rhs: Self) -> Self {
        self * rhs
    }
    fn signed_sum(self, rhs: Self, subtract: bool) -> Self {
        if subtract {
            self - rhs
        } else {
            self + rhs
        }
    }
}

impl Weight for ScaledAmplitude {
    const ZERO: Self = Self::ZERO;
    const ONE: Self = Self::ONE;
    fn from_complex(v: Complex64) -> Self {
        Self::from_complex(v)
    }
    fn times(self, rhs: Self) -> Self {
        self.times(rhs)
    }
    fn signed_sum(self, rhs: Self, subtract: bool) -> Self {
        self.signed_sum(rhs, subtract)
    }
}

pub(super) struct Plan {
    input: BasisIndex,
    active: Vec<Generator>,
    system: FlipSystem,
    scalar: Complex64,
    factors: Vec<Factor>,
    product: Option<KernelProduct>,
    expected_queries: usize,
}
impl Plan {
    pub(super) fn compile(
        input: BasisIndex,
        generators: Vec<Generator>,
        mut phases: Vec<Phase>,
        expected_queries: usize,
        n: usize,
        remaining_workspace: usize,
    ) -> Option<Self> {
        let active = remove_constants(generators, &input, &mut phases);
        let k = active.len();
        let words = n.div_ceil(64);
        let cost_per_pivot = words + k.div_ceil(64);
        if k * k * cost_per_pivot > MAX_WORD_WORK {
            return None;
        }
        let system = FlipSystem::new(&active);
        let (scalar, factors) = factors(k, &phases)?;
        let basis_work = 1 + words + k * cost_per_pivot;
        let term_work = 1 + words + k * (1 + 2 * words);
        let nullity = system.kernel.len();
        // For at most two free bits the direct sum has little setup and keeps its
        // original rounding. Factor it as well if those few terms exceed the budget.
        let direct = nullity <= 2
            && (basis_work + (1 << nullity) * term_work).saturating_mul(expected_queries)
                <= MAX_WORD_WORK;
        let product = if direct {
            None
        } else {
            // Elimination plus kernel character evaluation, factor projections and
            // merges. k and nullity are <=256, words <=1024 (also on WASM32).
            let setup_work = k * k * cost_per_pivot
                + nullity * (term_work + 3 * k + 2 * nullity)
                + nullity * nullity * nullity.div_ceil(64);
            let available_work = MAX_WORD_WORK.checked_sub(setup_work)?;
            let plan = KernelProduct::new(
                &factors,
                &system.kernel,
                &active,
                &input,
                remaining_workspace,
                available_work,
            )?;
            let per_query = basis_work + term_work + plan.work;
            if per_query.saturating_mul(expected_queries) > available_work - plan.work {
                return None;
            }
            Some(plan)
        };
        Some(Self {
            input,
            active,
            system,
            scalar,
            factors,
            product,
            expected_queries,
        })
    }

    fn scratch<T: Weight>(&self) -> (Vec<T>, Vec<usize>) {
        match &self.product {
            Some(p) => (vec![T::ZERO; p.scratch_len], vec![0; self.factors.len()]),
            None => (vec![], vec![]),
        }
    }
    pub(super) fn amplitudes(&self, addresses: &[BasisIndex]) -> Vec<Complex64> {
        let (mut scratch, mut offsets) = self.scratch::<Complex64>();
        let mut values = Vec::with_capacity(addresses.len());
        for chunk in addresses.chunks(self.expected_queries) {
            values.extend(
                chunk
                    .iter()
                    .map(|address| self.value(address, &mut scratch, &mut offsets)),
            );
        }
        values
    }
    pub(super) fn amplitude(&self, address: &BasisIndex) -> Complex64 {
        let (mut scratch, mut offsets) = self.scratch::<Complex64>();
        self.value(address, &mut scratch, &mut offsets)
    }
    pub(super) fn scaled_amplitude(&self, address: &BasisIndex) -> ScaledAmplitude {
        let (mut scratch, mut offsets) = self.scratch::<ScaledAmplitude>();
        self.value(address, &mut scratch, &mut offsets)
    }
    fn value<T: Weight>(
        &self,
        address: &BasisIndex,
        scratch: &mut [T],
        offsets: &mut [usize],
    ) -> T {
        let turns = [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I];
        let mut delta = address ^ &self.input;
        let mut mask = BasisIndex::ZERO;
        self.system.reduce(&mut delta, &mut mask);
        if delta != BasisIndex::ZERO {
            return T::ZERO;
        }
        let phase = |mask: &BasisIndex| turns[pauli_phase(mask, &self.active, &self.input)];
        if let Some(plan) = &self.product {
            return T::from_complex(self.scalar * phase(&mask)).times(plan.sum(
                &mask,
                &self.factors,
                scratch,
                offsets,
            ));
        }
        let mut total = T::ZERO;
        for t in 0usize..(1 << self.system.kernel.len()) {
            if t > 0 {
                mask ^= &self.system.kernel[t.trailing_zeros() as usize];
            }
            let weight = self
                .factors
                .iter()
                .fold(T::from_complex(self.scalar), |z, f| {
                    z.times(T::from_complex(f.weights[f.index(&mask)]))
                });
            total = total.signed_sum(T::from_complex(phase(&mask)).times(weight), false);
        }
        total
    }
}
