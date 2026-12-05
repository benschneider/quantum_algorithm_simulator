//! Sum the signed computational paths of a reversible Boolean circuit between Hadamards.
use super::Circuit;
use crate::types::{Gate, QubitPrep};
use num_complex::Complex64;
use std::collections::BTreeMap;

const MAX_PATH_BITS: u32 = 18;

// Each bit in a word represents one of 64 consecutive assignments.
const PATH_BITS: [u64; 6] = [
    0xaaaa_aaaa_aaaa_aaaa,
    0xcccc_cccc_cccc_cccc,
    0xf0f0_f0f0_f0f0_f0f0,
    0xff00_ff00_ff00_ff00,
    0xffff_0000_ffff_0000,
    0xffff_ffff_0000_0000,
];

fn bits(mut mask: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let wire = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(wire)
    })
}

type QueryGroups = BTreeMap<u128, Vec<(usize, u128)>>;

enum Permutation {
    Flip(u8),
    Swap(u8, u8),
    Cx(u8, u8),
    Toffoli(u8, u8, u8),
}

struct Paths {
    gates: Vec<Permutation>,
    inputs: u128,
    outputs: u128,
    touched: u128,
    ones: u128,
}

impl Paths {
    // The compact plan has validated wires and column conflicts. Gates on
    // independent wires commute, so their first/last H can share mixed columns.
    fn compile(c: &Circuit, depth: usize) -> Option<Self> {
        let mut paths = Self {
            gates: Vec::new(),
            inputs: 0,
            outputs: 0,
            touched: 0,
            ones: 0,
        };
        let mut prepared_h = 0;
        for (q, prep) in c.initial_preps.iter().take(c.num_qubits).enumerate() {
            match prep {
                Some(QubitPrep::One) => paths.ones |= 1 << q,
                Some(QubitPrep::Plus | QubitPrep::Minus) => {
                    prepared_h |= 1 << q;
                    if *prep == Some(QubitPrep::Minus) {
                        paths.ones |= 1 << q;
                    }
                }
                _ => {}
            }
        }
        paths.inputs = prepared_h;
        for op in c.steps.iter().take(depth).flatten() {
            if op.matrix.is_some() || !op.params.is_empty() {
                return None;
            }
            let gate = match (&op.id, op.qubits.as_slice()) {
                (Gate::H, &[q]) => {
                    let bit = 1u128 << q;
                    if paths.outputs & bit != 0 {
                        return None;
                    }
                    if prepared_h & bit != 0 && paths.touched & bit == 0 {
                        // H on an untouched |+> or |-> recovers its computational basis bit.
                        paths.inputs &= !bit;
                        prepared_h &= !bit;
                    } else if (paths.inputs | paths.touched) & bit == 0 {
                        paths.inputs |= bit;
                    } else {
                        paths.outputs |= bit;
                    }
                    continue;
                }
                (Gate::X, &[q]) => Permutation::Flip(q as u8),
                (Gate::SWAP, &[a, b]) => Permutation::Swap(a as u8, b as u8),
                (Gate::CX, &[a, b]) => Permutation::Cx(a as u8, b as u8),
                (Gate::CCNOT, &[a, b, t]) => Permutation::Toffoli(a as u8, b as u8, t as u8),
                _ => return None,
            };
            let wires = op.qubits.iter().fold(0u128, |m, q| m | (1 << q));
            if paths.outputs & wires != 0 {
                return None;
            }
            paths.touched |= wires;
            paths.gates.push(gate);
        }
        (paths.inputs != 0
            && paths.inputs.count_ones().min(paths.outputs.count_ones()) <= MAX_PATH_BITS
            && !paths.gates.is_empty())
        .then_some(paths)
    }

    fn initialize(variables: u128, fixed: u128, block: usize, wires: &mut [u64; 128]) {
        wires.fill(0);
        for q in bits(fixed) {
            wires[q] = u64::MAX;
        }
        for (var, q) in bits(variables).enumerate() {
            wires[q] = if var < 6 {
                PATH_BITS[var]
            } else {
                0u64.wrapping_sub((block as u64 >> (var - 6)) & 1)
            };
        }
    }

    fn permute(&self, wires: &mut [u64; 128]) {
        for gate in &self.gates {
            match *gate {
                Permutation::Flip(q) => wires[q as usize] = !wires[q as usize],
                Permutation::Swap(a, b) => wires.swap(a as usize, b as usize),
                Permutation::Cx(a, b) => wires[b as usize] ^= wires[a as usize],
                Permutation::Toffoli(a, b, t) => {
                    wires[t as usize] ^= wires[a as usize] & wires[b as usize]
                }
            }
        }
    }
}

fn word_blocks(variables: u32) -> Option<usize> {
    (variables <= MAX_PATH_BITS).then(|| (1usize << variables).div_ceil(64))
}

fn live_mask(count: u32) -> u64 {
    if count < 6 {
        (1u64 << (1usize << count)) - 1
    } else {
        u64::MAX
    }
}

fn parity(wires: &[u64; 128], mask: u128) -> u64 {
    bits(mask).fold(0, |parity, q| parity ^ wires[q])
}

pub(super) fn try_batch(
    circuit: &Circuit,
    depth: usize,
    addresses: impl ExactSizeIterator<Item = u128>,
) -> Option<Vec<Complex64>> {
    let mut paths = Paths::compile(circuit, depth)?;
    // A basis permutation preserves the uniform superposition on its operands.
    // The established product/grouped route handles this without enumerating paths.
    if paths.touched & (!paths.inputs | paths.ones) == 0 {
        return None;
    }
    let d = paths.inputs.count_ones();
    let h = paths.outputs.count_ones();
    let measured = (paths.inputs | paths.touched) & !paths.outputs;
    let count = addresses.len();
    let query_work = measured.count_ones() as usize + h as usize + 1;
    let forward = word_blocks(d).map(|n| {
        n.saturating_mul(
            paths
                .gates
                .len()
                .saturating_add(count.saturating_mul(query_work)),
        )
    });
    // Decline small factors before indexing potentially large batches. The
    // backward lower bound excludes work per distinct output, known only later.
    let backward_blocks = word_blocks(h).filter(|_| h < d);
    let backward_queries = count.saturating_mul(h as usize + 1);
    let lower = forward
        .into_iter()
        .chain(backward_blocks.map(|n| n.saturating_mul(backward_queries)))
        .min()?;
    let grouped_visits =
        std::cell::LazyCell::new(|| crate::grouped::estimated_factor_visits(circuit, depth));
    let fits = |work: usize| work <= 1024 || work as f64 <= *grouped_visits;
    if !crate::grouped::may_form_large_group(circuit, depth, 11) || !fits(lower) {
        return None;
    }
    let fixed = !(measured | paths.outputs);
    let mut groups = QueryGroups::new();
    for (i, y) in addresses.enumerate() {
        if (y ^ paths.ones) & fixed == 0 {
            groups
                .entry(y & measured)
                .or_default()
                .push((i, y & paths.outputs));
        }
    }

    // A reversible middle has one preimage per output word. Visiting it backwards
    // shares a permutation sweep among queries with the same non-H output bits.
    let backward = backward_blocks.map(|n| {
        let check = ((paths.touched | paths.outputs) & !paths.inputs).count_ones() as usize;
        n.saturating_mul(
            groups
                .len()
                .saturating_mul(paths.gates.len().saturating_add(check + h as usize))
                .saturating_add(backward_queries),
        )
    });
    let reverse = backward.is_some_and(|cost| forward.is_none_or(|f| cost < f));
    let work = if reverse { backward? } else { forward? };
    if !fits(work) {
        return None;
    }

    let mut sums = vec![0i32; count];
    if reverse {
        paths.gates.reverse();
        paths.accumulate_backward(&groups, &mut sums);
    } else {
        paths.accumulate_forward(measured, &groups, &mut sums);
    }
    let scale = 2.0f64.powf(-0.5 * f64::from(d + h));
    Some(
        sums.into_iter()
            .map(|sum| Complex64::new(f64::from(sum) * scale, 0.))
            .collect(),
    )
}

impl Paths {
    fn accumulate_forward(&self, measured: u128, groups: &QueryGroups, sums: &mut [i32]) {
        let d = self.inputs.count_ones();
        let live = live_mask(d);
        let mut wires = [0u64; 128];
        for block in 0..word_blocks(d).unwrap() {
            Self::initialize(self.inputs, self.ones, block, &mut wires);
            let input_sign = parity(&wires, self.inputs & self.ones);
            self.permute(&mut wires);
            // A block varies only six input bits. Reject entire output groups at
            // once when other measured bits are constant across all 64 paths.
            let mut fixed = 0;
            let mut ones = 0;
            if groups.len() > 1 {
                for q in bits(measured) {
                    if wires[q] == 0 || wires[q] == u64::MAX {
                        fixed |= 1u128 << q;
                        if wires[q] != 0 {
                            ones |= 1u128 << q;
                        }
                    }
                }
            }
            for (&target, queries) in groups {
                if (target ^ ones) & fixed != 0 {
                    continue;
                }
                let mut keep = live;
                for q in bits(measured & !fixed) {
                    keep &= if target >> q & 1 != 0 {
                        wires[q]
                    } else {
                        !wires[q]
                    };
                    if keep == 0 {
                        break;
                    }
                }
                if keep == 0 {
                    continue;
                }
                let count = keep.count_ones() as i32;
                for &(i, character) in queries {
                    let sign = bits(character).fold(input_sign, |s, q| s ^ wires[q]);
                    sums[i] += count - 2 * (keep & sign).count_ones() as i32;
                }
            }
        }
    }

    fn accumulate_backward(&self, groups: &QueryGroups, sums: &mut [i32]) {
        let h = self.outputs.count_ones();
        let live = live_mask(h);
        let check = (self.touched | self.outputs) & !self.inputs;
        let mut wires = [0u64; 128];
        for (&target, queries) in groups {
            // Express each final H sign in enumeration order. The low six bits
            // vary inside one word and higher bits stay fixed throughout it.
            let characters: Vec<_> = queries
                .iter()
                .map(|&(i, mask)| {
                    let mut hi = 0usize;
                    let mut lo = 0u64;
                    for (j, q) in bits(self.outputs).enumerate() {
                        if mask >> q & 1 != 0 {
                            if j < 6 {
                                lo ^= PATH_BITS[j];
                            } else {
                                hi |= 1 << (j - 6);
                            }
                        }
                    }
                    (i, lo, hi)
                })
                .collect();
            for block in 0..word_blocks(h).unwrap() {
                Self::initialize(self.outputs, target, block, &mut wires);
                self.permute(&mut wires);
                let mut keep = live;
                for q in bits(check) {
                    keep &= if self.ones >> q & 1 != 0 {
                        wires[q]
                    } else {
                        !wires[q]
                    };
                    if keep == 0 {
                        break;
                    }
                }
                if keep == 0 {
                    continue;
                }
                let count = keep.count_ones() as i32;
                let input_sign = parity(&wires, self.inputs & self.ones);
                for &(i, lo, hi) in &characters {
                    let sign = input_sign ^ lo;
                    let value = count - 2 * (keep & sign).count_ones() as i32;
                    sums[i] += if (block & hi).count_ones() % 2 == 0 {
                        value
                    } else {
                        -value
                    };
                }
            }
        }
    }
}
