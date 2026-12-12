//! A disjoint gate layer on a product of small, possibly entangled states.
//! For fixed output y, sum A(x) times the gate-row coefficients U[y,x].
//! A row with two inputs supplies one shared binary index to every incoming
//! factor it touches. Eliminate those indices before computing Born weights.
use crate::{
    circuit::Circuit,
    core::{
        compact::blocks::network,
        grouped::fragments::{Input, Tracker},
    },
};
use num_complex::Complex64;
use smallvec::SmallVec;

// Bound table generation and elimination per proposed output. More expensive
// queries return to the ordinary prefix solver before building a wide table.
const MAX_AXES: u32 = 12;
const MAX_ENTRIES: usize = 1 << 16;

struct GateRows {
    wires: SmallVec<[u32; 3]>,
    mask: u128,
    rows: Vec<Vec<(u128, Complex64)>>,
}

pub(super) struct Join {
    start: usize,
    inputs: Vec<Input>,
    gates: Vec<GateRows>,
}

impl Join {
    pub(super) fn prepare(
        tracker: &mut Tracker,
        c: &Circuit,
        start: usize,
        end: usize,
    ) -> Option<Self> {
        let mut gates = Vec::new();
        let mut used = 0;
        for step in &c.steps[start..end] {
            let op = &step[0];
            let mut wires: SmallVec<[u32; 3]> = op.qubits.iter().copied().collect();
            wires.sort_unstable();
            let mask = wires.iter().fold(0, |m, q| m | (1u128 << q));
            if used & mask != 0 {
                return None;
            }
            used |= mask;
            // Blocks evaluates rotations in f64 and uses authored operand
            // order. The registry fallback uses sorted physical wires.
            let matrix = match wires.len() {
                1 => network::one_wire(c, op).map(|m| m.as_slice().to_vec()),
                2 => network::two_wire(c, op).map(|m| m.as_slice().to_vec()),
                _ => None,
            };
            let entries = if let Some(entries) = matrix {
                wires.copy_from_slice(&op.qubits);
                entries
            } else {
                c.registry
                    .eval(&op.id, &op.params, &op.qubits)?
                    .to_dmatrix()
                    .iter()
                    .map(|z| Complex64::new(z.re.into(), z.im.into()))
                    .collect()
            };
            let dim = 1 << wires.len();
            let rows = (0..dim)
                .map(|y| {
                    (0..dim)
                        .filter_map(|x| {
                            let z = entries[y + dim * x];
                            if z.re == 0. && z.im == 0. {
                                return None;
                            }
                            let bits = wires
                                .iter()
                                .rev()
                                .enumerate()
                                .fold(0, |word, (k, q)| word | ((((x >> k) & 1) as u128) << q));
                            Some((bits, z))
                        })
                        .collect()
                })
                .collect();
            gates.push(GateRows { wires, mask, rows });
        }
        let inputs = tracker.join_inputs()?;
        Some(Join {
            start,
            inputs,
            gates,
        })
    }
}

// Each binary index selects one of two nonzero entries of a fixed gate row.
struct Table {
    axes: u128,
    values: Vec<Complex64>,
}

fn pack(mut word: u128, mut mask: u128) -> usize {
    let mut out = 0;
    let mut pos = 1;
    while mask != 0 {
        let skip = mask.trailing_zeros();
        word >>= skip;
        mask >>= skip;
        out |= (word as usize & 1) * pos;
        word >>= 1;
        mask >>= 1;
        pos <<= 1;
    }
    out
}

fn table_size(axes: u128, budget: &mut usize) -> Option<usize> {
    let rank = axes.count_ones();
    if rank > MAX_AXES {
        return None;
    }
    let entries = 1 << rank;
    *budget = budget.checked_sub(entries)?;
    Some(entries)
}

fn contract(
    mut tables: Vec<Table>,
    mut live: u128,
    mut scale: Complex64,
    budget: &mut usize,
) -> Option<Complex64> {
    while live != 0 {
        // Sum the index that touches the fewest distinct remaining indices.
        let mut choices = live;
        let mut best = (u32::MAX, 0, 0);
        while choices != 0 {
            let bit = 1u128 << choices.trailing_zeros();
            let union = tables
                .iter()
                .filter(|t| t.axes & bit != 0)
                .fold(0, |a, t| a | t.axes);
            let rank = union.count_ones();
            if rank < best.0 {
                best = (rank, bit, union);
            }
            choices &= choices - 1;
        }
        let (_, bit, union) = best;
        let n = table_size(union, budget)?;
        let mut selected = SmallVec::<[(usize, Table); 4]>::new();
        for i in (0..tables.len()).rev() {
            if tables[i].axes & bit != 0 {
                let t = tables.swap_remove(i);
                selected.push((pack(t.axes, union), t));
            }
        }
        let dest = pack(union ^ bit, union) as u128;
        let mut values = vec![Complex64::ZERO; n / 2];
        for k in 0..n {
            let value = selected
                .iter()
                .map(|(mask, t)| t.values[pack(k as u128, *mask as u128)])
                .product::<Complex64>();
            values[pack(k as u128, dest)] += value;
        }
        if union == bit {
            scale *= values[0];
        } else {
            tables.push(Table {
                axes: union ^ bit,
                values,
            });
        }
        live ^= bit;
    }
    Some(scale)
}

impl Join {
    fn amplitude(&self, word: u128, end: usize) -> Option<Complex64> {
        let mut base = word;
        let mut scale = Complex64::ONE;
        let mut flips = SmallVec::<[u128; 16]>::new();
        let mut tables = Vec::new();
        for gate in &self.gates[..end - self.start] {
            let y = gate
                .wires
                .iter()
                .fold(0usize, |v, q| (v << 1) | ((word >> q) as usize & 1));
            let row = &gate.rows[y];
            let &(first, z) = row.first()?;
            base = (base & !gate.mask) | first;
            match row.as_slice() {
                [_] => scale *= z,
                [_, (second, w)] => {
                    tables.push(Table {
                        axes: 1 << flips.len(),
                        values: vec![z, *w],
                    });
                    flips.push(first ^ second);
                }
                _ => return None,
            }
        }
        let mut budget = MAX_ENTRIES;
        for input in &self.inputs {
            let local = |word: u128| {
                input
                    .wires
                    .iter()
                    .enumerate()
                    .fold(0, |v, (i, q)| v | ((((word >> q) as usize) & 1) << i))
            };
            let first = local(base);
            let mut axes = 0;
            let mut deltas = SmallVec::<[usize; 12]>::new();
            for (i, &flip) in flips.iter().enumerate() {
                let delta = local(flip);
                if delta != 0 {
                    axes |= 1 << i;
                    deltas.push(delta);
                }
            }
            if axes == 0 {
                scale *= input.values[first];
            } else {
                let n = table_size(axes, &mut budget)?;
                // An increment flips the trailing ones and the next bit.
                for j in 1..deltas.len() {
                    deltas[j] ^= deltas[j - 1];
                }
                let mut index = first;
                let mut values = Vec::with_capacity(n);
                values.push(input.values[index]);
                for k in 1..n {
                    index ^= deltas[k.trailing_zeros() as usize];
                    values.push(input.values[index]);
                }
                tables.push(Table { axes, values });
            }
        }
        let live = u128::MAX.checked_shr(128 - flips.len() as u32).unwrap_or(0);
        contract(tables, live, scale, &mut budget)
    }

    pub(super) fn amplitudes(
        &self,
        words: &[u128],
        end: usize,
    ) -> Option<SmallVec<[Complex64; 16]>> {
        words.iter().map(|&w| self.amplitude(w, end)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wide_intermediate_declines_before_allocation() {
        let live = (1 << (MAX_AXES + 1)) - 1;
        let table = Table {
            axes: live,
            values: Vec::new(),
        };
        let mut budget = MAX_ENTRIES;
        assert!(contract(vec![table], live, Complex64::ONE, &mut budget).is_none());
        let mut remaining = 4;
        assert_eq!(table_size(3, &mut remaining), Some(4));
        assert_eq!(table_size(0, &mut remaining), None);
    }
}
