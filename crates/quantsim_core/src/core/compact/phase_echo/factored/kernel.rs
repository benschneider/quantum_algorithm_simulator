//! A kernel Pauli is diagonal and gives a fixed sign on the basis input.
//! All the Paulis commute, so these signs multiply independently of the base
//! mask. Only shared local Walsh factors couple the remaining Boolean choices.
//! Sum them out in minimum-degree order, reusing the same plan for every query.
use super::{pauli_phase, BasisIndex, Factor, Generator, Weight, MAX_BUCKET_BITS};
use std::mem::size_of;

#[derive(Clone, Copy)]
enum Source {
    Walsh(usize),
    Scratch(usize),
}

// An assignment maps to an input lookup index by XORing its selected bit offsets.
struct Input {
    source: Source,
    changes: Vec<(usize, u16)>,
}
struct Lookup {
    source: Source,
    offsets: Vec<u16>,
}
struct Bucket {
    inputs: Vec<Lookup>,
    output: usize,
    size: usize,
    negative: bool,
}

pub(super) struct KernelProduct {
    fixed: Vec<usize>,
    roots: Vec<usize>,
    buckets: Vec<Bucket>,
    pub(super) scratch_len: usize,
    pub(super) work: usize,
}

// A bucket order is independent of the query and the values of the factors.
// Eliminating a variable joins its still-live neighbors into a clique.
fn order(mut neighbors: Vec<BasisIndex>) -> Option<Vec<(usize, Vec<usize>)>> {
    let n = neighbors.len();
    let mut live = vec![true; n];
    let mut order = Vec::with_capacity(n);
    while order.len() < n {
        let v = (0..n)
            .filter(|&j| live[j])
            .min_by_key(|&j| neighbors[j].count_ones())?;
        if neighbors[v].count_ones() >= MAX_BUCKET_BITS as u64 {
            return None;
        }
        let mask = std::mem::take(&mut neighbors[v]);
        let adjacent: Vec<_> = (0..n).filter(|&j| mask.bit(j as u64)).collect();
        for &j in &adjacent {
            neighbors[j] |= &mask;
            neighbors[j].set_bit(j as u64, false);
            neighbors[j].set_bit(v as u64, false);
        }
        live[v] = false;
        order.push((v, adjacent));
    }
    Some(order)
}

impl KernelProduct {
    pub(super) fn new(
        factors: &[Factor],
        kernel: &[BasisIndex],
        generators: &[Generator],
        input: &BasisIndex,
        mut memory: usize,
        available_work: usize,
    ) -> Option<Self> {
        let d = kernel.len();
        // Reserve the adjacency, scopes, pending inputs/compiled descriptors, bucket
        // headers, per-factor query offsets, and temporary operand lists. The larger
        // persistent offset tables and scratch are charged at their actual lengths below.
        let meta = (d + factors.len()) * (256 + 4 * MAX_BUCKET_BITS * size_of::<(usize, u16)>())
            + d * (64 + 16 * d.div_ceil(64));
        memory = memory.checked_sub(meta)?;
        let mut neighbors = vec![BasisIndex::ZERO; d];
        let mut initial = Vec::with_capacity(factors.len());
        let mut fixed = vec![];
        for (f, factor) in factors.iter().enumerate() {
            let changes: Vec<_> = kernel
                .iter()
                .enumerate()
                .filter_map(|(v, mask)| {
                    let delta = factor.index(mask);
                    (delta != 0).then_some((v, delta as u16))
                })
                .take(MAX_BUCKET_BITS + 1)
                .collect();
            if changes.len() > MAX_BUCKET_BITS {
                return None;
            }
            if changes.is_empty() {
                fixed.push(f);
                continue;
            }
            let mut scope = BasisIndex::ZERO;
            for &(v, _) in &changes {
                scope.set_bit(v as u64, true);
            }
            for &(v, _) in &changes {
                neighbors[v] |= &scope;
                neighbors[v].set_bit(v as u64, false);
            }
            initial.push(Input {
                source: Source::Walsh(f),
                changes,
            });
        }
        let order = order(neighbors)?;
        let mut step = vec![0; d];
        for (i, (v, _)) in order.iter().enumerate() {
            step[*v] = i;
        }
        let mut pending: Vec<Vec<Input>> = (0..d).map(|_| vec![]).collect();
        for term in initial {
            let first = term.changes.iter().map(|&(v, _)| step[v]).min()?;
            pending[first].push(term);
        }
        let mut plan = Self {
            fixed,
            roots: vec![],
            buckets: Vec::with_capacity(d),
            scratch_len: 0,
            work: factors.len(),
        };
        for (i, (v, remaining)) in order.into_iter().enumerate() {
            let size = 1usize << remaining.len();
            let terms = std::mem::take(&mut pending[i]);
            let visits = 2 * size * terms.len();
            memory = memory.checked_sub(
                size * size_of::<crate::ScaledAmplitude>() + visits * size_of::<u16>(),
            )?;
            plan.work += visits + size;
            if plan.work > available_work {
                return None;
            }
            let mut inputs = Vec::with_capacity(terms.len());
            for term in terms {
                let mut signs = [0u16; MAX_BUCKET_BITS];
                for (q, delta) in term.changes {
                    let bit = if q == v {
                        0
                    } else {
                        1 + remaining.iter().position(|&w| w == q)?
                    };
                    signs[bit] = delta;
                }
                let mut offsets = vec![0; 2 * size];
                for word in 1..2 * size {
                    offsets[word] =
                        offsets[word & (word - 1)] ^ signs[word.trailing_zeros() as usize];
                }
                inputs.push(Lookup {
                    source: term.source,
                    offsets,
                });
            }
            let output = plan.scratch_len;
            plan.scratch_len += size;
            let phase = pauli_phase(&kernel[v], generators, input);
            if phase & 1 != 0 {
                return None;
            }
            plan.buckets.push(Bucket {
                inputs,
                output,
                size,
                negative: phase == 2,
            });
            if let Some(first) = remaining.iter().map(|&q| step[q]).min() {
                pending[first].push(Input {
                    source: Source::Scratch(output),
                    changes: remaining
                        .iter()
                        .enumerate()
                        .map(|(j, &q)| (q, 1u16 << j))
                        .collect(),
                });
            } else {
                plan.roots.push(output);
            }
        }
        Some(plan)
    }

    pub(super) fn sum<T: Weight>(
        &self,
        base: &BasisIndex,
        factors: &[Factor],
        scratch: &mut [T],
        offsets: &mut [usize],
    ) -> T {
        for (slot, f) in offsets.iter_mut().zip(factors) {
            *slot = f.index(base);
        }
        let mut value = self.fixed.iter().fold(T::ONE, |z, &f| {
            z.times(T::from_complex(factors[f].weights[offsets[f]]))
        });
        for b in &self.buckets {
            for j in 0..b.size {
                let mut even = T::ONE;
                let mut odd = T::ONE;
                for entry in &b.inputs {
                    let a = entry.offsets[2 * j] as usize;
                    let c = entry.offsets[2 * j + 1] as usize;
                    let (lo, hi) = match entry.source {
                        Source::Walsh(f) => (
                            T::from_complex(factors[f].weights[offsets[f] ^ a]),
                            T::from_complex(factors[f].weights[offsets[f] ^ c]),
                        ),
                        Source::Scratch(start) => (scratch[start + a], scratch[start + c]),
                    };
                    even = even.times(lo);
                    odd = odd.times(hi);
                }
                scratch[b.output + j] = even.signed_sum(odd, b.negative);
            }
        }
        for &root in &self.roots {
            value = value.times(scratch[root]);
        }
        value
    }
}
