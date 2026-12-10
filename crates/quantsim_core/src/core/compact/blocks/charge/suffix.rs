//! Condition suffix gates on the measured output of every wire that stays
//! in the same computational basis state throughout the suffix.
use super::{index, local, Circuit, Local, Operation, SectorOrder, C, MAX_FACTOR_BITS, MAX_VISITS};
use nalgebra::{Matrix2, Matrix4};

enum RowGate {
    One(usize, Matrix2<C>),
    Conditional {
        target: usize,
        spectator: u128,
        blocks: [Matrix2<C>; 2],
    },
    Two(usize, usize, Matrix4<C>),
}

pub(super) struct Factor {
    pub(super) mask: u128,
    gates: Vec<RowGate>,
}

fn apply_one(row: &mut [C], target: usize, m: &Matrix2<C>) {
    for chunk in row.chunks_exact_mut(2 * target) {
        let (zero, one) = chunk.split_at_mut(target);
        for (lo, hi) in zero.iter_mut().zip(one.iter_mut()) {
            let (x, y) = (*lo, *hi);
            *lo = x * m[(0, 0)] + y * m[(1, 0)];
            *hi = x * m[(0, 1)] + y * m[(1, 1)];
        }
    }
}

impl Factor {
    pub(super) fn row(&self, output: u128) -> Vec<C> {
        let mut row = vec![C::ZERO; 1 << self.mask.count_ones()];
        row[index(output, self.mask)] = C::ONE;
        // Multiply the output row by the authored gates in reverse order.
        for gate in self.gates.iter().rev() {
            match gate {
                RowGate::One(bit, m) => apply_one(&mut row, *bit, m),
                RowGate::Conditional {
                    target,
                    spectator,
                    blocks,
                } => {
                    apply_one(
                        &mut row,
                        *target,
                        &blocks[usize::from(output & spectator != 0)],
                    );
                }
                RowGate::Two(a, b, m) => {
                    for base in 0..row.len() {
                        if base & (a | b) == 0 {
                            let indices = [base, base | b, base | a, base | a | b];
                            let v = indices.map(|k| row[k]);
                            for (j, k) in indices.into_iter().enumerate() {
                                row[k] = (0..4).map(|i| v[i] * m[(i, j)]).sum();
                            }
                        }
                    }
                }
            }
        }
        row
    }
}

struct FixedPhase {
    high: u128,
    low: u128,
    diagonal: [C; 4],
}

pub(super) struct Suffix {
    pub(super) factors: Vec<Factor>,
    phases: Vec<FixedPhase>,
}

fn operands(op: &Operation) -> Option<(u128, u128)> {
    match op.qubits.as_slice() {
        [a] => Some((1u128 << a, 0)),
        [a, b] => Some((1u128 << a, 1u128 << b)),
        _ => None,
    }
}

impl Suffix {
    pub(super) fn build<'a>(
        c: &Circuit,
        ops: impl Iterator<Item = &'a Operation> + Clone,
        queries: usize,
    ) -> Option<(Self, SectorOrder, usize)> {
        let mut active = 0u128;
        let max_gates = super::super::plan::MAX_LIVE_BYTES / std::mem::size_of::<RowGate>() / 2;
        for (i, op) in ops.clone().enumerate() {
            if i >= max_gates {
                return None;
            }
            let (a, b) = operands(op)?;
            if (a | b) & !active != 0 {
                active |= local(c, op)?.mixing_wires(a, b);
            }
        }
        let order = SectorOrder::new(active);
        let mut factors = Vec::<Factor>::new();
        for op in ops.clone() {
            let (a, b) = operands(op)?;
            let mut mask = (a | b) & active;
            if mask == 0 || factors.iter().any(|f| mask & !f.mask == 0) {
                continue;
            }
            factors.retain(|f| {
                if f.mask & mask != 0 {
                    mask |= f.mask;
                    false
                } else {
                    true
                }
            });
            if mask.count_ones() > MAX_FACTOR_BITS {
                return None;
            }
            factors.push(Factor {
                mask,
                gates: Vec::new(),
            });
        }

        let mut phases = Vec::new();
        let mut visits = 0usize;
        for op in ops {
            let (a, b) = operands(op)?;
            let mask = (a | b) & active;
            let gate = local(c, op)?;
            if mask == 0 {
                let phase = match gate {
                    Local::One(m) => FixedPhase {
                        high: 0,
                        low: order.pack(a),
                        diagonal: [m[(0, 0)], m[(1, 1)], C::ZERO, C::ZERO],
                    },
                    Local::Two(m) => FixedPhase {
                        high: order.pack(a),
                        low: order.pack(b),
                        diagonal: std::array::from_fn(|i| m[(i, i)]),
                    },
                };
                phases.push(phase);
                visits += 1;
            } else {
                let f = factors.iter_mut().find(|f| f.mask & mask != 0)?;
                // Only active wires occur in a row. The stable sector permutation
                // preserves their relative order, so local bit positions stay valid.
                let i = index(a, f.mask);
                let j = index(b, f.mask);
                f.gates.push(match gate {
                    Local::One(m) => RowGate::One(i, m),
                    Local::Two(m) if i != 0 && j != 0 => RowGate::Two(i, j, m),
                    Local::Two(m) => {
                        let (target, spectator, stride) =
                            if i != 0 { (i, b, 2) } else { (j, a, 1) };
                        let blocks = std::array::from_fn(|bit| {
                            let fixed = bit * (3 - stride);
                            Matrix2::from_fn(|r, c| m[(fixed + stride * r, fixed + stride * c)])
                        });
                        RowGate::Conditional {
                            target,
                            spectator: order.pack(spectator),
                            blocks,
                        }
                    }
                });
                visits += 1usize << f.mask.count_ones();
            }
            if queries.saturating_mul(visits) > MAX_VISITS {
                return None;
            }
        }
        for f in &mut factors {
            f.mask = order.pack(f.mask);
        }
        Some((Self { factors, phases }, order, visits))
    }

    pub(super) fn apply_phase(&self, value: C, output: u128) -> C {
        self.phases.iter().fold(value, |v, p| {
            let i = 2 * usize::from(output & p.high != 0) + usize::from(output & p.low != 0);
            v * p.diagonal[i]
        })
    }
}
