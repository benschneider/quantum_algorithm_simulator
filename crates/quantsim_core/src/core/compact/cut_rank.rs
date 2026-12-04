//! Exact amplitude sums for graph phases between wire-local Hadamards.
//! A partial path influences the unswept wires only via its pending CZ parities.
use super::{
    amplitude::{AmplitudeBatch, AmplitudeBatchMethod},
    phase_walsh::PhaseTable,
    Circuit,
};
use crate::types::{Gate, Param, QubitPrep};
use num_bigint::BigInt;
use num_complex::Complex64;
use num_traits::{One, ToPrimitive, Zero};
use std::{
    collections::HashMap,
    f64::consts::FRAC_1_SQRT_2,
    ops::{AddAssign, SubAssign},
};

const MAX_RANK: usize = 10;

fn bits(mut mask: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let q = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(q)
    })
}

#[derive(Default, Clone, Copy)]
pub(super) struct Wire {
    pub(super) one: bool,
    pub(super) uniform: bool,
    pub(super) final_h: bool,
    pub(super) phase: u8,
}

// Both contraction orders consume the same validated graph-phase language.
pub(super) fn compile_phases(
    circuit: &Circuit,
    depth: usize,
    mut toggle_edge: impl FnMut(usize, usize),
) -> Option<(Vec<Wire>, u8)> {
    let mut wires = vec![Wire::default(); circuit.num_qubits];
    let mut global = 0;
    for (wire, prep) in wires.iter_mut().zip(&circuit.initial_preps) {
        match prep {
            Some(QubitPrep::One) => wire.one = true,
            Some(QubitPrep::Plus | QubitPrep::Minus) => {
                wire.uniform = true;
                wire.phase = if *prep == Some(QubitPrep::Minus) {
                    4
                } else {
                    0
                };
            }
            _ => {}
        }
    }
    for op in circuit.steps.iter().take(depth).flatten() {
        if op.matrix.is_some() {
            return None;
        }
        match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
            (Gate::H, &[q], []) => {
                let w = &mut wires[q as usize];
                if w.final_h {
                    return None;
                }
                if w.uniform {
                    w.final_h = true;
                } else {
                    w.uniform = true;
                    w.phase = if w.one { 4 } else { 0 };
                }
            }
            (Gate::CZ, &[a, b], []) => {
                let (a, b) = (a as usize, b as usize);
                if wires[a].final_h || wires[b].final_h {
                    return None;
                }
                match (wires[a].uniform, wires[b].uniform) {
                    (true, true) => toggle_edge(a, b),
                    (true, false) if wires[b].one => wires[a].phase ^= 4,
                    (false, true) if wires[a].one => wires[b].phase ^= 4,
                    (false, false) if wires[a].one && wires[b].one => global ^= 4,
                    _ => {}
                }
            }
            (Gate::Z | Gate::SqrtZ | Gate::ZPow, &[q], params) => {
                let exponent = match (&op.id, params) {
                    (Gate::Z, []) => 4,
                    (Gate::SqrtZ, []) => 2,
                    (Gate::ZPow, [Param::Scalar(p)]) => {
                        let ticks = (f64::from(*p) % 2.0) * 4.0;
                        if ticks.fract() != 0.0 {
                            return None;
                        }
                        (ticks as i8).rem_euclid(8) as u8
                    }
                    _ => return None,
                };
                let w = &mut wires[q as usize];
                if w.final_h {
                    return None;
                } else if w.uniform {
                    w.phase = (w.phase + exponent) % 8;
                } else if w.one {
                    global = (global + exponent) % 8;
                }
            }
            _ => return None,
        }
    }
    Some((wires, global))
}

struct Graph {
    // Symmetric GF(2) adjacency. Duplicate CZ gates cancel exactly.
    neighbors: [u128; 128],
    phase: [u8; 128],
    initial_ones: u128,
    uniform: u128,
    final_h: u128,
    global: u8,
}

impl Graph {
    fn compile(circuit: &Circuit, depth: usize) -> Option<Self> {
        let mut neighbors = [0; 128];
        let (wires, global) = compile_phases(circuit, depth, |a, b| {
            neighbors[a] ^= 1 << b;
            neighbors[b] ^= 1 << a;
        })?;
        let mut g = Self {
            neighbors,
            phase: [0; 128],
            initial_ones: 0,
            uniform: 0,
            final_h: 0,
            global,
        };
        for (q, w) in wires.iter().enumerate() {
            g.phase[q] = w.phase;
            g.initial_ones |= u128::from(w.one) << q;
            g.uniform |= u128::from(w.uniform) << q;
            g.final_h |= u128::from(w.final_h) << q;
        }
        Some(g)
    }

    fn project(&self, address: u128) -> Option<(u128, u8)> {
        if (address ^ self.initial_ones) & !self.uniform != 0 {
            return None;
        }
        // Variables without a terminal H are pinned to their output bits.
        let fixed = address & self.uniform & !self.final_h;
        let mut global = self.global;
        let mut signs = address;
        let mut later = fixed;
        for q in bits(fixed) {
            later ^= 1 << q;
            signs ^= self.neighbors[q];
            global =
                (global + self.phase[q] + 4 * ((self.neighbors[q] & later).count_ones() as u8 & 1))
                    % 8;
        }
        Some((signs, global))
    }

    fn component(&self, mask: u128, complement: bool) -> u128 {
        let mut fringe = 1u128 << mask.trailing_zeros();
        let mut seen = fringe;
        while fringe != 0 {
            fringe = bits(fringe).fold(0, |all, q| {
                let neighbors = self.neighbors[q];
                all | if complement { !neighbors } else { neighbors }
            }) & mask
                & !seen;
            seen |= fringe;
        }
        seen
    }

    fn largest_component(&self) -> u32 {
        let mut unseen = self.uniform;
        let mut largest = 0;
        while unseen != 0 {
            let group = self.component(unseen, false);
            unseen ^= group;
            largest = largest.max(group.count_ones());
        }
        largest
    }

    // Across disconnected components there are no CZs. Components of the
    // complement have every crossing CZ, hence only one crossing parity.
    // Keep either kind contiguous; a prime remainder keeps its physical order.
    fn partition_order(&self, mask: u128, order: &mut Vec<usize>) {
        if mask.count_ones() > 1 {
            for complement in [false, true] {
                let first = self.component(mask, complement);
                if first != mask {
                    self.partition_order(first, order);
                    self.partition_order(mask ^ first, order);
                    return;
                }
            }
        }
        order.extend(bits(mask));
    }

    fn linear_order(&self) -> Option<(Vec<usize>, u64)> {
        let mut order: Vec<_> = bits(self.final_h).collect();
        let work = match self.transition_count(&order) {
            Some(work) => work,
            None => {
                // Only revisit an ordering that would otherwise decline.
                order.clear();
                self.partition_order(self.final_h, &mut order);
                if order.windows(2).all(|w| w[0] < w[1]) {
                    return None;
                }
                self.transition_count(&order)?
            }
        };
        Some((order, work.max(1) as u64))
    }

    // Delete the next column from the current GF(2) row basis, insert the
    // next adjacency row, then re-echelonize. The number of possible future
    // parities at that cut is exactly 2^rank, even if coefficients cancel.
    fn transition_count(&self, order: &[usize]) -> Option<usize> {
        let mut basis = Vec::with_capacity(MAX_RANK + 1);
        let mut remaining = self.final_h;
        let mut work = 0;
        for &q in order {
            work += 1 << basis.len();
            remaining ^= 1 << q;
            let mut pivots = [0u128; 128];
            for row in basis.drain(..).chain([self.neighbors[q]]) {
                let mut r = row & remaining;
                while r != 0 {
                    let pivot = &mut pivots[r.trailing_zeros() as usize];
                    if *pivot == 0 {
                        *pivot = r;
                        break;
                    }
                    r ^= *pivot;
                }
            }
            basis.extend(pivots.into_iter().filter(|r| *r != 0));
            if basis.len() > MAX_RANK {
                return None;
            }
        }
        Some(work)
    }
}

struct Layer {
    wire: usize,
    // Two child indices and the CZ sign for the one branch, shared by all queries.
    branches: Vec<(u16, u16, bool)>,
    outputs: usize,
}

fn layers(graph: &Graph, order: &[usize]) -> Vec<Layer> {
    let mut keys = vec![0u128];
    let mut remaining = graph.final_h;
    order
        .iter()
        .map(|&q| {
            remaining ^= 1u128 << q;
            let mut children = HashMap::new();
            let mut child = |parity| {
                let next = children.len() as u16;
                *children.entry(parity).or_insert(next)
            };
            let branches = keys
                .iter()
                .map(|&key| {
                    let rest = key & remaining;
                    (
                        child(rest),
                        child(rest ^ (graph.neighbors[q] & remaining)),
                        key >> q & 1 != 0,
                    )
                })
                .collect();
            keys.resize(children.len(), 0);
            for (parity, i) in children {
                keys[i as usize] = parity;
            }
            Layer {
                wire: q,
                branches,
                outputs: keys.len(),
            }
        })
        .collect()
}

// Coefficients of 1, w, w², w³ where w = exp(iπ/4). Rotation through
// four slots changes the sign because w⁴ = -1.
pub(super) fn add_rotated<T>(dst: &mut [T; 4], src: &[T; 4], exponent: u8)
where
    for<'a> T: AddAssign<&'a T> + SubAssign<&'a T>,
{
    for (i, value) in src.iter().enumerate() {
        let k = i + exponent as usize;
        if k & 4 == 0 {
            dst[k & 3] += value;
        } else {
            dst[k & 3] -= value;
        }
    }
}

fn evaluate<T>(graph: &Graph, layers: &[Layer], address: u128) -> Complex64
where
    T: Clone + Zero + One + std::ops::Neg<Output = T> + Into<BigInt>,
    for<'a> T: AddAssign<&'a T> + SubAssign<&'a T>,
{
    let Some((signs, global)) = graph.project(address) else {
        return Complex64::ZERO;
    };
    let zero: [T; 4] = std::array::from_fn(|_| T::zero());
    let mut active = vec![zero.clone()];
    active[0][(global & 3) as usize] = if global & 4 == 0 { T::one() } else { -T::one() };
    let mut next = Vec::new();
    for layer in layers {
        let q = layer.wire;
        let sign = (signs >> q) as u32;
        let phase = graph.phase[q] ^ (4 * (sign & 1) as u8);
        next.clear();
        next.resize(layer.outputs, zero.clone());
        for (value, &(off, on, minus)) in active.iter().zip(&layer.branches) {
            add_rotated(&mut next[off as usize], value, 0);
            add_rotated(&mut next[on as usize], value, phase ^ (4 * u8::from(minus)));
        }
        std::mem::swap(&mut active, &mut next);
    }
    let [a, b, c, d] = active.pop().unwrap().map(Into::into);
    let power = graph.uniform.count_ones() + graph.final_h.count_ones();
    let scale = 2f64.powi(-((power / 2) as i32))
        * if power.is_multiple_of(2) {
            1.
        } else {
            FRAC_1_SQRT_2
        };
    Complex64::new(real_part(a, &b - &d) * scale, real_part(c, b + d) * scale)
}

// Compute a + b/√2 without subtracting two nearly equal rounded numbers.
// Its product with the conjugate a - b/√2 is (2a² - b²)/2 exactly.
fn real_part(a: BigInt, b: BigInt) -> f64 {
    let x = a.to_f64().unwrap();
    let y = b.to_f64().unwrap() * FRAC_1_SQRT_2;
    if x * y < 0.0 {
        let norm: BigInt = ((&a * &a) << 1) - &b * &b;
        norm.to_f64().unwrap() / (2.0 * (x - y))
    } else {
        x + y
    }
}

pub(super) fn try_batch(
    circuit: &Circuit,
    depth: usize,
    addresses: impl ExactSizeIterator<Item = u128>,
) -> Option<AmplitudeBatch> {
    if !(16..=128).contains(&circuit.num_qubits)
        || addresses.len() == 0
        || circuit.initial_state.is_some()
    {
        return None;
    }
    let graph = Graph::compile(circuit, depth)?;
    let largest = graph.largest_component();
    // Below one MiB of amplitudes per connected factor, existing compact
    // kernels are cheap even when an ordering has a tiny cut rank.
    if largest < 16 {
        return None;
    }
    let queries = addresses.len() as u64;
    let width = graph.final_h.count_ones();
    let fits = PhaseTable::fits(width, largest);
    let prefer_table = fits && PhaseTable::pays_for_batch(width, queries);
    let linear = graph.linear_order().filter(|(_, transitions)| {
        let cost = transitions.saturating_mul(queries);
        cost <= (1u64 << largest.min(48))
            && (!prefer_table || cost <= PhaseTable::setup_work(width))
    });
    if let Some((order, _)) = linear {
        let layers = layers(&graph, &order);
        // After summing f bits, each coefficient is bounded in magnitude by 2^f.
        let eval = if width < 127 {
            evaluate::<i128>
        } else {
            evaluate::<BigInt>
        };
        let values = addresses.map(|a| eval(&graph, &layers, a)).collect();
        return Some(AmplitudeBatch::new(AmplitudeBatchMethod::CutRank, values));
    }
    if !fits || (!prefer_table && !PhaseTable::pays_after_decline(circuit, depth, width, queries)) {
        return None;
    }
    let table = PhaseTable::new(
        bits(graph.final_h).collect(),
        |q| graph.phase[q],
        |q, r| graph.neighbors[q] >> r & 1 != 0,
    );
    let halves = (width + graph.uniform.count_ones()) as usize;
    let values = addresses
        .map(|address| {
            graph
                .project(address)
                .map_or(Complex64::ZERO, |(signs, phase)| {
                    table.amplitude(|q| signs >> q & 1 != 0, phase, halves)
                })
        })
        .collect();
    Some(AmplitudeBatch::new(
        AmplitudeBatchMethod::GraphPhaseWalsh,
        values,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_full_constructive_and_destructive_sums_at_128_wires() {
        let mut circuit = Circuit::new(128);
        circuit.initial_preps.fill(Some(QubitPrep::Plus));
        circuit.steps.push(
            (0..128)
                .map(|q| crate::types::Operation::new(Gate::H, vec![q], vec![]))
                .collect(),
        );
        let graph = Graph::compile(&circuit, 1).unwrap();
        let layers = layers(&graph, &bits(graph.final_h).collect::<Vec<_>>());
        // The numerator for zero is 2^128, even though the normalized
        // amplitude is only one. A fixed-width signed accumulator overflows.
        assert_eq!(evaluate::<BigInt>(&graph, &layers, 0), Complex64::ONE);
        assert_eq!(
            evaluate::<BigInt>(&graph, &layers, 1 << 127),
            Complex64::ZERO
        );
    }

    #[test]
    fn phases_before_local_preparation_and_fixed_output_bits_match_dense() {
        use crate::types::Operation;
        let mut c = Circuit::new(5);
        c.initial_preps = vec![
            Some(QubitPrep::One),
            Some(QubitPrep::Minus),
            Some(QubitPrep::Plus),
            Some(QubitPrep::Zero),
            Some(QubitPrep::One),
        ];
        let mut push = |id, qubits, params| c.steps.push(vec![Operation::new(id, qubits, params)]);
        push(Gate::ZPow, vec![0], vec![-0.25]); // Global on a known one.
        push(Gate::CZ, vec![0, 4], vec![]); // Both controls are known ones.
        push(Gate::CZ, vec![0, 1], vec![]); // Known one acts on an active leg.
        push(Gate::CZ, vec![3, 2], vec![]); // Known zero acts trivially.
        push(Gate::H, vec![0], vec![]);
        push(Gate::CZ, vec![0, 2], vec![]);
        push(Gate::ZPow, vec![1], vec![1.75]);
        push(Gate::H, vec![1], vec![]);
        push(Gate::SqrtZ, vec![0], vec![]);
        push(Gate::H, vec![0], vec![]);
        for depth in 0..=c.steps.len() {
            let graph = Graph::compile(&c, depth).unwrap();
            let compiled = layers(&graph, &bits(graph.final_h).collect::<Vec<_>>());
            let dense = c.run_readout_prefix(depth).final_state_vector.unwrap();
            for (address, expected) in dense.iter().enumerate() {
                let value = evaluate::<i128>(&graph, &compiled, address as u128);
                let expected = Complex64::new(expected.re.into(), expected.im.into());
                assert!(
                    (value - expected).norm() < 2e-6,
                    "depth {depth}, address {address}"
                );
            }
        }
        c.steps
            .push(vec![Operation::new(Gate::CZ, vec![0, 2], vec![])]);
        assert!(Graph::compile(&c, c.steps.len()).is_none());
    }

    #[test]
    fn reordered_layers_recover_shuffled_cuts_and_fixed_output_phases() {
        let mut logical = Graph {
            neighbors: [0; 128],
            phase: [0; 128],
            initial_ones: 0,
            uniform: u64::MAX.into(),
            final_h: u64::MAX.into(),
            global: 3,
        };
        let wire = |i: usize| i.reverse_bits() >> (usize::BITS - 6);
        let remap = |mask| bits(mask).fold(0u128, |out, q| out | (1 << wire(q)));
        for i in 0usize..64 {
            logical.phase[i] = (3 * i % 8) as u8;
            for j in 0usize..64 {
                if i != j && (i ^ j).ilog2() % 2 == 1 {
                    logical.neighbors[i] |= 1 << j;
                }
            }
        }
        for fixed in [0, 0x0101_0101_0101_0101] {
            logical.final_h = logical.uniform ^ fixed;
            let mut physical = Graph {
                neighbors: [0; 128],
                phase: [0; 128],
                initial_ones: 0,
                uniform: logical.uniform,
                final_h: remap(logical.final_h),
                global: logical.global,
            };
            for i in 0..64 {
                physical.neighbors[wire(i)] = remap(logical.neighbors[i]);
                physical.phase[wire(i)] = logical.phase[i];
            }
            let mut order: Vec<_> = bits(physical.final_h).collect();
            assert!(physical.transition_count(&order).is_none());
            order.clear();
            physical.partition_order(physical.final_h, &mut order);
            assert!(physical.transition_count(&order).is_some());
            let logical_layers = layers(&logical, &bits(logical.final_h).collect::<Vec<_>>());
            let physical_layers = layers(&physical, &order);
            for query in [0, 1, 0x5354_9917_cd3a_390d, u64::MAX.into()] {
                assert_eq!(
                    evaluate::<i128>(&physical, &physical_layers, remap(query)),
                    evaluate::<i128>(&logical, &logical_layers, query)
                );
            }
        }
    }

    #[test]
    fn conjugate_norm_recovers_amplitude_below_binary64_cancellation() {
        // (1+√2)^81 has enough digits for direct floating subtraction to lose
        // its conjugate. The exact norm of this odd power is -1.
        let (mut a, mut b) = (BigInt::one(), BigInt::zero());
        for _ in 0..81 {
            (a, b) = (&a + (&b << 1), &a + &b);
        }
        let expected =
            -1.0 / (a.to_f64().unwrap() + std::f64::consts::SQRT_2 * b.to_f64().unwrap());
        assert!((real_part(a, -(b << 1usize)) / expected - 1.).abs() < 1e-15);
    }
}
