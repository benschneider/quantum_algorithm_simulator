//! Graph-phase contraction. A complete join contributes a minus sign exactly
//! when the selected bits on both sides have odd parity.
mod frontier;

use super::amplitude::{AmplitudeBatch, AmplitudeBatchMethod};
use super::cut_rank::{compile_phases, Wire};
use super::phase_walsh::{local_phases, walsh_coefficients, PhaseTable};
use super::Circuit;
use crate::{BasisIndex, ScaledAmplitude};
use num_bigint::{BigInt, BigUint};
use num_complex::Complex64;
use num_traits::{One, ToPrimitive, Zero};
use std::{borrow::Cow, f64::consts::FRAC_1_SQRT_2};

// Bounds the packed adjacency at 512 KiB and limits recursion on very
// unbalanced prime/module decompositions before falling back to the plan.
const MAX_WIRES: usize = 2048;
const MAX_DEPTH: usize = 64;
// At most 1,024 local paths or an 8 KiB signed Walsh table per residual.
const MAX_RESIDUAL_WIRES: usize = 10;

enum Node {
    Wire(usize),
    Combine {
        left: usize,
        right: usize,
        join: bool,
    },
    Residual(Box<Residual>),
    Frontier(Box<frontier::Frontier>),
}

struct Residual {
    wires: Box<[usize]>,
    table: ResidualTable,
}

enum ResidualTable {
    Phases(Box<[u8]>),
    Walsh(Box<[[i16; 4]]>),
}

// Extract all components of the induced graph or its complement. Restrict
// every expansion to unseen vertices so each vertex is expanded only once.
fn components(rows: &[BigUint], region: &BigUint, complement: bool) -> Vec<BigUint> {
    let mut unseen = region.clone();
    let mut groups = Vec::new();
    while let Some(start) = unseen.trailing_zeros() {
        let mut todo = BigUint::one() << start as usize;
        unseen.set_bit(start, false);
        let mut group = todo.clone();
        while let Some(q) = todo.trailing_zeros() {
            todo.set_bit(q, false);
            let neighbors = &unseen & &rows[q as usize];
            let next = if complement {
                &unseen ^ neighbors
            } else {
                neighbors
            };
            unseen ^= &next;
            group |= &next;
            todo |= next;
        }
        groups.push(group);
    }
    groups
}

fn combine(nodes: &mut Vec<Node>, children: &[usize], join: bool) -> usize {
    if children.len() == 1 {
        return children[0];
    }
    let (a, b) = children.split_at(children.len() / 2);
    let left = combine(nodes, a, join);
    let right = combine(nodes, b, join);
    nodes.push(Node::Combine { left, right, join });
    nodes.len() - 1
}

fn partition(
    rows: &[BigUint],
    wires: &[Wire],
    region: &BigUint,
    depth: usize,
    nodes: &mut Vec<Node>,
    extra_work_left: &mut u64,
    queries: u64,
) -> Option<usize> {
    let width = region.count_ones();
    if width == 1 {
        nodes.push(Node::Wire(region.trailing_zeros()? as usize));
        return Some(nodes.len() - 1);
    }
    if depth == MAX_DEPTH {
        return None;
    }
    for join in [false, true] {
        let groups = components(rows, region, join);
        if groups.len() > 1 {
            let children = groups
                .iter()
                .map(|g| partition(rows, wires, g, depth + 1, nodes, extra_work_left, queries))
                .collect::<Option<Vec<_>>>()?;
            return Some(combine(nodes, &children, join));
        }
    }
    // Every outside vertex couples to either none or all of this region:
    // that invariant is preserved by both kinds of recursive split. Its
    // exact interface to the parent is still just even/odd path parity.
    if width > MAX_RESIDUAL_WIRES as u64 {
        let plan = frontier::Frontier::compile(rows, wires, region, queries, extra_work_left)?;
        nodes.push(Node::Frontier(Box::new(plan)));
        return Some(nodes.len() - 1);
    }
    // A direct query visits each assignment. A Walsh stage visits each
    // packed four-i16 coefficient once, and there is one stage per wire.
    let transform_work = width;
    let prepare_walsh = queries > transform_work;
    let work = (1 + queries.min(transform_work)) * (1 << width);
    *extra_work_left = extra_work_left.checked_sub(work)?;
    let mut local = Vec::new();
    let mut remaining = region.clone();
    while let Some(q) = remaining.trailing_zeros() {
        local.push(q as usize);
        remaining.set_bit(q, false);
    }
    let phases = local_phases(&local, |q| wires[q].phase, |q, r| rows[q].bit(r as u64));
    let table = if prepare_walsh {
        ResidualTable::Walsh(walsh_coefficients(&phases))
    } else {
        ResidualTable::Phases(phases.into_boxed_slice())
    };
    nodes.push(Node::Residual(Box::new(Residual {
        wires: local.into_boxed_slice(),
        table,
    })));
    Some(nodes.len() - 1)
}

// Coefficients of 1, w, w², w³ with w⁴ = -1.
type Coeff = [BigInt; 4];

impl Residual {
    fn parity_sums(&self, address: &BasisIndex) -> [Coeff; 2] {
        let signs = self.wires.iter().enumerate().fold(0usize, |mask, (i, &q)| {
            mask | (usize::from(address.bit(q as u64)) << i)
        });
        let sums = match &self.table {
            ResidualTable::Phases(phases) => {
                let mut sums = [[0i16; 4]; 2];
                for (path, &phase) in phases.iter().enumerate() {
                    let parity = (path.count_ones() & 1) as usize;
                    let negative = u32::from(phase >> 2) ^ ((path & signs).count_ones() & 1);
                    sums[parity][(phase & 3) as usize] += 1 - 2 * negative as i16;
                }
                sums
            }
            ResidualTable::Walsh(values) => {
                // W(s) sums both parity classes. Complementing all signs
                // negates exactly the odd assignments, so each half is integral.
                let a = values[signs];
                let b = values[signs ^ (values.len() - 1)];
                [
                    std::array::from_fn(|i| (a[i] + b[i]) / 2),
                    std::array::from_fn(|i| (a[i] - b[i]) / 2),
                ]
            }
        };
        sums.map(|coefficients| coefficients.map(BigInt::from))
    }
}

fn root(phase: u8) -> Coeff {
    let mut value = Coeff::default();
    value[(phase & 3) as usize] = BigInt::from(if phase & 4 == 0 { 1 } else { -1 });
    value
}

fn accumulate(dst: &mut Coeff, a: &Coeff, b: &Coeff, negative: bool) {
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if y.is_zero() {
                continue;
            }
            if (i + j >= 4) ^ negative {
                dst[(i + j) & 3] -= x * y;
            } else {
                dst[(i + j) & 3] += x * y;
            }
        }
    }
}

fn merge([ae, ao]: &[Coeff; 2], [be, bo]: &[Coeff; 2], join: bool) -> [Coeff; 2] {
    let [mut even, mut odd] = <[Coeff; 2]>::default();
    accumulate(&mut even, ae, be, false);
    accumulate(&mut even, ao, bo, join);
    accumulate(&mut odd, ae, bo, false);
    accumulate(&mut odd, ao, be, false);
    [even, odd]
}

// Convert a BigInt with a separate binary exponent; even the exact conjugate
// norm may exceed binary64 before dividing by the positive denominator.
fn leading(value: &BigInt) -> (f64, i64) {
    let shift = value.bits().saturating_sub(64) as usize;
    let mantissa = (value >> shift).to_f64().unwrap();
    (mantissa, shift as i64)
}

fn normalized_part(a: BigInt, b: BigInt, halves: usize) -> f64 {
    let (x, ex) = leading(&a);
    let (y, ey) = leading(&b);
    let e = ex.max(ey);
    let x = x * 2.0f64.powi((ex - e) as i32);
    let y = y * FRAC_1_SQRT_2 * 2.0f64.powi((ey - e) as i32);
    let (value, shift) = if (a.sign() != b.sign()) && !a.is_zero() && !b.is_zero() {
        // (a+b/√2)(a-b/√2) = (2a²-b²)/2, evaluated exactly.
        let norm = ((&a * &a) << 1) - &b * &b;
        let (m, ne) = leading(&norm);
        (m / (2.0 * (x - y)), ne - e)
    } else {
        (x + y, e)
    };
    ScaledAmplitude::from_half_power(Complex64::new(value, 0.0), halves)
        .shifted(shift)
        .to_complex64()
        .re
}

pub(super) fn try_batch<'a>(
    circuit: &Circuit,
    depth: usize,
    addresses: impl ExactSizeIterator<Item = Cow<'a, BasisIndex>>,
) -> Option<AmplitudeBatch> {
    let n = circuit.num_qubits;
    if n > MAX_WIRES || circuit.initial_state.is_some() {
        return None;
    }
    let mut rows = vec![BigUint::zero(); n];
    // Once any historical component becomes expensive, stop tracking sizes.
    // Cancelled edges can only lower this bound; the final graph is checked below.
    let mut groups = vec![-1isize; n];
    let mut potentially_large = false;
    let (wires, global) = compile_phases(circuit, depth, |a, b| {
        if !potentially_large {
            let root = |mut i: usize| {
                while groups[i] >= 0 {
                    i = groups[i] as usize;
                }
                i
            };
            let (mut x, mut y) = (root(a), root(b));
            if x != y {
                if groups[x] > groups[y] {
                    std::mem::swap(&mut x, &mut y);
                }
                groups[x] += groups[y];
                groups[y] = x as isize;
                potentially_large = groups[x] <= -16;
            }
        }
        let on = !rows[a].bit(b as u64);
        rows[a].set_bit(b as u64, on);
        rows[b].set_bit(a as u64, on);
    })?;
    if !potentially_large {
        return None;
    }
    let mut uniform = BigUint::zero();
    let mut required = BigUint::zero();
    let mut fixed = BigUint::zero();
    let mut free = BigUint::zero();
    for (q, w) in wires.iter().enumerate() {
        if w.uniform {
            uniform.set_bit(q as u64, true);
            if w.final_h {
                free.set_bit(q as u64, true);
            }
        } else {
            fixed.set_bit(q as u64, true);
            if w.one {
                required.set_bit(q as u64, true);
            }
        }
    }
    if free.is_zero() {
        return None;
    }
    let groups = components(&rows, &uniform, false);
    let largest = groups.iter().map(BigUint::count_ones).max()?;
    if largest < 16 {
        return None;
    }
    let pinned = &uniform ^ &free;
    let halves = (uniform.count_ones() + free.count_ones()) as usize;
    let queries = addresses.len() as u64;
    // Pinned paths induce the same global phase and character for either kernel.
    let project = |read: &mut dyn FnMut(&BasisIndex, u8) -> Complex64| {
        addresses
            .map(|mut signs| {
                if (signs.as_ref() & &fixed) != required {
                    return Complex64::ZERO;
                }
                let mut phase = global;
                let mut ones = signs.as_ref() & &pinned;
                while let Some(q) = ones.trailing_zeros() {
                    ones.set_bit(q, false);
                    // A pinned one applies Z to each neighbor. A previously
                    // visited pinned neighbor has already flipped this sign.
                    phase = (phase + wires[q as usize].phase + 4 * u8::from(!signs.bit(q))) % 8;
                    *signs.to_mut() ^= &rows[q as usize];
                }
                read(&signs, phase)
            })
            .collect()
    };
    let free_width = free.count_ones() as u32;
    let table_fits = PhaseTable::fits(free_width, largest as u32);
    let prefer_table = table_fits && PhaseTable::pays_for_batch(free_width, queries);
    let tree = || {
        // Query work follows participating wires. A wide fixed spectator mask
        // incurs a packed comparison; each pinned one can flip a packed row.
        let query_work = uniform.count_ones()
            + fixed.bits().div_ceil(64)
            + pinned.count_ones() * (n as u64).div_ceil(64);
        let work_limit = 1u64 << largest.min(48);
        let mut extra_work_left = work_limit.checked_sub(query_work.saturating_mul(queries))?;
        let mut nodes = Vec::with_capacity(2 * free.count_ones() as usize);
        let free_groups = if pinned.is_zero() {
            groups
        } else {
            components(&rows, &free, false)
        };
        let children = free_groups
            .iter()
            .map(|g| {
                partition(
                    &rows,
                    &wires,
                    g,
                    0,
                    &mut nodes,
                    &mut extra_work_left,
                    queries,
                )
            })
            .collect::<Option<Vec<_>>>()?;
        combine(&mut nodes, &children, false);
        Some(nodes)
    };
    if !prefer_table {
        if let Some(nodes) = tree() {
            let contract = if repeated_leaf_pairs(&nodes, &wires) {
                shared_parities
            } else {
                direct_parities
            };
            let values = project(&mut |signs, phase| {
                physical_amplitude(contract(&nodes, &wires, signs), phase, halves)
            });
            return Some(AmplitudeBatch::new(
                AmplitudeBatchMethod::CutRankTree,
                values,
            ));
        }
        if !table_fits || !PhaseTable::pays_after_decline(circuit, depth, free_width, queries) {
            return None;
        }
    }
    let local = (0..n).filter(|&q| free.bit(q as u64)).collect();
    let table = PhaseTable::new(local, |q| wires[q].phase, |q, r| rows[q].bit(r as u64));
    let values =
        project(&mut |signs, phase| table.amplitude(|q| signs.bit(q as u64), phase, halves));
    Some(AmplitudeBatch::new(
        AmplitudeBatchMethod::GraphPhaseWalsh,
        values,
    ))
}

// Each leaf has one of two possible signed phases for every output address.
// Count a guaranteed lower bound on reusable leaf pairs without computing
// coefficients or examining the addresses. Larger equal subtrees also share.
fn repeated_leaf_pairs(nodes: &[Node], wires: &[Wire]) -> bool {
    let minimum = (nodes.len() / 16).max(8);
    let mut counts = [[[0u8; 4]; 4]; 2];
    let mut repeats = 0;
    for node in nodes {
        if let Node::Combine { left, right, join } = *node {
            if let (Node::Wire(a), Node::Wire(b)) = (&nodes[left], &nodes[right]) {
                let a = usize::from(wires[*a].phase & 3);
                let b = usize::from(wires[*b].phase & 3);
                let count = &mut counts[usize::from(join)][a.min(b)][a.max(b)];
                let variants = if a == b { 3 } else { 4 };
                if *count == variants {
                    repeats += 1;
                    if repeats >= minimum {
                        return true;
                    }
                } else {
                    *count += 1;
                }
            }
        }
    }
    false
}

fn shared_parities(nodes: &[Node], wires: &[Wire], address: &BasisIndex) -> [Coeff; 2] {
    let mut ids: Vec<usize> = Vec::with_capacity(nodes.len());
    let mut values = (0..8).map(|p| [root(0), root(p)]).collect::<Vec<_>>();
    let mut pairs = std::collections::HashMap::new();
    for node in nodes {
        let id = match *node {
            Node::Wire(q) => usize::from(wires[q].phase ^ (4 * u8::from(address.bit(q as u64)))),
            Node::Frontier(ref plan) => {
                values.push(plan.parity_sums(address));
                values.len() - 1
            }
            Node::Residual(ref module) => {
                values.push(module.parity_sums(address));
                values.len() - 1
            }
            Node::Combine { left, right, join } => {
                // A join and disjoint union are both commutative. Equal keys
                // identify equal exact parity sums by induction from the leaves.
                let (a, b) = (ids[left], ids[right]);
                *pairs.entry((a.min(b), a.max(b), join)).or_insert_with(|| {
                    values.push(merge(&values[a], &values[b], join));
                    values.len() - 1
                })
            }
        };
        ids.push(id);
    }
    values.swap_remove(*ids.last().unwrap())
}

fn direct_parities(nodes: &[Node], wires: &[Wire], address: &BasisIndex) -> [Coeff; 2] {
    let mut values = Vec::<Option<[Coeff; 2]>>::with_capacity(nodes.len());
    for node in nodes {
        let value = match *node {
            Node::Wire(q) => {
                let sign = u8::from(address.bit(q as u64));
                [root(0), root(wires[q].phase ^ (4 * sign))]
            }
            Node::Residual(ref module) => module.parity_sums(address),
            Node::Frontier(ref plan) => plan.parity_sums(address),
            Node::Combine { left, right, join } => {
                let a = values[left].take().unwrap();
                let b = values[right].take().unwrap();
                merge(&a, &b, join)
            }
        };
        values.push(Some(value));
    }
    values.pop().unwrap().unwrap()
}

fn physical_amplitude([mut even, odd]: [Coeff; 2], global: u8, halves: usize) -> Complex64 {
    for (a, b) in even.iter_mut().zip(odd) {
        *a += b;
    }
    let mut result = Coeff::default();
    super::cut_rank::add_rotated(&mut result, &even, global);
    let [a, b, c, d] = result;
    Complex64::new(
        normalized_part(a, &b - &d, halves),
        normalized_part(c, b + d, halves),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_subtrees_match_direct_sums_with_arbitrary_output_signs() {
        let wires = (0..64)
            .map(|q| Wire {
                phase: 1 + 4 * (q % 2),
                ..Wire::default()
            })
            .collect::<Vec<_>>();
        let mut nodes = (0..64).map(Node::Wire).collect::<Vec<_>>();
        let leaves = (0..64).collect::<Vec<_>>();
        let left = combine(&mut nodes, &leaves[..32], false);
        let right = combine(&mut nodes, &leaves[32..], true);
        nodes.push(Node::Combine {
            left,
            right,
            join: true,
        });
        assert!(repeated_leaf_pairs(&nodes, &wires));
        for bits in [0u64, u64::MAX, 0x6435_e0c1_7818_5920, 1 << 63] {
            let address = BasisIndex::from(bits);
            assert_eq!(
                shared_parities(&nodes, &wires, &address),
                direct_parities(&nodes, &wires, &address)
            );
        }

        let mut comb = vec![Node::Wire(0)];
        let mut previous = 0;
        for q in 1..64 {
            let leaf = comb.len();
            comb.push(Node::Wire(q));
            comb.push(Node::Combine {
                left: previous,
                right: leaf,
                join: q % 2 == 1,
            });
            previous = leaf + 1;
        }
        assert!(!repeated_leaf_pairs(&comb, &wires));
    }

    #[test]
    fn local_walsh_table_matches_direct_exact_parities_on_every_address() {
        let wires = (0usize..10).map(|i| 3 * i + 130).collect::<Box<[_]>>();
        let phases = (0u32..1024)
            .map(|x| {
                let cz = (x & (x >> 1)).count_ones() + (x & (x >> 4)).count_ones();
                ((x.count_ones() + 3 * (x & 341).count_ones() + 4 * cz) % 8) as u8
            })
            .collect::<Box<[_]>>();
        let walsh = Residual {
            wires: wires.clone(),
            table: ResidualTable::Walsh(walsh_coefficients(&phases)),
        };
        let direct = Residual {
            wires,
            table: ResidualTable::Phases(phases),
        };
        for signs in 0usize..1024 {
            let mut address = BasisIndex::zero();
            for (i, &q) in direct.wires.iter().enumerate() {
                address.set_bit(q as u64, (signs & (1 << i)) != 0);
            }
            assert_eq!(direct.parity_sums(&address), walsh.parity_sums(&address));
        }
    }

    #[test]
    fn normalization_preserves_large_coefficients_and_subnormal_results() {
        let scale = BigInt::one() << 2048;
        assert_eq!(normalized_part(scale, BigInt::zero(), 4096), 1.0);
        assert_eq!(
            normalized_part(BigInt::one(), BigInt::zero(), 2148),
            f64::from_bits(1)
        );
        let (mut a, mut b) = (BigInt::one(), BigInt::zero());
        for _ in 0..81 {
            (a, b) = (&a + (&b << 1), &a + &b);
        }
        let expected =
            -1.0 / (a.to_f64().unwrap() + std::f64::consts::SQRT_2 * b.to_f64().unwrap());
        // The exact conjugate norm is -2^(2*1300+1).
        let got = normalized_part(a << 1300, -(b << 1301usize), 2600);
        assert!((got / expected - 1.0).abs() < 1e-14);
    }
}
