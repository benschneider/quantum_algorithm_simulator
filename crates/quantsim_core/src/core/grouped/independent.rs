//! Terminal Hadamards on an independent set of a phase graph. Conditioning on
//! the exterior bits leaves a product of single-wire transforms. Forest
//! messages answer support queries, conditioning on one exterior bit when needed.
use super::leaf_product::normalized_coefficient;
use crate::core::circuit::phase::{unit_phase, QuadraticPhase};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng};
use smallvec::{smallvec, SmallVec};
use std::{ops::Range, sync::OnceLock};

#[derive(Debug, Clone, Copy, Default)]
struct Edge {
    wire: u32,
    turn: u8,
}

#[derive(Clone, Debug)]
struct Cut {
    control: u32,
    // Control-to-target edges omitted from the forest, indexed in neighbors.
    edges: Range<usize>,
}

#[derive(Clone, Debug)]
pub(super) struct Independent {
    targets: Vec<u32>, // Authored H order is also the grouped wide draw order.
    target: Vec<bool>,
    signs: Vec<u8>, // Input phase in quarter turns.
    offsets: Vec<usize>,
    neighbors: Vec<Edge>,
    // Each child follows its parent. A root points to itself with zero turn.
    traversal: Vec<(u32, Edge)>,
    cut: Option<Cut>,
    minimum: OnceLock<Vec<bool>>,
}

impl Independent {
    pub(super) fn new(form: &QuadraticPhase, width: usize, targets: Vec<u32>) -> Option<Self> {
        let mut target = vec![false; width];
        for &q in &targets {
            target[q as usize] = true;
        }
        let mut signs = vec![0; width];
        for &(q, w) in form.linear() {
            signs[q as usize] = w / 2;
        }
        let mut offsets = vec![0; width + 1];
        for &(q, r, _) in form.pairs() {
            match (target[q as usize], target[r as usize]) {
                (true, true) => return None,
                (false, false) => continue,
                _ => {
                    offsets[q as usize + 1] += 1;
                    offsets[r as usize + 1] += 1;
                }
            }
        }
        for q in 0..width {
            offsets[q + 1] += offsets[q];
        }
        let mut neighbors = vec![Edge::default(); offsets[width]];
        let mut cursor = offsets[..width].to_vec();
        for &(q, r, w) in form.pairs() {
            if target[q as usize] != target[r as usize] {
                for (a, b) in [(q, r), (r, q)] {
                    neighbors[cursor[a as usize]] = Edge {
                        wire: b,
                        turn: w as u8,
                    };
                    cursor[a as usize] += 1;
                }
            }
        }
        let mut readout = Self {
            targets,
            target,
            signs,
            offsets,
            neighbors,
            traversal: Vec::with_capacity(width),
            cut: None,
            minimum: OnceLock::new(),
        };
        let chords = readout.spanning_forest(None)?;
        readout.cut = match chords.as_slice() {
            [] => None,
            [chord] => Some(chord.clone()),
            _ => Some(readout.two_cycle_cut()?),
        };
        Some(readout)
    }

    // Count independent cycles using the edges omitted by breadth-first
    // traversal. Only the control end records an omitted edge. A pre-marked
    // control is never visited, so all its incident edges are excluded.
    fn spanning_forest(&mut self, skip: Option<u32>) -> Option<SmallVec<[Cut; 2]>> {
        let width = self.target.len();
        let mut seen = vec![false; width];
        if let Some(q) = skip {
            seen[q as usize] = true;
        }
        let mut chords = SmallVec::new();
        self.traversal.clear();
        for root in 0..width as u32 {
            if std::mem::replace(&mut seen[root as usize], true) {
                continue;
            }
            let mut next = self.traversal.len();
            self.traversal.push((
                root,
                Edge {
                    wire: root,
                    turn: 0,
                },
            ));
            while next < self.traversal.len() {
                let (q, parent) = self.traversal[next];
                next += 1;
                for i in self.offsets[q as usize]..self.offsets[q as usize + 1] {
                    let edge = self.neighbors[i];
                    if edge.wire == parent.wire {
                        continue;
                    }
                    if std::mem::replace(&mut seen[edge.wire as usize], true) {
                        if !self.target[q as usize] {
                            if chords.len() == 2 {
                                return None;
                            }
                            chords.push(Cut {
                                control: q,
                                edges: i..i + 1,
                            });
                        }
                        continue;
                    }
                    self.traversal.push((
                        edge.wire,
                        Edge {
                            wire: q,
                            turn: edge.turn,
                        },
                    ));
                }
            }
        }
        Some(chords)
    }

    fn two_cycle_cut(&mut self) -> Option<Cut> {
        // Strip trees to expose the cyclic core. A vertex that destroys two
        // independent cycles must have at least three remaining neighbors.
        // At rank two at most two vertices qualify. Test each by deletion.
        let mut degree: Vec<_> = self.offsets.windows(2).map(|w| w[1] - w[0]).collect();
        let mut leaves: Vec<_> = (0..degree.len()).filter(|&q| degree[q] == 1).collect();
        while let Some(q) = leaves.pop() {
            degree[q] = 0;
            for edge in self.edges(q) {
                let d = &mut degree[edge.wire as usize];
                if *d != 0 {
                    *d -= 1;
                    if *d == 1 {
                        leaves.push(edge.wire as usize);
                    }
                }
            }
        }
        for (q, d) in degree.into_iter().enumerate() {
            if d >= 3 && !self.target[q] && self.spanning_forest(Some(q as u32))?.is_empty() {
                return Some(Cut {
                    control: q as u32,
                    edges: self.offsets[q]..self.offsets[q + 1],
                });
            }
        }
        None
    }

    fn edges(&self, q: usize) -> &[Edge] {
        &self.neighbors[self.offsets[q]..self.offsets[q + 1]]
    }

    pub(super) fn targets(&self) -> &[u32] {
        &self.targets
    }

    fn phase(&self, q: usize, bit: &impl Fn(u32) -> bool) -> u8 {
        self.edges(q).iter().fold(self.signs[q], |p, edge| {
            p.wrapping_add(u8::from(bit(edge.wire)) * edge.turn)
        }) & 3
    }

    pub(super) fn coefficient(
        &self,
        form: &QuadraticPhase,
        bit: impl Fn(u32) -> bool,
    ) -> Option<(usize, u8)> {
        let mut exponent = form.exponent(|q| !self.target[q as usize] && bit(q));
        let mut free = self.target.len();
        for &q in &self.targets {
            match (self.phase(q as usize, &bit) + 2 * u8::from(bit(q))) & 3 {
                0 => free -= 1,
                1 => exponent = exponent.wrapping_add(1),
                2 => return None,
                _ => exponent = exponent.wrapping_sub(1),
            }
        }
        Some((free, exponent & 7))
    }

    pub(super) fn amplitude(&self, form: &QuadraticPhase, bit: impl Fn(u32) -> bool) -> Complex64 {
        self.coefficient(form, bit)
            .map_or(Complex64::ZERO, |(free, exp)| {
                normalized_coefficient(free, exp)
            })
    }

    pub(super) fn grouped_amplitude(
        &self,
        form: &QuadraticPhase,
        bit: impl Fn(u32) -> bool,
        component: f64,
    ) -> Complex64 {
        let Some((free, exponent)) = self.coefficient(form, bit) else {
            return Complex64::ZERO;
        };
        // A forced target doubles a component. Each pair of quarter-turn
        // branches also doubles it, leaving either one or two nonzero components.
        let forced = self.target.len() - free;
        let shift = (self.targets.len() + forced) / 2;
        let value = component * (1u64 << shift) as f64;
        let phase = unit_phase(exponent);
        let signed = |axis: f64| {
            if axis == 0.0 {
                0.0
            } else {
                value.copysign(axis)
            }
        };
        Complex64::new(signed(phase.re), signed(phase.im))
    }

    pub(super) fn probability_one(&self, q: usize) -> f32 {
        if !self.target[q] {
            return 0.5;
        }
        // P(1) = (1 - Re E[i^phase]) / 2 for independent fair exterior bits.
        let mut mean = unit_phase(2 * self.signs[q]);
        for e in self.edges(q) {
            mean *= (Complex64::ONE + unit_phase(2 * e.turn)) * 0.5;
        }
        ((1.0 - mean.re) * 0.5) as f32
    }

    pub(super) fn sample(&self, wires: &[u32], rng: &mut StdRng, mut set: impl FnMut(u32)) {
        let mut exterior: SmallVec<[u64; 4]> = smallvec![0; wires.len().div_ceil(64)];
        for (q, &wire) in wires.iter().enumerate() {
            if !self.target[q] && rng.gen::<bool>() {
                exterior[q / 64] |= 1 << (q % 64);
                set(wire);
            }
        }
        for &q in &self.targets {
            let p = self.phase(q as usize, &|a| {
                exterior[a as usize / 64] >> (a % 64) & 1 != 0
            });
            if p == 2 || (p & 1 != 0 && rng.gen::<bool>()) {
                set(wires[q as usize]);
            }
        }
    }

    // Bottom-up feasibility for a partially fixed output. A control sends the
    // mask of its feasible bits; a target accumulates the mask of its feasible
    // phase residues. The only forbidden residue for target y is 2 - 2y.
    fn feasible(&self, allowed: &[u8], messages: &mut [u8]) -> bool {
        self.forest_feasible(allowed, messages, 0)
            || (self.cut.is_some() && self.forest_feasible(allowed, messages, 1))
    }

    fn forest_feasible(&self, allowed: &[u8], messages: &mut [u8], control_bit: u8) -> bool {
        for (q, msg) in messages.iter_mut().enumerate() {
            *msg = if self.target[q] {
                1 << self.signs[q]
            } else {
                allowed[q]
            };
        }
        if let Some(cut) = &self.cut {
            // Given this bit, each omitted edge adds a known target phase.
            let control = cut.control as usize;
            messages[control] &= 1 << control_bit;
            if messages[control] == 0 {
                return false;
            }
            if control_bit == 1 {
                for edge in &self.neighbors[cut.edges.clone()] {
                    let q = edge.wire as usize;
                    messages[q] = 1 << ((self.signs[q] + edge.turn) & 3);
                }
            }
        }
        for &(q, parent) in self.traversal.iter().rev() {
            let q = q as usize;
            let root = q == parent.wire as usize;
            let msg = messages[q];
            if msg == 0 {
                return false;
            }
            let above = &mut messages[parent.wire as usize];
            if self.target[q] {
                let accepts = |parent_bit: u8| {
                    let forbidden = match allowed[q] {
                        1 => 2,
                        2 => 0,
                        _ => return true,
                    };
                    let residue = (forbidden + 4 - parent.turn * parent_bit) & 3;
                    msg != (1 << residue)
                };
                if root {
                    if !accepts(0) {
                        return false;
                    }
                } else {
                    *above &= u8::from(accepts(0)) | (u8::from(accepts(1)) << 1);
                }
            } else if !root {
                let phases = *above;
                let shifted = ((phases << parent.turn) | (phases >> (4 - parent.turn))) & 15;
                *above = (if msg & 1 != 0 { phases } else { 0 })
                    | (if msg & 2 != 0 { shifted } else { 0 });
            }
        }
        true
    }

    // Greedily fix the most significant physical bit whose zero branch still
    // has support. The forest messages avoid enumerating exterior assignments.
    fn first(&self, wires: &[u32]) -> &[bool] {
        self.minimum.get_or_init(|| {
            if self.targets.iter().all(|&q| self.signs[q as usize] != 2) {
                return vec![false; wires.len()];
            }
            let mut order: Vec<_> = (0..wires.len()).collect();
            order.sort_unstable_by_key(|&q| std::cmp::Reverse(wires[q]));
            let mut allowed = vec![3; wires.len()];
            let mut messages = vec![0; wires.len()];
            for q in order {
                allowed[q] = 1;
                if !self.feasible(&allowed, &mut messages) {
                    allowed[q] = 2;
                }
            }
            allowed.into_iter().map(|bits| bits == 2).collect()
        })
    }

    pub(super) fn support(&self, wires: &[u32], mut set: impl FnMut(u32)) -> Option<u32> {
        let first = self.first(wires);
        let mut varying = None;
        for (q, &wire) in wires.iter().enumerate() {
            if first[q] {
                set(wire);
            }
            if !self.target[q] || !self.edges(q).is_empty() {
                varying = Some(varying.map_or(wire, |v: u32| v.min(wire)));
            }
        }
        varying
    }

    pub(super) fn reference_phase(&self, form: &QuadraticPhase, wires: &[u32]) -> Complex64 {
        let first = self.first(wires);
        let (_, exp) = self
            .coefficient(form, |q| first[q as usize])
            .expect("minimum is occupied");
        unit_phase(exp)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eligibility_depends_on_target_incidence() {
        let targets = vec![0, 2];
        let form = |extra| {
            let mut edges = vec![(0, 1, 1), (2, 1, 1), (2, 3, 3)];
            edges.push(extra);
            QuadraticPhase::new(vec![0; 4], edges)
        };
        // An exterior-only edge adds a circuit cycle but does not couple
        // the two conditional outputs once their controls are fixed.
        assert!(Independent::new(&form((1, 3, 1)), 4, targets.clone())
            .unwrap()
            .cut
            .is_none());
        assert!(Independent::new(&form((0, 3, 1)), 4, targets.clone())
            .unwrap()
            .cut
            .is_some());
        assert!(Independent::new(&form((0, 2, 1)), 4, targets).is_none());
        let two_cycles = QuadraticPhase::new(
            vec![0; 5],
            vec![
                (0, 1, 1),
                (0, 3, 1),
                (0, 4, 1),
                (2, 1, 1),
                (2, 3, 1),
                (2, 4, 1),
            ],
        );
        assert!(Independent::new(&two_cycles, 5, vec![0, 2]).is_none());

        let mut disjoint = vec![
            (0, 1, 1),
            (1, 2, 1),
            (2, 3, 1),
            (3, 0, 1),
            (4, 5, 1),
            (5, 6, 1),
            (6, 7, 1),
            (7, 4, 1),
        ];
        for connected in [false, true] {
            if connected {
                disjoint.push((3, 4, 1));
            }
            let form = QuadraticPhase::new(vec![0; 8], disjoint.clone());
            assert!(Independent::new(&form, 8, vec![0, 2, 4, 6]).is_none());
        }
    }

    #[test]
    fn admission_matches_exhaustive_cycle_space() {
        // An even-degree edge subset is in the binary cycle space. Enumerate
        // all its elements independently of the production spanning forest.
        let cycle_space_size = |edges: u16| {
            let mut subset = edges;
            let mut count = 1; // The empty subset.
            while subset != 0 {
                let mut parity = 0u8;
                for i in 0..9 {
                    if subset >> i & 1 != 0 {
                        parity ^= (1 << (i / 3)) | (1 << (3 + i % 3));
                    }
                }
                count += usize::from(parity == 0);
                subset = (subset - 1) & edges;
            }
            count
        };
        for edges in 0u16..512 {
            // The control for edge i is 3 + i % 3, so deleting it clears
            // that bit from all three rows of the adjacency matrix.
            let expected = cycle_space_size(edges) <= 4
                && (0..3).any(|control| cycle_space_size(edges & !(0b001_001_001 << control)) == 1);
            for order in [[0, 1, 2, 3, 4, 5], [5, 4, 3, 2, 1, 0], [2, 5, 0, 1, 4, 3]] {
                let pairs = (0..9)
                    .filter(|i| edges >> i & 1 != 0)
                    .map(|i| (order[i / 3], order[3 + i % 3], 1))
                    .collect();
                let form = QuadraticPhase::new(vec![0; 6], pairs);
                let readout = Independent::new(&form, 6, order[..3].to_vec());
                assert_eq!(readout.is_some(), expected, "{edges:09b} in {order:?}");
            }
        }
    }

    #[test]
    fn one_and_two_cycles_match_explicit_hadamard_sum() {
        // Four-cycle with a pendant control, an exterior phase, and an
        // isolated target. Linking that target to controls 1 and 3 creates
        // a theta graph. Both circuits have a nonzero first address.
        let wires = [2, 4, 0, 1, 3, 5];
        let targets = vec![5, 2, 0];
        let mut pairs = vec![
            (0, 1, 1),
            (2, 1, 2),
            (2, 3, -1),
            (0, 3, 1),
            (2, 4, -1),
            (3, 4, 1),
        ];
        for _ in 0..2 {
            let form = QuadraticPhase::new(vec![4, 0, 4, 4, 0, 4], pairs.clone());
            check_hadamard_sum(&form, &wires, &targets);
            pairs.extend([(5, 1, 2), (5, 3, -1)]);
        }
    }

    fn check_hadamard_sum(form: &QuadraticPhase, wires: &[u32], targets: &[u32]) {
        use rand::SeedableRng;
        let readout = Independent::new(form, wires.len(), targets.to_vec()).unwrap();
        let target_mask = targets.iter().fold(0usize, |mask, &q| mask | (1 << q));
        let len = 1 << wires.len();
        let physical = |x: usize| {
            wires
                .iter()
                .enumerate()
                .fold(0usize, |value, (q, &wire)| value | (((x >> q) & 1) << wire))
        };
        let mut occupied = Vec::new();
        for y in 0..len {
            let mut sum = Complex64::ZERO;
            for x in 0..len {
                if (x ^ y) & !target_mask == 0 {
                    let sign = if (x & y & target_mask).count_ones() % 2 == 0 {
                        1.0
                    } else {
                        -1.0
                    };
                    sum += unit_phase(form.exponent(|q| x >> q & 1 != 0)) * sign;
                }
            }
            let amplitude = sum / ((len << targets.len()) as f64).sqrt();
            assert!((amplitude - readout.amplitude(form, |q| y >> q & 1 != 0)).norm() < 1e-14);
            if sum != Complex64::ZERO {
                occupied.push(y);
            }
        }
        let mut messages = vec![0; wires.len()];
        for mut code in 0..3usize.pow(wires.len() as u32) {
            let allowed: Vec<_> = (0..wires.len())
                .map(|_| {
                    let mask = 1 + (code % 3) as u8;
                    code /= 3;
                    mask
                })
                .collect();
            let expected = occupied.iter().any(|x| {
                allowed
                    .iter()
                    .enumerate()
                    .all(|(q, mask)| mask & (1 << (x >> q & 1)) != 0)
            });
            assert_eq!(
                readout.feasible(&allowed, &mut messages),
                expected,
                "{allowed:?}"
            );
        }
        let mut first = 0;
        readout.support(wires, |wire| first |= 1 << wire);
        assert_eq!(Some(first), occupied.iter().copied().map(physical).min());

        let mut actual_rng = StdRng::seed_from_u64(71);
        let mut expected_rng = actual_rng.clone();
        for _ in 0..128 {
            let mut expected = 0;
            for q in 0..wires.len() {
                if target_mask >> q & 1 == 0 && expected_rng.gen::<bool>() {
                    expected |= 1 << q;
                }
            }
            let mut possibilities: Vec<_> = occupied
                .iter()
                .copied()
                .filter(|x| x & !target_mask == expected)
                .collect();
            for &q in targets {
                let zero = possibilities.iter().any(|x| x >> q & 1 == 0);
                let one = possibilities.iter().any(|x| x >> q & 1 != 0);
                let bit = !zero || (one && expected_rng.gen::<bool>());
                expected |= usize::from(bit) << q;
                possibilities.retain(|x| (x >> q & 1 != 0) == bit);
            }
            let mut shot = 0;
            readout.sample(wires, &mut actual_rng, |wire| shot |= 1 << wire);
            assert_eq!(shot, physical(expected));
        }
    }
}
