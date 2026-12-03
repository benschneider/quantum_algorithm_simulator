//! Terminal Hadamards on an independent set of a phase graph. Conditioning on
//! the exterior bits leaves a product of single-wire transforms. An acyclic
//! incidence graph also permits exact support queries in any physical order.
use super::leaf_product::normalized_coefficient;
use crate::core::circuit::phase::{unit_phase, QuadraticPhase};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng};
use smallvec::{smallvec, SmallVec};
use std::sync::OnceLock;

#[derive(Debug, Clone, Copy, Default)]
struct Edge {
    wire: u32,
    turn: u8,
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
        let mut seen = vec![false; width];
        let mut traversal = Vec::with_capacity(width);
        for root in 0..width as u32 {
            if std::mem::replace(&mut seen[root as usize], true) {
                continue;
            }
            let mut next = traversal.len();
            traversal.push((
                root,
                Edge {
                    wire: root,
                    turn: 0,
                },
            ));
            while next < traversal.len() {
                let (q, parent) = traversal[next];
                next += 1;
                for &edge in &neighbors[offsets[q as usize]..offsets[q as usize + 1]] {
                    if edge.wire == parent.wire {
                        continue;
                    }
                    if std::mem::replace(&mut seen[edge.wire as usize], true) {
                        return None;
                    }
                    traversal.push((
                        edge.wire,
                        Edge {
                            wire: q,
                            turn: edge.turn,
                        },
                    ));
                }
            }
        }
        Some(Self {
            targets,
            target,
            signs,
            offsets,
            neighbors,
            traversal,
            minimum: OnceLock::new(),
        })
    }

    fn edges(&self, q: usize) -> &[Edge] {
        &self.neighbors[self.offsets[q]..self.offsets[q + 1]]
    }

    fn phase(&self, q: usize, bit: &impl Fn(u32) -> bool) -> u8 {
        self.edges(q).iter().fold(self.signs[q], |p, edge| {
            p.wrapping_add(u8::from(bit(edge.wire)) * edge.turn)
        }) & 3
    }

    fn coefficient(&self, form: &QuadraticPhase, bit: impl Fn(u32) -> bool) -> Option<(usize, u8)> {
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
        for (q, msg) in messages.iter_mut().enumerate() {
            *msg = if self.target[q] {
                1 << self.signs[q]
            } else {
                allowed[q]
            };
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
        assert!(Independent::new(&form((1, 3, 1)), 4, targets.clone()).is_some());
        assert!(Independent::new(&form((0, 3, 1)), 4, targets.clone()).is_none());
        assert!(Independent::new(&form((0, 2, 1)), 4, targets).is_none());
    }
}
