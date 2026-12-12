//! Forward Z readouts with a conserved computational-basis selector. Each
//! selector sector has its own Clifford frame and an untruncated amplitude
//! vector indexed by the affine span of its nonzero computational addresses.
//! Relative phase between sectors is unnecessary for these block-diagonal
//! readouts. A gate mixing the selector discards this cache; the original
//! checkpoint and full gate log remain available to the ordinary planner.
use super::{z_eigenvalue, Action, CheckpointState, Fallback};
use nalgebra::Complex;
type Amplitude = Complex<f64>;

/// i^phase X(x) Z(z), in that order.
#[derive(Clone, Copy, Debug, Default)]
struct Word {
    x: usize,
    z: usize,
    phase: u8,
}

impl Word {
    fn times(self, rhs: Self) -> Self {
        Self {
            x: self.x ^ rhs.x,
            z: self.z ^ rhs.z,
            phase: (self.phase + rhs.phase + 2 * parity(self.z & rhs.x)) % 4,
        }
    }
}

fn parity(bits: usize) -> u8 {
    (bits.count_ones() & 1) as u8
}

#[derive(Clone, Copy, Debug, Default)]
struct Site {
    // Images of the physical X and Z under inverse Clifford conjugation.
    x: Word,
    z: Word,
    // Row-echelon basis at this pivot and its compact coordinate bit.
    row: usize,
    code: usize,
}

#[derive(Default, Debug)]
struct Sector {
    sites: Vec<Site>,
    origin: usize,
    rank: u32,
    empty: bool,
    amplitudes: Vec<Amplitude>,
}

impl Sector {
    fn reset_frame(&mut self) {
        for (i, s) in self.sites.iter_mut().enumerate() {
            s.x = Word {
                x: 1 << i,
                ..Default::default()
            };
            s.z = Word {
                z: 1 << i,
                ..Default::default()
            };
        }
    }

    fn add_direction(&mut self, mut x: usize) {
        while x != 0 {
            let s = &mut self.sites[x.trailing_zeros() as usize];
            if s.row == 0 {
                s.row = x;
                s.code = 1 << self.rank;
                self.rank += 1;
                return;
            }
            x ^= s.row;
        }
    }

    // (coordinate flip, signs across compact coordinates, phase at origin).
    fn operator(&self, word: Word) -> Option<(usize, usize, Amplitude)> {
        let mut x = word.x;
        let mut flip = 0;
        while x != 0 {
            let site = &self.sites[x.trailing_zeros() as usize];
            if site.row == 0 {
                return None;
            }
            flip ^= site.code;
            x ^= site.row;
        }
        let mut signs = 0;
        for site in &self.sites {
            if parity(site.row & word.z) != 0 {
                signs |= site.code;
            }
        }
        let phase = (word.phase + 2 * parity(self.origin & word.z)) % 4;
        let factor = match phase {
            0 => Amplitude::new(1., 0.),
            1 => Amplitude::new(0., 1.),
            2 => Amplitude::new(-1., 0.),
            _ => Amplitude::new(0., -1.),
        };
        Some((flip, signs, factor))
    }

    fn rotate(&mut self, word: Word, turns: f32) -> Option<()> {
        let (flip, signs, phase) = self.operator(word)?;
        let eigen = z_eigenvalue(f64::from(turns));
        if flip == 0 {
            for (i, v) in self.amplitudes.iter_mut().enumerate() {
                if (phase.re < 0.) ^ (parity(i & signs) != 0) {
                    *v *= eigen;
                }
            }
        } else {
            // U = (1-b)I + bP. The half-angle expression preserves tiny
            // real components of b when cos(theta) rounds to one.
            let half = (f64::from(turns) % 2.) * std::f64::consts::FRAC_PI_2;
            let b = Amplitude::new(half.sin().powi(2), -eigen.im * 0.5);
            let a = Amplitude::new(1., 0.) - b;
            let bit = 1 << flip.trailing_zeros();
            for start in (0..self.amplitudes.len()).step_by(2 * bit) {
                for i in start..start + bit {
                    let j = i ^ flip;
                    let (l, r) = (self.amplitudes[i], self.amplitudes[j]);
                    let left = if parity(i & signs) == 0 {
                        phase
                    } else {
                        -phase
                    };
                    let right = if parity(j & signs) == 0 {
                        phase
                    } else {
                        -phase
                    };
                    self.amplitudes[i] = a * l + b * right * r;
                    self.amplitudes[j] = a * r + b * left * l;
                }
            }
        }
        Some(())
    }

    fn one(&self, wire: usize) -> f64 {
        if self.empty {
            return 0.;
        }
        let Some((flip, signs, phase)) = self.operator(self.sites[wire].z) else {
            // P takes the entire populated affine space to an orthogonal space.
            return 0.5 * self.amplitudes.iter().map(Amplitude::norm_sqr).sum::<f64>();
        };
        let mut p = 0.;
        for (i, &v) in self.amplitudes.iter().enumerate() {
            let minus = parity(i & signs) != 0;
            if flip == 0 {
                if (phase.re < 0.) ^ minus {
                    p += v.norm_sqr();
                }
            } else if i < i ^ flip {
                let sign = if minus { -phase } else { phase };
                p += 0.5 * (self.amplitudes[i ^ flip] - sign * v).norm_sqr();
            }
        }
        p
    }

    /// Advance the Clifford frame. A non-Clifford action returns the one
    /// Pauli rotation that must actually touch amplitudes.
    fn gate(&mut self, op: Action, i: usize, j: usize) -> Option<(Word, f32)> {
        match op {
            Action::X(_) => self.sites[i].z.phase ^= 2,
            Action::H(_) => {
                let site = &mut self.sites[i];
                std::mem::swap(&mut site.x, &mut site.z);
            }
            Action::CX(..) => {
                self.sites[i].x = self.sites[i].x.times(self.sites[j].x);
                self.sites[j].z = self.sites[i].z.times(self.sites[j].z);
            }
            Action::Swap(..) => {
                let (xi, zi) = (self.sites[i].x, self.sites[i].z);
                self.sites[i].x = self.sites[j].x;
                self.sites[i].z = self.sites[j].z;
                self.sites[j].x = xi;
                self.sites[j].z = zi;
            }
            Action::Phase(_, t) => {
                let q = f64::from(t) * 2.;
                if q.fract() != 0. {
                    return Some((self.sites[i].z, t));
                }
                let quarter = q.rem_euclid(4.) as u8;
                let site = &mut self.sites[i];
                if quarter == 2 {
                    site.x.phase ^= 2;
                } else if quarter & 1 != 0 {
                    site.x = site.x.times(site.z);
                    site.x.phase = (site.x.phase + 4 - quarter) % 4;
                }
            }
            Action::ControlledPhase(..) => {
                unreachable!("selector reduction removes controlled phases")
            }
        }
        None
    }
}

#[derive(Debug)]
struct Wire {
    physical: u32,
    bank: usize,
    bit: usize,
}

#[derive(Debug)]
pub(super) struct Cache {
    layout: Vec<Wire>,
    selector: u32,
    sectors: [Sector; 2],
    steps: usize,
}

fn reduced(gate: Action, selector: u32, branch: usize) -> Option<Option<Action>> {
    use Action::*;
    let (a, b) = gate.ends();
    Some(match gate {
        Phase(..) if a == selector => None,
        ControlledPhase(_, _, t) if a == selector || b == selector => {
            (branch == 1).then_some(Phase(if a == selector { b } else { a }, t))
        }
        CX(_, t) if a == selector => (branch == 1).then_some(X(t)),
        ControlledPhase(..) => return None,
        _ if a == selector || b == selector => return None,
        op => Some(op),
    })
}

impl Cache {
    pub(super) fn bytes(&self) -> usize {
        size_of::<Self>()
            + self.layout.capacity() * size_of::<Wire>()
            + self
                .sectors
                .iter()
                .map(|s| {
                    s.sites.capacity() * size_of::<Site>()
                        + s.amplitudes.capacity() * size_of::<Amplitude>()
                })
                .sum::<usize>()
    }

    fn slot(&self, q: u32) -> Option<usize> {
        self.layout.iter().position(|w| w.physical == q)
    }

    fn apply(&mut self, gate: Action, plan: bool) -> Option<()> {
        for branch in 0..2 {
            let Some(op) = reduced(gate, self.selector, branch)? else {
                continue;
            };
            let (a, b) = op.ends();
            let (i, j) = (self.slot(a)?, self.slot(b)?);
            let sector = &mut self.sectors[branch];
            if sector.empty {
                continue;
            }
            if let Some((word, t)) = sector.gate(op, i, j) {
                if plan {
                    sector.add_direction(word.x);
                } else {
                    sector.rotate(word, t)?;
                }
            }
        }
        Some(())
    }

    pub(super) fn build(f: &Fallback, id: usize) -> Option<Box<Self>> {
        let g = &f.groups[id];
        // Pick a conserved endpoint common to all controlled rotations.
        let (a, b) = g
            .suffix
            .iter()
            .find(|a| matches!(a, Action::ControlledPhase(..)))?
            .ends();
        let selector = [a, b]
            .into_iter()
            .find(|&q| g.suffix.iter().all(|&op| reduced(op, q, 0).is_some()))?;
        let width = f.owner.iter().filter(|&&k| k == id).count();
        if width >= usize::BITS as usize {
            return None;
        }
        let budget = (f.checkpoint.budget as usize).checked_sub(g.stored())?;
        let meta = size_of::<Self>() + width * (size_of::<Wire>() + 2 * size_of::<Site>());
        if meta > budget {
            return None;
        }
        let mut cache = Box::new(Self {
            layout: Vec::new(),
            selector,
            sectors: Default::default(),
            steps: g.suffix.len(),
        });
        cache.layout.try_reserve_exact(width).ok()?;
        for (physical, &owner) in f.owner.iter().enumerate() {
            if owner == id {
                let (bank, bit) = f.checkpoint.locations[physical];
                cache.layout.push(Wire {
                    physical: physical as u32,
                    bank,
                    bit,
                });
            }
        }
        cache.layout.sort_unstable_by_key(|w| (w.bank, w.bit));
        for (branch, sector) in cache.sectors.iter_mut().enumerate() {
            sector.sites.try_reserve_exact(width).ok()?;
            sector.sites.resize(width, Site::default());
            sector.reset_frame();
            let mut offset = 0;
            for bank in cache.layout.chunk_by(|a, b| a.bank == b.bank) {
                let st = &f.states[bank[0].bank];
                let selector_bit = bank.iter().find(|w| w.physical == selector).map(|w| w.bit);
                let mut origin = None;
                for address in 0..1usize << bank.len() {
                    if selector_bit.is_some_and(|k| (address >> k) & 1 != branch)
                        || amplitude(st, address) == Amplitude::default()
                    {
                        continue;
                    }
                    let first = *origin.get_or_insert(address);
                    sector.add_direction((first ^ address) << offset);
                }
                let Some(first) = origin else {
                    sector.empty = true;
                    break;
                };
                sector.origin |= first << offset;
                offset += bank.len();
            }
        }
        for &op in &g.suffix {
            cache.apply(op, true)?;
        }
        let sizes = cache.sectors.each_ref().map(|s| {
            if s.empty {
                Some(0)
            } else {
                1usize.checked_shl(s.rank)
            }
        });
        let [Some(n0), Some(n1)] = sizes else {
            return None;
        };
        if cache
            .bytes()
            .checked_add(n0.checked_add(n1)?.checked_mul(size_of::<Amplitude>())?)?
            > budget
        {
            return None;
        }
        for (sector, count) in cache.sectors.iter_mut().zip([n0, n1]) {
            sector.reset_frame();
            sector.amplitudes.try_reserve_exact(count).ok()?;
            // The Gray-code traversal visits each compact coordinate once.
            // No expanded checkpoint or second amplitude tensor is allocated.
            sector.amplitudes.resize(count, Amplitude::default());
            let mut address = sector.origin;
            for step in 0..count {
                let code = step ^ (step >> 1);
                if step != 0 {
                    let changed = 1 << step.trailing_zeros();
                    address ^= sector.sites.iter().find(|s| s.code == changed)?.row;
                }
                let mut value = Amplitude::new(1., 0.);
                let mut off = 0;
                for bank in cache.layout.chunk_by(|a, b| a.bank == b.bank) {
                    value *= amplitude(
                        &f.states[bank[0].bank],
                        (address >> off) & ((1 << bank.len()) - 1),
                    );
                    off += bank.len();
                }
                sector.amplitudes[code] = value;
            }
        }
        for &op in &g.suffix {
            cache.apply(op, false)?;
        }
        Some(cache)
    }

    pub(super) fn probability(&mut self, suffix: &[Action], wire: u32) -> Option<f64> {
        for &gate in suffix.get(self.steps..)? {
            self.apply(gate, false)?;
        }
        self.steps = suffix.len();
        let i = self.slot(wire)?;
        Some(
            self.sectors
                .iter()
                .map(|s| s.one(i))
                .sum::<f64>()
                .clamp(0., 1.),
        )
    }
}

fn amplitude(state: &CheckpointState, i: usize) -> Amplitude {
    if state.blocks.is_empty() {
        return state.amplitudes[i];
    }
    let block = &state.blocks[i / 64];
    let bit = 1 << (i % 64);
    if block.mask & bit == 0 {
        Amplitude::default()
    } else {
        state.amplitudes[block.first + (block.mask & (bit - 1)).count_ones() as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Factors, Gate, Operation, PREFIX_STEPS};
    use super::*;
    use quantsim_core::circuit::Circuit;

    fn op(id: Gate, wires: &[u32], angle: &[f32]) -> Operation {
        Operation::new(id, wires.to_vec(), angle.to_vec())
    }

    #[test]
    fn current_readouts_match_dense_across_selector_mixing() {
        let circuit = Circuit::new(4);
        let mut dense = Factors::new(&circuit, 1 << 20).unwrap();
        let mut initial = Factors::new(&circuit, 1 << 20).unwrap();
        // The checkpoint entangles the selector with an orbital before the
        // symmetry starts, and gives the orbital complex, unequal amplitudes.
        for gate in [
            op(Gate::H, &[2], &[]),
            op(Gate::CX, &[2, 1], &[]),
            op(Gate::H, &[1], &[]),
            op(Gate::ZPow, &[1], &[0.31]),
            op(Gate::H, &[1], &[]),
            op(Gate::H, &[3], &[]),
        ] {
            assert!(dense.advance(std::slice::from_ref(&gate)));
            assert!(initial.advance(&[gate]));
        }
        let mut solver = Fallback::new(initial);
        let mut gates = vec![
            op(Gate::CZPow, &[3, 2], &[-0.37]),
            op(Gate::H, &[3], &[]),
            op(Gate::CX, &[1, 0], &[]),
        ];
        gates.extend((0..PREFIX_STEPS).map(|_| op(Gate::ZPow, &[3], &[0.5])));
        gates.extend([
            op(Gate::H, &[1], &[]),
            op(Gate::H, &[3], &[]),
            op(Gate::CZPow, &[2, 1], &[0.33]),
            op(Gate::CX, &[2, 3], &[]),
            op(Gate::SWAP, &[0, 1], &[]),
            op(Gate::H, &[1], &[]),
            op(Gate::ZPow, &[1], &[-0.5]),
            op(Gate::H, &[1], &[]),
            op(Gate::H, &[2], &[]),
        ]);
        for (i, gate) in gates.iter().enumerate() {
            assert!(dense.advance(std::slice::from_ref(gate)));
            let read = solver.advance(std::slice::from_ref(gate));
            for (p, e) in read.wire_one.iter().zip(&dense.probabilities) {
                assert!(
                    (p.unwrap() - e.unwrap()).abs() < 1e-12,
                    "step {i} gate {gate:?}: {p:?} {e:?}"
                );
            }
            let group = &solver.groups[solver.owner[2]];
            if i >= 3 + PREFIX_STEPS && i + 1 < gates.len() {
                assert_eq!(group.sector.as_ref().unwrap().selector, 2);
            }
        }
        assert!(solver.groups[solver.owner[2]].sector.is_none());
    }

    #[test]
    fn build_needs_exact_resident_bytes_and_handles_empty_selector_sector() {
        let circuit = Circuit::new(3);
        let mut solver = Fallback::new(Factors::new(&circuit, 1 << 20).unwrap());
        for gate in [
            Action::ControlledPhase(1, 2, 0.17),
            Action::H(1),
            Action::CX(1, 0),
        ] {
            solver.record(gate).unwrap();
        }
        let id = solver.owner[1];
        let group = &solver.groups[id];
        let mut cache = Cache::build(&solver, id).unwrap();
        assert_eq!(cache.probability(&group.suffix, 1), Some(0.5));
        assert!(cache.sectors[1].empty);
        let bytes = group.stored() + cache.bytes();
        drop(cache);
        solver.checkpoint.budget = bytes as u64 - 1;
        assert!(Cache::build(&solver, id).is_none());
        solver.checkpoint.budget = bytes as u64;
        assert!(Cache::build(&solver, id).is_some());
    }
}
