//! Variable elimination after substituting the affine solution of X=0.
//! Rotation weights depend on two affine parities. The remaining i^phase
//! is quadratic mod four. Collect it before forming factors so that phase
//! cancellations in a scrambled frame do not create artificial edges.
mod reachable;
use super::{Bits, Frame, Result, LIMIT};

// Each valid full branch has even phase. Starting with a Hermitian
// Pauli, a selected branch iPQ is Hermitian since P anticommutes with Q.
// The input constraint makes the final Pauli diagonal. Thus each
// structurally nonzero full monomial has a real sign, at every angle.
//
// An entry at a fixed factor boundary sums partial monomials with the
// same remaining context. If it contains both phase parities, any
// nonzero context would complete an odd full monomial. Carry a marker
// until an exact structural zero kills it. Never test numerical values.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Term(usize);
impl Term {
    // Node zero reserves two special states. Other references encode
    // the real arithmetic node times i raised to the two low bits.
    const ZERO: Self = Self(0);
    const MIXED: Self = Self(1);
    const ONE: Self = Self(4);

    // Node ids fit in 30 bits even on wasm32 by the planning budget.
    fn new(node: usize, phase: usize) -> Self {
        debug_assert!(node != 0 && node <= usize::MAX >> 2);
        Self((node << 2) | (phase & 3))
    }
    fn node(self) -> usize {
        self.0 >> 2
    }
    fn phase(self) -> usize {
        self.0 & 3
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Op {
    Constant(f64),
    Sub(usize, usize),
    Trig(usize, bool),
    Add(usize, usize),
    Mul(usize, usize),
}
pub(super) struct Tape {
    ops: Vec<Op>,
    result: usize,
    sign: f64,
    work: usize,
}
struct Factor {
    vars: Vec<usize>,
    entries: Vec<Term>,
}
const MAX_WORK: usize = 1 << 19;
const CACHE_BITS: u32 = 12;
type Cache = [u32; 1 << CACHE_BITS];
fn cache_slot(a: usize, b: usize) -> usize {
    let key = ((a as u64) << 32) | (b as u64);
    (key.wrapping_mul(0x9e3779b97f4a7c15) >> (64 - CACHE_BITS)) as usize
}
fn vars(b: Bits) -> Vec<usize> {
    b.ones().filter(|&j| j != 0).collect()
}
fn assign<const N: usize>(v: &[usize], a: usize) -> super::frame::Packed<N> {
    let mut b = super::frame::Packed::unit(0);
    for (k, &j) in v.iter().enumerate() {
        if (a >> k) & 1 != 0 {
            b.set(j);
        }
    }
    b
}
impl Tape {
    fn empty() -> Self {
        Self {
            ops: vec![Op::Constant(0.), Op::Constant(1.)],
            result: 1,
            sign: 1.,
            work: 0,
        }
    }
    fn budget(&mut self, width: usize, terms: usize) -> Result<usize> {
        if width > 14 {
            return Err("Pauli response elimination scope exceeds budget");
        }
        let n = 1 << width;
        self.work = self.work.saturating_add(terms.saturating_mul(n));
        if self.work > MAX_WORK {
            return Err(LIMIT);
        }
        Ok(n)
    }
    fn push(&mut self, op: Op) -> usize {
        self.ops.push(op);
        self.ops.len() - 1
    }
    // Cache a recent operation per slot. The index is a hint; reuse
    // requires identical operation and ordered operands. Collisions
    // can only cost reuse. The temporary cache occupies 16 KiB.
    fn intern(&mut self, op: Op, a: usize, b: usize, cache: &mut Cache) -> usize {
        let slot = cache_slot(a, b);
        let first = cache[slot] as usize;
        if self.ops[first] == op {
            return first;
        }
        let i = self.push(op);
        // Binary ops are bounded by MAX_WORK plus the final factor
        // product, and there are at most 511 rotation input pairs.
        cache[slot] = i as u32;
        i
    }
    fn mul(&mut self, a: Term, b: Term, cache: &mut Cache) -> Term {
        if a == Term::ZERO || b == Term::ZERO {
            return Term::ZERO;
        }
        let phase = a.phase() + b.phase();
        let node = match (a.node(), b.node()) {
            (0, _) | (_, 0) => return Term::MIXED,
            (1, j) | (j, 1) => j,
            (i, j) => self.intern(Op::Mul(i, j), i, j, cache),
        };
        Term::new(node, phase)
    }
    fn add(&mut self, a: Term, b: Term, cache: &mut Cache) -> Term {
        if a == Term::ZERO {
            return b;
        }
        if b == Term::ZERO {
            return a;
        }
        let (i, j) = (a.node(), b.node());
        if i == 0 || j == 0 {
            return Term::MIXED;
        }
        let op = match a.phase() ^ b.phase() {
            0 => Op::Add(i, j),
            2 => Op::Sub(i, j),
            _ => return Term::MIXED,
        };
        Term::new(self.intern(op, i, j, cache), a.phase())
    }
    pub fn len(&self) -> usize {
        self.ops.len()
    }
    pub fn new(f: &Frame, base: Bits, basis: &[Bits], zx: &[Bits]) -> Result<Self> {
        let mut t = Self::empty();
        let mut buckets: Vec<Vec<Factor>> = (0..=basis.len()).map(|_| Vec::new()).collect();
        let mut linear = vec![0; basis.len() + 1];
        linear[0] = f.phase(0);
        let mut pairs = vec![Bits::default(); linear.len()];
        let project = |row: Bits| {
            let mut b = Bits::default();
            for (k, v) in std::iter::once(&base).chain(basis).enumerate() {
                if row.dot(*v) {
                    b.set(k)
                }
            }
            b
        };
        let mut past = Bits::unit(0);
        for (k, &anti) in f.anti.iter().enumerate() {
            let j = k + 1;
            let s = project(Bits::unit(j));
            let a = project(anti);
            let mut support = s;
            support.union(a);
            let v = vars(support);
            if v.len() > 14 {
                return Err("Pauli response initial scope exceeds budget");
            }
            let n = t.budget(v.len(), 1)?;
            let sin = Term::new(t.push(Op::Trig(k, true)), 0);
            let cos = Term::new(t.push(Op::Trig(k, false)), 0);
            let entries = (0..n)
                .map(|idx| {
                    let b: Bits = assign(&v, idx);
                    match (a.dot(b), s.dot(b)) {
                        (false, false) => Term::ONE,
                        (false, true) => Term::ZERO,
                        (true, true) => sin,
                        (true, false) => cos,
                    }
                })
                .collect();
            buckets[v.first().copied().unwrap_or(0)].push(Factor { vars: v, entries });
            // c * parity(s) = c * sum(s) - 2c * sum of pairs (mod 4).
            // Bit zero denotes the constant one. Store oriented edges then
            // combine the two directions modulo two after all rotations.
            let c = 1 + f.phase(j);
            let z = project(zx[j].and(past));
            past.set(j);
            let mut earlier = Bits::default();
            for l in s.ones() {
                linear[l] += c;
                if c & 1 != 0 {
                    pairs[l].xor(earlier);
                }
                earlier.set(l);
                // 2 * parity(s) * parity(z) only needs the GF(2) outer product.
                pairs[l].xor(z);
            }
        }
        for j in 0..linear.len() {
            linear[j] += 2 * usize::from(pairs[j].has(j));
            if j != 0 {
                linear[j] += 2 * usize::from(pairs[j].has(0) ^ pairs[0].has(j));
                let phase = linear[j] & 3;
                if phase != 0 {
                    t.budget(1, 1)?;
                    buckets[j].push(Factor {
                        vars: vec![j],
                        entries: vec![Term::ONE, Term::new(1, phase)],
                    });
                }
            }
            for i in 1..j {
                if pairs[i].has(j) ^ pairs[j].has(i) {
                    t.budget(2, 1)?;
                    buckets[i].push(Factor {
                        vars: vec![i, j],
                        entries: vec![Term::ONE, Term::ONE, Term::ONE, Term::new(1, 2)],
                    });
                }
            }
        }
        let mut root = Term::new(1, linear[0]);
        let mut cache = Box::new([0; 1 << CACHE_BITS]);
        // Eliminate the lowest remaining free bit. The union includes the
        // eliminated bit even when it occurs in no factor (sum of two ones).
        for j in 1..buckets.len() {
            let group = std::mem::take(&mut buckets[j]);
            let mut scope = Bits::unit(j);
            for h in &group {
                for &l in &h.vars {
                    scope.set(l);
                }
            }
            let mut v = vars(scope);
            let n = t.budget(v.len(), group.len() + 1)?;
            let mut entries = vec![Term::ZERO; n / 2];
            for idx in 0..n {
                let b: Bits = assign(&v, idx);
                let mut p = Term::ONE;
                for h in &group {
                    let k = h
                        .vars
                        .iter()
                        .rev()
                        .fold(0, |k, &l| 2 * k + usize::from(b.has(l)));
                    p = t.mul(p, h.entries[k], &mut cache);
                    if p == Term::ZERO {
                        break;
                    }
                }
                entries[idx / 2] = t.add(entries[idx / 2], p, &mut cache);
            }
            v.remove(0);
            buckets[v.first().copied().unwrap_or(0)].push(Factor { vars: v, entries });
        }
        for h in &buckets[0] {
            root = t.mul(root, h.entries[0], &mut cache);
        }
        drop(cache);
        t.finish(root)
    }

    fn finish(mut self, root: Term) -> Result<Self> {
        if root.phase() & 1 != 0 {
            return Err("Pauli response phase invariant failed");
        }
        self.result = root.node();
        self.sign = if root.phase() == 2 { -1. } else { 1. };
        self.compact();
        Ok(self)
    }

    // A later zero in a product or an impossible boundary assignment
    // can disconnect a whole subtree. Retain only ancestors of the
    // result. Reachability is symbolic, independent of parameter values.
    fn compact(&mut self) {
        // In reverse, id describes the uses of an original node. In
        // forward order it names the remapped node, or the first operand
        // of a deferred product whose second operand is in factor.
        const NONE: u32 = u32::MAX;
        const KEEP: u32 = NONE - 1;
        const PRIVATE: u32 = NONE - 2;
        #[derive(Clone, Copy)]
        struct Link {
            id: u32,
            factor: u32,
        }
        let mut links = vec![
            Link {
                id: NONE,
                factor: NONE
            };
            self.ops.len()
        ];
        links[self.result].id = KEEP;
        for (i, &op) in self.ops.iter().enumerate().rev() {
            if links[i].id == NONE {
                continue;
            }
            if let Op::Add(a, b) | Op::Sub(a, b) | Op::Mul(a, b) = op {
                // Only defer (x * a) when its sole live use is
                // (x * a) * b and both a and b are trig leaves.
                let private = links[a].id == NONE
                    && matches!(op, Op::Mul(..))
                    && matches!(self.ops[b], Op::Trig(..))
                    && matches!(self.ops[a], Op::Mul(_, p) if matches!(self.ops[p], Op::Trig(..)));
                links[a].id = if private { PRIVATE } else { KEEP };
                links[b].id = KEEP;
            }
        }
        let mut cache = Box::new([NONE; 1 << CACHE_BITS]);
        let mut len = 0;
        for i in 0..self.ops.len() {
            if links[i].id == NONE {
                continue;
            }
            let op = match self.ops[i] {
                Op::Add(a, b) => Op::Add(links[a].id as usize, links[b].id as usize),
                Op::Sub(a, b) => Op::Sub(links[a].id as usize, links[b].id as usize),
                Op::Mul(a, b) => {
                    let Link { id: x, factor } = links[a];
                    let y = links[b].id;
                    if factor != NONE {
                        // Emit a*b once while cached, then x*(a*b).
                        // The skipped inner product paid for this slot.
                        let slot = cache_slot(factor as usize, y as usize);
                        let pair = Op::Mul(factor as usize, y as usize);
                        let hit = cache[slot];
                        if hit == NONE || self.ops[hit as usize] != pair {
                            debug_assert!(len < i);
                            self.ops[len] = pair;
                            cache[slot] = len as u32;
                            len += 1;
                        }
                        Op::Mul(x as usize, cache[slot] as usize)
                    } else if links[i].id == PRIVATE {
                        links[i] = Link { id: x, factor: y };
                        continue;
                    } else {
                        Op::Mul(x as usize, y as usize)
                    }
                }
                leaf => leaf,
            };
            links[i].id = len as u32;
            self.ops[len] = op;
            len += 1;
        }
        self.result = links[self.result].id as usize;
        self.ops.truncate(len);
        self.ops.shrink_to_fit();
    }
    pub fn eval(&self, trig: &[(f64, f64)], angles: &[(usize, f64)], g: &mut [f64]) -> f64 {
        let mut v: Vec<f64> = Vec::with_capacity(self.ops.len());
        for op in &self.ops {
            v.push(match *op {
                Op::Constant(c) => c,
                Op::Sub(a, b) => v[a] - v[b],
                Op::Trig(k, s) => {
                    if s {
                        trig[k].0
                    } else {
                        trig[k].1
                    }
                }
                Op::Add(a, b) => v[a] + v[b],
                Op::Mul(a, b) => v[a] * v[b],
            });
        }
        if g.is_empty() {
            return self.sign * v[self.result];
        }
        let mut d = vec![0.; v.len()];
        d[self.result] = self.sign;
        for (i, op) in self.ops.iter().enumerate().rev() {
            let x = d[i];
            match *op {
                Op::Constant(_) => {}
                Op::Sub(a, b) => {
                    d[a] += x;
                    d[b] -= x;
                }
                Op::Trig(k, s) => {
                    let (j, scale) = angles[k];
                    g[j] += x * (if s { trig[k].1 } else { -trig[k].0 }) * scale;
                }
                Op::Add(a, b) => {
                    d[a] += x;
                    d[b] += x;
                }
                Op::Mul(a, b) => {
                    d[a] += x * v[b];
                    d[b] += x * v[a];
                }
            }
        }
        self.sign * v[self.result]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn share_trig_pair_across_private_products_only() {
        for shared in [false, true] {
            let mut t = Tape::empty();
            let x = t.push(Op::Trig(0, false));
            let y = t.push(Op::Trig(1, false));
            let a = t.push(Op::Trig(2, true));
            let xa = t.push(Op::Mul(x, a));
            let ya = t.push(Op::Mul(y, a));
            // The second leaf can be defined after both inner products.
            let b = t.push(Op::Trig(3, false));
            let l = t.push(Op::Mul(xa, b));
            let r = t.push(Op::Mul(ya, b));
            let sum = t.push(Op::Add(l, r));
            t.result = if shared {
                t.push(Op::Sub(sum, xa))
            } else {
                sum
            };
            let points = [[0_f64; 4], [0.31, -0.95, 1.27, -0.09]];
            let run = |p: [f64; 4], t: &Tape| {
                let mut g = [0.; 4];
                let v = t.eval(
                    &p.map(f64::sin_cos),
                    &[(0, 1.), (1, 1.), (2, 1.), (3, 1.)],
                    &mut g,
                );
                (v, g)
            };
            let before = points.map(|p| run(p, &t));
            t.compact();
            let count = t.ops.iter().filter(|op| matches!(op, Op::Mul(..))).count();
            assert_eq!(count, if shared { 4 } else { 3 });
            for (p, (want, grad)) in points.into_iter().zip(before) {
                let (v, g) = run(p, &t);
                assert!((v - want).abs() < 1e-15);
                for (d, e) in g.into_iter().zip(grad) {
                    assert!((d - e).abs() < 1e-15);
                }
            }
        }
    }

    #[test]
    fn shared_product_keeps_all_reverse_contributions_at_zero() {
        let mut tape = Tape {
            ops: vec![
                Op::Constant(0.),
                Op::Constant(1.),
                Op::Trig(0, true),
                Op::Trig(1, false),
            ],
            result: 0,
            sign: 1.,
            work: 0,
        };
        let mut cache = [0; 1 << CACHE_BITS];
        // Same operands, different operation, colliding cache slots.
        let dead = tape.add(Term::new(2, 0), Term::new(3, 0), &mut cache);
        let a = tape.mul(Term::new(2, 0), Term::new(3, 0), &mut cache);
        let b = tape.mul(Term::new(2, 0), Term::new(3, 0), &mut cache);
        assert_ne!(dead, a);
        assert_eq!(a, b);
        tape.result = tape.add(a, b, &mut cache).node();
        tape.add(dead, a, &mut cache);
        tape.compact();
        assert_eq!(tape.len(), 4);
        for (x, y) in [(0_f64, 0_f64), (0.71, -0.32)] {
            let mut g = [0.; 2];
            let v = tape.eval(&[x.sin_cos(), y.sin_cos()], &[(0, 1.), (1, 1.)], &mut g);
            assert!((v - 2. * x.sin() * y.cos()).abs() < 1e-15);
            assert!((g[0] - 2. * x.cos() * y.cos()).abs() < 1e-15);
            assert!((g[1] + 2. * x.sin() * y.sin()).abs() < 1e-15);
        }
        // The result can also be a single leaf preceding unused ops.
        tape.result = 1;
        tape.compact();
        assert_eq!(tape.result, 0);
        assert!(matches!(tape.ops.as_slice(), [Op::Trig(1, false)]));
    }

    #[test]
    fn phase_products_sums_and_mixed_boundaries() {
        let empty = || Tape {
            ops: vec![Op::Constant(0.), Op::Constant(1.)],
            result: 0,
            sign: 1.,
            work: 0,
        };
        for a in 0..4 {
            for b in 0..4 {
                let mut cache = [0; 1 << CACHE_BITS];
                let mut t = empty();
                let x = Term::new(1, a);
                let y = Term::new(1, b);
                let xy = t.mul(x, y, &mut cache);
                assert_eq!(xy, Term::new(1, a + b));
                let xy = t.add(x, y, &mut cache);
                if (a ^ b) & 1 != 0 {
                    assert_eq!(xy, Term::MIXED);
                    assert_eq!(t.mul(xy, Term::ZERO, &mut cache), Term::ZERO);
                    assert_eq!(t.mul(xy, x, &mut cache), Term::MIXED);
                    assert_eq!(t.add(xy, x, &mut cache), Term::MIXED);
                    assert!(t.finish(xy).is_err());
                } else {
                    let normalized = t.mul(xy, Term::new(1, 4 - a), &mut cache);
                    let plan = t.finish(normalized).unwrap();
                    assert_eq!(plan.eval(&[], &[], &mut []), if a == b { 2. } else { 0. });
                }
            }
        }
        assert!(empty().finish(Term::new(1, 3)).is_err());
        let t = empty().finish(Term::new(1, 2)).unwrap();
        assert_eq!(t.eval(&[], &[], &mut []), -1.);
    }
}
