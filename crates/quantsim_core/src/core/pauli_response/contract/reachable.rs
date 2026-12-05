//! Contract rotation factors in dependency order. A state assigns only
//! basis coordinates that still occur in future factors. Selection,
//! anticommutation and the phase increment determine each transition.
//! Restrictions apply to reachable assignments, independent of angles.
use super::super::{frame::Packed, span, MAX_LABELS, WORDS};
use super::{assign, Bits, Frame, Op, Result, Tape, Term, CACHE_BITS, LIMIT, MAX_WORK};

const MAX_ENTRIES: usize = 1 << 14;

// Keep factors with connected selection dependencies together. The
// input constraint can still couple components, so all components
// share the same affine basis and the same accumulated states.
// Component order follows first appearance, preserving propagation
// order within a component. Each weight and phase then uses earlier
// selections and at most one new selection.
fn order(factors: &[[Bits; 3]]) -> Vec<usize> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while i != parent[i] {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<_> = (0..factors.len()).collect();
    for (i, &[_, mut deps, z]) in factors.iter().enumerate() {
        deps.union(z);
        for j in deps.ones().filter(|&j| j != 0) {
            let a = root(&mut parent, i);
            let b = root(&mut parent, j - 1);
            parent[a.max(b)] = a.min(b);
        }
    }
    let mut perm: Vec<_> = (0..parent.len()).collect();
    for i in 0..parent.len() {
        parent[i] = root(&mut parent, i);
    }
    perm.sort_unstable_by_key(|&i| (parent[i], i));
    perm
}

// Schedule scalar factors after projecting the input constraints. Keep
// the order of coordinate introductions. A factor can test legality
// and choose its magnitude as soon as selection and commutation are
// known. A crossed sign (-1)^(s_i s_j) belongs to the later endpoint.
fn schedule(factors: &[[Bits; 3]], perm: &mut [usize], forms: &mut [Bits]) {
    let mut first = [usize::MAX; MAX_LABELS];
    first[0] = 0;
    let mut ready = Vec::with_capacity(perm.len());
    for (k, &[s, a, _]) in forms.as_chunks::<3>().0.iter().enumerate() {
        let mut inputs = s;
        inputs.union(a);
        let time = inputs
            .ones()
            .map(|i| {
                first[i] = first[i].min(k);
                first[i]
            })
            .max()
            .unwrap_or(0);
        ready.push((time, k));
    }
    if ready.is_sorted() {
        return;
    }
    ready.sort_unstable();
    let old = perm.to_vec();
    let projected = forms.to_vec();
    let mut position = vec![0; perm.len()];
    for (i, &(_, k)) in ready.iter().enumerate() {
        perm[i] = old[k];
        position[old[k]] = i;
        forms[3 * i..3 * i + 3].copy_from_slice(&projected[3 * k..3 * k + 3]);
    }
    // Each original z mask lists earlier selection labels (plus an
    // optional constant). If a dependency now follows its reader,
    // remove its projection here and add the reader's at that factor.
    for (i, &label) in perm.iter().enumerate() {
        for dep in factors[label][2].ones().filter(|&j| j != 0) {
            let j = position[dep - 1];
            if j > i {
                let (s, t) = (forms[3 * i], forms[3 * j]);
                forms[3 * i + 2].xor(t);
                forms[3 * j + 2].xor(s);
            }
        }
    }
}

type Entry<const N: usize> = (Packed<N>, Term);
struct Step<const N: usize> {
    s: Packed<N>,
    a: Packed<N>,
    z: Packed<N>,
    start: Packed<N>,
    keep: Packed<N>,
    pulse: usize,
    phase: usize,
    trig: Option<(Term, Term)>,
    branch: bool,
    merge: bool,
}
impl<const N: usize> Step<N> {
    fn weight(&self, key: Packed<N>, anti: bool, sin: Term, cos: Term) -> Term {
        match (key.dot(self.s), anti) {
            (true, false) => Term::ZERO,
            (false, false) => Term::ONE,
            (false, true) => cos,
            (true, true) => Term::new(sin.node(), sin.phase() + 2 * usize::from(key.dot(self.z))),
        }
    }
    // A new coordinate flips selection and leaves commutation fixed.
    // Each key emits one child, plus a second iff it anticommutes.
    fn overflow(&self, states: &[Entry<N>], cap: usize) -> bool {
        self.branch
            && states.len() > cap / 2
            && states.len() + states.iter().filter(|(key, _)| key.dot(self.a)).count() > cap
    }
}

// A coordinate occupies its slot from its first through its last use,
// inclusive. The constant always occupies slot zero. Returning None
// leaves the original steps available for the full-width walk.
fn narrow(steps: &[Step<WORDS>]) -> Option<Vec<Step<1>>> {
    let mut slots = [0; MAX_LABELS];
    let mut occupied = 1u64;
    let mut result = Vec::with_capacity(steps.len());
    for st in steps {
        for i in st.start.ones() {
            if occupied == u64::MAX {
                return None;
            }
            let slot = if i < 64 && occupied & (1 << i) == 0 {
                i
            } else {
                occupied.trailing_ones() as usize
            };
            slots[i] = slot;
            occupied |= 1 << slot;
        }
        let map = |mask: Bits| {
            let mut r = Packed::<1>::default();
            for i in mask.ones() {
                r.set(slots[i]);
            }
            r
        };
        let keep = map(st.keep);
        occupied = keep.word();
        result.push(Step {
            s: map(st.s),
            a: map(st.a),
            z: map(st.z),
            start: map(st.start),
            keep,
            phase: st.phase,
            pulse: st.pulse,
            trig: st.trig,
            branch: st.branch,
            merge: st.merge,
        });
    }
    Some(result)
}

impl Tape {
    pub(in super::super) fn reachable(
        f: &Frame,
        base: Bits,
        basis: &[Bits],
        zx: &[Bits],
    ) -> Result<Self> {
        let mut factors = Vec::with_capacity(f.anti.len());
        let mut past = Bits::unit(0);
        for (k, &a) in f.anti.iter().enumerate() {
            let j = k + 1;
            factors.push([Bits::unit(j), a, zx[j].and(past)]);
            past.set(j);
        }
        let mut perm = order(&factors);
        let mut forms: Vec<_> = perm.iter().flat_map(|&i| factors[i]).collect();
        let basis = span::reduce(&forms, basis);
        // Project onto affine coordinates, bit zero is the constant.
        for row in &mut forms {
            let mut b = Bits::default();
            for (j, &v) in std::iter::once(&base).chain(&basis).enumerate() {
                if row.dot(v) {
                    b.set(j);
                }
            }
            *row = b;
        }
        schedule(&factors, &mut perm, &mut forms);
        let mut future = vec![Bits::unit(0); perm.len() + 1];
        for k in (0..perm.len()).rev() {
            future[k] = future[k + 1];
            for &mask in &forms[3 * k..3 * k + 3] {
                future[k].union(mask);
            }
        }
        let mut seen = Bits::unit(0);
        let mut steps = Vec::new();
        for (k, &[s, a, z]) in forms.as_chunks::<3>().0.iter().enumerate() {
            // Each new coordinate starts at a distinct selection bit.
            // The other two forms depend on earlier selections only.
            let mut start = s;
            start.xor(s.and(seen));
            if start.ones().nth(1).is_some() || a.and(seen) != a || z.and(seen) != z {
                return Err("Pauli response invalid prefix basis");
            }
            seen.union(start);
            steps.push(Step {
                s,
                a,
                z,
                start,
                keep: seen.and(future[k + 1]),
                pulse: perm[k],
                phase: 1 + f.phase(perm[k] + 1),
                trig: None,
                branch: !start.empty(),
                merge: seen.and(future[k + 1]) != seen,
            });
            seen = seen.and(future[k + 1]);
        }
        if let Some(compact) = narrow(&steps) {
            drop(steps);
            Self::walk(compact, f.phase(0))
        } else {
            Self::walk(steps, f.phase(0))
        }
    }

    fn walk<const N: usize>(mut steps: Vec<Step<N>>, phase: usize) -> Result<Self> {
        let mut t = Self::empty();
        let mut cache = Box::new([0; 1 << CACHE_BITS]);
        let mut states = vec![(Packed::<N>::unit(0), Term::new(1, phase))];
        let mut next = Vec::new();
        let mut rest = steps.as_mut_slice();
        while !rest.is_empty() && !states.is_empty() {
            let done = t.advance(rest, &mut states, &mut next, MAX_ENTRIES, &mut cache)?;
            rest = &mut rest[done..];
            if !rest.is_empty() {
                next = Vec::new();
                // The whole set of possible keys at this cut fits in one
                // ordinary layer. Bit zero is the affine constant.
                let n = rest
                    .iter()
                    .position(|st| st.keep.ones().count() - 1 <= MAX_ENTRIES.ilog2() as usize)
                    .ok_or("Pauli response invalid final boundary")?
                    + 1;
                t.batches(&mut rest[..n], &mut states, &mut cache)?;
                rest = &mut rest[n..];
            }
        }
        let root = match states.as_slice() {
            [] => Term::ZERO,
            [(key, v)] if *key == Packed::<N>::unit(0) => *v,
            _ => return Err("Pauli response invalid final boundary"),
        };
        t.finish(root)
    }
    fn charge(&mut self, n: usize) -> Result<()> {
        self.work += n;
        if self.work > MAX_WORK {
            Err(LIMIT)
        } else {
            Ok(())
        }
    }
    // Return the number of steps completed, stopping before overflow.
    fn advance<const N: usize>(
        &mut self,
        steps: &mut [Step<N>],
        states: &mut Vec<Entry<N>>,
        next: &mut Vec<Entry<N>>,
        cap: usize,
        cache: &mut super::Cache,
    ) -> Result<usize> {
        for (k, st) in steps.iter_mut().enumerate() {
            if st.overflow(states, cap) {
                return Ok(k);
            }
            self.charge(states.len() * (1 + usize::from(st.branch)))?;
            // Preserve node order for unsplit plans. Each batch shares
            // the same trigonometric leaves at every parameter binding.
            let (sin, cos) = *st.trig.get_or_insert_with(|| {
                (
                    Term::new(self.push(Op::Trig(st.pulse, true)), st.phase),
                    Term::new(self.push(Op::Trig(st.pulse, false)), 0),
                )
            });
            next.clear();
            for &(mut key, value) in states.iter() {
                let anti = key.dot(st.a);
                for _ in 0..=usize::from(st.branch) {
                    let weight = st.weight(key, anti, sin, cos);
                    if weight != Term::ZERO {
                        next.push((key.and(st.keep), self.mul(value, weight, cache)));
                    }
                    key.xor(st.start);
                }
            }
            if next.is_empty() {
                states.clear();
                break;
            }
            if st.merge {
                let before = next.len();
                next.sort_unstable_by_key(|&(key, _)| key);
                next.dedup_by(|later, earlier| {
                    if later.0 != earlier.0 {
                        return false;
                    }
                    earlier.1 = self.add(earlier.1, later.1, cache);
                    true
                });
                self.charge(before - next.len())?;
            }
            std::mem::swap(states, next);
        }
        Ok(steps.len())
    }
    // Retain the batch sizes calculated for full-width entries, so the
    // join and batch buffers still fit the original byte allowance.
    fn batches<const N: usize>(
        &mut self,
        steps: &mut [Step<N>],
        states: &mut Vec<Entry<N>>,
        cache: &mut super::Cache,
    ) -> Result<()> {
        let coords: Vec<_> = steps.last().unwrap().keep.ones().skip(1).collect();
        let count = 1usize << coords.len();
        let mut join = vec![Term::ZERO; count];
        let cap = (MAX_ENTRIES * size_of::<Entry<WORDS>>() - count * size_of::<Term>())
            / (2 * size_of::<Entry<WORDS>>());

        // One prefix can emit at most 2^peak entries before merging.
        // Count only newly introduced coordinates still needed at each
        // step. When that bound exceeds cap, try one prefix and check
        // actual emissions.
        let mut live = Packed::<N>::default();
        let mut peak = 0;
        for step in steps.iter() {
            live.union(step.start);
            peak = peak.max(live.ones().count());
            live = live.and(step.keep);
        }
        let size = cap.checked_shr(peak as u32).unwrap_or(0).max(1);
        let mut current = Vec::with_capacity(cap);
        let mut next = Vec::with_capacity(cap);
        for part in states.chunks(size) {
            current.clear();
            current.extend_from_slice(part);
            if self.advance(steps, &mut current, &mut next, cap, cache)? != steps.len() {
                return Err(LIMIT);
            }
            self.charge(1)?;
            for &(key, v) in &current {
                let idx = coords
                    .iter()
                    .rev()
                    .fold(0, |acc, &i| (acc << 1) | usize::from(key.has(i)));
                if join[idx] == Term::ZERO {
                    join[idx] = v;
                } else {
                    self.charge(1)?;
                    join[idx] = self.add(join[idx], v, cache);
                }
            }
        }
        drop(current);
        drop(next);
        states.clear();
        for (idx, v) in join.into_iter().enumerate() {
            if v != Term::ZERO {
                states.push((assign(&coords, idx), v));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schedule_preserves_every_projected_selection_and_sign() {
        let coords = [1, 63, 64, 129, 255, 511];
        let mut seed = 311u64;
        let mut random = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut signs_changed = 0;
        for _ in 0..16 {
            let mut factors = vec![];
            let mut forms = vec![];
            for i in 0..72 {
                let group = i / 12;
                // Start one choice per group. Later selections include
                // copies of old choices and affine offsets.
                let offset = if random() & 1 == 0 {
                    Bits::unit(0)
                } else {
                    Bits::default()
                };
                let mut s = offset;
                let id = if i % 12 == 0 {
                    group
                } else {
                    random() as usize % (group + 1)
                };
                s.set(coords[id]);
                let mut a = Bits::default();
                let mut raw_a = Bits::default();
                if i > 0 {
                    let dep = random() as usize % i;
                    a = forms[3 * dep];
                    raw_a.set(dep + 1);
                }
                let mut z = offset;
                let mut raw_z = offset;
                for j in 0..i {
                    if random() & 3 == 0 {
                        z.xor(forms[3 * j]);
                        raw_z.set(j + 1);
                    }
                }
                factors.push([Bits::unit(i + 1), raw_a, raw_z]);
                forms.extend([s, a, z]);
            }
            let before = forms.clone();
            let mut perm: Vec<_> = (0..factors.len()).collect();
            schedule(&factors, &mut perm, &mut forms);
            let mut seen = Bits::unit(0);
            let mut ids = Vec::new();
            for (&i, &[s, a, z]) in perm.iter().zip(forms.as_chunks::<3>().0) {
                assert!(s == before[3 * i] && a == before[3 * i + 1]);
                signs_changed += usize::from(z != before[3 * i + 2]);
                assert!(a.and(seen) == a && z.and(seen) == z);
                ids.extend(s.ones().filter(|&j| !seen.has(j)));
                seen.union(s);
            }
            assert_eq!(ids, coords);
            for mask in 0..64 {
                let key: Bits = assign(&coords, mask);
                let phase = |xs: &[Bits]| {
                    xs.as_chunks::<3>()
                        .0
                        .iter()
                        .fold(false, |acc, &[s, _, z]| acc ^ (key.dot(s) && key.dot(z)))
                };
                assert_eq!(phase(&before), phase(&forms));
            }
        }
        assert!(signs_changed > 0);
    }

    fn introduce(i: usize, keep: Bits) -> Step<WORDS> {
        Step {
            s: Bits::unit(i),
            a: Bits::unit(0),
            z: Bits::default(),
            start: Bits::unit(i),
            keep,
            pulse: 0,
            phase: 0,
            trig: None,
            branch: true,
            merge: !keep.has(i),
        }
    }

    #[test]
    fn capacity_includes_new_bit_before_last_use_expires() {
        let mut keep = Bits::unit(0);
        let mut steps = Vec::new();
        for i in 1..=63 {
            keep.set(64 + i);
            let mut st = introduce(64 + i, keep);
            // Commuting factors only allow unselected branches.
            st.a = Bits::default();
            steps.push(st);
        }
        assert_eq!(narrow(&steps).unwrap()[62].keep.word(), u64::MAX);
        let mut last = introduce(511, Bits::unit(0));
        last.a = keep;
        steps.push(last);
        assert!(narrow(&steps).is_none());
        let mut g = [0.];
        let value = Tape::walk(steps, 0)
            .unwrap()
            .eval(&[(0., 1.)], &[(0, 1.)], &mut g);
        assert_eq!((value, g), (1., [1.]));
    }

    #[test]
    fn recycled_bits_preserve_long_lived_sign_and_commutation() {
        let hub = Bits::unit(511);
        let mut keep = Bits::unit(0);
        keep.union(hub);
        let mut steps = vec![introduce(511, keep)];
        for i in 1..=200 {
            let mut st = introduce(i, if i == 200 { Bits::unit(0) } else { keep });
            st.a = hub;
            st.z = hub;
            st.pulse = 1;
            steps.push(st);
        }
        let compact = narrow(&steps).unwrap();
        assert_eq!(compact[1].start.word(), compact[200].start.word());
        // cos(h) + sin(h) (cos(t) - sin(t))^200, at h=pi/2 and t=0.
        for tape in [
            Tape::walk(steps, 0).unwrap(),
            Tape::walk(compact, 0).unwrap(),
        ] {
            let mut g = [0.; 2];
            let value = tape.eval(&[(1., 0.), (0., 1.)], &[(0, 1.), (1, 1.)], &mut g);
            assert_eq!((value, g), (1., [-1., -200.]));
        }
    }
}
