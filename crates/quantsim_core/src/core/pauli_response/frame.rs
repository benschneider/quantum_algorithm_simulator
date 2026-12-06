//! Columns of the observable and rotation generators in the input frame.
//! Each wire stores their X and Z bits. Clifford conjugation acts on all
//! columns together. The two phase bits encode i^p in normal order X Z.
mod shared;
use super::{Dimensions, Gate, Pauli, Result, LIMIT, MAX_LABELS, WORDS};
pub(super) use shared::SharedFrame;
pub(super) type Bits = Packed<WORDS>;
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Packed<const N: usize>([u64; N]);
impl Packed<1> {
    pub fn word(self) -> u64 {
        self.0[0]
    }
}
impl<const N: usize> Default for Packed<N> {
    fn default() -> Self {
        Self([0; N])
    }
}
impl<const N: usize> Packed<N> {
    pub fn unit(i: usize) -> Self {
        let mut r = Self::default();
        r.set(i);
        r
    }
    pub fn set(&mut self, i: usize) {
        self.0[i / 64] |= 1 << (i % 64);
    }
    pub fn has(self, i: usize) -> bool {
        (self.0[i / 64] >> (i % 64)) & 1 != 0
    }
    pub fn empty(self) -> bool {
        self.0 == [0; N]
    }
    pub fn xor(&mut self, b: Self) {
        for (x, y) in self.0.iter_mut().zip(b.0) {
            *x ^= y;
        }
    }
    pub fn union(&mut self, b: Self) {
        for (x, y) in self.0.iter_mut().zip(b.0) {
            *x |= y;
        }
    }
    pub fn and(self, b: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] & b.0[i]))
    }
    pub fn dot(self, b: Self) -> bool {
        self.0
            .iter()
            .zip(b.0)
            .fold(0, |p, (x, y)| p ^ (x & y))
            .count_ones()
            & 1
            != 0
    }
    pub fn ones(self) -> impl Iterator<Item = usize> {
        self.0.into_iter().enumerate().flat_map(|(k, mut x)| {
            std::iter::from_fn(move || {
                if x == 0 {
                    return None;
                }
                let i = k * 64 + x.trailing_zeros() as usize;
                x &= x - 1;
                Some(i)
            })
        })
    }
    pub fn high(self) -> Option<usize> {
        self.0
            .iter()
            .rposition(|&x| x != 0)
            .map(|k| 64 * k + 63 - self.0[k].leading_zeros() as usize)
    }
}

pub(super) struct Frame {
    x: Vec<Bits>,
    z: Vec<Bits>,
    lo: Bits,
    hi: Bits,
    pub anti: Vec<Bits>,
    pub angles: Vec<(usize, f64)>,
    rotations: usize,
}
impl Frame {
    pub fn phase(&self, i: usize) -> usize {
        usize::from(self.lo.has(i)) + 2 * usize::from(self.hi.has(i))
    }
    fn insert(&mut self, id: usize, p: &[(usize, Pauli)]) {
        let mut y = 0;
        for &(w, op) in p {
            if !matches!(op, Pauli::Z) {
                self.x[w].set(id);
            }
            if !matches!(op, Pauli::X) {
                self.z[w].set(id);
            }
            y += usize::from(matches!(op, Pauli::Y));
        }
        if y & 1 != 0 {
            self.lo.set(id);
        }
        if y & 2 != 0 {
            self.hi.set(id);
        }
    }
    pub fn new(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[(usize, Pauli)],
    ) -> Result<Self> {
        Self::build(n, params, gates, measured, false, &[])
    }

    pub fn generators(n: usize, params: usize, gates: &[Gate]) -> Result<Self> {
        Self::build(n, params, gates, &[], true, &[])
    }

    pub fn parities(n: usize, params: usize, gates: &[Gate], rows: &[Vec<usize>]) -> Result<Self> {
        Self::build(n, params, gates, &[], false, rows)
    }

    pub fn signs(&self) -> &[Bits] {
        &self.z
    }

    pub fn flips(&self) -> &[Bits] {
        &self.x
    }

    fn build(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[(usize, Pauli)],
        all: bool,
        parities: &[Vec<usize>],
    ) -> Result<Self> {
        if n > 65536 || params > 65536 || gates.len() > 1 << 20 {
            return Err(LIMIT);
        }
        let mut f = Self {
            x: vec![Bits::default(); n],
            z: vec![Bits::default(); n],
            lo: Bits::default(),
            hi: Bits::default(),
            anti: vec![],
            angles: vec![],
            rotations: 0,
        };
        let mut seen = vec![0usize; n];
        let mut epoch = 0;
        let mut axes = 0;
        let mut validate = |string: &[(usize, Pauli)]| {
            epoch += 1;
            if string.len() > n {
                return Err("invalid Pauli string");
            }
            axes += string.len();
            if axes > 1 << 22 {
                return Err(LIMIT);
            }
            for &(i, _) in string {
                if i >= n || seen[i] == epoch {
                    return Err("invalid Pauli string");
                }
                seen[i] = epoch;
            }
            Ok(())
        };
        validate(measured)?;
        f.insert(0, measured);
        if parities.len() >= MAX_LABELS {
            return Err(LIMIT);
        }
        for (i, row) in parities.iter().enumerate() {
            if row.len() > n {
                return Err("invalid parity");
            }
            let string: Vec<_> = row.iter().map(|&w| (w, Pauli::Z)).collect();
            validate(&string)?;
            f.insert(i + 1, &string);
            f.anti.push(Bits::default());
            f.angles.push((0, 0.));
        }
        for gate in gates.iter().rev() {
            match *gate {
                Gate::Rotate {
                    ref string,
                    slot,
                    scale,
                } => {
                    validate(string)?;
                    if string.is_empty() || slot >= params || !scale.is_finite() {
                        return Err("invalid rotation");
                    }
                    f.rotations += 1;
                    let mut anti = Bits::default();
                    for &(w, op) in string {
                        if !matches!(op, Pauli::Z) {
                            anti.xor(f.z[w]);
                        }
                        if !matches!(op, Pauli::X) {
                            anti.xor(f.x[w]);
                        }
                    }
                    if (!all && anti.empty()) || scale == 0. {
                        continue;
                    }
                    let id = f.anti.len() + 1;
                    if id >= MAX_LABELS {
                        return Err(LIMIT);
                    }
                    f.insert(id, string);
                    f.anti.push(anti);
                    f.angles.push((slot, scale));
                }
                Gate::Cx(a, b) | Gate::Cz(a, b) | Gate::Swap(a, b) => {
                    if a >= n || b >= n || a == b {
                        return Err("invalid pair");
                    }
                    let x = f.x[a];
                    let y = f.x[b];
                    match gate {
                        Gate::Cx(..) => {
                            let z = f.z[b];
                            f.x[b].xor(x);
                            f.z[a].xor(z);
                        }
                        Gate::Cz(..) => {
                            f.hi.xor(x.and(y));
                            f.z[b].xor(x);
                            f.z[a].xor(y);
                        }
                        _ => {
                            f.x.swap(a, b);
                            f.z.swap(a, b);
                        }
                    }
                }
                Gate::H(w) | Gate::X(w) | Gate::Y(w) | Gate::Z(w) | Gate::S(w) | Gate::Sdg(w) => {
                    if w >= n {
                        return Err("invalid wire");
                    }
                    let x = f.x[w];
                    let z = f.z[w];
                    match gate {
                        Gate::H(_) => {
                            f.hi.xor(x.and(z));
                            f.x[w] = z;
                            f.z[w] = x;
                        }
                        Gate::X(_) => f.hi.xor(z),
                        Gate::Z(_) => f.hi.xor(x),
                        Gate::Y(_) => {
                            f.hi.xor(z);
                            f.hi.xor(x);
                        }
                        // S^dag X S = -i X Z. Add -x or +x modulo four.
                        _ => {
                            f.hi.xor(f.lo.and(x));
                            if matches!(gate, Gate::S(_)) {
                                f.hi.xor(x);
                            }
                            f.lo.xor(x);
                            f.z[w].xor(x);
                        }
                    }
                }
            }
        }
        Ok(f)
    }
    pub fn system(&self) -> (Dimensions, Vec<Bits>) {
        let active = self.angles.len();
        let mut rows = vec![Bits::default(); active + 1];
        for &x in &self.x {
            let mut v = x;
            while let Some(j) = v.high() {
                if rows[j].empty() {
                    rows[j] = v;
                    break;
                }
                v.xor(rows[j]);
            }
        }
        let rank = rows[1..].iter().filter(|r| !r.empty()).count();
        (
            Dimensions {
                rotations: self.rotations,
                active,
                rank,
                free: active - rank,
                consistent: rows[0].empty(),
            },
            rows,
        )
    }
    pub fn cross_terms(&self, possible: Bits) -> Vec<Bits> {
        let mut zx = vec![Bits::default(); self.angles.len() + 1];
        for (&z, &x) in self.z.iter().zip(&self.x) {
            for j in z.and(possible).ones() {
                zx[j].xor(x);
            }
        }
        zx
    }
}
