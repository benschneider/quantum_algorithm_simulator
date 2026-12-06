//! Reconstruct a moment in coordinates of independent input flip masks.
use super::{Bits, Frame};

pub(in super::super) struct SharedFrame {
    f: Frame,
    // x[i] gives the expansion of the original flip mask of label i
    // in a basis of independent original labels (indexed by label ID).
    x: Vec<Bits>,
    // zx[i][j] = z_i dot x_j in physical coordinates.
    zx: Vec<Bits>,
    outputs: usize,
}

impl SharedFrame {
    pub fn new(mut f: Frame, x: Vec<Bits>, outputs: usize) -> Self {
        let mut all = Bits::default();
        for i in 1..=f.anti.len() {
            all.set(i);
        }
        let zx = f.cross_terms(all);
        f.x = Vec::new();
        f.z = Vec::new();
        Self { f, x, zx, outputs }
    }

    // Labels supplied in logical coordinates, measured first, then
    // rotation generators in backward order. Here zx stores Z directly
    // on the independent axes used by x, as in the pivot columns of new.
    pub fn logical(
        labels: &[(Bits, Bits, usize)],
        angles: Vec<(usize, f64)>,
        outputs: usize,
    ) -> Self {
        let mut f = Frame {
            x: vec![],
            z: vec![],
            lo: Bits::default(),
            hi: Bits::default(),
            anti: vec![],
            rotations: angles.len() - outputs,
            angles,
        };
        let mut x = vec![Bits::default()];
        let mut zx = vec![Bits::default()];
        for &(a, b, p) in labels {
            let i = x.len();
            if p & 1 != 0 {
                f.lo.set(i)
            }
            if p & 2 != 0 {
                f.hi.set(i)
            }
            let mut anti = Bits::default();
            for j in 1..i {
                if a.dot(zx[j]) ^ b.dot(x[j]) {
                    anti.set(j)
                }
            }
            f.anti.push(anti);
            x.push(a);
            zx.push(b);
        }
        Self { f, x, zx, outputs }
    }

    /// Product of the selected commuting output observables, followed
    /// by the same backward relevance scan as the single-output frame.
    pub fn moment(&self, selected: Bits) -> Frame {
        self.project(selected, None)
    }

    /// Contribution of one component to a deterministic Clifford output.
    /// Its fixed output sign is applied once outside the components.
    pub fn diagonal_component(&self, selected: Bits, allowed: Bits) -> Frame {
        self.project(selected, Some(allowed))
    }

    pub fn fixed_negative(&self, selected: Bits) -> bool {
        let (x, _, phase) = self.product(selected);
        debug_assert!(x.empty() && phase & 1 == 0);
        debug_assert!(self.f.anti.iter().all(|a| !a.dot(selected)));
        phase & 2 != 0
    }

    fn product(&self, selected: Bits) -> (Bits, Bits, usize) {
        let mut x = Bits::default();
        let mut z = Bits::default();
        let mut phase = 0;
        for i in selected.ones() {
            phase += self.f.phase(i) + 2 * usize::from(self.zx[i].dot(x));
            x.xor(self.x[i]);
            z.xor(self.zx[i]);
        }
        (x, z, phase)
    }
    fn project(&self, selected: Bits, allowed: Option<Bits>) -> Frame {
        let (x, z, mut phase) = self.product(selected);
        if allowed.is_some() {
            debug_assert!(x.empty());
            phase = 0;
        }
        let mut axes = x;

        let mut active = Bits::default();
        let mut ids = [0u16; super::MAX_LABELS];
        let mut count = 0;
        for k in self.outputs..self.f.anti.len() {
            if allowed.is_some_and(|m| !m.has(k + 1)) {
                continue;
            }
            let a = self.f.anti[k];
            let direct = a.dot(selected);
            let indirect = a.and(active);
            if !direct && indirect.empty() {
                continue;
            }
            let i = k + 1;
            active.set(i);
            count += 1;
            ids[i] = count as u16;
            axes.union(self.x[i]);
        }
        let mut wire = [0u16; super::MAX_LABELS];
        let mut n = 0;
        for j in axes.ones() {
            wire[j] = n as u16;
            n += 1;
        }
        let mut f = Frame {
            x: vec![Bits::default(); n],
            z: vec![Bits::default(); n],
            lo: Bits::default(),
            hi: Bits::default(),
            angles: Vec::with_capacity(count),
            anti: Vec::with_capacity(count),
            rotations: self.f.rotations,
        };
        // A physical basis state reached from zero has address B t,
        // where the columns of B are the selected independent flips.
        // On this subspace i^p X^x Z^z acts with the same phase p,
        // flips the coordinates of x, and reads the sign (B^T z) dot t.
        let mut insert = |i, x: Bits, z: Bits, p: usize| {
            if p & 1 != 0 {
                f.lo.set(i);
            }
            if p & 2 != 0 {
                f.hi.set(i);
            }
            for j in x.ones() {
                f.x[wire[j] as usize].set(i);
            }
            for j in z.and(axes).ones() {
                f.z[wire[j] as usize].set(i);
            }
        };
        insert(0, x, z, phase);
        for i in active.ones() {
            insert(ids[i] as usize, self.x[i], self.zx[i], self.f.phase(i));
            let a = self.f.anti[i - 1];
            let mut anti = Bits::default();
            if a.dot(selected) {
                anti.set(0);
            }
            for j in a.and(active).ones() {
                anti.set(ids[j] as usize);
            }
            f.anti.push(anti);
            f.angles.push(self.f.angles[i - 1]);
        }
        f
    }
}
