//! Distinguish generators with equal flip masks by changing the input.
use super::{axes, columns, flip_masks, BTreeMap, Bits, Columns, Frame, Gate, Result};

/// A uniform family of computational inputs for a certified real readout.
/// At zero, distinct input-frame Pauli labels (up to sign) have orthogonal
/// scores when averaged over the settings. Identical labels still combine.
/// Use equal shots per setting, or sample settings uniformly. Keep the
/// setting attached to each shot. Tied parameters need not be identifiable.
#[derive(Debug)]
pub struct ProbeSchedule {
    wires: Vec<usize>,
    // Bit k of entry i selects pivot wire i in generator k.
    codes: Vec<usize>,
    settings: usize,
    labels: usize,
    largest: usize,
}

impl ProbeSchedule {
    /// Compile a schedule for the same family as RealReadout. The number
    /// of settings can exceed the minimum for groups larger than two.
    pub fn design(width: usize, params: usize, gates: &[Gate]) -> Result<Option<Self>> {
        let f = Frame::generators(width, params, gates)?;
        if axes(&f).is_none() {
            return Ok(None);
        }
        let m = f.angles.len();
        let mut groups = BTreeMap::<Vec<u64>, Vec<usize>>::new();
        for (i, x) in flip_masks(&f).into_iter().enumerate() {
            groups.entry(x).or_default().push(i + 1);
        }
        // Within each group use its first label as reference. A column
        // contains relative sign changes induced by flipping one wire.
        let mut active = Bits::default();
        let mut anchors = vec![];
        for g in groups.values().filter(|g| g.len() > 1) {
            let mut mask = Bits::default();
            for &i in g {
                mask.set(i);
            }
            active.union(mask);
            anchors.push((g[0], mask));
        }
        let cols = f.signs().iter().map(|&v| {
            let mut x = v.and(active);
            for &(i, mask) in &anchors {
                if v.has(i) {
                    x.xor(mask);
                }
            }
            x
        });
        let Columns { pivots, wires } = columns(cols, m);
        // Reduced column basis. Its pivot labels each have a unit
        // signature. Retain the physical wires realizing each probe.
        let mut basis: Vec<_> = pivots.into_iter().flatten().collect();
        for k in 0..basis.len() {
            let (v, p) = basis[k];
            let pivot = v.high().unwrap();
            for (w, q) in &mut basis[k + 1..] {
                if w.has(pivot) {
                    w.xor(v);
                    q.xor(p);
                }
            }
        }
        let mut signatures = vec![Bits::default(); m + 1];
        for (k, (v, _)) in basis.iter().enumerate() {
            for i in v.ones() {
                signatures[i].set(k);
            }
        }
        let mut last = vec![vec![]; basis.len()];
        let mut labels = 0;
        let mut largest = 0;
        for g in groups.values_mut() {
            g.sort_unstable_by_key(|&i| signatures[i]);
            g.dedup_by_key(|i| signatures[*i]);
            largest = largest.max(g.len());
            labels += g.len();
            for (a, &i) in g.iter().enumerate() {
                for &j in &g[..a] {
                    let mut d = signatures[i];
                    d.xor(signatures[j]);
                    last[d.high().unwrap()].push((i, j));
                }
            }
        }
        // Assign a binary code increment at each basis position. When
        // two signatures differ here for the last time, avoid exactly
        // the increment that would make their final codes identical.
        let mut tags = vec![0usize; m + 1];
        let mut codes = vec![0; wires.len()];
        let mut max_shift = 0;
        for ((changes, prep), pairs) in basis.iter().zip(last) {
            let mut forbidden = vec![false; pairs.len() + 1];
            for (i, j) in pairs {
                if let Some(f) = forbidden.get_mut(tags[i] ^ tags[j]) {
                    *f = true;
                }
            }
            let shift = forbidden.iter().position(|&f| !f).unwrap();
            max_shift = max_shift.max(shift);
            for i in changes.ones() {
                tags[i] ^= shift;
            }
            for i in prep.ones() {
                codes[i] ^= shift;
            }
        }
        let settings = (max_shift + 1).next_power_of_two();
        Ok(Some(Self {
            wires,
            codes,
            settings,
            labels,
            largest,
        }))
    }

    /// Number of settings in the uniform design, including input zero.
    pub fn settings(&self) -> usize {
        self.settings
    }

    /// Distinct generator labels modulo sign. Coincident labels cannot
    /// be separated at first order by changing the input alone.
    pub fn labels(&self) -> usize {
        self.labels
    }

    /// Largest number of distinct labels with the same flip mask.
    pub fn largest_group(&self) -> usize {
        self.largest
    }

    /// Wires to flip with X **before** the original circuit. Pass that
    /// augmented circuit to RealReadout::design to get its endpoint
    /// measurement and score. For a mirror the extra output X gates
    /// can also be implemented by classical relabeling of Y outcomes.
    pub fn input(&self, setting: usize) -> Result<Vec<usize>> {
        if setting >= self.settings {
            return Err("invalid preparation index");
        }
        Ok(self
            .wires
            .iter()
            .zip(&self.codes)
            .filter_map(|(&i, &mask)| ((mask & setting).count_ones() & 1 != 0).then_some(i))
            .collect())
    }
}
