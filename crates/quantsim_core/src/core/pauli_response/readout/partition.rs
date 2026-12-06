//! Partition joint Z parity readings by commutation and flip dependencies.
use super::super::{frame::SharedFrame, ResponsePlan, LIMIT};
use super::{columns, BTreeMap, Bits, Frame, Gate, Result};

pub(super) struct Components(Vec<usize>);
impl Components {
    pub(super) fn root(&mut self, mut i: usize) -> usize {
        while self.0[i] != i {
            self.0[i] = self.0[self.0[i]];
            i = self.0[i];
        }
        i
    }
    pub(super) fn join(&mut self, i: usize, j: usize) {
        let a = self.root(i);
        let b = self.root(j);
        self.0[a.max(b)] = a.min(b);
    }
}

// Partition the nonexcluded labels first. Express excluded measurements
// in their flip basis, extending the basis when necessary.
pub(super) fn components(f: &Frame, excluded: usize) -> (Components, Vec<Bits>) {
    let m = f.anti.len();
    let mut comp = Components((0..=m).collect());
    for (i, anti) in f.anti.iter().enumerate() {
        for j in anti.ones().filter(|&j| j > excluded) {
            comp.join(i + 1, j);
        }
    }
    // An independent set of wire columns preserves the nullspace of
    // the matrix of flip masks while keeping all rows in packed Bits.
    let wires = columns(f.flips().iter().copied(), m).wires;
    let mut x = vec![Bits::default(); m + 1];
    for (k, &w) in wires.iter().enumerate() {
        for i in f.flips()[w].ones() {
            x[i].set(k);
        }
    }
    let mut coords = vec![Bits::default(); m + 1];
    let mut piv = vec![None; wires.len()];
    for i in (excluded + 1..=m).chain(1..=excluded) {
        let mut v = x[i];
        let mut ids = Bits::unit(i);
        while let Some(p) = v.high() {
            if let Some((b, c)) = piv[p] {
                v.xor(b);
                ids.xor(c);
            } else {
                coords[i] = Bits::unit(i);
                piv[p] = Some((v, ids));
                break;
            }
        }
        // Each dependent row defines a fundamental circuit. Joining
        // its labels confines every nullspace relation to a sum of
        // within-component relations, including higher-order ones.
        if v.empty() {
            ids.xor(Bits::unit(i));
            coords[i] = ids;
            if i > excluded {
                for j in ids.ones() {
                    comp.join(i, j);
                }
            }
        }
    }
    (comp, coords)
}

/// Independent groups of computational output parities on a zero input.
/// Valid simultaneously for every fixed vector of rotation parameters.
/// A group can be larger than necessary. Mixing over a shared random
/// parameter can correlate the groups.
#[derive(Debug)]
pub struct ParityPartition {
    groups: Vec<Vec<usize>>,
}

impl ParityPartition {
    /// Each row lists distinct output wires whose bits are XORed. The empty
    /// row is deterministic zero. At most 511 rows and active rotation
    /// labels combined, with the usual response input limits. If accounting
    /// for independent physical readout flips, merge groups sharing a
    /// measured wire as well. Does not cover correlated readout errors.
    pub fn new(
        width: usize,
        params: usize,
        gates: &[Gate],
        parities: &[Vec<usize>],
        readout_flips: bool,
    ) -> Result<Self> {
        let f = Frame::parities(width, params, gates, parities)?;
        Ok(Self::analyze(&f, parities, readout_flips).0)
    }

    fn analyze(f: &Frame, parities: &[Vec<usize>], readout_flips: bool) -> (Self, Vec<Bits>) {
        let width = f.flips().len();
        let (mut comp, coords) = components(f, 0);
        if readout_flips {
            let mut seen = vec![None; width];
            for (i, row) in parities.iter().enumerate() {
                for &w in row {
                    if let Some(j) = seen[w].replace(i + 1) {
                        comp.join(i + 1, j);
                    }
                }
            }
        }
        let mut groups = BTreeMap::<usize, Vec<usize>>::new();
        for i in 0..parities.len() {
            groups.entry(comp.root(i + 1)).or_default().push(i);
        }
        (
            Self {
                groups: groups.into_values().collect(),
            },
            coords,
        )
    }
    /// Indices in the original list of parities.
    pub fn groups(&self) -> &[Vec<usize>] {
        &self.groups
    }
    /// Required nonconstant moments for full tables within each group.
    /// None means the count does not fit in usize.
    pub fn moments(&self) -> Option<usize> {
        self.groups.iter().try_fold(0usize, |n, g| {
            n.checked_add(1usize.checked_shl(g.len() as u32)? - 1)
        })
    }
}

/// Reusable joint probability tables, factored over independent groups.
/// Each table is obtained by a Walsh transform of its parity moments.
/// The product of the local probabilities gives a full outcome probability.
pub struct JointParityPlan {
    fair: usize,
    partition: ParityPartition,
    params: usize,
    tables: Vec<Vec<(ResponsePlan, f64)>>,
}

impl JointParityPlan {
    /// Compile under a caller-supplied limit on nonconstant moments and
    /// the individual ResponsePlan limits. This count is not a byte limit.
    /// The flip rate is independent and identical on all physical bits.
    pub fn new(
        width: usize,
        params: usize,
        gates: &[Gate],
        parities: &[Vec<usize>],
        rate: f64,
        max_moments: usize,
    ) -> Result<Self> {
        if !(0. ..=1.).contains(&rate) {
            return Err("invalid readout flip rate");
        }
        let f = Frame::parities(width, params, gates, parities)?;
        let (partition, coords) = ParityPartition::analyze(&f, parities, rate > 0. && rate < 1.);
        if partition.moments().ok_or(LIMIT)? > max_moments {
            return Err("joint parity moment budget exhausted");
        }
        let shared = SharedFrame::new(f, coords, parities.len());
        let mut tables = Vec::new();
        for group in partition.groups() {
            let mut t = Vec::new();
            let mut wires = if rate == 0. {
                vec![]
            } else {
                vec![0u64; width.div_ceil(64)]
            };
            for k in 1..(1usize << group.len()) {
                let mut selected = Bits::default();
                wires.fill(0);
                for (j, &r) in group.iter().enumerate() {
                    if k >> j & 1 != 0 {
                        selected.set(r + 1);
                        if rate != 0. {
                            for &w in &parities[r] {
                                wires[w / 64] ^= 1 << (w % 64);
                            }
                        }
                    }
                }
                let weight = wires.iter().map(|v| v.count_ones()).sum::<u32>();
                let r = ResponsePlan::from_frame(params, shared.moment(selected), true)?;
                t.push((r, (1. - 2. * rate).powi(weight as i32)));
            }
            tables.push(t);
        }
        Ok(Self {
            partition,
            params,
            fair: 0,
            tables,
        })
    }
    pub(super) fn latent(
        params: usize,
        groups: Vec<Vec<usize>>,
        tables: Vec<Vec<(ResponsePlan, f64)>>,
    ) -> Self {
        Self {
            partition: ParityPartition { groups },
            params,
            fair: 0,
            tables,
        }
    }
    pub(super) fn append_uniform(&mut self, n: usize) {
        let start = self.partition.groups.iter().map(Vec::len).sum::<usize>();
        self.partition
            .groups
            .extend((start..start + n).map(|i| vec![i]));
        self.fair += n;
    }
    pub(super) fn uniform_bits(&self) -> usize {
        self.fair
    }
    pub fn partition(&self) -> &ParityPartition {
        &self.partition
    }
    /// Bit j indexes the jth parity in the corresponding group. Raw
    /// binary64 values, including possible small negative rounding errors.
    pub fn probabilities(&self, params: &[f64]) -> Result<Vec<Vec<f64>>> {
        if params.len() != self.params || params.iter().any(|a| !a.is_finite()) {
            return Err("invalid parameters");
        }
        self.tables
            .iter()
            .map(|table| {
                let mut x = Vec::with_capacity(table.len() + 1);
                x.push(1.);
                for (p, a) in table {
                    x.push(p.expectation(params)? * a);
                }
                let mut step = 1;
                while step < x.len() {
                    for pair in x.chunks_exact_mut(2 * step) {
                        let (l, r) = pair.split_at_mut(step);
                        for (a, b) in l.iter_mut().zip(r) {
                            let c = *a;
                            *a = (c + *b) * 0.5;
                            *b = (c - *b) * 0.5;
                        }
                    }
                    step *= 2;
                }
                Ok(x)
            })
            .chain((0..self.fair).map(|_| Ok(vec![0.5, 0.5])))
            .collect()
    }
}
