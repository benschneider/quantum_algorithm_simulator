//! Exact (up to floating-point arithmetic) Z-string expectation on a |+> product
//! input. Arbitrary parity phases and X mixers, including shared parameters.
//! No spatial ordering, bond truncation or tree topology is required. Intended
//! for local subcircuits. An expensive elimination order is declined at compile
//! time. The plan can be reused with new angles.
//!
//! ```
//! use quantsim_core::core::parity_network::{Gate, ParityPlan, ParityWorkspace};
//! let gates = [
//!     Gate::Phase { wires: vec![0, 1], slot: 0, scale: 1.0 },
//!     Gate::Mix { wire: 0, slot: 1, scale: 1.0 },
//!     Gate::Mix { wire: 1, slot: 1, scale: 1.0 },
//! ];
//! let plan = ParityPlan::new(2, 2, &gates, &[0, 1]).unwrap();
//! let mut workspace = ParityWorkspace::for_plans([&plan]);
//! let mut gradient = [0.0; 2];
//! for gamma in [0.0_f64, 0.4] {
//!     let zz = plan.evaluate_into(&[gamma, 0.2], &mut workspace, &mut gradient).unwrap();
//!     assert!((zz + gamma.sin() * 0.8_f64.sin()).abs() < 1e-12);
//!     assert!((gradient[0] + gamma.cos() * 0.8_f64.sin()).abs() < 1e-12);
//! }
//! ```
use num_complex::Complex64 as C;
use std::collections::BTreeSet;

/// Gate angle is scale times parameters[slot], in radians.
#[derive(Clone, Debug)]
pub enum Gate {
    /// Multiply odd-parity basis entries by exp(-i angle).
    Phase {
        wires: Vec<usize>,
        slot: usize,
        scale: f64,
    },
    /// Apply exp(-i angle X) (a rotation by twice the angle).
    Mix {
        wire: usize,
        slot: usize,
        scale: f64,
    },
}

const MAX_VARIABLES: usize = 512;
const MAX_GATES: usize = 2048;
const MAX_ENTRIES: usize = 1 << 20;
const MAX_VISITS: usize = 1 << 24;
const LIMIT: &str = "parity network exceeds contraction budget";

type Result<T> = std::result::Result<T, &'static str>;

#[derive(Clone, Copy)]
enum Source {
    Trace(bool),
    Phase(usize, f64),
    Mix(usize, f64),
}
impl Source {
    // Even/odd parity entries, their parameter derivatives and parameter slot.
    fn values(self, p: &[f64]) -> Result<([C; 2], [C; 2], Option<usize>)> {
        let (slot, k) = match self {
            Self::Trace(z) => {
                return Ok((
                    [C::from(0.5), C::from(if z { -0.5 } else { 0.5 })],
                    [C::ZERO; 2],
                    None,
                ))
            }
            Self::Phase(i, k) | Self::Mix(i, k) => (i, k),
        };
        let theta = p[slot] * k;
        if !theta.is_finite() {
            return Err("nonfinite gate angle");
        }
        let (s, c) = theta.sin_cos();
        let (v, d) = match self {
            Self::Phase(..) => ([C::ONE, C::new(c, -s)], [C::ZERO, C::new(-s * k, -c * k)]),
            Self::Mix(..) => (
                [C::from(c), C::new(0., -s)],
                [C::from(-s * k), C::new(0., -c * k)],
            ),
            _ => unreachable!(),
        };
        Ok((v, d, Some(slot)))
    }
}

mod batch;
pub use batch::ParityBatch;
mod order;
mod product;

#[derive(Clone)]
struct Table {
    scope: Vec<usize>,
    producer: usize,
}
struct Leaf {
    slice_mask: usize,
    offset: usize,
    len: usize,
    source: Source,
}
// Each bucket multiplies its incident tables, summing over the low bit.
// A final bucket just multiplies disconnected scalars. Each input is used
// exactly once. The first row of the index map contains producer IDs
// during planning, then offsets relative to the start of the input group.
// Remaining rows give the signed increment for each possible binary carry.
struct Bucket {
    // Bit of the output index summed by a fused consumer, or zero.
    fold: u32,
    base: u32,
    len: u32,
    output: usize,
    states: usize,
    inputs: usize,
    steps: Box<[u32]>,
}

/// Reusable variable elimination order for one parity observable.
pub struct ParityPlan {
    params: usize,
    leaves: Vec<Leaf>,
    buckets: Vec<Bucket>,
    entries: usize,
    shift: usize,
    max_scope: usize,
    max_inputs: usize,
    visits: usize,
    visit_limit: usize,
    doubled: bool,
    slices: usize,
}

/// Temporary buffers for serial evaluations of one or more parity plans.
/// Holds no plan references. Use one workspace per concurrent evaluator.
/// Buffers grow to the largest request and remain allocated until dropped.
#[derive(Default)]
pub struct ParityWorkspace {
    arena: Vec<C>,
    indices: Vec<u32>,
    prefix: Vec<C>,
}

fn grow<T: Clone>(v: &mut Vec<T>, n: usize, init: T) {
    if n > v.len() {
        v.reserve_exact(n - v.len());
        v.resize(n, init);
    }
}

impl ParityWorkspace {
    /// Prepare for all supplied plans without allocating new buffers as
    /// evaluation moves between them. The empty iterator is valid.
    pub fn for_plans<'a>(plans: impl IntoIterator<Item = &'a ParityPlan>) -> Self {
        let mut entries = 0;
        let mut inputs = 0;
        for p in plans {
            entries = entries.max(p.storage());
            inputs = inputs.max(p.max_inputs);
        }
        let mut workspace = Self::default();
        workspace.grow(entries, inputs);
        workspace
    }
    fn grow(&mut self, entries: usize, inputs: usize) {
        grow(&mut self.arena, entries, C::ZERO);
        grow(&mut self.indices, inputs, 0);
        grow(&mut self.prefix, inputs, C::ONE);
    }
}

fn size(bits: usize) -> Result<usize> {
    if bits > 20 {
        Err(LIMIT)
    } else {
        Ok(1 << bits)
    }
}
fn valid(wires: &[usize], n: usize) -> bool {
    wires.len() <= n
        && wires.iter().all(|&w| w < n)
        && wires.iter().collect::<BTreeSet<_>>().len() == wires.len()
}

impl ParityPlan {
    /// Compile in circuit order. Wires in the measured Z string must be distinct.
    /// Limited to 512 binary variables, 2048 gates/parameters, 2^20 stored
    /// complex entries per pass and 2^24 bucket input visits per traversal
    /// across all assignments. Compilation can try multiple orders.
    pub fn new(n: usize, params: usize, gates: &[Gate], measured: &[usize]) -> Result<Self> {
        Self::build(n, params, gates, measured, 0, MAX_VISITS)
    }

    /// Allow a caller-specified number of bucket input visits per traversal.
    /// The gradient requires two traversals. All assignments together count
    /// against this limit. The other limits of [Self::new] still apply.
    /// When the allowance is larger than the default, preserve any plan
    /// found by the default search. On refusal, try up to eight slice bits
    /// (256 sequential assignments), reusing the same numerical buffers.
    /// The search is heuristic and the pre-fusion visit check conservative.
    pub fn with_work_limit(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[usize],
        max_visits: usize,
    ) -> Result<Self> {
        Self::build(n, params, gates, measured, 0, max_visits)
    }

    fn build(
        n: usize,
        params: usize,
        gates: &[Gate],
        measured: &[usize],
        min_slices: usize,
        visit_limit: usize,
    ) -> Result<Self> {
        if n > MAX_VARIABLES || gates.len() > MAX_GATES || params > MAX_GATES {
            return Err(LIMIT);
        }
        if !valid(measured, n) {
            return Err("invalid measured wires");
        }
        for g in gates {
            let (ok, i, k) = match g {
                Gate::Phase { wires, slot, scale } => {
                    (!wires.is_empty() && valid(wires, n), slot, scale)
                }
                Gate::Mix { wire, slot, scale } => (*wire < n, slot, scale),
            };
            if !ok || *i >= params || !k.is_finite() {
                return Err("invalid gate");
            }
        }
        let mut plan = Self {
            params,
            leaves: vec![],
            buckets: vec![],
            entries: 0,
            shift: 0,
            max_scope: 0,
            max_inputs: 0,
            visits: 0,
            visit_limit: visit_limit.min(MAX_VISITS),
            doubled: false,
            slices: 0,
        };
        let mut tables = vec![];
        // The final bit is shared by bra and ket (diagonal readout).
        // Uniform input contributes one half per wire, independent of both
        // incoming bits. Place that scalar on the shared trace factor.
        for w in 0..n {
            plan.leaf(&mut tables, vec![w], Source::Trace(measured.contains(&w)))?;
        }
        let mut variables = n;
        for sign in [1., -1.] {
            let mut wires: Vec<_> = (0..n).collect();
            for g in gates.iter().rev() {
                match g {
                    Gate::Phase {
                        wires: ws,
                        slot,
                        scale,
                    } => plan.leaf(
                        &mut tables,
                        ws.iter().map(|&i| wires[i]).collect(),
                        Source::Phase(*slot, scale * sign),
                    )?,
                    Gate::Mix { wire, slot, scale } => {
                        if variables == MAX_VARIABLES {
                            return Err(LIMIT);
                        }
                        plan.leaf(
                            &mut tables,
                            vec![wires[*wire], variables],
                            Source::Mix(*slot, scale * sign),
                        )?;
                        wires[*wire] = variables;
                        variables += 1;
                    }
                }
            }
        }
        let base = plan.entries;
        // Complement every binary history variable. Each mix entry depends
        // on the XOR of two bits. Even parity phases and an even product of
        // measured Z signs also stay invariant. Fix one chosen bit to zero
        // and double the sum, including its parameter derivatives.
        let symmetric = measured.len().is_multiple_of(2)
            && gates.iter().all(|g| match g {
                Gate::Phase { wires, .. } => wires.len().is_multiple_of(2),
                Gate::Mix { .. } => true,
            });
        let mut misses = vec![];
        // Additional attempts are lazy. Preserve the schedule of every
        // previously admitted circuit, including its accumulation order.
        use order::Attempt;
        let attempts = (min_slices..=2)
            .map(Attempt::Ordinary)
            .chain((min_slices.max(1)..=2).map(Attempt::Replay))
            .chain([Attempt::Unpinned])
            .chain(
                (visit_limit > MAX_VISITS)
                    .then_some(0..=8)
                    .into_iter()
                    .flatten()
                    .map(Attempt::Extended),
            );
        for attempt in attempts {
            if matches!(attempt, Attempt::Extended(_)) {
                plan.visit_limit = visit_limit;
            }
            let slices = attempt.slices();
            for (order, fixed) in
                order::candidates(variables, &tables, base, symmetric, attempt, &mut misses)
            {
                plan.doubled = fixed.len() > slices;
                plan.slices = slices;
                plan.entries = base;
                plan.buckets.clear();
                plan.max_scope = 0;
                plan.max_inputs = 0;
                plan.visits = 0;
                if plan.compile(&tables, order, &fixed).is_ok() {
                    // The bucket mappings omit fixed variables (index bit zero).
                    // For each explicit assignment, recover its parity in the
                    // leaf value and derivative. The optional symmetry bit is
                    // always zero. All assignments share the same mappings.
                    for (leaf, t) in plan.leaves.iter_mut().zip(&tables) {
                        for (i, v) in fixed.iter().take(slices).enumerate() {
                            if t.scope.contains(v) {
                                leaf.slice_mask |= 1 << i;
                            }
                        }
                    }
                    plan.layout();
                    return Ok(plan);
                }
            }
        }
        Err(LIMIT)
    }

    fn compile(&mut self, tables: &[Table], order: Vec<usize>, fixed: &[usize]) -> Result<()> {
        let end = order.len();
        let mut rank = vec![end; end + fixed.len()];
        for (i, &v) in order.iter().enumerate() {
            rank[v] = i;
        }
        // Each table has a single consumer, the earliest variable in its
        // scope to be eliminated. Appending in creation order preserves
        // exactly the same product order as a stable partition at each step.
        let target = |t: &Table| t.scope.iter().map(|&v| rank[v]).min().unwrap_or(end);
        let mut pending = vec![vec![]; end + 1];
        for t in tables {
            pending[target(t)].push(t.clone());
        }
        for (i, v) in order.into_iter().enumerate() {
            let incident = std::mem::take(&mut pending[i]);
            let mut scope = vec![v];
            scope.extend(
                incident
                    .iter()
                    .flat_map(|t| t.scope.iter().copied())
                    .filter(|&i| i != v && !fixed.contains(&i))
                    .collect::<BTreeSet<_>>(),
            );
            let t = self.bucket(incident, scope)?;
            pending[target(&t)].push(t);
        }
        self.bucket(pending.pop().unwrap(), vec![])?;
        Ok(())
    }
    fn allocate(&mut self, n: usize) -> Result<usize> {
        let offset = self.entries;
        self.entries += n;
        if self.entries > MAX_ENTRIES {
            return Err(LIMIT);
        }
        Ok(offset)
    }
    fn leaf(&mut self, tables: &mut Vec<Table>, scope: Vec<usize>, source: Source) -> Result<()> {
        let len = size(scope.len())?;
        let offset = self.allocate(len)?;
        self.leaves.push(Leaf {
            slice_mask: 0,
            offset,
            len,
            source,
        });
        tables.push(Table {
            scope,
            producer: self.leaves.len() - 1,
        });
        Ok(())
    }
    fn bucket(&mut self, tables: Vec<Table>, scope: Vec<usize>) -> Result<Table> {
        let states = size(scope.len())?;
        let output = self.allocate((states / 2).max(1))?;
        self.visits = self
            .visits
            .checked_add(states.checked_mul(tables.len()).ok_or(LIMIT)?)
            .ok_or(LIMIT)?;
        if self.visits > self.visit_limit >> self.slices {
            return Err(LIMIT);
        }
        self.max_scope = self.max_scope.max(scope.len());
        self.max_inputs = self.max_inputs.max(tables.len());
        let inputs = tables.len();
        // All table indices are below MAX_ENTRIES (2^20). For a binary
        // increment with carry k, bit k changes from zero to one and the
        // lower bits all clear. Project that signed change onto each input's
        // axes. Wrapping addition represents negative steps, and the
        // resulting group-relative index is always in the original input table.
        let mut steps = vec![0u32; (scope.len() + 1) * inputs];
        for (j, t) in tables.iter().enumerate() {
            steps[j] = t.producer as u32;
            let mut lower = 0;
            for (k, v) in scope.iter().enumerate() {
                let bit = t.scope.iter().position(|w| w == v).map_or(0u32, |i| 1 << i);
                steps[(k + 1) * inputs + j] = bit.wrapping_sub(lower);
                lower |= bit;
            }
        }
        self.buckets.push(Bucket {
            fold: 0,
            base: 0,
            len: 0,
            output,
            states,
            inputs,
            steps: steps.into_boxed_slice(),
        });
        Ok(Table {
            scope: scope.into_iter().skip(1).collect(),
            producer: self.leaves.len() + self.buckets.len() - 1,
        })
    }

    // Pair a single-input sum with its producer. The latter consumes two
    // bits in two successive pairwise sums. Its existing input traversal
    // stays intact, with one bit removed from its output index. Do this
    // after admission to retain the original choice of order and pins.
    fn fuse_sums(&mut self) {
        let leaves = self.leaves.len();
        let mut ids = Vec::with_capacity(self.buckets.len());
        let mut kept = 0;
        for old in 0..self.buckets.len() {
            self.buckets.swap(old, kept);
            let (before, rest) = self.buckets.split_at_mut(kept);
            let b = &mut rest[0];
            for producer in &mut b.steps[..b.inputs] {
                if let Some(j) = (*producer as usize).checked_sub(leaves) {
                    *producer = ids[j];
                }
            }
            // A terminal scalar product has no summed axis. A leaf may
            // include conditioned bits and axes in a different order.
            if b.inputs == 1 && b.states > 1 {
                let id = b.steps[0];
                if let Some(j) = (id as usize).checked_sub(leaves) {
                    let prev = &mut before[j];
                    if prev.fold == 0 {
                        // The low bit of b selects the axis being summed.
                        // Its first carry is the stride on the producer.
                        debug_assert!(b.steps[1].is_power_of_two());
                        debug_assert_eq!(b.states, prev.states / 2);
                        prev.fold = b.steps[1];
                        self.entries -= b.states;
                        self.visits -= b.states;
                        ids.push(id);
                        continue;
                    }
                }
            }
            ids.push((leaves + kept) as u32);
            kept += 1;
        }
        self.buckets.truncate(kept);
    }

    // During compilation the first row of each index map holds producer IDs.
    // Lay out tables in consumer order. Each producer occurs exactly once.
    // For inputs [base,end), output >= end, since its consumer is later.
    // Reverse processes groups from high to low addresses. Adjoints have
    // the same layout displaced by shift. If shift >= end-base, all writes
    // start past end, so the inputs of this and all earlier groups survive.
    // Incoming adjoints lie above the outgoing group and remain untouched.
    // For a one-input sum the reverse rule reads only the incoming adjoint,
    // so the input values can be overwritten immediately.
    fn layout(&mut self) {
        self.fuse_sums();
        let mut pos = 0;
        for j in 0..self.buckets.len() {
            let (before, rest) = self.buckets.split_at_mut(j);
            let b = &mut rest[0];
            let start = pos;
            for step in &mut b.steps[..b.inputs] {
                let id = *step as usize;
                *step = (pos - start) as u32;
                if id < self.leaves.len() {
                    let l = &mut self.leaves[id];
                    l.offset = pos;
                    pos += l.len;
                } else {
                    let out = &mut before[id - self.leaves.len()];
                    out.output = pos - out.base as usize;
                    pos += if out.fold == 0 {
                        (out.states / 2).max(1)
                    } else {
                        out.states / 4
                    };
                }
            }
            b.base = start as u32;
            b.len = (pos - start) as u32;
            if b.inputs > 1 {
                self.shift = self.shift.max(pos - start);
            }
        }
        let root = self.buckets.last_mut().unwrap();
        root.output = pos - root.base as usize;
        debug_assert_eq!(pos + 1, self.entries);
    }

    fn storage(&self) -> usize {
        self.entries + self.shift
    }

    /// Largest number of binary variables visited together, including the eliminated bit.
    pub fn max_scope(&self) -> usize {
        self.max_scope
    }
    /// Number of assignments evaluated sequentially using the same arena.
    pub fn assignments(&self) -> usize {
        1 << self.slices
    }

    /// Bucket input visits in one traversal, summed over explicit assignments.
    /// A gradient evaluation performs a forward and a reverse traversal.
    pub fn input_visits(&self) -> usize {
        self.visits << self.slices
    }

    /// Bytes in the shared arena for values and adjoints, excluding metadata and scratch.
    pub fn arena_bytes(&self) -> usize {
        self.storage() * std::mem::size_of::<C>()
    }

    /// Return the Z-string expectation and all angle derivatives.
    pub fn evaluate(&self, params: &[f64]) -> Result<(f64, Vec<f64>)> {
        let mut grad = vec![0.; self.params];
        let value = self.evaluate_into(params, &mut ParityWorkspace::default(), &mut grad)?;
        Ok((value, grad))
    }

    /// Evaluate with reusable storage and write the full gradient into grad.
    /// Its length must equal the parameter count. The active buffers are reset
    /// on each call. The gradient is unspecified on error and the workspace
    /// remains usable. After for_plans, calls for those plans allocate nothing.
    pub fn evaluate_into(
        &self,
        params: &[f64],
        workspace: &mut ParityWorkspace,
        grad: &mut [f64],
    ) -> Result<f64> {
        if params.len() != self.params || params.iter().any(|v| !v.is_finite()) {
            return Err("invalid parameters");
        }
        if grad.len() != self.params {
            return Err("invalid gradient length");
        }
        let reused = workspace.arena.len().min(self.entries);
        workspace.grow(self.storage(), self.max_inputs);
        let a = &mut workspace.arena[..self.storage()];
        let indices = &mut workspace.indices[..self.max_inputs];
        let prefix = &mut workspace.prefix[..self.max_inputs];
        self.contract(params, grad, a, indices, prefix, reused)
    }

    fn contract(
        &self,
        params: &[f64],
        grad: &mut [f64],
        a: &mut [C],
        indices: &mut [u32],
        prefix: &mut [C],
        reused: usize,
    ) -> Result<f64> {
        grad.fill(0.);
        let mut value = C::ZERO;
        for slice in 0..1 << self.slices {
            // New entries have been zeroed by grow. Clear only the previously
            // populated prefix on the first pass and the active range thereafter.
            let used = if slice == 0 { reused } else { self.entries };
            a[..used].fill(C::ZERO);
            for l in &self.leaves {
                let (v, _, _) = l.source.values(params)?;
                for x in 0..l.len {
                    a[l.offset + x] = v[(x ^ (slice & l.slice_mask)).count_ones() as usize & 1];
                }
            }
            for b in &self.buckets {
                b.apply::<false>(&mut a[b.base as usize..], &mut [], indices, prefix);
            }
            // Differentiate the complex polynomial before taking its real part.
            // Prefix/suffix products avoid division, including at zero angles.
            let mult = if self.doubled { 2. } else { 1. };
            value += a[self.entries - 1] * mult;
            a[self.storage() - 1] = C::from(mult);
            for b in self.buckets.iter().rev() {
                let (v, adj) = a[b.base as usize..].split_at_mut(self.shift);
                adj[..b.len as usize].fill(C::ZERO);
                b.apply::<true>(v, adj, indices, prefix);
            }
            let adj = &a[self.shift..];
            for l in &self.leaves {
                let (_, d, slot) = l.source.values(params)?;
                if let Some(i) = slot {
                    for x in 0..l.len {
                        grad[i] += (adj[l.offset + x]
                            * d[(x ^ (slice & l.slice_mask)).count_ones() as usize & 1])
                            .re;
                    }
                }
            }
        }
        if !value.re.is_finite() || !value.im.is_finite() || grad.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite contraction");
        }
        Ok(value.re)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn explicit_assignments_and_complement_symmetry_preserve_all_outputs() {
        for odd_phase in [false, true] {
            for odd_measurement in [false, true] {
                let mut g = vec![];
                for i in 0..4 {
                    g.push(Gate::Phase {
                        wires: if odd_phase { vec![3, 1, 0] } else { vec![3, 0] },
                        slot: 0,
                        scale: 0.72,
                    });
                    g.push(Gate::Phase {
                        wires: vec![i, (i + 1) % 4],
                        slot: 1,
                        scale: -0.23,
                    });
                    for wire in 0..4 {
                        g.push(Gate::Mix {
                            wire,
                            slot: 2,
                            scale: 1.25,
                        });
                    }
                }
                let m = if odd_measurement { vec![0] } else { vec![3, 0] };
                let plain = ParityPlan::new(4, 3, &g, &m).unwrap();
                assert_eq!(plain.assignments(), 1);
                assert!(!plain.doubled);
                for k in 1..=2 {
                    let sliced = ParityPlan::build(4, 3, &g, &m, k, MAX_VISITS).unwrap();
                    assert_eq!(sliced.assignments(), 1 << k);
                    assert_eq!(sliced.doubled, !odd_phase && !odd_measurement);
                    for params in [[0.; 3], [-0.2, 0.4, 0.11], [0., -1., 0.33]] {
                        let (v, d) = plain.evaluate(&params).unwrap();
                        let (x, y) = sliced.evaluate(&params).unwrap();
                        assert!((x - v).abs() < 1e-13);
                        for (a, b) in d.into_iter().zip(y) {
                            assert!((a - b).abs() < 1e-13);
                        }
                    }
                }
            }
        }
    }
}
