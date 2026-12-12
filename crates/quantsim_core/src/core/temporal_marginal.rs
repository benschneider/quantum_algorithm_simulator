//! Exact one-wire probabilities across a temporal cut of a product-input circuit.
//! Each prefix component prepares a pure state. Tracing away its wires outside
//! the suffix gives a small mixture. The suffix evolves one product of mixture
//! columns at a time; summing the resulting Born weights performs the trace.
use super::{circuit::Circuit, paired_site::strip_replay, types::Operation};
use nalgebra::DMatrix;
use num_complex::Complex64 as C;

mod factored;

type Matrix = DMatrix<C>;
const MAX_COLUMNS: usize = 4096;
const MAX_OPERATIONS: usize = 32_768;

#[derive(Clone, Copy)]
struct Event<'a> {
    op: &'a Operation,
    wires: u64,
}

fn bits(mask: u64) -> impl Iterator<Item = usize> {
    let mut remaining = mask;
    std::iter::from_fn(move || {
        if remaining == 0 {
            return None;
        }
        let bit = remaining.trailing_zeros() as usize;
        remaining &= remaining - 1;
        Some(bit)
    })
}

fn local_bit(mask: u64, wire: usize) -> usize {
    (mask & ((1u64 << wire) - 1)).count_ones() as usize
}

fn pack(index: usize, mask: u64) -> usize {
    bits(mask)
        .enumerate()
        .fold(0, |n, (j, bit)| n | ((index >> bit & 1) << j))
}

struct LocalGate {
    high: usize,
    low: Option<usize>,
    matrix: Matrix,
}

impl LocalGate {
    fn compile(circuit: &Circuit, event: Event<'_>, wires: u64) -> Option<Self> {
        // The registry puts the lower-numbered physical wire first (MSB).
        let mut operands = bits(event.wires).map(|q| local_bit(wires, q));
        Some(Self {
            high: operands.next()?,
            low: operands.next(),
            matrix: strip_replay::matrix(circuit, event.op)?,
        })
    }

    fn apply(&self, state: &mut Matrix, width: usize) {
        strip_replay::local(state, width, self.high, self.low, &self.matrix);
    }
}

struct Part {
    wires: Vec<usize>,
    retained: u64,         // in this component's numbering
    suffix_positions: u64, // in suffix numbering
    gates: Vec<LocalGate>,
}

impl Part {
    fn mixture(&self, circuit: &Circuit) -> Matrix {
        let mut ket = strip_replay::initial_site(circuit, &self.wires);
        for gate in &self.gates {
            gate.apply(&mut ket, self.wires.len());
        }
        let rows = 1usize << self.retained.count_ones();
        let env = ket.len() / rows;
        let discarded = ((1u64 << self.wires.len()) - 1) ^ self.retained;
        let mut a = Matrix::zeros(rows, env);
        for (x, &value) in ket.iter().enumerate() {
            a[(pack(x, self.retained), pack(x, discarded))] = value;
        }
        // The reduced state is AA†. If A has many environment columns,
        // A† = QR gives AA† = R†R. Retain every column, including zero ones.
        if env > rows {
            a.adjoint().qr().r().adjoint()
        } else {
            a
        }
    }
}

struct Candidate {
    step: usize,
    boundary: u64,
    parts: Vec<u64>,
    work: u64,
    bytes: u64,
}

// Two occupations can be read from the four joint bins in one ket traversal.
fn readout_passes(outputs: usize) -> usize {
    if outputs == 2 {
        1
    } else {
        outputs
    }
}

fn price(
    step: usize,
    boundary: u64,
    components: &[u64; 64],
    prefix_counts: &[u64; 64],
    suffix_gates: usize,
    total_gates: usize,
    output_count: usize,
) -> Option<Candidate> {
    let mut parts = Vec::new();
    let mut pending = boundary;
    let width = boundary.count_ones();
    let columns = 1u64.checked_shl(width)?;
    let mut branches = 1u64;
    let mut payload = 0u64;
    let mut largest = 0u64;
    let mut work = 0u64;
    while pending != 0 {
        let q = pending.trailing_zeros() as usize;
        let group = components[q];
        let keep = (group & boundary).count_ones();
        let env = group.count_ones() - keep;
        let entries = 1u64.checked_shl(keep + env)?;
        let rank = 1u64.checked_shl(keep.min(env))?;
        branches = branches.checked_mul(rank)?;
        payload = payload.checked_add(rank.checked_shl(keep)?)?;
        largest = largest.max(entries);
        let qr = if env > keep { 1u64 << keep } else { 0 };
        work = work.checked_add(entries.checked_mul(prefix_counts[q] + qr + 2)?)?;
        pending &= !group;
        parts.push(group);
    }
    work = work.checked_add(
        columns
            .checked_mul(branches)?
            .checked_mul((suffix_gates + parts.len() + readout_passes(output_count)) as u64)?,
    )?;
    // Includes retained mixture factors, one suffix ket, and capacity for ket,
    // matricization, adjoint and QR storage while forming the largest mixture.
    let entries = payload.checked_add(columns.max(largest.checked_mul(6)?))?;
    let bytes = entries
        .checked_mul(16)?
        .checked_add(4096 + 384 * total_gates as u64)?;
    Some(Candidate {
        step,
        boundary,
        parts,
        work,
        bytes,
    })
}

/// A validated cut with bounded numerical storage. A declined search allocates
/// no statevector. Work is estimated amplitude visits, including QR, gate passes
/// and constructing each branch. Structural search and the input are separate
/// from the numerical workspace estimate. Up to 64 wires in the target
/// cone are represented, independently of the register width.
pub struct TemporalMarginalPlan<'a> {
    circuit: &'a Circuit,
    parts: Vec<Part>,
    suffix: Vec<LocalGate>,
    width: usize,
    outputs: Vec<usize>,
    step: usize,
    bytes: u64,
    work: u64,
}

/// Validated product-input prefix shared by searches for different output sets.
pub struct TemporalMarginalSearch<'a> {
    circuit: &'a Circuit,
    depth: usize,
    validation_work: u64,
    validation_bytes: u64,
}

/// Structural description of a cut. Gate matrices are allocated only when compiled.
pub struct TemporalMarginalCut<'a> {
    circuit: &'a Circuit,
    best: Candidate,
    events: Vec<Vec<Event<'a>>>,
    labels: Vec<usize>,
    targets: Vec<usize>,
}

/// Exact one-wire probabilities computed by contracting one slice at a time.
#[derive(Debug)]
pub struct SlicedMarginalReadout {
    /// P(1) in the requested wire order.
    pub probabilities: Vec<f64>,
    /// Peak estimated group workspace, excluding the already loaded circuit.
    /// The factored route includes its order search, cache and live operands.
    pub workspace_bytes: u64,
    /// Estimated work charged for building, searching and executing the plan.
    pub work: u64,
    /// Number of cut assignments evaluated for this contraction.
    pub slices: usize,
}

impl<'a> TemporalMarginalSearch<'a> {
    pub fn new(circuit: &'a Circuit, depth: usize) -> Option<Self> {
        let depth = depth.min(circuit.steps.len());
        if depth > MAX_COLUMNS {
            return None;
        }
        let mut operations = 0usize;
        let mut bitmap_words = 0;
        let mut spill_operations = 0;
        let words = circuit.num_qubits.div_ceil(64);
        for col in &circuit.steps[..depth] {
            operations = operations.checked_add(col.len())?;
            if operations > MAX_OPERATIONS || col.iter().any(|op| op.qubits.len() > 2) {
                return None;
            }
            // Compact validation uses a bitmap, and a spill set only when
            // the register is wider than this column's bitmap. Both retain
            // their largest allocations across columns of different widths.
            bitmap_words = bitmap_words.max(words.min(col.len()));
            if words > col.len() {
                spill_operations = spill_operations.max(col.len());
            }
        }
        let validation_bytes =
            256 + bitmap_words.next_power_of_two() as u64 * 8 + 64 * spill_operations as u64;
        circuit.validate_compact_input("Temporal marginal").ok()?;
        circuit
            .visit_compact_operations(depth, "Temporal marginal", |op| {
                let meta = circuit.registry.get_meta(&op.id).ok_or("unknown gate")?;
                if op.qubits.len() != meta.arity.as_usize()
                    || !(1..=2).contains(&op.qubits.len())
                    || op.params.len() != meta.parameter_labels().len()
                    || op.id == super::types::Gate::Custom
                {
                    return Err("expected a built-in one- or two-wire unitary".into());
                }
                Ok(())
            })
            .ok()?;
        // Include scanning, checking gate metadata/parameters and up to two
        // operands per operation when reporting the cost of a sliced query.
        let extras = circuit
            .initial_preps
            .len()
            .saturating_sub(circuit.num_qubits);
        let validation_work = 1 + 8 * depth as u64 + 49 * operations as u64 + extras as u64;
        Some(Self {
            circuit,
            depth,
            validation_work,
            validation_bytes,
        })
    }

    /// Contract one or two computational-basis marginals by folding their
    /// backward cone against its conjugate. The outputs retain caller order.
    pub fn folded(
        &self,
        wires: &[usize],
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<super::compact::FoldedMarginalPlan> {
        super::compact::FoldedMarginalPlan::compile(
            self.circuit,
            self.depth,
            wires,
            workspace_limit,
            work_limit,
        )
    }

    /// Resolve one or two marginal probabilities by slicing their shared
    /// backward cone. A declined folded contraction can retry a compatible
    /// pair in the charge basis using the group's remaining work.
    pub fn sliced_readout(
        &self,
        wires: &[usize],
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<SlicedMarginalReadout> {
        let search_work = work_limit.checked_sub(self.validation_work)?;
        if self.validation_bytes > workspace_limit {
            return None;
        }
        let mut spent = 0;
        let mut peak = 0;
        if let Some(mut readout) = super::compact::FoldedMarginalPlan::attempt_sliced(
            self.circuit,
            self.depth,
            wires,
            workspace_limit,
            search_work,
            &mut spent,
            &mut peak,
        ) {
            readout.work += self.validation_work;
            readout.workspace_bytes = readout.workspace_bytes.max(self.validation_bytes);
            return Some(readout);
        }
        if wires.len() != 2 || spent >= search_work {
            return None;
        }
        factored::read(
            self.circuit,
            self.depth,
            wires,
            workspace_limit,
            work_limit,
            spent + self.validation_work,
            peak.max(self.validation_bytes),
        )
    }

    /// Select a cut for the union of the requested cones. Every output is read
    /// from the same branch evolutions and in the order supplied by the caller.
    pub fn plan(
        &self,
        wires: &[usize],
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<TemporalMarginalPlan<'a>> {
        self.select(wires, workspace_limit, work_limit)?.compile()
    }

    /// Price a candidate without building the numerical plan.
    pub fn select(
        &self,
        wires: &[usize],
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<TemporalMarginalCut<'a>> {
        let Self { circuit, depth, .. } = *self;
        if wires.is_empty() || wires.len() > 64 || wires.iter().any(|&q| q >= circuit.num_qubits) {
            return None;
        }
        // Gather actual labels before assigning bit positions, so a small cone on
        // widely spaced wires costs the same as its contiguous relabeling.
        let mut active: std::collections::BTreeSet<_> = wires.iter().copied().collect();
        let mut kept = vec![Vec::new(); depth];
        for t in (0..depth).rev() {
            for op in &circuit.steps[t] {
                // Gates within a validated column have disjoint operands.
                if op.qubits.iter().any(|&q| active.contains(&(q as usize))) {
                    active.extend(op.qubits.iter().map(|&q| q as usize));
                    if active.len() > 64 {
                        return None;
                    }
                    kept[t].push(op);
                }
            }
        }
        let labels: Vec<_> = active.into_iter().collect();
        let targets: Vec<_> = wires
            .iter()
            .map(|q| labels.binary_search(q).unwrap())
            .collect();
        let mut boundary = vec![0; depth + 1];
        boundary[depth] = targets.iter().fold(0, |mask, q| mask | (1u64 << q));
        let mut events = vec![Vec::new(); depth];
        for t in (0..depth).rev() {
            let mut incoming = boundary[t + 1];
            for &op in &kept[t] {
                let mut wires = 0u64;
                for &q in &op.qubits {
                    wires |= 1 << labels.binary_search(&(q as usize)).ok()?;
                }
                incoming |= wires;
                events[t].push(Event { op, wires });
            }
            boundary[t] = incoming;
        }
        let total: usize = events.iter().map(Vec::len).sum();
        let mut components = std::array::from_fn(|q| 1u64 << q);
        let mut counts = [0u64; 64];
        let mut left = total;
        let mut best: Option<Candidate> = None;
        for (t, layer) in events.iter().enumerate() {
            left -= layer.len();
            for event in layer {
                let mut members = 0u64;
                let mut count = 1;
                for q in bits(event.wires) {
                    if members & (1 << q) == 0 {
                        members |= components[q];
                        count += counts[q];
                    }
                }
                for q in bits(members) {
                    components[q] = members;
                    counts[q] = count;
                }
            }
            if left == 0 || boundary[t + 1] == boundary[0] || layer.is_empty() {
                continue;
            }
            if let Some(candidate) = price(
                t + 1,
                boundary[t + 1],
                &components,
                &counts,
                left,
                total,
                targets.len(),
            ) {
                if candidate.bytes <= workspace_limit
                    && candidate.work <= work_limit
                    && best
                        .as_ref()
                        .is_none_or(|b| (candidate.work, candidate.bytes) < (b.work, b.bytes))
                {
                    best = Some(candidate);
                }
            }
        }
        let best = best?;
        // The allocator also needs to address the admitted numerical workspace on WASM.
        usize::try_from(best.bytes).ok()?;
        Some(TemporalMarginalCut {
            circuit,
            best,
            events,
            labels,
            targets,
        })
    }
}

impl<'a> TemporalMarginalCut<'a> {
    pub fn work(&self) -> u64 {
        self.best.work
    }

    pub fn compile(self) -> Option<TemporalMarginalPlan<'a>> {
        let Self {
            circuit,
            best,
            events,
            labels,
            targets,
        } = self;
        let compile = |layers: &[Vec<Event>], mask| {
            layers
                .iter()
                .flatten()
                .filter(|e| e.wires & mask != 0)
                .map(|&e| LocalGate::compile(circuit, e, mask))
                .collect::<Option<Vec<_>>>()
        };
        let mut parts = Vec::new();
        for mask in best.parts {
            let wires: Vec<_> = bits(mask).map(|q| labels[q]).collect();
            let mut retained = 0;
            let mut suffix_positions = 0;
            for q in bits(mask & best.boundary) {
                retained |= 1 << local_bit(mask, q);
                suffix_positions |= 1 << local_bit(best.boundary, q);
            }
            parts.push(Part {
                wires,
                retained,
                suffix_positions,
                gates: compile(&events[..best.step], mask)?,
            });
        }
        Some(TemporalMarginalPlan {
            circuit,
            parts,
            suffix: compile(&events[best.step..], best.boundary)?,
            width: best.boundary.count_ones() as usize,
            outputs: targets
                .into_iter()
                .map(|q| local_bit(best.boundary, q))
                .collect(),
            step: best.step,
            bytes: best.bytes,
            work: best.work,
        })
    }
}

impl<'a> TemporalMarginalPlan<'a> {
    pub fn new(
        circuit: &'a Circuit,
        depth: usize,
        wire: usize,
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<Self> {
        TemporalMarginalSearch::new(circuit, depth)?.plan(&[wire], workspace_limit, work_limit)
    }

    pub fn workspace_bytes(&self) -> u64 {
        self.bytes
    }
    pub fn work(&self) -> u64 {
        self.work
    }
    pub fn cut_step(&self) -> usize {
        self.step
    }

    /// Probability on the first requested wire.
    pub fn probability_one(&self) -> f64 {
        self.probabilities_one()[0]
    }

    pub fn probabilities_one(&self) -> Vec<f64> {
        let mixtures: Vec<_> = self.parts.iter().map(|p| p.mixture(self.circuit)).collect();
        let branches = mixtures.iter().map(Matrix::ncols).product();
        let mut ket = Matrix::zeros(1 << self.width, 1);
        let mut sums = vec![0.; self.outputs.len()];
        for branch in 0..branches {
            ket.fill(C::ONE);
            let mut column = branch;
            for (part, mix) in self.parts.iter().zip(&mixtures) {
                let c = column % mix.ncols();
                column /= mix.ncols();
                for (x, z) in ket.iter_mut().enumerate() {
                    *z *= mix[(pack(x, part.suffix_positions), c)];
                }
            }
            for gate in &self.suffix {
                gate.apply(&mut ket, self.width);
            }
            if let &[a, b] = self.outputs.as_slice() {
                let mut bins = [0.; 4];
                for (i, z) in ket.iter().enumerate() {
                    let bin = ((i >> a) & 1) | (((i >> b) & 1) << 1);
                    bins[bin] += z.norm_sqr();
                }
                sums[0] += bins[1] + bins[3];
                sums[1] += bins[2] + bins[3];
                continue;
            }
            for (sum, &output) in sums.iter_mut().zip(&self.outputs) {
                *sum += ket
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| i & (1 << output) != 0)
                    .map(|(_, z)| z.norm_sqr())
                    .sum::<f64>();
            }
        }
        sums
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Gate, QubitPrep};

    #[test]
    fn sliced_marginals_match_dense_in_caller_order_and_respect_both_limits() {
        let circuit = fixture([4, 8, 1, 2, 0, 6, 3, 7, 5]);
        let depth = circuit.steps.len();
        let search = TemporalMarginalSearch::new(&circuit, depth).unwrap();
        let dense = circuit.run(&Default::default()).final_probabilities;
        for wires in [&[2, 6][..], &[6, 2], &[5]] {
            let readout = search
                .sliced_readout(wires, 1 << 20, 1_000_000_000)
                .unwrap();
            assert_eq!(readout.probabilities.len(), wires.len());
            assert!(readout.workspace_bytes <= 1 << 20 && readout.work <= 1_000_000_000);
            assert!(readout.slices >= 1);
            for (&q, p) in wires.iter().zip(readout.probabilities) {
                let expected: f64 = dense
                    .iter()
                    .enumerate()
                    .filter(|(word, _)| word & (1 << q) != 0)
                    .map(|(_, value)| f64::from(*value))
                    .sum();
                assert!((p - expected).abs() < 1e-6, "q{q}: {p} vs {expected}");
            }
            assert!(search.sliced_readout(wires, 1024, 1_000_000_000).is_none());
            assert!(search.sliced_readout(wires, 1 << 20, 100).is_none());
        }
        assert!(search
            .sliced_readout(&[2, 2], 1 << 20, 1_000_000_000)
            .is_none());
        assert!(search
            .sliced_readout(&[9], 1 << 20, 1_000_000_000)
            .is_none());
        let initial = TemporalMarginalSearch::new(&circuit, 0).unwrap();
        assert_eq!(
            initial
                .sliced_readout(&[3], 16 << 10, 1 << 20)
                .unwrap()
                .probabilities,
            [1.]
        );
    }

    #[test]
    fn shared_step_35_marginals_fit_the_editor_limits() {
        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let search = TemporalMarginalSearch::new(&circuit, 35).unwrap();
        let workspace = 1 << 20;
        let work = 1_000_000_000;
        let result = search.sliced_readout(&[16, 25], workspace, work).unwrap();
        assert!(result.workspace_bytes <= workspace && result.work <= work);

        // Independent complex128 Cirq contractions use the published gate angles.
        let reference = [0.500540602696982, 0.5003781971183628];
        assert_eq!(result.probabilities.len(), reference.len());
        for (actual, expected) in result.probabilities.iter().zip(reference) {
            assert!((actual - expected).abs() < 2e-9, "{actual} vs {expected}");
        }
    }

    fn fixture(w: [u32; 9]) -> Circuit {
        let mut c = Circuit::new(9);
        c.initial_preps[w[0] as usize] = Some(QubitPrep::Plus);
        c.initial_preps[w[6] as usize] = Some(QubitPrep::One);
        c.initial_preps[w[7] as usize] = Some(QubitPrep::Minus);
        c.steps.push(
            (0..9)
                .map(|i| Operation::new(Gate::Ry, vec![w[i]], vec![0.21 + 0.11 * i as f32]))
                .collect(),
        );
        for (a, b) in [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (7, 8)] {
            c.steps.push(vec![Operation::new(
                Gate::FSim,
                vec![w[b], w[a]],
                vec![0.7, -0.21],
            )]);
        }
        for (gate, from, to) in [
            (Gate::CY, 7, 5),
            (Gate::CX, 2, 7),
            (Gate::CY, 5, 3),
            (Gate::CX, 3, 2),
        ] {
            c.steps
                .push(vec![Operation::new(gate, vec![w[from], w[to]], vec![])]);
        }
        c.steps
            .push(vec![Operation::new(Gate::H, vec![w[2]], vec![])]);
        c
    }

    #[test]
    fn cut_mixtures_match_dense_probabilities_after_gate_edits_and_relabeling() {
        for w in [[0, 1, 2, 3, 4, 5, 6, 7, 8], [6, 3, 0, 5, 8, 2, 7, 1, 4]] {
            let mut c = fixture(w);
            for edit in [false, true] {
                if edit {
                    c.steps[5][0] = Operation::new(Gate::CZPow, vec![w[5], w[6]], vec![0.375]);
                }
                let d = c.steps.len();
                let plan =
                    TemporalMarginalPlan::new(&c, d, w[2] as usize, 1 << 20, 10_000_000).unwrap();
                let probabilities = c.run_prefix(d, &Default::default()).final_probabilities;
                let expected: f64 = probabilities
                    .iter()
                    .enumerate()
                    .filter(|(x, _)| x & (1 << w[2]) != 0)
                    .map(|(_, p)| f64::from(*p))
                    .sum();
                let actual = plan.probability_one();
                assert!(
                    (expected - actual).abs() < 5e-7,
                    "edit {edit}, got {actual} vs {expected}"
                );
                let capped = TemporalMarginalPlan::new(
                    &c,
                    d,
                    w[2] as usize,
                    plan.workspace_bytes(),
                    plan.work(),
                )
                .unwrap();
                assert_eq!(capped.probability_one(), actual);
                assert!(TemporalMarginalPlan::new(&c, d, w[2] as usize, 0, plan.work()).is_none());
                assert!(
                    TemporalMarginalPlan::new(&c, d, w[2] as usize, plan.workspace_bytes(), 0)
                        .is_none()
                );
            }
        }
    }

    #[test]
    fn shared_branch_evolution_preserves_requested_wire_order_and_bounds() {
        let c = fixture([6, 3, 0, 5, 8, 2, 7, 1, 4]);
        let search = TemporalMarginalSearch::new(&c, c.steps.len()).unwrap();
        let outputs = [5, 0];
        let plan = search.plan(&outputs, 1 << 20, 10_000_000).unwrap();
        let dense = c.run(&Default::default()).final_probabilities;
        for (q, p) in outputs.into_iter().zip(plan.probabilities_one()) {
            let expected: f64 = dense
                .iter()
                .enumerate()
                .filter(|(i, _)| i & (1 << q) != 0)
                .map(|(_, p)| f64::from(*p))
                .sum();
            assert!((p - expected).abs() < 5e-7);
        }
        assert!(search
            .plan(&outputs, plan.workspace_bytes(), plan.work())
            .is_some());
        assert!(search.plan(&outputs, 0, plan.work()).is_none());
        assert!(search.plan(&outputs, plan.workspace_bytes(), 0).is_none());
        assert!(search.plan(&[], u64::MAX, u64::MAX).is_none());
        assert!(search.plan(&[c.num_qubits], u64::MAX, u64::MAX).is_none());
    }

    #[test]
    fn both_mixture_factorizations_preserve_complex_reduced_state_including_zeros() {
        let mut c = fixture([0, 1, 2, 3, 4, 5, 6, 7, 8]);
        // Include both arbitrary phases on an entangled state and a rank-one state.
        for product in [false, true] {
            if product {
                c.steps.truncate(1);
            }
            let c = &c;
            let all = (1u64 << c.num_qubits) - 1;
            let gates = || {
                c.steps
                    .iter()
                    .flatten()
                    .map(|op| {
                        let wires = op.qubits.iter().fold(0, |m, &q| m | 1u64 << q);
                        LocalGate::compile(c, Event { op, wires }, all).unwrap()
                    })
                    .collect::<Vec<_>>()
            };
            let mut ket = strip_replay::initial_site(c, &(0..c.num_qubits).collect::<Vec<_>>());
            for g in gates() {
                g.apply(&mut ket, c.num_qubits);
            }
            for retained in [0b000100101u64, 0b111110101] {
                let part = Part {
                    wires: (0..c.num_qubits).collect(),
                    retained,
                    suffix_positions: retained,
                    gates: gates(),
                };
                let mix = part.mixture(c);
                let rows = 1usize << retained.count_ones();
                let env = ket.len() / rows;
                assert_eq!(mix.shape(), (rows, env.min(rows)));
                let mut unpacked = Matrix::zeros(rows, env);
                for (x, &z) in ket.iter().enumerate() {
                    unpacked[(pack(x, retained), pack(x, all ^ retained))] = z;
                }
                let expected = &unpacked * unpacked.adjoint();
                assert!((&mix * mix.adjoint() - expected).norm() < 1e-12);
            }
        }
    }

    #[test]
    fn spectator_register_width_does_not_change_the_cut_or_wire_readout() {
        let mut c = fixture([0, 1, 2, 3, 4, 5, 6, 7, 8]);
        let d = c.steps.len();
        let plan = TemporalMarginalPlan::new(&c, d, 2, 1 << 20, 10_000_000).unwrap();
        let expected = (plan.probability_one(), plan.workspace_bytes(), plan.work());
        c.resize_wires(1001).unwrap();
        c.initial_preps.rotate_right(990);
        for op in c.steps.iter_mut().flatten() {
            for q in &mut op.qubits {
                *q += 990;
            }
        }
        let plan = TemporalMarginalPlan::new(&c, d, 992, 1 << 20, 10_000_000).unwrap();
        assert_eq!(
            (plan.probability_one(), plan.workspace_bytes(), plan.work()),
            expected
        );
    }

    #[test]
    fn validates_the_whole_prefix_before_discarding_an_unrelated_gate() {
        let mut c = fixture([0, 1, 2, 3, 4, 5, 6, 7, 8]);
        c.steps.push(vec![
            Operation::new(Gate::X, vec![1], vec![]),
            Operation::new(Gate::Z, vec![1], vec![]),
        ]);
        assert!(TemporalMarginalPlan::new(&c, c.steps.len(), 2, 1 << 20, 10_000_000).is_none());
        assert!(TemporalMarginalPlan::new(&c, c.steps.len() - 1, 2, 1 << 20, 10_000_000).is_some());
    }
}
