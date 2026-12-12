//! Amplitude-only planning. A terminal basis permutation moves an output
//! address to exactly one input address, without changing its complex phase.
use super::phase_echo::PhaseEchoPlan;
use super::{
    blocks, cut_rank, cut_tree, fourier_window, predicate, Circuit, CliffordDiagonalState,
    CompactMethod, CompactPlan, CompactState, Gate, ValidationError,
};
use crate::{BasisIndex, ScaledAmplitude};
use num_complex::{Complex32, Complex64};
use std::{borrow::Cow, collections::HashSet};

enum InverseGate {
    X(u32),
    Swap(u32, u32),
    Cx(u32, u32),
}

/// Inverse map from requested output addresses to addresses at the solver boundary.
pub struct TerminalBasisRemap {
    wires: usize,
    depth: usize,
    inverse: Vec<InverseGate>,
}

impl TerminalBasisRemap {
    /// Number of original timesteps to evolve before looking up the source address.
    pub fn source_depth(&self) -> usize {
        self.depth
    }

    /// The input to the terminal permutation for this output, or `None` outside the register.
    pub fn source_index(&self, output: &BasisIndex) -> Option<BasisIndex> {
        self.map_address(output).map(Cow::into_owned)
    }

    fn map_address<'a>(&self, output: &'a BasisIndex) -> Option<Cow<'a, BasisIndex>> {
        if output.bits() > self.wires as u64 {
            return None;
        }
        if self.inverse.is_empty() {
            return Some(Cow::Borrowed(output));
        }
        let mut address = output.clone();
        for gate in &self.inverse {
            match *gate {
                InverseGate::X(q) => address.set_bit(q.into(), !address.bit(q.into())),
                InverseGate::Cx(c, t) if address.bit(c.into()) => {
                    address.set_bit(t.into(), !address.bit(t.into()))
                }
                InverseGate::Swap(a, b) => {
                    let (x, y) = (address.bit(a.into()), address.bit(b.into()));
                    if x != y {
                        address.set_bit(a.into(), y);
                        address.set_bit(b.into(), x);
                    }
                }
                InverseGate::Cx(_, _) => {}
            }
        }
        Some(Cow::Owned(address))
    }
}

use crate::core::stabilizer::NearClifford;

enum AmplitudeSource {
    NearClifford(NearClifford),
    PhaseEcho(PhaseEchoPlan),
    FixedCharge(blocks::charge::ChargeState),
    Clifford(CliffordDiagonalState),
    Product(crate::product_state::ProductState),
    Paired(crate::core::paired_site::PairedSiteState),
    Grouped(crate::grouped::GroupedState),
    Dense(Vec<Complex32>),
}

/// Reusable physical-amplitude view of the selected circuit prefix.
pub struct AmplitudeReadout {
    remap: TerminalBasisRemap,
    source: AmplitudeSource,
}

/// Route that produced a batch of indexed amplitudes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmplitudeBatchMethod {
    /// One source address and forward phase per requested terminal output.
    TerminalMonomial,
    /// Bounded sum over paths after eliminating fixed input constraints.
    ConstrainedPaths,
    /// Independent path sums tabulated on local output parities.
    FactoredPaths,
    /// Local path sums conditioned on remaining internal bits.
    PartialPaths,
    /// Selected entries of diagonal factors with verified incompatibility with singleton splits.
    ProjectedPhase,
    Blocks,
    /// A quadratic graph phase evaluated by summing over parity patterns across wire cuts.
    CutRank,
    /// A graph phase contracted on a join/union tree with parity-resolved local sums.
    CutRankTree,
    /// An exact Walsh transform on the free variables of a projected graph phase.
    GraphPhaseWalsh,
    /// A local diagonal expanded in Pauli strings through verified inverse Clifford layers.
    CliffordPhaseEcho,
    /// Physical Clifford tableau with a bounded sum of Pauli insertions.
    NearClifford,
    /// Number-conserving evolution joined to independent suffix factors.
    FixedCharge,
    /// Signed paths through reversible gates between wire-local Hadamards.
    BooleanPaths,
    /// Indexed Fourier transfer using sparse inputs or a short periodic diagonal.
    FourierWindow,
    /// Two complete Fourier transforms with a compiled diagonal between them.
    FourierFft,
    Compact,
    Dense,
    Empty,
}

/// Physical amplitudes in the caller's query order, including duplicate addresses.
#[derive(Debug)]
pub struct AmplitudeBatch {
    method: AmplitudeBatchMethod,
    amplitudes: Vec<Complex64>,
}

impl AmplitudeBatch {
    pub(super) fn new(method: AmplitudeBatchMethod, amplitudes: Vec<Complex64>) -> Self {
        Self { method, amplitudes }
    }

    pub fn method(&self) -> AmplitudeBatchMethod {
        self.method
    }

    pub fn amplitudes(&self) -> &[Complex64] {
        &self.amplitudes
    }
}

impl AmplitudeReadout {
    /// Route backing this prepared amplitude view.
    pub fn method(&self) -> AmplitudeBatchMethod {
        match self.source {
            AmplitudeSource::NearClifford(_) => AmplitudeBatchMethod::NearClifford,
            AmplitudeSource::FixedCharge(_) => AmplitudeBatchMethod::FixedCharge,
            AmplitudeSource::PhaseEcho(_) => AmplitudeBatchMethod::CliffordPhaseEcho,
            AmplitudeSource::Dense(_) => AmplitudeBatchMethod::Dense,
            _ => AmplitudeBatchMethod::Compact,
        }
    }

    /// Number of original timesteps evolved by the solver.
    pub fn source_depth(&self) -> usize {
        self.remap.source_depth()
    }

    /// Physical amplitude of a basis address, including low addresses on wide registers.
    pub fn amplitude(&self, address: u128) -> Option<Complex64> {
        self.amplitude_wide(&address.into())
    }

    /// Physical amplitude of an arbitrary-width basis address.
    pub fn amplitude_wide(&self, address: &BasisIndex) -> Option<Complex64> {
        let source = self.remap.map_address(address)?;
        match &self.source {
            AmplitudeSource::NearClifford(s) => Some(s.scaled(&source).to_complex64()),
            AmplitudeSource::FixedCharge(s) => {
                Some(s.amplitude(u128::try_from(source.as_ref()).ok()?))
            }
            AmplitudeSource::PhaseEcho(s) => Some(s.amplitude(&source)),
            AmplitudeSource::Clifford(s) => s.amplitude_wide(&source),
            AmplitudeSource::Product(s) => s.amplitude_wide(&source),
            AmplitudeSource::Paired(s) => s.amplitude_wide(&source),
            AmplitudeSource::Grouped(s) => s.amplitude_wide(&source),
            AmplitudeSource::Dense(s) => s
                .get(usize::try_from(source.as_ref()).ok()?)
                .map(|&z| Complex64::new(z.re.into(), z.im.into())),
        }
    }

    /// Physical amplitudes in request order, sharing MPS prefixes or suffixes within the batch.
    /// Right-to-left contraction can round differently from individual lookups.
    pub fn amplitudes_wide(&self, addresses: &[BasisIndex]) -> Option<Vec<Complex64>> {
        self.batch_values(addresses).ok()
    }

    fn batch_values(&self, addresses: &[BasisIndex]) -> Result<Vec<Complex64>, usize> {
        if let AmplitudeSource::PhaseEcho(plan) = &self.source {
            if let Some(i) = addresses
                .iter()
                .position(|a| a.bits() > self.remap.wires as u64)
            {
                return Err(i);
            }
            if self.remap.inverse.is_empty() {
                return Ok(plan.amplitudes(addresses));
            }
            let mut values = Vec::with_capacity(addresses.len());
            for window in addresses.chunks(crate::core::paired_site::PairedSiteState::BATCH_WINDOW)
            {
                let mapped: Vec<_> = window
                    .iter()
                    .map(|a| self.remap.source_index(a).expect("validated address"))
                    .collect();
                values.extend(plan.amplitudes(&mapped));
            }
            return Ok(values);
        }
        if let AmplitudeSource::Paired(state) = &self.source {
            if addresses.len() > 1 && state.has_general_basis_readout() {
                // Bound the number of remapped indices and branch rows live at once.
                const WINDOW: usize = crate::core::paired_site::PairedSiteState::BATCH_WINDOW;
                let suffix = state
                    .prefers_suffix(addresses.len(), |i| self.remap.map_address(&addresses[i]));
                let mut values = vec![Complex64::ZERO; addresses.len()];
                for (window, (source, output)) in addresses
                    .chunks(WINDOW)
                    .zip(values.chunks_mut(WINDOW))
                    .enumerate()
                {
                    if self.remap.inverse.is_empty() {
                        if let Some(i) = source
                            .iter()
                            .position(|a| a.bits() > self.remap.wires as u64)
                        {
                            return Err(window * WINDOW + i);
                        }
                        state.contract_batch(source, output, suffix);
                    } else {
                        let mapped = source
                            .iter()
                            .enumerate()
                            .map(|(i, a)| self.remap.source_index(a).ok_or(window * WINDOW + i))
                            .collect::<Result<Vec<_>, _>>()?;
                        state.contract_batch(&mapped, output, suffix);
                    }
                }
                return Ok(values);
            }
        }
        addresses
            .iter()
            .enumerate()
            .map(|(i, a)| self.amplitude_wide(a).ok_or(i))
            .collect()
    }

    /// Preserve the solver's extended exponent where available. Paired-site and
    /// dense states use their original floating-point amplitudes.
    pub fn scaled_amplitude_wide(&self, address: &BasisIndex) -> Option<ScaledAmplitude> {
        let source = self.remap.map_address(address)?;
        match &self.source {
            AmplitudeSource::NearClifford(s) => Some(s.scaled(&source)),
            AmplitudeSource::FixedCharge(s) => Some(ScaledAmplitude::from_complex(
                s.amplitude(u128::try_from(source.as_ref()).ok()?),
            )),
            AmplitudeSource::PhaseEcho(s) => Some(s.scaled_amplitude(&source)),
            AmplitudeSource::Clifford(s) => s.scaled_amplitude_wide(&source),
            AmplitudeSource::Product(s) => s.scaled_amplitude_wide(&source),
            AmplitudeSource::Grouped(s) => s.scaled_amplitude_wide(&source),
            AmplitudeSource::Paired(s) => {
                s.amplitude_wide(&source).map(ScaledAmplitude::from_complex)
            }
            AmplitudeSource::Dense(s) => s
                .get(usize::try_from(source.as_ref()).ok()?)
                .map(|&z| ScaledAmplitude::from_complex(Complex64::new(z.re.into(), z.im.into()))),
        }
    }
}

impl Circuit {
    /// Recognize complete trailing timesteps of plain built-in X, SWAP and CX
    /// within the requested prefix. Operations with parameters or explicit
    /// matrices remain in the prefix for ordinary solver validation.
    pub fn terminal_basis_remap(
        &self,
        depth: usize,
    ) -> Result<TerminalBasisRemap, ValidationError> {
        crate::circuit::validate_wire_count(self.num_qubits).map_err(|message| {
            ValidationError {
                step: 0,
                op_index: 0,
                message,
            }
        })?;
        let mut depth = depth.min(self.steps.len());
        let mut inverse = Vec::new();
        let mut used = HashSet::new();
        while depth > 0 {
            let column = &self.steps[depth - 1];
            if !column.iter().all(|op| {
                op.params.is_empty()
                    && op.matrix.is_none()
                    && matches!(op.id, Gate::X | Gate::SWAP | Gate::CX)
            }) {
                break;
            }
            used.clear();
            for (op_index, op) in column.iter().enumerate() {
                let error = |message: String| ValidationError {
                    step: depth - 1,
                    op_index,
                    message,
                };
                for &q in &op.qubits {
                    if q as usize >= self.num_qubits {
                        return Err(error(format!(
                            "Qubit {q} is out of bounds for a {}-qubit circuit.",
                            self.num_qubits
                        )));
                    }
                    if !used.insert(q) {
                        return Err(error(format!(
                            "Qubit {q} is used more than once in the same timestep."
                        )));
                    }
                }
                // Operations in a validated column have disjoint operands and commute.
                inverse.push(match (&op.id, op.qubits.as_slice()) {
                    (Gate::X, &[q]) => InverseGate::X(q),
                    (Gate::SWAP, &[q, r]) => InverseGate::Swap(q, r),
                    (Gate::CX, &[q, r]) => InverseGate::Cx(q, r),
                    _ => return Err(error(format!("Invalid operand count for {}.", op.id))),
                });
            }
            depth -= 1;
        }
        Ok(TerminalBasisRemap {
            wires: self.num_qubits,
            depth,
            inverse,
        })
    }

    fn retain_fourier_swaps(&self, depth: usize, remap: &mut TerminalBasisRemap) {
        if self.initial_state.is_some()
            && self.num_qubits > 1
            && self.num_qubits < usize::BITS as usize
            && remap.depth < depth.min(self.steps.len())
        {
            // The earliest peeled column may be the final wire reversal of a dense
            // QFT. Keeping that column lets the dense executor use its complete FFT.
            let end = remap.depth + 1;
            if let Some(start) = end.checked_sub(2 * self.num_qubits) {
                if crate::circuit::fourier::is_forward_block(
                    &self.steps[start..end],
                    self.num_qubits,
                ) {
                    remap
                        .inverse
                        .truncate(remap.inverse.len() - self.steps[remap.depth].len());
                    remap.depth = end;
                }
            }
        }
    }

    // Try the authored prefix first because a peeled permutation can itself be
    // part of the inverse Clifford. Otherwise an echo can end before the suffix.
    fn plan_phase_echo_readout(
        &self,
        requested_depth: usize,
        remap: &mut TerminalBasisRemap,
        compact: &Result<CompactPlan<'_>, ValidationError>,
        expected_queries: usize,
    ) -> Option<PhaseEchoPlan> {
        if !matches!(
            compact.as_ref().map(|p| p.method()),
            Ok(CompactMethod::Grouped | CompactMethod::ProductOrGrouped)
        ) {
            return None;
        }
        let end = requested_depth.min(self.steps.len());
        if let Some(plan) = PhaseEchoPlan::compile(self, end, expected_queries) {
            remap.depth = end;
            remap.inverse.clear();
            return Some(plan);
        }
        if remap.depth < end {
            return PhaseEchoPlan::compile(self, remap.depth, expected_queries);
        }
        None
    }

    fn fixed_charge_source(
        &self,
        plan: &Result<CompactPlan<'_>, ValidationError>,
        queries: usize,
    ) -> Option<AmplitudeSource> {
        let plan = plan.as_ref().ok()?;
        if plan.method() != CompactMethod::Grouped {
            return None;
        }
        blocks::charge::ChargeState::build(self, plan.depth, queries)
            .map(AmplitudeSource::FixedCharge)
    }

    /// Prepare a reusable view for indexed physical amplitudes. The view owns
    /// the selected prefix plan and can answer later requests in any order.
    pub fn prepare_amplitude_prefix(
        &self,
        depth: usize,
    ) -> Result<AmplitudeReadout, ValidationError> {
        let mut remap = self.terminal_basis_remap(depth)?;
        self.retain_fourier_swaps(depth, &mut remap);
        let plan = self.plan_before_strips(remap.source_depth());
        if let Some(echo) = self.plan_phase_echo_readout(depth, &mut remap, &plan, 1) {
            return Ok(AmplitudeReadout {
                remap,
                source: AmplitudeSource::PhaseEcho(echo),
            });
        }
        if let Some(source) = self.fixed_charge_source(&plan, 1) {
            return Ok(AmplitudeReadout { remap, source });
        }
        self.prepare_amplitude_source(remap, plan.map(CompactPlan::consider_strips))
    }

    /// Return physical complex amplitudes at the requested column. For a known
    /// batch the planner can reuse local tensor contractions across addresses.
    /// An empty batch requests no evolution. Sampling uses the authored circuit.
    pub fn amplitudes_prefix(
        &self,
        depth: usize,
        addresses: &[BasisIndex],
    ) -> Result<AmplitudeBatch, ValidationError> {
        if addresses.is_empty() {
            return Ok(AmplitudeBatch {
                method: AmplitudeBatchMethod::Empty,
                amplitudes: Vec::new(),
            });
        }
        let mut remap = self.terminal_basis_remap(depth)?;
        let requested_depth = depth;
        let query_step = remap.source_depth();
        let query_error = |index: usize| ValidationError {
            step: query_step,
            op_index: 0,
            message: format!(
                "Amplitude query {index} is outside the {}-qubit register.",
                self.num_qubits
            ),
        };
        if let Some(index) = addresses
            .iter()
            .position(|a| a.bits() > self.num_qubits as u64)
        {
            return Err(query_error(index));
        }
        self.retain_fourier_swaps(depth, &mut remap);
        let depth = remap.source_depth();
        if self.initial_state.is_some() && self.num_qubits < usize::BITS as usize {
            let mapped = addresses.iter().map(|address| {
                let index = remap.map_address(address).expect("validated address");
                usize::try_from(index.as_ref()).expect("register fits usize")
            });
            if let Some(batch) = fourier_window::try_batch(self, depth, mapped) {
                return Ok(batch);
            }
        }
        let plan = self.plan_before_strips(depth);
        if let Some(echo) =
            self.plan_phase_echo_readout(requested_depth, &mut remap, &plan, addresses.len())
        {
            let view = AmplitudeReadout {
                remap,
                source: AmplitudeSource::PhaseEcho(echo),
            };
            return Ok(AmplitudeBatch::new(
                view.method(),
                view.batch_values(addresses).map_err(query_error)?,
            ));
        }
        if let Some(source) = self.fixed_charge_source(&plan, addresses.len()) {
            let view = AmplitudeReadout { remap, source };
            return Ok(AmplitudeBatch::new(
                view.method(),
                view.batch_values(addresses).map_err(query_error)?,
            ));
        }
        if matches!(
            plan.as_ref().map(|p| p.method()),
            Ok(CompactMethod::Grouped | CompactMethod::ProductOrGrouped)
        ) {
            // A projected key describes the input to the suffix permutation.
            // Keep the caller's order so duplicates share work and retain their positions.
            let mapped = addresses
                .iter()
                .map(|a| remap.map_address(a).expect("validated address"));
            if self.num_qubits > 128 {
                if let Some(batch) = cut_tree::try_batch(self, depth, mapped) {
                    return Ok(batch);
                }
            } else {
                let mapped =
                    mapped.map(|index| u128::try_from(index.as_ref()).expect("at most 128 wires"));
                if let Some(batch) = cut_rank::try_batch(self, depth, mapped.clone()) {
                    return Ok(batch);
                }
                if let Some(amplitudes) = predicate::try_batch(self, depth, mapped.clone()) {
                    return Ok(AmplitudeBatch::new(
                        AmplitudeBatchMethod::BooleanPaths,
                        amplitudes,
                    ));
                }
                use crate::core::grouped::phase_batch::{plan_batch, Attempt};
                let projected =
                    |values| AmplitudeBatch::new(AmplitudeBatchMethod::ProjectedPhase, values);
                let retry = match plan_batch(self, depth, mapped.clone()) {
                    Some(Attempt::Ready(values)) => return Ok(projected(values)),
                    Some(Attempt::Retry(r)) => Some(r),
                    None => None,
                };
                if mapped.len() <= blocks::MAX_QUERIES {
                    let mapped: Vec<_> = mapped.collect();
                    if let Some(amplitudes) = blocks::try_batch(self, depth, &mapped) {
                        return Ok(AmplitudeBatch {
                            method: AmplitudeBatchMethod::Blocks,
                            amplitudes,
                        });
                    }
                }
                // Keep previously successful block contractions and their rounding.
                if let Some(values) = retry.and_then(|r| r.run()) {
                    return Ok(projected(values));
                }
            }
            if let Some(batch) = super::monomial::try_product(self, requested_depth, addresses) {
                return Ok(batch);
            }
            if let Some(batch) = super::monomial::try_paths(self, requested_depth, addresses) {
                return Ok(batch);
            }
            if self.num_qubits <= 128 && addresses.len() > 1 {
                let words = addresses.iter().map(|index| {
                    let source = remap.map_address(index).expect("validated address");
                    u128::try_from(source.as_ref()).expect("at most 128 wires")
                });
                let values = if addresses.len() > blocks::MAX_QUERIES {
                    blocks::try_pages(self, depth, words)
                } else {
                    blocks::try_split_batch(self, depth, words)
                };
                if let Some(values) = values {
                    return Ok(AmplitudeBatch::new(AmplitudeBatchMethod::Blocks, values));
                }
            }
        }
        let readout =
            self.prepare_amplitude_source(remap, plan.map(CompactPlan::consider_strips))?;
        let method = readout.method();
        let amplitudes = readout.batch_values(addresses).map_err(query_error)?;
        Ok(AmplitudeBatch { method, amplitudes })
    }

    fn prepare_amplitude_source(
        &self,
        remap: TerminalBasisRemap,
        plan: Result<CompactPlan<'_>, ValidationError>,
    ) -> Result<AmplitudeReadout, ValidationError> {
        let depth = remap.source_depth();
        let source = match plan {
            // Only the initial product remains. A tableau would cost quadratic
            // storage even for an all-permutation circuit on thousands of wires.
            Ok(_) if depth == 0 => AmplitudeSource::Product(self.execute_product_prefix(0, true)?),
            Ok(plan) if plan.method() == CompactMethod::Stabilizer => {
                AmplitudeSource::Clifford(CliffordDiagonalState::from_clifford(self, depth)?)
            }
            Ok(plan) => {
                if matches!(
                    plan.method(),
                    CompactMethod::Grouped | CompactMethod::ProductOrGrouped
                ) {
                    if let Some(state) = NearClifford::candidate(self, depth) {
                        return Ok(AmplitudeReadout {
                            remap,
                            source: AmplitudeSource::NearClifford(state),
                        });
                    }
                }
                match plan.execute()? {
                    CompactState::CliffordDiagonal(s) => AmplitudeSource::Clifford(s),
                    CompactState::Product(s) => AmplitudeSource::Product(s),
                    CompactState::PairedSite(s) => AmplitudeSource::Paired(s),
                    CompactState::Grouped(s) => AmplitudeSource::Grouped(s),
                    CompactState::Stabilizer(_) => unreachable!("Clifford plan handled above"),
                }
            }
            Err(_)
                if self.initial_state.is_some()
                    || self.steps[..depth]
                        .iter()
                        .flatten()
                        .any(|op| op.matrix.is_some()) =>
            {
                let result = self.run_readout_prefix(depth);
                if let Some(err) = result.diagnostics.into_iter().next() {
                    return Err(err);
                }
                AmplitudeSource::Dense(result.final_state_vector.expect("successful dense readout"))
            }
            Err(err) => return Err(err),
        };
        Ok(AmplitudeReadout { remap, source })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{GateMatrix, Operation, QubitPrep};

    fn op(gate: Gate, wires: &[u32]) -> Operation {
        Operation::new(gate, wires.to_vec(), vec![])
    }

    #[test]
    fn prepared_echo_reuses_prefix_and_maps_appended_permutations_once() {
        let mut c = Circuit::new(8);
        let hs: Vec<_> = (0..8).map(|q| op(Gate::H, &[q])).collect();
        let links = vec![op(Gate::CX, &[0, 4]), op(Gate::CZ, &[3, 6])];
        c.steps = vec![
            hs.clone(),
            links.clone(),
            vec![Operation::new(Gate::CCZPow, vec![4, 5, 6], vec![0.375])],
            links,
            hs,
            vec![op(Gate::X, &[7]), op(Gate::SWAP, &[4, 2])],
        ];
        let depth = c.steps.len();
        let expected = c.run(&Default::default()).final_state_vector.unwrap();
        let view = c.prepare_amplitude_prefix(depth).unwrap();
        assert_eq!(view.method(), AmplitudeBatchMethod::CliffordPhaseEcho);
        assert_eq!(view.source_depth(), depth - 1);
        let mut keys: Vec<_> = (0..256u32).rev().map(BasisIndex::from).collect();
        keys.extend_from_within(24..35);
        let once = c.amplitudes_prefix(depth, &keys).unwrap();
        assert_eq!(once.method(), view.method());
        assert_eq!(view.amplitudes_wide(&keys).unwrap(), once.amplitudes());
        c.steps.clear();
        for page in keys.chunks(17) {
            let batch = view.amplitudes_wide(page).unwrap();
            for (key, z) in page.iter().zip(batch) {
                let idx = usize::try_from(key).unwrap();
                assert_eq!(view.amplitude(idx as u128), Some(z));
                assert!(
                    (view.scaled_amplitude_wide(key).unwrap().to_complex64() - z).norm() < 1e-13
                );
                assert!(
                    (Complex64::new(expected[idx].re.into(), expected[idx].im.into()) - z).norm()
                        < 1e-6
                );
            }
        }
        assert!(view.amplitudes_wide(&[BasisIndex::from(256u32)]).is_none());
        assert!(view.amplitudes_wide(&[]).unwrap().is_empty());
    }

    #[test]
    fn mps_batch_preserves_duplicates_odd_padding_and_terminal_permutations() {
        let width = 129;
        let mut circuit = Circuit::new(width);
        for q in 0..width as u32 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::Ry, vec![q], vec![0.87])]);
        }
        for parity in [0, 1] {
            for q in (parity..width as u32 - 1).step_by(2) {
                circuit.steps.push(vec![op(Gate::CX, &[q, q + 1])]);
            }
        }
        circuit
            .steps
            .push(vec![Operation::new(Gate::Rz, vec![0], vec![0.31])]);
        let depth = circuit.steps.len();
        circuit.steps.push(vec![op(Gate::SWAP, &[128, 0])]);
        circuit.steps.push(vec![op(Gate::CX, &[2, 127])]);
        circuit.steps.push(vec![op(Gate::X, &[1])]);
        let high = BasisIndex::from(1u8) << 128usize;
        let mut addresses: Vec<BasisIndex> = (0..370u32)
            .map(|i| {
                (&high | BasisIndex::from((113 * i) % 79)) ^ (BasisIndex::from(i % 7) << 63usize)
            })
            .collect();
        addresses[256] = addresses[0].clone();
        for end in [depth, circuit.steps.len()] {
            let readout = circuit.prepare_amplitude_prefix(end).unwrap();
            assert!(
                matches!(&readout.source, AmplitudeSource::Paired(s) if s.has_general_basis_readout())
            );
            let expected: Vec<_> = addresses
                .iter()
                .map(|a| readout.amplitude_wide(a).unwrap())
                .collect();
            let physical = circuit.amplitudes_prefix(end, &addresses).unwrap();
            let prepared = readout.amplitudes_wide(&addresses).unwrap();
            let bits = |z: Complex64| (z.re.to_bits(), z.im.to_bits());
            assert_eq!(bits(prepared[0]), bits(prepared[256]));
            for ((&batch, &prepared), scalar) in
                physical.amplitudes().iter().zip(&prepared).zip(&expected)
            {
                assert_eq!(bits(batch), bits(prepared));
                assert!((prepared - scalar).norm() <= 1e-12 * scalar.norm());
            }
            assert_eq!(readout.amplitudes_wide(&[]), Some(Vec::new()));
            let mut invalid = addresses.clone();
            invalid[300].set_bit(129, true);
            invalid[369].set_bit(129, true);
            assert!(readout.amplitudes_wide(&invalid).is_none());
            assert!(circuit
                .amplitudes_prefix(end, &invalid)
                .unwrap_err()
                .message
                .contains("query 300"));
        }
    }

    #[test]
    fn wide_permutation_uses_high_operands_and_keeps_register_bounds() {
        let mut c = Circuit::new(140);
        c.initial_preps[134] = Some(QubitPrep::One);
        c.steps = vec![
            vec![op(Gate::X, &[132]), op(Gate::CX, &[134, 7])],
            vec![op(Gate::SWAP, &[129, 132])],
        ];
        let map = c.terminal_basis_remap(usize::MAX).unwrap();
        let input = BasisIndex::from(1u8) << 134;
        let supported = &input | (BasisIndex::from(1u8) << 129) | BasisIndex::from(128u8);
        assert_eq!(map.source_depth(), 0);
        assert_eq!(map.source_index(&supported), Some(input));
        let view = c.prepare_amplitude_prefix(usize::MAX).unwrap();
        assert_eq!(view.amplitude_wide(&supported), Some(Complex64::ONE));
        assert_eq!(view.amplitude(128), Some(Complex64::ZERO));
        assert_eq!(view.amplitude_wide(&(BasisIndex::from(1u8) << 140)), None);
    }

    #[test]
    fn scaled_readout_preserves_a_tiny_negative_amplitude_after_a_bit_flip() {
        let mut c = Circuit::new(2300);
        c.initial_preps.fill(Some(QubitPrep::Plus));
        c.initial_preps[2299] = Some(QubitPrep::Minus);
        c.steps = vec![vec![op(Gate::X, &[2299])]];
        let view = c.prepare_amplitude_prefix(1).unwrap();
        let z = view.scaled_amplitude_wide(&BasisIndex::ZERO).unwrap();
        assert!(z.mantissa().re < 0.0);
        assert!((z.log2_probability() + 2300.0).abs() < 1e-9);
    }

    #[test]
    fn ignored_future_steps_and_suffix_diagnostics_use_authored_coordinates() {
        let mut c = Circuit::new(3);
        c.steps = vec![
            vec![op(Gate::H, &[0]), op(Gate::X, &[1])],
            vec![op(Gate::SWAP, &[0, 2])],
            vec![op(Gate::X, &[1]), op(Gate::CX, &[0, 1])],
        ];
        assert_eq!(c.prepare_amplitude_prefix(2).unwrap().source_depth(), 1);
        let error = c.prepare_amplitude_prefix(3).err().unwrap();
        assert_eq!((error.step, error.op_index), (2, 1));
        c.steps[2] = vec![op(Gate::CX, &[0, 3])];
        let error = c.terminal_basis_remap(3).err().unwrap();
        assert_eq!((error.step, error.op_index), (2, 0));
        c.steps[2] = vec![op(Gate::SWAP, &[0])];
        assert!(c.terminal_basis_remap(3).is_err());
    }

    #[test]
    fn explicit_matrix_and_parameters_stop_the_suffix_scan() {
        let mut c = Circuit::new(2);
        let mut identity = op(Gate::X, &[1]);
        identity.matrix = Some(Box::new(GateMatrix::BigEndian(
            nalgebra::DMatrix::identity(2, 2),
        )));
        c.steps = vec![vec![identity], vec![op(Gate::X, &[0])]];
        let view = c.prepare_amplitude_prefix(2).unwrap();
        assert_eq!(view.source_depth(), 1);
        assert_eq!(view.amplitude(1), Some(Complex64::ONE));
        assert_eq!(view.amplitude(3), Some(Complex64::ZERO));
        c.steps[0][0] = Operation::new(Gate::CX, vec![0, 1], vec![f32::NAN]);
        assert_eq!(c.terminal_basis_remap(2).unwrap().source_depth(), 1);
        assert!(c.prepare_amplitude_prefix(2).is_err());
    }

    #[test]
    fn explicit_input_is_remapped_without_losing_its_phase() {
        let mut c = Circuit::new(2);
        c.initial_state = Some(vec![
            Complex32::ZERO,
            Complex32::I,
            Complex32::ZERO,
            Complex32::ZERO,
        ]);
        c.steps = vec![vec![op(Gate::CX, &[0, 1])], vec![op(Gate::X, &[0])]];
        let view = c.prepare_amplitude_prefix(2).unwrap();
        assert_eq!(view.source_depth(), 0);
        assert_eq!(view.amplitude(2), Some(Complex64::I));
        assert_eq!(view.amplitude(1), Some(Complex64::ZERO));
    }
}
