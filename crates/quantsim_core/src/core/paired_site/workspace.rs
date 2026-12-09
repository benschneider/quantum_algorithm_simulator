//! Byte admission for uncapped MPS wire marginals on a connected product-input subsystem.
use super::{linear, readout, Circuit, ColumnMps, Complex64, DMatrix, Gate, Operation};
use crate::types::Param;

/// Selected wires must be sorted. All operations touching the subsystem in the
/// requested prefix must be supplied, in circuit order. Other components factor.
pub struct WireMarginalPlan<'a> {
    circuit: &'a Circuit,
    wires: &'a [usize],
    ops: &'a [&'a Operation],
    order: Option<WireOrder>,
    workspace_bytes: u64,
    fixed_bytes: u64,
}

// Both arrays use indices into the caller's sorted subsystem, not the global register.
struct WireOrder {
    logical_at: Vec<usize>,
    position_of: Vec<usize>,
}

impl WireOrder {
    fn from_active(wires: &[usize], active: Vec<u32>) -> Option<Self> {
        let mut logical_at = Vec::with_capacity(wires.len());
        let mut position_of = vec![usize::MAX; wires.len()];
        for wire in active {
            let logical = wires.binary_search(&(wire as usize)).ok()?;
            position_of[logical] = logical_at.len();
            logical_at.push(logical);
        }
        // An isolated wire may have only an initial preparation or single-wire gates.
        for (logical, pos) in position_of.iter_mut().enumerate() {
            if *pos == usize::MAX {
                *pos = logical_at.len();
                logical_at.push(logical);
            }
        }
        Some(Self {
            logical_at,
            position_of,
        })
    }
}

enum PlanError {
    Unsupported,
    Remote,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WireMarginalError {
    /// Workspace required to perform the next operation of this exact trial.
    Budget {
        required_bytes: u64,
    },
    Evolution,
}

// The retained sites and the temporary QR allocations have different lifetimes.
// Center shifts use thin QR and cannot grow bonds. For incoming bonds <= B,
// the largest two-site QR input is (4B)². Eight such arrays cover contraction,
// unfolding, retained Q and R, packing and center movement. Reserve another
// 8 KiB in fixed_bytes for gate matrices and small local temporaries.
fn workspace(fixed_bytes: u64, tensor_entries: u64, bond: u64) -> u64 {
    let scratch = bond.saturating_mul(4).saturating_pow(2).saturating_mul(8);
    fixed_bytes.saturating_add(
        tensor_entries
            .saturating_add(scratch)
            .saturating_mul(size_of::<Complex64>() as u64),
    )
}

struct LiveWorkspace {
    limit: u64,
    peak: u64,
    fixed: u64,
    tensor_entries: u64,
    max_bond: u64,
}

impl LiveWorkspace {
    fn required(&self) -> u64 {
        workspace(self.fixed, self.tensor_entries, self.max_bond)
    }

    fn recount(&mut self, state: &ColumnMps) {
        self.tensor_entries = (state.state_bytes() / size_of::<Complex64>()) as u64;
        self.max_bond = state
            .tensors()
            .iter()
            .map(DMatrix::ncols)
            .max()
            .unwrap_or(1) as u64;
    }

    // The output buffer is reserved throughout. Local gates act in place and
    // use only the fixed gate workspace. Check before the initial state, before
    // any operation that factors a pair, and before the final center sweep.
    fn reserve(&mut self) -> Result<(), WireMarginalError> {
        let bytes = self.required();
        self.peak = self.peak.max(bytes);
        if bytes > self.limit {
            Err(WireMarginalError::Budget {
                required_bytes: bytes,
            })
        } else {
            Ok(())
        }
    }

    fn apply_leg(
        &mut self,
        state: &mut ColumnMps,
        site: usize,
        bit: usize,
        gate: &DMatrix<Complex64>,
    ) -> Option<()> {
        // Center shifts may shrink other bonds. Recount only when a stale
        // upper bound might turn a fitting gate into a refusal.
        if self.required() > self.limit {
            self.recount(state);
        }
        self.reserve().ok()?;
        let pair = |s: &ColumnMps| (s.tensors()[site].len() + s.tensors()[site + 1].len()) as u64;
        let before = pair(state);
        state.apply_leg(site, bit, gate).ok()?;
        // Both new site tensors are within the precharged QR arrays.
        self.tensor_entries = self.tensor_entries - before + pair(state);
        self.max_bond = self.max_bond.max(state.tensors()[site].ncols() as u64);
        Some(())
    }
}

impl<'a> WireMarginalPlan<'a> {
    pub fn new(circuit: &'a Circuit, wires: &'a [usize], ops: &'a [&'a Operation]) -> Option<Self> {
        if circuit.initial_state.is_some()
            || wires.is_empty()
            || wires.windows(2).any(|w| w[0] >= w[1])
            || *wires.last()? >= circuit.num_qubits
        {
            return None;
        }
        match Self::for_order(circuit, wires, ops, None) {
            Ok(plan) => return Some(plan),
            Err(PlanError::Unsupported) => return None,
            Err(PlanError::Remote) => {}
        }
        // Only revisit a prefix if the original arrangement could not run it.
        // Price each proposed layout with the same cut and workspace bounds
        // that are used for execution. Keep the first candidate on ties.
        linear::interaction_orders(ops.iter().copied())?
            .filter_map(|active| {
                let order = WireOrder::from_active(wires, active)?;
                Self::for_order(circuit, wires, ops, Some(order)).ok()
            })
            .min_by_key(|plan| plan.workspace_bytes)
    }

    fn for_order(
        circuit: &'a Circuit,
        wires: &'a [usize],
        ops: &'a [&'a Operation],
        order: Option<WireOrder>,
    ) -> Result<Self, PlanError> {
        let sites = wires.len().div_ceil(2);
        // Bound each cut by operator Schmidt rank and the adjacent site
        // dimensions, just as the automatic linear-MPS selector does.
        let mut ranks = vec![0_u8; sites + 1];
        for op in ops {
            let meta = circuit
                .registry
                .get_meta(&op.id)
                .ok_or(PlanError::Unsupported)?;
            if op.id == Gate::Custom
                || op.matrix.is_some()
                || op.params.len() != meta.parameter_labels().len()
                || op.params.iter().any(|Param::Scalar(a)| !a.is_finite())
                || op.qubits.len() != meta.arity.as_usize()
            {
                return Err(PlanError::Unsupported);
            }
            let site = |q: u32| {
                let i = wires
                    .binary_search(&(q as usize))
                    .map_err(|_| PlanError::Unsupported)?;
                Ok(order.as_ref().map_or(i, |o| o.position_of[i]) / 2)
            };
            match op.qubits.as_slice() {
                [q] => {
                    site(*q)?;
                }
                [a, b] if a != b => {
                    let (a, b) = (site(*a)?, site(*b)?);
                    if a == b {
                        continue;
                    }
                    if a.abs_diff(b) != 1 {
                        return Err(PlanError::Remote);
                    }
                    let cut = a.max(b);
                    ranks[cut] = linear::next_rank_log2(
                        ranks[cut],
                        ranks[cut - 1],
                        ranks[cut + 1],
                        crate::core::mps_bound::log2_gate_rank(op) as u8,
                    )
                    .min(64); // larger static byte counts already exceed u64
                }
                _ => return Err(PlanError::Unsupported),
            }
        }
        let pow2 = |exponent: u8| 1_u64.checked_shl(u32::from(exponent)).unwrap_or(u64::MAX);
        let max_bond = pow2(*ranks.iter().max().expect("nonempty cut bounds"));
        let tensor_entries = ranks
            .windows(2)
            .map(|r| pow2(2 + r[0] + r[1]))
            .fold(0_u64, u64::saturating_add);
        // Model the live solver buffers, excluding the authored circuit, the
        // walkthrough's shared graph, allocator and process overhead. Matrix
        // headers, cut caps/diagnostics and the f64 result are included.
        let metadata = sites as u64
            * (size_of::<DMatrix<Complex64>>() + size_of::<usize>() + 2 * size_of::<f64>()) as u64;
        let output = wires.len() as u64 * size_of::<f64>() as u64;
        let order_bytes = order.as_ref().map_or(0, |o| {
            ((o.logical_at.capacity() + o.position_of.capacity()) * size_of::<usize>()) as u64
        });
        let fixed_bytes = metadata + output + order_bytes + 8192;
        let workspace_bytes = workspace(fixed_bytes, tensor_entries, max_bond);
        Ok(Self {
            circuit,
            wires,
            ops,
            order,
            workspace_bytes,
            fixed_bytes,
        })
    }

    /// Whether the trial needed to reorder the subsystem's logical wires.
    pub fn uses_inferred_order(&self) -> bool {
        self.order.is_some()
    }

    /// Conservative peak numerical workspace estimate in bytes, saturating at u64::MAX.
    pub fn workspace_bytes(&self) -> u64 {
        self.workspace_bytes
    }

    /// Workspace charged before allocating the initial product state.
    pub fn minimum_workspace_bytes(&self) -> u64 {
        workspace(self.fixed_bytes, 4 * self.wires.len().div_ceil(2) as u64, 1)
    }

    /// Static admission retained for callers that require a preflight bound.
    pub fn run(&self, max_bytes: u64) -> Option<Vec<f64>> {
        if self.workspace_bytes > max_bytes {
            return None;
        }
        self.run_budgeted(max_bytes).ok().map(|(values, _)| values)
    }

    /// Try exact evolution with the current tensor dimensions. Returns the
    /// largest solver workspace charge together with all wire marginals.
    pub fn run_budgeted(&self, max_bytes: u64) -> Result<(Vec<f64>, u64), WireMarginalError> {
        let mut live = LiveWorkspace {
            limit: max_bytes,
            peak: 0,
            fixed: self.fixed_bytes,
            tensor_entries: 4 * self.wires.len().div_ceil(2) as u64,
            max_bond: 1,
        };
        live.reserve()?;
        let logical_at = |i| self.order.as_ref().map_or(i, |o| o.logical_at[i]);
        let preps = (0..self.wires.len()).map(|pos| {
            self.circuit
                .initial_preps
                .get(self.wires[logical_at(pos)])
                .copied()
                .flatten()
        });
        let mut state = linear::evolve(
            self.wires.len(),
            preps,
            self.ops.iter().copied(),
            &self.circuit.registry,
            |q| {
                let i = self
                    .wires
                    .binary_search(&(q as usize))
                    .expect("planned wire");
                self.order.as_ref().map_or(i, |o| o.position_of[i])
            },
            |state, site, bit, gate| live.apply_leg(state, site, bit, gate),
        )
        .ok_or_else(|| {
            if live.peak > max_bytes {
                WireMarginalError::Budget {
                    required_bytes: live.peak,
                }
            } else {
                WireMarginalError::Evolution
            }
        })?;
        live.recount(&state);
        live.reserve()?;
        let mut probabilities = vec![0.; self.wires.len()];
        // Consume the evolved state instead of holding a second tensor chain.
        for site in 0..state.columns() {
            let mass = readout::center_masses(&mut state, site);
            let total: f64 = mass.iter().sum();
            if !total.is_finite() || total <= 0.0 {
                return Err(WireMarginalError::Evolution);
            }
            for q in 2 * site..self.wires.len().min(2 * site + 2) {
                probabilities[logical_at(q)] = (mass[1 << linear::leg(q)] + mass[3]) / total;
            }
        }
        Ok((probabilities, live.peak))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::QubitPrep;

    #[test]
    fn structurally_large_bounds_allow_small_live_bonds_and_stop_before_growth() {
        let mut circuit = Circuit::new(36);
        for _ in 0..12 {
            for q in 0..35 {
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::CX, vec![q, q + 1], vec![])]);
            }
        }
        let wires: Vec<_> = (0..36).collect();
        let ops: Vec<_> = circuit.steps.iter().flatten().collect();
        let plan = WireMarginalPlan::new(&circuit, &wires, &ops).unwrap();
        let minimum = plan.minimum_workspace_bytes();
        assert!(plan.workspace_bytes() > 10 * minimum);
        assert_eq!(
            plan.run_budgeted(minimum - 1),
            Err(WireMarginalError::Budget {
                required_bytes: minimum
            })
        );
        let (p, peak) = plan.run_budgeted(minimum).unwrap();
        assert_eq!(p, vec![0.; 36]);
        assert_eq!(peak, minimum);

        circuit
            .steps
            .insert(0, vec![Operation::new(Gate::H, vec![0], vec![])]);
        let ops: Vec<_> = circuit.steps.iter().flatten().collect();
        let plan = WireMarginalPlan::new(&circuit, &wires, &ops).unwrap();
        assert!(
            matches!(plan.run_budgeted(minimum), Err(WireMarginalError::Budget {required_bytes}) if required_bytes > minimum)
        );
        let (p, peak) = plan.run_budgeted(2 * minimum).unwrap();
        assert!(peak > minimum && peak <= 2 * minimum);
        assert!(p.iter().all(|p| p.is_finite()));
    }

    #[test]
    fn sparse_wire_order_and_reversed_controls_match_dense_at_the_byte_boundary() {
        let mut circuit = Circuit::new(8);
        let wires = [0, 2, 3, 4, 7]; // odd width pads the last physical site
        circuit.initial_preps[2] = Some(QubitPrep::Minus);
        circuit.initial_preps[7] = Some(QubitPrep::One);
        let gates = [
            (Gate::Ry, vec![0], vec![0.38]),
            (Gate::CX, vec![0, 2], vec![]),
            (Gate::Rz, vec![2], vec![-0.73]),
            (Gate::CX, vec![2, 3], vec![]),
            (Gate::Ry, vec![4], vec![1.04]),
            (Gate::CX, vec![4, 3], vec![]),
            (Gate::CX, vec![7, 4], vec![]),
            (Gate::Rx, vec![3], vec![1.45]),
        ];
        circuit.steps = gates
            .into_iter()
            .map(|(g, q, p)| vec![Operation::new(g, q, p)])
            .collect();
        let ops = circuit.steps.iter().flatten().collect::<Vec<_>>();
        let plan = WireMarginalPlan::new(&circuit, &wires, &ops).unwrap();
        assert!(plan.run(plan.workspace_bytes() - 1).is_none());
        let actual = plan.run(plan.workspace_bytes()).unwrap();
        let dense = circuit.run(&Default::default());
        assert!(dense.diagnostics.is_empty());
        for (&wire, &p) in wires.iter().zip(&actual) {
            let expected: f64 = dense
                .final_probabilities
                .iter()
                .enumerate()
                .filter(|(i, _)| (i >> wire) & 1 == 1)
                .map(|(_, v)| f64::from(*v))
                .sum();
            assert!((p - expected).abs() < 2e-6, "q{wire}: {p} vs {expected}");
        }
        let outside = Operation::new(Gate::CX, vec![0, 6], vec![]);
        assert!(WireMarginalPlan::new(&circuit, &wires, &[&outside]).is_none());
        assert!(WireMarginalPlan::new(&circuit, &[0, 0, 1], &[]).is_none());
    }

    #[test]
    fn inferred_order_preserves_sorted_logical_marginals_after_edits() {
        let mut circuit = Circuit::new(11);
        let path = [8, 1, 5, 9, 2, 4, 0];
        // Two isolated spectators and an odd selected width exercise preparation
        // and output placement independently of the order among interaction sites.
        let wires = [0, 1, 2, 4, 5, 6, 8, 9, 10];
        circuit.initial_preps[8] = Some(QubitPrep::Minus);
        circuit.initial_preps[10] = Some(QubitPrep::One);
        circuit.steps = vec![vec![Operation::new(Gate::Ry, vec![1], vec![0.87])]];
        for (i, pair) in path.windows(2).enumerate() {
            circuit.steps.push(vec![Operation::new(
                Gate::CXPow,
                vec![pair[1], pair[0]],
                vec![0.36],
            )]);
            circuit.steps.push(vec![Operation::new(
                Gate::Ry,
                vec![pair[1]],
                vec![0.23 * i as f32 + 0.1],
            )]);
        }
        for edit in [false, true] {
            if edit {
                circuit.steps[3][0] = Operation::new(Gate::FSim, vec![5, 1], vec![0.71, 0.32]);
            }
            let ops: Vec<_> = circuit.steps.iter().flatten().collect();
            let plan = WireMarginalPlan::new(&circuit, &wires, &ops).unwrap();
            assert!(plan.order.is_some());
            let minimum = plan.minimum_workspace_bytes();
            assert_eq!(
                plan.run_budgeted(minimum - 1),
                Err(WireMarginalError::Budget {
                    required_bytes: minimum
                })
            );
            let (actual, peak) = plan.run_budgeted(plan.workspace_bytes()).unwrap();
            assert!(peak <= plan.workspace_bytes());
            let dense = circuit.run(&Default::default());
            assert!(dense.diagnostics.is_empty());
            for (&wire, &p) in wires.iter().zip(&actual) {
                let expected: f64 = dense
                    .final_probabilities
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| i >> wire & 1 == 1)
                    .map(|(_, p)| f64::from(*p))
                    .sum();
                assert!(
                    (expected - p).abs() < 2e-6,
                    "edit={edit}, q{wire}: {p} vs {expected}"
                );
            }
        }
        let depth = circuit.steps.len();
        // A degree-six hub cannot fit within two neighboring two-wire sites
        // and the hub's own site. A later edit must leave the earlier prefix usable.
        for &q in &[0, 1, 2, 4, 6, 8] {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CZ, vec![9, q], vec![])]);
        }
        let ops: Vec<_> = circuit.steps.iter().flatten().collect();
        assert!(WireMarginalPlan::new(&circuit, &wires, &ops).is_none());
        assert!(WireMarginalPlan::new(&circuit, &wires, &ops[..depth]).is_some());
    }

    #[test]
    fn relabeled_thousand_wire_phase_echo_stays_within_the_walkthrough_budget() {
        let n = 1001;
        let mut circuit = Circuit::new(n);
        let path: Vec<u32> = (0..n).map(|i| ((317 + 233 * i) % n) as u32).collect();
        let theta = 0.73_f32;
        let cx = |edge: &[u32]| vec![Operation::new(Gate::CX, edge.to_vec(), vec![])];
        let h = || vec![Operation::new(Gate::H, vec![path[0]], vec![])];
        circuit.steps.push(h());
        circuit.steps.extend(path.windows(2).map(cx));
        circuit.steps.push(vec![Operation::new(
            Gate::Rz,
            vec![path[n - 1]],
            vec![theta],
        )]);
        circuit.steps.extend(path.windows(2).rev().map(cx));
        circuit.steps.push(h());

        let wires: Vec<_> = (0..n).collect();
        let ops: Vec<_> = circuit.steps.iter().flatten().collect();
        let plan = WireMarginalPlan::new(&circuit, &wires, &ops).unwrap();
        assert!(plan.order.is_some());
        let budget = 256 * 1024;
        let (marginals, peak) = plan.run_budgeted(budget).unwrap();
        assert!(peak <= budget && peak <= plan.workspace_bytes());
        let signal = (f64::from(theta) / 2.).sin().powi(2);
        for (q, p) in marginals.into_iter().enumerate() {
            let expected = if q == path[0] as usize { signal } else { 0. };
            assert!(
                (p - expected).abs() < 1e-12,
                "q{q}: expected {expected}, got {p}"
            );
        }
    }
}
