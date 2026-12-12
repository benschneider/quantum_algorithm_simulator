//! Exact probabilities from a bounded contraction of a circuit with its conjugate.
mod contract;
mod network;
use super::Circuit;
use crate::core::temporal_marginal::SlicedMarginalReadout;

/// An admitted contraction for one or two wire probabilities on a product-input
/// circuit. Build it from a validated TemporalMarginalSearch.
pub struct FoldedMarginalPlan {
    contraction: contract::ContractionPlan,
    build_bytes: u64,
    preparation_work: u64,
}

impl FoldedMarginalPlan {
    /// The caller can transfer the remaining work to a different representation.
    /// The two workspaces are disjoint in time. A refusal keeps its search charge.
    pub(in crate::core) fn attempt_sliced(
        circuit: &Circuit,
        depth: usize,
        wires: &[usize],
        workspace_limit: u64,
        work_limit: u64,
        spent: &mut u64,
        peak: &mut u64,
    ) -> Option<SlicedMarginalReadout> {
        *spent = 0;
        *peak = 0;
        if work_limit == 0 {
            return None;
        }
        super::sliced::clear_partition_cache();
        let mut attempt = |tensor_target: &mut Option<usize>| {
            let mut leaves = network::attempt(
                circuit,
                depth,
                wires,
                workspace_limit,
                work_limit,
                network::Charge::PlanningAndNumerical,
                spent,
                peak,
            )?;
            // The compiler puts the detectors first. Give each detector its own
            // open axis. Row 00 selects P(first) and I(second), row 11 reverses them.
            let addresses: &[u128] = if wires.len() == 2 {
                leaves[1].mask = 2;
                &[0, 3]
            } else {
                &[0]
            };
            let mut contraction_work = 0;
            let mut contraction_peak = 0;
            let result = super::sliced::bounded_outputs(
                leaves,
                addresses,
                usize::try_from(workspace_limit).unwrap_or(usize::MAX),
                work_limit - *spent,
                &mut contraction_work,
                &mut contraction_peak,
                tensor_target,
            );
            *spent += contraction_work;
            *peak = (*peak).max(contraction_peak);
            result
        };
        let mut target = None;
        let result = attempt(&mut target).or_else(|| {
            // A concrete tree passed the approximate price and exceeded the
            // cap after packing. Replay once with the revised tensor target.
            target?;
            attempt(&mut target)
        })?;
        let probabilities = result
            .values
            .into_iter()
            .map(|z| {
                (z.im.abs() < 1e-8 && (-1e-8..=1. + 1e-8).contains(&z.re))
                    .then(|| z.re.clamp(0., 1.))
            })
            .collect::<Option<_>>()?;
        Some(SlicedMarginalReadout {
            probabilities,
            workspace_bytes: *peak,
            work: *spent,
            slices: result.slices,
        })
    }

    pub(in crate::core) fn compile(
        circuit: &Circuit,
        depth: usize,
        wires: &[usize],
        workspace_limit: u64,
        work_limit: u64,
    ) -> Option<Self> {
        if !(1..=2).contains(&wires.len())
            || wires.iter().any(|&q| q >= circuit.num_qubits)
            || (wires.len() == 2 && wires[0] == wires[1])
            || work_limit == 0
        {
            return None;
        }
        let (mut preparation_work, mut build_bytes) = (0, 0);
        let leaves = network::attempt(
            circuit,
            depth,
            wires,
            workspace_limit,
            work_limit,
            network::Charge::Numerical,
            &mut preparation_work,
            &mut build_bytes,
        )?;
        let contraction = contract::ContractionPlan::new(
            leaves,
            wires.len(),
            workspace_limit,
            work_limit.checked_sub(preparation_work)?,
        )?;
        Some(Self {
            contraction,
            build_bytes,
            preparation_work,
        })
    }

    /// Estimated numerical work for the admitted plan.
    pub fn work(&self) -> u64 {
        self.preparation_work + self.contraction.work()
    }

    /// Upper estimate for the numerical workspace. Circuit and planner metadata
    /// are separate.
    pub fn workspace_bytes(&self) -> u64 {
        self.build_bytes.max(self.contraction.workspace_bytes())
    }

    pub fn probabilities_one(&self) -> Vec<f64> {
        self.contraction.probabilities_one()
    }
}
