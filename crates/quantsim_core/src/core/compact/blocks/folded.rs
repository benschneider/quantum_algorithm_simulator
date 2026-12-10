//! Exact probabilities from a bounded contraction of a circuit with its conjugate.
mod contract;
mod network;
use super::Circuit;

/// An admitted contraction for one or two wire probabilities on a product-input
/// circuit. Build it from a validated TemporalMarginalSearch.
pub struct FoldedMarginalPlan {
    contraction: contract::ContractionPlan,
    build_bytes: u64,
    preparation_work: u64,
}

impl FoldedMarginalPlan {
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
        let (leaves, build_bytes, preparation_work) =
            network::compile(circuit, depth, wires, workspace_limit)?;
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
