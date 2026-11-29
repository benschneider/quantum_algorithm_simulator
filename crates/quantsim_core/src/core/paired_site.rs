//! Exact paired-site MPS readout for Bell pairs linked by a path of diagonal gates.
use super::{
    circuit::Circuit,
    compact::gate_parameter,
    types::{Gate, QubitPrep},
};
use crate::BasisIndex;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};

#[allow(dead_code)]
#[path = "../../examples/sycamore_mps/chain.rs"]
mod chain;

#[derive(Debug)]
pub struct PairedSiteState {
    state: chain::ColumnMps,
    sites: Vec<[usize; 2]>,
}

impl PairedSiteState {
    pub fn amplitude_wide(&self, index: &BasisIndex) -> Option<Complex64> {
        (index.bits() <= (self.sites.len() * 2) as u64).then(|| {
            self.state.basis_amplitude(self.sites.iter().map(|&[a, b]| {
                usize::from(index.bit(a as u64)) + 2 * usize::from(index.bit(b as u64))
            }))
        })
    }
    pub fn retained_bytes(&self) -> usize {
        self.state.state_bytes()
    }
    pub fn max_bond(&self) -> usize {
        self.state.bonds().into_iter().max().unwrap_or(1)
    }

    /// Diagonal phases preserve the uniform distribution on equal pair bits.
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..shots)
            .map(|_| {
                let mut index = BasisIndex::ZERO;
                for &[a, b] in &self.sites {
                    if rng.gen::<bool>() {
                        index.set_bit(a as u64, true);
                        index.set_bit(b as u64, true);
                    }
                }
                index
            })
            .collect()
    }
}

impl Circuit {
    pub(crate) fn paired_site_prefix(&self, depth: usize) -> Option<PairedSiteState> {
        self.validate_compact_input("Paired-site MPS").ok()?;
        if self.num_qubits % 2 != 0
            || self
                .initial_preps
                .iter()
                .flatten()
                .any(|p| *p != QubitPrep::Zero)
        {
            return None;
        }
        let mut plus = vec![false; self.num_qubits];
        let mut owner = vec![None; self.num_qubits];
        let mut pairs = Vec::new();
        let mut neighbors: Vec<Vec<usize>> = Vec::new();
        self.visit_compact_operations(depth, "Paired-site MPS", |op| {
            gate_parameter(op, &self.registry)?;
            let a = *op.qubits.first().ok_or("expected a wire")? as usize;
            match (op.id.clone(), op.qubits.as_slice()) {
                (Gate::H, [_]) if owner[a].is_none() && !plus[a] => plus[a] = true,
                (Gate::CX, [_, b])
                    if plus[a]
                        && !plus[*b as usize]
                        && owner[a].is_none()
                        && owner[*b as usize].is_none() =>
                {
                    let b = *b as usize;
                    owner[a] = Some((pairs.len(), 0));
                    owner[b] = Some((pairs.len(), 1));
                    pairs.push([a, b]);
                    neighbors.push(Vec::new());
                }
                (Gate::ZPow, [_]) if owner[a].is_some() => {}
                (Gate::CZPow, [_, b]) => {
                    let ((i, leg), (j, other)) =
                        owner[a].zip(owner[*b as usize]).ok_or("unpaired phase")?;
                    if i == j
                        || leg != other
                        || neighbors[i].contains(&j)
                        || neighbors[i].len() == 2
                        || neighbors[j].len() == 2
                    {
                        return Err("unsupported phase graph".into());
                    }
                    neighbors[i].push(j);
                    neighbors[j].push(i);
                }
                _ => return Err("outside paired-site circuit family".into()),
            }
            Ok(())
        })
        .ok()?;
        if pairs.len() * 2 != self.num_qubits {
            return None;
        }
        let mut current = neighbors.iter().position(|n| n.len() == 1)?;
        let mut previous = None;
        let mut sites = Vec::new();
        let mut position = vec![0; pairs.len()];
        loop {
            position[current] = sites.len();
            sites.push(pairs[current]);
            let Some(&next) = neighbors[current].iter().find(|&&n| Some(n) != previous) else {
                break;
            };
            previous = Some(current);
            current = next;
        }
        if sites.len() != pairs.len() {
            return None;
        }
        let mut state = chain::ColumnMps::new(sites.len());
        for op in self.steps.iter().take(depth).flatten() {
            let (pair, leg) = owner[op.qubits[0] as usize]?;
            let a = position[pair];
            match op.id {
                Gate::H => {
                    let h = Complex64::from(std::f64::consts::FRAC_1_SQRT_2);
                    state.apply_one(a, leg, &DMatrix::from_row_slice(2, 2, &[h, h, h, -h]));
                }
                Gate::CX => {
                    let mut m = DMatrix::identity(4, 4);
                    m.swap_rows(2, 3);
                    state.apply_rung(a, &m);
                }
                Gate::ZPow | Gate::CZPow => {
                    let exponent = gate_parameter(op, &self.registry).ok()?;
                    let size = 1 << op.qubits.len();
                    let mut m = DMatrix::identity(size, size);
                    m[(size - 1, size - 1)] = super::product_state::z_eigenvalue(exponent);
                    if op.id == Gate::ZPow {
                        state.apply_one(a, leg, &m);
                    } else {
                        let b = position[owner[op.qubits[1] as usize]?.0];
                        state.apply_leg(a.min(b), leg, &m).ok()?;
                    }
                }
                _ => unreachable!(),
            }
        }
        Some(PairedSiteState { state, sites })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{compact::CompactState, types::Operation};

    #[test]
    fn unsupported_extension_falls_back_only_after_selected_prefix() {
        let mut circuit = Circuit::new(4);
        for i in 0..2 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![i], vec![])]);
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![i, i + 2], vec![])]);
        }
        let bridge = Operation::new(Gate::CZPow, vec![0, 1], vec![0.25]);
        circuit.steps.push(vec![bridge.clone()]);
        circuit.steps.push(vec![bridge]);
        assert!(matches!(
            circuit.run_compact_prefix(5).unwrap(),
            CompactState::PairedSite(_)
        ));
        assert!(matches!(
            circuit.run_compact_prefix(6).unwrap(),
            CompactState::Grouped(_)
        ));
    }
}
