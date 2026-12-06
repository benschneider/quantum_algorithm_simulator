//! Search local changes of the sensing reference after a Clifford prefix.
use super::{flip_masks, Frame, Gate, RealReadout, Result};
use std::collections::BTreeSet;

/// One preparation and endpoint measurement. The augmented circuit inserts
/// local Hadamards immediately before the first rotation. Its Clifford
/// prefix therefore retains its entanglement across every bipartition.
/// At zero, distinct input-frame generator labels modulo sign contribute
/// distinct score characters. Repeated labels and parameter ties can still
/// give a singular Fisher matrix. The endpoint may require entangling gates.
#[derive(Debug)]
pub struct ReferenceDesign {
    wires: Vec<usize>,
    circuit: Vec<Gate>,
    readout: RealReadout,
    trials: usize,
}

// Every generator is conjugated by the same change of prefix, even
// with interleaved Cliffords. This preserves equality up to sign.
fn label_count(f: &Frame) -> usize {
    let mut rows = flip_masks(f);
    let stride = f.flips().len().div_ceil(64);
    for row in &mut rows {
        row.resize(2 * stride, 0);
    }
    for (i, &col) in f.signs().iter().enumerate() {
        for j in col.ones() {
            rows[j - 1][stride + i / 64] |= 1 << (i % 64);
        }
    }
    rows.sort_unstable();
    rows.dedup();
    rows.len()
}

impl ReferenceDesign {
    /// Search subsets of the permitted wires in increasing cardinality,
    /// including the empty set. The first success minimizes inserted H
    /// gates within this family and certificate. Ok(None) means exhaustive
    /// failure. Budget exhaustion is an error. Each trial costs a readout
    /// design and the worst-case number of trials is exponential.
    /// The insertion boundary is the first Rotate, including zero scale.
    pub fn search(
        width: usize,
        params: usize,
        gates: &[Gate],
        permitted: &[usize],
        max_trials: usize,
    ) -> Result<Option<Self>> {
        let labels = label_count(&Frame::generators(width, params, gates)?);
        if permitted.len() > width
            || permitted.iter().any(|&w| w >= width)
            || permitted.iter().collect::<BTreeSet<_>>().len() != permitted.len()
        {
            return Err("invalid reference wires");
        }
        let at = gates
            .iter()
            .position(|g| matches!(g, Gate::Rotate { .. }))
            .unwrap_or(gates.len());
        let mut circuit = gates.to_vec();
        let mut trials = 0;
        for k in 0..=permitted.len() {
            let mut ids: Vec<_> = (0..k).collect();
            if k != 0 {
                circuit.insert(at, Gate::H(0));
            }
            loop {
                if trials == max_trials {
                    return Err("reference trial budget exhausted");
                }
                trials += 1;
                for (g, &i) in circuit[at..at + k].iter_mut().zip(&ids) {
                    *g = Gate::H(permitted[i]);
                }
                if let Some(readout) = RealReadout::design(width, params, &circuit)? {
                    if readout.parities().len() == labels {
                        let wires = ids.iter().map(|&i| permitted[i]).collect();
                        return Ok(Some(Self {
                            wires,
                            circuit,
                            readout,
                            trials,
                        }));
                    }
                }
                let Some(i) = (0..k).rev().find(|&i| ids[i] < permitted.len() - k + i) else {
                    break;
                };
                ids[i] += 1;
                for j in i + 1..k {
                    ids[j] = ids[j - 1] + 1;
                }
            }
        }
        Ok(None)
    }

    /// Wires changed at the sensing boundary.
    pub fn wires(&self) -> &[usize] {
        &self.wires
    }
    /// Run this augmented circuit from zero, then append the basis change
    /// from readout(). Supply only the sensing circuit when its inverse
    /// would otherwise be redundantly executed.
    pub fn circuit(&self) -> &[Gate] {
        &self.circuit
    }
    pub fn readout(&self) -> &RealReadout {
        &self.readout
    }
    pub fn trials(&self) -> usize {
        self.trials
    }
}
