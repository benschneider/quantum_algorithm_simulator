//! Group measured signals modulo the span of nuisance flip masks.
use super::{flip_masks, BTreeMap, Frame, Gate, RealReadout, Result};

/// A selection rule for arbitrary modeled nuisance angles, at zero target
/// angles. IDs are local to one design, in readout.parities() order.
#[derive(Debug)]
pub struct NuisanceClasses {
    rank: usize,
    ids: Vec<usize>,
}

impl NuisanceClasses {
    /// Dimension of the span of input-frame nuisance flip masks over GF(2).
    pub fn rank(&self) -> usize {
        self.rank
    }
    /// Only class 0 can have a nonzero mean parity from nuisance alone.
    /// A single target pulse can affect a mean parity to first order only
    /// within its own class (the class of its flip mask). Equal classes
    /// allow an effect but do not imply it. Tied parameters may span classes,
    /// even if their zero-nuisance coefficients cancel. No gain is guaranteed.
    pub fn ids(&self) -> &[usize] {
        &self.ids
    }
}

// Clear every pivot, including those below an unpivoted high bit, so
// equal cosets reduce to the same remainder.
fn reduce(row: &mut [u64], basis: &BTreeMap<usize, Vec<u64>>) {
    for (&p, b) in basis.iter().rev() {
        if row[p / 64] & (1 << (p % 64)) != 0 {
            for (x, y) in row.iter_mut().zip(b) {
                *x ^= y;
            }
        }
    }
}

impl RealReadout {
    /// Design the readout with nuisance angles set to zero, then classify
    /// its parities under the supplied coherent Pauli fault model. Slots
    /// 0..targets are target parameters, targets..params are nuisance.
    /// Keep the nuisance rotations in the executed circuit. The returned
    /// basis change and score are the ideal target-only design. To model
    /// faults during the inverse, include that inverse explicitly in gates.
    /// All nonzero-scale rotations count toward the shared frame limit.
    pub fn with_nuisance(
        width: usize,
        targets: usize,
        params: usize,
        gates: &[Gate],
    ) -> Result<Option<(Self, NuisanceClasses)>> {
        if targets > params {
            return Err("invalid target count");
        }
        let frame = Frame::generators(width, params, gates)?;
        let ideal: Vec<_> = gates
            .iter()
            .filter(|g| !matches!(g, Gate::Rotate{slot,..} if *slot>=targets))
            .cloned()
            .collect();
        let Some(plan) = Self::design(width, targets, &ideal)? else {
            return Ok(None);
        };
        let mut basis = BTreeMap::new();
        for (mut x, &(slot, _)) in flip_masks(&frame).into_iter().zip(&frame.angles) {
            if slot < targets {
                continue;
            }
            reduce(&mut x, &basis);
            if let Some(i) = x.iter().rposition(|&v| v != 0) {
                basis.insert(64 * i + 63 - x[i].leading_zeros() as usize, x);
            }
        }
        let mut classes = BTreeMap::from([(vec![0; width.div_ceil(64)], 0)]);
        let ids = plan
            .parities()
            .iter()
            .map(|p| {
                let mut x = p.mask().to_vec();
                reduce(&mut x, &basis);
                let id = classes.len();
                *classes.entry(x).or_insert(id)
            })
            .collect();
        Ok(Some((
            plan,
            NuisanceClasses {
                rank: basis.len(),
                ids,
            },
        )))
    }
}
