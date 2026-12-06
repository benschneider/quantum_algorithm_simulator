//! Batch finite probes while preserving each requested parity marginal.
use super::{flip_masks, BTreeMap, Bits, Frame, Gate, RealReadout, Result};

/// One target parameter with at least one nonzero-scale pulse.
#[derive(Debug)]
pub struct CalibrationProbe {
    /// Parameter index in the supplied circuit.
    pub slot: usize,
    /// Indices into readout().parities() whose derivatives may be nonzero
    /// at zero targets. Includes all nuisance classes of tied pulses.
    pub rows: Vec<usize>,
    /// Certified angular frequency of an isolated probe, if available.
    /// For positive w, its derivative at zero is w/2 times the difference
    /// of means at +pi/(2w) and -pi/(2w). Zero means exact cancellation
    /// up to scale summation roundoff. None leaves finite probing available
    /// without a certified two-point derivative formula.
    pub frequency: Option<f64>,
    /// All requested parity means are odd in this isolated slot for
    /// any fixed nuisance angles. When frequency is also positive,
    /// the positive shifted mean times the frequency gives the derivative
    /// at zero. Requires zero background in every target slot.
    pub odd: bool,
}

/// A sufficient schedule for finite calibration probes on a zero-target
/// background. For arbitrary fixed modeled nuisance angles, probing all
/// slots in a batch preserves each requested mean from its isolated probe,
/// at any probe angles. This guarantee is per marginal. Other target slots
/// must be zero, and the nuisance angles must be the same in both runs.
#[derive(Debug)]
pub struct CalibrationPlan {
    readout: RealReadout,
    batches: Vec<Vec<CalibrationProbe>>,
}

fn frequency(f: &Frame, targets: usize, ids: Bits) -> Option<f64> {
    let first = ids.ones().next()?;
    let last = ids.high()?;
    if first != last {
        // All active pulses of this slot must be the same Pauli up to sign.
        for &col in f.flips().iter().chain(f.signs()) {
            let x = col.and(ids);
            if !x.empty() && x != ids {
                return None;
            }
        }
        // Slide earlier pulses through intervening nuisance rotations.
        for j in first + 1..last {
            if f.angles[j - 1].0 >= targets && f.anti[j - 1].has(first) {
                return None;
            }
        }
    }
    let w = ids
        .ones()
        .map(|j| {
            let v = f.angles[j - 1].1;
            if f.phase(j) == f.phase(first) {
                v
            } else {
                -v
            }
        })
        .sum::<f64>()
        .abs();
    w.is_finite().then_some(w)
}

impl CalibrationPlan {
    /// Use the same target/nuisance partition as RealReadout::with_nuisance.
    /// Greedy coloring in slot order, with no minimum-batch guarantee.
    pub fn design(
        width: usize,
        targets: usize,
        params: usize,
        gates: &[Gate],
    ) -> Result<Option<Self>> {
        let Some((readout, classes)) = RealReadout::with_nuisance(width, targets, params, gates)?
        else {
            return Ok(None);
        };
        let f = Frame::generators(width, params, gates)?;
        let masks = flip_masks(&f);
        let mut y = vec![false; width];
        for &w in readout.y_wires() {
            y[w] = true;
        }
        let direct: Vec<_> = readout
            .parities()
            .iter()
            .map(|row| {
                let mut anti = Bits::default();
                for (i, &word) in row.mask().iter().enumerate() {
                    let mut v = word;
                    while v != 0 {
                        let w = i * 64 + v.trailing_zeros() as usize;
                        anti.xor(f.signs()[w]);
                        if y[w] {
                            anti.xor(f.flips()[w]);
                        }
                        v &= v - 1;
                    }
                }
                anti
            })
            .collect();
        let mut slots = BTreeMap::<usize, Bits>::new();
        for (i, &(slot, _)) in f.angles.iter().enumerate() {
            if slot < targets {
                slots.entry(slot).or_default().set(i + 1);
            }
        }
        let mut batches: Vec<Vec<CalibrationProbe>> = vec![];
        let mut used: Vec<(Bits, Bits)> = vec![];
        for (slot, ids) in slots {
            let mut needed = Bits::default();
            for j in ids.ones() {
                let i = readout
                    .parities()
                    .binary_search_by(|r| r.mask().cmp(&masks[j - 1]))
                    .unwrap();
                needed.set(classes.ids()[i]);
            }
            let rows: Vec<_> = classes
                .ids()
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| needed.has(k).then_some(i))
                .collect();
            let mut anti = Bits::default();
            for &i in &rows {
                anti.union(direct[i]);
            }
            let mut reached = Bits::default();
            let mut conflicts = Bits::default();
            // Backward expansion of any requested observable is supported
            // in M + span(reached). An omitted gate commuting with M and
            // every reached generator cannot change any branch.
            for (i, &(s, _)) in f.angles.iter().enumerate() {
                if anti.has(i + 1) || !f.anti[i].and(reached).empty() {
                    if s >= targets || s == slot {
                        reached.set(i + 1);
                    } else {
                        conflicts.set(i + 1);
                    }
                }
            }
            let k = used
                .iter()
                .position(|&(a, b)| a.and(conflicts).empty() && b.and(ids).empty())
                .unwrap_or(used.len());
            if k == used.len() {
                used.push((Bits::default(), Bits::default()));
                batches.push(vec![]);
            }
            used[k].0.union(ids);
            used[k].1.union(conflicts);
            batches[k].push(CalibrationProbe {
                slot,
                rows,
                odd: !needed.has(0) && needed.ones().count() == 1,
                frequency: frequency(&f, targets, ids),
            });
        }
        Ok(Some(Self { readout, batches }))
    }
    pub fn readout(&self) -> &RealReadout {
        &self.readout
    }
    pub fn batches(&self) -> &[Vec<CalibrationProbe>] {
        &self.batches
    }
}
