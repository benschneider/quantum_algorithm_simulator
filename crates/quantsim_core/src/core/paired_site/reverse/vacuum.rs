//! Reverse differentiation at the vacuum of an excitation-preserving circuit.
use super::{Complex64, Location, Step};

pub(super) fn eligible(steps: &[Step]) -> bool {
    steps.iter().all(|step| match step {
        Step::Unitary(_, gate, _) => gate.column_iter().enumerate().all(|(input, column)| {
            column.iter().enumerate().all(|(output, &value)| {
                input.count_ones() == output.count_ones() || value == Complex64::ZERO
            })
        }),
        // CZ is diagonal. Ry is checked at evaluation time.
        _ => true,
    })
}

pub(super) fn derivatives(steps: &[Step], singles: &[Complex64], parameters: usize) -> Vec<f64> {
    // row[q] = ⟨0|H U_suffix|1_q⟩ divided by the suffix vacuum amplitude.
    // Ry'(0)|0⟩ = |1⟩/2. Twice the real overlap gives the energy derivative.
    let mut row = singles.to_vec();
    let mut gradient = vec![0.; parameters];
    for step in steps.iter().rev() {
        match step {
            Step::Rotations(gates) => {
                for &(index, wire) in gates {
                    gradient[index] = row[2 * wire.site + wire.bit].re;
                }
            }
            Step::Unitary(Location::One(w), gate, _) => {
                row[2 * w.site + w.bit] *= gate[(1, 1)] / gate[(0, 0)];
            }
            Step::Unitary(location, gate, _) => {
                let (a, b) = match location {
                    Location::Rung(site) => (2 * site, 2 * site + 1),
                    Location::Leg(w) => (2 * w.site + w.bit, 2 * (w.site + 1) + w.bit),
                    Location::One(_) => unreachable!(),
                };
                // Gate indices 2 and 1 are |10⟩ and |01⟩ in normalized wire order.
                let (left, right) = (row[a], row[b]);
                let vacuum = gate[(0, 0)];
                row[a] = (left * gate[(2, 2)] + right * gate[(1, 2)]) / vacuum;
                row[b] = (left * gate[(2, 1)] + right * gate[(1, 1)]) / vacuum;
            }
            // CZ is the identity on both relevant sectors.
            Step::LegCz(_) => {}
        }
    }
    gradient
}
