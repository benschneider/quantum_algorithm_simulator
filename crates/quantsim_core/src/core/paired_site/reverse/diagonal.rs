//! Factor fixed diagonal gates into single-wire and conditional phases.
use super::{Complex64 as C, Location, Step};

pub(super) fn eligible(steps: &[Step]) -> bool {
    steps.iter().all(|step| match step {
        Step::Unitary(_, gate, _) => gate
            .column_iter()
            .enumerate()
            .all(|(j, col)| col.iter().enumerate().all(|(i, &x)| i == j || x == C::ZERO)),
        _ => true,
    })
}

// A two-wire diagonal, divided by its vacuum entry, factors into the two
// single-wire phases and one extra phase when both wires are occupied.
pub(super) struct Phases {
    pub wire: usize,
    pub single: C,
    pub pair: Option<(usize, C, C)>,
}

pub(super) fn phases(step: &Step) -> Phases {
    let (first, second, gate) = match step {
        Step::Unitary(Location::One(w), gate, _) => {
            return Phases {
                wire: w.index(),
                single: gate[(1, 1)] / gate[(0, 0)],
                pair: None,
            }
        }
        Step::LegCz(w) => {
            return Phases {
                wire: w.index(),
                single: C::ONE,
                pair: Some((w.index() + 2, C::ONE, -C::ONE)),
            }
        }
        Step::Unitary(Location::Rung(site), g, _) => (2 * site, 2 * site + 1, g),
        Step::Unitary(Location::Leg(w), g, _) => (w.index(), w.index() + 2, g),
        Step::Rotations(_) => unreachable!("rotations handled separately"),
    };
    let vacuum = gate[(0, 0)];
    let left = gate[(2, 2)] / vacuum;
    let right = gate[(1, 1)] / vacuum;
    Phases {
        wire: first,
        single: left,
        pair: Some((second, right, (gate[(3, 3)] / vacuum) / (left * right))),
    }
}
