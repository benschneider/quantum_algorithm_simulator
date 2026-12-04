//! One nonzero Ry between diagonal gates. The ket occupies |0⟩ and |a⟩.
//! A derivative on wire w also needs |w⟩ and |a,w⟩, independently for each w.
use super::super::expectations::VacuumTerm;
use super::{Complex64 as C, Location, MpsReversePlan, Step};

pub(super) fn diagonal(steps: &[Step]) -> bool {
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
struct Phases {
    wire: usize,
    single: C,
    pair: Option<(usize, C, C)>,
}

fn phases(step: &Step) -> Phases {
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

pub(super) fn evaluate(
    plan: &MpsReversePlan,
    terms: &[VacuumTerm],
    diagonal: f64,
    singles: &[C],
    index: usize,
    angle: f64,
) -> (f64, Vec<f64>) {
    // Find the excited wire and its phase from that rotation to the output.
    let mut active = None;
    let mut active_phase = C::ONE;
    for step in &plan.steps {
        if let Step::Rotations(gates) = step {
            if active.is_none() {
                active = gates
                    .iter()
                    .find(|(i, _)| *i == index)
                    .map(|(_, w)| w.index());
            }
        } else if let Some(a) = active {
            let gate = phases(step);
            if gate.wire == a {
                active_phase *= gate.single;
            } else if let Some((b, phase, _)) = gate.pair {
                if b == a {
                    active_phase *= phase;
                }
            }
        }
    }
    let a = active.expect("validated Ry slot");
    let (s, c) = (0.5 * angle).sin_cos();
    let excited = active_phase * s;
    let pop = excited.norm_sqr();
    let norm = c * c + pop;

    // For w != a the two derivative branches end at |w⟩ and |a,w⟩.
    // Terms which see wire a can change their signs or couple the branches.
    let mut empty_branch: Vec<_> = singles.iter().map(|&h| h * (c * c)).collect();
    let mut occupied_branch: Vec<_> = singles.iter().map(|&h| h * pop).collect();
    let mut diagonal_change = 0.;
    for term in terms {
        if !(term.first_wire..term.first_wire + 4).contains(&a) {
            continue;
        }
        let bit = 1 << (a - term.first_wire);
        let negative = term.sign & bit != 0;
        match term.flip {
            0 if negative => diagonal_change -= 2. * term.element.re,
            flips if negative && flips != bit && flips.is_power_of_two() => {
                let w = term.first_wire + flips.trailing_zeros() as usize;
                occupied_branch[w] -= term.element * (2. * pop);
            }
            flips if flips & bit != 0 && (flips ^ bit).is_power_of_two() => {
                let w = term.first_wire + (flips ^ bit).trailing_zeros() as usize;
                let h = term.element * c;
                empty_branch[w] += excited.conj() * if negative { -h } else { h };
                occupied_branch[w] += excited * h;
            }
            _ => {}
        }
    }
    // Remove H00 before forming the active-wire derivative. The extensive
    // identity contribution has zero derivative and would cause cancellation.
    let off = singles[a];
    let shift = (pop * diagonal_change + 2. * c * (off * excited).re) / norm;
    let bra0 = excited.conj() * off.conj() - c * shift;
    let bra1 = c * off + excited.conj() * (diagonal_change - shift);

    let mut single = vec![C::ONE; singles.len()];
    let mut joint = vec![C::ONE; singles.len()];
    let mut before_active = false;
    let mut gradient = vec![0.; plan.parameters];
    for step in plan.steps.iter().rev() {
        if let Step::Rotations(gates) = step {
            for &(slot, wire) in gates.iter().rev() {
                let w = wire.index();
                gradient[slot] = if w == a {
                    // The derivative on the active wire can flip its excited
                    // branch back to vacuum. Only the intervening phase survives.
                    let between = if slot == index {
                        C::ONE
                    } else if before_active {
                        single[a] / active_phase
                    } else {
                        active_phase / single[a]
                    };
                    (c * bra1 * single[a] - s * bra0 * between).re / norm
                } else {
                    ((empty_branch[w] + occupied_branch[w] * joint[w]) * single[w]).re / norm
                };
                before_active |= slot == index;
            }
        } else {
            let gate = phases(step);
            single[gate.wire] *= gate.single;
            if let Some((w, phase, pair)) = gate.pair {
                single[w] *= phase;
                // Both excitations exist only after the later insertion.
                if !before_active {
                    if gate.wire == a {
                        joint[w] *= pair;
                    } else if w == a {
                        joint[gate.wire] *= pair;
                    }
                }
            }
        }
    }
    (plan.constant + diagonal + shift, gradient)
}
