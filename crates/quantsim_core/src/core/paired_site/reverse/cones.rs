//! Compile the backwards support of each local observable in the authored circuit.
//! Wires carry either diagonal (I,Z) or unrestricted operator support.
use super::super::Pauli;
use super::{Complex64, LocalPauliTerm, Location, Matrix, Step};

mod kernel;
use kernel::{Op, Window};

// Limit both an individual dense workspace and aggregate work across all terms.
// If a bound is exceeded, drop the plan and let the full reverse pass handle it.
const MAX_WIDTH: usize = 10;
const MAX_EVENTS: usize = 1 << 18;
const MAX_VISITS: usize = 1 << 20;
const MAX_LOCAL_OPS: usize = 1 << 18;
const MAX_WORK: usize = 1 << 27;

#[derive(Clone, Copy)]
enum Gate {
    Ry(usize),
    One(usize),
    Two(usize),
    Exchange(usize, usize),
    Cz,
}

struct Event {
    gate: Gate,
    // The second wire is absent for a one-wire gate.
    wires: [usize; 2],
    arity: usize,
    // 1-based event IDs. Zero is the circuit input.
    previous: [usize; 2],
    commutes_z: [bool; 2],
}

struct Circuit {
    events: Vec<Event>,
    last: Vec<usize>,
}

fn commutes_z(g: &Matrix, bit: usize) -> bool {
    g.column_iter().enumerate().all(|(j, col)| {
        col.iter()
            .enumerate()
            .all(|(i, &v)| (i ^ j) & bit == 0 || v == Complex64::ZERO)
    })
}

fn is_cz(g: &Matrix) -> bool {
    // Caller has established diagonality.
    (0..3).all(|i| g[(i, i)] == Complex64::ONE) && g[(3, 3)] == -Complex64::ONE
}

// A two-qubit permutation exchanging exactly two basis states is its own
// adjoint. Require exact matrix entries so small amplitudes and phases survive.
fn basis_exchange(g: &Matrix) -> Option<(usize, usize)> {
    let mut moved = (0..4).filter(|&i| g[(i, i)] != Complex64::ONE);
    let (a, b) = (moved.next()?, moved.next()?);
    if moved.next().is_some() {
        return None;
    }
    let mut rows = [0, 1, 2, 3];
    rows.swap(a, b);
    g.column_iter()
        .zip(rows)
        .all(|(col, row)| {
            col.iter().enumerate().all(|(i, &value)| {
                value
                    == if i == row {
                        Complex64::ONE
                    } else {
                        Complex64::ZERO
                    }
            })
        })
        .then_some((a, b))
}

// Pruning uses U† I U = I. The public API also accepts matrices with a
// larger validation tolerance; leave those on their full-circuit path.
fn unitary_to_roundoff(g: &Matrix) -> bool {
    let tolerance_squared = (8.0 * f64::EPSILON).powi(2);
    (0..g.ncols()).all(|j| {
        (0..=j).all(|k| {
            let gram = g.column(k).dotc(&g.column(j));
            let target = if k == j {
                Complex64::ONE
            } else {
                Complex64::ZERO
            };
            (gram - target).norm_sqr() <= tolerance_squared
        })
    })
}

impl Circuit {
    fn new(wires: usize, steps: &[Step]) -> Option<Self> {
        if wires > MAX_EVENTS || steps.len() > MAX_EVENTS {
            return None;
        }
        let count = steps.iter().try_fold(0usize, |count, step| {
            let gates = match step {
                Step::Rotations(r) => r.len(),
                _ => 1,
            };
            let count = count.saturating_add(gates);
            (count <= MAX_EVENTS).then_some(count)
        })?;
        let mut circuit = Self {
            events: Vec::with_capacity(count),
            last: vec![0; wires],
        };
        for (id, step) in steps.iter().enumerate() {
            match step {
                Step::Unitary(_, matrix, _) if !unitary_to_roundoff(matrix) => return None,
                Step::Rotations(r) => {
                    for &(slot, w) in r {
                        circuit.push(Gate::Ry(slot), [w.index(), 0], 1, [false, false]);
                    }
                }
                Step::LegCz(w) => {
                    circuit.push(Gate::Cz, [w.index(), w.index() + 2], 2, [true, true])
                }
                Step::Unitary(Location::One(w), g, _) => {
                    circuit.push(Gate::One(id), [w.index(), 0], 1, [commutes_z(g, 1), false]);
                }
                Step::Unitary(loc, g, _) => {
                    let wires = match loc {
                        Location::Rung(i) => [2 * i, 2 * i + 1],
                        Location::Leg(w) => [w.index(), w.index() + 2],
                        Location::One(_) => unreachable!(),
                    };
                    let commutes = [commutes_z(g, 2), commutes_z(g, 1)];
                    let gate = if commutes == [true, true] && is_cz(g) {
                        Gate::Cz
                    } else if let Some((x, y)) = basis_exchange(g) {
                        Gate::Exchange(x, y)
                    } else {
                        Gate::Two(id)
                    };
                    circuit.push(gate, wires, 2, commutes);
                }
            }
        }
        Some(circuit)
    }

    fn push(&mut self, gate: Gate, wires: [usize; 2], arity: usize, commutes_z: [bool; 2]) {
        let mut previous = [0; 2];
        let next = self.events.len() + 1;
        for i in 0..arity {
            previous[i] = std::mem::replace(&mut self.last[wires[i]], next);
        }
        self.events.push(Event {
            gate,
            wires,
            arity,
            previous,
            commutes_z,
        });
    }

    fn window(&self, term: LocalPauliTerm, weight: f64, visits: &mut usize) -> Option<Window> {
        struct Lane {
            wire: usize,
            next: usize,
            diagonal: bool,
        }
        let mut lanes = Vec::with_capacity(MAX_WIDTH);
        let mut seed = |w: usize, p: Pauli| {
            let bit = lanes.len();
            lanes.push(Lane {
                wire: w,
                next: self.last[w],
                diagonal: matches!(p, Pauli::Z),
            });
            bit
        };
        let local_term = match term {
            LocalPauliTerm::One(w, p) => LocalPauliTerm::One(seed(w, p), p),
            LocalPauliTerm::Two(w, p, v, q) => LocalPauliTerm::Two(seed(w, p), p, seed(v, q), q),
        };
        let mut ops = Vec::new();
        loop {
            let id = lanes.iter().map(|w| w.next).max().unwrap_or(0);
            if id == 0 {
                break;
            }
            if *visits == MAX_VISITS || ops.len() == MAX_LOCAL_OPS {
                return None;
            }
            *visits += 1;
            let event = &self.events[id - 1];
            let mut bits = [None; 2];
            let mut include = false;
            for (i, bit) in bits.iter_mut().enumerate().take(event.arity) {
                *bit = lanes.iter().position(|lane| lane.wire == event.wires[i]);
                if let Some(j) = *bit {
                    debug_assert_eq!(lanes[j].next, id);
                    lanes[j].next = event.previous[i];
                    include |= !lanes[j].diagonal || !event.commutes_z[i];
                }
            }
            // An operator diagonal on the conserved wires commutes through this
            // gate. In particular a newly reached CZ neighbor carries only Z,
            // so the rest of that commuting chain cannot spread X again.
            if !include {
                continue;
            }
            let mut local = [0; 2];
            for i in 0..event.arity {
                local[i] = if let Some(j) = bits[i] {
                    lanes[j].diagonal &= event.commutes_z[i];
                    j
                } else {
                    if lanes.len() == MAX_WIDTH {
                        return None;
                    }
                    let bit = lanes.len();
                    lanes.push(Lane {
                        wire: event.wires[i],
                        next: event.previous[i],
                        diagonal: event.commutes_z[i],
                    });
                    bit
                };
            }
            let [a, b] = local;
            ops.push(match event.gate {
                Gate::Ry(slot) => Op::Ry { bit: a, slot },
                Gate::One(matrix) => Op::One { bit: a, matrix },
                Gate::Two(matrix) => Op::Two { a, b, matrix },
                Gate::Exchange(x, y) => {
                    // Matrix index |first,second> uses first as its high bit.
                    let local_index = |i: usize| ((i >> 1) << a) | ((i & 1) << b);
                    Op::Exchange {
                        mask: (1 << a) | (1 << b),
                        first: local_index(x),
                        toggle: local_index(x ^ y),
                    }
                }
                Gate::Cz => Op::Cz { a, b },
            });
        }
        ops.reverse();
        Some(Window {
            width: lanes.len(),
            ops,
            term: local_term,
            weight,
        })
    }
}

#[derive(Debug)]
pub(super) struct ConePlan {
    windows: Vec<Window>,
    work: usize,
    max_width: usize,
}

impl ConePlan {
    pub(super) fn compile(
        n: usize,
        steps: &[Step],
        terms: &[(LocalPauliTerm, f64)],
    ) -> Option<Self> {
        if terms.len() > MAX_LOCAL_OPS || !terms.iter().any(|(_, w)| *w != 0.) {
            return None;
        }
        let circuit = Circuit::new(n, steps)?;
        let mut windows = Vec::new();
        let mut visits = 0;
        let mut work = 0usize;
        let mut stored = 0usize;
        let mut max_width = 0;
        for &(term, weight) in terms {
            if weight == 0. {
                continue;
            }
            let window = circuit.window(term, weight, &mut visits)?;
            stored = stored.saturating_add(window.ops.len());
            work =
                work.saturating_add((1usize << window.width).saturating_mul(window.ops.len() + 1));
            if stored > MAX_LOCAL_OPS || work > MAX_WORK {
                return None;
            }
            max_width = max_width.max(window.width);
            windows.push(window);
        }
        Some(Self {
            windows,
            work,
            max_width,
        })
    }

    pub(super) fn work(&self) -> usize {
        self.work
    }
    pub(super) fn max_width(&self) -> usize {
        self.max_width
    }
    pub(super) fn evaluate(
        &self,
        steps: &[Step],
        params: &[f64],
        constant: f64,
    ) -> (f64, Vec<f64>) {
        kernel::evaluate(&self.windows, steps, params, constant, self.work)
    }
}

#[cfg(test)]
mod tests;
