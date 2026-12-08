//! Batched Pauli readout for a chain with two wires per site.
use super::ColumnMps;
use nalgebra::DMatrix;
use num_complex::Complex64;

mod action;
pub use action::LocalPauliAction;

type Matrix = DMatrix<Complex64>;

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Pauli {
    X,
    Y,
    Z,
}

/// Wire numbers refer to the layout supplied to the plan.
#[derive(Clone, Copy, Debug)]
pub enum LocalPauliTerm {
    One(usize, Pauli),
    Two(usize, Pauli, usize, Pauli),
}

// The local operator maps |p> to i^ys (-1)^popcount(p & sign) |p ^ flip>.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
struct Mask {
    sign: usize,
    flip: usize,
}

impl Mask {
    fn add(&mut self, leg: usize, op: Pauli) {
        if matches!(op, Pauli::X | Pauli::Y) {
            self.flip |= 1 << leg;
        }
        if matches!(op, Pauli::Z | Pauli::Y) {
            self.sign |= 1 << leg;
        }
    }
}

#[derive(Debug)]
struct Entry {
    output: usize,
    site: usize,
    first: Mask,
    second: Option<Mask>,
    suffix: usize,
    phase: Complex64,
}

/// H maps an address near `first_wire` to its XOR with `flip`.
/// The bra matrix element changes sign with the parity of occupied `sign` bits.
#[derive(Debug)]
pub(super) struct VacuumTerm {
    pub first_wire: usize,
    pub flip: usize,
    pub sign: usize,
    pub element: Complex64,
}

/// Reusable contraction schedule. Only the wire layout and observables are cached.
/// Each evaluation constructs environments from the current state's tensors.
#[derive(Debug)]
pub struct LocalExpectationPlan {
    pub(super) layout: Vec<[usize; 2]>,
    pub(super) num_qubits: usize,
    entries: Vec<Entry>,
    ends: Vec<usize>,
}

impl LocalExpectationPlan {
    /// Each layout pair lists the low and high physical bit of one site.
    /// Wires must form a permutation of 0..2*sites. Two-wire terms may span
    /// one site or neighboring sites. Output order follows the input terms.
    pub fn new(layout: &[[usize; 2]], terms: &[LocalPauliTerm]) -> Result<Self, &'static str> {
        Self::for_register(layout, layout.len() * 2, terms)
    }

    pub(super) fn for_register(
        layout: &[[usize; 2]],
        num_qubits: usize,
        terms: &[LocalPauliTerm],
    ) -> Result<Self, &'static str> {
        if layout.is_empty() {
            return Err("expected at least one MPS site");
        }
        let mut positions = vec![None; layout.len() * 2];
        for (site, wires) in layout.iter().enumerate() {
            for (leg, &wire) in wires.iter().enumerate() {
                let slot = positions.get_mut(wire).ok_or("invalid layout wire")?;
                if slot.replace((site, leg)).is_some() {
                    return Err("duplicate layout wire");
                }
            }
        }
        // Even on a padded site, terms address only the logical register.
        positions.truncate(num_qubits);
        let mut entries = Vec::with_capacity(terms.len());
        let mut ends = Vec::with_capacity(terms.len());
        let position = |q: usize| {
            positions
                .get(q)
                .copied()
                .flatten()
                .ok_or("invalid term wire")
        };
        for (output, term) in terms.iter().enumerate() {
            let (wire, op, other) = match *term {
                LocalPauliTerm::One(w, p) => (w, p, None),
                LocalPauliTerm::Two(a, _, b, _) if a == b => return Err("repeated term wire"),
                LocalPauliTerm::Two(a, p, b, q) => (a, p, Some((b, q))),
            };
            let (mut site, leg) = position(wire)?;
            let mut first = Mask::default();
            first.add(leg, op);
            let mut second = None;
            let mut ys = usize::from(matches!(op, Pauli::Y));
            if let Some((wire, op)) = other {
                let (other_site, leg) = position(wire)?;
                ys += usize::from(matches!(op, Pauli::Y));
                if site == other_site {
                    first.add(leg, op);
                } else {
                    if site.abs_diff(other_site) != 1 {
                        return Err("term spans nonadjacent MPS sites");
                    }
                    let mut mask = Mask::default();
                    mask.add(leg, op);
                    if other_site < site {
                        site = other_site;
                        std::mem::swap(&mut first, &mut mask);
                    }
                    second = Some(mask);
                }
            }
            let end = site + 1 + usize::from(second.is_some());
            ends.push(end);
            entries.push(Entry {
                output,
                site,
                first,
                second,
                suffix: end,
                phase: [Complex64::ONE, Complex64::I, -Complex64::ONE][ys],
            });
        }
        ends.sort_unstable();
        ends.dedup();
        for entry in &mut entries {
            entry.suffix = ends.binary_search(&entry.suffix).unwrap();
        }
        entries.sort_by_key(|entry| entry.site);
        Ok(Self {
            layout: layout.to_vec(),
            num_qubits,
            entries,
            ends,
        })
    }

    /// Matrix elements ⟨0|H|0⟩ and ⟨0|H|1_q⟩ in physical site and bit order.
    pub(super) fn vacuum_elements(&self, weights: &[f64]) -> (f64, Vec<Complex64>) {
        let mut diagonal = 0.;
        let mut singles = vec![Complex64::ZERO; self.layout.len() * 2];
        for entry in &self.entries {
            let flips = entry.first.flip | (entry.second.unwrap_or_default().flip << 2);
            let weight = weights[entry.output];
            if flips == 0 {
                diagonal += weight;
            } else if flips.is_power_of_two() {
                let wire = 2 * entry.site + flips.trailing_zeros() as usize;
                singles[wire] += entry.phase.conj() * weight;
            }
        }
        (diagonal, singles)
    }

    pub(super) fn vacuum_terms(&self, weights: &[f64]) -> Vec<VacuumTerm> {
        self.entries
            .iter()
            .filter(|e| weights[e.output] != 0.)
            .map(|e| {
                let right = e.second.unwrap_or_default();
                VacuumTerm {
                    first_wire: 2 * e.site,
                    flip: e.first.flip | (right.flip << 2),
                    sign: e.first.sign | (right.sign << 2),
                    element: e.phase.conj() * weights[e.output],
                }
            })
            .collect()
    }

    /// Evaluate on tensors in the plan's site and leg order, for any bond dimensions.
    pub fn evaluate(&self, state: &ColumnMps) -> Result<Vec<f64>, &'static str> {
        if state.columns() != self.layout.len() {
            return Err("state width differs from expectation plan");
        }
        let sites = state.tensors();
        let mut right = Matrix::identity(1, 1);
        let mut pos = sites.len();
        let mut suffixes = Vec::with_capacity(self.ends.len());
        for &end in self.ends.iter().rev() {
            while pos > end {
                pos -= 1;
                let tensor = &sites[pos];
                let rows = tensor.nrows() / 4;
                let mut prev = Matrix::zeros(rows, rows);
                for p in 0..4 {
                    let slice = tensor.rows(p * rows, rows);
                    prev += slice * (&right * slice.adjoint());
                }
                right = prev;
            }
            suffixes.push(right.clone());
        }
        suffixes.reverse();
        let mut values = vec![0.; self.entries.len()];
        let mut left = Matrix::identity(1, 1);
        let mut pos = 0;
        for entry in &self.entries {
            while pos < entry.site {
                left = transfer(&sites[pos], &left, Mask::default());
                pos += 1;
            }
            let mut measured = transfer(&sites[pos], &left, entry.first);
            if let Some(mask) = entry.second {
                measured = transfer(&sites[pos + 1], &measured, mask);
            }
            // Right environments are Hermitian, hence dotc gives trace(right * measured).
            values[entry.output] = (entry.phase * suffixes[entry.suffix].dotc(&measured)).re;
        }
        Ok(values)
    }
}

fn transfer(site: &Matrix, left: &Matrix, op: Mask) -> Matrix {
    let rows = site.nrows() / 4;
    let mut next = Matrix::zeros(site.ncols(), site.ncols());
    for p in 0..4 {
        let ket = site.rows(p * rows, rows);
        let bra = site.rows((p ^ op.flip) * rows, rows);
        let value = bra.adjoint() * (left * ket);
        if (p & op.sign).count_ones() % 2 == 0 {
            next += value;
        } else {
            next -= value;
        }
    }
    next
}
