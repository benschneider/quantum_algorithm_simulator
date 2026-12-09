//! Indexed readout through a monomial suffix. Traverse each gate backwards
//! and multiply by its forward matrix entry on the corresponding path.
use super::{AmplitudeBatch, AmplitudeBatchMethod, Circuit, ValidationError};
use crate::{
    core::{
        gates::target::single,
        product_state::Wire,
        types::{Gate, Operation, Param, QubitPrep},
    },
    BasisIndex as B,
};
use num_complex::Complex64 as C;
use std::collections::HashSet;

mod readout;
pub use readout::MonomialReadout;
mod tables;
pub(super) use tables::try_paths;

trait Address {
    fn get(&self, q: u32) -> bool;
    fn toggle(&mut self, q: u32);
}
impl Address for B {
    fn get(&self, q: u32) -> bool {
        self.bit(q.into())
    }
    fn toggle(&mut self, q: u32) {
        self.set_bit(q.into(), !self.get(q));
    }
}
impl Address for u128 {
    fn get(&self, q: u32) -> bool {
        (self >> q) & 1 != 0
    }
    fn toggle(&mut self, q: u32) {
        *self ^= 1 << q;
    }
}

enum Action {
    Swap(u32, u32),
    Target {
        controls: [Option<u32>; 2],
        wire: u32,
        flip: bool,
        phase: Option<[C; 2]>,
    },
}
fn matrix(op: &Operation) -> Option<[C; 4]> {
    if op.matrix.is_some() {
        return None;
    }
    let param = matches!(
        op.id,
        Gate::Rx | Gate::Ry | Gate::Rz | Gate::CRz | Gate::ZPow | Gate::CZPow | Gate::CCZPow
    );
    let a = match (param, op.params.as_slice()) {
        (false, []) => 0.,
        (true, [Param::Scalar(v)]) if v.is_finite() => f64::from(*v),
        _ => return None,
    };
    single(&op.id, a)
}

fn compile(op: &Operation) -> Option<Action> {
    use Gate::*;
    if op.matrix.is_some() {
        return None;
    }
    match (&op.id, op.qubits.as_slice()) {
        (SWAP, &[l, r]) if op.params.is_empty() => return Some(Action::Swap(l, r)),
        (X | Y | Z | ZPow | Rz, [_])
        | (CX | CY | CZ | CRz | CZPow, [_, _])
        | (CCNOT | CCZ | CCZPow, [_, _, _]) => (),
        _ => return None,
    }
    let m = matrix(op)?;
    let (&wire, c) = op.qubits.split_last()?;
    let flip = m[0] == C::ZERO;
    // Factors in OUTPUT bit order. Y maps |1> to -i|0>.
    let phase = if flip { [m[1], m[2]] } else { [m[0], m[3]] };
    Some(Action::Target {
        controls: [c.first().copied(), c.get(1).copied()],
        wire,
        flip,
        phase: (phase != [C::ONE; 2]).then_some(phase),
    })
}

/// A reversible address map with one complex phase per output.
/// This is separate from the phase-free [super::TerminalBasisRemap].
pub struct TerminalMonomialRemap {
    width: usize,
    depth: usize,
    actions: Vec<Action>,
}
impl TerminalMonomialRemap {
    pub fn source_depth(&self) -> usize {
        self.depth
    }
    fn walk<A: Address>(&self, mut a: A) -> (A, C) {
        let mut p = C::ONE;
        for action in &self.actions {
            match *action {
                Action::Swap(l, r) => {
                    if a.get(l) != a.get(r) {
                        a.toggle(l);
                        a.toggle(r);
                    }
                }
                Action::Target {
                    controls: [c, d],
                    wire,
                    flip,
                    phase,
                } => {
                    if c.is_some_and(|q| !a.get(q)) || d.is_some_and(|q| !a.get(q)) {
                        continue;
                    }
                    if let Some(f) = phase {
                        p *= f[usize::from(a.get(wire))];
                    }
                    if flip {
                        a.toggle(wire);
                    }
                }
            }
        }
        (a, p)
    }

    /// Return the source address and phase to multiply its amplitude by,
    /// or None if the requested output is outside the register.
    pub fn source_index_and_phase(&self, address: &B) -> Option<(B, C)> {
        if address.bits() > self.width as u64 {
            return None;
        }
        if self.width <= 128 {
            let (a, p) = self.walk(u128::try_from(address).unwrap());
            Some((B::from(a), p))
        } else {
            Some(self.walk(address.clone()))
        }
    }
}

struct Product(Vec<[C; 2]>);
impl Product {
    fn build(c: &Circuit, d: usize) -> Option<Self> {
        if c.validate_compact_input("Terminal product").is_err() {
            return None;
        }
        // Check the structural condition before allocating one pair per wire.
        if !c.steps[..d]
            .iter()
            .flatten()
            .all(|op| op.qubits.len() == 1 && matrix(op).is_some())
        {
            return None;
        }
        let mut pairs = (0..c.num_qubits)
            .map(|i| {
                Wire::new(
                    c.initial_preps
                        .get(i)
                        .cloned()
                        .flatten()
                        .unwrap_or(QubitPrep::Zero),
                )
                .amplitudes
            })
            .collect::<Vec<_>>();
        c.visit_compact_operations(d, "Terminal product", |op| {
            super::gate_parameter(op, &c.registry)?;
            let m = matrix(op).unwrap();
            let pair = &mut pairs[op.qubits[0] as usize];
            let [a, b] = *pair;
            *pair = [m[0] * a + m[1] * b, m[2] * a + m[3] * b];
            Ok(())
        })
        .ok()?;
        Some(Self(pairs))
    }
    fn value<A: Address>(&self, (a, phase): (A, C)) -> C {
        let mut v = C::ONE;
        for (i, p) in self.0.iter().enumerate() {
            v *= p[usize::from(a.get(i as u32))];
        }
        v * phase
    }
    fn batch(&self, map: &TerminalMonomialRemap, addresses: &[B]) -> AmplitudeBatch {
        if let Some(values) = tables::evaluate(self, map, addresses) {
            return AmplitudeBatch::new(AmplitudeBatchMethod::TerminalMonomial, values);
        }
        let values = addresses
            .iter()
            .map(|a| {
                if map.width <= 128 {
                    self.value(map.walk(u128::try_from(a).unwrap()))
                } else {
                    self.value(map.walk(a.clone()))
                }
            })
            .collect();
        AmplitudeBatch::new(AmplitudeBatchMethod::TerminalMonomial, values)
    }
}

impl Circuit {
    /// Find the longest suffix of complete columns consisting of built-in
    /// X, Y, Z, Rz, ZPow, SWAP, CX, CY, CZ, CRz, CZPow, CCNOT, CCZ and
    /// CCZPow operations. A mixed column, explicit matrix or unrecognized
    /// operation stays in the source prefix. Validate operands of peeled gates.
    pub fn terminal_monomial_remap(
        &self,
        depth: usize,
    ) -> Result<TerminalMonomialRemap, ValidationError> {
        let mut depth = depth.min(self.steps.len());
        let mut actions = Vec::new();
        let mut used = HashSet::new();
        'columns: while depth != 0 {
            let column = &self.steps[depth - 1];
            let start = actions.len();
            for op in column {
                if let Some(action) = compile(op) {
                    actions.push(action);
                } else {
                    actions.truncate(start);
                    break 'columns;
                }
            }
            used.clear();
            for (op_index, op) in column.iter().enumerate() {
                let err = |message| ValidationError {
                    step: depth - 1,
                    op_index,
                    message,
                };
                super::gate_parameter(op, &self.registry).map_err(err)?;
                for &q in &op.qubits {
                    if q as usize >= self.num_qubits || !used.insert(q) {
                        return Err(err(format!(
                            "Invalid or repeated wire {q} in terminal column."
                        )));
                    }
                }
            }
            depth -= 1;
        }
        Ok(TerminalMonomialRemap {
            width: self.num_qubits,
            depth,
            actions,
        })
    }

    /// Opt-in amplitude batch through a phase-bearing terminal permutation.
    /// Uses ideal f64 built-in coefficients at stored parameters. A prefix
    /// of supported local gates uses a product of independent wire pairs.
    /// Other prefixes use the ordinary amplitude batch planner. Sampling and
    /// stepping keep their authored circuit. Cost grows with query count.
    pub fn amplitudes_monomial_prefix(
        &self,
        depth: usize,
        addresses: &[B],
    ) -> Result<AmplitudeBatch, ValidationError> {
        if addresses.is_empty() {
            return self.amplitudes_prefix(depth, addresses);
        }
        let map = self.terminal_monomial_remap(depth)?;
        if map.actions.is_empty() {
            return self.amplitudes_prefix(depth, addresses);
        }
        if let Some(i) = addresses
            .iter()
            .position(|a| a.bits() > self.num_qubits as u64)
        {
            return Err(ValidationError {
                step: map.depth,
                op_index: 0,
                message: format!(
                    "Amplitude query {i} is outside the {}-qubit register.",
                    self.num_qubits
                ),
            });
        }
        if let Some(p) = Product::build(self, map.depth) {
            return Ok(p.batch(&map, addresses));
        }
        let (sources, phases): (Vec<_>, Vec<_>) = addresses
            .iter()
            .map(|a| map.source_index_and_phase(a).unwrap())
            .unzip();
        let batch = self.amplitudes_prefix(map.depth, &sources)?;
        let values = batch
            .amplitudes()
            .iter()
            .zip(phases)
            .map(|(a, p)| a * p)
            .collect();
        Ok(AmplitudeBatch::new(
            AmplitudeBatchMethod::TerminalMonomial,
            values,
        ))
    }
}

/// Prefer the bounded parity tables only for a product prefix and affine
/// suffix after earlier specialized batch routes have declined. Require a
/// multi-wire action so straightforward product reads keep their solver.
pub(super) fn try_product(c: &Circuit, depth: usize, addresses: &[B]) -> Option<AmplitudeBatch> {
    if c.num_qubits > 64 || (addresses.len() as u128) > 1u128 << c.num_qubits {
        return None;
    }
    let map = c.terminal_monomial_remap(depth).ok()?;
    if !map.actions.iter().any(|a| {
        matches!(
            a,
            Action::Target {
                controls: [Some(_), _],
                ..
            }
        )
    }) || map.actions.iter().any(|a| {
        matches!(
            a,
            Action::Target {
                controls: [_, Some(_)],
                flip: true,
                ..
            }
        )
    }) {
        return None;
    }
    Some(Product::build(c, map.depth)?.batch(&map, addresses))
}
