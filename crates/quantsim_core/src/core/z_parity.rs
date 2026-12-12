//! Pull computational-basis parity observables backward through actual circuit gates.
use crate::core::types::{Gate, Operation, Param};

/// Effect of a validated primitive on a product of Z operators. Basis phases
/// commute with every such product, even when the phase entangles its targets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ZParityGate {
    Diagonal,
    Flip(u32),
    ControlledFlip(u32, u32),
    Swap(u32, u32),
    /// Only observables excluding this target are known to commute.
    Mix(u32),
    /// A partial excitation exchange preserves Z_a Z_b, but not Z_a alone.
    Exchange(u32, u32),
}

impl ZParityGate {
    /// Decode the built-in operation, declining matrix overrides, opaque
    /// evolutions, repeated operands, and malformed or nonfinite parameters.
    pub fn from_operation(op: &Operation) -> Option<Self> {
        if op.qubits.len() > 3
            || op.matrix.is_some()
            || op.evolution.is_some()
            || op
                .qubits
                .iter()
                .enumerate()
                .any(|(i, q)| op.qubits[..i].contains(q))
            || op.params.iter().any(|Param::Scalar(v)| !v.is_finite())
        {
            return None;
        }
        use Gate::*;
        Some(match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
            (X | Y, &[q], []) => Self::Flip(q),
            (CX | CY, &[c, t], []) => Self::ControlledFlip(c, t),
            (SWAP | MOVE | SYC, &[a, b], []) => Self::Swap(a, b),
            (Z | SqrtZ, [_], [])
            | (CZ, [_, _], [])
            | (CCZ, [_, _, _], [])
            | (Rz | ZPow, [_], [_])
            | (CRz | CZPow, [_, _], [_])
            | (CCZPow, [_, _, _], [_]) => Self::Diagonal,
            (H | SqrtX | SqrtY, &[q], []) => Self::Mix(q),
            (Rx | Ry, &[q], &[Param::Scalar(theta)]) => {
                if theta == 0. {
                    Self::Diagonal
                } else {
                    Self::Mix(q)
                }
            }
            (XPow | YPow, &[q], &[Param::Scalar(t)])
            | (PhasedXPow, &[q], &[_, Param::Scalar(t)]) => match t % 2. {
                0. => Self::Diagonal,
                1. | -1. => Self::Flip(q),
                _ => Self::Mix(q),
            },
            (CXPow | CYPow, &[c, q], &[Param::Scalar(t)]) => match t % 2. {
                0. => Self::Diagonal,
                1. | -1. => Self::ControlledFlip(c, q),
                _ => Self::Mix(q),
            },
            (CCNOT, &[_, _, q], []) => Self::Mix(q),
            (FSim, &[a, b], &[Param::Scalar(theta), _]) => {
                if theta == 0. {
                    Self::Diagonal
                } else {
                    Self::Exchange(a, b)
                }
            }
            _ => return None,
        })
    }
}

/// A signed product of Z operators. Storage depends on the number of operands
/// in the product, so physical wire labels need not be consecutive.
#[derive(Debug)]
pub struct SignedZParity {
    support: Vec<u32>,
    complemented: bool,
    limit: usize,
}

impl SignedZParity {
    pub fn single(wire: u32) -> Self {
        Self {
            support: vec![wire],
            complemented: false,
            limit: usize::MAX,
        }
    }

    /// Reserve the complete workspace up front. A pull requiring greater
    /// support returns false and leaves the observable unchanged.
    pub fn try_single_with_capacity(wire: u32, max_wires: usize) -> Option<Self> {
        if max_wires == 0 {
            return None;
        }
        let mut support = Vec::new();
        support.try_reserve_exact(max_wires).ok()?;
        support.push(wire);
        Some(Self {
            support,
            complemented: false,
            limit: max_wires,
        })
    }

    pub fn support(&self) -> &[u32] {
        &self.support
    }
    pub fn complemented(&self) -> bool {
        self.complemented
    }
    pub fn heap_bytes(&self) -> usize {
        self.support.capacity() * size_of::<u32>()
    }
    pub fn singleton(&self) -> Option<(u32, bool)> {
        match self.support.as_slice() {
            &[q] => Some((q, self.complemented)),
            _ => None,
        }
    }

    /// Conjugate by one primitive, traversing the circuit in reverse order.
    /// False means the caller needs another representation or more workspace.
    pub fn pull(&mut self, gate: ZParityGate) -> bool {
        match gate {
            ZParityGate::Diagonal => {}
            ZParityGate::Flip(q) => self.complemented ^= self.support.contains(&q),
            ZParityGate::ControlledFlip(c, t) => {
                if c == t {
                    return false;
                }
                if self.support.contains(&t) {
                    if let Some(i) = self.support.iter().position(|&q| q == c) {
                        self.support.swap_remove(i);
                    } else {
                        if self.support.len() == self.limit || self.support.try_reserve(1).is_err()
                        {
                            return false;
                        }
                        self.support.push(c);
                    }
                }
            }
            ZParityGate::Swap(a, b) => {
                if a == b {
                    return false;
                }
                for q in &mut self.support {
                    if *q == a {
                        *q = b;
                    } else if *q == b {
                        *q = a;
                    }
                }
            }
            ZParityGate::Mix(q) => return !self.support.contains(&q),
            ZParityGate::Exchange(a, b) => {
                return a != b && self.support.contains(&a) == self.support.contains(&b)
            }
        }
        true
    }

    pub fn pull_operation(&mut self, op: &Operation) -> bool {
        ZParityGate::from_operation(op).is_some_and(|gate| self.pull(gate))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{gates::registry::GateRegistry, types::GateMatrix};
    use nalgebra::{Complex, DMatrix};

    #[test]
    fn accepted_signed_products_match_registered_matrices() {
        use Gate::*;
        let registry = GateRegistry::default();
        // On every nonzero matrix entry, the output Z sign must agree with
        // the pulled-back input sign, including signed and multiwire rows.
        for (gate, n, params) in [
            (X, 1, vec![]),
            (Y, 1, vec![]),
            (Z, 1, vec![]),
            (H, 1, vec![]),
            (SqrtZ, 1, vec![]),
            (ZPow, 1, vec![1e-26]),
            (Rz, 1, vec![0.42]),
            (CX, 2, vec![]),
            (CY, 2, vec![]),
            (CZ, 2, vec![]),
            (SWAP, 2, vec![]),
            (SYC, 2, vec![]),
            (MOVE, 2, vec![]),
            (CRz, 2, vec![0.37]),
            (CZPow, 2, vec![-0.71]),
            (CCZPow, 3, vec![0.41]),
            (CCZ, 3, vec![]),
            (CCNOT, 3, vec![]),
            (FSim, 2, vec![0.4, -0.3]),
            (FSim, 2, vec![0., 0.43]),
            (XPow, 1, vec![1.]),
            (YPow, 1, vec![-1.]),
            (CXPow, 2, vec![1.]),
            (CYPow, 2, vec![0.5]),
            (PhasedXPow, 1, vec![0.23, 1.]),
        ] {
            let wires: Vec<u32> = (0..n).map(|i| 500 + i).collect();
            let op = Operation::new(gate.clone(), wires.clone(), params);
            let GateMatrix::BigEndian(m) = registry.eval(&gate, &op.params, &op.qubits).unwrap()
            else {
                panic!("expected big-endian builtin");
            };
            for mask in 1..1usize << n {
                let mut parity = SignedZParity {
                    support: wires
                        .iter()
                        .enumerate()
                        .filter_map(|(i, q)| (mask & (1 << (n - 1 - i as u32)) != 0).then_some(*q))
                        .collect(),
                    complemented: false,
                    limit: n as usize,
                };
                if !parity.pull_operation(&op) {
                    continue;
                }
                let before = parity
                    .support
                    .iter()
                    .fold(0usize, |a, q| a | (1 << (n - 1 - (q - 500))));
                for (r, row) in m.row_iter().enumerate() {
                    for (c, v) in row.iter().enumerate() {
                        if v.re == 0. && v.im == 0. {
                            continue;
                        }
                        assert_eq!(
                            (r & mask).count_ones() % 2,
                            ((c & before).count_ones() % 2) ^ u32::from(parity.complemented()),
                            "{gate:?} mask={mask}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn high_wire_labels_and_refusals_preserve_the_observable() {
        let mut p = SignedZParity::try_single_with_capacity(4_000_000_000, 2).unwrap();
        assert!(p.pull(ZParityGate::ControlledFlip(91, 4_000_000_000)));
        assert!(!p.pull(ZParityGate::ControlledFlip(7000, 91)));
        assert_eq!(p.support(), &[4_000_000_000, 91]);
        assert!(p.pull_operation(&Operation::new(
            Gate::CZPow,
            vec![91, 4_000_000_000],
            vec![1e-26]
        )));
        assert!(!p.pull_operation(&Operation::new(Gate::H, vec![91], vec![])));
        assert!(!p.pull_operation(&Operation::new(Gate::CX, vec![91, 91], vec![])));
        assert!(!p.pull_operation(&Operation::new(Gate::ZPow, vec![91], vec![f32::NAN])));
        let mut overridden = Operation::new(Gate::Z, vec![91], vec![]);
        overridden.matrix = Some(Box::new(GateMatrix::BigEndian(
            DMatrix::identity(2, 2) * Complex::new(1., 0.),
        )));
        assert!(!p.pull_operation(&overridden));
        assert!(p.pull(ZParityGate::ControlledFlip(91, 4_000_000_000)));
        assert!(p.pull(ZParityGate::Flip(4_000_000_000)));
        assert_eq!(p.singleton(), Some((4_000_000_000, true)));
    }
}
