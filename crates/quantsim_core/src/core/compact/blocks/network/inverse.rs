//! Remove inverse pairs that are adjacent on every operand of a closed prefix.
use super::{Circuit, Gate, Operation, Param, MAX_LEAVES};

fn inverses(a: &Operation, b: &Operation) -> bool {
    if a.id != b.id || a.qubits != b.qubits || a.matrix.is_some() || b.matrix.is_some() {
        return false;
    }
    let opposite = |x: f32, y: f32| x.is_finite() && x == -y;
    use Param::Scalar as S;
    match (
        a.qubits.len(),
        &a.id,
        a.params.as_slice(),
        b.params.as_slice(),
    ) {
        (1, Gate::H | Gate::X | Gate::Y | Gate::Z, [], [])
        | (2, Gate::CX | Gate::CY | Gate::CZ | Gate::SWAP, [], []) => true,
        (
            1,
            Gate::Rx | Gate::Ry | Gate::Rz | Gate::XPow | Gate::YPow | Gate::ZPow,
            [S(x)],
            [S(y)],
        )
        | (2, Gate::CXPow | Gate::CYPow | Gate::CZPow | Gate::CRz, [S(x)], [S(y)]) => {
            opposite(*x, *y)
        }
        (2, Gate::FSim, [S(x), S(p)], [S(y), S(q)]) => opposite(*x, *y) && opposite(*p, *q),
        (1, Gate::PhasedXPow, [S(p), S(x)], [S(q), S(y)]) => {
            p.is_finite() && p == q && opposite(*x, *y)
        }
        _ => false,
    }
}

// The compiler already drops identity fSims. They must also be transparent
// to the adjacency check even when a different gate lies underneath.
fn identity(op: &Operation) -> bool {
    matches!(
        (&op.id, op.qubits.len(), op.params.as_slice(), &op.matrix),
        (Gate::FSim, 2, [Param::Scalar(0.), Param::Scalar(0.)], None)
    )
}

pub(super) fn cancelled(circuit: &Circuit, depth: usize) -> Vec<(usize, usize)> {
    let mut skipped = Vec::new();
    let Some(steps) = circuit.steps.get(..depth) else {
        return skipped;
    };
    if circuit.num_qubits > 128 || circuit.initial_state.is_some() {
        return skipped;
    }
    let mut stacks = vec![Vec::<(usize, usize)>::new(); circuit.num_qubits];
    let mut interactions = false;
    let mut count = 0;
    for (step, col) in steps.iter().enumerate() {
        count += col.len();
        // Bound scratch space independently of the length of a pasted circuit.
        if count > 8 * MAX_LEAVES {
            return Vec::new();
        }
        for (idx, op) in col.iter().enumerate() {
            let ws = op.qubits.as_slice();
            if ws.is_empty()
                || ws.len() > 2
                || ws.iter().any(|&w| w as usize >= stacks.len())
                || (ws.len() == 2 && ws[0] == ws[1])
            {
                return Vec::new();
            }
            if identity(op) {
                skipped.push((step, idx));
                continue;
            }
            if let Some(&(s, i)) = stacks[ws[0] as usize].last() {
                if ws
                    .iter()
                    .skip(1)
                    .all(|&w| stacks[w as usize].last() == Some(&(s, i)))
                    && inverses(op, &steps[s][i])
                {
                    for &w in ws {
                        stacks[w as usize].pop();
                    }
                    skipped.extend([(s, i), (step, idx)]);
                    interactions |= ws.len() == 2;
                    continue;
                }
            }
            for &w in ws {
                stacks[w as usize].push((step, idx));
            }
        }
    }
    if !interactions {
        return Vec::new();
    }
    skipped.sort_unstable_by(|a, b| b.cmp(a));
    skipped
}

#[cfg(test)]
mod tests {
    use super::super::{compile, compile_skipping, tests::amplitude};
    use super::*;
    use crate::types::QubitPrep;

    fn op(id: Gate, ws: &[u32], params: &[f32]) -> Operation {
        Operation::new(id, ws.to_vec(), params.to_vec())
    }

    #[test]
    fn cancels_nested_echo_only_on_completed_prefix() {
        let mut c = Circuit::new(3);
        c.initial_preps = vec![Some(QubitPrep::Plus); 3];
        c.steps = vec![
            vec![op(Gate::FSim, &[2, 0], &[0.71, -0.32])],
            vec![
                op(Gate::PhasedXPow, &[2], &[0.29, -0.63]),
                op(Gate::Ry, &[1], &[0.43]),
            ],
            vec![op(Gate::FSim, &[1, 2], &[0., 0.])],
            vec![op(Gate::PhasedXPow, &[2], &[0.29, 0.63])],
            vec![op(Gate::FSim, &[2, 0], &[-0.71, 0.32])],
        ];
        assert!(cancelled(&c, 4).is_empty());
        assert_eq!(cancelled(&c, 5).len(), 5);
        for depth in 0..=5 {
            let reduced = compile(&c, depth).unwrap();
            let original = compile_skipping(&c, depth, &mut vec![], None).unwrap();
            if depth == 5 {
                assert!(reduced.len() < original.len());
            }
            for x in 0..8 {
                assert!((amplitude(&reduced, x) - amplitude(&original, x)).norm() < 2e-15);
            }
        }
        c.steps[3][0].params[0] = Param::Scalar(0.29001);
        assert!(cancelled(&c, 5).is_empty());
    }

    #[test]
    fn recognized_inverse_families_preserve_global_phase() {
        use super::super::{one_wire, two_wire, One, Two};
        let c = Circuit::new(2);
        for gate in [
            Gate::H,
            Gate::X,
            Gate::Y,
            Gate::Z,
            Gate::Rx,
            Gate::Ry,
            Gate::Rz,
            Gate::XPow,
            Gate::YPow,
            Gate::ZPow,
            Gate::PhasedXPow,
        ] {
            let (p, inv) = match gate {
                Gate::H | Gate::X | Gate::Y | Gate::Z => (vec![], vec![]),
                Gate::PhasedXPow => (vec![0.83, 0.41], vec![0.83, -0.41]),
                _ => (vec![0.41], vec![-0.41]),
            };
            let a = op(gate.clone(), &[0], &p);
            let b = op(gate, &[0], &inv);
            assert!(inverses(&a, &b));
            assert!(
                (one_wire(&c, &b).unwrap() * one_wire(&c, &a).unwrap() - One::identity()).norm()
                    < 1e-14
            );
        }
        for gate in [
            Gate::CX,
            Gate::CY,
            Gate::CZ,
            Gate::CXPow,
            Gate::CYPow,
            Gate::CZPow,
            Gate::CRz,
            Gate::FSim,
        ] {
            let p = match gate {
                Gate::CX | Gate::CY | Gate::CZ => vec![],
                Gate::FSim => vec![0.83, 0.41],
                _ => vec![0.41],
            };
            let inv: Vec<_> = p.iter().map(|a| -a).collect();
            let a = op(gate.clone(), &[1, 0], &p);
            let b = op(gate, &[1, 0], &inv);
            assert!(inverses(&a, &b));
            assert!(
                (two_wire(&c, &b).unwrap() * two_wire(&c, &a).unwrap() - Two::identity()).norm()
                    < 1e-14
            );
        }
        let invalid = op(Gate::FSim, &[0, 1], &[f32::INFINITY, 0.0]);
        assert!(!inverses(
            &invalid,
            &op(Gate::FSim, &[0, 1], &[f32::NEG_INFINITY, 0.0])
        ));
    }

    #[test]
    #[ignore = "report contraction network size without contracting the chip"]
    fn calibrated_network_sizes() {
        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        for depth in [28, 44, 52, 53, 81] {
            let old = compile_skipping(&circuit, depth, &mut vec![], None).unwrap();
            let leaves = compile(&circuit, depth).unwrap();
            println!(
                "step {depth}: {} gates omitted, {} -> {} tensors",
                cancelled(&circuit, depth).len(),
                old.len(),
                leaves.len()
            );
        }
    }

    #[test]
    fn respects_gate_direction_overrides_and_invalid_columns() {
        let mut c = Circuit::new(2);
        c.steps = vec![
            vec![op(Gate::CX, &[0, 1], &[])],
            vec![op(Gate::CX, &[1, 0], &[])],
        ];
        assert!(cancelled(&c, 2).is_empty());
        c.steps[1][0] = c.steps[0][0].clone();
        assert_eq!(cancelled(&c, 2).len(), 2);
        c.steps[1][0].matrix = Some(Box::new(c.registry.eval(&Gate::CZ, &[], &[0, 1]).unwrap()));
        assert!(cancelled(&c, 2).is_empty());
        assert!(compile(&c, 2).is_none());
        c.steps = vec![vec![op(Gate::CX, &[0, 1], &[]), op(Gate::CX, &[0, 1], &[])]];
        assert!(compile(&c, 1).is_none());
    }
}
