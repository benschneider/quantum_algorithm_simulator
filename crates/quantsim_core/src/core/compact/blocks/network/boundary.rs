//! Pull basis bras through gates when every requested output row selects one input.
//! A mixing gate closes only the wires it touches.
use super::*;

struct Row {
    input: usize,
    factor: Complex64,
}

// A gate can mix some outputs while fixing others. Inspect exact nonzeros
// of each row independently, including its forward complex coefficient.
fn rows<const N: usize>(get: impl Fn(usize, usize) -> Complex64) -> [Option<Row>; N] {
    std::array::from_fn(|r| {
        let mut row = None;
        for c in 0..N {
            let factor = get(r, c);
            if factor != Complex64::ZERO {
                if row.is_some() || !factor.re.is_finite() || !factor.im.is_finite() {
                    return None;
                }
                row = Some(Row { input: c, factor });
            }
        }
        row
    })
}

pub(in super::super) struct Boundary {
    pub leaves: Vec<Leaf>,
    pub addresses: Vec<u128>,
    pub factors: Vec<Complex64>,
}

// Called only after compile has validated the entire prefix.
pub(in super::super) fn peel(
    circuit: &Circuit,
    depth: usize,
    addresses: &[u128],
) -> Option<Boundary> {
    let mut closed = 0u128;
    let mut removed = Vec::new();
    let mut addresses = addresses.to_vec();
    let mut factors = vec![Complex64::ONE; addresses.len()];
    let mut interactions = 0;
    // Reverse indices are consumed from the end during forward compilation.
    for (step, col) in circuit.steps[..depth].iter().enumerate().rev() {
        for (idx, op) in col.iter().enumerate().rev() {
            let (high, low) = match *op.qubits.as_slice() {
                [q] => (0, 1u128 << q),
                [a, b] => (1u128 << a, 1u128 << b),
                _ => return None,
            };
            let mask = high | low;
            if mask & closed == 0 {
                let mapping = if high == 0 {
                    let m = one_wire(circuit, op)?;
                    let [zero, one] = rows::<2>(|r, c| m[(r, c)]);
                    [zero, one, None, None]
                } else if op.id == Gate::SWAP {
                    rows::<4>(|r, c| {
                        if (r / 2 + 2 * (r % 2)) == c {
                            Complex64::ONE
                        } else {
                            Complex64::ZERO
                        }
                    })
                } else {
                    let m = two_wire(circuit, op)?;
                    rows::<4>(|r, c| m[(r, c)])
                };
                let row_index =
                    |a: u128| 2 * usize::from(a & high != 0) + usize::from(a & low != 0);
                let used_rows = &mapping[..if high == 0 { 2 } else { 4 }];
                if used_rows.iter().all(Option::is_some)
                    || (used_rows.iter().any(Option::is_some)
                        && addresses.iter().all(|&a| mapping[row_index(a)].is_some()))
                {
                    if removed.len() == MAX_LEAVES {
                        return None;
                    }
                    removed.push((step, idx));
                    for (a, f) in addresses.iter_mut().zip(&mut factors) {
                        let row = mapping[row_index(*a)].as_ref().unwrap();
                        *a = (*a & !mask)
                            | if row.input & 2 != 0 { high } else { 0 }
                            | if row.input & 1 != 0 { low } else { 0 };
                        *f *= row.factor;
                    }
                    interactions += usize::from(high != 0 && op.id != Gate::SWAP);
                    continue;
                }
            }
            closed |= mask;
        }
    }
    if interactions == 0 {
        return None;
    }
    let leaves = compile_skipping(circuit, depth, &mut removed, None)?;
    Some(Boundary {
        leaves,
        addresses,
        factors,
    })
}

#[cfg(test)]
mod tests {
    use super::super::tests::amplitude;
    use super::*;

    #[test]
    fn output_mapping_preserves_complex_amplitudes_at_each_prefix() {
        let mut circuit = Circuit::new(4);
        for q in 0..4 {
            circuit.steps.push(vec![Operation::new(
                Gate::Ry,
                vec![q],
                vec![0.43 + q as f32],
            )]);
        }
        let addresses: Vec<_> = (0..16).rev().chain([3, 3, 15, 0]).collect();
        let mut checked = 0;
        for (gate, qs, params) in [
            (Gate::CX, vec![3, 1], vec![]),
            (Gate::Ry, vec![1], vec![-0.7]),
            (Gate::CY, vec![1, 2], vec![]),
            (Gate::CZPow, vec![3, 2], vec![-0.42]),
            (Gate::SWAP, vec![1, 3], vec![]),
            (Gate::Rz, vec![2], vec![0.51]),
            (Gate::Y, vec![3], vec![]),
            (Gate::CRz, vec![2, 1], vec![0.31]),
        ] {
            circuit.steps.push(vec![
                Operation::new(gate, qs, params),
                Operation::new(Gate::H, vec![0], vec![]),
            ]);
            let depth = circuit.steps.len();
            let original = compile(&circuit, depth).unwrap();
            if let Some(b) = peel(&circuit, depth, &addresses) {
                checked += 1;
                assert!(b.leaves.len() < original.len());
                for (i, &addr) in addresses.iter().enumerate() {
                    let actual = amplitude(&b.leaves, b.addresses[i]) * b.factors[i];
                    assert!((actual - amplitude(&original, addr)).norm() < 2e-15);
                }
            }
        }
        assert_eq!(checked, 7);
    }

    #[test]
    fn selected_rows_follow_remapped_addresses_and_preserve_forward_phases() {
        let mut c = Circuit::new(3);
        c.steps = vec![
            (0..3)
                .map(|q| Operation::new(Gate::PhasedXPow, vec![q], vec![0.31, 0.45]))
                .collect(),
            vec![Operation::new(Gate::FSim, vec![2, 0], vec![0.73, 0.49])],
            vec![
                Operation::new(Gate::X, vec![0], vec![]),
                Operation::new(Gate::H, vec![1], vec![]),
            ],
        ];
        // X turns outputs 1 and 4 into the single-entry fSim rows 00 and 11.
        let queries = [1u128, 4, 6, 1];
        let b = peel(&c, 3, &queries).unwrap();
        assert_eq!(b.addresses, [0, 5, 7, 0]);
        assert_eq!(b.leaves.len(), 3);
        let dense = c.run_readout_prefix(3).final_state_vector.unwrap();
        for (i, &q) in queries.iter().enumerate() {
            let result = amplitude(&b.leaves, b.addresses[i]) * b.factors[i];
            assert!((result - widen(dense[q as usize])).norm() < 2e-7);
        }
        // One requested mixing row requires keeping the interaction for the batch.
        assert!(peel(&c, 3, &[1, 4, 0]).is_none());

        // The same rule applies to a controlled fractional rotation: when
        // its control is zero both target rows select a single input.
        c.steps[1][0] = Operation::new(Gate::CXPow, vec![2, 0], vec![0.73]);
        let b = peel(&c, 3, &[0, 1, 2]).unwrap();
        assert_eq!(b.leaves.len(), 3);
        let dense = c.run_readout_prefix(3).final_state_vector.unwrap();
        for (i, q) in [0, 1, 2].into_iter().enumerate() {
            assert!(
                (amplitude(&b.leaves, b.addresses[i]) * b.factors[i] - widen(dense[q])).norm()
                    < 2e-7
            );
        }
        assert!(peel(&c, 3, &[4]).is_none());
    }

    #[test]
    fn tiny_nonzero_entries_close_the_wire_and_its_dependencies() {
        let mut c = Circuit::new(128);
        c.steps = vec![
            vec![Operation::new(Gate::H, vec![127], vec![])],
            vec![Operation::new(Gate::CX, vec![127, 0], vec![])],
            vec![Operation::new(Gate::CX, vec![0, 5], vec![])],
            vec![Operation::new(Gate::Ry, vec![5], vec![f32::from_bits(1)])],
        ];
        assert!(peel(&c, 4, &[0]).is_none());
        let x = (1u128 << 127) | 1 | 32;
        assert_eq!(peel(&c, 3, &[x]).unwrap().addresses, [1u128 << 127]);
        c.steps[3][0] = Operation::new(Gate::Ry, vec![5], vec![0.0]);
        assert_eq!(peel(&c, 4, &[x]).unwrap().addresses, [1u128 << 127]);
    }
}
