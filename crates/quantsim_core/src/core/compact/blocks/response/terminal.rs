//! Recover the incoming amplitudes from a complete group of nominal outputs.
//! Gates on disjoint wires commute past the local replacement window.
use super::*;
use crate::types::Gate;
use nalgebra::DMatrix;
use std::collections::HashMap;

pub(super) fn prepare(
    circuit: &Circuit,
    depth: usize,
    window: &Range<usize>,
    wires: &[u32],
    addresses: &[BasisIndex],
    mask: u128,
) -> Option<LocalAmplitudeResponse> {
    if circuit.steps[window.end..depth]
        .iter()
        .flatten()
        .any(|op| op.qubits.iter().any(|q| wires.contains(q)))
    {
        return None;
    }
    let dim = 1usize << wires.len();
    let keys: Vec<u128> = addresses
        .iter()
        .map(u128::try_from)
        .collect::<Result<_, _>>()
        .ok()?;
    let lookup: HashMap<_, _> = keys.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let patterns: Vec<u128> = (0..dim)
        .map(|i| {
            wires
                .iter()
                .enumerate()
                .fold(0, |v, (j, &q)| v | ((((i >> j) & 1) as u128) << q))
        })
        .collect();
    if keys.iter().any(|word| {
        patterns
            .iter()
            .any(|p| !lookup.contains_key(&((word & !mask) | p)))
    }) {
        return None;
    }
    let mut local = DMatrix::<Complex64>::identity(dim, dim);
    for op in circuit.steps[window.clone()].iter().flatten() {
        if !op.qubits.iter().any(|q| wires.contains(q)) {
            continue;
        }
        if op.matrix.is_some() {
            return None;
        }
        let mut apply = |rows: &[usize], get: &dyn Fn(usize, usize) -> Complex64| {
            // rows contains offsets in the gate's authored (big-endian) operand order.
            let active = *rows.last().unwrap();
            for fixed in (0..dim).filter(|r| r & active == 0) {
                for column in 0..dim {
                    let mut previous = [Complex64::ZERO; 4];
                    for (j, &row) in rows.iter().enumerate() {
                        previous[j] = local[(fixed | row, column)];
                    }
                    for (j, &row) in rows.iter().enumerate() {
                        local[(fixed | row, column)] =
                            (0..rows.len()).map(|i| get(j, i) * previous[i]).sum();
                    }
                }
            }
        };
        let bit = |q: &u32| wires.iter().position(|w| w == q).map(|i| 1usize << i);
        match op.qubits.as_slice() {
            [q] => {
                let a = bit(q)?;
                let m = network::one_wire(circuit, op)?;
                apply(&[0, a], &|i, j| m[(i, j)]);
            }
            [a, b] if a != b => {
                let (a, b) = (bit(a)?, bit(b)?);
                if op.id == Gate::SWAP && op.params.is_empty() {
                    for i in (0..dim).filter(|i| i & a != 0 && i & b == 0) {
                        local.swap_rows(i, i ^ a ^ b);
                    }
                } else {
                    let m = network::two_wire(circuit, op)?;
                    apply(&[0, b, a, a | b], &|i, j| m[(i, j)]);
                }
            }
            _ => return None,
        }
    }
    let inverse = local.try_inverse()?;
    let inv_norm = inverse.norm();
    if !inv_norm.is_finite() || inv_norm > 2. * (dim as f64).sqrt() {
        return None;
    }
    let nominal = circuit.amplitudes_prefix(depth, addresses).ok()?;
    let mut coefficients = vec![Complex64::ZERO; dim * dim * keys.len()];
    for (&word, table) in keys.iter().zip(coefficients.chunks_exact_mut(dim * dim)) {
        let row = patterns.iter().position(|p| *p == word & mask)?;
        let fixed = word & !mask;
        for i in 0..dim {
            table[row * dim + i] = patterns
                .iter()
                .enumerate()
                .map(|(j, &p)| inverse[(i, j)] * nominal.amplitudes()[lookup[&(fixed | p)]])
                .sum();
        }
    }
    Some(LocalAmplitudeResponse {
        dimension: dim,
        coefficients,
    })
}
