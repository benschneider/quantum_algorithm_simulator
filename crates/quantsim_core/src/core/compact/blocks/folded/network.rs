//! Fold the amplitude network of a backward cone against its complex conjugate.
use super::super::{network, Circuit, Complex64, Leaf, MAX_LEAVES};
use crate::types::Gate;
use std::collections::{BTreeMap, BTreeSet};

/// Keep the forward compiler's gate simplifications and authored operand order.
/// The caller has validated the entire prefix via TemporalMarginalSearch.
/// Local wires start with the requested outputs in caller order.
pub(super) fn compile(
    circuit: &Circuit,
    depth: usize,
    outputs: &[usize],
    workspace_limit: u64,
) -> Option<(Vec<Leaf>, u64, u64)> {
    let columns = circuit.steps.get(..depth)?;
    if !(1..=2).contains(&outputs.len())
        || outputs.iter().any(|&q| q >= circuit.num_qubits)
        || outputs.len() == 2 && outputs[0] == outputs[1]
    {
        return None;
    }
    // Map the physical wire at the current time to its wire in the reduced
    // circuit. Across a SWAP the local wire follows the state carrying it.
    let mut active: BTreeMap<_, _> = outputs
        .iter()
        .enumerate()
        .map(|(i, &q)| (q, i as u32))
        .collect();
    let mut steps = Vec::new();
    let mut interactions = 0;
    let mut work = 32 * outputs.len() as u64;
    for col in columns.iter().rev() {
        let mut layer = Vec::new();
        for op in col {
            if op
                .qubits
                .iter()
                .any(|&q| active.contains_key(&(q as usize)))
            {
                if op.qubits.len() > 2 {
                    return None;
                }
                if op.id == Gate::SWAP && op.matrix.is_none() && op.params.is_empty() {
                    let &[a, b] = op.qubits.as_slice() else {
                        return None;
                    };
                    let left = active.remove(&(a as usize));
                    let right = active.remove(&(b as usize));
                    if let Some(local) = left {
                        active.insert(b as usize, local);
                    }
                    if let Some(local) = right {
                        active.insert(a as usize, local);
                    }
                    work += 1;
                    continue;
                }
                // Local gate fusion is a 2x2 multiplication. A two-wire tensor
                // includes a Kronecker product, a 4x4 multiplication, and the bra.
                work += if op.qubits.len() == 2 { 96 } else { 8 };
                interactions += usize::from(op.qubits.len() == 2);
                if 2 * interactions + outputs.len() > MAX_LEAVES {
                    return None;
                }
                let mut local = op.clone();
                for q in &mut local.qubits {
                    let next = active.len() as u32;
                    *q = *active.entry(*q as usize).or_insert(next);
                }
                if active.len() > u128::BITS as usize {
                    return None;
                }
                layer.push(local);
            }
        }
        if !layer.is_empty() {
            steps.push(layer);
        }
    }
    // Bound numerical storage before compiling: ket/bra rank-four leaves,
    // pending local matrices and terminal rows, detectors, and gate temporaries.
    let entries = 32 * interactions
        + 8 * active.len()
        + 8 * outputs.len()
        + if interactions > 0 { 96 } else { 12 };
    let build_bytes = entries as u64 * size_of::<Complex64>() as u64;
    if build_bytes > workspace_limit {
        return None;
    }
    let mut local = Circuit::new(active.len());
    for (physical, q) in active {
        local.initial_preps[q as usize] = circuit.initial_preps.get(physical).copied().flatten();
    }
    steps.reverse();
    local.steps = steps;
    let mut ket = network::compile_skipping(&local, local.steps.len(), &mut Vec::new(), None)?;
    let ends = ket.split_off(ket.len().checked_sub(local.num_qubits)?);
    let mut traced = BTreeSet::new();
    let mut folded = Vec::with_capacity(2 * ket.len() + outputs.len());
    for (q, end) in ends.into_iter().enumerate() {
        if q < outputs.len() {
            folded.push(detector(&end, q, outputs.len()));
        } else {
            // Sum over this wire's output. Its final local unitary cancels;
            // connect the last ket edge directly to the corresponding bra edge.
            traced.extend(end.axes);
        }
    }
    for mut leaf in ket {
        let bra = Leaf {
            axes: leaf
                .axes
                .iter()
                .map(|e| 2 * e + usize::from(!traced.contains(e)))
                .collect(),
            mask: 0,
            values: leaf.values.iter().map(|z| z.conj()).collect(),
        };
        for e in &mut leaf.axes {
            *e *= 2;
        }
        folded.push(leaf);
        folded.push(bra);
    }
    Some((folded, build_bytes, work))
}

// For each query select P(1) on its own wire and I on its partner. The output
// row is in the ket axis, bra axis order used by the scalar block contractions.
fn detector(end: &Leaf, target: usize, count: usize) -> Leaf {
    let columns = 1 << end.axes.len();
    let mut values = Vec::with_capacity(count * columns * columns);
    for selected in 0..count {
        for ket in 0..columns {
            for bra in 0..columns {
                let mut v = end.values[columns + ket] * end.values[columns + bra].conj();
                if selected != target {
                    v += end.values[ket] * end.values[bra].conj();
                }
                values.push(v);
            }
        }
    }
    Leaf {
        axes: end.axes.iter().flat_map(|e| [2 * e, 2 * e + 1]).collect(),
        mask: u128::from(count == 2),
        values,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Gate, Operation, QubitPrep};

    fn enumerate(leaves: &[Leaf], address: u128) -> Complex64 {
        let labels: BTreeSet<_> = leaves.iter().flat_map(|l| l.axes.iter().copied()).collect();
        let labels: Vec<_> = labels.into_iter().collect();
        for &label in &labels {
            let uses = leaves.iter().filter(|l| l.axes.contains(&label)).count();
            assert_eq!(uses, 2, "open or hyperedge {label}");
        }
        (0..1usize << labels.len())
            .map(|bits| {
                leaves
                    .iter()
                    .map(|l| {
                        let index = l.axes.iter().fold(0, |index, label| {
                            2 * index + (bits >> labels.binary_search(label).unwrap() & 1)
                        });
                        l.row(address)[index]
                    })
                    .product::<Complex64>()
            })
            .sum()
    }

    #[test]
    fn swap_tour_follows_the_input_through_more_than_128_physical_wires() {
        let mut c = Circuit::new(160);
        c.initial_preps[0] = Some(QubitPrep::One);
        c.initial_preps[159] = Some(QubitPrep::Plus);
        for q in 0..159 {
            c.steps
                .push(vec![Operation::new(Gate::SWAP, vec![q, q + 1], vec![])]);
        }
        let search = crate::core::temporal_marginal::TemporalMarginalSearch::new(&c, 159).unwrap();
        for (outputs, expected) in [
            (vec![159], vec![1.0]),
            (vec![159, 158], vec![1.0, 0.5]),
            (vec![158, 159], vec![0.5, 1.0]),
        ] {
            let plan = search
                .folded(&outputs, 1024, 4096)
                .expect("track the SWAP carrier");
            for (actual, expected) in plan.probabilities_one().into_iter().zip(expected) {
                assert!((actual - expected).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn swap_inside_an_entangled_cone_and_an_edited_gate_match_dense() {
        let mut c = Circuit::new(4);
        c.initial_preps[3] = Some(QubitPrep::One);
        for (gate, wires, angles) in [
            (Gate::Ry, vec![1], vec![0.73]),
            (Gate::CX, vec![1, 0], vec![]),
            (Gate::SWAP, vec![0, 3], vec![]),
            (Gate::CX, vec![3, 2], vec![]),
            (Gate::Rx, vec![2], vec![0.38]),
            (Gate::SWAP, vec![2, 3], vec![]),
        ] {
            c.steps.push(vec![Operation::new(gate, wires, angles)]);
        }
        // Replacing the first permutation by a directed CX changes the
        // readout on q0. The edited gate has to stay in the contraction.
        let mut first = Vec::new();
        for gate in [Gate::SWAP, Gate::CX] {
            c.steps[2][0].id = gate;
            let dense = c.run(&Default::default()).final_probabilities;
            let search =
                crate::core::temporal_marginal::TemporalMarginalSearch::new(&c, 6).unwrap();
            for outputs in [[0, 2], [3, 1], [2, 3], [3, 2]] {
                let actual = search
                    .folded(&outputs, 1 << 20, 1 << 20)
                    .unwrap()
                    .probabilities_one();
                for (&q, p) in outputs.iter().zip(actual) {
                    let expected: f64 = dense
                        .iter()
                        .enumerate()
                        .filter(|(x, _)| x & (1 << q) != 0)
                        .map(|(_, p)| f64::from(*p))
                        .sum();
                    assert!((p - expected).abs() < 5e-7);
                    if q == 0 {
                        first.push(p);
                    }
                }
            }
        }
        assert!((first[0] - first[1]).abs() > 0.5);
    }

    #[test]
    fn folded_projectors_match_dense_on_ordered_pairs_and_spectators() {
        let mut c = Circuit::new(4);
        c.initial_preps[0] = Some(QubitPrep::Minus);
        c.initial_preps[2] = Some(QubitPrep::One);
        for (gate, q, p) in [
            (Gate::Ry, vec![2], vec![0.37]),
            (Gate::FSim, vec![2, 1], vec![0.71, -0.29]),
            (Gate::CX, vec![1, 0], vec![]),
            (Gate::Ry, vec![0], vec![0.88]),
            (Gate::Rx, vec![1], vec![0.19]),
            (Gate::Rz, vec![1], vec![-0.27]),
            (Gate::SWAP, vec![2, 3], vec![]),
        ] {
            c.steps.push(vec![Operation::new(gate, q, p)]);
        }
        let dense = c.run(&Default::default()).final_probabilities;
        for outputs in [vec![3, 0], vec![0, 3], vec![1], vec![2, 1]] {
            let (graph, _, _) = compile(&c, c.steps.len(), &outputs, 1 << 20).unwrap();
            for (i, q) in outputs.into_iter().enumerate() {
                let expected: f64 = dense
                    .iter()
                    .enumerate()
                    .filter(|(x, _)| x & (1 << q) != 0)
                    .map(|(_, p)| f64::from(*p))
                    .sum();
                let actual = enumerate(&graph, i as u128);
                assert!(actual.im.abs() < 1e-12 && (actual.re - expected).abs() < 5e-7);
            }
        }
    }

    #[test]
    fn local_cone_works_on_wide_labels_and_obeys_its_build_budget() {
        let mut c = Circuit::new(200);
        c.initial_preps[190] = Some(QubitPrep::One);
        c.steps
            .push(vec![Operation::new(Gate::H, vec![152], vec![])]);
        let (graph, _, _) = compile(&c, 1, &[190, 152], 4096).unwrap();
        assert_eq!(graph.len(), 2);
        assert!((enumerate(&graph, 0).re - 1.).abs() < 1e-15);
        assert!((enumerate(&graph, 1).re - 0.5).abs() < 1e-15);
        assert!(compile(&c, 1, &[190, 190], 4096).is_none());
        assert!(compile(&c, 1, &[190], 1).is_none());
        let theta = 0.43_f32;
        c.steps.push(vec![Operation::new(
            Gate::FSim,
            vec![190, 152],
            vec![theta, -0.21],
        )]);
        let (graph, _, _) = compile(&c, 2, &[190, 152], 4096).unwrap();
        let (s, k) = f64::from(theta).sin_cos();
        assert!((enumerate(&graph, 0).re - (1. + k * k) / 2.).abs() < 1e-14);
        assert!((enumerate(&graph, 1).re - (1. + s * s) / 2.).abs() < 1e-14);
        c.steps
            .push(vec![Operation::new(Gate::Rx, vec![4], vec![])]);
        assert!(crate::core::temporal_marginal::TemporalMarginalSearch::new(&c, 3).is_none());
    }
}
