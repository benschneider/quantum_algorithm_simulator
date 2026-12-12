//! Fold the amplitude network of a backward cone against its complex conjugate.
use super::super::{network, Circuit, Complex64, Leaf, MAX_LEAVES};
use crate::types::{Gate, QubitPrep};
use std::collections::BTreeMap;

/// Keep the forward compiler's gate simplifications and authored operand order.
/// The caller has validated the entire prefix via TemporalMarginalSearch.
/// Local wires start with the requested outputs in caller order.
#[cfg(test)]
fn compile(
    circuit: &Circuit,
    depth: usize,
    outputs: &[usize],
    workspace_limit: u64,
) -> Option<(Vec<Leaf>, u64, u64)> {
    let (mut work, mut peak) = (0, 0);
    let leaves = attempt(
        circuit,
        depth,
        outputs,
        workspace_limit,
        u64::MAX,
        Charge::PlanningAndNumerical,
        &mut work,
        &mut peak,
    )?;
    Some((leaves, peak, work))
}

fn swap_labels(active: &mut BTreeMap<u32, u32>, a: u32, b: u32) {
    let left = active.remove(&a);
    let right = active.remove(&b);
    if let Some(local) = left {
        active.insert(b, local);
    }
    if let Some(local) = right {
        active.insert(a, local);
    }
}

// The ket builder reserves space for every possible pair leaf and final wire.
// Budget the two phases separately: replay releases the bitset and label map
// before the ket leaves are duplicated into the folded network.
fn build_space(interactions: usize, width: usize, outputs: usize, keep_bytes: usize) -> usize {
    let complex = size_of::<Complex64>();
    let word = size_of::<usize>();
    let leaf = size_of::<Leaf>();
    let pairs = interactions * (16 * complex + 4 * word);
    let terminals = width * (4 * complex + word);
    let gate_scratch = if interactions > 0 {
        96 * complex
    } else {
        12 * complex
    };
    // Each map node holds multiple physical/local labels. Include one spare
    // node across SWAP and pending 2x2 matrices for all active wires.
    let replay = keep_bytes
        + 128
        + 32 * width
        + width * (4 * complex + 2 * word)
        + (interactions + width) * leaf
        + pairs
        + terminals
        + gate_scratch;
    let fold = (3 * interactions + 2 * width + outputs) * leaf
        + 2 * pairs
        + terminals
        + outputs * (outputs * 4 * complex + 2 * word)
        + 2 * interactions;
    replay.max(fold)
}

pub(super) enum Charge {
    Numerical,
    PlanningAndNumerical,
}

#[allow(clippy::too_many_arguments)]
pub(super) fn attempt(
    circuit: &Circuit,
    depth: usize,
    outputs: &[usize],
    workspace: u64,
    work_limit: u64,
    charge: Charge,
    spent: &mut u64,
    peak: &mut u64,
) -> Option<Vec<Leaf>> {
    let columns = circuit.steps.get(..depth)?;
    if !(1..=2).contains(&outputs.len())
        || outputs.iter().any(|&q| q >= circuit.num_qubits)
        || outputs.len() == 2 && outputs[0] == outputs[1]
    {
        return None;
    }
    let count = columns.iter().map(Vec::len).sum::<usize>();
    let words = count.div_ceil(64);
    // One bit per authored gate. Borrow each operation, including its matrix
    // and label, from the input during replay irrespective of its payload size.
    let keep_bytes = words * size_of::<u64>();
    let mut pay = |amount: u64| {
        let left = work_limit.checked_sub(*spent)?;
        if amount > left {
            *spent = work_limit;
            return None;
        }
        *spent += amount;
        Some(())
    };
    let mut reserve = |bytes: usize| {
        let bytes = bytes as u64;
        if bytes > workspace {
            return None;
        }
        *peak = (*peak).max(bytes);
        Some(())
    };
    // The interactive preview already budgets prefix scans in a separate
    // allowance. Its reported work counts numerical preparation/execution.
    // The deferred group has one ledger for both and pays for both scans.
    let scans = match charge {
        Charge::Numerical => 0,
        Charge::PlanningAndNumerical => 2 * count + columns.len(),
    };
    pay((scans + 32 * outputs.len()) as u64)?;
    reserve(keep_bytes + 128 + 32 * outputs.len())?;
    let mut kept = vec![0u64; words];
    let mut active: BTreeMap<_, _> = outputs
        .iter()
        .enumerate()
        .map(|(i, &q)| (q as u32, i as u32))
        .collect();
    let mut interactions = 0;
    let mut start = count;
    for col in columns.iter().rev() {
        start -= col.len();
        for (i, op) in col.iter().enumerate() {
            if !op.qubits.iter().any(|q| active.contains_key(q)) {
                continue;
            }
            if !(1..=2).contains(&op.qubits.len()) || op.matrix.is_some() || op.evolution.is_some()
            {
                return None;
            }
            let index = start + i;
            kept[index / 64] |= 1 << (index % 64);
            if op.id == Gate::SWAP && op.params.is_empty() {
                let &[a, b] = op.qubits.as_slice() else {
                    return None;
                };
                pay(1)?;
                swap_labels(&mut active, a, b);
                continue;
            }
            pay(if op.qubits.len() == 2 { 96 } else { 8 })?;
            interactions += usize::from(op.qubits.len() == 2);
            if 2 * interactions + outputs.len() > MAX_LEAVES {
                return None;
            }
            for &q in &op.qubits {
                let next = active.len();
                if let std::collections::btree_map::Entry::Vacant(slot) = active.entry(q) {
                    if next == 128 {
                        return None;
                    }
                    reserve(keep_bytes + 128 + 32 * (next + 1))?;
                    slot.insert(next as u32);
                }
            }
        }
    }
    let width = active.len();
    reserve(build_space(interactions, width, outputs.len(), keep_bytes))?;
    let mut preps = vec![QubitPrep::Zero; width];
    for (&physical, &local) in &active {
        if let Some(prep) = circuit
            .initial_preps
            .get(physical as usize)
            .copied()
            .flatten()
        {
            preps[local as usize] = prep;
        }
    }
    let mut builder = network::KetBuilder::new(preps.into_iter(), interactions + width);
    for (i, op) in columns.iter().flatten().enumerate() {
        if kept[i / 64] & (1 << (i % 64)) == 0 {
            continue;
        }
        match *op.qubits.as_slice() {
            [a, b] if op.id == Gate::SWAP && op.params.is_empty() => swap_labels(&mut active, a, b),
            [a, b] => builder.apply(circuit, op, &[*active.get(&a)?, *active.get(&b)?])?,
            [a] => builder.apply(circuit, op, &[*active.get(&a)?])?,
            _ => return None,
        }
    }
    drop(kept);
    drop(active);
    let mut ket = builder.finish();
    let ends = ket.split_off(ket.len().checked_sub(width)?);
    let mut traced = vec![false; 2 * ket.len()];
    let mut folded = Vec::with_capacity(2 * ket.len() + outputs.len());
    for (q, end) in ends.into_iter().enumerate() {
        if q < outputs.len() {
            folded.push(detector(&end, q, outputs.len()));
        } else {
            // Sum over this wire's output. Its final local unitary cancels;
            // connect the last ket edge directly to the corresponding bra edge.
            for e in end.axes {
                traced[e] = true;
            }
        }
    }
    for mut leaf in ket {
        let bra = Leaf {
            axes: leaf
                .axes
                .iter()
                .map(|e| 2 * e + usize::from(!traced[*e]))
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
    Some(folded)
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
    use std::collections::BTreeSet;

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

    #[test]
    fn long_local_prefix_replays_borrowed_gates_with_bounded_storage() {
        let mut circuit = Circuit::new(8);
        circuit.initial_preps[7] = Some(QubitPrep::One);
        let local: Vec<_> = (0..8)
            .map(|q| Operation::new(Gate::Rz, vec![q], vec![0.125]))
            .collect();
        circuit.steps = vec![local; 4089];
        let angle = 0.3f32;
        for q in (1..8).rev() {
            circuit.steps.push(vec![Operation::new(
                Gate::FSim,
                vec![q, q - 1],
                vec![angle, 0.15],
            )]);
        }
        let depth = circuit.steps.len();
        let (mut spent, mut peak) = (0, 0);
        assert!(attempt(
            &circuit,
            depth,
            &[0, 1],
            2048,
            1_000_000,
            Charge::PlanningAndNumerical,
            &mut spent,
            &mut peak
        )
        .is_none());
        assert!(spent > 0 && spent < 1_000_000 && peak <= 2048);
        let (mut spent, mut peak) = (0, 0);
        assert!(attempt(
            &circuit,
            depth,
            &[0, 1],
            32 << 10,
            500,
            Charge::PlanningAndNumerical,
            &mut spent,
            &mut peak
        )
        .is_none());
        assert_eq!((spent, peak), (500, 0));
        let (_, bytes, _) = compile(&circuit, depth, &[0, 1], 32 << 10).unwrap();
        assert!((4096..=32 << 10).contains(&bytes));
        let search =
            crate::core::temporal_marginal::TemporalMarginalSearch::new(&circuit, depth).unwrap();
        let readout = search
            .sliced_readout(&[0, 1], 2 << 20, 1_000_000_000)
            .unwrap();
        // One excitation reaches the next empty wire with probability sin²(theta).
        let transfer = f64::from(angle).sin().powi(2);
        let expected = [transfer.powi(7), transfer.powi(6) * (1. - transfer)];
        for (p, reference) in readout.probabilities.into_iter().zip(expected) {
            assert!((p - reference).abs() < 1e-12);
        }
    }
}
