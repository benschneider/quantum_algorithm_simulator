use super::*;

// The six edges of K4 have two endpoints each. Different axis orders and a
// second output row on two leaves make index or output ordering observable.
fn complete_graph() -> Vec<Leaf> {
    [[2, 0, 1], [4, 3, 0], [1, 5, 3], [5, 2, 4]]
        .into_iter()
        .enumerate()
        .map(|(v, axes)| {
            let mask = match v {
                0 => 1 << 2,
                2 => 1 << 97,
                _ => 0,
            };
            let values = (0..if mask == 0 { 8 } else { 16 })
                .map(|i| {
                    let re = ((3 * i + v) % 7) as f64 - 3.;
                    let im = ((i * i + 2 * v) % 5) as f64 - 2.;
                    Complex64::new(re, im)
                })
                .collect();
            Leaf {
                axes: axes.to_vec(),
                values,
                mask,
            }
        })
        .collect()
}

fn enumerate(leaves: &[Leaf], address: u128) -> Complex64 {
    let max_edge = leaves.iter().flat_map(|l| &l.axes).max().unwrap();
    (0..(2usize << max_edge))
        .map(|assignment| {
            leaves
                .iter()
                .map(|l| {
                    let index = l
                        .axes
                        .iter()
                        .fold(usize::from(l.mask & address != 0), |ix, e| {
                            2 * ix + ((assignment >> e) & 1)
                        });
                    l.values[index]
                })
                .product::<Complex64>()
        })
        .sum()
}

#[test]
fn fixed_output_slices_match_enumeration_with_permuted_axes() {
    let network = complete_graph();
    for address in [0, 4, 1u128 << 97, (1u128 << 97) | 4] {
        let expected = enumerate(&network, address);
        let mut leaves = network.clone();
        project(&mut leaves, address);
        let unsliced = partition::search(&leaves, 1e7, 4096).unwrap();
        assert!(unsliced.cuts.is_empty());
        assert_eq!(contract(leaves.clone(), unsliced), expected);

        let sliced = partition::search(&leaves, 1e7, 512).unwrap();
        assert!(!sliced.cuts.is_empty());
        assert!(sliced.peak <= 512);
        assert_eq!(contract(leaves.clone(), sliced), expected);
    }
}

#[test]
fn opposite_complex_slice_contributions_cancel() {
    let mut leaves = complete_graph();
    project(&mut leaves, 0);
    let sliced = partition::search(&leaves, 1e7, 512).unwrap();
    let edge = sliced.cuts[0];
    for leaf in &mut leaves {
        leaf.values.fill(Complex64::ONE);
    }
    let leaf = leaves.iter_mut().find(|l| l.axes.contains(&edge)).unwrap();
    let shift = leaf.axes.len() - 1 - leaf.axes.iter().position(|&e| e == edge).unwrap();
    for (i, z) in leaf.values.iter_mut().enumerate() {
        *z = if (i >> shift) & 1 == 0 {
            Complex64::I
        } else {
            -Complex64::I
        };
    }
    assert_eq!(enumerate(&leaves, 0), Complex64::ZERO);
    assert_eq!(contract(leaves.clone(), sliced), Complex64::ZERO);
    assert!(partition::search(&leaves, 1., 512).is_none());
    assert!(partition::search(&leaves, 1e7, 1).is_none());
}

#[test]
fn local_fold_preserves_axis_order_and_complex_coefficients() {
    let mut leaves = complete_graph();
    // Replace K4 edge 3 by a rank-two matrix in the reverse orientation.
    leaves[2].axes[2] = 6;
    leaves.push(Leaf {
        axes: vec![6, 3],
        values: vec![Complex64::ONE, Complex64::I, -Complex64::I, Complex64::ZERO],
        mask: 0,
    });
    let expected = enumerate(&leaves, 4);
    project(&mut leaves, 4);
    fold_small(&mut leaves);
    assert!(leaves.len() < 5);
    let plan = partition::search(&leaves, 1e7, 4096).unwrap();
    assert_eq!(contract(leaves, plan), expected);
}

#[test]
fn slice_rows_keep_multiple_local_cuts_in_assignment_order() {
    let mut leaf = Leaf {
        axes: vec![17, 6, 4, 2],
        values: (0..16).map(|i| Complex64::new(i as f64, -1.)).collect(),
        mask: 0,
    };
    // Bits 0 and 2 of the slice assignment fix axes 4 and 17. Axis 9
    // belongs to another leaf and cannot change any of these rows.
    pack_rows(&mut leaf, &[4, 9, 17]);
    assert_eq!(leaf.axes, [6, 2]);
    assert_eq!(leaf.mask, 5);
    for a in 0..8 {
        for (i, value) in leaf.row(a).iter().enumerate() {
            let expected =
                ((a as usize & 4) << 1) | ((i & 2) << 1) | ((a as usize & 1) << 1) | (i & 1);
            assert_eq!(value.re, expected as f64);
        }
    }
}

pub(super) fn folded_zero_output(
    circuit: &crate::circuit::Circuit,
    depth: usize,
) -> (Vec<Leaf>, Complex64) {
    use super::super::network;
    let original = network::compile(circuit, depth).unwrap();
    let boundary = network::peel(circuit, depth, &[0]).filter(|b| b.leaves.len() < original.len());
    let (mut leaves, address, factor) = boundary.map_or((original, 0, Complex64::ONE), |b| {
        (b.leaves, b.addresses[0], b.factors[0])
    });
    project(&mut leaves, address);
    super::super::pin::simplify(&mut leaves);
    fold_small(&mut leaves);
    (leaves, factor)
}

// A dense binary merge executes one multiply-accumulate per assignment
// to the union of its two sets of axes, including the shared axes.
pub(super) fn tree_macs(leaves: &[Leaf], path: impl Iterator<Item = (usize, usize)>) -> Vec<u128> {
    let mut axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
    path.map(|(a, b)| {
        let (left, right) = (&axes[a], &axes[b]);
        let union_rank = left.len() + right.iter().filter(|e| !left.contains(e)).count();
        let out = left
            .iter()
            .filter(|e| !right.contains(e))
            .chain(right.iter().filter(|e| !left.contains(e)))
            .copied()
            .collect();
        axes.push(out);
        1u128 << union_rank
    })
    .collect()
}

// Price complete trees at a fixed workspace without executing a declined plan.
#[test]
#[ignore = "bounded planning experiment for the 53-wire grid"]
fn sycamore_plan_only() {
    let c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
    for depth in [44, 45, 48, 49] {
        let (leaves, _) = folded_zero_output(&c, depth);
        for (mib, cuts) in [(64, 8), (64, 16), (256, 16)] {
            let plan = partition::search_with_cut_limit(&leaves, 1e22, mib << 20, cuts);
            eprintln!(
                "depth={depth} leaves={} budget_mib={mib} max_cuts={cuts} best={:?}",
                leaves.len(),
                plan.map(|p| (p.cuts.len(), p.work, p.peak))
            );
        }
    }
}
mod local_sum;
