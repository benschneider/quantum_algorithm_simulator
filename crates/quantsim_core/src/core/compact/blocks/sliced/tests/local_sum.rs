// Diagnostic for moving each finite cut sum to the first subtree containing
// both of its endpoints. Each child has at most one end of any open cut.
use super::*;

struct Node {
    open: u32,
    bytes: usize,
    peak: usize,
    work: f64,
}

struct LocalPlan {
    closed: Vec<u32>,
    work: f64,
    unique_work: f64,
    uncut_macs: u128,
    largest_merge_macs: u128,
    peak: usize,
}

fn analyze(leaves: &[Leaf], plan: &partition::Plan) -> LocalPlan {
    let mut nodes: Vec<_> = leaves
        .iter()
        .map(|leaf| {
            let mut open = 0u32;
            for (bit, edge) in plan.cuts.iter().enumerate() {
                if leaf.axes.contains(edge) {
                    open |= 1 << bit;
                }
            }
            let bytes = 16usize << (leaf.axes.len() - open.count_ones() as usize);
            Node {
                open,
                bytes,
                peak: bytes,
                work: 0.,
            }
        })
        .collect();
    let original = tree_macs(leaves, plan.merges.iter().map(|m| (m.left, m.right)));
    let mut distinct_work = 0.;
    let mut closed_bits = Vec::with_capacity(plan.merges.len());
    for (m, &original_macs) in plan.merges.iter().zip(&original) {
        let (a, b) = (&nodes[m.left], &nodes[m.right]);
        let open = a.open ^ b.open;
        let closed = a.open & b.open;
        let terms = 1usize << closed.count_ones();
        let bytes = 16usize << m.axes.len();
        let local_rank_sum = (a.bytes / 16).ilog2() + (b.bytes / 16).ilog2() + m.axes.len() as u32;
        let local_macs = 1u128 << (local_rank_sum / 2);
        let local = 250. + ((a.bytes + b.bytes + bytes) / 8) as f64 + local_macs as f64;

        // Count multiplications independently on the same tree before cutting.
        // Each cut in the union halves local MACs and doubles distinct inputs.
        assert_eq!(local_macs << (a.open | b.open).count_ones(), original_macs);
        let additions = (terms - 1) as f64 * (bytes / 16) as f64 * 4.;
        let work = terms as f64 * (a.work + b.work + local) + additions;
        distinct_work += (1usize << open.count_ones()) as f64 * (terms as f64 * local + additions);
        let peak = a
            .peak
            .max(a.bytes + b.peak)
            .max(2 * (a.bytes + b.bytes) + bytes)
            + if terms > 1 { 2 * bytes } else { 0 };
        closed_bits.push(closed);
        nodes.push(Node {
            open,
            bytes,
            peak,
            work,
        });
    }
    let root = nodes.last().unwrap();
    assert_eq!(root.open, 0);
    LocalPlan {
        closed: closed_bits,
        work: root.work,
        unique_work: distinct_work,
        uncut_macs: original.iter().sum(),
        largest_merge_macs: original.iter().copied().max().unwrap_or(0),
        peak: root.peak,
    }
}

fn local_contract(mut leaves: Vec<Leaf>, plan: &partition::Plan, local: &LocalPlan) -> Complex64 {
    for leaf in &mut leaves {
        pack_rows(leaf, &plan.cuts);
    }
    evaluate::local_sum::contract(&leaves, &plan.merges, &local.closed)
}

#[test]
fn early_sums_match_explicit_enumeration() {
    let network = complete_graph();
    for address in [0, 4, 1u128 << 97, 1u128 << 97 | 4] {
        let mut leaves = network.clone();
        project(&mut leaves, address);
        let plan = partition::search(&leaves, 1e7, 512).unwrap();
        assert!(!plan.cuts.is_empty());
        let local = analyze(&leaves, &plan);
        assert_eq!(
            local_contract(leaves, &plan, &local),
            enumerate(&network, address)
        );
    }
}

#[test]
fn independent_dots_close_their_cuts_before_multiplication() {
    // A positive control: three scalar dot products, joined only at the end.
    let leaves = [0, 0, 1, 1, 2, 2].map(|edge| Leaf {
        axes: vec![edge],
        mask: 0,
        values: vec![Complex64::ONE, Complex64::new(2., 1.)],
    });
    let merges = [(0, 1), (2, 3), (4, 5), (6, 7), (9, 8)].map(|(left, right)| plan::Merge {
        left,
        right,
        mask: 0,
        axes: vec![],
        cache: plan::Cache::None,
    });
    let plan = partition::Plan {
        cuts: vec![0, 1, 2],
        merges: merges.into(),
        work: 0.,
        peak: 0,
    };
    let local = analyze(&leaves, &plan);
    assert_eq!(local.closed, [1, 2, 4, 0, 0]);
    assert_eq!(local.uncut_macs, 8);
    assert_eq!(local.work, local.unique_work);
    assert_eq!(
        local_contract(leaves.into(), &plan, &local),
        Complex64::new(4., 4.).powu(3)
    );
}

#[test]
#[ignore = "price local cut sums on the native Sycamore contraction trees"]
fn sycamore_local_cut_sums() {
    let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
    let requested = std::env::var("QUANTSIM_BENCH_STEP")
        .ok()
        .map(|s| s.parse::<usize>().unwrap());
    let depths = [36, 40, 44, 45];
    assert!(requested.is_none_or(|r| depths.contains(&r)));
    for depth in depths
        .into_iter()
        .filter(|d| requested.is_none_or(|r| r == *d))
    {
        let (leaves, factor) = folded_zero_output(&circuit, depth);
        let start = std::time::Instant::now();
        let plan = partition::search_with_cut_limit(
            &leaves,
            1e22,
            64 << 20,
            if depth == 45 { 16 } else { 8 },
        )
        .unwrap();
        let local = analyze(&leaves, &plan);
        let internal = plan.cuts.len() - local.closed.last().unwrap().count_ones() as usize;
        eprintln!(
            "depth={depth} cuts={} internal={internal} global={:.4e} local={:.4e} \
             distinct={:.4e} local_peak={} exact_tree_macs={} largest_merge_macs={}",
            plan.cuts.len(),
            plan.work,
            local.work,
            local.unique_work,
            local.peak,
            local.uncut_macs,
            local.largest_merge_macs,
        );
        if let Some(reference) = match depth {
            36 => Some(Complex64::new(
                -1.2331894451825117e-8,
                -1.3483932186176834e-9,
            )),
            40 => Some(Complex64::new(-3.4364072607881587e-9, 7.999040751234787e-9)),
            44 => Some(Complex64::new(7.362171150588313e-9, 4.820350349188861e-9)),
            _ => None,
        } {
            assert!(local.peak <= 64 << 20);
            let z = if std::env::var_os("QUANTSIM_GLOBAL_SUM").is_some() {
                contract(leaves, plan)
            } else {
                local_contract(leaves, &plan, &local)
            } * factor;
            let relative = (z - reference).norm() / reference.norm();
            eprintln!(
                "step={depth} seconds={:.9} relative={relative:e}",
                start.elapsed().as_secs_f64()
            );
            assert!(relative < 1e-11, "{z:?}");
        }
    }
}
