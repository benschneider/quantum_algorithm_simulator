//! Compare bounded exact contraction of output factors before partition search.
use super::super::*;
use crate::{
    circuit::Circuit,
    core::compact::blocks::{network, pin},
};

fn absorb(leaves: Vec<Leaf>, gate_count: usize, cap: usize) -> (Vec<Leaf>, usize) {
    // The compiler emits two-wire tensors in circuit order, then one row
    // per output wire. Each paired index has exactly two endpoints.
    let mut owner = vec![None; 2 * gate_count];
    for (i, row) in leaves.iter().enumerate().skip(gate_count) {
        for &edge in &row.axes {
            owner[edge] = Some(i);
        }
    }
    let mut nodes: Vec<_> = leaves.into_iter().map(Some).collect();
    let mut absorbed = 0;
    for i in (0..gate_count).rev() {
        let gate = nodes[i].as_ref().unwrap();
        let [a, b] = [gate.axes[0], gate.axes[1]];
        let (Some(mut left), Some(mut right)) = (owner[a], owner[b]) else {
            continue;
        };
        let size = |j: usize| nodes[j].as_ref().unwrap().axes.len();
        if size(left) > size(right) {
            std::mem::swap(&mut left, &mut right);
        }
        // Gate inputs replace its two outputs. Distinct boundary factors
        // have disjoint axes. A missing input is already fixed by preparation.
        let width = size(left) + if left == right { 0 } else { size(right) };
        if width + gate.axes.len() - 4 > cap {
            continue;
        }
        let gate = nodes[i].take().unwrap();
        let mut row = evaluate::merge_scalar(&gate, &nodes[left].take().unwrap());
        if left != right {
            row = evaluate::merge_scalar(&row, &nodes[right].take().unwrap());
        }
        owner[a] = None;
        owner[b] = None;
        for &e in &row.axes {
            owner[e] = Some(i);
        }
        nodes[i] = Some(row);
        absorbed += 1;
    }
    (nodes.into_iter().flatten().collect(), absorbed)
}

fn prepare(
    circuit: &Circuit,
    depth: usize,
    word: u128,
    cap: usize,
) -> (Vec<Leaf>, Complex64, usize) {
    let original = network::compile(circuit, depth).unwrap();
    let boundary =
        network::peel(circuit, depth, &[word]).filter(|b| b.leaves.len() < original.len());
    let (mut leaves, address, scale) = boundary.map_or((original, word, Complex64::ONE), |b| {
        (b.leaves, b.addresses[0], b.factors[0])
    });
    let gates = leaves.iter().take_while(|l| l.mask == 0).count();
    project(&mut leaves, address);
    let (mut leaves, absorbed) = if cap == 0 {
        (leaves, 0)
    } else {
        absorb(leaves, gates, cap)
    };
    pin::simplify(&mut leaves);
    fold_small(&mut leaves);
    (leaves, scale, absorbed)
}

#[test]
fn bounded_output_factors_match_every_dense_amplitude() {
    use crate::types::{Gate, Operation};
    let mut c = Circuit::new(6);
    for round in 0..4 {
        c.steps.push(
            (0..6)
                .map(|q| Operation::new(Gate::PhasedXPow, vec![q], vec![0.27, 0.43]))
                .collect(),
        );
        c.steps.push(
            (0..3)
                .map(|pair| {
                    Operation::new(
                        Gate::FSim,
                        vec![(2 * pair + round + 1) % 6, (2 * pair + round) % 6],
                        vec![0.73, 0.29],
                    )
                })
                .collect(),
        );
    }
    let depth = c.steps.len();
    let reference = c.run_readout_prefix(depth).final_state_vector.unwrap();
    for cap in [2, 4, 6] {
        for (word, &expected) in reference.iter().enumerate() {
            let (leaves, scale, absorbed) = prepare(&c, depth, word as u128, cap);
            assert!(absorbed > 0);
            let result = if leaves.len() == 1 {
                leaves[0].values[0]
            } else {
                let plan = partition::search(&leaves, 1e8, 1 << 20).unwrap();
                contract(leaves, plan)
            } * scale;
            let expected = Complex64::new(expected.re.into(), expected.im.into());
            assert!((result - expected).norm() < 1e-6);
        }
    }
}

#[test]
#[ignore = "measure output-factor widths on the calibrated Sycamore circuit"]
fn sweep_output_factor_width() {
    let c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
    for (depth, edit) in [
        (36, false),
        (40, false),
        (44, false),
        (45, false),
        (45, true),
        (49, false),
        (53, false),
    ] {
        let mut c = c.clone();
        if edit {
            c.steps[42].remove(0);
        }
        for cap in [0, 2, 4, 6, 8, 10, 12, 14] {
            let start = std::time::Instant::now();
            let (leaves, _, absorbed) = prepare(&c, depth, 0, cap);
            let folded = leaves.len();
            // Keep the same 48 trial ceiling and 64 MiB workspace. Relax the
            // work limit only to report how much a declined plan would cost.
            let plan = partition::search(&leaves, 1e20, 64 << 20);
            eprintln!(
                "BOUNDARY {}",
                serde_json::json!({
                    "step":depth,"edited":edit,"cap":cap,"absorbed":absorbed,
                    "leaves":folded,"work":plan.as_ref().map(|p|p.work),
                    "tree_bytes":plan.as_ref().map(|p|p.peak),
                    "seconds":start.elapsed().as_secs_f64()
                })
            );
        }
    }
}

#[test]
#[ignore = "time full native output-factor contraction and check the reference"]
fn time_output_factor_width() {
    let depth: usize = std::env::var("QUANTSIM_BENCH_STEP")
        .unwrap()
        .parse()
        .unwrap();
    let mode = std::env::var("QUANTSIM_FACTOR_WIDTH").unwrap();
    let cap = (mode != "auto").then(|| mode.parse::<usize>().expect("expected a width or auto"));
    let c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
    let start = std::time::Instant::now();
    let choices = cap.as_ref().map_or(&[0, 4, 8][..], std::slice::from_ref);
    let (selected, leaves, scale, plan) = choices
        .iter()
        .filter_map(|&width| {
            let (leaves, scale, _) = prepare(&c, depth, 0, width);
            let plan =
                partition::search(&leaves, 20e9 - search_charge(&leaves), plan::MAX_LIVE_BYTES)?;
            Some((width, leaves, scale, plan))
        })
        .min_by(|a, b| a.3.work.total_cmp(&b.3.work))
        .unwrap();
    let work = plan.work;
    let modeled_bytes = plan.peak;
    let result = contract(leaves, plan) * scale;
    let reference = match depth {
        36 => Complex64::new(-1.2331894451825117e-8, -1.3483932186176834e-9),
        40 => Complex64::new(-3.4364072607881587e-9, 7.999040751234787e-9),
        44 => Complex64::new(7.362171150588313e-9, 4.820350349188861e-9),
        _ => panic!("missing independent reference"),
    };
    let error = (result - reference).norm() / reference.norm();
    eprintln!(
        "FACTOR_TIME {}",
        serde_json::json!({
            "step":depth,"cap":cap,"selected":selected,"work":work,"modeled_bytes":modeled_bytes,
            "seconds": start.elapsed().as_secs_f64(),"relative_error":error
        })
    );
    assert!(error < 1e-11);
}
