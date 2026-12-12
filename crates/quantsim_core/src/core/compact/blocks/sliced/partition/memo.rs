//! Repeat a deterministic partition decision on identical folded axes and limits.
use super::{partition_plan, Leaf, Merge, Plan};
use crate::core::compact::blocks::plan::NetworkLayout;
use std::cell::RefCell;

type Decision = Option<(Plan, f64)>;

struct Entry {
    layout: NetworkLayout,
    workspace: usize,
    budget: f64,
    decision: Decision,
}

thread_local! {
    static LAST: RefCell<Option<Entry>> = const { RefCell::new(None) };
}

fn lookup(leaves: &[Leaf], budget: f64, workspace: usize) -> Option<Decision> {
    LAST.try_with(|slot| {
        let entry = slot.borrow();
        let entry = entry.as_ref()?;
        (entry.budget == budget && entry.workspace == workspace && entry.layout.matches(leaves))
            .then(|| entry.decision.clone())
    })
    .ok()
    .flatten()
}

pub(in crate::core::compact::blocks::sliced) fn clear() {
    let _ = LAST.try_with(|slot| slot.take());
}

pub(super) fn search(leaves: &[Leaf], budget: f64, workspace: usize) -> Decision {
    // The ordinary search declines immediately when no trials are affordable.
    if leaves.is_empty() || super::partition_trials(leaves.len(), budget) == 0 {
        return None;
    }
    if let Some(decision) = lookup(leaves, budget, workspace) {
        return decision;
    }
    let decision = partition_plan(leaves, budget, workspace, 8);
    let plan_bytes = decision.as_ref().map_or(0, |(p, _)| {
        p.cuts.len() * size_of::<usize>()
            + p.merges.len() * size_of::<Merge>()
            + p.merges
                .iter()
                .map(|m| m.axes.len() * size_of::<usize>())
                .sum::<usize>()
    });
    if size_of::<Entry>() + NetworkLayout::storage_bytes(leaves) + plan_bytes <= 96 << 10 {
        let _ = LAST.try_with(|slot| {
            slot.replace(Some(Entry {
                layout: NetworkLayout::new(leaves),
                budget,
                workspace,
                decision: decision.clone(),
            }))
        });
    }
    decision
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_complex::Complex64;

    #[test]
    fn decision_reuses_shapes_but_contracts_current_values_and_checks_both_limits() {
        LAST.with(|s| s.take());
        let mut leaves = vec![
            Leaf {
                axes: vec![0],
                mask: 0,
                values: vec![Complex64::ONE, Complex64::I],
            },
            Leaf {
                axes: vec![0],
                mask: 0,
                values: vec![Complex64::I, Complex64::ONE],
            },
        ];
        let budget = 1e9;
        let cap = 4096;
        let (p, _) = search(&leaves, budget, cap).unwrap();
        assert_eq!(
            super::super::super::contract(leaves.clone(), p),
            2. * Complex64::I
        );
        leaves[0].values[0] = Complex64::I;
        let (p, _) = lookup(&leaves, budget, cap).unwrap().unwrap();
        assert_eq!(
            super::super::super::contract(leaves.clone(), p),
            Complex64::new(-1., 1.)
        );
        assert!(lookup(&leaves, budget, cap - 1).is_none());
        assert!(lookup(&leaves, budget / 2., cap).is_none());
        for leaf in &mut leaves {
            leaf.axes[0] = 1;
        }
        assert!(lookup(&leaves, budget, cap).is_none());
        assert!(search(&leaves, budget, 1).is_none());
        assert!(matches!(lookup(&leaves, budget, 1), Some(None)));
        assert!(search(&leaves, budget, cap).is_some());
    }

    #[test]
    #[ignore = "time public amplitude lookups across a gate angle edit"]
    fn repeated_public_angle_edit() {
        use crate::{core::compact::AmplitudeBatchMethod, types::Param, BasisIndex};
        use std::time::Instant;
        let mut c = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let cache = std::env::var_os("QUANTSIM_REPEAT_CACHE").is_some();
        for i in 0..5 {
            if !cache {
                LAST.with(|s| s.take());
            }
            c.steps[0][0].params[1] = Param::Scalar(if i % 2 == 0 { 0.5 } else { 0.375 });
            let t = Instant::now();
            let b = c.amplitudes_prefix(36, &[BasisIndex::from(0u32)]).unwrap();
            assert_eq!(b.method(), AmplitudeBatchMethod::Blocks);
            let reference = if i % 2 == 0 {
                Complex64::new(-1.2331894451825117e-8, -1.3483932186176834e-9)
            } else {
                Complex64::new(-1.1181870097703307e-8, 4.4890871879432133e-10)
            };
            assert!((b.amplitudes()[0] - reference).norm() < 1e-11 * reference.norm());
            eprintln!(
                "call={i} cache={cache} z={:?} seconds={:.6}",
                b.amplitudes()[0],
                t.elapsed().as_secs_f64()
            );
        }
    }
}
