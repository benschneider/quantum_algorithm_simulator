//! Allocation decisions for caller-bounded grouped evolution.
use super::{Circuit, Complex64, FactorState, Gate, GroupedState, ValidationError};

#[derive(Debug, Clone, Copy)]
pub(in crate::core) struct DenseBudget {
    pub(super) limit: u64,
    pub(super) live: u64,
    // The legacy MPS retry may leave a factor intact instead of splitting it.
    pub(super) retry: bool,
    peak: u64,
    alternative: Option<u64>,
    largest: u64,
    denied_floor: Option<u64>,
}
impl DenseBudget {
    pub(in crate::core) fn caller(limit: u64) -> Self {
        Self {
            limit,
            live: 0,
            retry: false,
            peak: 0,
            alternative: None,
            largest: 0,
            denied_floor: None,
        }
    }
    pub(in crate::core) fn for_retry(caller: Option<Self>, ceiling: u64) -> Self {
        caller.filter(|b| b.limit < ceiling).unwrap_or(Self {
            retry: true,
            ..Self::caller(ceiling)
        })
    }
    // A smaller successful limit first changes a storage decision at a
    // fresh allocation that could have used retained storage. Its cost must
    // exceed every preceding allocation peak, or that smaller limit would
    // already have changed a decision or failed. Keep the highest such cost.
    pub(super) fn fresh(&mut self, bytes: u64, optional: bool) {
        let cost = self.live + bytes;
        if cost > self.peak {
            self.peak = cost;
            if optional {
                self.alternative = Some(cost - 1);
            }
        }
    }
    pub(super) fn observe_capacity(&mut self, bytes: u64) {
        self.largest = self.largest.max(bytes);
    }
}
impl GroupedState {
    pub(super) fn join_storage(
        &mut self,
        inputs: &[u32],
        width: usize,
        gate: &Gate,
        operands: &[u32],
    ) -> Result<Option<(usize, usize)>, String> {
        let budget = self.dense_budget.unwrap();
        let requested = u32::try_from(width)
            .ok()
            .and_then(|w| 1u128.checked_shl(w))
            .and_then(|n| n.checked_mul(size_of::<Complex64>() as u128));
        if let Some(bytes) = requested.and_then(|b| u64::try_from(b).ok()) {
            if bytes <= budget.limit - budget.live {
                let optional = budget.live + bytes > budget.peak
                    && budget.largest >= bytes
                    && inputs
                        .iter()
                        .any(|&q| self.factors[self.factor_index(q)].state.dense_bytes() >= bytes);
                self.dense_budget.as_mut().unwrap().fresh(bytes, optional);
                return Ok(None);
            }
            if let Some(retained) = self.retained_input(inputs, width) {
                return Ok(Some(retained));
            }
            // At least the logical inputs must be live. One can serve as
            // the destination if a prior allocation could cover the output.
            let payload = |s: &FactorState| match s {
                FactorState::Group(v) => (v.len() * size_of::<Complex64>()) as u64,
                FactorState::Single(_) => 0,
            };
            let live = self.factors.iter().map(|f| payload(&f.state)).sum::<u64>();
            let donor = if budget.largest >= bytes {
                inputs
                    .iter()
                    .map(|&q| payload(&self.factors[self.factor_index(q)].state))
                    .max()
                    .unwrap_or(0)
            } else {
                0
            };
            self.dense_budget.as_mut().unwrap().denied_floor =
                Some((live - donor).saturating_add(bytes));
        }
        let requested = requested.map_or_else(
            || format!("2^{width} × {} bytes", size_of::<Complex64>()),
            |n| format!("{n} bytes"),
        );
        Err(format!(
            "Gate {gate} on {operands:?}: joining a {width}-qubit group requests {requested} with {} bytes of dense factors still live, exceeding the {}-byte grouped dense-buffer limit.",
            budget.live, budget.limit
        ))
    }
}

#[derive(Default)]
pub(super) struct Recovery {
    // Preserve lower bounds observed in previous attempts. Even if a lower
    // limit fails earlier, its successful schedule must reach those joins.
    floor: u64,
    next: Option<u64>,
}
impl Recovery {
    pub(super) fn record(&mut self, b: DenseBudget) {
        if let Some(floor) = b.denied_floor.filter(|_| !b.retry) {
            self.floor = self.floor.max(floor);
            self.next = b
                .alternative
                .filter(|&next| next >= self.floor && next < b.limit);
        }
    }
}

impl Circuit {
    pub(in crate::core) fn execute_grouped_prefix(
        &self,
        step_count: usize,
        checked: bool,
        dense_budget: Option<DenseBudget>,
    ) -> Result<GroupedState, ValidationError> {
        let mut recovery = Recovery::default();
        let original =
            match self.execute_grouped_once(step_count, checked, dense_budget, &mut recovery) {
                Ok(s) => return Ok(s),
                Err(e) => e,
            };
        // Each failed state is dropped before the next attempt starts.
        while let Some(limit) = recovery.next.take() {
            let b = Some(DenseBudget::caller(limit));
            if let Ok(mut s) = self.execute_grouped_once(step_count, checked, b, &mut recovery) {
                s.dense_budget.as_mut().unwrap().limit = dense_budget.unwrap().limit;
                return Ok(s);
            }
        }
        Err(original)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::Operation;

    fn tree(c: &mut Circuit, start: u32, count: u32) {
        c.steps
            .push(vec![Operation::new(Gate::H, vec![start], vec![])]);
        for leaf in start + 1..start + count {
            cx(c, start, leaf);
        }
    }
    fn cx(c: &mut Circuit, root: u32, leaf: u32) {
        c.steps
            .push(vec![Operation::new(Gate::CX, vec![root, leaf], vec![])]);
    }
    fn detached(n: u32, extra: u32, leaves: u32) -> Circuit {
        let h = n / 2;
        let mut c = Circuit::new((n + extra) as usize);
        tree(&mut c, 0, h);
        tree(&mut c, h, h);
        cx(&mut c, 0, h + 1);
        for leaf in 1..=leaves {
            cx(&mut c, 0, leaf);
        }
        c
    }
    fn matches(c: &Circuit, limit: u64, expected: &GroupedState) {
        let s = c
            .run_grouped_prefix_with_budget(c.steps.len(), Some(limit))
            .unwrap();
        let b = s.dense_budget.unwrap();
        assert_eq!(b.limit, limit);
        assert!(b.live <= limit && b.peak <= limit);
        let bits = |z: Complex64| (z.re.to_bits(), z.im.to_bits());
        for i in 0..1u128 << c.num_qubits {
            assert_eq!(
                bits(s.amplitude(i).unwrap()),
                bits(expected.amplitude(i).unwrap())
            );
        }
        assert_eq!(s.sample_wide(64, 53), expected.sample_wide(64, 53));
    }
    #[test]
    fn increasing_limit_preserves_rejoin_at_every_allocation_boundary() {
        let mut c = detached(8, 0, 2);
        cx(&mut c, 0, 1);
        cx(&mut c, 0, 2);
        let expected = c.run_grouped_prefix(c.steps.len()).unwrap();
        let min = 16 * (256 + 32);
        assert_eq!(
            c.run_grouped_prefix_with_budget(c.steps.len(), Some(min - 1))
                .unwrap_err()
                .step,
            8
        );
        for limit in (min..=16 * 384).step_by(16) {
            matches(&c, limit, &expected);
        }
    }
    #[test]
    fn recovery_crosses_successive_split_boundaries() {
        let mut c = detached(12, 0, 3);
        for leaf in 1..=3 {
            cx(&mut c, 0, leaf);
        }
        let mut recovery = Recovery::default();
        for (limit, next) in [(81920, 81919), (81919, 73727)] {
            assert!(c
                .execute_grouped_once(
                    c.steps.len(),
                    false,
                    Some(DenseBudget::caller(limit)),
                    &mut recovery
                )
                .is_err());
            assert_eq!(recovery.next.take(), Some(next));
        }
        matches(&c, 81920, &c.run_grouped_prefix(c.steps.len()).unwrap());
    }
    #[test]
    fn unrelated_join_can_still_use_released_space() {
        let mut c = detached(8, 7, 2);
        tree(&mut c, 8, 7);
        assert!(c
            .run_grouped_prefix_with_budget(c.steps.len(), Some(5119))
            .is_err());
        matches(&c, 5120, &c.run_grouped_prefix(c.steps.len()).unwrap());
    }
}
