//! Cache each grouped factor's ordered cumulative probabilities for repeated reads.
use super::{factored, order, Op};
use rand::{rngs::StdRng, Rng, SeedableRng};

struct FactorCdf {
    // Endpoints are exact integer weights in the factor's local basis order.
    entries: Vec<(u64, u64)>, // (cumulative weight, physical output bits)
    total: u64,
}

impl FactorCdf {
    fn build(wires: &[u32], component: &factored::Component) -> Result<Self, String> {
        let bits = wires
            .iter()
            .map(|q| {
                component
                    .wires
                    .binary_search(q)
                    .map_err(|_| "group crosses components")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut weights = Vec::with_capacity(component.index.support().len());
        for &(address, coefficient) in component.index.support() {
            let local = bits
                .iter()
                .enumerate()
                .fold(0, |mask, (j, bit)| mask | (((address >> bit) & 1) << j));
            weights.push((local, (coefficient * coefficient) as u64));
        }
        // A full component in canonical order already has sorted support.
        if wires != component.wires.as_slice() {
            weights.sort_unstable_by_key(|&(local, _)| local);
        }
        let mut entries = Vec::new();
        let mut total = 0;
        for run in weights.chunk_by(|a, b| a.0 == b.0) {
            total += run.iter().map(|(_, weight)| weight).sum::<u64>();
            let local = run[0].0;
            let physical = wires
                .iter()
                .enumerate()
                .fold(0, |mask, (bit, wire)| mask | (((local >> bit) & 1) << wire));
            entries.push((total, physical));
        }
        if total == 0 {
            return Err("empty marginal".into());
        }
        Ok(Self { entries, total })
    }
}

pub struct Plan {
    factors: Vec<FactorCdf>,
}

impl Plan {
    pub fn build(n: usize, ops: &[Op], index: &factored::Index) -> Result<Self, String> {
        if !ops.iter().any(|op| matches!(op, Op::Ccz(..))) {
            return Err("Clifford-only inputs require the stabilizer sampling order".into());
        }
        if !(1..=63).contains(&n) {
            return Err("expected 1..=63 wires".into());
        }
        let mut owner = vec![None; n];
        let mut slots = 0u64;
        for (number, component) in index.components.iter().enumerate() {
            // Splitting a component cannot increase its total number of dense
            // slots. One simultaneous join/split temporary fits this bound
            // again, even with the smaller 2^24-entry grouped retry budget.
            let dense = 1u64
                .checked_shl(component.wires.len() as u32)
                .ok_or("component bound overflow")?;
            slots = slots
                .checked_add(dense)
                .ok_or("component budget overflow")?;
            if slots > 1 << 22 {
                return Err("component budget cannot guarantee grouped order".into());
            }
            for &wire in &component.wires {
                let slot = owner
                    .get_mut(wire as usize)
                    .ok_or("component wire outside circuit")?;
                if slot.replace(number).is_some() {
                    return Err("overlapping components".into());
                }
            }
        }
        if owner.contains(&None) {
            return Err("incomplete wire partition".into());
        }
        // The width bound assumes no authored interaction bridges components.
        let same = |a: usize, b: usize| a < n && b < n && owner[a] == owner[b];
        if !ops.iter().all(|op| match *op {
            Op::Cx(a, b) | Op::Cz(a, b) => same(a, b),
            Op::Ccz(a, b, c) => same(a, b) && same(b, c),
            Op::H(q) | Op::Z(q) => q < n,
        }) {
            return Err("partition does not cover circuit interactions".into());
        }
        let groups =
            order::bounded_factor_order(n, ops).ok_or("group-order prediction unavailable")?;
        let factors = groups
            .iter()
            .map(|wires| {
                let component = owner[wires[0] as usize].ok_or("missing component")?;
                FactorCdf::build(wires, &index.components[component])
            })
            .collect::<Result<Vec<_>, String>>()?;
        Ok(Self { factors })
    }

    pub fn sample(&self, shots: usize, seed: u64) -> Vec<u64> {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut outcomes = vec![0; shots];
        for factor in &self.factors {
            for outcome in &mut outcomes {
                // Grouped consumes one draw even for a deterministic spectator.
                let draw = rng.gen::<f64>() * factor.total as f64;
                let i = factor
                    .entries
                    .partition_point(|&(end, _)| end as f64 <= draw);
                *outcome |= factor.entries[i].1;
            }
        }
        outcomes
    }

    pub fn entries(&self) -> usize {
        self.factors.iter().map(|factor| factor.entries.len()).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::super::automatic;
    use super::*;

    #[test]
    fn reuses_local_marginals_in_original_shot_order() {
        let n = 10;
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        // CX on two plus singletons connects authored components that grouped
        // later stores separately. The second CCZ pair also joins then splits.
        ops.extend([
            Op::Cx(1, 4),
            Op::Ccz(5, 1, 0),
            Op::Ccz(2, 4, 3),
            Op::Ccz(7, 8, 9),
            Op::Ccz(7, 8, 9),
            Op::Z(6),
        ]);
        ops.extend((0..n).map(Op::H));
        let index = factored::compile(n, &ops, 16).unwrap();
        let plan = Plan::build(n, &ops, &index).unwrap();
        assert_eq!(plan.entries(), 8 + 8 + 4);
        let circuit = automatic::author(n, &ops);
        let state = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        for (shots, seed) in [(0, 42), (256, 42), (7, 13), (256, 42)] {
            let expected: Vec<_> = state
                .sample(shots, seed)
                .into_iter()
                .map(|a| a as u64)
                .collect();
            assert_eq!(plan.sample(shots as usize, seed), expected);
        }
    }

    #[test]
    fn wide_disjoint_triples_match_automatic_without_global_support() {
        use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
        let n = 60;
        for shuffle in [false, true] {
            let mut wires: Vec<_> = (0..n).collect();
            if shuffle {
                wires.shuffle(&mut StdRng::seed_from_u64(4517));
            }
            let mut ops: Vec<_> = (0..n).map(Op::H).collect();
            ops.extend(wires.chunks_exact(3).map(|q| Op::Ccz(q[0], q[1], q[2])));
            ops.extend((0..n).map(Op::H));
            let index = factored::compile(n, &ops, 16).unwrap();
            let plan = Plan::build(n, &ops, &index).unwrap();
            assert_eq!(plan.entries(), 160);
            let circuit = automatic::author(n, &ops);
            for seed in [42, 117] {
                let baseline = automatic::run(&circuit, &[], 256, seed, false).unwrap();
                assert_eq!(baseline.backend, "grouped");
                assert_eq!(plan.sample(256, seed), baseline.shots);
            }
        }
    }
    #[test]
    fn refuses_wide_connected_retry_budget() {
        let n = 23;
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        ops.extend((1..n).map(|i| Op::Cx(i - 1, i)));
        ops.push(Op::Ccz(0, 1, 2));
        ops.extend((0..n).map(Op::H));
        let index = factored::compile(n, &ops, 16).unwrap();
        assert!(Plan::build(n, &ops, &index).is_err());
    }

    #[test]
    fn declines_stabilizer_stream() {
        let ops = [Op::H(0), Op::H(1), Op::Cz(0, 1), Op::H(0), Op::H(1)];
        let index = factored::compile(2, &ops, 16).unwrap();
        assert!(Plan::build(2, &ops, &index).is_err());
    }
}
