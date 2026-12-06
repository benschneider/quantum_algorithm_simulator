//! Sum over a bounded number of internal bits. Every wire is an affine
//! function of the output and path bits, with nonlinearities in small factors.
use super::super::{compile, matrix, AmplitudeBatch, AmplitudeBatchMethod, Circuit, Gate};
use super::{apply_action, Form, Product, Table, Term, B, C, TRUE};

mod factor;
mod frontier;
mod ready;

// Policy budgets, independent of the numerical values of nonzero weights.
const MAX_VARIABLES: usize = 16;
const MAX_FREE: usize = 6;
const MAX_WORK: usize = 1 << 20;
const CHUNK: usize = 16384;

struct Plan {
    compiled: Vec<Table>,
    width: usize,
    terms: Vec<Term>,
    free: u64,
    checks: Vec<Form>,
}

impl Plan {
    fn method(&self) -> AmplitudeBatchMethod {
        if self.compiled.is_empty() {
            AmplitudeBatchMethod::ConstrainedPaths
        } else if self.free != 0 {
            AmplitudeBatchMethod::PartialPaths
        } else {
            AmplitudeBatchMethod::FactoredPaths
        }
    }
    fn count(&self) -> usize {
        1 << self.free.count_ones()
    }
}

fn assignments(mut free: u64) -> Vec<u64> {
    let mut offsets = vec![0];
    while free != 0 {
        let bit = 1 << free.trailing_zeros();
        free ^= bit;
        for i in 0..offsets.len() {
            offsets.push(offsets[i] | bit)
        }
    }
    offsets
}

impl Form {
    fn not(self) -> Self {
        Self(self.0, !self.1)
    }
    fn value(self, address: u64) -> bool {
        ((address & self.0).count_ones() % 2 != 0) ^ self.1
    }
    // Each pivot equation equals zero and contains no earlier pivot.
    fn reduce(&mut self, pivots: &[(u64, Form)]) {
        for &(mask, row) in pivots {
            if self.0 & mask != 0 {
                self.xor(row);
            }
        }
    }
}

fn plan(c: &Circuit, depth: usize) -> Option<Plan> {
    let cols = &c.steps[..depth.min(c.steps.len())];
    let prefix = cols
        .iter()
        .position(|col| col.iter().any(|op| op.qubits.len() != 1))?;
    let w = c.num_qubits;
    let mut n = w;
    let vars = cols[prefix..]
        .iter()
        .flatten()
        .filter(|op| matches!(op.id, Gate::H | Gate::Rx | Gate::Ry | Gate::CCNOT))
        .take(MAX_VARIABLES + 1)
        .count();
    if vars == 0 || vars > MAX_VARIABLES || w + vars > 64 {
        return None;
    }
    let source = Product::build(c, prefix)?;
    c.visit_compact_columns(
        cols.iter().enumerate().skip(prefix),
        "Constrained paths",
        |op| crate::core::compact::gate_parameter(op, &c.registry).map(|_| ()),
    )
    .ok()?;
    let mut bits = (0..w).map(|i| Form(1 << i, false)).collect::<Vec<_>>();
    let mut terms = Vec::new();
    let mut variable = || {
        let x = Form(1 << n, false);
        n += 1;
        x
    };
    for op in cols[prefix..].iter().rev().flatten() {
        match (&op.id, op.qubits.as_slice()) {
            (Gate::H | Gate::Rx | Gate::Ry, &[q]) => {
                let m = matrix(op)?;
                let x = variable();
                let y = std::mem::replace(&mut bits[q as usize], x);
                // Exactly one row is active. Factor is M[output,input].
                for (row, control) in [y.not(), y].into_iter().enumerate() {
                    terms.push(Term {
                        target: x,
                        controls: [control, TRUE],
                        factors: [m[2 * row], m[2 * row + 1]],
                    });
                }
            }
            (Gate::CCNOT, &[a, b, t]) if op.params.is_empty() => {
                let x = variable();
                let (a, b) = (bits[a as usize], bits[b as usize]);
                bits[t as usize].xor(x);
                // x = a AND b. Three implications exclude invalid assignments.
                for (target, controls) in [(x, [a, b]), (a, [x, TRUE]), (b, [x, TRUE])] {
                    terms.push(Term {
                        target,
                        controls,
                        factors: [C::ZERO, C::ONE],
                    });
                }
            }
            _ => apply_action(&mut bits, &mut terms, &compile(op)?)?,
        }
    }
    let mut pivots = Vec::new();
    let mut checks = Vec::new();
    let mut free = ((1u64 << vars) - 1) << w;
    for (mut target, mut factors) in bits.into_iter().zip(source.0) {
        if let Some(zero) = factors.iter().position(|v| *v == C::ZERO) {
            let mut eq = target;
            eq.1 ^= zero == 0;
            eq.reduce(&pivots);
            let mask = eq.0 & free;
            if mask != 0 {
                let pivot = 1 << mask.trailing_zeros();
                pivots.push((pivot, eq));
                free ^= pivot;
            } else if eq.0 != 0 || eq.1 {
                checks.push(eq);
            }
            factors = [factors[1 - zero]; 2];
            target = TRUE;
        }
        terms.push(Term {
            target,
            controls: [TRUE; 2],
            factors,
        });
    }

    for term in &mut terms {
        term.target.reduce(&pivots);
        for control in &mut term.controls {
            control.reduce(&pivots)
        }
    }
    Some(Plan {
        compiled: Vec::new(),
        width: n,
        terms,
        free,
        checks,
    })
}

// Estimate whether grouping requests is worth its cost. The probe affects
// performance only. Its strata are disjoint, and jitter avoids sampling
// one position of a periodic batch over and over.
fn likely_repeats(addresses: &[B], compatible: impl Fn(u64) -> bool) -> bool {
    if !(1024..=65536).contains(&addresses.len()) {
        return false;
    }
    let mut sample = [0u64; 256];
    let mut n = 0;
    let mut state = 73u32;
    for j in 0..256 {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        let start = j * addresses.len() / 256;
        let len = (j + 1) * addresses.len() / 256 - start;
        let k = start + (((state >> 16) as usize * len) >> 16);
        let x = u64::try_from(&addresses[k]).expect("validated address");
        if compatible(x) {
            sample[n] = x;
            n += 1
        }
    }
    sample[..n].sort_unstable();
    sample[..n].windows(2).filter(|x| x[0] == x[1]).count() >= 16
}

// A compatible address is uniquely determined by its nonpivot bits.
// Pivot on high bits first so common layouts can index with a low-bit mask.
// Missing low coordinates are filled with the surviving high coordinates.
struct Coordinates {
    keep: u64,
    moves: Vec<(u64, u32)>,
    size: usize,
}
impl Coordinates {
    fn new(width: usize, checks: &[Form]) -> Option<Self> {
        let mut free = (1u64 << width) - 1;
        if width > 16 {
            let mut pivots = Vec::new();
            for &eq in checks {
                let mut row = eq;
                row.reduce(&pivots);
                if row.0 != 0 {
                    let bit = 1 << row.0.ilog2();
                    free ^= bit;
                    pivots.push((bit, row));
                }
            }
        }
        let d = free.count_ones();
        if d > 16 {
            return None;
        }
        let low = (1 << d) - 1;
        let mut high = free & !low;
        let mut holes = low & !free;
        let mut moves = Vec::new();
        while high != 0 {
            let dest = holes.trailing_zeros();
            moves.push((1 << dest, high.trailing_zeros() - dest));
            holes &= holes - 1;
            high &= high - 1;
        }
        Some(Self {
            keep: low & free,
            moves,
            size: 1 << d,
        })
    }
    fn key(&self, a: u64) -> usize {
        let mut k = a & self.keep;
        for &(mask, shift) in &self.moves {
            k |= (a >> shift) & mask
        }
        k as usize
    }
}

fn table_varies(t: &Table, mask: u64) -> bool {
    t.masks.iter().any(|m| m & mask != 0)
}

fn varies(term: &Term, mask: u64) -> bool {
    mask & (term.target.0 | term.controls[0].0 | term.controls[1].0) != 0
}

// Table projections are per address; varying factors also multiply once
// per path. Charge three grouped visits per such operation as a margin.
// This estimate only extends the original allowance, never the hard cap.
fn extension(c: &Circuit, depth: usize, plan: &Plan, base: usize) -> usize {
    let paths = plan.count();
    let limit = ((base * paths).max(1).ilog2() as usize)
        .saturating_sub(3)
        .clamp(3, 8);
    let mut layout = [Table::default(), Table::default()];
    let mut sizes = [1usize, 1];
    if !plan.compiled.is_empty() {
        sizes = [0, 0];
        for t in &plan.compiled {
            sizes[usize::from(table_varies(t, plan.free))] += 1;
        }
    }
    let mask = plan.free;
    for term in &plan.terms {
        let k = usize::from(varies(term, mask));
        if !layout[k].push_mode::<false>(term, limit) {
            sizes[k] += 1;
            if sizes[0] + sizes[1] > 256 {
                return 0;
            }
            layout[k].masks.clear();
            layout[k].push_mode::<false>(term, limit);
        }
    }
    let cost = 3 * (sizes[0] + sizes[1] * (1 + paths));
    (crate::grouped::estimated_factor_visits(c, depth) / cost as f64) as usize
}

fn indexed(
    width: usize,
    plan: Plan,
    addresses: &[B],
    mut fits: impl FnMut(usize, &Plan) -> bool,
    index: Coordinates,
) -> Option<AmplitudeBatch> {
    // The probe requires repeats in a batch of at most 65,536, so
    // there are fewer than 65,536 distinct IDs. Reserve MAX for zero.
    let mut dictionary = vec![u16::MAX; index.size];
    let mut unique = Vec::new();
    let mut slots = Vec::with_capacity(addresses.len());
    for address in addresses {
        let a = u64::try_from(address).ok()?;
        let id = &mut dictionary[index.key(a)];
        if *id != u16::MAX {
            // An incompatible address can alias a compatible one.
            slots.push(if unique[*id as usize] == a {
                *id
            } else {
                u16::MAX
            });
        } else if plan.checks.iter().all(|eq| !eq.value(a)) {
            if !fits(unique.len() + 1, &plan) || unique.len() == usize::from(u16::MAX) {
                return None;
            }
            *id = unique.len() as u16;
            unique.push(a);
            slots.push(*id);
        } else {
            slots.push(u16::MAX)
        }
    }
    drop(dictionary);
    let n = unique.len();
    let method = plan.method();
    let amplitudes = evaluate(width, plan, n, n, unique.into_iter().enumerate())?;
    let values = slots
        .into_iter()
        .map(|id| {
            if id == u16::MAX {
                C::ZERO
            } else {
                amplitudes[id as usize]
            }
        })
        .collect();
    Some(AmplitudeBatch::new(method, values))
}

pub(in crate::core::compact) fn try_paths(
    c: &Circuit,
    depth: usize,
    addresses: &[B],
) -> Option<AmplitudeBatch> {
    if c.num_qubits >= 64
        || addresses.is_empty()
        || addresses.len() as u128 > (1u128 << c.num_qubits)
    {
        return None;
    }
    let mut plan = plan(c, depth)?;
    let repeats = likely_repeats(addresses, |a| plan.checks.iter().all(|eq| !eq.value(a)));
    // A small repeated set already has a cheap evaluator. Beyond the
    // global free-bit limit, local tables may still admit the batch.
    let bits = plan.free.count_ones() as usize;
    if bits > 1 && (!repeats || bits > MAX_FREE) {
        if let Some((remaining, tables)) =
            factor::prepare(&plan, addresses.len(), !repeats && plan.checks.is_empty())
        {
            plan.terms.clear();
            plan.free = remaining;
            plan.compiled = tables;
        }
    }
    read_paths(c, depth, addresses, plan, repeats)
}

fn read_paths(
    c: &Circuit,
    depth: usize,
    addresses: &[B],
    plan: Plan,
    repeats: bool,
) -> Option<AmplitudeBatch> {
    let method = plan.method();
    if plan.free.count_ones() as usize > MAX_FREE {
        return None;
    }
    let count = plan.count();
    let allowed = ((2u128 << c.num_qubits).min(1 << 20) as usize) / count;
    // A compiled residual contraction can have a smaller largest step.
    // Its actual step bound is enforced in evaluate before execution.
    let hard = if !plan.compiled.is_empty() && count >= 4 {
        MAX_WORK
    } else {
        MAX_WORK / count
    };
    let mut extra = None;
    let mut fits = |n: usize, plan: &Plan| {
        n <= allowed
            || (n <= hard && n <= *extra.get_or_insert_with(|| extension(c, depth, plan, allowed)))
    };
    let compatible = |a| plan.checks.iter().all(|eq| !eq.value(a));
    if repeats {
        if let Some(index) = Coordinates::new(c.num_qubits, &plan.checks) {
            return indexed(c.num_qubits, plan, addresses, fits, index);
        }
        let mut sorted = addresses
            .iter()
            .enumerate()
            .filter_map(|(i, x)| {
                let a = u64::try_from(x).expect("validated address");
                compatible(a).then_some((a, i))
            })
            .collect::<Vec<_>>();
        sorted.sort_unstable_by_key(|x| x.0);
        let groups = || sorted.chunk_by(|a, b| a.0 == b.0);
        let accepted = groups().count();
        if !fits(accepted, &plan) {
            return None;
        }
        let requests = groups().map(|g| (g[0].1, g[0].0));
        let mut values = evaluate(c.num_qubits, plan, addresses.len(), accepted, requests)?;
        for group in groups() {
            for &(_, i) in &group[1..] {
                values[i] = values[group[0].1];
            }
        }
        return Some(AmplitudeBatch::new(method, values));
    }
    // Without grouping, only scan twice if the conservative bound would
    // reject this batch. Keep a separate bound on the scan itself.
    let mut accepted = addresses.len();
    if plan.checks.is_empty() {
        if !fits(accepted, &plan) {
            return None;
        }
    } else if accepted > allowed {
        if addresses.len() > 1 << 20 {
            return None;
        }
        accepted = 0;
        for a in addresses {
            if compatible(u64::try_from(a).ok()?) {
                accepted += 1;
                if !fits(accepted, &plan) {
                    return None;
                }
            }
        }
        if accepted == 0 {
            return Some(AmplitudeBatch::new(method, vec![C::ZERO; addresses.len()]));
        }
    }
    let requests = addresses
        .iter()
        .enumerate()
        .map(|(i, a)| (i, u64::try_from(a).expect("validated address")));
    let values = evaluate(c.num_qubits, plan, addresses.len(), accepted, requests)?;
    Some(AmplitudeBatch::new(method, values))
}

fn evaluate(
    width: usize,
    plan: Plan,
    len: usize,
    accepted: usize,
    mut requests: impl Iterator<Item = (usize, u64)>,
) -> Option<Vec<C>> {
    let partial = !plan.compiled.is_empty();
    let count = plan.count();
    let compatible = |a| plan.checks.iter().all(|eq| !eq.value(a));
    let work = accepted * count;
    let limit = (work.ilog2() as usize).saturating_sub(3).clamp(3, 8);
    let mask = plan.free;
    let (mut shared, mut varying): (Vec<_>, Vec<_>) = if mask == 0 || plan.compiled.is_empty() {
        (plan.compiled, vec![])
    } else {
        plan.compiled
            .into_iter()
            .partition(|t| !table_varies(t, mask))
    };
    if shared.is_empty() {
        shared.push(Table::default());
    }
    if varying.is_empty() {
        varying.push(Table::default());
    }
    let offsets = assignments(mask);
    for term in plan.terms {
        let tables = if !varies(&term, mask) {
            &mut shared
        } else {
            &mut varying
        };
        if !tables.last_mut()?.push(&term, limit) {
            let mut next = Table::default();
            next.push(&term, limit);
            tables.push(next);
        }
        if shared.len() + varying.len() > 256 {
            return None;
        }
    }
    let varying = varying
        .into_iter()
        .filter(|t| !t.values.is_empty())
        .map(|table| {
            let mut indices = vec![0; count];
            table.project(plan.width, &offsets, |i, k| indices[i] = k);
            (table, indices)
        })
        .collect::<Vec<_>>();
    let mut contraction = if partial && accepted >= 256 {
        frontier::Frontier::bounded(count, &varying, MAX_WORK / accepted)
    } else {
        None
    };
    if accepted > MAX_WORK / count && accepted > MAX_WORK / contraction.as_ref()?.peak() {
        return None;
    }
    let chunk = contraction.as_ref().map_or(CHUNK / count, |f| f.chunk());
    let mut common = Vec::new();
    let mut addr = Vec::new();
    let mut positions = Vec::new();
    let mut v = Vec::new();
    let mut values = vec![C::ZERO; len];
    loop {
        positions.clear();
        addr.clear();
        for (i, a) in requests.by_ref() {
            if compatible(a) {
                positions.push(i);
                addr.push(a);
                if addr.len() == chunk {
                    break;
                }
            }
        }
        if addr.is_empty() {
            break;
        }
        common.clear();
        common.resize(addr.len(), C::ONE);
        for table in &shared {
            table.apply(width, &addr, &mut common);
        }
        if let Some(f) = &mut contraction {
            f.apply(width, &addr, &varying, &mut common);
        }
        if count == 1 || contraction.is_some() {
            for (&i, &value) in positions.iter().zip(&common) {
                values[i] = value;
            }
            continue;
        }
        v.clear();
        v.resize(addr.len() * count, C::ONE);
        for (table, indices) in &varying {
            table.project(width, &addr, |i, k| {
                for (v, &j) in v[i * count..(i + 1) * count].iter_mut().zip(indices) {
                    *v *= table.values[(k ^ j) as usize];
                }
            });
        }
        for ((&i, &value), paths) in positions.iter().zip(&common).zip(v.chunks_exact(count)) {
            values[i] = value * paths.iter().copied().sum::<C>();
        }
    }
    Some(values)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::types::{Operation, QubitPrep};
    use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
    fn add(c: &mut Circuit, g: Gate, w: &[u32], p: &[f32]) {
        c.steps
            .push(vec![Operation::new(g, w.to_vec(), p.to_vec())]);
    }
    #[test]
    fn exhaustive_paths_against_forward_evolution() {
        use Gate::*;
        let mut rng = StdRng::seed_from_u64(763);
        for seed in 0..32 {
            let mut c = Circuit::new(7);
            c.initial_preps = vec![Some(QubitPrep::One); 7];
            for i in 0..seed % 8 {
                add(&mut c, Ry, &[i], &[if i == 0 { 1e-15 } else { -0.71 }]);
            }
            add(&mut c, CX, &[0, 3], &[]);
            let mut wires = [0, 1, 2, 3, 4, 5, 6];
            for k in 0..6 {
                wires.shuffle(&mut rng);
                let [a, b, t, d, ..] = wires;
                add(&mut c, CY, &[d, b], &[]);
                add(&mut c, CCZPow, &[t, a, b], &[-0.21]);
                match (k + seed) % 4 {
                    0 => add(&mut c, CCNOT, &[a, b, t], &[]),
                    1 => add(&mut c, Rx, &[t], &[-1.1]),
                    2 => add(&mut c, Ry, &[t], &[0.89]),
                    _ => add(&mut c, H, &[t], &[]),
                }
                c.steps
                    .last_mut()
                    .unwrap()
                    .push(Operation::new(Y, vec![d], vec![]));
            }
            for end in [c.steps.len() - 3, c.steps.len()] {
                let s = c.run_pauli_sector_prefix(end, 128).unwrap();
                let addresses = (0..128u32).rev().map(B::from).collect::<Vec<_>>();
                for chunk in addresses.chunks(2) {
                    let batch = try_paths(&c, end, chunk).unwrap();
                    for (a, v) in chunk.iter().zip(batch.amplitudes()) {
                        assert!((s.amplitude(a).unwrap() - v).norm() < 2e-14);
                    }
                }
            }
        }
    }
    #[test]
    fn fixed_inputs_determine_sixteen_internal_bits() {
        let mut c = Circuit::new(48);
        add(&mut c, Gate::Ry, &[47], &[1e-20]);
        add(&mut c, Gate::CX, &[47, 32], &[]);
        for i in 0..16 {
            add(&mut c, Gate::H, &[i], &[]);
        }
        let p = plan(&c, usize::MAX).unwrap();
        assert_eq!(p.width, 64);
        assert_eq!(p.free, 0);
        let a = B::from((1u64 << 47) | (1 << 32) | 3);
        let addr = [a.clone(), B::from(1u64 << 32), a];
        let v = try_paths(&c, usize::MAX, &addr).unwrap();
        let amp = f64::from(1e-20f32) / 512.;
        assert!((v.amplitudes()[0].re / amp - 1.).abs() < 1e-14);
        assert_eq!(v.amplitudes()[1], C::ZERO);
        assert_eq!(v.amplitudes()[0], v.amplitudes()[2]);
        add(&mut c, Gate::H, &[16], &[]);
        assert!(plan(&c, usize::MAX).is_none());
    }
    #[test]
    fn decline_excessive_free_bits_and_invalid_columns() {
        let mut c = Circuit::new(16);
        c.initial_preps = vec![Some(QubitPrep::Plus); 16];
        add(&mut c, Gate::CX, &[0, 1], &[]);
        for i in 0..7 {
            add(&mut c, Gate::H, &[i], &[]);
        }
        assert!(try_paths(&c, 8, &[B::from(0u32)]).is_none());
        assert_eq!(plan(&c, 7).unwrap().count(), 64);
        c.steps.truncate(3);
        add(&mut c, Gate::CCNOT, &[0, 0, 1], &[]);
        assert!(plan(&c, 4).is_none());
        c.steps.pop();
        add(&mut c, Gate::Rx, &[16], &[1.]);
        assert!(plan(&c, 4).is_none());
    }

    #[test]
    fn compatible_batch_budget_and_all_zero_requests() {
        let mut c = Circuit::new(12);
        c.initial_preps = vec![Some(QubitPrep::Plus); 6];
        add(&mut c, Gate::CX, &[0, 1], &[]);
        for i in 0..4 {
            add(&mut c, Gate::Ry, &[i], &[-0.31]);
        }
        add(&mut c, Gate::X, &[10], &[]);
        let state = c.run_pauli_sector_prefix(usize::MAX, 4096).unwrap();
        assert_eq!(plan(&c, usize::MAX).unwrap().count(), 16);
        // Full vector with 64 compatible addresses, no compatible
        // addresses, then duplicates interspersed with incompatible ones.
        for mode in 0..3 {
            let a = (0..4096u32)
                .map(|i| {
                    B::from(match mode {
                        0 => i,
                        1 => i % 1024,
                        _ => (i % 31) + 1024 * (i % 2),
                    })
                })
                .collect::<Vec<_>>();
            let batch = try_paths(&c, usize::MAX, &a).unwrap();
            for (x, v) in a.iter().zip(batch.amplitudes()) {
                assert!((state.amplitude(x).unwrap() - v).norm() < 2e-14);
            }
        }
    }

    #[test]
    fn group_only_after_a_repeat_probe_and_enforce_exact_budget() {
        let mut c = Circuit::new(12);
        c.initial_preps = vec![Some(QubitPrep::Plus); 12];
        add(&mut c, Gate::CY, &[0, 1], &[]);
        for i in 0..4 {
            add(&mut c, Gate::Rx, &[i], &[1.2]);
        }
        let state = c.run_pauli_sector_prefix(usize::MAX, 4096).unwrap();
        for unique in [512u32, 513, 4096] {
            let a = (0..4096u32)
                .map(|i| B::from((i * 17) % unique))
                .collect::<Vec<_>>();
            let batch = read_paths(
                &c,
                usize::MAX,
                &a,
                plan(&c, usize::MAX).unwrap(),
                likely_repeats(&a, |_| true),
            );
            if unique > 512 {
                assert!(batch.is_none());
                continue;
            }
            for (x, v) in a.iter().zip(batch.unwrap().amplitudes()) {
                assert!((state.amplitude(x).unwrap() - v).norm() < 2e-14);
            }
        }
        for len in [1023, 1024, 65536, 65537] {
            assert_eq!(
                likely_repeats(&vec![B::from(7u32); len], |_| true),
                (1024..=65536).contains(&len)
            );
        }
    }

    #[test]
    fn nonpivot_coordinates_are_injective_on_an_affine_image() {
        // Five independent high bits. Low bits determined by affine
        // equations, with dependent rows and nonzero constants.
        let mut checks = Vec::new();
        for i in 0..14 {
            checks.push(Form(
                (1 << i) | if i % 3 == 0 { 1 << (14 + i % 5) } else { 0 },
                i % 2 == 1,
            ));
        }
        let mut row = checks[0];
        row.xor(checks[3]);
        checks.insert(0, row);
        let proj = Coordinates::new(19, &checks).unwrap();
        assert_eq!(proj.size, 32);
        let mut seen = vec![false; 32];
        for a in 0..1 << 19 {
            if checks.iter().all(|eq| !eq.value(a)) {
                assert!(!std::mem::replace(&mut seen[proj.key(a)], true));
            }
        }
        assert!(seen.iter().all(|x| *x));
        assert!(Coordinates::new(19, &checks[1..3]).is_none());
        assert!(Coordinates::new(19, &checks[1..4]).is_some());
        // A high surviving bit must fill a hole in the low bits.
        let proj = Coordinates::new(
            63,
            &(0..62).map(|i| Form(1 << i, false)).collect::<Vec<_>>(),
        )
        .unwrap();
        assert_eq!(proj.size, 2);
        assert_eq!(proj.key(1 << 62), 1);
    }

    #[test]
    fn incompatible_aliases_before_and_after_the_first_match() {
        let mut c = Circuit::new(20);
        add(&mut c, Gate::Ry, &[19], &[0.25]);
        add(&mut c, Gate::CY, &[19, 0], &[]);
        add(&mut c, Gate::H, &[18], &[]);
        let state = c.run_pauli_sector_prefix(usize::MAX, 16).unwrap();
        let pattern = [
            1,
            1 << 19,
            0,
            (1 << 19) | 1,
            1 << 18,
            1,
            (1 << 19) | (1 << 18) | 1,
            1 << 19,
        ];
        let addresses = (0..4096)
            .map(|i| B::from(pattern[i % pattern.len()] as u32))
            .collect::<Vec<_>>();
        let batch = try_paths(&c, usize::MAX, &addresses).unwrap();
        for (v, a) in batch.amplitudes().iter().zip(&addresses) {
            assert!((*v - state.amplitude(a).unwrap()).norm() < 1e-15);
        }
    }

    fn joined(w: usize, m: usize) -> Circuit {
        let mut c = Circuit::new(w);
        c.initial_preps = vec![Some(QubitPrep::Plus); w];
        for i in 1..w {
            add(&mut c, Gate::CY, &[0, i as u32], &[]);
        }
        for _ in 0..128 {
            add(&mut c, Gate::CZPow, &[0, 1], &[0.13]);
        }
        for i in 0..m {
            add(&mut c, Gate::Rx, &[i as u32], &[0.93]);
        }
        c
    }

    #[test]
    fn shared_tables_extend_the_relative_allowance() {
        let c = joined(12, 4);
        let state = c.run_pauli_sector_prefix(usize::MAX, 4096).unwrap();
        // 513 distinct addresses exceed the prior allowance of 512.
        for len in [513, 4096] {
            let addresses = (0..len)
                .map(|i| B::from((i % 513) as u32))
                .collect::<Vec<_>>();
            let v = try_paths(&c, usize::MAX, &addresses).unwrap();
            for (a, v) in addresses.iter().zip(v.amplitudes()) {
                assert!((state.amplitude(a).unwrap() - v).norm() < 2e-14);
            }
        }
    }

    #[test]
    fn extension_respects_absolute_path_cap() {
        let c = joined(18, 6);
        let plan = plan(&c, usize::MAX).unwrap();
        assert_eq!(plan.count(), 64);
        let n = (1 << 20) / 64;
        assert!(extension(&c, usize::MAX, &plan, n / 2) > n);
        let addresses = (0..=n).map(|i| B::from(i as u32)).collect::<Vec<_>>();
        let (rem, _) = factor::prepare(&plan, addresses.len(), false).unwrap();
        assert!((addresses.len() << rem.count_ones()) <= 1 << 20);
        assert!(read_paths(&c, usize::MAX, &addresses, plan, false).is_none());
        assert_eq!(
            try_paths(&c, usize::MAX, &addresses).unwrap().method(),
            AmplitudeBatchMethod::PartialPaths
        );
    }

    #[test]
    fn compiled_batch_cap_follows_largest_executed_step() {
        // Six residual bits in two independent tables. Largest step 16,
        // although enumeration would visit 64 joint assignments.
        let make = |split| {
            let table = |lo: u32, hi: u32| Table {
                masks: (lo..hi).map(|i| 1u64 << (i + 20)).collect(),
                values: vec![C::ONE; 1 << (hi - lo)],
            };
            Plan {
                compiled: if split {
                    vec![table(0, 4), table(4, 6)]
                } else {
                    vec![table(0, 6)]
                },
                width: 26,
                terms: vec![],
                free: 63 << 20,
                checks: vec![],
            }
        };
        let run = |split, n| evaluate(20, make(split), n, n, (0..n).map(|i| (i, i as u64)));
        let n = MAX_WORK / 16;
        let values = run(true, n).unwrap();
        let expected = (0..64).map(|_| C::ONE).sum::<C>();
        assert_eq!(values.len(), n);
        assert!(values.iter().all(|x| *x == expected));
        assert!(run(true, n + 1).is_none());
        assert!(run(false, MAX_WORK / 64 + 1).is_none());
    }
}
