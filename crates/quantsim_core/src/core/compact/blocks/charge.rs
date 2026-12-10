//! Fixed-population basis evolution followed by a product of local output rows.
mod exchange;
mod frame;
mod suffix;

use suffix::Suffix;

use super::{network, Circuit};
use crate::types::{Gate, Operation, QubitPrep};
use nalgebra::{Matrix2, Matrix4};
use num_complex::Complex64 as C;

const MAX_WORDS: usize = 1 << 16;
const MAX_VISITS: usize = 40_000_000;
// Each suffix row holds at most 64 KiB of complex doubles.
const MAX_FACTOR_BITS: u32 = 12;

enum Local {
    One(Matrix2<C>),
    Two(Matrix4<C>),
}

impl Local {
    // An unchanged basis bit can still control a gate or contribute a phase.
    // Detect changes from the exact matrix entries before conditioning the readout.
    fn mixing_wires(&self, a: u128, b: u128) -> u128 {
        match self {
            Self::One(m) => {
                if m[(0, 1)] != C::ZERO || m[(1, 0)] != C::ZERO {
                    a
                } else {
                    0
                }
            }
            Self::Two(m) => {
                let mut changes = 0;
                for col in 0..4 {
                    for row in 0..4 {
                        if m[(row, col)] != C::ZERO {
                            changes |= row ^ col;
                        }
                    }
                }
                (if changes & 2 != 0 { a } else { 0 }) | (if changes & 1 != 0 { b } else { 0 })
            }
        }
    }
}

fn local(c: &Circuit, op: &Operation) -> Option<Local> {
    match op.qubits.as_slice() {
        [_] => network::one_wire(c, op).map(Local::One),
        [_, _] if op.id == Gate::SWAP && op.params.is_empty() => {
            Some(Local::Two(Matrix4::from_fn(|r, c| {
                if r == (c / 2 + 2 * (c % 2)) {
                    C::ONE
                } else {
                    C::ZERO
                }
            })))
        }
        [_, _] => network::two_wire(c, op).map(Local::Two),
        _ => None,
    }
}

fn conserving(op: &Operation) -> bool {
    matches!(
        (&op.id, op.qubits.as_slice()),
        (Gate::Rz | Gate::Z | Gate::ZPow | Gate::SqrtZ, [_])
            | (
                Gate::CZ | Gate::CRz | Gate::CZPow | Gate::FSim | Gate::SYC | Gate::SWAP,
                [_, _]
            )
    )
}

// Pack physical bits in increasing wire order for a component table.
fn index(word: u128, mut mask: u128) -> usize {
    let mut out = 0;
    let mut digit = 1;
    while mask != 0 {
        let bit = mask & mask.wrapping_neg();
        if word & bit != 0 {
            out |= digit;
        }
        mask ^= bit;
        digit <<= 1;
    }
    out
}

// In sorted two-bit words, j is the highest bit of exactly j words.
// Complementing a word reverses the sort order for a sector with two holes.
fn update_two_positions(
    values: &mut [C],
    words: &[u128],
    n: usize,
    holes: bool,
    a: usize,
    b: usize,
    m: &Matrix4<C>,
) {
    let last = values.len() - 1;
    let slot = |u: usize, v: usize| {
        let hi = u.max(v);
        let rank = hi * (hi - 1) / 2 + u.min(v);
        if holes {
            last - rank
        } else {
            rank
        }
    };
    // Neither minority position touches this gate. Only a nonidentity
    // diagonal on that local state requires visiting these coefficients.
    let both = if holes { 3 } else { 0 };
    if m[(both, both)] != C::ONE {
        let mask = (1u128 << a) | (1u128 << b);
        let wanted = if holes { mask } else { 0 };
        for (&w, v) in words.iter().zip(values.iter_mut()) {
            if w & mask == wanted {
                *v *= m[(both, both)];
            }
        }
    }
    let opposite = 3 - both;
    if m[(opposite, opposite)] != C::ONE {
        values[slot(a, b)] *= m[(opposite, opposite)];
    }
    // For every other wire s there is exactly one 01/10 exchange pair.
    let (one, two) = if holes { (a, b) } else { (b, a) };
    for s in 0..n {
        if s == a || s == b {
            continue;
        }
        let (i, j) = (slot(s, one), slot(s, two));
        let (x, y) = (values[i], values[j]);
        values[i] = m[(1, 1)] * x + m[(1, 2)] * y;
        values[j] = m[(2, 1)] * x + m[(2, 2)] * y;
    }
}

// Keep suffix-active wires in the low bits, in their original relative order.
// A spectator configuration then occupies one contiguous interval of sector slots.
struct SectorOrder {
    active: u128,
    low: u128,
}

impl SectorOrder {
    fn new(active: u128) -> Self {
        Self {
            active,
            low: !u128::MAX.checked_shl(active.count_ones()).unwrap_or(0),
        }
    }

    fn wire(&self, q: u32) -> usize {
        if self.active == self.low {
            return q as usize;
        }
        let bit = 1u128 << q;
        let active_before = ((bit - 1) & self.active).count_ones();
        if bit & self.active != 0 {
            active_before as usize
        } else {
            (self.active.count_ones() + q - active_before) as usize
        }
    }

    fn pack(&self, mut word: u128) -> u128 {
        if self.active == self.low {
            return word;
        }
        let mut packed = 0;
        while word != 0 {
            packed |= 1u128 << self.wire(word.trailing_zeros());
            word &= word - 1;
        }
        packed
    }
}

pub(in super::super) struct ChargeState {
    words: Vec<u128>,
    values: Vec<C>,
    suffix: Suffix,
    order: SectorOrder,
    output_frame: u128,
}

impl ChargeState {
    // Called on a validated compact plan. Compete only for a grouped fallback.
    pub(in super::super) fn build(c: &Circuit, depth: usize, queries: usize) -> Option<Self> {
        let n = c.num_qubits;
        if n > 128 || c.initial_state.is_some() {
            return None;
        }
        let mut input = 0u128;
        for (q, prep) in c.initial_preps.iter().enumerate() {
            match prep.unwrap_or(QubitPrep::Zero) {
                QubitPrep::One => input |= 1u128 << q,
                QubitPrep::Zero => (),
                _ => return None,
            }
        }
        let steps = &c.steps[..depth];
        let mut ops = steps.iter().flatten().peekable();
        while let Some(op) = ops.next_if(|op| frame::flip(op)) {
            input ^= 1u128 << op.qubits[0];
        }
        let start = ops.clone();
        let mut gates = 0;
        let mut exchange = false;
        while let Some(op) = ops.next_if(|op| conserving(op)) {
            gates += 1;
            exchange |= matches!(op.id, Gate::FSim | Gate::SYC);
        }
        if ops.peek().is_some_and(|op| frame::flip(op)) {
            if let Some((length, initial_frame)) = frame::prefix(n, input, start.clone()) {
                if let Some(state) = Self::evolve(
                    c,
                    depth,
                    queries,
                    start.clone(),
                    length,
                    input,
                    initial_frame,
                ) {
                    return Some(state);
                }
            }
        }
        if !exchange || input == 0 || input.count_ones() as usize == n {
            return None;
        }
        Self::evolve(c, depth, queries, start, gates, input, 0)
    }

    fn evolve<'a>(
        c: &Circuit,
        depth: usize,
        queries: usize,
        start: impl Iterator<Item = &'a Operation> + Clone,
        gates: usize,
        physical_input: u128,
        mut frame: u128,
    ) -> Option<Self> {
        let n = c.num_qubits;
        let input = physical_input ^ frame;
        let weight = input.count_ones() as usize;
        // Number of basis strings of this weight, including the sparse-hole case.
        let mut count = 1;
        for i in 0..weight.min(n - weight) {
            count = count * (n - i) / (i + 1);
            if count > MAX_WORDS {
                return None;
            }
        }
        if count.saturating_mul(gates) > MAX_VISITS {
            return None;
        }
        let (suffix, order, row_visits) = Suffix::build(c, start.clone().skip(gates), queries)?;
        let join_work = if suffix.factors.is_empty() {
            1
        } else {
            // The largest spectator bucket contains C(m,r) words, where m
            // is the number of mixing wires and r is the closest feasible count to m/2
            // of whichever bit is rarer in the entire register.
            let m = order.active.count_ones() as usize;
            let r = (m / 2).min(weight.min(n - weight));
            let bucket = (0..r).fold(1usize, |size, i| size * (m - i) / (i + 1));
            let searches = if m == n {
                0
            } else {
                2 * count.ilog2() as usize + 2
            };
            bucket * m + searches
        };
        let work = count
            .saturating_mul(gates)
            .saturating_add(queries.saturating_mul(row_visits.saturating_add(join_work)));
        // Allow for address packing and arithmetic in each sector visit.
        if work > MAX_VISITS
            || (work as f64) * 8. >= crate::core::grouped::estimated_factor_visits(c, depth)
        {
            return None;
        }

        let input = order.pack(input);
        frame = order.pack(frame);
        let mut words = Vec::with_capacity(count);
        let mut word = (1u128 << weight) - 1;
        for i in 0..count {
            words.push(word);
            if i + 1 < count {
                // Next larger bit pattern with the same population (Gosper).
                let low = word & word.wrapping_neg();
                let next = word + low;
                word = next | (((next ^ word) >> 2) / low);
            }
        }
        let mut values = vec![C::ZERO; count];
        values[words.binary_search(&input).ok()?] = C::ONE;
        let slots =
            (weight.min(n - weight) != 2).then(|| exchange::ExchangeSlots::new(&words, n, weight));
        for op in start.take(gates) {
            let a = 1u128 << order.wire(op.qubits[0]);
            if frame::flip(op) {
                frame ^= a;
                continue;
            }
            match local(c, op)? {
                Local::One(m) => {
                    let flip = usize::from(frame & a != 0);
                    let diagonal = [m[(flip, flip)], m[(1 ^ flip, 1 ^ flip)]];
                    for (i, &w) in words.iter().enumerate() {
                        values[i] *= diagonal[usize::from(w & a != 0)];
                    }
                }
                Local::Two(m) => {
                    let b = 1u128 << order.wire(op.qubits[1]);
                    let flip = 2 * usize::from(frame & a != 0) + usize::from(frame & b != 0);
                    let m = if flip == 0 {
                        m
                    } else {
                        Matrix4::from_fn(|i, j| m[(i ^ flip, j ^ flip)])
                    };
                    if let Some(slots) = &slots {
                        slots.apply(
                            &mut values,
                            &words,
                            a.trailing_zeros() as usize,
                            b.trailing_zeros() as usize,
                            &m,
                        );
                    } else {
                        update_two_positions(
                            &mut values,
                            &words,
                            n,
                            weight != 2,
                            a.trailing_zeros() as usize,
                            b.trailing_zeros() as usize,
                            &m,
                        );
                    }
                }
            }
        }
        Some(Self {
            words,
            values,
            suffix,
            order,
            output_frame: frame,
        })
    }

    pub(in super::super) fn amplitude(&self, address: u128) -> C {
        let address = self.order.pack(address);
        if self.suffix.factors.is_empty() {
            return self
                .words
                .binary_search(&(address ^ self.output_frame))
                .map_or(C::ZERO, |i| {
                    self.suffix.apply_phase(self.values[i], address)
                });
        }
        let fixed = (address ^ self.output_frame) & !self.order.low;
        let last = fixed | self.order.low;
        let start = if fixed == 0 {
            0
        } else {
            self.words.partition_point(|&w| w < fixed)
        };
        let end = if last >= *self.words.last().unwrap() {
            self.words.len()
        } else {
            start + self.words[start..].partition_point(|&w| w <= last)
        };
        if start == end {
            return C::ZERO;
        }
        let rows: Vec<_> = self
            .suffix
            .factors
            .iter()
            .map(|f| (f.mask, f.row(address)))
            .collect();
        let mut sum = C::ZERO;
        let mut correction = C::ZERO;
        for (&w, &amp) in self.words[start..end].iter().zip(&self.values[start..end]) {
            let w = w ^ self.output_frame;
            if amp == C::ZERO {
                continue;
            }
            let term = rows
                .iter()
                .fold(amp, |v, (mask, row)| v * row[index(w, *mask)]);
            let y = term - correction;
            let next = sum + y;
            correction = (next - sum) - y;
            sum = next;
        }
        self.suffix.apply_phase(sum, address)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::compact::AmplitudeBatchMethod;

    #[test]
    fn suffix_wire_activity_follows_matrix_entries_in_operand_order() {
        let (a, b) = (1u128 << 121, 1u128 << 3);
        let tiny = C::new(1e-200, 0.);
        for col in 0..4 {
            for row in 0..4 {
                let mut m = Matrix4::identity();
                m[(row, col)] = tiny;
                let expected = [0, b, a, a | b][row ^ col];
                assert_eq!(Local::Two(m).mixing_wires(a, b), expected);
            }
        }
    }

    fn fixture(n: usize) -> Circuit {
        let mut c = Circuit::new(n);
        c.initial_preps = vec![Some(QubitPrep::Zero); n];
        c.initial_preps[2] = Some(QubitPrep::One);
        for r in 0..3 {
            for q in 0..n - 1 {
                c.steps.push(vec![Operation::new(
                    Gate::FSim,
                    vec![(q + 1) as u32, q as u32],
                    vec![0.39 + r as f32 * 0.17, 0.62],
                )]);
            }
        }
        c
    }

    #[test]
    fn two_positions_match_full_word_update_in_both_orders() {
        for n in [4, 7, 128] {
            let mask = u128::MAX >> (128 - n);
            for holes in [false, true] {
                let mut words = Vec::new();
                for hi in 1..n {
                    for lo in 0..hi {
                        let pair = (1 << hi) | (1 << lo);
                        words.push(if holes { mask ^ pair } else { pair });
                    }
                }
                words.sort_unstable();
                let input: Vec<_> = (0..words.len())
                    .map(|i| C::new(i as f64 + 0.25, 1.5 - i as f64))
                    .collect();
                // Distinct 01/10 entries detect a swapped operand or hole convention.
                let mut m = Matrix4::identity();
                m[(1, 1)] = C::new(0.2, 0.5);
                m[(1, 2)] = C::new(0.3, -0.4);
                m[(2, 1)] = C::new(-0.6, 0.7);
                m[(2, 2)] = C::new(-0.8, -0.1);
                for phase_on in [0, 3] {
                    m[(0, 0)] = C::ONE;
                    m[(3, 3)] = C::ONE;
                    m[(phase_on, phase_on)] = C::I;
                    for (a, b) in [(0, n - 1), (n - 1, 0), (2, 1)] {
                        let mut out = input.clone();
                        update_two_positions(&mut out, &words, n, holes, a, b, &m);
                        for (i, &word) in words.iter().enumerate() {
                            let local = (2 * ((word >> a) & 1) + ((word >> b) & 1)) as usize;
                            let expected = match local {
                                1 | 2 => {
                                    let partner =
                                        words.binary_search(&(word ^ (1 << a) ^ (1 << b))).unwrap();
                                    let (x, y) = if local == 1 {
                                        (input[i], input[partner])
                                    } else {
                                        (input[partner], input[i])
                                    };
                                    m[(local, 1)] * x + m[(local, 2)] * y
                                }
                                _ => input[i] * m[(local, local)],
                            };
                            assert_eq!(out[i], expected);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn sector_join_and_terminal_permutation_match_dense() {
        let mut c = fixture(13);
        c.steps
            .insert(0, vec![Operation::new(Gate::X, vec![7], vec![])]);
        c.steps.push(vec![
            Operation::new(Gate::Rz, vec![2], vec![0.41]),
            Operation::new(Gate::CRz, vec![5, 4], vec![-0.3]),
        ]);
        c.steps.push(vec![Operation::new(
            Gate::PhasedXPow,
            vec![3],
            vec![0.19, 0.5],
        )]);
        c.steps.push(vec![
            Operation::new(Gate::CY, vec![4, 3], vec![]),
            Operation::new(Gate::H, vec![6], vec![]),
        ]);
        c.steps
            .push(vec![Operation::new(Gate::SWAP, vec![6, 3], vec![])]);
        let d = c.steps.len();
        let view = c.prepare_amplitude_prefix(d).unwrap();
        assert_eq!(view.method(), AmplitudeBatchMethod::FixedCharge);
        let expected = c.run_readout_prefix(d).final_state_vector.unwrap();
        for (w, v) in expected.into_iter().enumerate() {
            let z = view.amplitude(w as u128).unwrap();
            assert!((z - C::new(v.re.into(), v.im.into())).norm() < 1e-6);
        }
        let queries = [4u32.into(), (1u32 << 12).into(), 4u32.into()];
        let batch = c.amplitudes_prefix(d, &queries).unwrap();
        assert_eq!(batch.method(), view.method());
        assert_eq!(batch.amplitudes(), view.amplitudes_wide(&queries).unwrap());
        assert!(view.amplitude(1 << 13).is_none());
    }

    #[test]
    fn oppositely_encoded_wires_survive_a_conflicting_exchange() {
        let mut c = fixture(13);
        for q in (1..13).step_by(2) {
            c.initial_preps[q] = Some(QubitPrep::One);
        }
        let fsim = |a, b| Operation::new(Gate::FSim, vec![a, b], vec![0.91, 0.31]);
        let x = |q| Operation::new(Gate::X, vec![q], vec![]);
        c.steps = std::mem::take(&mut c.steps)
            .into_iter()
            .flat_map(|column| {
                let q = column[0]
                    .qubits
                    .iter()
                    .copied()
                    .find(|q| q % 2 == 1)
                    .unwrap();
                [vec![x(q)], column, vec![x(q)]]
            })
            .collect();
        c.steps
            .push(vec![Operation::new(Gate::CRz, vec![7, 4], vec![0.86])]);
        let conserved = c.steps.len();
        // With the same frame, this bare gate now creates or destroys a pair.
        c.steps.push(vec![fsim(5, 6)]);
        c.steps.push(vec![Operation::new(Gate::H, vec![6], vec![])]);
        for depth in [conserved, c.steps.len()] {
            let view = c.prepare_amplitude_prefix(depth).unwrap();
            assert_eq!(view.method(), AmplitudeBatchMethod::FixedCharge);
            let expected = c.run_readout_prefix(depth).final_state_vector.unwrap();
            for (w, v) in expected.into_iter().enumerate() {
                assert!(
                    (view.amplitude(w as u128).unwrap() - C::new(v.re.into(), v.im.into())).norm()
                        < 1e-6
                );
            }
        }
        for w in 1..13 {
            c.steps.push(vec![fsim(0, w)]);
        }
        assert!(ChargeState::build(&c, c.steps.len(), 1).is_none());
    }

    #[test]
    fn original_sycamore_mixes_charge_before_exchanges() {
        use crate::circuit::CircuitData;
        let data: CircuitData = serde_json::from_str(include_str!(
            "../../../../circuits/sycamore_sampling_53.json"
        ))
        .unwrap();
        let mut circuit = Circuit::new(data.num_qubits);
        circuit.update_from_data(data).unwrap();
        assert!(ChargeState::build(&circuit, 45, 8).is_none());
        circuit.initial_preps = vec![None; 53];
        circuit.initial_preps[25] = Some(QubitPrep::One);
        circuit.initial_preps[26] = Some(QubitPrep::One);
        assert!(ChargeState::build(&circuit, 45, 8).is_none());
    }

    #[test]
    fn high_wire_high_weight_and_admission_limits() {
        let mut c = fixture(128);
        c.initial_preps.fill(Some(QubitPrep::One));
        c.initial_preps[127] = Some(QubitPrep::Zero);
        // A simple chain may select the cheaper MPS path in the public planner.
        let view = ChargeState::build(&c, c.steps.len(), 1).unwrap();
        let norm: f64 = (0..128)
            .map(|q| view.amplitude(u128::MAX ^ (1 << q)).norm_sqr())
            .sum();
        assert!((norm - 1.).abs() < 1e-12);
        assert_eq!(view.amplitude(0), C::ZERO);
        c.initial_preps[0] = Some(QubitPrep::Plus);
        assert!(ChargeState::build(&c, c.steps.len(), 1).is_none());
        c.initial_preps[..64].fill(Some(QubitPrep::Zero));
        assert!(ChargeState::build(&c, c.steps.len(), 1).is_none());
        let mut c = fixture(14);
        c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        for w in 1..14 {
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![0, w], vec![])]);
        }
        assert!(ChargeState::build(&c, c.steps.len(), 1).is_none());
    }
}
