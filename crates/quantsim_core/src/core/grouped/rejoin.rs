//! Ordered tensor products in fresh or retained factor storage.
use super::{Complex64, FactorState, GroupedState, SmallVec};

impl GroupedState {
    // For an unbounded join wider than any prior split, grow a donor supplying at least
    // a quarter of the output. Repeated growth at the same size after
    // splits can leave large pages resident in the allocator.
    #[cfg(not(target_arch = "wasm32"))]
    pub(super) fn grow_input(&mut self, inputs: &[u32], width: usize) -> Option<(usize, usize)> {
        // Below 8 MiB of output, measured savings were small.
        if self.dense_budget.is_some() || width <= self.widest_split || width < 19 {
            return None;
        }
        let len = 1usize.checked_shl(u32::try_from(width).ok()?)?;
        for &q in inputs {
            let slot = self.factor_index(q);
            if let FactorState::Group(v) = &mut self.factors[slot].state {
                if v.len() >= len / 4 && v.try_reserve_exact(len - v.len()).is_ok() {
                    return Some((slot, len));
                }
            }
        }
        None
    }

    pub(super) fn retained_input(&self, inputs: &[u32], width: usize) -> Option<(usize, usize)> {
        let len = 1usize.checked_shl(u32::try_from(width).ok()?)?;
        for &wire in inputs {
            let slot = self.factor_index(wire);
            if let FactorState::Group(v) = &self.factors[slot].state {
                if v.capacity() >= len {
                    return Some((slot, len));
                }
            }
        }
        None
    }

    // Called after all fallible reservations. Leave an empty vector where
    // the input used to be until its metadata is retired by the ordinary join.
    pub(super) fn expand_input(
        &mut self,
        inputs: &[u32],
        slot: usize,
        len: usize,
    ) -> Vec<Complex64> {
        let FactorState::Group(buf) = &mut self.factors[slot].state else {
            unreachable!()
        };
        let mut out = std::mem::take(buf);
        self.populate_product(inputs, len, &mut out);
        out
    }

    pub(super) fn populate_product(&self, inputs: &[u32], len: usize, out: &mut Vec<Complex64>) {
        let sources: SmallVec<[&[Complex64]; 3]> = inputs
            .iter()
            .rev()
            .map(|&q| self.factors[self.factor_index(q)].amplitudes())
            .collect();
        tensor(out, &sources, len);
    }
}

// Sources are listed from low to high bits. The empty slice marks the
// retained input. Every output keeps the original ordered product.
fn tensor(out: &mut Vec<Complex64>, sources: &[&[Complex64]], len: usize) {
    let retained = out.len();
    debug_assert_eq!(
        sources.iter().filter(|s| s.is_empty()).count(),
        usize::from(retained != 0)
    );
    debug_assert_eq!(
        len,
        sources
            .iter()
            .map(|s| if s.is_empty() { retained } else { s.len() })
            .product::<usize>()
    );
    assert!(len <= out.capacity());
    #[cfg(not(target_arch = "wasm32"))]
    if extend_product(out, sources, len) {
        return;
    }
    out.resize(len, Complex64::ZERO);
    product(out, sources, retained);
}

// Each wire field selects one entry. Preserve the original multiplication
// order, including the leading ONE for signed zeros.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn pair_entries<'a>(
    low: &'a [Complex64],
    high: &'a [Complex64],
) -> impl Fn(usize) -> Complex64 + 'a {
    let mask = low.len() - 1;
    let shift = low.len().trailing_zeros();
    move |i| (Complex64::ONE * low[i & mask]) * high[i >> shift]
}

// Initialize the appended rows directly, avoiding a separate clear of the
// largest part of a growing factor. An empty slice marks the retained input.
#[cfg(not(target_arch = "wasm32"))]
fn extend_product(out: &mut Vec<Complex64>, sources: &[&[Complex64]], len: usize) -> bool {
    use rayon::prelude::*;
    use std::{mem::MaybeUninit, slice};
    let [low, high] = sources else { return false };
    let n = out.len();
    let high_retained = high.is_empty();
    let width = if high_retained { low.len() } else { high.len() };
    if n == 0 || width < 2 || n / width < 2 || !super::ordered_norm::uses_parallel_tiles(len) {
        return false;
    }
    assert!(width.is_power_of_two() && n.is_power_of_two());
    assert_eq!(n.checked_mul(width), Some(len));
    assert!(len <= out.capacity());
    let ptr = out.as_mut_ptr();
    // SAFETY: split the allocation into the initialized prefix and a disjoint
    // suffix within its capacity. Neither slice outlives this exclusive borrow.
    let (head, tail) = unsafe {
        (
            slice::from_raw_parts_mut(ptr, n),
            slice::from_raw_parts_mut(ptr.add(n).cast::<MaybeUninit<Complex64>>(), len - n),
        )
    };
    if high_retained {
        // The tail reads high inputs starting at n / width. Expand the
        // remaining inputs in the prefix after all those reads finish.
        {
            let entry = pair_entries(low, head);
            tail.par_iter_mut().enumerate().for_each(|(i, z)| {
                z.write(entry(n + i));
            });
        }
        product(head, sources, n / width);
    } else {
        // Every row needs the entire low input. Write the last rows first,
        // then write the first two together so the input stays available.
        let (second, rest) = tail.split_at_mut(n);
        if !rest.is_empty() {
            let entry = pair_entries(head, &high[2..]);
            rest.par_iter_mut().enumerate().for_each(|(i, z)| {
                z.write(entry(i));
            });
        }
        write_halves(head, second, high[0], high[1], |z, v| {
            z.write(v);
        });
    }
    // SAFETY: every tail element was written, workers have joined, and
    // the prefix remains initialized. Unwinding leaves the length at n.
    unsafe { out.set_len(len) };
    true
}

#[cfg(not(target_arch = "wasm32"))]
fn write_halves<T: Send>(
    left: &mut [Complex64],
    right: &mut [T],
    a: Complex64,
    b: Complex64,
    write: impl Fn(&mut T, Complex64) + Sync,
) {
    use rayon::prelude::*;
    left.par_iter_mut()
        .zip_eq(right.par_iter_mut())
        .for_each(|(l, r)| {
            let v = Complex64::ONE * *l;
            *l = v * a;
            write(r, v * b);
        });
}

// Compute the product of the lower factors in one destination row. Each
// higher value multiplies this same row. Update it last, after all readers.
fn product(out: &mut [Complex64], sources: &[&[Complex64]], retained: usize) {
    let (&high, lows) = sources.split_last().unwrap();
    if lows.is_empty() {
        if high.is_empty() {
            for z in out {
                *z = Complex64::ONE * *z;
            }
        } else {
            for (z, &h) in out.iter_mut().zip(high) {
                *z = Complex64::ONE * h;
            }
        }
        return;
    }
    #[cfg(not(target_arch = "wasm32"))]
    if let (&[a, b], [low]) = (high, lows) {
        if low.is_empty() && super::ordered_norm::uses_parallel_tiles(out.len()) {
            let (left, right) = out.split_at_mut(retained);
            write_halves(left, right, a, b, |z, v| *z = v);
            return;
        }
    }
    if !high.is_empty() {
        let width = out.len() / high.len();
        let (low, rest) = out.split_at_mut(width);
        product(low, lows, retained);
        fill(rest, low, &high[1..]);
        for z in low {
            *z *= high[0];
        }
    } else {
        // High values occupy the head. The last row can hold the lower
        // product because (retained-1)*width >= retained for both sizes >=2.
        let width = out.len() / retained;
        debug_assert!(width >= 2 && retained >= 2);
        let last = out[retained - 1];
        let end = out.len() - width;
        debug_assert!(end >= retained);
        let (head, low) = out.split_at_mut(end);
        product(low, lows, 0);
        let mut rows = retained - 1;
        while rows > 1 {
            // Unread high values occupy [0,rows). Output rows starting
            // at ceil(rows/width) are disjoint from that entire interval.
            let start = rows.div_ceil(width);
            let (src, dst) = head[..rows * width].split_at_mut(start * width);
            fill(dst, low, &src[start..rows]);
            rows = start;
        }
        let first = head[0];
        fill(&mut head[..width], low, &[first]);
        for z in low {
            *z *= last;
        }
    }
}

fn fill(out: &mut [Complex64], low: &[Complex64], high: &[Complex64]) {
    debug_assert_eq!(out.len(), low.len() * high.len());
    #[cfg(not(target_arch = "wasm32"))]
    if super::ordered_norm::uses_parallel_tiles(out.len()) {
        use rayon::prelude::*;
        let mask = low.len() - 1;
        let shift = low.len().trailing_zeros();
        let update = |(i, v): (usize, &mut Complex64)| *v = low[i & mask] * high[i >> shift];
        out.par_iter_mut().enumerate().for_each(update);
        return;
    }
    for (row, &h) in out.chunks_exact_mut(low.len()).zip(high) {
        for (z, &l) in row.iter_mut().zip(low) {
            *z = l * h;
        }
    }
}
#[cfg(test)]
mod tests {
    use super::super::{Circuit, Gate, Operation};
    use super::*;

    fn bits(z: Complex64) -> (u64, u64) {
        (z.re.to_bits(), z.im.to_bits())
    }

    fn check_tensor(lengths: &[usize]) {
        let total = lengths.iter().product();
        let x = [
            0.,
            -0.,
            f64::from_bits(1),
            -f64::from_bits(1),
            0.3,
            -0.7,
            1.,
            -1.,
            f64::MIN_POSITIVE,
        ];
        let data: Vec<Vec<Complex64>> = lengths
            .iter()
            .enumerate()
            .map(|(k, &len)| {
                (0..len)
                    .map(|i| Complex64::new(x[(5 * i + 3 * k + 4) % 9], x[(i / 7 + 2 * k + 6) % 9]))
                    .collect()
            })
            .collect();
        let mut expected = vec![Complex64::ONE; total];
        let mut stride = 1;
        for src in &data {
            for (i, z) in expected.iter_mut().enumerate() {
                *z *= src[(i / stride) % src.len()];
            }
            stride *= src.len();
        }
        for keep in 0..=lengths.len() {
            let mut out = Vec::with_capacity(total + 8);
            if let Some(v) = data.get(keep) {
                out.extend_from_slice(v);
            }
            let ptr = out.as_ptr();
            let cap = out.capacity();
            let mut src: Vec<_> = data.iter().map(Vec::as_slice).collect();
            if let Some(s) = src.get_mut(keep) {
                *s = &[];
            }
            tensor(&mut out, &src, total);
            assert_eq!(out.len(), total);
            assert_eq!(out.as_ptr(), ptr);
            assert_eq!(out.capacity(), cap);
            for (&a, &b) in out.iter().zip(&expected) {
                assert_eq!(bits(a), bits(b));
            }
        }
    }

    #[test]
    fn retained_tensor_preserves_order_and_bits_in_every_position() {
        for s in [
            &[2, 2][..],
            &[2, 64],
            &[32, 2],
            &[16, 64],
            &[8, 2, 32],
            &[2, 4, 8, 16],
        ] {
            check_tensor(s);
        }
    }

    #[test]
    fn prefix_products_cover_all_small_shapes_and_orders() {
        for a in [2, 4, 8, 16] {
            for b in [2, 4, 8, 16] {
                for c in [2, 4, 8, 16] {
                    check_tensor(&[a, b, c]);
                }
            }
        }
        check_tensor(&[2, 2, 2, 2, 4, 8]);
    }

    #[test]
    #[cfg(not(target_arch = "wasm32"))]
    fn disjoint_parallel_ranges_match_ordered_products() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        pool.install(|| {
            check_tensor(&[2, 1 << 18]);
            check_tensor(&[1 << 10, 1 << 9]);
            check_tensor(&[8, 128, 512]);
        });
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn direct_expansion_matches_each_bit_on_both_sides_of_the_parallel_boundary() {
        // check_tensor exercises both donor positions and a fresh allocation,
        // checks capacity and address, and includes signed zeros and subnormals.
        for threads in [3, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    for shape in [
                        [4, 1 << 15],
                        [4, 1 << 16],
                        [1 << 16, 4],
                        [1 << 17, 2],
                        [512, 512],
                        [256, 1024],
                    ] {
                        check_tensor(&shape);
                    }
                });
        }
    }

    fn trees() -> Circuit {
        let mut c = Circuit::new(11);
        for root in [0, 3] {
            c.steps
                .push(vec![Operation::new(Gate::H, vec![root], vec![])]);
            for leaf in root + 1..root + 3 {
                c.steps
                    .push(vec![Operation::new(Gate::CX, vec![root, leaf], vec![])]);
            }
        }
        for (a, b) in [(0, 4), (0, 1), (3, 5)] {
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
        }
        c
    }

    fn live(state: &GroupedState, expected: u64) {
        assert_eq!(state.dense_budget.unwrap().live, expected);
        assert_eq!(
            state
                .factors
                .iter()
                .map(|f| f.state.dense_bytes())
                .sum::<u64>(),
            expected
        );
    }

    #[test]
    fn rejoin_keeps_live_capacity_and_retires_other_inputs() {
        let mut c = trees();
        // The second split would fit exactly with a fresh 16-entry
        // remainder. Keep a separate 4-entry factor live after the first
        // split to force both detachments to use the same allocation.
        let i = c.steps.len() - 1;
        c.steps
            .insert(i, vec![Operation::new(Gate::H, vec![6], vec![])]);
        c.steps
            .insert(i + 1, vec![Operation::new(Gate::CX, vec![6, 7], vec![])]);
        for op in [vec![0, 6], vec![0, 1, 5]] {
            let mut s = c
                .run_grouped_prefix_with_budget(c.steps.len(), Some(80 * 16))
                .unwrap();
            let mut reference = c.run_grouped_prefix(c.steps.len()).unwrap();
            live(&s, 68 * 16);
            let slot = s.factor_index(0);
            let ptr = s.factors[slot].amplitudes().as_ptr();
            assert_eq!(s.factors[slot].wires.len(), 4);
            let i = s.join(&op, &Gate::CCNOT).unwrap();
            let j = reference.join(&op, &Gate::CCNOT).unwrap();
            assert_eq!(s.factors[i].wires, reference.factors[j].wires);
            assert_eq!(s.factors[i].order, reference.factors[j].order);
            for (&a, &b) in s.factors[i]
                .amplitudes()
                .iter()
                .zip(reference.factors[j].amplitudes())
            {
                assert_eq!(bits(a), bits(b));
            }
            assert_eq!(s.factors[i].amplitudes().as_ptr(), ptr);
            live(&s, if op.len() == 2 { 64 * 16 } else { 68 * 16 });
        }
    }

    #[test]
    fn insufficient_or_unrelated_capacity_leaves_the_rejection_intact() {
        let c = trees();
        let mut state = c
            .run_grouped_prefix_with_budget(c.steps.len() - 1, Some(80 * 16))
            .unwrap();
        live(&state, 64 * 16);
        let order = state.next_order;
        for wires in [&[0, 1, 8][..], &[6, 7, 8, 9, 10]] {
            let err = state.join(wires, &Gate::CCNOT).unwrap_err();
            assert!(err.contains("dense-buffer limit"));
            live(&state, 64 * 16);
            assert_eq!(state.next_order, order);
        }
        assert!(state.retained_input(&[0], usize::BITS as usize).is_none());
        assert!(state.retained_input(&[0], usize::MAX).is_none());
        // A failed reservation leaves the sources available for a valid join.
        state.join(&[0, 1], &Gate::CX).unwrap();
        live(&state, 64 * 16);
    }

    #[test]
    #[cfg(not(target_arch = "wasm32"))]
    fn growth_checks_output_size_prior_splits_and_available_donor() {
        let mut c = Circuit::new(21);
        c.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        for q in 1..18 {
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])])
        }
        let mut s = c.run_grouped_prefix(c.steps.len()).unwrap();
        let slot = s.factor_index(0);
        let inputs = [18, 0];
        assert!(s.grow_input(&inputs, usize::BITS as usize).is_none());
        assert!(s.grow_input(&inputs, 21).is_none());
        assert!(s.grow_input(&[18, 19], 19).is_none());
        let before = s.factors[slot].amplitudes().to_vec();
        assert_eq!(s.grow_input(&inputs, 20), Some((slot, 1 << 20)));
        assert_eq!(s.factors[slot].amplitudes(), before);
        let mut limited = c
            .run_grouped_prefix_with_budget(c.steps.len(), Some(32 << 20))
            .unwrap();
        assert!(limited.grow_input(&inputs, 19).is_none());
        for _ in 0..2 {
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![0, 18], vec![])])
        }
        let mut split = c.run_grouped_prefix(c.steps.len()).unwrap();
        assert_eq!(split.widest_split, 19);
        assert_eq!(split.largest_group_size(), 18);
        assert_eq!(split.stored_amplitudes(), (1 << 18) + 6);
        assert!(split.grow_input(&inputs, 19).is_none());
        assert!(split.grow_input(&[18, 19, 0], 20).is_some());
    }
}
