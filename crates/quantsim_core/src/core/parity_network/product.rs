//! Products and their derivatives for one variable elimination step.
//! Each joint assignment reads one entry per input. Two consecutive
//! assignments contribute to the same output, except for the final scalar.
use super::{Bucket, C};

#[inline(always)]
fn product<const REVERSE: bool, const FOLD: bool>(
    a: &mut [C],
    adj: &mut [C],
    out: usize,
    ids: &[u32],
    prefix: &mut [C],
    first: &mut C,
    odd: bool,
) {
    // Start at the first value and retain the original multiplication order.
    // An empty product is one. During reverse propagation the left prefix
    // and the incoming derivative times the right suffix omit the current
    // factor. This also handles zero factors without division.
    if !REVERSE {
        let prod = if let Some((&first, rest)) = ids.split_first() {
            rest.iter()
                .fold(a[first as usize], |p, &j| p * a[j as usize])
        } else {
            C::ONE
        };
        if !FOLD {
            a[out] += prod;
        } else if odd {
            // Finish the original sum before accumulating into its consumer.
            a[out] += *first + prod;
        } else {
            *first = C::ZERO + prod;
        }
        return;
    }
    if ids.is_empty() {
        return;
    }
    // prefix[j] is the product of all inputs up to j, inclusive.
    if ids.len() >= 2 {
        prefix[0] = a[ids[0] as usize];
        for i in 1..ids.len() - 1 {
            prefix[i] = prefix[i - 1] * a[ids[i] as usize];
        }
    }
    let mut r = adj[out];
    for i in (1..ids.len()).rev() {
        let j = ids[i] as usize;
        adj[j] += prefix[i - 1] * r;
        r *= a[j];
    }
    adj[ids[0] as usize] += r;
}
impl Bucket {
    pub(super) fn apply<const REVERSE: bool>(
        &self,
        a: &mut [C],
        adj: &mut [C],
        indices: &mut [u32],
        prefix: &mut [C],
    ) {
        if self.fold != 0 {
            self.eval::<REVERSE, true>(a, adj, indices, prefix)
        } else {
            self.eval::<REVERSE, false>(a, adj, indices, prefix)
        }
    }
    fn eval<const REVERSE: bool, const FOLD: bool>(
        &self,
        a: &mut [C],
        adj: &mut [C],
        indices: &mut [u32],
        prefix: &mut [C],
    ) {
        match self.inputs {
            1 => self.pairs::<1, REVERSE, FOLD>(a, adj),
            2 => self.pairs::<2, REVERSE, FOLD>(a, adj),
            3 => self.pairs::<3, REVERSE, FOLD>(a, adj),
            4 => self.pairs::<4, REVERSE, FOLD>(a, adj),
            5 => self.pairs::<5, REVERSE, FOLD>(a, adj),
            _ => {
                let mut first = C::ZERO;
                self.general::<FOLD>(indices, |out, ids, odd| {
                    product::<REVERSE, FOLD>(a, adj, out, ids, prefix, &mut first, odd)
                });
            }
        }
    }
    fn pairs<const N: usize, const REVERSE: bool, const FOLD: bool>(
        &self,
        a: &mut [C],
        adj: &mut [C],
    ) {
        let mut first = C::ZERO;
        self.fixed::<N, FOLD>(|out, ids, odd| {
            product::<REVERSE, FOLD>(a, adj, out, ids, &mut [C::ZERO; N], &mut first, odd);
        });
    }
    fn fixed<const N: usize, const FOLD: bool>(&self, mut f: impl FnMut(usize, &[u32; N], bool)) {
        let mut ids: [u32; N] = self.steps[..N].try_into().unwrap();
        // The low bits contribute the same offsets in every block. Keep
        // these offsets and the short prefixes on the stack. Since states
        // and B are powers of two, only the first block can be short.
        const B: usize = 4;
        let n = B.min(self.states);
        let mut lows = [[0u32; N]; B];
        for x in 1..n {
            let start = (x.trailing_zeros() as usize + 1) * N;
            let steps = &self.steps[start..start + N];
            for j in 0..N {
                lows[x][j] = lows[x - 1][j].wrapping_add(steps[j]);
            }
        }
        // The two pairs in each four-state block have adjacent outputs,
        // except when folding output bit zero, when they share one output.
        let stride = usize::from(!FOLD || self.fold != 1);
        let mut block = |start, ids: &[u32; N], lows: &[[u32; N]]| {
            for (k, low) in lows.iter().enumerate() {
                let mut current = [0; N];
                for j in 0..N {
                    current[j] = ids[j].wrapping_add(low[j]);
                }
                f(start + (k / 2) * stride, &current, k % 2 == 1);
            }
        };
        block(self.output, &ids, &lows[..n]);
        // Advance from the block base to its last element, then across the
        // carry to the next base. Outputs and input updates stay in the
        // same order as the general traversal.
        for x in 1..self.states / B {
            let start = ((x * B).trailing_zeros() as usize + 1) * N;
            let steps = &self.steps[start..start + N];
            for j in 0..N {
                ids[j] = ids[j].wrapping_add(steps[j]).wrapping_add(lows[B - 1][j]);
            }
            block(self.target::<FOLD>(x * 2), &ids, &lows);
        }
    }

    #[inline]
    fn target<const FOLD: bool>(&self, x: usize) -> usize {
        if FOLD {
            let mask = self.fold as usize - 1;
            self.output + (x & mask) + ((x >> 1) & !mask)
        } else {
            self.output + x
        }
    }

    fn general<const FOLD: bool>(
        &self,
        indices: &mut [u32],
        mut f: impl FnMut(usize, &[u32], bool),
    ) {
        let ids = &mut indices[..self.inputs];
        ids.copy_from_slice(&self.steps[..self.inputs]);
        f(self.output, ids, false);
        for x in 1..self.states {
            let k = x.trailing_zeros() as usize;
            let start = (k + 1) * self.inputs;
            for (i, &step) in ids.iter_mut().zip(&self.steps[start..start + self.inputs]) {
                *i = i.wrapping_add(step);
            }
            f(self.target::<FOLD>(x / 2), ids, x % 2 != 0);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::parity_network::{ParityPlan, Table, MAX_ENTRIES};
    #[test]
    fn relative_steps_match_individual_bit_projections() {
        let mut plan = ParityPlan::new(0, 0, &[], &[]).unwrap();
        // Different input orders, unaligned starting offsets, and one
        // conditioned variable (17) which is absent from the bucket.
        let scope = vec![3, 2, 6, 8, 0, 9, 4, 1, 5, 7];
        let tables = vec![
            Table {
                scope: vec![7, 9, 1, 5, 3],
                producer: 29,
            },
            Table {
                scope: vec![2, 17, 8, 0, 4, 6],
                producer: MAX_ENTRIES - 64,
            },
            Table {
                scope: vec![],
                producer: 0,
            },
        ];
        plan.bucket(tables.clone(), scope.clone()).unwrap();
        let b = plan.buckets.last().unwrap();

        let mut x = 0;
        b.fixed::<3, false>(|out, indices, _| {
            assert_eq!(out, b.output + x / 2);
            for (t, &idx) in tables.iter().zip(indices) {
                let mut expected = t.producer;
                for (bit, var) in t.scope.iter().enumerate() {
                    if let Some(k) = scope.iter().position(|v| v == var) {
                        expected += ((x >> k) & 1) << bit;
                    }
                }
                assert_eq!(idx as usize, expected);
            }
            x += 1;
        });
        assert_eq!(x, 1 << scope.len());
    }

    // Compare a fused product to the same two buckets executed separately.
    // Exercise every possible removed axis, all arities including the general
    // loop, and the signed zeros and subnormals of the projection regression.
    fn check_pair(plan: &mut ParityPlan, width: usize, inputs: &[C], seeds: &[C]) {
        let b = plan.buckets.last().unwrap();
        let count = b.inputs;
        let output = b.output;
        let size = b.states / 4;
        if size == 0 {
            return;
        }
        let mut ids = vec![0; count.max(1)];
        let mut prefix = vec![C::ZERO; count.max(1)];
        for bit in 0..width - 1 {
            let scope = std::iter::once(bit)
                .chain((0..width - 1).filter(|&i| i != bit))
                .collect();
            plan.bucket(
                vec![Table {
                    scope: (0..width - 1).collect(),
                    producer: output,
                }],
                scope,
            )
            .unwrap();
            let sum = plan.buckets.pop().unwrap();
            let b = plan.buckets.last_mut().unwrap();
            let mut want = vec![C::ZERO; plan.entries];
            want[..output].copy_from_slice(&inputs[..output]);
            let mut grad = vec![C::ZERO; plan.entries];
            let mut got = want[..output + size].to_vec();
            let mut adj = grad[..output + size].to_vec();
            for i in 0..size {
                // Incoming adjoints are accumulated from positive zero.
                let d = C::ZERO + seeds[output + i];
                grad[sum.output + i] = d;
                adj[output + i] = d;
            }
            b.apply::<false>(&mut want, &mut grad, &mut ids, &mut prefix);
            sum.apply::<false>(&mut want, &mut grad, &mut ids, &mut prefix);
            sum.apply::<true>(&mut want, &mut grad, &mut ids, &mut prefix);
            b.apply::<true>(&mut want, &mut grad, &mut ids, &mut prefix);
            b.fold = sum.steps[1];
            b.apply::<false>(&mut got, &mut adj, &mut ids, &mut prefix);
            b.apply::<true>(&mut got, &mut adj, &mut ids, &mut prefix);
            b.fold = 0;
            let bits = |c: &C| (c.re.to_bits(), c.im.to_bits());
            assert!(want[sum.output..]
                .iter()
                .map(bits)
                .eq(got[output..].iter().map(bits)));
            assert!(grad[..output]
                .iter()
                .map(bits)
                .eq(adj[..output].iter().map(bits)));
            plan.entries -= size;
        }
    }

    // Compare both traversals to independent bit projections and the former
    // product rule. Exercise scalar buckets, short blocks, multiple carries,
    // repeated contributions, and input counts outside the specialized range.
    #[test]
    fn blocked_products_preserve_values_and_pullbacks_bit_for_bit() {
        let pool = [
            0.,
            -0.,
            f64::from_bits(1),
            -f64::MIN_POSITIVE,
            0.12,
            -0.41,
            0.97,
            -1.,
        ];
        let mut seed = 311u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            pool[(seed as usize >> 4) % pool.len()]
        };
        for width in [0, 1, 2, 3, 4, 6, 10] {
            for count in [0, 1, 2, 3, 4, 5, 6, 9] {
                let mut plan = ParityPlan::new(0, 0, &[], &[]).unwrap();
                let scope: Vec<_> = (0..width).collect();
                let mut tables = vec![];
                for j in 0..count {
                    let mut vars: Vec<_> =
                        scope.iter().copied().filter(|x| (x + j) % 3 != 1).collect();
                    if j % 2 == 1 {
                        vars.reverse();
                    }
                    if j % 3 == 0 {
                        vars.push(width);
                    } // conditioned to zero
                    let offset = plan.allocate(1 << vars.len()).unwrap();
                    tables.push(Table {
                        producer: offset,
                        scope: vars,
                    });
                }
                plan.bucket(tables.clone(), scope).unwrap();
                let b = plan.buckets.last().unwrap();
                let mut a = vec![C::ZERO; plan.entries];
                let mut adj = a.clone();
                for slot in a[..b.output].iter_mut().chain(adj[b.output..].iter_mut()) {
                    *slot = C::new(next(), next());
                }
                let mut want = a.clone();
                let mut want_adj = adj.clone();
                let mut ids = vec![0u32; count];
                let mut prefix = vec![C::ZERO; count];
                b.apply::<false>(&mut a, &mut adj, &mut ids, &mut prefix);
                b.apply::<true>(&mut a, &mut adj, &mut ids, &mut prefix);
                for x in 0..b.states {
                    let out = b.output + x / 2;
                    let mut prod = C::ONE;
                    for (i, t) in tables.iter().enumerate() {
                        let mut j = t.producer;
                        for (k, axis) in t.scope.iter().enumerate() {
                            j += ((x >> axis) & 1) << k;
                        }
                        ids[i] = j as u32;
                        prefix[i] = prod;
                        prod *= want[j];
                    }
                    want[out] += prod;
                    let mut right = want_adj[out];
                    for (&j, &left) in ids.iter().zip(&prefix).rev() {
                        want_adj[j as usize] += left * right;
                        right *= want[j as usize];
                    }
                }
                let bits = |v: C| (v.re.to_bits(), v.im.to_bits());
                for (&v, &w) in a.iter().chain(&adj).zip(want.iter().chain(&want_adj)) {
                    assert_eq!(bits(v), bits(w), "width {width}, inputs {count}");
                }
                check_pair(&mut plan, width, &a, &adj);
            }
        }
    }
}
