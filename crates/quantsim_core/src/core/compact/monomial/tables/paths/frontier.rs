//! Contract a sequence of tables, summing each binary variable after its
//! last occurrence. Compile transitions once for every compatible address.
use super::{Table, C, CHUNK, MAX_FREE};
type Factor = (Table, Vec<u8>);

struct Step {
    table: usize,
    // For each output lane, sum products of an input lane and a table value.
    products: Vec<(usize, u8)>,
    terms: usize,
}
pub(super) struct Frontier {
    steps: Vec<Step>,
    missing: usize,
    lanes: usize,
    prev: Vec<C>,
    next: Vec<C>,
    keys: Vec<u8>,
}
fn deposit(mut x: usize, mut mask: usize) -> usize {
    let mut a = 0;
    while mask != 0 {
        let bit = 1 << mask.trailing_zeros();
        if x & 1 != 0 {
            a |= bit;
        }
        mask ^= bit;
        x >>= 1;
    }
    a
}
fn extract(x: usize, mut mask: usize) -> usize {
    let mut v = 0;
    let mut pos = 1;
    while mask != 0 {
        let bit = 1 << mask.trailing_zeros();
        if x & bit != 0 {
            v |= pos;
        }
        mask ^= bit;
        pos <<= 1;
    }
    v
}
fn size(mask: usize) -> usize {
    1 << mask.count_ones()
}

impl Frontier {
    pub(super) fn bounded(count: usize, tables: &[Factor], limit: usize) -> Option<Self> {
        let greedy = Self::plan(count, tables);
        if limit >= count {
            return greedy;
        }
        let greedy = greedy.filter(|f| f.peak() <= limit);
        let masks = tables
            .iter()
            .map(|(_, keys)| {
                (0..count.ilog2())
                    .filter(|i| keys[1 << i] != 0)
                    .map(|i| 1usize << i)
                    .sum()
            })
            .collect::<Vec<_>>();
        if let Some((work, order)) = super::ready::order(&masks, count, limit) {
            if 2 * work <= count * tables.len()
                && greedy
                    .as_ref()
                    .is_none_or(|f| work < f.steps.iter().map(|s| s.products.len()).sum())
            {
                return Self::schedule(count, tables, Some(&order));
            }
        }
        greedy
    }
    fn plan(count: usize, tables: &[Factor]) -> Option<Self> {
        Self::schedule(count, tables, None)
    }
    fn schedule(count: usize, tables: &[Factor], order: Option<&[usize]>) -> Option<Self> {
        if count < 4 || tables.len() < 2 || tables.len() > 32 {
            return None;
        }
        let mut uses = [0usize; MAX_FREE];
        let mut available = Vec::new();
        let mut all = 0;
        for (j, (_, keys)) in tables.iter().enumerate() {
            let mut mask = 0;
            for (i, n) in uses.iter_mut().enumerate().take(count.ilog2() as usize) {
                if keys[1 << i] != 0 {
                    *n += 1;
                    mask |= 1 << i;
                }
            }
            all |= mask;
            available.push((j, mask));
        }
        let mut active = 0;
        let mut steps = Vec::new();
        let mut lanes = 1;
        let mut work = 0;
        while !available.is_empty() {
            let mut last = 0;
            for (i, &n) in uses.iter().enumerate() {
                if n == 1 {
                    last |= 1 << i;
                }
            }
            let k = if let Some(order) = order {
                available
                    .iter()
                    .position(|(j, _)| *j == order[steps.len()])?
            } else {
                available
                    .iter()
                    .enumerate()
                    .min_by_key(|(_, &(j, m))| {
                        let union = active | m;
                        (size(union & !(m & last)), size(union), j)
                    })?
                    .0
            };
            let (table, mask) = available.swap_remove(k);
            let final_bits = last & mask;
            let out = (active | mask) & !final_bits;
            for (i, n) in uses.iter_mut().enumerate() {
                if mask & (1 << i) != 0 {
                    *n -= 1;
                }
            }
            lanes = lanes.max(size(out));
            work += size(active | mask);
            if 2 * work > count * tables.len() {
                return None;
            }
            let terms = size(final_bits);
            let mut products = Vec::with_capacity(size(out) * terms);
            for i in 0..size(out) {
                for j in 0..terms {
                    let state = deposit(i, out) | deposit(j, final_bits);
                    products.push((extract(state, active), tables[table].1[state]));
                }
            }
            steps.push(Step {
                table,
                products,
                terms,
            });
            active = out;
        }
        debug_assert_eq!(active, 0);
        Some(Self {
            steps,
            missing: count / size(all),
            lanes,
            prev: Vec::new(),
            next: Vec::new(),
            keys: Vec::new(),
        })
    }
    pub(super) fn peak(&self) -> usize {
        self.steps.iter().map(|s| s.products.len()).max().unwrap()
    }
    pub(super) fn chunk(&self) -> usize {
        CHUNK / (2 * self.lanes)
    }
    pub(super) fn apply(
        &mut self,
        width: usize,
        addr: &[u64],
        tables: &[Factor],
        common: &mut [C],
    ) {
        let n = addr.len();
        self.prev.resize(self.lanes * n, C::ZERO);
        self.next.resize(self.lanes * n, C::ZERO);
        self.prev[..n].fill(C::from(self.missing as f64));
        self.keys.resize(n, 0);
        for step in &self.steps {
            let t = &tables[step.table].0;
            t.project(width, addr, |i, k| self.keys[i] = k);
            let row = |j: usize| &self.prev[j * n..(j + 1) * n];
            for (lane, products) in self
                .next
                .chunks_exact_mut(n)
                .zip(step.products.chunks_exact(step.terms))
            {
                let (j, k) = products[0];
                let prev = row(j);
                for i in 0..n {
                    lane[i] = prev[i] * t.values[(self.keys[i] ^ k) as usize];
                }
                for &(j, k) in &products[1..] {
                    let prev = row(j);
                    for i in 0..n {
                        lane[i] += prev[i] * t.values[(self.keys[i] ^ k) as usize];
                    }
                }
            }
            std::mem::swap(&mut self.prev, &mut self.next);
        }
        for (v, p) in common.iter_mut().zip(&self.prev) {
            *v *= p;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn factor(count: usize, scope: usize, j: usize) -> Factor {
        let mut masks = Vec::new();
        for i in 0..count.ilog2() as usize {
            if scope & (1 << i) != 0 {
                masks.push((1u64 << (17 + i)) | (0x1b13u64.rotate_left((j + i) as u32) & 0x1ffff));
            }
        }
        // A parity with several residual bits and a separate output bit.
        masks.push(((scope as u64) << 17) | (1 << 16));
        let values = (0..1 << masks.len())
            .map(|k| C::from_polar(0.83, 0.49 * (k + 1 + j) as f64))
            .collect();
        let t = Table { masks, values };
        let mut keys = vec![0; count];
        let offsets = (0..count).map(|i| (i as u64) << 17).collect::<Vec<_>>();
        t.project(23, &offsets, |i, k| keys[i] = k);
        (t, keys)
    }

    #[test]
    fn frontier_matches_joint_sum_including_unused_variables() {
        for scopes in [
            vec![3, 12, 6, 24],       // scrambled path
            vec![3, 6, 12, 9],        // ring and absent variables
            vec![3, 5, 9, 17, 33],    // star
            vec![1, 1, 2, 2, 12, 48], // separate components
            vec![7, 14, 28, 56],      // ternary factors
        ] {
            let tables = scopes
                .iter()
                .enumerate()
                .map(|(j, &s)| factor(64, s, j))
                .collect::<Vec<_>>();
            let mut plan = Frontier::plan(64, &tables).unwrap();
            assert!(2 * plan.chunk() * plan.lanes <= CHUNK);
            for n in [1, 17, 1025, 3] {
                let addr = (0..n).map(|i| (i * 19753) & 0x1ffff).collect::<Vec<_>>();
                let scale = C::new(0.3, -0.9);
                let mut out = vec![scale; addr.len()];
                for (a, v) in addr.chunks(plan.chunk()).zip(out.chunks_mut(plan.chunk())) {
                    plan.apply(17, a, &tables, v);
                }
                for (x, value) in addr.iter().zip(out) {
                    let expected = (0..64)
                        .map(|s| {
                            let a = x | (s << 17);
                            tables
                                .iter()
                                .map(|(t, _)| {
                                    let k = t.masks.iter().enumerate().fold(0usize, |k, (i, m)| {
                                        k | ((((m & a).count_ones() & 1) as usize) << i)
                                    });
                                    t.values[k]
                                })
                                .product::<C>()
                        })
                        .sum::<C>()
                        * scale;
                    assert!((value - expected).norm() < 2e-13);
                }
            }
        }
    }

    #[test]
    fn dense_factors_stay_on_joint_sum() {
        let tables = (0..4).map(|j| factor(16, 15, j)).collect::<Vec<_>>();
        assert!(Frontier::plan(16, &tables).is_none());
        assert!(Frontier::plan(16, &tables[..1]).is_none());
        let tables = (0..33).map(|j| factor(16, 1, j)).collect::<Vec<_>>();
        assert!(Frontier::plan(16, &tables).is_none());
    }
}
