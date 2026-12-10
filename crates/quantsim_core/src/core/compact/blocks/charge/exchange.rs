//! For each wire, the sorted sector slots in which its minority bit is present.
use super::{Matrix4, C, MAX_WORDS};

const _: () = assert!(MAX_WORDS <= u16::MAX as usize + 1);

pub(super) struct ExchangeSlots {
    wires: Vec<Vec<u16>>,
    holes: bool,
}

impl ExchangeSlots {
    pub(super) fn new(words: &[u128], n: usize, weight: usize) -> Self {
        let population = weight.min(n - weight);
        let holes = weight > n - weight;
        let flip = if holes { u128::MAX >> (128 - n) } else { 0 };
        let per_wire = words.len() * population / n;
        let mut wires: Vec<_> = (0..n).map(|_| Vec::with_capacity(per_wire)).collect();
        for (i, &word) in words.iter().enumerate() {
            let mut occupied = word ^ flip;
            while occupied != 0 {
                wires[occupied.trailing_zeros() as usize].push(i as u16);
                occupied &= occupied - 1;
            }
        }
        Self { wires, holes }
    }

    pub(super) fn apply(
        &self,
        values: &mut [C],
        words: &[u128],
        a: usize,
        b: usize,
        m: &Matrix4<C>,
    ) {
        let (rare, common) = if self.holes { (0, 3) } else { (3, 0) };
        let mask = (1u128 << a) | (1u128 << b);
        if m[(common, common)] != C::ONE {
            let background = if self.holes { mask } else { 0 };
            for (v, &w) in values.iter_mut().zip(words) {
                if w & mask == background {
                    *v *= m[(common, common)];
                }
            }
        }
        let (first, second) = if self.holes { (a, b) } else { (b, a) };
        let minority_on = |i: usize, bit: u128| (words[i] & bit != 0) != self.holes;
        let first_bit = 1u128 << first;
        let second_bit = 1u128 << second;
        let mut partners = self.wires[second]
            .iter()
            .map(|&i| i as usize)
            .filter(|&i| !minority_on(i, first_bit));
        for &slot in &self.wires[first] {
            let i = slot as usize;
            if minority_on(i, second_bit) {
                if m[(rare, rare)] != C::ONE {
                    values[i] *= m[(rare, rare)];
                }
                continue;
            }
            // Removing the same two wire positions preserves numerical order
            // on each list. Their remaining spectator assignments match in order.
            let j = partners.next().expect("01 and 10 have equal sector size");
            let (x, y) = (values[i], values[j]);
            values[i] = m[(1, 1)] * x + m[(1, 2)] * y;
            values[j] = m[(2, 1)] * x + m[(2, 2)] * y;
        }
    }
}
