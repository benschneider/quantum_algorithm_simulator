//! Count distinct projected keys in a bounded set of sorted query addresses.
use std::collections::HashSet;

const EMPTY: u16 = u16::MAX;
const _: () = assert!(super::MAX_QUERIES < EMPTY as usize);

#[derive(Default)]
pub(super) struct Scratch {
    // Slot indices reference the original addresses, so collisions can be
    // resolved exactly without storing a second set of 128-bit keys.
    slots: Vec<u16>,
    fallback: HashSet<u128>,
}

fn bucket(key: u128, shift: u32) -> usize {
    let low = (key as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let high = ((key >> 64) as u64).wrapping_mul(0xd6e8_feb8_6659_fd93);
    ((low ^ high) >> shift) as usize
}

impl Scratch {
    pub(super) fn count(&mut self, addresses: &[u128], mask: u128, upper: usize) -> usize {
        let len = 4 * upper.next_power_of_two();
        self.slots.resize(len, EMPTY);
        self.slots.fill(EMPTY);
        let shift = 64 - len.trailing_zeros();
        let mut count = 0;
        let mut previous = !(addresses[0] & mask);
        'keys: for (index, &address) in addresses.iter().enumerate() {
            let key = address & mask;
            if key == previous {
                continue;
            }
            previous = key;
            let start = bucket(key, shift);
            for delta in 0..16 {
                let slot = &mut self.slots[(start + delta) & (len - 1)];
                if *slot == EMPTY {
                    *slot = index as u16;
                    count += 1;
                    if count == upper {
                        return count;
                    }
                    continue 'keys;
                }
                if addresses[*slot as usize] & mask == key {
                    continue 'keys;
                }
            }
            // A clustered hash distribution cannot cause a quadratic scan.
            self.fallback.clear();
            self.fallback.extend(addresses.iter().map(|&v| v & mask));
            return self.fallback.len();
        }
        count
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    #[test]
    fn full_width_masks_and_changing_table_sizes_match_a_set() {
        let mut rng = StdRng::seed_from_u64(1210);
        let mut draw = || (u128::from(rng.next_u64()) << 64) | u128::from(rng.next_u64());
        let mut scratch = Scratch::default();
        for n in [1, 2, 7, 64, 255, 1024, super::super::MAX_QUERIES, 13] {
            let mut addresses: Vec<_> = (0..n).map(|_| draw()).collect();
            addresses[0] = u128::MAX;
            addresses.sort_unstable();
            for mask in [
                0,
                u128::MAX,
                1 << 127,
                (1 << 63) | (1 << 64),
                u64::MAX.into(),
            ]
            .into_iter()
            .chain((0..48).map(|i| (0..i % 7 + 1).fold(u128::MAX, |m, _| m & draw())))
            {
                let upper = 1usize
                    .checked_shl(mask.count_ones())
                    .unwrap_or(usize::MAX)
                    .min(n);
                let set: HashSet<_> = addresses.iter().map(|&v| v & mask).collect();
                assert_eq!(scratch.count(&addresses, mask, upper), set.len());
            }
        }
    }

    #[test]
    fn clustered_buckets_fall_back_to_full_keys_and_reuse_scratch() {
        let mut scratch = Scratch::default();
        // 32 keys collide in the final bucket of a 128-slot table. This
        // exercises wraparound, then the full-set fallback after 16 probes.
        let keys: Vec<_> = (0..65536)
            .filter(|&i| bucket(i, 57) == 127)
            .take(32)
            .collect();
        assert_eq!(keys.len(), 32);
        assert_eq!(scratch.count(&keys, u128::MAX, 32), 32);
        assert_eq!(scratch.fallback.len(), 32);
        assert_eq!(scratch.count(&[1, 2, 3, 4], 1, 2), 2);
        assert_eq!(scratch.count(&keys[..19], u128::MAX, 19), 19);
        assert_eq!(scratch.fallback.len(), 19);
    }
}
