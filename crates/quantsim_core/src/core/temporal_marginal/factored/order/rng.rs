//! Reproducible proposals for contraction orders and slices. The search uses
//! MT19937's integer-key initialization and 53-bit uniform draws so a seed
//! describes the same search on native, WebAssembly and the research harness.
pub(super) struct Rng {
    state: [u32; 624],
    index: usize,
}

impl Rng {
    pub(super) fn new(seed: u64) -> Self {
        let mut state = [0u32; 624];
        state[0] = 19_650_218;
        for i in 1..624 {
            let prior = state[i - 1];
            state[i] = 1_812_433_253u32
                .wrapping_mul(prior ^ (prior >> 30))
                .wrapping_add(i as u32);
        }
        let key = [seed as u32, (seed >> 32) as u32];
        let key_len = if key[1] == 0 { 1 } else { 2 };
        let mut i = 1;
        for j in 0..624 {
            let prior = state[i - 1];
            state[i] = (state[i] ^ (prior ^ (prior >> 30)).wrapping_mul(1_664_525))
                .wrapping_add(key[j % key_len])
                .wrapping_add((j % key_len) as u32);
            i += 1;
            if i == 624 {
                state[0] = state[623];
                i = 1;
            }
        }
        for _ in 0..623 {
            let prior = state[i - 1];
            state[i] = (state[i] ^ (prior ^ (prior >> 30)).wrapping_mul(1_566_083_941))
                .wrapping_sub(i as u32);
            i += 1;
            if i == 624 {
                state[0] = state[623];
                i = 1;
            }
        }
        state[0] = 1 << 31;
        Self { state, index: 624 }
    }

    fn word(&mut self) -> u32 {
        if self.index == 624 {
            for i in 0..624 {
                let bits =
                    (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % 624] & 0x7fff_ffff);
                self.state[i] = self.state[(i + 397) % 624]
                    ^ (bits >> 1)
                    ^ if bits & 1 != 0 { 0x9908_b0df } else { 0 };
            }
            self.index = 0;
        }
        let mut v = self.state[self.index];
        self.index += 1;
        v ^= v >> 11;
        v ^= (v << 7) & 0x9d2c_5680;
        v ^= (v << 15) & 0xefc6_0000;
        v ^ (v >> 18)
    }

    pub(super) fn random(&mut self) -> f64 {
        let hi = u64::from(self.word() >> 5);
        let lo = u64::from(self.word() >> 6);
        ((hi << 26) | lo) as f64 / (1u64 << 53) as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn order_draws_are_reproducible() {
        for (seed, first, after_twist) in [
            (29, 0.5481190538116991, 0.2580816516921315),
            (43, 0.038551839337380045, 0.10235057317781271),
            ((1 << 40) + 13, 0.6602644362508492, 0.47843267666060685),
        ] {
            let mut rng = Rng::new(seed);
            assert_eq!(rng.random(), first);
            for _ in 1..313 {
                rng.random();
            }
            assert_eq!(rng.random(), after_twist);
        }
    }
}
