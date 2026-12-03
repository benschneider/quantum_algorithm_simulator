//! Exact reference for a signed star with a final H on leaves 1 through k.
//! Read the authored signs directly: inputs occupy bits 0..100, and the
//! sign of edge (0,q) occupies bit 100+q-1. The hub is measured in Z.
use num_complex::{Complex, Complex64};
use rand::{rngs::StdRng, Rng, SeedableRng};

const WIRES: usize = 100;

pub(super) fn amplitude(k: usize, bit: &impl Fn(usize) -> bool, addr: u128) -> Complex64 {
    analytic(WIRES, k, bit, addr)
}

pub(super) fn analytic(n: usize, k: usize, bit: &impl Fn(usize) -> bool, addr: u128) -> Complex64 {
    assert!(k < n && n <= WIRES);
    let hub = addr & 1 != 0;
    let one = Complex::new(1i128, 0);
    let mut product = if hub && bit(0) { -one } else { one };
    // Sum each transformed leaf's two input terms before multiplying.
    // Every numerator has magnitude at most 2^k, with k <= 99.
    for q in 1..n {
        let y = addr & (1 << q) != 0;
        let sign = if bit(q) { -1 } else { 1 };
        let input_one = if hub {
            let edge = if bit(n + q - 1) { -1 } else { 1 };
            Complex::new(0, sign * edge)
        } else {
            Complex::new(sign, 0)
        };
        if q <= k {
            product *= if y { one - input_one } else { one + input_one };
        } else if y {
            product *= input_one;
        }
    }
    Complex64::new(product.re as f64, product.im as f64) * 2f64.powf(-0.5 * (n + k) as f64)
}

pub(super) fn shots(k: usize, bit: &impl Fn(usize) -> bool, seed: u64, count: usize) -> Vec<u128> {
    assert!((5..WIRES).contains(&k));
    let prep_word = (1..=k)
        .filter(|&q| bit(q))
        .fold(0, |word, q| word | (1u128 << q));
    let mut rng = StdRng::seed_from_u64(seed);
    (0..count)
        .map(|_| {
            // Local order after joining the star is [1,0,2,...,99]; leaf 1
            // is always mixed. All untransformed output bits are fair.
            let hub = rng.gen::<bool>();
            let mut address = u128::from(hub);
            for q in (k + 1)..WIRES {
                address |= u128::from(rng.gen::<bool>()) << q;
            }
            let targets = if k == 5 {
                // The five-H sampler consumes one ten-bit weight threshold.
                // For hub=1 the 32 target words each have weight 32.
                let draw = rng.gen::<u16>() >> 6;
                if hub {
                    u128::from(draw / 32) << 1
                } else {
                    prep_word
                }
            } else if hub {
                (1..=k).fold(0, |word, q| word | (u128::from(rng.gen::<bool>()) << q))
            } else {
                prep_word
            };
            address | targets
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn analytic_phases_and_shot_probabilities_match_direct_walsh_sums() {
        let n = 7;
        for mask in [0u32, 0x1fff, 0x1b65, 0x0e38] {
            let bit = |q| mask & (1u32 << q) != 0;
            for k in 1..n {
                let mixed = (1u128 << (k + 1)) - 2;
                let signed_word = (1..=k).filter(|&q| bit(q)).fold(0, |w, q| w | 1u128 << q);
                for y in 0..1u128 << n {
                    let (mut re, mut im) = (0i32, 0i32);
                    for input in 0..1u128 << k {
                        let x = (y & !mixed) | (input << 1);
                        let mut turns = 2 * (x & y & mixed).count_ones() as i32;
                        for q in 0..n {
                            if x & (1 << q) == 0 {
                                continue;
                            }
                            turns += 2 * i32::from(bit(q));
                            if q > 0 && x & 1 != 0 {
                                turns += if bit(n + q - 1) { -1 } else { 1 };
                            }
                        }
                        let term = [(1, 0), (0, 1), (-1, 0), (0, -1)][turns.rem_euclid(4) as usize];
                        re += term.0;
                        im += term.1;
                    }
                    let exact =
                        Complex64::new(re.into(), im.into()) * 2f64.powf(-0.5 * (n + k) as f64);
                    assert!((exact - analytic(n, k, &bit, y)).norm() < 2e-16);
                    // Denominator 2^(n+k) is common to every output word.
                    let integer_weight = if y & 1 != 0 {
                        1 << k
                    } else if y & mixed == signed_word {
                        1 << (2 * k)
                    } else {
                        0
                    };
                    assert_eq!(re * re + im * im, integer_weight);
                }
            }
        }
    }
}
