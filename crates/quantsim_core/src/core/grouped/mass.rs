//! Ordered squared magnitudes on a fixed binary spacing.
use num_complex::Complex64;

pub(super) const FRACTION: u64 = (1 << 52) - 1;
pub(super) const LANES: usize = 4;

// Within a single normal exponent, the first half-ULP tie makes the two
// trajectories' separation even. Later terms preserve that even separation.
// Adjacent endpoints therefore certify that every increment was independent
// of parity. Nonnegative terms keep every intermediate result in the same
// exponent if the odd endpoint stays there. The caller checks that the total
// increment also fits at the true starting point. Always consume the iterator,
// as the caller may also be updating the amplitudes.
#[inline(always)]
pub(super) fn independent_units<const N: usize>(
    base: u64,
    blocks: impl Iterator<Item = [f64; N]>,
) -> Option<u64> {
    const { assert!(N == 2 || N == 4) };
    let mut even = [f64::from_bits(base); N];
    let mut odd = [f64::from_bits(base + 1); N];
    for terms in blocks {
        for i in 0..N {
            even[i] += terms[i];
            odd[i] += terms[i];
        }
    }
    // With two lanes combine the exponent and adjacency checks before
    // branching. A failed lane may wrap its increment, which is discarded.
    // Each accepted increment fits in 52 bits. Four lanes keep early exit.
    let mut units = 0u64;
    let mut invalid = 0u64;
    for (even, odd) in even.into_iter().zip(odd) {
        let end = even.to_bits();
        invalid |= ((odd.to_bits() ^ base) & !FRACTION) | (end.wrapping_add(1) ^ odd.to_bits());
        if N > 2 && invalid != 0 {
            return None;
        }
        units = units.wrapping_add(end.wrapping_sub(base));
    }
    (invalid == 0).then_some(units)
}

fn term<const CANONICALIZE: bool>(z: &mut Complex64) -> f64 {
    if CANONICALIZE {
        *z += Complex64::ZERO;
    }
    z.norm_sqr()
}

// Native formulas with an explicit positive zero on the first product
// already match the registry's zero signs. Skip the redundant writes.
// A 48-entry read-only block amortizes the checks on these small factors.
pub(super) fn pair_sum<const POSITIVE_ZEROS: bool>(values: &mut [Complex64]) -> f64 {
    if POSITIVE_ZEROS && cfg!(all(target_arch = "aarch64", target_feature = "neon")) {
        sum_blocks::<false, 48>(0., values)
    } else {
        canonical_sum(values)
    }
}

// The generic registry dot product starts at positive zero. Restore its
// zero signs while consuming every amplitude exactly once on the fast path.
pub(super) fn canonical_sum(values: &mut [Complex64]) -> f64 {
    sum::<true>(values)
}

// The immutable values are borrowed mutably to share traversal with the
// canonicalizing fold. The false specialization leaves every bit intact.
pub(super) fn ordered_sum(values: &mut [Complex64]) -> f64 {
    sum::<false>(values)
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[inline(always)]
pub(super) fn norm_pair(a: Complex64, b: Complex64) -> [f64; 2] {
    use std::arch::aarch64::*;
    // SAFETY: the target has NEON enabled at compile time. Only register
    // arithmetic is used, with no pointer casts or alignment requirements.
    unsafe {
        let square = |z: Complex64| {
            let v = vsetq_lane_f64::<1>(z.im, vdupq_n_f64(z.re));
            vmulq_f64(v, v)
        };
        // Each lane is one squared magnitude, re*re + im*im in that order.
        let norms = vpaddq_f64(square(a), square(b));
        [vgetq_lane_f64::<0>(norms), vgetq_lane_f64::<1>(norms)]
    }
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[inline(always)]
fn canonical_pair(a: &mut Complex64, b: &mut Complex64) -> [f64; 2] {
    *a += Complex64::ZERO;
    *b += Complex64::ZERO;
    norm_pair(*a, *b)
}

fn terms<const CANONICALIZE: bool>(v: &mut [Complex64; LANES]) -> [f64; LANES] {
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    if CANONICALIZE {
        let [a, b, c, d] = v;
        let [x, y] = canonical_pair(a, b);
        let [z, w] = canonical_pair(c, d);
        return [x, y, z, w];
    }
    v.each_mut().map(term::<CANONICALIZE>)
}

fn sum<const CANONICALIZE: bool>(values: &mut [Complex64]) -> f64 {
    if values.len() < 512 {
        return values
            .iter_mut()
            .fold(0.0, |s, z| s + term::<CANONICALIZE>(z));
    }
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    if CANONICALIZE {
        return sum_blocks::<CANONICALIZE, 32>(0.0, values);
    }
    sum_blocks::<CANONICALIZE, 128>(0.0, values)
}

// A tile prediction can fail at a spacing change. Check shorter blocks
// from the actual incoming total so only uncertain blocks need scalar replay.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn resume_ordered_sum(start: f64, values: &mut [Complex64]) -> f64 {
    sum_blocks::<false, 32>(start, values)
}

fn sum_blocks<const CANONICALIZE: bool, const BLOCK: usize>(
    sum: f64,
    values: &mut [Complex64],
) -> f64 {
    sum_by::<_, BLOCK, LANES>(
        sum,
        values,
        term::<CANONICALIZE>,
        terms::<CANONICALIZE>,
        |z| z.norm_sqr(),
    )
}

// Two f64s fit a NEON vector. Keep the previous width elsewhere.
#[cfg(not(target_arch = "wasm32"))]
const REAL_LANES: usize = if cfg!(all(target_arch = "aarch64", target_feature = "neon")) {
    2
} else {
    LANES
};

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn real_sum(values: &mut [f64]) -> f64 {
    // Tuned for the read-only fold across a packed real factor.
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    {
        real_blocks::<24>(0., values)
    }
    #[cfg(not(all(target_arch = "aarch64", target_feature = "neon")))]
    {
        resume_real(0., values)
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn resume_real(start: f64, values: &mut [f64]) -> f64 {
    real_blocks::<32>(start, values)
}

#[cfg(not(target_arch = "wasm32"))]
fn real_blocks<const BLOCK: usize>(start: f64, values: &mut [f64]) -> f64 {
    sum_by::<_, BLOCK, REAL_LANES>(start, values, |x| *x * *x, |v| v.map(|x| x * x), |x| x * x)
}

fn sum_by<T, const BLOCK: usize, const N: usize>(
    mut sum: f64,
    values: &mut [T],
    term: impl Fn(&mut T) -> f64,
    terms: impl Fn(&mut [T; N]) -> [f64; N],
    stored: impl Fn(&T) -> f64,
) -> f64 {
    const { assert!(BLOCK > 0 && BLOCK.is_multiple_of(N)) };
    let (blocks, tail) = values.as_chunks_mut::<BLOCK>();
    // A successful certificate guarantees the same exponent on exit.
    // Reuse its base until a scalar fold can change the spacing.
    let mut base = sum.to_bits() & !FRACTION;
    for block in blocks {
        if base == 0 || base >= f64::INFINITY.to_bits() {
            sum = block.iter_mut().fold(sum, |s, z| s + term(z));
            base = sum.to_bits() & !FRACTION;
            continue;
        }
        let terms = block.as_chunks_mut::<N>().0.iter_mut().map(&terms);
        if let Some(units) = independent_units(base, terms) {
            if units <= FRACTION - (sum.to_bits() & FRACTION) {
                sum = f64::from_bits(sum.to_bits() + units);
                continue;
            }
        }
        sum = block.iter().fold(sum, |s, z| s + stored(z));
        base = sum.to_bits() & !FRACTION;
    }
    tail.iter_mut().fold(sum, |s, z| s + term(z))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn resumed_real_sum_keeps_actual_prefix_and_input_bits() {
        let half = -2f64.powi(-27);
        let mut values = vec![-0.; 1027];
        for (i, x) in values.iter_mut().enumerate() {
            *x = match i {
                0..=31 => {
                    if i % 2 == 0 {
                        -0.
                    } else {
                        f64::from_bits(1)
                    }
                }
                32..=62 => 2f64.powi(-537),
                63..=128 => {
                    if i % 3 == 0 {
                        half
                    } else {
                        2. * half
                    }
                }
                129..=1023 => (i % 37) as f64 / 151.,
                _ => 1e154,
            };
        }
        let saved = values.clone();
        for start in [
            0.,
            f64::from_bits(1),
            0.5,
            0.5f64.next_up(),
            1.0f64.next_down(),
            f64::MAX,
        ] {
            for n in [0, 1, 31, 32, 63, 64, 65, 127, 129, 512, 1024, 1027] {
                let want = saved[..n].iter().fold(start, |s, x| s + x * x);
                assert_eq!(
                    resume_real(start, &mut values[..n]).to_bits(),
                    want.to_bits()
                );
            }
            for (a, b) in values.iter().zip(&saved) {
                assert_eq!(a.to_bits(), b.to_bits());
            }
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn packed_real_sum_matches_serial_squares_without_changing_input_bits() {
        let check = |mut values: Vec<f64>| {
            let reference = values.clone();
            let expected = reference.iter().fold(0., |s, x| s + *x * *x);
            let actual = real_sum(&mut values);
            assert_eq!(actual.to_bits(), expected.to_bits());
            for (x, y) in values.iter().zip(reference) {
                assert_eq!(x.to_bits(), y.to_bits());
            }
        };
        // Squaring 2^-27 gives a half-ULP at a running total of 0.5.
        // Place it in every position with both incoming parities.
        for i in 0..64 {
            for odd in [false, true] {
                let mut values = vec![-0.; 131];
                values[0] = 0.5;
                values[1] = -0.5;
                if odd {
                    values[2] = f64::EPSILON.sqrt() * std::f64::consts::FRAC_1_SQRT_2;
                }
                values[64 + i] = 2f64.powi(-27);
                values[130] = f64::from_bits(1);
                check(values);
            }
        }
        let mut rng = 311u64;
        for exponent in [-550, -537, -511, -40, 0, 100, 500, 511] {
            let row: Vec<_> = (0..4099)
                .map(|i| {
                    rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                    if i % 7 == 0 {
                        -0.
                    } else {
                        rng as i64 as f64 * 2f64.powi(exponent - 63)
                    }
                })
                .collect();
            for len in [0, 1, 15, 31, 32, 33, 64, 65, 512, 4099] {
                check(row[..len].to_vec());
            }
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn resumed_mass_preserves_rounding_and_inputs() {
        let starts = [
            0.,
            f64::from_bits(1),
            1.,
            f64::from_bits(1f64.to_bits() + 1),
            f64::from_bits(2f64.to_bits() - 1),
            f64::MAX,
        ];
        for start in starts {
            let mut v = vec![Complex64::new(-0., 0.); 1027];
            for (i, z) in v.iter_mut().enumerate().skip(32) {
                let a = match i {
                    32..=63 => 2f64.powi(-537),
                    64..=95 => 2f64.powi(-27),
                    96..=1023 => (i % 23) as f64 / 153.,
                    _ => 1e154,
                };
                *z = Complex64::new(a, -a);
            }
            let before = v.clone();
            for n in [0, 31, 32, 63, 64, 65, 95, 96, 97, 1024, 1027] {
                let want = before[..n].iter().fold(start, |s, z| s + z.norm_sqr());
                assert_eq!(
                    resume_ordered_sum(start, &mut v[..n]).to_bits(),
                    want.to_bits()
                );
            }
            for (a, b) in v.iter().zip(before) {
                assert_eq!(
                    (a.re.to_bits(), a.im.to_bits()),
                    (b.re.to_bits(), b.im.to_bits())
                );
            }
        }
    }

    #[test]
    fn four_terms_preserve_component_order_and_signed_zero() {
        let z = Complex64::new;
        // Mixed exponents and asymmetric real/imaginary values catch
        // horizontal-add implementations that combine different entries.
        let cases = [
            z(-0., -0.),
            z(-0., 0.25),
            z(-0.375, -0.),
            z(0.3, -0.7),
            z(f64::from_bits(1), -2f64.powi(-537)),
            z(1., 2f64.powi(-27)),
            z(f64::MAX, -1.),
            z(f64::INFINITY, 0.),
        ];
        for offset in 0..cases.len() {
            let mut actual = std::array::from_fn(|i| cases[(offset + i) % cases.len()]);
            let mut expected = actual;
            assert_eq!(
                terms::<true>(&mut actual).map(f64::to_bits),
                expected.each_mut().map(term::<true>).map(f64::to_bits)
            );
            for (x, y) in actual.iter().zip(expected) {
                assert_eq!(
                    (x.re.to_bits(), x.im.to_bits()),
                    (y.re.to_bits(), y.im.to_bits())
                );
            }
        }
    }

    #[test]
    fn canonical_blocks_refresh_spacing_across_mixed_exponents() {
        let mut rng = 311u64;
        for offset in [0, 1, 31, 32, 33, 127] {
            let mut data = vec![Complex64::new(-0., -0.); offset];
            for exponent in [-537, -515, -511, -500, -32, -1, 0, 1, 8, 250, 500] {
                for _ in 0..193 {
                    let mut component = || {
                        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                        (rng as i64 as f64) * 2f64.powi(exponent - 63)
                    };
                    data.push(Complex64::new(component(), component()));
                }
            }
            let expected = data.iter().fold(0., |s, z| s + z.norm_sqr()).to_bits();
            assert_eq!(sum_blocks::<true, 32>(0.0, &mut data).to_bits(), expected);
            assert_eq!(sum_blocks::<true, 128>(0.0, &mut data).to_bits(), expected);
            assert_eq!(canonical_sum(&mut data).to_bits(), expected);
        }
    }

    #[test]
    fn ordered_mass_preserves_all_input_bits() {
        let mut rng = 17u64;
        let mut values: Vec<_> = (0..(1 << 16) + 3)
            .map(|i| {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                let x = (rng >> 11) as f64 * 2f64.powi(-56);
                match i % 3 {
                    0 => Complex64::new(-0., x),
                    1 => Complex64::new(x, f64::from_bits(1)),
                    _ => Complex64::new(-x, -0.),
                }
            })
            .collect();
        let copy = values.clone();
        for n in [0, 1, 127, 511, 512, 513, 4096, 65536, 65539] {
            let want = copy[..n].iter().fold(0., |s, z| s + z.norm_sqr());
            assert_eq!(ordered_sum(&mut values[..n]).to_bits(), want.to_bits());
        }
        for (a, b) in values.iter().zip(copy) {
            assert_eq!(
                (a.re.to_bits(), a.im.to_bits()),
                (b.re.to_bits(), b.im.to_bits())
            );
        }
    }

    #[test]
    fn canonical_mass_matches_ordered_sum_and_zero_signs() {
        let z = Complex64::new;
        for first in [
            0.,
            f64::from_bits(1),
            2f64.powi(-535),
            1.,
            1.0f64.next_down(),
            f64::MAX,
        ] {
            for step in [0., 2f64.powi(-27), 2f64.powi(-26), 0.02] {
                let mut values = vec![z(-0., -0.); 1027];
                values[0] = z(first, -0.);
                for (i, v) in values.iter_mut().enumerate().skip(128) {
                    // At one, two squared 2^-27 components give a half-ULP tie.
                    *v = match i % 5 {
                        0 => z(step, step),
                        1 => z(step, -0.),
                        2 => z(-0., step),
                        _ => *v,
                    };
                }
                let mut reference = values.clone();
                let expected = reference.iter_mut().fold(0., |s, v| {
                    *v += Complex64::ZERO;
                    s + v.norm_sqr()
                });
                assert_eq!(canonical_sum(&mut values).to_bits(), expected.to_bits());
                for (a, b) in values.iter().zip(reference) {
                    assert_eq!(
                        (a.re.to_bits(), a.im.to_bits()),
                        (b.re.to_bits(), b.im.to_bits())
                    );
                }
            }
        }
    }

    #[test]
    fn ties_and_exponent_crossings_decline_lane_reduction() {
        let base = 1.0f64.to_bits();
        let run = |term| independent_units(base, std::iter::once([term; LANES]));
        assert_eq!(run(0.), Some(0));
        assert_eq!(run(f64::EPSILON), Some(LANES as u64));
        assert_eq!(run(0.5 * f64::EPSILON), None);
        assert_eq!(run(1.), None);
    }
}
