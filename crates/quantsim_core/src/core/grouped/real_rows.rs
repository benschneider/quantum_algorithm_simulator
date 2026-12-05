//! Ruling out rounded proportionality using real-valued columns.
//! This checks compatibility with the stored product, not physical entanglement.
use num_complex::Complex64;

// Multiplication by a positive finite value is monotone. If the two outer
// products strictly bracket b, all possible multipliers are among the three
// inner floats. Check the bracket explicitly, including near underflow.
fn candidates(a: f64, b: f64) -> Option<[f64; 3]> {
    let r = b / a;
    if !r.is_normal() || !(a * r.next_down().next_down() < b && a * r.next_up().next_up() > b) {
        return None;
    }
    Some([r.next_down(), r, r.next_up()].map(|x| if a * x == b { x } else { f64::NAN }))
}

// A complex multiplier on a real input has real part fl(input * ratio.re)
// up to signed zero. A successful finite real row thus requires a common
// magnitude multiplier. Only inspect columns where both entries are real.
pub(super) fn incompatible(
    a: Complex64,
    b: Complex64,
    columns: impl Iterator<Item = (Complex64, Complex64)>,
) -> bool {
    if a.im != 0. || b.im != 0. || a.re.abs() == b.re.abs() {
        return false;
    }
    let (a, b) = (a.re.abs(), b.re.abs());
    let (Some(mut forward), Some(mut reverse)) = (candidates(a, b), candidates(b, a)) else {
        return false;
    };
    for (c, d) in columns {
        if c.im != 0. || d.im != 0. {
            continue;
        }
        let (c, d) = (c.re.abs(), d.re.abs());
        let mut possible = false;
        for (src, dst, list) in [(c, d, &mut forward), (d, c, &mut reverse)] {
            for r in list {
                if src * *r != dst {
                    *r = f64::NAN;
                } else {
                    possible = true;
                }
            }
        }
        if !possible {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn brackets_keep_true_multipliers_through_extreme_exponents() {
        let mut seed = 311u64;
        let mut draw = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            f64::from_bits(seed)
        };
        let mut checked = 0;
        let mut bracketed = 0;
        for _ in 0..100_000 {
            let (a, c, e, r) = (draw(), draw(), draw(), draw());
            let (b, d, f) = (a * r, c * r, e * r);
            if [a, b, c, d, e, f, r].iter().any(|v| !v.is_finite()) {
                continue;
            }
            if let Some(v) = candidates(a.abs(), b.abs()) {
                assert!(v.contains(&r.abs()));
                bracketed += 1;
            }
            let [a, b, c, d, e, f] = [a, b, c, d, e, f].map(|v| Complex64::new(v, -0.));
            assert!(!incompatible(a, b, [(c, d), (e, f)].into_iter()));
            assert!(!incompatible(b, a, [(d, c), (f, e)].into_iter()));
            checked += 1;
        }
        assert!(checked > 40_000 && bracketed > 30_000);
    }

    #[test]
    fn incompatible_nearby_real_values_and_inconclusive_columns() {
        let z = Complex64::from;
        let (a, b, c, d) = (
            z(1.),
            z(0.75),
            z(1.),
            z(f64::from_bits(0.75f64.to_bits() + 3)),
        );
        assert!(!super::super::split::contradicts_product(a, b, c, d));
        assert!(incompatible(a, b, [(c, d)].into_iter()));
        assert!(!incompatible(
            a,
            b,
            [(c, Complex64::new(d.re, 1e-300))].into_iter()
        ));
        for (src, dst) in [
            (0., 1.),
            (1., 0.),
            (1., f64::from_bits(1)),
            (f64::from_bits(1), f64::from_bits(2)),
        ] {
            assert!(!incompatible(z(src), z(dst), [(c, d)].into_iter()));
        }
    }
}
