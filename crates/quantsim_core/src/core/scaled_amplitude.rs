//! A complex mantissa with a separate integer binary exponent.
use num_complex::Complex64;

/// A basis amplitude `mantissa × 2^exponent2`.
///
/// A nonzero mantissa's largest absolute component lies in `[1, 2)`. Its
/// components are binary64 values. The separate exponent extends the magnitude
/// range without allocating a large number. For example, a mantissa of
/// `1 - i` and exponent `-2049` give a log₂ probability of `-4097`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaledAmplitude {
    mantissa: Complex64,
    exponent2: i64,
}

impl ScaledAmplitude {
    /// An unoccupied basis address.
    pub const ZERO: Self = Self {
        mantissa: Complex64::ZERO,
        exponent2: 0,
    };

    pub(crate) const ONE: Self = Self {
        mantissa: Complex64::ONE,
        exponent2: 0,
    };

    /// Complex mantissa, including phase.
    pub fn mantissa(self) -> Complex64 {
        self.mantissa
    }

    /// Binary exponent shared by both components.
    pub fn exponent2(self) -> i64 {
        self.exponent2
    }

    /// Base-two logarithm of the Born probability. Zero has log probability −∞.
    pub fn log2_probability(self) -> f64 {
        2.0 * self.exponent2 as f64 + self.mantissa.norm_sqr().log2()
    }

    /// Convert to ordinary complex binary64. Very small components round to zero.
    pub fn to_complex64(self) -> Complex64 {
        // The least positive f64 is 2^-1074. At exponent -1075 the
        // mantissa still determines which side of its midpoint we are on.
        if self.exponent2 == -1075 {
            return (self.mantissa * 0.5) * f64::from_bits(1);
        }
        self.mantissa * 2.0f64.powf(self.exponent2 as f64)
    }

    pub(crate) fn from_complex(mut value: Complex64) -> Self {
        let mut peak = value.re.abs().max(value.im.abs());
        if peak == 0.0 {
            return Self::ZERO;
        }
        let mut offset = 0;
        if peak.is_subnormal() {
            // Lift both components into a range where the leading exponent
            // can be read directly, including for the minimum subnormal.
            let lift = (1u64 << 52) as f64;
            value *= lift;
            peak *= lift;
            offset = -52;
        }
        let exponent = (peak.to_bits() >> 52) as i32 - 1023;
        // Divide or multiply by an exactly representable normal power of two.
        // A positive exponent of 1023 is possible for a finite input.
        let scale = f64::from_bits(((1023 + exponent.abs()) as u64) << 52);
        let mantissa = if exponent >= 0 {
            value / scale
        } else {
            value * scale
        };
        Self {
            mantissa,
            exponent2: i64::from(exponent + offset),
        }
    }

    /// Small Gaussian-integer numerator times 2^(-halves/2).
    pub(crate) fn from_half_power(numerator: Complex64, halves: usize) -> Self {
        if numerator == Complex64::ZERO {
            return Self::ZERO;
        }
        let mut value = Self::from_complex(if halves & 1 == 0 {
            numerator
        } else {
            numerator * std::f64::consts::FRAC_1_SQRT_2
        });
        value.exponent2 -= (halves / 2) as i64;
        value
    }

    pub(crate) fn shifted(mut self, bits: i64) -> Self {
        if self != Self::ZERO {
            self.exponent2 += bits;
        }
        self
    }

    pub(crate) fn times(self, rhs: Self) -> Self {
        Self::from_complex(self.mantissa * rhs.mantissa).shifted(self.exponent2 + rhs.exponent2)
    }

    /// Add or subtract after aligning the mantissas to their larger binary exponent.
    pub(crate) fn signed_sum(self, rhs: Self, subtract: bool) -> Self {
        if rhs == Self::ZERO {
            return self;
        }
        if self == Self::ZERO {
            return if subtract {
                Self {
                    mantissa: -rhs.mantissa,
                    ..rhs
                }
            } else {
                rhs
            };
        }
        let exponent = self.exponent2.max(rhs.exponent2);
        let a = self.shifted(-exponent).to_complex64();
        let b = rhs.shifted(-exponent).to_complex64();
        Self::from_complex(if subtract { a - b } else { a + b }).shifted(exponent)
    }

    pub(crate) fn product_of(factors: impl Iterator<Item = Complex64>) -> Self {
        let mut product = Self::ONE;
        for factor in factors {
            if factor == Complex64::ZERO {
                return Self::ZERO;
            }
            product = product.times(Self::from_complex(factor));
        }
        product
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_and_reconstruct_components_including_subnormals() {
        for x in [
            f64::from_bits(1),
            f64::from_bits(3),
            f64::MIN_POSITIVE,
            0.625,
            1.0,
            f64::MAX,
        ] {
            let z = Complex64::new(-x, x);
            let a = ScaledAmplitude::from_complex(z);
            assert!((1.0..2.0).contains(&a.mantissa().re.abs()));
            assert_eq!(a.to_complex64(), z);
        }
        assert_eq!(ScaledAmplitude::ZERO.log2_probability(), f64::NEG_INFINITY);
        let tie = ScaledAmplitude::from_half_power(Complex64::ONE, 2150);
        assert_eq!(tie.to_complex64(), Complex64::ZERO);
        let above = ScaledAmplitude::from_half_power(Complex64::ONE, 2149);
        assert_eq!(above.to_complex64().re.to_bits(), 1);
    }
}
