//! Compact readout of a uniform product state with quadratic phases.
use super::{
    independent::Independent, independent_cdf::IndependentCdf, layer_cdf::LayerCdf,
    leaf_product::Leaves, phase_layer::Layer, phase_prefix::DENSE_COMPAT_MAX_WIRES,
};
use crate::core::circuit::phase::{unit_phase, QuadraticPhase};
use crate::ScaledAmplitude;
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng};
use std::sync::OnceLock;

#[derive(Clone, Debug)]
pub(super) enum Terminal {
    None,
    Layer(Box<Layer>),
    Leaves(Box<Leaves>),
    Independent(Box<Independent>, Option<Box<IndependentCdf>>),
}

#[derive(Clone, Debug)]
pub(super) struct FlatPhase {
    form: QuadraticPhase,
    terminal: Terminal,
    magnitude: f64,
    cdf: OnceLock<Vec<CdfRun>>,
}

impl FlatPhase {
    pub(super) fn new(form: QuadraticPhase, n: usize, magnitude: f64, terminal: Terminal) -> Self {
        // Round the normalized magnitude directly at the subnormal boundary.
        let magnitude = if n >= 2044 {
            if n >= 2150 {
                0.0
            } else {
                let units = 2.0f64.powf((2148.0 - n as f64) * 0.5).round_ties_even();
                f64::from_bits(units as u64)
            }
        } else {
            magnitude
        };
        Self {
            form,
            terminal,
            magnitude,
            cdf: OnceLock::new(),
        }
    }

    pub(super) fn amplitude(&self, wires: &[u32], bit: impl Fn(u32) -> bool) -> Complex64 {
        let local = |i: u32| bit(wires[i as usize]);
        match &self.terminal {
            Terminal::None => unit_phase(self.form.exponent(local)) * self.magnitude,
            Terminal::Leaves(leaves) => leaves.amplitude(&self.form, local),
            // The rounded sampling total drifts with the number of addresses.
            // Reuse its amplitude scale only for the legacy dense-size factors.
            Terminal::Independent(tree, Some(ordered)) if wires.len() <= DENSE_COMPAT_MAX_WIRES => {
                tree.grouped_amplitude(&self.form, local, ordered.final_component())
            }
            Terminal::Independent(tree, _) => tree.amplitude(&self.form, local),
            Terminal::Layer(h) => {
                let base = self.form.exponent(|i| !h.contains(i) && local(i));
                h.amplitude(wires.len(), self.magnitude, base, local)
            }
        }
    }

    pub(super) fn scaled_amplitude(
        &self,
        wires: &[u32],
        bit: impl Fn(u32) -> bool,
    ) -> ScaledAmplitude {
        let width = wires.len();
        let local = |i: u32| bit(wires[i as usize]);
        let coefficient = match &self.terminal {
            Terminal::None if width < 2044 => {
                let joined = ScaledAmplitude::from_complex(self.magnitude.into());
                let phase = unit_phase(self.form.exponent(local));
                return ScaledAmplitude::from_complex(phase * joined.mantissa().re)
                    .shifted(joined.exponent2());
            }
            Terminal::None => Some((width, self.form.exponent(local))),
            Terminal::Leaves(leaves) => leaves.coefficient(&self.form, local),
            Terminal::Independent(tree, Some(ordered)) if width <= DENSE_COMPAT_MAX_WIRES => {
                return ScaledAmplitude::from_complex(tree.grouped_amplitude(
                    &self.form,
                    local,
                    ordered.final_component(),
                ));
            }
            Terminal::Independent(tree, _) => tree.coefficient(&self.form, local),
            Terminal::Layer(h) => {
                let base = self.form.exponent(|i| !h.contains(i) && local(i));
                if width < 2044 {
                    // Keep the joined input's actual floating-point magnitude
                    // and apply the small H transform at a normal scale.
                    let joined = ScaledAmplitude::from_complex(self.magnitude.into());
                    let value = h.amplitude(width, joined.mantissa().re, base, local);
                    return ScaledAmplitude::from_complex(value).shifted(joined.exponent2());
                }
                let halves = width + h.targets.len() + usize::from(base & 1);
                return ScaledAmplitude::from_half_power(h.coefficient(base, local), halves);
            }
        };
        coefficient.map_or(ScaledAmplitude::ZERO, |(free, turn)| {
            // Use a Gaussian-integer numerator, including for diagonal phases.
            // Combining the two half-powers first avoids rounding sqrt(1/2) twice.
            let phase = unit_phase(turn);
            let numerator = Complex64::new(phase.re.round(), phase.im.round());
            ScaledAmplitude::from_half_power(numerator, free + usize::from(turn & 1))
        })
    }

    pub(super) fn probability_one(&self, local: usize) -> f32 {
        match &self.terminal {
            Terminal::None => 0.5,
            Terminal::Leaves(leaves) => leaves.probability_one(local),
            Terminal::Independent(tree, _) => tree.probability_one(local),
            Terminal::Layer(h) => h.probability_one(local),
        }
    }

    pub(super) fn support(&self, wires: &[u32], mut set_first: impl FnMut(u32)) -> Option<u32> {
        match &self.terminal {
            Terminal::None => wires.iter().copied().min(),
            Terminal::Leaves(leaves) => leaves.support(wires, set_first),
            Terminal::Independent(tree, _) => tree.support(wires, set_first),
            Terminal::Layer(h) => {
                let (first, varying) = h.support(wires);
                for &q in first {
                    set_first(q);
                }
                *varying
            }
        }
    }

    pub(super) fn reference_phase(&self, wires: &[u32]) -> Complex64 {
        match &self.terminal {
            Terminal::None => Complex64::ONE,
            Terminal::Leaves(leaves) => leaves.reference_phase(&self.form, wires),
            Terminal::Independent(tree, _) => tree.reference_phase(&self.form, wires),
            Terminal::Layer(h) => {
                let (first, _) = h.support(wires);
                let bit = |i: u32| first.contains(&wires[i as usize]);
                let base = self.form.exponent(|i| !h.contains(i) && bit(i));
                h.unit_phase(base, bit)
            }
        }
    }

    pub(super) fn sample(&self, wires: &[u32], rng: &mut StdRng, mut set: impl FnMut(u32)) {
        match &self.terminal {
            Terminal::Independent(_, Some(ordered)) => {
                set_local(wires, ordered.sample(rng), &mut set);
                return;
            }
            Terminal::Independent(tree, None) => return tree.sample(wires, rng, set),
            Terminal::Leaves(leaves) => return leaves.sample(wires, rng, set),
            Terminal::Layer(h) => {
                if h.targets.len() > 1 && wires.len() <= f64::MANTISSA_DIGITS as usize {
                    let cdf = h.ordered_cdf.get_or_init(|| LayerCdf::new(h, wires.len()));
                    set_local(wires, cdf.sample(rng), &mut set);
                } else {
                    h.sample_wide(wires, rng, set);
                }
                return;
            }
            Terminal::None => {}
        }
        if wires.len() <= f64::MANTISSA_DIGITS as usize {
            // Grouped samples a factor by scaling one f64 draw by its
            // sequentially accumulated CDF. Respect rounded boundaries too.
            let count = 1u64 << wires.len();
            let cdf = self
                .cdf
                .get_or_init(|| cdf_runs(self.magnitude * self.magnitude, count));
            let draw = rng.gen::<f64>() * f64::from_bits(cdf.last().unwrap().end);
            let local = inverse_cdf(cdf, draw, count);
            set_local(wires, local, &mut set);
        } else {
            // A single f64 cannot select all addresses above 53 bits.
            for chunk in wires.chunks(64) {
                let local = rng.gen::<u64>() >> (64 - chunk.len());
                set_local(chunk, local, &mut set);
            }
        }
    }
}

fn set_local(wires: &[u32], mut bits: u64, set: &mut impl FnMut(u32)) {
    while bits != 0 {
        set(wires[bits.trailing_zeros() as usize]);
        bits &= bits - 1;
    }
}

// Within a binary exponent, consecutive f64 values are equally spaced.
// Repeated addition therefore becomes a constant stride in their bit
// patterns. A halfway addition rounds to even: after its first addition
// every subsequent stride in that exponent is even.
#[derive(Clone, Debug)]
struct CdfRun {
    first_index: u64,
    start: u64,
    end: u64,
    stride: u64,
}

fn cdf_runs(weight: f64, count: u64) -> Vec<CdfRun> {
    let mut runs = Vec::new();
    let mut start = 0u64;
    let mut index = 0;
    while index < count {
        let next = (f64::from_bits(start) + weight).to_bits();
        let stride = next - start;
        if stride == 0 {
            break;
        }
        let exponent = start >> 52;
        let after = (f64::from_bits(next) + weight).to_bits();
        let n = if after >> 52 == exponent && after - next == stride {
            let last = ((exponent + 1) << 52) - 1;
            ((last - start) / stride).min(count - index)
        } else {
            1
        };
        let end = start + n * stride;
        runs.push(CdfRun {
            first_index: index,
            start,
            end,
            stride,
        });
        index += n;
        start = end;
    }
    runs
}

fn inverse_cdf(cdf: &[CdfRun], draw: f64, count: u64) -> u64 {
    let bits = draw.to_bits();
    let run = cdf.partition_point(|s| s.end <= bits);
    cdf.get(run)
        .map_or(count - 1, |s| s.first_index + (bits - s.start) / s.stride)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_local_bit_varies_above_the_float_draw_width() {
        use rand::SeedableRng;
        let wires: Vec<_> = (0u32..130).rev().collect();
        let state = FlatPhase::new(
            QuadraticPhase::new(vec![], vec![]),
            wires.len(),
            2f64.powi(-65),
            Terminal::None,
        );
        let mut rng = StdRng::seed_from_u64(71);
        let mut ones = [0; 130];
        for _ in 0..512 {
            state.sample(&wires, &mut rng, |wire| ones[wire as usize] += 1);
        }
        assert!(ones.iter().all(|&n| (195..320).contains(&n)));
    }

    #[test]
    fn phase_magnitude_rounds_through_underflow() {
        for (n, bits) in [(2146, 2), (2148, 1), (2149, 1), (2150, 0), (2500, 0)] {
            let state = FlatPhase::new(
                QuadraticPhase::new(vec![], vec![]),
                n,
                f64::from_bits(1),
                Terminal::None,
            );
            let wires: Vec<_> = (0..n as u32).collect();
            assert_eq!(state.amplitude(&wires, |_| false).re.to_bits(), bits);
        }
    }

    #[test]
    fn scaled_flat_phase_combines_two_odd_half_powers() {
        let width = 4097;
        let wires: Vec<_> = (0..width as u32).collect();
        let state = FlatPhase::new(
            QuadraticPhase::new(vec![7], vec![]),
            width,
            0.0,
            Terminal::None,
        );
        let actual = state.scaled_amplitude(&wires, |q| q == 0);
        assert_eq!(actual.mantissa(), Complex64::new(1.0, -1.0));
        assert_eq!(actual.exponent2(), -2049);
    }

    #[test]
    fn scaled_independent_targets_keep_quarter_phases_and_forbidden_outputs() {
        let width = 4096;
        let wires: Vec<_> = (0..width as u32).collect();
        let form = QuadraticPhase::new(vec![], vec![(0, 1, 1), (1, 2, 1)]);
        let tree = Independent::new(&form, width, vec![0, 2]).unwrap();
        let state = FlatPhase::new(
            form,
            width,
            0.0,
            Terminal::Independent(Box::new(tree), None),
        );
        assert_eq!(
            state.scaled_amplitude(&wires, |q| q == 0),
            ScaledAmplitude::ZERO
        );
        let supported = state.scaled_amplitude(&wires, |q| q == 1);
        assert_eq!(supported.mantissa(), Complex64::I);
        assert_eq!(supported.exponent2(), -2048);
    }

    #[test]
    fn scaled_layer_keeps_the_signed_numerator_and_exact_cancellation() {
        let n = 4097;
        let wires: Vec<_> = (0..n as u32).collect();
        let form = QuadraticPhase::new(vec![0, 0, 1], vec![(0, 1, 1)]);
        let layer = Layer::new(&form, vec![0]);
        let state = FlatPhase::new(form, n, 0.0, Terminal::Layer(Box::new(layer)));
        // With the control and eighth-turn wire set, H transforms 1+i or
        // 1-i; the extra eighth turn puts the result on an axis.
        for (target, axis) in [(false, Complex64::I), (true, Complex64::ONE)] {
            let actual = state.scaled_amplitude(&wires, |q| q == 1 || q == 2 || q == 0 && target);
            assert_eq!(actual, ScaledAmplitude::from_half_power(axis, n));
        }
        assert_eq!(
            state.scaled_amplitude(&wires, |q| q == 0),
            ScaledAmplitude::ZERO
        );
    }

    #[test]
    fn scaled_layer_keeps_join_rounding_at_the_normal_boundary() {
        let n = 2043;
        let wires: Vec<_> = (0..n as u32).collect();
        let form = QuadraticPhase::new(vec![], (0..4).map(|q| (q, 4, 1)).collect());
        let layer = Layer::new(&form, vec![0, 1, 2, 3]);
        let magnitude = f64::from_bits(2f64.powf(-0.5 * n as f64).to_bits() + 5);
        let state = FlatPhase::new(form, n, magnitude, Terminal::Layer(Box::new(layer)));
        // The four-H numerator is (1+i)^4 = -4. Dividing the initial
        // magnitude by four first would already lose precision.
        assert_eq!(
            state.scaled_amplitude(&wires, |q| q == 4),
            ScaledAmplitude::from_complex(Complex64::new(-magnitude, 0.0)),
        );
    }

    #[test]
    fn scaled_star_leaves_distinguish_forbidden_and_underflowed_outcomes() {
        let n = 4096;
        let wires: Vec<_> = (0..n as u32).collect();
        let form = QuadraticPhase::new(vec![], (1..7).map(|q| (0, q, 1)).collect());
        let leaves = Leaves::new(&form, n, (1..7).collect()).unwrap();
        let state = FlatPhase::new(form, n, 0.0, Terminal::Leaves(Box::new(leaves)));
        assert_eq!(
            state.scaled_amplitude(&wires, |_| false),
            ScaledAmplitude::from_half_power(Complex64::ONE, n - 6)
        );
        assert_eq!(
            state.scaled_amplitude(&wires, |q| q == 1),
            ScaledAmplitude::ZERO
        );
        assert_eq!(
            state.scaled_amplitude(&wires, |q| q == 0),
            ScaledAmplitude::from_half_power(-Complex64::I, n)
        );
    }

    #[test]
    fn compressed_cdf_preserves_rounded_dense_boundaries() {
        for width in [1, 6, 15] {
            let count = 1u64 << width;
            let unit = 2f64.powi(-width);
            for weight in [
                unit,
                f64::from_bits(unit.to_bits() - 3),
                f64::from_bits(unit.to_bits() + 5),
            ] {
                let runs = cdf_runs(weight, count);
                let mut end = 0.0f64;
                for i in 0..count {
                    assert_eq!(inverse_cdf(&runs, end, count), i);
                    end += weight;
                    assert_eq!(
                        inverse_cdf(&runs, f64::from_bits(end.to_bits() - 1), count),
                        i
                    );
                }
                assert_eq!(runs.last().unwrap().end, end.to_bits());
            }
        }
    }
}
