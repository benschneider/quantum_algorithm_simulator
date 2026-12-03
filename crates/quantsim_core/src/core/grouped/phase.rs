//! Compact readout of a uniform product state with quadratic phases.
use super::{
    independent::Independent, layer_cdf::LayerCdf, leaf_product::Leaves, phase_layer::Layer,
};
use crate::core::circuit::phase::{unit_phase, QuadraticPhase};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng};
use std::sync::OnceLock;

#[derive(Clone, Debug)]
pub(super) enum Terminal {
    None,
    Layer(Box<Layer>),
    Leaves(Box<Leaves>),
    Independent(Box<Independent>),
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
            Terminal::Independent(tree) => tree.amplitude(&self.form, local),
            Terminal::Layer(h) => {
                let base = self.form.exponent(|i| !h.contains(i) && local(i));
                h.amplitude(wires.len(), self.magnitude, base, local)
            }
        }
    }

    pub(super) fn probability_one(&self, local: usize) -> f32 {
        match &self.terminal {
            Terminal::None => 0.5,
            Terminal::Leaves(leaves) => leaves.probability_one(local),
            Terminal::Independent(tree) => tree.probability_one(local),
            Terminal::Layer(h) => h.probability_one(local),
        }
    }

    pub(super) fn support(&self, wires: &[u32], mut set_first: impl FnMut(u32)) -> Option<u32> {
        match &self.terminal {
            Terminal::None => wires.iter().copied().min(),
            Terminal::Leaves(leaves) => leaves.support(wires, set_first),
            Terminal::Independent(tree) => tree.support(wires, set_first),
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
            Terminal::Independent(tree) => tree.reference_phase(&self.form, wires),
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
            Terminal::Independent(tree) => return tree.sample(wires, rng, set),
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
