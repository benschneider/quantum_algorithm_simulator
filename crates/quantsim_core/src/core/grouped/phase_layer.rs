//! A small terminal Hadamard layer on a signed quadratic phase factor.
//! Small transforms and the five-target star split use Gaussian integers.
//! Their squared norms give exact conditional shot weights.
use crate::core::circuit::phase::QuadraticPhase;
use num_complex::{Complex, Complex64};
use rand::{rngs::StdRng, Rng};
use std::{collections::BTreeMap, sync::OnceLock};

mod star;
mod support;

pub(super) const MAX_TARGETS: usize = 4;
pub(super) const STAR_TARGETS: usize = 5;
const OUTCOMES: usize = 1 << MAX_TARGETS;

const UNITS: [Complex<i8>; 4] = [
    Complex::new(1, 0),
    Complex::new(0, 1),
    Complex::new(-1, 0),
    Complex::new(0, -1),
];

#[derive(Clone, Debug)]
enum Transforms {
    // High bits of the quarter-turn signature flip corresponding H outputs.
    General(Vec<[Complex<i8>; OUTCOMES]>),
    // One row per exterior quarter turn, or per fixed input hub bit.
    Star(Vec<[Complex<i8>; 1 << STAR_TARGETS]>),
}

/// Each pair of bits is one target's phase increment modulo four.
pub(super) fn add_signature(a: u8, b: u8) -> u8 {
    (a ^ b) ^ (((a & b) & 0x55) << 1)
}

#[derive(Clone, Debug)]
pub(super) struct Layer {
    pub(super) targets: Vec<u32>,
    pub(super) exterior: Vec<(u32, u8)>,
    transforms: Transforms,
    support_cache: OnceLock<(Vec<u32>, Option<u32>)>,
    target_marginals: Vec<(f32, bool)>,
    pub(super) ordered_cdf: OnceLock<super::layer_cdf::LayerCdf>,
}

impl Layer {
    pub(super) fn new(form: &QuadraticPhase, targets: Vec<u32>) -> Self {
        let k = targets.len();
        assert!((1..=MAX_TARGETS).contains(&k));
        let size = 1 << k;
        let target_bit = |q| targets.iter().position(|&wire| wire == q);
        let mut phases = [0u8; OUTCOMES];
        let mut exterior = BTreeMap::<u32, u8>::new();
        for &(q, weight) in form.linear() {
            if let Some(bit) = target_bit(q) {
                debug_assert_eq!(weight & 1, 0, "active inputs are signed uniform states");
                for (x, phase) in phases[..size].iter_mut().enumerate() {
                    if x & (1 << bit) != 0 {
                        *phase = (*phase + weight / 2) & 3;
                    }
                }
            }
        }
        for &(q, r, weight) in form.pairs() {
            match (target_bit(q), target_bit(r)) {
                (Some(a), Some(b)) => {
                    let mask = (1 << a) | (1 << b);
                    for (x, phase) in phases[..size].iter_mut().enumerate() {
                        if x & mask == mask {
                            *phase = (*phase + weight as u8) & 3;
                        }
                    }
                }
                (Some(a), None) => *exterior.entry(r).or_default() |= (weight as u8) << (2 * a),
                (None, Some(b)) => *exterior.entry(q).or_default() |= (weight as u8) << (2 * b),
                (None, None) => {}
            }
        }
        let transforms = (0..size)
            .map(|low| {
                let mut values = [Complex::new(0, 0); OUTCOMES];
                for (x, value) in values[..size].iter_mut().enumerate() {
                    let turns = u32::from(phases[x]) + (x & low).count_ones();
                    *value = UNITS[(turns & 3) as usize];
                }
                for bit in 0..k {
                    let half = 1 << bit;
                    for block in values[..size].chunks_exact_mut(2 * half) {
                        let (left, right) = block.split_at_mut(half);
                        for (a, b) in left.iter_mut().zip(right) {
                            (*a, *b) = (*a + *b, *a - *b);
                        }
                    }
                }
                values
            })
            .collect();
        Self::from_transforms(
            form,
            targets,
            exterior.into_iter().collect(),
            Transforms::General(transforms),
        )
    }

    fn from_transforms(
        form: &QuadraticPhase,
        targets: Vec<u32>,
        exterior: Vec<(u32, u8)>,
        transforms: Transforms,
    ) -> Self {
        Self {
            target_marginals: support::marginals(form, &targets),
            ordered_cdf: OnceLock::new(),
            support_cache: OnceLock::new(),
            targets,
            exterior,
            transforms,
        }
    }

    pub(super) fn contains(&self, q: u32) -> bool {
        self.targets.contains(&q)
    }

    pub(super) fn signature_count(&self) -> usize {
        match &self.transforms {
            Transforms::General(_) => 1 << (2 * self.targets.len()),
            Transforms::Star(rows) => rows.len(),
        }
    }

    fn transform(&self, signature: u8) -> (&[Complex<i8>], usize) {
        let rows = match &self.transforms {
            Transforms::General(rows) => rows,
            Transforms::Star(rows) => return (&rows[usize::from(signature)], 0),
        };
        // Split the interleaved low/high bits of each quarter turn.
        let mut low = 0;
        let mut flips = 0;
        for i in 0..self.targets.len() {
            low |= usize::from((signature >> (2 * i)) & 1) << i;
            flips |= usize::from((signature >> (2 * i + 1)) & 1) << i;
        }
        (&rows[low][..1 << self.targets.len()], flips)
    }

    pub(super) fn weights(&self, signature: u8) -> [u16; 1 << STAR_TARGETS] {
        let (values, flips) = self.transform(signature);
        let mut weights = [0; 1 << STAR_TARGETS];
        for (y, weight) in weights[..values.len()].iter_mut().enumerate() {
            let z = values[y ^ flips];
            *weight = (i16::from(z.re).pow(2) + i16::from(z.im).pow(2)) as u16;
        }
        weights
    }

    pub(super) fn coefficient(&self, base: u8, bit: impl Fn(u32) -> bool) -> Complex64 {
        let mut signature = 0;
        for &(wire, delta) in &self.exterior {
            if bit(wire) {
                signature = add_signature(signature, delta);
            }
        }
        let mut y = 0;
        for (i, &wire) in self.targets.iter().enumerate() {
            y |= usize::from(bit(wire)) << i;
        }
        let (values, flips) = self.transform(signature);
        let z = values[y ^ flips];
        let (mut a, mut b) = (z.re, z.im);
        // Keep any factor of 1/sqrt(2) for an odd eighth root outside the
        // integer numerator, so destructive cancellation stays exact.
        if base & 1 != 0 {
            (a, b) = (a - b, a + b);
        }
        let (a, b) = match (base >> 1) & 3 {
            0 => (a, b),
            1 => (-b, a),
            2 => (-a, -b),
            _ => (b, -a),
        };
        Complex64::new(f64::from(a), f64::from(b))
    }

    pub(super) fn amplitude(
        &self,
        width: usize,
        magnitude: f64,
        base: u8,
        bit: impl Fn(u32) -> bool,
    ) -> Complex64 {
        let numerator = self.coefficient(base, bit);
        let halves = self.targets.len() + usize::from(base & 1);
        if width < 2044 {
            return numerator * (magnitude * 2f64.powf(-0.5 * halves as f64));
        }
        if width > 2150 + self.targets.len() {
            return Complex64::ZERO;
        }
        // Width and the small layer determine the exact scale even if the
        // incoming magnitude previously rounded to zero.
        let units = 2f64.powf((2148 - width as i32 - halves as i32) as f64 * 0.5);
        let scale = |x: f64| (x * units).round_ties_even() * f64::from_bits(1);
        Complex64::new(scale(numerator.re), scale(numerator.im))
    }

    pub(super) fn unit_phase(&self, base: u8, bit: impl Fn(u32) -> bool) -> Complex64 {
        let z = self.coefficient(base, bit);
        if z == Complex64::ZERO {
            z
        } else {
            z / z.norm()
        }
    }

    pub(super) fn sample_wide(&self, wires: &[u32], rng: &mut StdRng, mut set: impl FnMut(u32)) {
        let mut signature = 0;
        let mut exterior = self.exterior.iter().peekable();
        // A unitary on the targets leaves every other wire independent and fair.
        for (local, &wire) in wires.iter().enumerate() {
            let local = local as u32;
            if self.contains(local) {
                continue;
            }
            let delta = exterior.next_if(|&&(q, _)| q == local);
            if rng.gen::<bool>() {
                set(wire);
                if let Some(&(_, d)) = delta {
                    signature = add_signature(signature, d);
                }
            }
        }
        let weights = self.weights(signature);
        if let [target] = self.targets.as_slice() {
            // Preserve the single-H shot stream: a fair target draws one bool,
            // and deterministic interference consumes no random number.
            if weights[1] == 4 || (weights[1] == 2 && rng.gen::<bool>()) {
                set(wires[*target as usize]);
            }
            return;
        }
        // Parseval: the unnormalized weights sum to 4^k for every signature.
        let mut draw = rng.gen::<u16>() >> (16 - 2 * self.targets.len());
        for (outcome, weight) in weights.into_iter().enumerate() {
            if draw < weight {
                for (i, &local) in self.targets.iter().enumerate() {
                    if outcome & (1 << i) != 0 {
                        set(wires[local as usize]);
                    }
                }
                break;
            }
            draw -= weight;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::circuit::phase::unit_phase;
    use rand::SeedableRng;

    // Independent small dense oracle: sum every input basis amplitude
    // compatible with the observed exterior and the Hadamard row signs.
    fn direct(form: &QuadraticPhase, width: usize, targets: &[u32], address: u32) -> Complex64 {
        let mixed = targets.iter().fold(0u32, |mask, &wire| mask | (1 << wire));
        let mut sum = Complex64::ZERO;
        for source in 0..1u32 << width {
            if (source ^ address) & !mixed == 0 {
                let phase = form.exponent(|q| source >> q & 1 != 0);
                let sign = (source & address & mixed).count_ones() as u8 & 1;
                sum += unit_phase(phase + 4 * sign);
            }
        }
        sum * 2f64.powf(-0.5 * (width + targets.len()) as f64)
    }

    #[test]
    fn each_layer_matches_dense_and_its_exact_conditional_draws() {
        let n = 6;
        let wires = [4, 2, 1, 5, 0, 3];
        let form = QuadraticPhase::new(
            vec![4, 0, 4, 4, 0, 4],
            vec![
                (0, 1, -1),
                (0, 2, 1),
                (0, 4, 2),
                (0, 5, -1),
                (1, 3, -1),
                (1, 4, 2),
                (1, 5, 3),
                (2, 3, 2),
                (2, 5, 1),
                (3, 4, 1),
            ],
        );
        for k in 1..=MAX_TARGETS {
            let targets = [4, 2, 5, 1][..k].to_vec();
            let layer = Layer::new(&form, targets.clone());
            let mixed = targets.iter().fold(0, |mask, &q| mask | (1u32 << q));
            let mut dense = Vec::new();
            for address in 0..1u32 << n {
                let expected = direct(&form, n, &targets, address);
                let bit = |q: u32| address >> q & 1 != 0;
                let base = form.exponent(|q| !layer.contains(q) && bit(q));
                let actual = layer.amplitude(n, 0.125, base, bit);
                assert!((actual - expected).norm() < 1e-15);
                if expected.norm() != 0.0 {
                    assert!(
                        (layer.unit_phase(base, bit) - expected / expected.norm()).norm() < 1e-14
                    );
                }
                dense.push(expected);
            }

            let mut rng = StdRng::seed_from_u64(383);
            let mut reference = rng.clone();
            for _ in 0..256 {
                let mut observed = 0;
                layer.sample_wide(&wires, &mut rng, |q| observed |= 1u32 << q);
                let mut outside = 0;
                for local in 0..n as u32 {
                    if mixed >> local & 1 == 0 && reference.gen::<bool>() {
                        outside |= 1 << local;
                    }
                }
                let mut draw = if k == 1 {
                    let zero_mass = dense[outside as usize].norm_sqr();
                    let one_mass = dense[(outside | mixed) as usize].norm_sqr();
                    if (zero_mass - one_mass).abs() < 1e-15 && reference.gen::<bool>() {
                        2
                    } else {
                        0
                    }
                } else {
                    reference.gen::<u16>() >> (16 - 2 * k)
                };
                let mut outcome = None;
                for target_bits in 0..1usize << k {
                    let mut local = outside;
                    for (i, &wire) in targets.iter().enumerate() {
                        local |= ((target_bits >> i) as u32 & 1) << wire;
                    }
                    let w = (dense[local as usize].norm_sqr() * (1u32 << (n + k)) as f64).round()
                        as u16;
                    if draw < w {
                        outcome = Some(local);
                        break;
                    }
                    draw -= w;
                }
                let observed_local = wires
                    .iter()
                    .enumerate()
                    .fold(0, |x, (i, &q)| x | ((observed >> q & 1) << i));
                assert_eq!(outcome, Some(observed_local));
            }
        }
    }

    #[test]
    fn parity_lanes_add_independently_and_parseval_holds() {
        let layer = Layer::new(
            &QuadraticPhase::new(vec![4, 4, 0, 4], vec![(0, 1, 1), (2, 3, 3)]),
            vec![1, 0, 3, 2],
        );
        for a in 0..=u8::MAX {
            assert_eq!(layer.weights(a).iter().sum::<u16>(), 256);
            for b in 0..=u8::MAX {
                let sum = add_signature(a, b);
                for lane in 0..4 {
                    let shift = 2 * lane;
                    assert_eq!(
                        (sum >> shift) & 3,
                        ((a >> shift) & 3).wrapping_add((b >> shift) & 3) & 3
                    );
                }
            }
        }
    }

    #[test]
    fn four_coherent_targets_can_restore_a_subnormal_amplitude() {
        let layer = Layer::new(&QuadraticPhase::new(vec![0; 4], vec![]), vec![0, 1, 2, 3]);
        let amp = layer.amplitude(2152, 0., 0, |_| false);
        assert_eq!(amp, Complex64::new(f64::from_bits(1), 0.0));
        assert_eq!(layer.amplitude(2154, 0., 0, |_| false), Complex64::ZERO);
        assert_eq!(layer.amplitude(2152, 0., 0, |q| q == 0), Complex64::ZERO);
        assert_eq!(layer.unit_phase(2, |_| false), Complex64::I);
    }

    #[test]
    fn single_h_rounds_after_interference_at_the_subnormal_boundary() {
        let layer = Layer::new(&QuadraticPhase::new(vec![0; 2], vec![(0, 1, 1)]), vec![0]);
        assert_eq!(layer.amplitude(2150, 0., 0, |_| false).re.to_bits(), 1);
        assert_eq!(layer.amplitude(2151, 0., 0, |_| false), Complex64::ZERO);
        assert_eq!(layer.unit_phase(0, |_| false), Complex64::ONE);
        assert_eq!(
            layer.amplitude(2149, f64::from_bits(1), 0, |q| q == 1),
            Complex64::ZERO
        );
    }
}
