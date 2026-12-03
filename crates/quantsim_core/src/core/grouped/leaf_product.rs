//! Terminal H gates on star leaves. Measuring the unchanged hub fixes every
//! leaf's input phase, giving a product state conditional on that bit.
use crate::core::circuit::phase::{unit_phase, QuadraticPhase};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng};

#[derive(Clone, Debug)]
pub(super) struct Leaves {
    hub: u32,
    targets: Vec<u32>,
    mixed: Vec<bool>,
    // Target sign and controlled turn, both in quarter turns.
    phases: Vec<(u8, u8)>,
}

impl Leaves {
    pub(super) fn new(form: &QuadraticPhase, width: usize, targets: Vec<u32>) -> Option<Self> {
        let hub = form.star_hub()?;
        if targets.contains(&hub) {
            return None;
        }
        let mut mixed = vec![false; width];
        for &q in &targets {
            mixed[q as usize] = true;
        }
        let mut phases = vec![(0, 0); width];
        for &(q, w) in form.linear() {
            phases[q as usize].0 = w / 2;
        }
        for &(q, r, w) in form.pairs() {
            let leaf = if q == hub { r } else { q };
            phases[leaf as usize].1 = w as u8;
        }
        Some(Self {
            hub,
            targets,
            mixed,
            phases,
        })
    }

    fn phase(&self, q: u32, hub: bool) -> u8 {
        let (sign, turn) = self.phases[q as usize];
        (sign + u8::from(hub) * turn) & 3
    }

    // Each mixed leaf contributes (1 + i^p)/sqrt(2). Count powers of sqrt(2)
    // and eighth turns so that forbidden amplitudes cancel exactly at any width.
    pub(super) fn coefficient(
        &self,
        form: &QuadraticPhase,
        bit: impl Fn(u32) -> bool,
    ) -> Option<(usize, u8)> {
        let hub = bit(self.hub);
        let mut exponent = form.exponent(|q| !self.mixed[q as usize] && bit(q));
        let mut free = self.mixed.len();
        for &q in &self.targets {
            match (self.phase(q, hub) + 2 * u8::from(bit(q))) & 3 {
                0 => free -= 1,
                1 => exponent = exponent.wrapping_add(1),
                2 => return None,
                _ => exponent = exponent.wrapping_sub(1),
            }
        }
        Some((free, exponent & 7))
    }

    pub(super) fn amplitude(&self, form: &QuadraticPhase, bit: impl Fn(u32) -> bool) -> Complex64 {
        let Some((free, exponent)) = self.coefficient(form, bit) else {
            return Complex64::ZERO;
        };
        normalized_coefficient(free, exponent)
    }

    // Twice P(output bit is one | input hub), an integer in 0..=2.
    fn one_weight(&self, q: u32, hub: bool) -> u8 {
        if q == self.hub {
            return 2 * u8::from(hub);
        }
        if !self.mixed[q as usize] {
            return 1;
        }
        match self.phase(q, hub) {
            0 => 0,
            2 => 2,
            _ => 1,
        }
    }

    pub(super) fn probability_one(&self, q: usize) -> f32 {
        f32::from(self.one_weight(q as u32, false) + self.one_weight(q as u32, true)) * 0.25
    }

    // Within each hub branch, set only the forced one bits. Compare the two
    // candidate minima by their most significant differing physical wire.
    fn minimum_hub(&self, wires: &[u32]) -> bool {
        let mut highest = wires[self.hub as usize];
        let mut chosen = false;
        for &q in &self.targets {
            let wire = wires[q as usize];
            let zero_branch = self.one_weight(q, false) == 2;
            if wire > highest && zero_branch != (self.one_weight(q, true) == 2) {
                highest = wire;
                chosen = zero_branch;
            }
        }
        chosen
    }

    pub(super) fn reference_phase(&self, form: &QuadraticPhase, wires: &[u32]) -> Complex64 {
        let hub = self.minimum_hub(wires);
        let (_, exponent) = self
            .coefficient(form, |q| self.one_weight(q, hub) == 2)
            .expect("the branch minimum is occupied");
        unit_phase(exponent)
    }

    pub(super) fn support(&self, wires: &[u32], mut set: impl FnMut(u32)) -> Option<u32> {
        let hub = self.minimum_hub(wires);
        let mut varying = None;
        for (q, &wire) in wires.iter().enumerate() {
            if self.one_weight(q as u32, hub) == 2 {
                set(wire);
            }
            let probability = self.probability_one(q);
            if probability > 0.0 && probability < 1.0 {
                varying = Some(varying.map_or(wire, |v: u32| v.min(wire)));
            }
        }
        varying
    }

    pub(super) fn sample(&self, wires: &[u32], rng: &mut StdRng, mut set: impl FnMut(u32)) {
        if wires.len() <= f64::MANTISSA_DIGITS as usize {
            // Invert the ordered grouped CDF with one draw. Each branch's
            // remaining mass is uniform on its free bits and fits in u64.
            let total = 1u64 << wires.len();
            let mut mass = [total / 2; 2];
            let mut draw = (rng.gen::<f64>() * total as f64) as u64;
            for (q, &wire) in wires.iter().enumerate().rev() {
                let zero = [false, true].map(|hub| {
                    mass[usize::from(hub)] * u64::from(2 - self.one_weight(q as u32, hub)) / 2
                });
                let below = zero[0] + zero[1];
                if draw < below {
                    mass = zero;
                } else {
                    draw -= below;
                    mass[0] -= zero[0];
                    mass[1] -= zero[1];
                    set(wire);
                }
            }
            return;
        }
        let mut hub = false;
        for (q, &wire) in wires.iter().enumerate() {
            if !self.mixed[q] && rng.gen::<bool>() {
                set(wire);
                if q == self.hub as usize {
                    hub = true;
                }
            }
        }
        for &q in &self.targets {
            let phase = self.phase(q, hub);
            if phase == 2 || (phase & 1 == 1 && rng.gen::<bool>()) {
                set(wires[q as usize]);
            }
        }
    }
}

pub(super) fn normalized_coefficient(free: usize, exponent: u8) -> Complex64 {
    let unit = unit_phase(exponent);
    // Odd eighth turns put another factor 1/sqrt(2) in each component.
    let scale = 2f64.powf(-0.5 * (free + usize::from(exponent & 1)) as f64);
    Complex64::new(
        if unit.re == 0.0 {
            0.0
        } else {
            scale.copysign(unit.re)
        },
        if unit.im == 0.0 {
            0.0
        } else {
            scale.copysign(unit.im)
        },
    )
}
