//! Conditional Hadamard coefficients for a star. Fixing the input hub bit
//! removes every interaction, so each mixed leaf contributes one factor.
use super::{Complex, Layer, QuadraticPhase, Transforms, STAR_TARGETS, UNITS};

impl Layer {
    pub(in crate::core::grouped) fn split_star(
        form: &QuadraticPhase,
        targets: Vec<u32>,
    ) -> Option<Self> {
        let &(a, b, _) = form.pairs().first()?;
        let hub = [a, b]
            .into_iter()
            .find(|h| form.pairs().iter().all(|(q, r, _)| q == h || r == h))?;
        let hub_bit = targets.iter().position(|&q| q == hub);
        let mut turns = [0; STAR_TARGETS];
        let mut signs = [0; STAR_TARGETS];
        let mut exterior = Vec::new();
        for &(q, weight) in form.linear() {
            if let Some(i) = targets.iter().position(|&t| t == q) {
                signs[i] = usize::from(weight / 2);
            }
        }
        for &(a, b, weight) in form.pairs() {
            let leaf = if a == hub { b } else { a };
            if let Some(i) = targets.iter().position(|&t| t == leaf) {
                turns[i] = weight as usize;
            } else if hub_bit.is_some() {
                exterior.push((leaf, weight as u8));
            }
        }
        if hub_bit.is_some() {
            exterior.sort_unstable_by_key(|&(q, _)| q);
        } else {
            // Encode the fixed hub as 0 or 2 so signatures add modulo four.
            exterior.push((hub, 2));
        }

        let rows = (0..4)
            .map(|signature| {
                std::array::from_fn(|output| {
                    let branch = |hub_input: usize| {
                        let mut value = Complex::new(1, 0);
                        for i in 0..STAR_TARGETS {
                            let phase = signs[i] + 2 * ((output >> i) & 1);
                            if Some(i) == hub_bit {
                                value *= UNITS[(hub_input * (phase + signature)) & 3];
                            } else {
                                value *= UNITS[0] + UNITS[(phase + hub_input * turns[i]) & 3];
                            }
                        }
                        value
                    };
                    if hub_bit.is_some() {
                        branch(0) + branch(1)
                    } else {
                        branch(signature >> 1)
                    }
                })
            })
            .collect();
        Some(Self::from_transforms(
            form,
            targets,
            exterior,
            Transforms::Star(rows),
        ))
    }
}
