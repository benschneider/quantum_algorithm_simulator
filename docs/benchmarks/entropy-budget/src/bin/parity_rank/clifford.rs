use rand::{rngs::StdRng, Rng, SeedableRng};

/// Reproduce the stabilizer stream from a sorted, equally weighted affine
/// support. Each low-to-high pivot is one unbiased physical measurement bit.
pub struct Plan {
    origin: u64,
    pivots: Vec<(usize, u64)>,
}

impl Plan {
    fn from_support(support: &[(u64, i64)]) -> Result<Self, String> {
        if !support.len().is_power_of_two() {
            return Err("expected nonempty affine support".into());
        }
        let (origin, amplitude) = support[0];
        let mut rows = [0u64; 64];
        let mut previous = None;
        for &(address, coefficient) in support {
            if previous.is_some_and(|p| p >= address)
                || coefficient == 0
                || coefficient.unsigned_abs() != amplitude.unsigned_abs()
            {
                return Err("expected sorted distinct addresses with equal nonzero weights".into());
            }
            previous = Some(address);
            let mut translation = address ^ origin;
            while translation != 0 {
                let row = &mut rows[translation.trailing_zeros() as usize];
                if *row == 0 {
                    *row = translation;
                    break;
                }
                translation ^= *row;
            }
        }
        let pivots: Vec<_> = rows
            .into_iter()
            .enumerate()
            .filter(|&(_, translation)| translation != 0)
            .collect();
        // Every difference belongs to the constructed span. Equal cardinalities
        // guarantee that every point of the affine subspace really is supported.
        if pivots.len() != support.len().ilog2() as usize {
            return Err("support is not an affine space".into());
        }
        Ok(Self { origin, pivots })
    }

    pub fn build(index: &super::factored::Index) -> Result<Self, String> {
        let mut origin = 0;
        let mut pivots = Vec::new();
        for component in &index.components {
            let local = Self::from_support(component.index.support())?;
            origin |= component.expand(local.origin);
            for (wire, translation) in local.pivots {
                pivots.push((
                    component.wires[wire] as usize,
                    component.expand(translation),
                ));
            }
        }
        // Draws are physical bits in ascending order even when component bits interleave.
        pivots.sort_unstable_by_key(|&(wire, _)| wire);
        Ok(Self { origin, pivots })
    }

    pub fn sample(&self, shots: usize, seed: u64) -> Vec<u64> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..shots)
            .map(|_| {
                let mut outcome = self.origin;
                for &(wire, translation) in &self.pivots {
                    if (outcome >> wire & 1 != 0) != rng.gen::<bool>() {
                        outcome ^= translation;
                    }
                }
                outcome
            })
            .collect()
    }
}

pub fn sample(support: &[(u64, i64)], shots: usize, seed: u64) -> Result<Vec<u64>, String> {
    Ok(Plan::from_support(support)?.sample(shots, seed))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_bit_order_with_affine_offset_and_overlapping_translations() {
        // The only random physical bits are q1 and q3, read in that order.
        // q0 is one, q4 copies q3, and q5 is !(q1 XOR q3).
        let address = |a: bool, b: bool| {
            1 | (u64::from(a) << 1)
                | (u64::from(b) << 3)
                | (u64::from(b) << 4)
                | (u64::from(!(a ^ b)) << 5)
        };
        let mut support = vec![
            (address(false, false), 2),
            (address(false, true), -2),
            (address(true, false), -2),
            (address(true, true), 2),
        ];
        support.sort_unstable();
        for seed in [0, 42, 1301] {
            let mut rng = StdRng::seed_from_u64(seed);
            let expected: Vec<_> = (0..300).map(|_| address(rng.gen(), rng.gen())).collect();
            assert_eq!(sample(&support, 300, seed).unwrap(), expected);
        }
    }

    #[test]
    fn interleaved_components_draw_physical_bits_in_global_order() {
        use super::super::{factored, Op};
        let mut ops: Vec<_> = (0..8).map(Op::H).collect();
        ops.extend([
            Op::Cz(0, 5),
            Op::Cx(4, 0),
            Op::Cz(2, 6),
            Op::Cx(3, 2),
            Op::Z(7),
        ]);
        ops.extend((0..8).map(Op::H));
        let index = factored::compile(8, &ops, 2).unwrap();
        let plan = Plan::build(&index).unwrap();
        for seed in [0, 42, 99] {
            let mut rng = StdRng::seed_from_u64(seed);
            let expected: Vec<_> = (0..400)
                .map(|_| {
                    let a = u64::from(rng.gen::<bool>());
                    let b = u64::from(rng.gen::<bool>());
                    let c = u64::from(rng.gen::<bool>());
                    let d = u64::from(rng.gen::<bool>());
                    (1 << 7) | a | (a << 4) | (b << 2) | (b << 3) | (c << 5) | (d << 6)
                })
                .collect();
            assert_eq!(plan.sample(400, seed), expected);
        }
    }

    #[test]
    fn deterministic_and_invalid_support() {
        assert_eq!(sample(&[(13, -8)], 3, 4).unwrap(), vec![13; 3]);
        assert!(sample(&[(1, 1), (2, 1), (4, 1), (8, 1)], 5, 0).is_err());
        assert!(sample(&[(1, 1), (3, 2)], 5, 0).is_err());
        assert!(sample(&[(1, 1), (1, 1)], 5, 0).is_err());
        assert!(sample(&[], 1, 0).is_err());
    }
}
