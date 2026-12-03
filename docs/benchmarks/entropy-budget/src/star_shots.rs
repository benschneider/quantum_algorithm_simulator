//! Independent ordered-shot oracle for the 100-wire, two-H star benchmark.
use rand::{rngs::StdRng, Rng, SeedableRng};

pub(super) fn reference(edges: usize, bit: &impl Fn(usize) -> bool, seed: u64) -> Vec<u128> {
    assert!((1..=50).contains(&edges));
    let mut rng = StdRng::seed_from_u64(seed);
    let mut shots = vec![0; 256];
    for q in edges + 1..super::N {
        for shot in &mut shots {
            if rng.gen::<f64>() >= 0.5 {
                *shot |= 1 << q;
            }
        }
    }
    // Every block with a fixed exterior has total integer weight 16.
    // The first dense join puts leaf 1 before hub 0 in the local address.
    for shot in &mut shots {
        let draw = rng.gen::<f64>() * (1u64 << (edges - 1)) as f64;
        let exterior = (draw as u128) << 2;
        let threshold = (16.0 * draw.fract()) as i32;
        let mut cumulative = 0;
        let mut selected = None;
        for y in [0u128, 2, 1, 3] {
            let (mut re, mut im) = (0, 0);
            for source in 0u128..4 {
                let x = exterior | source;
                // Exterior-only signs are common to the four summands.
                let mut turns = 2
                    * ((source & y).count_ones() as i32
                        + i32::from(bit(0) && x & 1 != 0)
                        + i32::from(bit(1) && x & 2 != 0));
                if x & 1 != 0 {
                    for leaf in 1..=edges {
                        if x >> leaf & 1 != 0 {
                            turns += if bit(super::N + leaf - 1) { -1 } else { 1 };
                        }
                    }
                }
                let (a, b) = [(1, 0), (0, 1), (-1, 0), (0, -1)][turns.rem_euclid(4) as usize];
                re += a;
                im += b;
            }
            cumulative += re * re + im * im;
            if selected.is_none() && cumulative > threshold {
                selected = Some(y);
            }
        }
        assert_eq!(cumulative, 16);
        *shot |= exterior | selected.unwrap();
    }
    shots
}
