//! Ordered-shot reference for the 100-wire benchmark. Directly sum the authored
//! phase terms with integer coefficients, then invert the exact cumulative mass.
use rand::{rngs::StdRng, Rng, SeedableRng};

pub(super) fn reference(
    edges: usize,
    targets: &[u32],
    bit: &impl Fn(usize) -> bool,
    seed: u64,
) -> Vec<u128> {
    assert!(matches!(
        targets,
        [0, 1] | [0, 1, 2, 3, 4] | [1, 2, 3, 4, 5]
    ));
    let low_bits = *targets.last().unwrap() + 1;
    assert!((low_bits as usize..=51).contains(&(edges + 1)));
    let mixed = targets.iter().fold(0u128, |mask, &q| mask | 1 << q);
    let signs = (0..=edges)
        .filter(|&q| bit(q))
        .fold(0u128, |m, q| m | 1 << q);
    let leaves = (1u128 << (edges + 1)) - 2;
    let negative = (1..=edges)
        .filter(|&q| bit(super::N + q - 1))
        .fold(0u128, |m, q| m | 1 << q);
    let mut rng = StdRng::seed_from_u64(seed);
    let mut shots = vec![0; 256];
    for q in edges + 1..super::N {
        for shot in &mut shots {
            if rng.gen::<f64>() >= 0.5 {
                *shot |= 1 << q;
            }
        }
    }

    // The high exterior is uniform even if the low block also includes an
    // unmixed hub. Parseval fixes the mass in each block at 2^(low_bits + k).
    let block_mass = 1u32 << (low_bits as usize + targets.len());
    let blocks = 1u64 << (edges + 1 - low_bits as usize);
    for shot in &mut shots {
        let draw = rng.gen::<f64>() * blocks as f64;
        let exterior = (draw as u128) << low_bits;
        let threshold = (draw.fract() * f64::from(block_mass)) as u32;
        let mut cumulative = 0;
        let mut selected = None;
        for local in 0..1u128 << low_bits {
            // The grouped join puts leaf 1 before hub 0 in local address order.
            let y = exterior | (local & !3) | ((local & 1) << 1) | ((local & 2) >> 1);
            let mut input = mixed;
            let (mut re, mut im) = (0i32, 0i32);
            loop {
                let x = (y & !mixed) | input;
                let mut turns = 2 * ((x & signs).count_ones() + (input & y).count_ones()) as i32;
                if x & 1 != 0 {
                    turns +=
                        (x & leaves).count_ones() as i32 - 2 * (x & negative).count_ones() as i32;
                }
                let (r, i) = [(1, 0), (0, 1), (-1, 0), (0, -1)][turns.rem_euclid(4) as usize];
                re += r;
                im += i;
                if input == 0 {
                    break;
                }
                input = (input - 1) & mixed;
            }
            cumulative += (re * re + im * im) as u32;
            if cumulative > threshold && selected.is_none() {
                selected = Some(y);
            }
        }
        assert_eq!(cumulative, block_mass);
        *shot |= selected.unwrap();
    }
    shots
}
