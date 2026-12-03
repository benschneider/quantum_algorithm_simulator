//! Exact readout reference for a signed chain with terminal H on the odd wires.
//! Gaussian-integer amplitudes and arbitrary fixed-bit probability queries use
//! the authored signs and edge weights independently of the circuit recognizer.
use num_complex::{Complex, Complex64};
use rand::{rngs::StdRng, Rng, SeedableRng};

fn check_shape(signs: &[bool], edges: &[u8]) {
    assert!(signs.len() >= 2 && signs.len() <= 100 && signs.len().is_multiple_of(2));
    assert_eq!(edges.len() + 1, signs.len());
    assert!(edges.iter().all(|w| (1..=3).contains(w)));
}

fn bit(x: u128, q: usize) -> usize {
    ((x >> q) & 1) as usize
}

fn unit(turns: usize) -> Complex<i128> {
    match turns % 4 {
        0 => Complex::new(1, 0),
        1 => Complex::new(0, 1),
        2 => Complex::new(-1, 0),
        _ => Complex::new(0, -1),
    }
}

pub(super) fn amplitude(signs: &[bool], edges: &[u8], address: u128) -> Complex64 {
    check_shape(signs, edges);
    let width = signs.len();
    let mut product = unit(0);
    for q in (0..width).step_by(2) {
        if signs[q] && bit(address, q) == 1 {
            product = -product;
        }
        let odd = q + 1;
        let mut turns = 2 * (usize::from(signs[odd]) + bit(address, odd))
            + usize::from(edges[q]) * bit(address, q);
        if odd + 1 < width {
            turns += usize::from(edges[odd]) * bit(address, odd + 1);
        }
        product *= unit(0) + unit(turns);
    }
    let scale = 2f64.powf(-0.5 * (width + width / 2) as f64);
    Complex64::new(product.re as f64, product.im as f64) * scale
}

// Mass in units of 2^-width. Summing over an unfixed odd output contributes
// 2; a fixed output contributes |1 + i^turns|^2 / 2, always 0, 1 or 2.
// Sum over both even-wire values at each edge, recomputing from the beginning
// for every query. No sampled-prefix or prepared-chain data is reused.
fn mass(signs: &[bool], edges: &[u8], mask: u128, addr: u128) -> u128 {
    let allowed = |q: usize, b: usize| mask & (1 << q) == 0 || bit(addr, q) == b;
    let mut forward = [u128::from(allowed(0, 0)), u128::from(allowed(0, 1))];
    for odd in (1..signs.len()).step_by(2) {
        let last = odd + 1 == signs.len();
        let mut next = [0; 2];
        for (right, value) in next.iter_mut().enumerate() {
            if (last && right == 1) || (!last && !allowed(odd + 1, right)) {
                continue;
            }
            for (left, weight) in forward.iter().enumerate() {
                let factor = if mask & (1 << odd) == 0 {
                    2
                } else {
                    let mut phase = 2 * (usize::from(signs[odd]) + bit(addr, odd))
                        + usize::from(edges[odd - 1]) * left;
                    if !last {
                        phase += usize::from(edges[odd]) * right;
                    }
                    [2, 1, 0, 1][phase % 4]
                };
                *value += factor * weight;
            }
        }
        forward = next;
    }
    forward.iter().sum()
}

pub(super) fn shots(signs: &[bool], edges: &[u8], seed: u64, count: usize) -> Vec<u128> {
    check_shape(signs, edges);
    let width = signs.len();
    let total = 1u128 << width;
    let mut rng = StdRng::seed_from_u64(seed);
    (0..count)
        .map(|_| {
            let mut rank = if width <= f64::MANTISSA_DIGITS as usize {
                (rng.gen::<f64>() * total as f64) as u128
            } else {
                rng.gen::<u128>() >> (128 - width)
            };
            let mut mask = 0;
            let mut addr = 0;
            // Dense grouped factor order, from most to least significant.
            for q in (2..width).rev().chain([0, 1]) {
                mask |= 1 << q;
                let zero = mass(signs, edges, mask, addr);
                if rank >= zero {
                    addr |= 1 << q;
                    rank -= zero;
                }
            }
            assert!(rank < mass(signs, edges, mask, addr));
            addr
        })
        .collect()
}

pub(super) fn paired_shots(signs: &[bool], edges: &[u8], seed: u64, count: usize) -> Vec<u128> {
    check_shape(signs, edges);
    let mut rng = StdRng::seed_from_u64(seed);
    (0..count)
        .map(|_| {
            let mut addr = 0;
            let mut mask = 0;
            for site in 0..signs.len() / 2 {
                let base = site * 2;
                let leg0 = base + site % 2;
                let leg1 = base + 1 - site % 2;
                mask |= 3 << base;
                let output = |digit: usize| {
                    addr | (((digit & 1) as u128) << leg0) | (((digit >> 1) as u128) << leg1)
                };
                let mut weights: [u128; 4] =
                    std::array::from_fn(|d| mass(signs, edges, mask, output(d)));
                // Previously resolved factors and the unconstrained suffix
                // share a power of two. Cancel it to compare all 53 draw bits
                // exactly, even when the initial register spans 100 bits.
                let shift = weights.iter().map(|v| v.trailing_zeros()).min().unwrap();
                assert!(shift < 128);
                for w in &mut weights {
                    *w >>= shift;
                }
                let total = weights.iter().sum::<u128>();
                let mantissa = (rng.gen::<f64>() * (1u64 << 53) as f64) as u128;
                let rank = mantissa.checked_mul(total).unwrap() >> 53;
                let mut end = 0;
                let chosen = weights
                    .iter()
                    .position(|w| {
                        end += w;
                        rank < end
                    })
                    .unwrap();
                addr = output(chosen);
            }
            addr
        })
        .collect()
}

pub(super) fn check_shots(
    signs: &[bool],
    edges: &[u8],
    route: &str,
    seed: u64,
    draws: &[u128],
) -> usize {
    let expected = match route {
        "mps" | "paired" => paired_shots(signs, edges, seed, draws.len()),
        "grouped" | "two-weight" => shots(signs, edges, seed, draws.len()),
        _ => panic!("unknown exact sampler stream {route}"),
    };
    expected.iter().zip(draws).filter(|(a, b)| a == b).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    // Directly build the complete phase state and apply each signed Walsh
    // butterfly. This test never calls the chain contraction to form its oracle.
    #[test]
    fn dense_walsh_amplitudes_and_both_draw_orders() {
        let mut source = StdRng::seed_from_u64(517);
        for n in [6, 8, 10] {
            let words = 1usize << n;
            for trial in 0..3 {
                let signs: Vec<_> = (0..n).map(|_| source.gen()).collect();
                let edges: Vec<_> = (1..n).map(|_| source.gen_range(1..=3u8)).collect();
                let mut dense: Vec<_> = (0..words)
                    .map(|x| {
                        let singles = (0..n).filter(|q| (x >> q) & 1 != 0 && signs[*q]).count();
                        let pairs: usize = edges
                            .iter()
                            .enumerate()
                            .filter(|(q, _)| (x >> q) & 3 == 3)
                            .map(|(_, w)| usize::from(*w))
                            .sum();
                        unit(2 * singles + pairs)
                    })
                    .collect();
                for q in (1..n).step_by(2) {
                    let step = 1 << q;
                    for block in dense.chunks_exact_mut(2 * step) {
                        let (a, b) = block.split_at_mut(step);
                        for (a, b) in a.iter_mut().zip(b) {
                            (*a, *b) = (*a + *b, *a - *b);
                        }
                    }
                }
                let mut weights = Vec::new();
                for (x, z) in dense.iter().enumerate() {
                    let scale = 2f64.powf(-0.5 * (n + n / 2) as f64);
                    assert_eq!(
                        amplitude(&signs, &edges, x as u128),
                        Complex64::new(z.re as f64, z.im as f64) * scale
                    );
                    let w = ((z.re * z.re + z.im * z.im) as u128) >> (n / 2);
                    weights.push(w);
                    assert_eq!(mass(&signs, &edges, (words - 1) as u128, x as u128), w);
                }
                assert_eq!(mass(&signs, &edges, 0, 0), words as u128);
                let seed = 919 + trial;
                let ordered = shots(&signs, &edges, seed, 64);
                let mut rng = StdRng::seed_from_u64(seed);
                for got in ordered {
                    let rank = (rng.gen::<f64>() * words as f64) as u128;
                    let mut end = 0;
                    let expected = (0..words)
                        .map(|a| (a & !3) | ((a & 1) << 1) | ((a & 2) >> 1))
                        .find(|&a| {
                            end += weights[a];
                            rank < end
                        })
                        .unwrap();
                    assert_eq!(expected as u128, got);
                }
                let paired = paired_shots(&signs, &edges, seed, 64);
                let mut rng = StdRng::seed_from_u64(seed);
                for got in paired {
                    let mut addr = 0;
                    for j in 0..n / 2 {
                        let mut w = [0u128; 4];
                        for (x, weight) in weights.iter().enumerate() {
                            if x & ((1 << (2 * j)) - 1) == addr {
                                let low = (x >> (2 * j + j % 2)) & 1;
                                let high = (x >> (2 * j + 1 - j % 2)) & 1;
                                w[low + 2 * high] += weight;
                            }
                        }
                        let rank = (rng.gen::<f64>() * w.iter().sum::<u128>() as f64) as u128;
                        let mut end = 0;
                        let digit = w
                            .iter()
                            .position(|v| {
                                end += v;
                                rank < end
                            })
                            .unwrap();
                        addr |= ((digit & 1) << (2 * j + j % 2))
                            | ((digit >> 1) << (2 * j + 1 - j % 2));
                    }
                    assert_eq!(addr as u128, got);
                }
            }
        }
    }
}
