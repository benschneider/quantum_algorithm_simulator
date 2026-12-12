use super::{rng::Rng, Meter};

// A charge label has two bits. Fixing the high bit preserves complex-conjugate
// partners within each slice, so the numerical kernel can keep one real per entry.
const MAX_CUTS: usize = 12;

pub(super) fn cuts(
    axes: &[Vec<usize>],
    joins: &[(usize, usize)],
    live: u64,
    meter: &mut Meter,
) -> Option<Vec<usize>> {
    let n = axes.len();
    if n < 2 || joins.len() != n - 1 {
        return None;
    }
    meter.charge(n as u64)?;
    let occurrences = axes
        .iter()
        .try_fold(0usize, |a, t| a.checked_add(t.len()))?;
    if occurrences % 2 != 0 {
        return None;
    }

    // Every leg of this closed network belongs to exactly two sources.
    let edges = occurrences / 2;
    let words = edges.div_ceil(64);
    let nodes = n.checked_add(joins.len())?;
    let bit_storage = nodes.checked_add(joins.len())?.checked_mul(words)?;
    let scratch_bytes = bit_storage
        .checked_mul(8)?
        .checked_add(edges.checked_mul(size_of::<usize>() + 1 + 2 * size_of::<f64>())?)?
        .checked_add(joins.len().checked_mul(2 * size_of::<u32>())?)?
        .checked_add(words.checked_mul(8)?)?
        .checked_add(MAX_CUTS * size_of::<usize>() + size_of::<Rng>() + 1536)?;
    meter.space(live.checked_add(scratch_bytes as u64)?)?;
    meter.charge(bit_storage as u64 + 4 * occurrences as u64)?;

    let mut labels = Vec::with_capacity(edges);
    let mut seen = vec![0u8; edges];
    let mut legs = vec![0u64; nodes * words];
    for (i, term) in axes.iter().enumerate() {
        for &label in term {
            meter.charge(2 + labels.len() as u64)?;
            let id = match labels.iter().position(|&e| e == label) {
                Some(id) => id,
                None if labels.len() < edges => {
                    labels.push(label);
                    labels.len() - 1
                }
                None => return None,
            };
            let bit = 1 << (id % 64);
            let word = &mut legs[i * words + id / 64];
            if *word & bit != 0 || seen[id] == 2 {
                return None;
            }
            *word |= bit;
            seen[id] += 1;
        }
    }
    if seen.iter().any(|&x| x != 2) {
        return None;
    }

    // For each contraction record which labels it reads and which remain
    // on its output. The union costs four ways per label and the symmetric
    // difference gives the output size. Each chosen high bit halves either cost.
    let mut involved = vec![0u64; joins.len() * words];
    let mut widths = Vec::with_capacity(joins.len());
    for (j, &(a, b)) in joins.iter().enumerate() {
        if a >= n + j || b >= n + j || a == b {
            return None;
        }
        meter.charge(16 + 10 * words as u64)?;
        let mut input_bits = 0;
        let mut output_bits = 0;
        for w in 0..words {
            let left = legs[a * words + w];
            let right = legs[b * words + w];
            involved[j * words + w] = left | right;
            legs[(n + j) * words + w] = left ^ right;
            input_bits += 2 * (left | right).count_ones();
            output_bits += 2 * (left ^ right).count_ones();
        }
        widths.push((input_bits, output_bits));
    }
    if widths.last()?.1 != 0 {
        return None;
    }
    let mut removed = vec![0u64; words];
    let mut reductions = vec![[0.0; 2]; edges];
    let mut result = Vec::with_capacity(MAX_CUTS);
    meter.charge(24 * 624)?;
    let mut rng = Rng::new(43);
    // Allow space for simultaneous inputs, destination and masks. The kernel
    // separately measures the complete evaluation schedule before execution.
    let target_bits = (meter.cap / 32).max(1).ilog2();
    loop {
        meter.charge(2 * joins.len() as u64)?;
        let largest = widths.iter().map(|&(_, out)| out).max()?;
        if largest <= target_bits {
            meter.charge(4 * (result.len() * result.len()) as u64)?;
            result.sort_unstable();
            return Some(result);
        }
        if largest - target_bits > (MAX_CUTS - result.len()) as u32 {
            return None;
        }
        reductions.fill([0.0; 2]);
        meter.charge(128 + 128 * edges as u64)?;
        for (j, &(input_bits, output_bits)) in widths.iter().enumerate() {
            // A particular cut saves half the local products if the label
            // participates and half the writes if it survives the contraction.
            meter.charge(12 + 5 * words as u64 + 6 * u64::from(input_bits + output_bits))?;
            let products = 2.0f64.powi(input_bits as i32 - 1);
            let writes = 2.0f64.powi(output_bits as i32 - 1);
            for w in 0..words {
                let mut mask = involved[j * words + w] & !removed[w];
                while mask != 0 {
                    let bit = mask.trailing_zeros() as usize;
                    reductions[64 * w + bit][0] += products;
                    mask &= mask - 1;
                }
                let mut mask = legs[(n + j) * words + w] & !removed[w];
                while mask != 0 {
                    let bit = mask.trailing_zeros() as usize;
                    reductions[64 * w + bit][1] += writes;
                    mask &= mask - 1;
                }
            }
        }
        // Labels retain their source discovery order. Draw once for each
        // remaining binary coordinate, including low bits, for stable tie breaks.
        let mut best = None;
        let mut high_score = f64::NEG_INFINITY;
        for (id, &[products, writes]) in reductions.iter().enumerate() {
            if removed[id / 64] & (1 << (id % 64)) == 0 {
                let u = rng.random();
                let score = (products + 0.001 * writes + 1.0).ln() - 0.01 * (-u.ln()).ln();
                if score > high_score {
                    high_score = score;
                    best = Some(id);
                }
            }
            rng.random();
        }
        let chosen = best?;
        result.push(labels[chosen].checked_mul(2)?);
        let w = chosen / 64;
        let bit = 1 << (chosen % 64);
        removed[w] |= bit;
        meter.charge(8 * joins.len() as u64)?;
        for (j, (input_bits, output_bits)) in widths.iter_mut().enumerate() {
            *input_bits -= u32::from(involved[j * words + w] & bit != 0);
            *output_bits -= u32::from(legs[(n + j) * words + w] & bit != 0);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_cut_the_high_bit_of_a_charge_label_to_fit_the_intermediate() {
        // Contract independent tensors, then close all eight labels at once.
        // Their outer product occupies 4^8 entries before slicing.
        let axes = vec![(0..4).collect(), (4..8).collect(), (0..8).collect()];
        let joins = [(0, 1), (3, 2)];
        let mut tight = Meter::new(64 << 10, 1_000_000);
        let picks = cuts(&axes, &joins, 0, &mut tight).unwrap();
        assert_eq!(picks.len(), 5);
        assert!(picks.iter().all(|&ix| ix < 16 && ix % 2 == 0));
        assert!(picks.windows(2).all(|p| p[0] < p[1]));
        let mut wide = Meter::new(2 << 20, 1_000_000);
        assert!(cuts(&axes, &joins, 0, &mut wide).unwrap().is_empty());
        assert!(tight.used > wide.used);

        let mut short = Meter::new(64 << 10, 100);
        assert!(cuts(&axes, &joins, 0, &mut short).is_none());
        let mut occupied = Meter::new(64 << 10, 1_000_000);
        assert!(cuts(&axes, &joins, 63 << 10, &mut occupied).is_none());
    }
}
