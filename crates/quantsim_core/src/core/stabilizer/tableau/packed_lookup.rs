use crate::BasisIndex;

#[cfg(feature = "quadratic-stabilizer-index")]
mod quadratic;
#[cfg(feature = "quadratic-stabilizer-index")]
use quadratic::QuadraticIndex;

const INLINE_WORDS: usize = 64;

/// Descending-pivot translation rows and the reference, retained in the layout
/// produced by dense elimination.
#[derive(Debug, Clone)]
pub(super) struct PackedTranslations {
    #[cfg(all(feature = "quadratic-stabilizer-index", not(target_arch = "wasm32")))]
    adaptive: Option<std::sync::Arc<std::sync::RwLock<PackedTranslations>>>,
    reference: Vec<u64>,
    data: Vec<u64>,
    phases: Vec<u8>,
    by_pivot: Vec<Option<usize>>,
    varied: Vec<u64>,
    // In quadratic form, data contains only the word-aligned upper triangle
    // of pair coefficients. The linear coefficients remain in phases.
    #[cfg(feature = "quadratic-stabilizer-index")]
    quadratic: Option<QuadraticIndex>,
}

impl PackedTranslations {
    pub(super) fn new(wires: usize, reference: Vec<u64>, data: Vec<u64>, phases: Vec<u8>) -> Self {
        let words = reference.len();
        let mut by_pivot = vec![None; wires];
        let mut varied = vec![0; words];
        for (index, row) in data.chunks_exact(2 * words).enumerate() {
            let x = &row[..words];
            let pivot = highest_bit(x);
            by_pivot[pivot] = Some(index);
            for (varied, x) in varied.iter_mut().zip(x) {
                *varied |= x;
            }
        }
        Self {
            #[cfg(all(feature = "quadratic-stabilizer-index", not(target_arch = "wasm32")))]
            adaptive: None,
            reference,
            data,
            phases,
            by_pivot,
            varied,
            #[cfg(feature = "quadratic-stabilizer-index")]
            quadratic: None,
        }
    }

    pub(super) fn rank(&self) -> usize {
        #[cfg(all(feature = "quadratic-stabilizer-index", not(target_arch = "wasm32")))]
        if let Some(index) = &self.adaptive {
            return index.read().unwrap().phases.len();
        }
        self.phases.len()
    }

    pub(super) fn first_varied_wire(&self) -> Option<u64> {
        let word = self.varied.iter().position(|&bits| bits != 0)?;
        Some(word as u64 * 64 + u64::from(self.varied[word].trailing_zeros()))
    }

    pub(super) fn varies(&self, wire: usize) -> bool {
        self.varied[wire / 64] & (1 << (wire % 64)) != 0
    }

    pub(super) fn x_masks(&self) -> Vec<BasisIndex> {
        #[cfg(all(feature = "quadratic-stabilizer-index", not(target_arch = "wasm32")))]
        if let Some(adaptive) = &self.adaptive {
            return adaptive.read().unwrap().x_masks();
        }
        #[cfg(feature = "quadratic-stabilizer-index")]
        if let Some(index) = &self.quadratic {
            return index.x_masks(&self.by_pivot);
        }
        let words = self.reference.len();
        self.data
            .chunks_exact(2 * words)
            .map(|row| basis_index(&row[..words]))
            .collect()
    }

    pub(super) fn phase(&self, index: &BasisIndex) -> Option<u8> {
        #[cfg(all(feature = "quadratic-stabilizer-index", not(target_arch = "wasm32")))]
        if let Some(rows) = self.adaptive_rows() {
            return rows.phase(index);
        }
        #[cfg(feature = "quadratic-stabilizer-index")]
        if let Some(quadratic) = &self.quadratic {
            return self.quadratic_phase(index, quadratic);
        }

        let words = self.reference.len();
        let mut inline = [0; 2 * INLINE_WORDS];
        let mut heap;
        let workspace = if words <= INLINE_WORDS {
            &mut inline[..2 * words]
        } else {
            heap = vec![0; 2 * words];
            &mut heap
        };
        let (from, target) = workspace.split_at_mut(words);
        from.copy_from_slice(&self.reference);
        for (target, bits) in target.iter_mut().zip(index.iter_u64_digits()) {
            *target = bits;
        }

        let mut phase = 0;
        // A translator changes no bit higher than its pivot. Jump straight
        // to the highest mismatch. Missing pivots identify off-support inputs.
        for word in (0..words).rev() {
            let mut delta = from[word] ^ target[word];
            while delta != 0 {
                let pivot = word * 64 + 63 - delta.leading_zeros() as usize;
                let row = self.by_pivot[pivot]?;
                let start = row * 2 * words;
                let (x, z) = self.data[start..start + 2 * words].split_at(words);
                let mut parity = 0;
                for ((bits, x), z) in from.iter_mut().zip(x).zip(z) {
                    parity ^= *bits & z;
                    *bits ^= x;
                }
                phase = (phase + self.phases[row] + 2 * (parity.count_ones() & 1) as u8) & 3;
                delta = from[word] ^ target[word];
            }
        }
        Some(phase)
    }
}

pub(super) fn highest_bit(bits: &[u64]) -> usize {
    let word = bits
        .iter()
        .rposition(|&bits| bits != 0)
        .expect("independent translation");
    word * 64 + 63 - bits[word].leading_zeros() as usize
}

pub(super) fn basis_index(words: &[u64]) -> BasisIndex {
    BasisIndex::new(
        words
            .iter()
            .flat_map(|&word| [word as u32, (word >> 32) as u32])
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn heap_workspace_checks_phase_and_support_above_4096_wires() {
        let wires = 4097usize;
        let words = wires.div_ceil(64);
        let mut reference = vec![0; words];
        reference[0] = 1;

        let mut rows = vec![0; 4 * words];
        // First row translates q4096 and q64 with phase iXZ.
        rows[64] = 1;
        rows[1] = 1;
        rows[words] = 1;
        rows[words + 1] = 1;
        rows[2 * words] = 1 << 63;
        let translations = PackedTranslations::new(wires, reference, rows, vec![1, 2]);

        let one = BasisIndex::from(1u8);
        let high = &one << 4096usize;
        assert_eq!(translations.phase(&one), Some(0));
        assert_eq!(
            translations.phase(&(&one | &high | (&one << 64usize))),
            Some(3)
        );
        assert_eq!(translations.phase(&(&one | (&one << 63usize))), Some(2));
        assert_eq!(translations.phase(&(&one | &high)), None);
    }
}
