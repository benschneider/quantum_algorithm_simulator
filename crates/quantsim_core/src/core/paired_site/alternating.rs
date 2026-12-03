//! Conditional product readout for a signed phase chain with H on its odd wires.
//! A site shares only its next even input with the unmeasured suffix.
use crate::core::circuit::{phase::controlled_quarters, Circuit};
use crate::core::types::{Gate, QubitPrep};
use crate::BasisIndex;
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};

#[derive(Clone, Copy, PartialEq)]
enum Stage {
    Basis,
    Signed,
    Transformed,
}

#[derive(Debug)]
struct Site {
    even_sign: u8,
    odd_sign: u8,
    left: u8,
    right: u8,
    sampling_class: u8,
    weights: [[[u8; 2]; 2]; 2],
}

// Twice P(odd output | even input, next even input), for next = 0 and 1.
const fn conditional_weights(sign: u8, left: u8, right: u8, even: u8, odd: u8) -> [u8; 2] {
    let phase = sign + left * even + 2 * odd;
    let weights = [2, 1, 0, 1];
    [
        weights[(phase % 4) as usize],
        weights[((phase + right) % 4) as usize],
    ]
}

impl Site {
    fn new(even_sign: u8, odd_sign: u8, left: u8, right: u8, swapped: bool) -> Self {
        let sampling_class = ((odd_sign / 2 * 4 + left) * 4 + right) * 2 + u8::from(swapped);
        Self {
            even_sign,
            odd_sign,
            left,
            right,
            sampling_class,
            weights: std::array::from_fn(|even| {
                std::array::from_fn(|odd| {
                    conditional_weights(odd_sign, left, right, even as u8, odd as u8)
                })
            }),
        }
    }
}

// A pair has two possible bit orders, two signs and two quarter-turn edges.
// All circuits share the same CDF rows for these 64 local configurations.
#[derive(Clone, Copy)]
struct DrawRow {
    total: u8,
    // Low two bits give the output; the upper bits select the next weight pair.
    choices: [u8; 16],
}

// Return the physical output and its two outgoing weights in MPS draw order.
#[inline]
const fn branch(class: usize, digit: usize) -> (usize, usize, usize) {
    let sign = (class / 32) * 2;
    let left = (class / 8) % 4;
    let right = (class / 2) % 4;
    let output = if class % 2 == 0 {
        digit
    } else {
        (digit / 2) + 2 * (digit % 2)
    };
    let [a, b] = conditional_weights(
        sign as u8,
        left as u8,
        right as u8,
        (output & 1) as u8,
        (output / 2) as u8,
    );
    (output, a as usize, b as usize)
}

const fn paired_cdf() -> [[DrawRow; 9]; 64] {
    let empty = DrawRow {
        total: 0,
        choices: [0; 16],
    };
    let mut table = [[empty; 9]; 64];
    let mut class = 0;
    while class < 64 {
        let mut state = 0;
        while state < 9 {
            // Each incoming conditional weight is 0, 1 or 2.
            let incoming = [state / 3, state % 3];
            let row = &mut table[class][state];
            let mut digit = 0;
            while digit < 4 {
                let (output, a, b) = branch(class, digit);
                let end = row.total + (incoming[output & 1] * (a + b)) as u8;
                while row.total < end {
                    row.choices[row.total as usize] = ((3 * a + b) * 4 + output) as u8;
                    row.total += 1;
                }
                digit += 1;
            }
            state += 1;
        }
        class += 1;
    }
    table
}

static PAIRED_CDF: [[DrawRow; 9]; 64] = paired_cdf();

#[derive(Debug)]
pub(super) struct AlternatingChain {
    sites: Vec<Site>,
}

impl AlternatingChain {
    pub(super) fn from_prefix(circuit: &Circuit, depth: usize) -> Option<Self> {
        let n = circuit.num_qubits;
        let columns = &circuit.steps[..depth.min(circuit.steps.len())];
        if n < 2
            || !n.is_multiple_of(2)
            || circuit.initial_state.is_some()
            || circuit.initial_preps.len() != n
            || !columns
                .iter()
                .rev()
                .find(|ops| !ops.is_empty())?
                .iter()
                .any(|op| matches!((&op.id, op.qubits.as_slice()), (Gate::H, [q]) if q%2==1))
        {
            return None;
        }

        // Per-wire stages allow commuting gates to be reordered across columns.
        // All edges used by an odd target must precede its final H.
        let mut wires: Vec<_> = circuit
            .initial_preps
            .iter()
            .map(|prep| match prep {
                Some(QubitPrep::Plus) => (Stage::Signed, 0),
                Some(QubitPrep::Minus) => (Stage::Signed, 2),
                Some(QubitPrep::One) => (Stage::Basis, 2),
                Some(QubitPrep::Zero) | None => (Stage::Basis, 0),
            })
            .collect();
        let mut edges = vec![0u8; n]; // Last odd wire has no right neighbor.
        for op in columns.iter().flatten() {
            if op.matrix.is_some() {
                return None;
            }
            match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
                (Gate::H, &[q], []) => {
                    let (stage, _) = wires.get_mut(q as usize)?;
                    *stage = match *stage {
                        Stage::Basis => Stage::Signed,
                        Stage::Signed if q % 2 == 1 => Stage::Transformed,
                        _ => return None,
                    };
                }
                (Gate::Z, &[q], []) => {
                    let (stage, sign) = wires.get_mut(q as usize)?;
                    if *stage != Stage::Signed {
                        return None;
                    }
                    *sign ^= 2;
                }
                (_, &[a, b], _) if a.abs_diff(b) == 1 => {
                    let q = a.min(b) as usize;
                    if wires.get(q)?.0 != Stage::Signed || wires.get(q + 1)?.0 != Stage::Signed {
                        return None;
                    }
                    let turn = if op.id == Gate::CZ && op.params.is_empty() {
                        2
                    } else {
                        controlled_quarters(op)?
                    };
                    edges[q] = edges[q].wrapping_add_signed(turn) & 3;
                }
                _ => return None,
            }
        }
        if edges[..n - 1].contains(&0)
            || !wires
                .chunks_exact(2)
                .all(|p| p[0].0 == Stage::Signed && p[1].0 == Stage::Transformed)
        {
            return None;
        }
        let sites = wires
            .chunks_exact(2)
            .zip(edges.chunks_exact(2))
            .enumerate()
            .map(|(i, (w, e))| Site::new(w[0].1, w[1].1, e[0], e[1], i % 2 == 1))
            .collect();
        Some(Self { sites })
    }

    pub(super) fn retained_bytes(&self) -> usize {
        self.sites.capacity() * size_of::<Site>()
    }

    pub(super) fn amplitude_wide(&self, index: &BasisIndex) -> Option<Complex64> {
        let mut free = self.sites.len() * 2;
        if index.bits() > free as u64 {
            return None;
        }
        let mut phase = 0u8;
        let mut even = u8::from(index.bit(0));
        for (i, site) in self.sites.iter().enumerate() {
            let wire = 2 * i as u64;
            let odd = u8::from(index.bit(wire + 1));
            let next = u8::from(index.bit(wire + 2));
            phase += 2 * site.even_sign * even;
            match (site.odd_sign + site.left * even + site.right * next + 2 * odd) % 4 {
                0 => free -= 1,
                1 => phase += 1,
                2 => return Some(Complex64::ZERO),
                _ => phase += 7,
            }
            phase &= 7;
            even = next;
        }
        let (re, im) = [
            (1, 0),
            (1, 1),
            (0, 1),
            (-1, 1),
            (-1, 0),
            (-1, -1),
            (0, -1),
            (1, -1),
        ][usize::from(phase)];
        // Odd eighth turns add another sqrt(2) denominator to each component.
        // Scale each component once, including at the subnormal boundary.
        let scale = 2f64.powf(-0.5 * (free + usize::from(phase & 1)) as f64);
        Some(Complex64::new(f64::from(re) * scale, f64::from(im) * scale))
    }

    fn sample_pairs<const USE_TABLE: bool>(
        &self,
        rng: &mut StdRng,
        mut set: impl FnMut(usize, u32),
    ) {
        if USE_TABLE {
            let mut state = 4; // incoming weights [1, 1] in base three
            for (i, site) in self.sites.iter().enumerate() {
                let row = &PAIRED_CDF[usize::from(site.sampling_class)][state];
                let rank = (rng.gen::<f64>() * f64::from(row.total)) as usize;
                let choice = row.choices[rank];
                set(2 * i, u32::from(choice & 3));
                state = usize::from(choice >> 2);
            }
            return;
        }
        let mut incoming = [1u8; 2];
        for (i, site) in self.sites.iter().enumerate() {
            let total = 4 * (incoming[0] + incoming[1]);
            let mut draw = (rng.gen::<f64>() * f64::from(total)) as u8;
            for digit in 0..4 {
                let (even, odd) = if i % 2 == 0 {
                    (digit & 1, digit >> 1)
                } else {
                    (digit >> 1, digit & 1)
                };
                let outgoing = site.weights[even][odd];
                let mass = incoming[even] * (outgoing[0] + outgoing[1]);
                if draw < mass {
                    set(2 * i, (even + 2 * odd) as u32);
                    incoming = outgoing;
                    break;
                }
                draw -= mass;
            }
        }
    }

    pub(super) fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        // A cold table lookup pays off after roughly 64 pair visits per batch.
        if self.sites.len().saturating_mul(shots as usize) < 64 {
            self.sample_batch::<false>(shots, seed)
        } else {
            self.sample_batch::<true>(shots, seed)
        }
    }

    fn sample_batch<const USE_TABLE: bool>(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        let mut rng = StdRng::seed_from_u64(seed);
        let width = self.sites.len() * 2;
        (0..shots)
            .map(|_| {
                if width <= 128 {
                    let mut address = 0u128;
                    self.sample_pairs::<USE_TABLE>(&mut rng, |wire, bits| {
                        address |= u128::from(bits) << wire
                    });
                    address.into()
                } else {
                    let mut words = vec![0u32; width.div_ceil(32)];
                    self.sample_pairs::<USE_TABLE>(&mut rng, |wire, bits| {
                        words[wire / 32] |= bits << (wire % 32)
                    });
                    BasisIndex::new(words)
                }
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paired_table_matches_every_cumulative_interval() {
        for sign in [0, 2] {
            for left in 0..4 {
                for right in 0..4 {
                    for swapped in [false, true] {
                        let site = Site::new(0, sign, left, right, swapped);
                        for a in 0..=2u8 {
                            for b in 0..=2u8 {
                                let row = &PAIRED_CDF[usize::from(site.sampling_class)]
                                    [usize::from(3 * a + b)];
                                let mut expected = Vec::new();
                                for digit in 0..4 {
                                    let (even, odd) = if swapped {
                                        (digit >> 1, digit & 1)
                                    } else {
                                        (digit & 1, digit >> 1)
                                    };
                                    let weight =
                                        |next| match (sign + left * even + right * next + 2 * odd)
                                            % 4
                                        {
                                            0 => 2u8,
                                            2 => 0,
                                            _ => 1,
                                        };
                                    let count =
                                        [a, b][usize::from(even)] * (weight(0u8) + weight(1u8));
                                    let choice =
                                        (3 * weight(0u8) + weight(1u8)) * 4 + 2 * odd + even;
                                    expected
                                        .extend(std::iter::repeat_n(choice, usize::from(count)));
                                }
                                assert_eq!(row.total, 4 * (a + b));
                                assert_eq!(&row.choices[..usize::from(row.total)], expected);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn coherent_odd_targets_round_after_the_transform() {
        // On address zero every odd H transforms a plus leaf to |0>. Only
        // the even wires contribute a remaining factor of 1/sqrt(2).
        for (count, expected_bits) in [(2148, 1), (2149, 1), (2150, 0)] {
            let chain = AlternatingChain {
                sites: (0..count)
                    .map(|i| Site::new(0, 0, 1, u8::from(i + 1 < count), i % 2 == 1))
                    .collect(),
            };
            let amplitude = chain.amplitude_wide(&BasisIndex::ZERO).unwrap();
            assert_eq!(amplitude.re.to_bits(), expected_bits);
            assert_eq!(amplitude.im, 0.0);
        }
    }
}
