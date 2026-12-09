use crate::BasisIndex;

mod amplitudes;
mod branch;
pub(super) use branch::Branch;
mod index;
mod packed_lookup;
pub use amplitudes::{ExactStabilizerAmplitude, StabilizerAmplitudes};

/// Represents i^phase X^x Z^z, with all X factors ordered before all Z factors.
/// In particular Y = iXZ. This convention keeps the phase of a row product explicit.
#[derive(Clone, Debug, Default)]
struct Pauli {
    x: BasisIndex,
    z: BasisIndex,
    phase: u8,
}

fn parity(a: &BasisIndex, b: &BasisIndex) -> u8 {
    let overlap = a
        .iter_u64_digits()
        .zip(b.iter_u64_digits())
        .fold(0_u64, |acc, (x, z)| acc ^ (x & z));
    (overlap.count_ones() & 1) as u8
}

impl Pauli {
    fn multiply(&mut self, rhs: &Self) {
        // Moving rhs's X factors past our Z factors gives one minus sign per overlap.
        self.phase = (self.phase + rhs.phase + 2 * parity(&self.z, &rhs.x)) & 3;
        self.x ^= &rhs.x;
        self.z ^= &rhs.z;
    }
}

/// Forward Aaronson–Gottesman tableau stored by qubit column. Each X or Z
/// column packs the bits of every Pauli row, with the destabilizer and
/// stabilizer halves padded to word boundaries. The two phase bit planes use
/// the same row layout. Gates act on up to 64 rows with each word operation.
#[derive(Clone, Debug)]
pub struct StabilizerState {
    wires: usize,
    words_per_half: usize,
    x: Vec<u64>,
    z: Vec<u64>,
    phase_low: Vec<u64>,
    phase_high: Vec<u64>,
}

impl StabilizerState {
    /// Heap bytes requested for the packed tableau, excluding the circuit and readout.
    pub fn packed_payload_bytes(wires: usize) -> u128 {
        // Two components and two phase planes, each covering both row halves.
        (wires as u128 + 1) * wires.div_ceil(64) as u128 * 32
    }

    pub(super) fn zero(wires: usize) -> Result<Self, String> {
        debug_assert!(wires > 0);
        let words_per_half = wires.div_ceil(64);
        let column_words = 2 * words_per_half;
        if Self::packed_payload_bytes(wires) > usize::MAX as u128 {
            return Err("The stabilizer tableau exceeds this platform's address space.".into());
        }
        let zero_words = |len| {
            let mut words = Vec::new();
            words
                .try_reserve_exact(len)
                .map_err(|e| format!("Cannot allocate a {wires}-qubit stabilizer tableau: {e}."))?;
            words.resize(len, 0);
            Ok::<_, String>(words)
        };
        let mut state = Self {
            wires,
            words_per_half,
            x: zero_words(wires * column_words)?,
            z: zero_words(wires * column_words)?,
            phase_low: zero_words(column_words)?,
            phase_high: zero_words(column_words)?,
        };
        for wire in 0..wires {
            let word = wire * column_words + wire / 64;
            let bit = 1 << (wire % 64);
            state.x[word] = bit;
            state.z[word + words_per_half] = bit;
        }
        Ok(state)
    }

    fn column(&self, wire: usize) -> std::ops::Range<usize> {
        let words = 2 * self.words_per_half;
        wire * words..(wire + 1) * words
    }

    pub(super) fn h(&mut self, wire: usize) {
        let column = self.column(wire);
        for ((x, z), high) in self.x[column.clone()]
            .iter_mut()
            .zip(&mut self.z[column])
            .zip(&mut self.phase_high)
        {
            *high ^= *x & *z; // Exchanging X and Z reverses XZ.
            std::mem::swap(x, z);
        }
    }

    pub(super) fn s(&mut self, wire: usize) {
        let column = self.column(wire);
        for (((&x, z), low), high) in self.x[column.clone()]
            .iter()
            .zip(&mut self.z[column])
            .zip(&mut self.phase_low)
            .zip(&mut self.phase_high)
        {
            // S maps X to iXZ. Add the X bit to the phase modulo four.
            *high ^= *low & x;
            *low ^= x;
            *z ^= x;
        }
    }

    pub(super) fn x(&mut self, wire: usize) {
        let column = self.column(wire);
        for (phase, z) in self.phase_high.iter_mut().zip(&self.z[column]) {
            *phase ^= z;
        }
    }

    pub(super) fn y(&mut self, wire: usize) {
        let column = self.column(wire);
        for ((phase, x), z) in self
            .phase_high
            .iter_mut()
            .zip(&self.x[column.clone()])
            .zip(&self.z[column])
        {
            *phase ^= x ^ z;
        }
    }

    pub(super) fn z(&mut self, wire: usize) {
        let column = self.column(wire);
        for (phase, x) in self.phase_high.iter_mut().zip(&self.x[column]) {
            *phase ^= x;
        }
    }

    pub(super) fn cx(&mut self, control: usize, target: usize) {
        let control = self.column(control);
        let target = self.column(target);
        let [x_control, x_target] = self
            .x
            .get_disjoint_mut([control.clone(), target.clone()])
            .expect("validated distinct CX wires");
        let [z_control, z_target] = self
            .z
            .get_disjoint_mut([control, target])
            .expect("validated distinct CX wires");
        // Xs remain before Zs under conjugation, so CX introduces no phase.
        for (target, control) in x_target.iter_mut().zip(x_control) {
            *target ^= *control;
        }
        for (control, target) in z_control.iter_mut().zip(z_target) {
            *control ^= *target;
        }
    }

    pub(super) fn cz(&mut self, a: usize, b: usize) {
        let a = self.column(a);
        let b = self.column(b);
        let xa = &self.x[a.clone()];
        let xb = &self.x[b.clone()];
        let [za, zb] = self
            .z
            .get_disjoint_mut([a, b])
            .expect("validated distinct CZ wires");
        // Each X adds Z on the opposite wire. Moving that Z past the
        // other X contributes a minus sign in our X-before-Z ordering.
        for i in 0..xa.len() {
            self.phase_high[i] ^= xa[i] & xb[i];
            za[i] ^= xb[i];
            zb[i] ^= xa[i];
        }
    }

    fn stabilizer_phase(&self, row: usize) -> u8 {
        let word = self.words_per_half + row / 64;
        let bit = 1 << (row % 64);
        u8::from(self.phase_low[word] & bit != 0)
            | (u8::from(self.phase_high[word] & bit != 0) << 1)
    }

    pub(super) fn z_measurement_varies(&self, wire: usize) -> bool {
        self.x[self.column(wire)][self.words_per_half..]
            .iter()
            .any(|&bits| bits != 0)
    }

    /// Exact probability of reading 1 on a wire, or `None` for an invalid wire.
    /// Inspection leaves the state intact.
    pub fn probability_one(&self, wire: usize) -> Option<f32> {
        if wire >= self.wires {
            return None;
        }
        if self.z_measurement_varies(wire) {
            return Some(0.5);
        }
        Some(self.fixed_wire_probability(wire, &mut vec![0; self.words_per_half]))
    }

    /// Tableau payload plus a reusable Z row for exact one-wire marginals.
    pub fn marginal_workspace_bytes(wires: usize) -> u128 {
        Self::packed_payload_bytes(wires) + wires.div_ceil(64) as u128 * 8
    }

    /// Visit each wire without constructing an amplitude or sampling index.
    pub fn visit_probabilities_one(&self, mut visit: impl FnMut(usize, f32)) {
        let mut z = vec![0; self.words_per_half];
        for wire in 0..self.wires {
            let probability = if self.z_measurement_varies(wire) {
                0.5
            } else {
                self.fixed_wire_probability(wire, &mut z)
            };
            visit(wire, probability);
        }
    }

    fn fixed_wire_probability(&self, wire: usize, z: &mut [u64]) -> f32 {
        // ±Z on this wire is the product of the stabilizers whose paired
        // destabilizers anticommute with Z. Only the product's Z mask and
        // phase are needed to multiply the next row in i^phase XZ order.
        z.fill(0);
        let mut phase = 0;
        for row in set_bits(&self.x[self.column(wire)][..self.words_per_half]) {
            phase += self.stabilizer_phase(row);
            let row_word = self.words_per_half + row / 64;
            let row_bit = 1 << (row % 64);
            for q in 0..self.wires {
                let word = self.column(q).start + row_word;
                let bit = 1 << (q % 64);
                if z[q / 64] & bit != 0 && self.x[word] & row_bit != 0 {
                    phase ^= 2;
                }
                if self.z[word] & row_bit != 0 {
                    z[q / 64] ^= bit;
                }
            }
            phase &= 3;
        }
        debug_assert!(phase == 0 || phase == 2);
        f32::from(phase / 2)
    }

    /// Draw reproducible joint computational-basis samples. Bit 0 is wire q0.
    ///
    /// # Panics
    /// For registers wider than 128 qubits, use [`Self::sample_wide`].
    pub fn sample(&self, shots: u32, seed: u64) -> Vec<u128> {
        assert!(
            self.wires <= u128::BITS as usize,
            "use sample_wide for registers wider than 128 wires"
        );
        self.amplitude_view().sample(shots, seed)
    }

    /// Draw reproducible joint samples with every outcome bit preserved.
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        self.amplitude_view().sample_wide(shots, seed)
    }
}

fn set_bits(words: &[u64]) -> impl Iterator<Item = usize> + '_ {
    words.iter().enumerate().flat_map(|(word, &bits)| {
        let mut bits = bits;
        std::iter::from_fn(move || {
            if bits == 0 {
                return None;
            }
            let index = word * 64 + bits.trailing_zeros() as usize;
            bits &= bits - 1;
            Some(index)
        })
    })
}

#[cfg(test)]
mod cz_tests {
    use super::*;

    #[test]
    fn packed_cz_matches_h_cx_h_on_every_local_pauli() {
        for (a, b) in [(0, 64), (64, 0)] {
            let mut direct = StabilizerState::zero(65).unwrap();
            for i in direct.column(a) {
                direct.x[i] = 0xaaaa_aaaa_aaaa_aaaa;
                direct.z[i] = 0xcccc_cccc_cccc_cccc;
            }
            for i in direct.column(b) {
                direct.x[i] = 0xf0f0_f0f0_f0f0_f0f0;
                direct.z[i] = 0xff00_ff00_ff00_ff00;
            }
            direct.phase_low.fill(0xffff_0000_ffff_0000);
            direct.phase_high.fill(0xffff_ffff_0000_0000);
            let mut reference = direct.clone();
            reference.h(b);
            reference.cx(a, b);
            reference.h(b);
            direct.cz(a, b);
            assert_eq!(direct.x, reference.x);
            assert_eq!(direct.z, reference.z);
            assert_eq!(direct.phase_low, reference.phase_low);
            assert_eq!(direct.phase_high, reference.phase_high);
        }
    }
}
