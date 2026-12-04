use super::{
    index::{self, Translations},
    parity, Pauli, StabilizerState,
};
use crate::BasisIndex;
use num_complex::Complex64;
use num_traits::One;
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::borrow::Cow;

/// An exact computational-basis amplitude, relative to the positive real
/// amplitude at the index's lowest supported address.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExactStabilizerAmplitude {
    /// An in-register address outside the state's support.
    Zero,
    /// The amplitude is `i^phase_quarters * 2^(-support_rank/2)`.
    Nonzero {
        /// Counterclockwise quarter turns from positive real, in 0..=3.
        phase_quarters: u8,
        /// The base-two logarithm of the number of supported basis states.
        /// The probability of this address is exactly `2^(-support_rank)`.
        support_rank: usize,
    },
}

/// A read-only index of the amplitudes of a pure stabilizer state. The tableau
/// encodes the state up to global phase, so the amplitude of the lowest
/// supported basis index is chosen to be positive real. Every other amplitude
/// has its physical phase relative to this reference.
#[derive(Debug, Clone)]
pub struct StabilizerAmplitudes {
    wires: usize,
    reference: BasisIndex,
    support_rank: usize,
    magnitude: f64,
    translations: Translations,
}

impl StabilizerState {
    /// Indexes the packed tableau once for repeated amplitude queries.
    pub fn amplitude_view(&self) -> StabilizerAmplitudes {
        StabilizerAmplitudes::build(Cow::Borrowed(self))
    }

    /// Consumes the tableau and reuses its storage when building a dense index.
    pub fn into_amplitude_view(self) -> StabilizerAmplitudes {
        StabilizerAmplitudes::build(Cow::Owned(self))
    }
}

impl StabilizerAmplitudes {
    fn build(state: Cow<'_, StabilizerState>) -> Self {
        let wires = state.wires;
        let (reference, translations) = index::build(state);
        let rank = match &translations {
            Translations::Sparse(rows) => rows.len(),
            Translations::Packed(rows) => rows.rank(),
        };
        StabilizerAmplitudes {
            wires,
            reference,
            support_rank: rank,
            magnitude: (-0.5 * rank as f64).exp2(),
            translations,
        }
    }
}

// Low X pivots determine sampling order. Only the support masks are needed.
fn echelon_x(rows: &mut [BasisIndex], wires: usize) {
    let mut rank = 0;
    for wire in 0..wires {
        if rank == rows.len() {
            break;
        }
        let wire = wire as u64;
        let Some(offset) = rows[rank..].iter().position(|row| row.bit(wire)) else {
            continue;
        };
        rows.swap(rank, rank + offset);
        let (pivot, rest) = rows[rank..].split_first_mut().unwrap();
        for row in rest {
            if row.bit(wire) {
                *row ^= &*pivot;
            }
        }
        rank += 1;
    }
}

fn sparse_phase(rows: &[Pauli], reference: &BasisIndex, index: &BasisIndex) -> Option<u8> {
    let mut from = reference.clone();
    let mut phase = 0;
    for row in rows {
        let pivot = row.x.bits() - 1;
        if from.bit(pivot) != index.bit(pivot) {
            // i^p X^x Z^z maps |b> to i^p (-1)^(z·b) |b xor x>.
            phase = (phase + row.phase + 2 * parity(&row.z, &from)) & 3;
            from ^= &row.x;
        }
    }
    (&from == index).then_some(phase)
}

impl StabilizerAmplitudes {
    /// The smallest supported index.
    ///
    /// # Panics
    /// If the index exceeds u128. [`Self::reference_index_wide`] supports the full register.
    pub fn reference_index(&self) -> u128 {
        u128::try_from(&self.reference).expect("reference exceeds u128; use reference_index_wide")
    }

    /// The smallest computational-basis index with a nonzero amplitude.
    pub fn reference_index_wide(&self) -> BasisIndex {
        self.reference.clone()
    }

    /// Origin and power-of-two spacing for a plot.
    ///
    /// # Panics
    /// If either value exceeds u128. [`Self::basis_slice_wide`] supports the full register.
    pub fn basis_slice(&self) -> (u128, u128) {
        let (first, stride) = self.basis_slice_wide();
        (
            u128::try_from(first).expect("origin exceeds u128; use basis_slice_wide"),
            u128::try_from(stride).expect("stride exceeds u128; use basis_slice_wide"),
        )
    }

    /// Bits below the stride are fixed throughout the support. A singleton uses stride one.
    pub fn basis_slice_wide(&self) -> (BasisIndex, BasisIndex) {
        let low = match &self.translations {
            Translations::Sparse(rows) => {
                rows.iter().filter_map(|row| row.x.trailing_zeros()).min()
            }
            Translations::Packed(rows) => rows.first_varied_wire(),
        };
        (
            self.reference.clone(),
            BasisIndex::one() << low.unwrap_or(0),
        )
    }

    /// Amplitude at a u128 address, including low addresses on wider registers.
    pub fn amplitude(&self, index: u128) -> Option<Complex64> {
        self.amplitude_wide(&BasisIndex::from(index))
    }

    /// Amplitude at a computational-basis index, or `None` outside the register.
    /// A valid outcome outside the state's support returns zero. Bit zero is q0.
    /// Supported amplitudes can underflow in `f64`. Use
    /// [`Self::exact_amplitude_wide`] to retain their magnitude and phase.
    pub fn amplitude_wide(&self, index: &BasisIndex) -> Option<Complex64> {
        (index.bits() <= self.wires as u64).then(|| self.amplitude_from_phase(self.phase_at(index)))
    }

    /// Exact amplitude at a u128 address, including low addresses on wider registers.
    pub fn exact_amplitude(&self, index: u128) -> Option<ExactStabilizerAmplitude> {
        self.exact_amplitude_wide(&BasisIndex::from(index))
    }

    /// Exact amplitude at any register width. Returns `None` for an out-of-range
    /// address and [`ExactStabilizerAmplitude::Zero`] for an unsupported address.
    pub fn exact_amplitude_wide(&self, index: &BasisIndex) -> Option<ExactStabilizerAmplitude> {
        (index.bits() <= self.wires as u64).then(|| self.exact_from_phase(self.phase_at(index)))
    }

    fn phase_at(&self, index: &BasisIndex) -> Option<u8> {
        match &self.translations {
            Translations::Sparse(rows) if rows.is_empty() => {
                (index == &self.reference).then_some(0)
            }
            Translations::Sparse(rows) => sparse_phase(rows, &self.reference, index),
            Translations::Packed(rows) => rows.phase(index),
        }
    }

    fn exact_from_phase(&self, phase: Option<u8>) -> ExactStabilizerAmplitude {
        match phase {
            Some(phase_quarters) => ExactStabilizerAmplitude::Nonzero {
                phase_quarters,
                support_rank: self.support_rank,
            },
            None => ExactStabilizerAmplitude::Zero,
        }
    }

    /// Floating-point amplitudes in input order, with the same bounds and
    /// underflow behavior as [`Self::amplitude_wide`].
    pub fn amplitudes_wide(&self, indices: &[BasisIndex]) -> Vec<Option<Complex64>> {
        self.map_amplitudes(indices, |phase| self.amplitude_from_phase(phase))
    }

    /// Exact amplitudes in input order, with the same bounds and support
    /// behavior as [`Self::exact_amplitude_wide`].
    pub fn exact_amplitudes_wide(
        &self,
        indices: &[BasisIndex],
    ) -> Vec<Option<ExactStabilizerAmplitude>> {
        self.map_amplitudes(indices, |phase| self.exact_from_phase(phase))
    }

    fn map_amplitudes<T>(
        &self,
        indices: &[BasisIndex],
        convert: impl Fn(Option<u8>) -> T,
    ) -> Vec<Option<T>> {
        #[cfg(feature = "quadratic-stabilizer-index")]
        if let Translations::Packed(rows) = &self.translations {
            if let Some(phases) = rows.quadratic_batch(indices, self.wires) {
                return indices
                    .iter()
                    .zip(phases)
                    .map(|(index, phase)| {
                        (index.bits() <= self.wires as u64).then(|| convert(phase))
                    })
                    .collect();
            }
        }
        indices
            .iter()
            .map(|index| (index.bits() <= self.wires as u64).then(|| convert(self.phase_at(index))))
            .collect()
    }

    fn amplitude_from_phase(&self, phase: Option<u8>) -> Complex64 {
        let m = self.magnitude;
        match phase {
            None => Complex64::ZERO,
            Some(0) => Complex64::new(m, 0.0),
            Some(1) => Complex64::new(0.0, m),
            Some(2) => Complex64::new(-m, 0.0),
            Some(_) => Complex64::new(0.0, -m),
        }
    }

    /// Each translation pairs supported outcomes of equal probability. A wire
    /// varied by any translation is therefore unbiased; every other wire is fixed.
    pub fn probability_one(&self, wire: usize) -> Option<f32> {
        if wire >= self.wires {
            return None;
        }
        let varied = match &self.translations {
            Translations::Sparse(rows) => rows.iter().any(|row| row.x.bit(wire as u64)),
            Translations::Packed(rows) => rows.varies(wire),
        };
        Some(if varied {
            0.5
        } else {
            f32::from(u8::from(self.reference.bit(wire as u64)))
        })
    }

    /// Sample this indexed state with inline outcomes for registers up to 128 wires.
    ///
    /// # Panics
    /// For wider registers, use [`Self::sample_wide`].
    pub fn sample(&self, shots: u32, seed: u64) -> Vec<u128> {
        assert!(
            self.wires <= u128::BITS as usize,
            "use sample_wide for registers wider than 128 wires"
        );
        self.sample_indices(seed)
            .take(shots as usize)
            .map(|bits| u128::try_from(bits).expect("wire count fits in u128"))
            .collect()
    }

    /// Sample the support of this indexed state, preserving all wires in each shot.
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        self.sample_indices(seed).take(shots as usize).collect()
    }

    pub(in crate::core::stabilizer) fn support_translations(&self) -> Vec<BasisIndex> {
        match &self.translations {
            Translations::Sparse(rows) => rows.iter().map(|row| row.x.clone()).collect(),
            Translations::Packed(rows) => rows.x_masks(),
        }
    }

    pub(in crate::core::stabilizer) fn num_qubits(&self) -> usize {
        self.wires
    }

    pub(in crate::core::stabilizer) fn support_rank(&self) -> usize {
        self.support_rank
    }

    /// Low-to-high pivots are precisely the wires whose conditional readout is
    /// random. Draw these physical bits in order, as for successive Z measurements.
    fn sample_indices(&self, seed: u64) -> impl Iterator<Item = BasisIndex> + '_ {
        let mut rows = self.support_translations();
        echelon_x(&mut rows, self.wires);
        let pivots: Vec<_> = rows
            .into_iter()
            .map(|row| (row.trailing_zeros().expect("independent translation"), row))
            .collect();
        let mut rng = StdRng::seed_from_u64(seed);
        std::iter::repeat_with(move || {
            let mut outcome = self.reference.clone();
            for (wire, translation) in &pivots {
                if outcome.bit(*wire) != rng.gen::<bool>() {
                    outcome ^= translation;
                }
            }
            outcome
        })
    }
}
