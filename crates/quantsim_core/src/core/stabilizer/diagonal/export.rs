//! Bulk expansion of affine support with its quadratic stabilizer phase.
use super::{
    eighth_root, quarter, CliffordDiagonalState, Phase, ScaledAmplitude, StabilizerAmplitudes,
};
use num_complex::{Complex32, Complex64};

fn narrow(z: Complex64) -> Complex32 {
    Complex32::new(z.re as f32, z.im as f32)
}

fn coefficient(phase: Complex64, q: u8, rank: usize) -> Complex32 {
    narrow(ScaledAmplitude::from_half_power(eighth_root(q * 2) * phase, rank).to_complex64())
}

// Use low physical wires first in the Gray walk. For full support, reduction
// produces the unit basis and each consecutive pair of writes shares a cache line.
fn translations(index: &StabilizerAmplitudes) -> Vec<usize> {
    let mut pivots = vec![0; index.num_qubits()];
    for mask in index.support_translations() {
        let mut x = usize::try_from(mask).expect("export width fits in usize");
        while x != 0 {
            let pivot = x.ilog2() as usize;
            if pivots[pivot] == 0 {
                pivots[pivot] = x;
                break;
            }
            x ^= pivots[pivot];
        }
    }
    for bit in 0..pivots.len() {
        let row = pivots[bit];
        for other in &mut pivots[bit + 1..] {
            if (*other >> bit) & 1 != 0 {
                *other ^= row;
            }
        }
    }
    pivots.retain(|&x| x != 0);
    pivots
}

fn gather(value: usize, mut mask: usize) -> usize {
    let mut result = 0;
    let mut bit = 1;
    while mask != 0 {
        if value & (mask & mask.wrapping_neg()) != 0 {
            result |= bit;
        }
        mask &= mask - 1;
        bit <<= 1;
    }
    result
}

impl CliffordDiagonalState {
    /// Expand all physical amplitudes in computational-basis order. The byte
    /// ceiling covers the returned vector. Registers whose vector cannot fit
    /// in the address space or the supplied budget are rejected before allocation.
    pub fn export_dense_f32(&self, max_bytes: usize) -> Result<Vec<Complex32>, String> {
        let wires = self.prefix.num_qubits();
        let rank = self.prefix.support_rank();
        debug_assert!(rank <= wires);
        let max_len = max_bytes.min(isize::MAX as usize) / size_of::<Complex32>();
        if wires >= usize::BITS as usize || (1usize << wires) > max_len {
            return Err(format!("dense export of {wires} qubits exceeds the address space or {max_bytes}-byte output budget"));
        }
        let len = 1usize << wires;
        let mut output = Vec::new();
        output.try_reserve_exact(len).map_err(|e| e.to_string())?;
        if self.local.is_some() {
            output.extend(
                (0..len).map(|i| narrow(self.amplitude(i as u128).expect("valid address"))),
            );
            return Ok(output);
        }
        output.resize(len, Complex32::ZERO);
        let origin = self.prefix.reference_index() as usize;
        let rows = translations(&self.prefix);
        debug_assert_eq!(rank, rows.len());
        // In support coordinates x the phase exponent modulo four is
        // q(0) + sum(a_i x_i) + 2 sum(b_ij x_i x_j). Evaluate singletons and
        // pairs once to recover a and b, then update only terms touching the
        // single coordinate flipped by each Gray-code step.
        let q = |address: usize| quarter(&self.prefix, &address.into()).expect("affine support");
        let origin_q = q(origin);
        let linear: Vec<_> = rows
            .iter()
            .map(|&row| (q(origin ^ row) + 4 - origin_q) & 3)
            .collect();
        let mut cross = vec![0usize; rank];
        for i in 0..rank {
            for j in 0..i {
                let mixed =
                    (q(origin ^ rows[i] ^ rows[j]) + 12 - origin_q - linear[i] - linear[j]) & 3;
                debug_assert!(mixed == 0 || mixed == 2);
                if mixed == 2 {
                    cross[i] |= 1 << j;
                    cross[j] |= 1 << i;
                }
            }
        }

        // Small suffixes depend on few physical bits. Cache their exact f64
        // product in authored order, including the final scale and f32 rounding.
        let mut mask = 0usize;
        for op in &self.suffix {
            match op {
                Phase::All(wires, ..) => {
                    for wire in wires {
                        mask |= 1usize << wire;
                    }
                }
                Phase::Rz(wire, ..) => mask |= 1usize << wire,
            }
        }
        let mut cache: Vec<[Complex32; 4]> = Vec::new();
        if mask.count_ones() as usize <= rank.min(8) {
            let mut address = 0usize;
            loop {
                let phase = self.phase(&address.into());
                cache.push(std::array::from_fn(|k| coefficient(phase, k as u8, rank)));
                address = address.wrapping_sub(mask) & mask;
                if address == 0 {
                    break;
                }
            }
        }
        let key_mask = if cache.is_empty() { 0 } else { mask };
        let key_delta: Vec<_> = rows.iter().map(|&x| gather(x, key_mask)).collect();
        let mut address = origin;
        let mut key = gather(origin, key_mask);
        let mut phase_q = origin_q;
        let mut coords = 0usize;
        for i in 0..(1usize << rank) {
            if i != 0 {
                let k = i.trailing_zeros() as usize;
                let signed_linear = if coords & (1 << k) == 0 {
                    linear[k]
                } else {
                    4 - linear[k]
                };
                let parity = (coords & cross[k]).count_ones() as u8;
                phase_q = (phase_q + signed_linear + 2 * (parity & 1)) & 3;
                coords ^= 1 << k;
                address ^= rows[k];
                key ^= key_delta[k];
            }
            output[address] = if cache.is_empty() {
                coefficient(self.phase(&address.into()), phase_q, rank)
            } else {
                cache[key][phase_q as usize]
            };
        }
        Ok(output)
    }
}
