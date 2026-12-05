//! Benchmark-only full-support quadratic phase export. The state must be the
//! compact state of the supplied circuit through exactly `depth` columns.
use num_complex::Complex32;
use quantsim_core::{
    circuit::Circuit,
    core::{compact::CliffordDiagonalState, stabilizer::ExactStabilizerAmplitude},
    types::Gate,
};

#[derive(Clone, Copy, Default)]
struct Block {
    phase: u8,
    suffix_bits: usize,
    coupling: usize,
}

pub fn export(
    circuit: &Circuit,
    depth: usize,
    state: &CliffordDiagonalState,
    max_bytes: usize,
) -> Result<Vec<Complex32>, String> {
    let n = circuit.num_qubits;
    if n >= usize::BITS as usize || state.has_terminal_basis_change() {
        return Err("requires an addressable diagonal state".into());
    }
    let len = 1usize << n;
    if len
        .checked_mul(size_of::<Complex32>())
        .is_none_or(|bytes| bytes > max_bytes)
    {
        return Err("dense output exceeds its byte limit".into());
    }
    let steps = circuit.steps.get(..depth).ok_or("depth past circuit")?;
    // A strictly parameterized diagonal suffix means the production planner
    // cannot move a plain Clifford from this suffix into its prefix.
    let split = steps
        .iter()
        .position(|column| column.iter().any(|op| !op.params.is_empty()))
        .ok_or("requires a parameterized diagonal suffix")?;
    let mut wire_keys = vec![0; n];
    let mut wire_count = 0;
    for op in steps[split..].iter().flatten() {
        if op.matrix.is_some()
            || op.params.len() != 1
            || !matches!(
                op.id,
                Gate::ZPow | Gate::Rz | Gate::CZPow | Gate::CCZPow | Gate::CRz
            )
        {
            return Err("suffix must contain only parameterized diagonal operations".into());
        }
        for &wire in &op.qubits {
            let slot = wire_keys
                .get_mut(wire as usize)
                .ok_or("invalid suffix wire")?;
            if *slot == 0 {
                if wire_count == 12 {
                    return Err("more than 12 distinct diagonal suffix wires".into());
                }
                *slot = 1 << wire_count;
                wire_count += 1;
            }
        }
    }
    let prefix = circuit
        .run_stabilizer_prefix(split)
        .map_err(|e| e.message)?
        .into_amplitude_view();
    let quarter = |address: usize| match prefix.exact_amplitude(address as u128) {
        Some(ExactStabilizerAmplitude::Nonzero {
            phase_quarters,
            support_rank,
        }) if support_rank == n => Ok(phase_quarters),
        _ => Err("requires full affine support"),
    };
    if quarter(0)? != 0 {
        return Err("expected canonical phase at zero".into());
    }

    // For full support each bit translation is a stabilizing Pauli times
    // a phase. Its phase difference is a constant plus twice a linear parity,
    // so the entire phase modulo four is fixed by singles and pairs.
    let mut singles = Vec::with_capacity(n);
    let mut pairs = vec![0usize; n];
    for (j, row) in pairs.iter_mut().enumerate() {
        let bit = 1usize << j;
        let single = quarter(bit)?;
        for (i, &prior) in singles.iter().enumerate() {
            match (8 + quarter(bit | (1usize << i))? - single - prior) & 3 {
                0 => {}
                2 => *row |= 1 << i,
                _ => return Err("invalid quadratic stabilizer phase".into()),
            }
        }
        singles.push(single);
    }

    let describe = |word: usize| {
        let mut result = Block::default();
        let mut bits = word;
        while bits != 0 {
            let j = bits.trailing_zeros() as usize;
            result.phase =
                (result.phase + singles[j] + 2 * ((word & pairs[j]).count_ones() as u8 & 1)) & 3;
            result.coupling ^= pairs[j];
            result.suffix_bits |= wire_keys[j];
            bits &= bits - 1;
        }
        result
    };
    let block_len = 1usize << n.min(8);
    let low: Vec<_> = (0..block_len).map(describe).collect();
    let mut table = vec![None; 4 << wire_count];
    let mut out = Vec::new();
    out.try_reserve_exact(len).map_err(|e| e.to_string())?;
    for base in (0..len).step_by(block_len) {
        let high = describe(base);
        for (offset, low) in low.iter().enumerate() {
            let cross = ((offset & high.coupling).count_ones() as u8 & 1) * 2;
            let phase = (high.phase + low.phase + cross) & 3;
            let key = ((high.suffix_bits | low.suffix_bits) << 2) | usize::from(phase);
            let cell = &mut table[key];
            // The same prefix phase and suffix operand values produce the
            // same ordered sequence of floating-point operations. Use an actual
            // representative to retain the original rounding and signed zeros.
            let value = match *cell {
                Some(value) => value,
                None => {
                    let z = state
                        .amplitude((base + offset) as u128)
                        .ok_or("invalid address")?;
                    let value = Complex32::new(z.re as f32, z.im as f32);
                    *cell = Some(value);
                    value
                }
            };
            out.push(value);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use quantsim_core::{core::compact::CompactState, types::Operation};

    fn case(full_support: bool) -> Circuit {
        let mut c = Circuit::new(16);
        let mut add = |gate, wires: Vec<u32>, params| {
            c.steps.push(vec![Operation::new(gate, wires, params)]);
        };
        for i in 0..8 {
            add(Gate::H, vec![i], vec![]);
            add(Gate::CX, vec![i, i + 8], vec![]);
        }
        for i in 1..8 {
            add(Gate::CX, vec![i - 1, i], vec![]);
        }
        if full_support {
            for i in 8..16 {
                add(Gate::H, vec![i], vec![]);
            }
        }
        add(Gate::Y, vec![13], vec![]);
        add(Gate::SqrtZ, vec![3], vec![]);
        add(Gate::ZPow, vec![14], vec![0.25]);
        add(Gate::Rz, vec![2], vec![-0.83]);
        add(Gate::CZPow, vec![14, 5], vec![0.73]);
        add(Gate::CCZPow, vec![14, 2, 7], vec![-0.25]);
        add(Gate::ZPow, vec![14], vec![0.5]);
        c
    }

    #[test]
    fn scalar_bits_match_across_blocks_with_complex_and_controlled_phases() {
        let c = case(true);
        let depth = c.steps.len();
        let CompactState::CliffordDiagonal(state) = c.run_compact_prefix(depth).unwrap() else {
            panic!("expected a diagonal state");
        };
        let bytes = (1 << 16) * size_of::<Complex32>();
        assert!(export(&c, depth, &state, bytes - 1).is_err());
        for (i, bulk) in export(&c, depth, &state, bytes)
            .unwrap()
            .into_iter()
            .enumerate()
        {
            let z = state.amplitude(i as u128).unwrap();
            assert_eq!(
                (bulk.re.to_bits(), bulk.im.to_bits()),
                ((z.re as f32).to_bits(), (z.im as f32).to_bits()),
                "address {i}"
            );
        }
    }

    #[test]
    fn declines_partial_support() {
        let c = case(false);
        let depth = c.steps.len();
        let CompactState::CliffordDiagonal(state) = c.run_compact_prefix(depth).unwrap() else {
            panic!("expected a diagonal state");
        };
        assert_eq!(
            export(&c, depth, &state, usize::MAX).unwrap_err(),
            "requires full affine support"
        );
    }
}
