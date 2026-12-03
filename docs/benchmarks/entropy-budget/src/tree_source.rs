//! Recover the source codeword from the simulated phase state immediately
//! before the fixed (reversible) terminal H layer. Untimed entropy check.
use num_complex::Complex64;
use quantsim_core::{circuit::Circuit, core::compact::CompactState, BasisIndex};

pub(super) fn check(
    circuit: &Circuit,
    physical_wires: &[usize],
    edges: &[(usize, usize, u8)],
    source: &[u8],
    bits: usize,
) {
    let state = circuit.run_compact_prefix(circuit.steps.len() - 1).unwrap();
    let amplitude = |address: &BasisIndex| {
        match &state {
            CompactState::Grouped(s) => s.amplitude_wide(address),
            CompactState::PairedSite(s) => s.amplitude_wide(address),
            _ => panic!("expected signed non-Clifford phase graph"),
        }
        .unwrap()
    };
    let origin = amplitude(&BasisIndex::ZERO);
    assert!(origin.norm() > 0.0);
    let mut singles = vec![Complex64::ZERO; physical_wires.len()];
    let mut packed = vec![0u8; bits.div_ceil(8)];
    let mut record = |index: usize, phase: Complex64, zero: Complex64| {
        // For signs, the alternatives are +1 and -1. For an edge they are +i and -i.
        let recovered = (phase - zero).norm() > (phase + zero).norm();
        let expected_phase = if recovered { -zero } else { zero };
        assert!((phase - expected_phase).norm() <= 1e-10);
        if index < bits {
            packed[index / 8] |= u8::from(recovered) << (index % 8);
        } else {
            assert!(!recovered, "deterministic input bit {index} changed");
        }
    };
    for (i, &wire) in physical_wires.iter().enumerate() {
        let mut address = BasisIndex::ZERO;
        address.set_bit(wire as u64, true);
        singles[wire] = amplitude(&address) / origin;
        record(i, singles[wire], Complex64::ONE);
    }
    for (i, &(a, b, _)) in edges.iter().enumerate() {
        let mut address = BasisIndex::ZERO;
        address.set_bit(a as u64, true);
        address.set_bit(b as u64, true);
        // Cancel both one-wire phases to isolate the controlled phase.
        let pair = amplitude(&address) / origin / (singles[a] * singles[b]);
        record(physical_wires.len() + i, pair, Complex64::I);
    }
    let mut expected = source[..bits.div_ceil(8)].to_vec();
    if !bits.is_multiple_of(8) {
        *expected.last_mut().unwrap() &= (1 << (bits % 8)) - 1;
    }
    assert_eq!(packed, expected);
    println!(
        "source,{bits},{},{}",
        packed.len(),
        1 + physical_wires.len() + edges.len()
    );
}
