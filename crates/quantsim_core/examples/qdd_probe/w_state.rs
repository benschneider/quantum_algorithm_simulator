//! A connected, sparse non-Clifford state beyond dense statevector widths.
use super::diagram::Diagram;
use num_complex::Complex64;
use quantsim_core::BasisIndex;

#[test]
fn w_state_at_96_wires() {
    const WIRES: usize = 96;
    let zero = Complex64::ZERO;
    let one = Complex64::ONE;
    let x = [[zero, one], [one, zero]];
    let mut state = Diagram::zero(WIRES);
    state.apply_one(0, x);
    for i in 0..WIRES - 1 {
        // Leave 1/sqrt(n) of amplitude at i, then move the remainder to i+1.
        let remaining = (WIRES - i) as f64;
        let c = Complex64::from(remaining.sqrt().recip());
        let s = Complex64::from(((remaining - 1.) / remaining).sqrt());
        state.apply_controlled(i, i + 1, [[c, -s], [s, c]]);
        state.apply_controlled(i + 1, i, x);
    }
    let expected = Complex64::from((WIRES as f64).sqrt().recip());
    let one_bit = BasisIndex::from(1u8);
    let mut max_error = 0.0_f64;
    for wire in 0..WIRES {
        let amp = state.amplitude_wide(&(&one_bit << wire)).unwrap();
        max_error = max_error.max((amp - expected).norm());
        let marginal = state.probability_one(wire).unwrap();
        assert!((marginal - 1. / WIRES as f64).abs() < 1e-12);
    }
    assert!(max_error < 1e-12, "amplitude error {max_error}");
    for absent in [BasisIndex::from(0u8), (&one_bit << 92usize) | &one_bit] {
        assert!(state.amplitude_wide(&absent).unwrap().norm() < 1e-12);
    }
    assert!(state.amplitude_wide(&(&one_bit << WIRES)).is_none());
    let samples = state.sample_wide(2048, 53);
    assert_eq!(samples, state.sample_wide(2048, 53));
    assert!(samples
        .iter()
        .all(|q| q.bits() <= WIRES as u64 && q.count_ones() == 1));
    println!(
        "{WIRES}-qubit W state, {} gates, {} reachable nodes, max amplitude error {max_error:e}",
        2 * WIRES - 1,
        state.node_count()
    );
}
