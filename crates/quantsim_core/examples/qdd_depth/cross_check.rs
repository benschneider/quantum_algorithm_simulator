//! Sparse analytic oracle for two-copy registers acted on by phases and permutations.
use crate::diagram::Diagram;
use crate::mps::{self, ColumnMps};
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::grouped::GroupedState,
    types::{Gate, Param},
    BasisIndex,
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde_json::{json, Value};

struct Oracle {
    // At each physical wire, the original pair whose random bit it carries.
    pair: Vec<usize>,
    // The phase is pi/4 times the sum of the selected terms.
    terms: Vec<(usize, usize, i32)>,
}

impl Oracle {
    fn new(c: &Circuit) -> Self {
        let mut pair: Vec<_> = (0..c.num_qubits).map(|q| q / 2).collect();
        let mut terms = Vec::new();
        for op in c.steps.iter().flatten() {
            let a = op.qubits[0] as usize;
            match op.id {
                // Bell preparation sets the magnitude; the two wires have a common bit.
                Gate::H => assert_eq!(a % 2, 0),
                Gate::CX => assert_eq!((a % 2, op.qubits[1] as usize), (0, a + 1)),
                Gate::SWAP => pair.swap(a, op.qubits[1] as usize),
                Gate::CZ => terms.push((pair[a], pair[op.qubits[1] as usize], 4)),
                Gate::CZPow | Gate::ZPow => {
                    let [Param::Scalar(t)] = op.params.as_slice() else {
                        panic!("missing exponent");
                    };
                    let quarters = 4. * t;
                    assert_eq!(quarters.fract(), 0.);
                    let b = *op.qubits.last().unwrap() as usize;
                    terms.push((pair[a], pair[b], quarters as i32));
                }
                _ => panic!("unexpected crossing-register gate: {:?}", op.id),
            }
        }
        Self { pair, terms }
    }

    fn trie_nodes(&self) -> u64 {
        // Before descending a wire, each setting of the distinct pair labels
        // already visited corresponds to one live prefix in the unshared trie.
        let (mut visited, mut nodes) = (0u64, 0u64);
        for &p in self.pair.iter().rev() {
            nodes += 1u64 << visited.count_ones();
            visited |= 1u64 << p;
        }
        nodes
    }

    fn crossing_pairs(&self, cut: usize) -> u32 {
        let labels = |wires: &[usize]| wires.iter().fold(0u64, |mask, p| mask | (1u64 << p));
        (labels(&self.pair[..cut]) & labels(&self.pair[cut..])).count_ones()
    }

    fn address(&self, choice: u64) -> u64 {
        self.pair
            .iter()
            .enumerate()
            .fold(0, |x, (q, p)| x | ((choice >> p & 1) << q))
    }
    fn amplitude(&self, choice: u64) -> Complex64 {
        let phase: i32 = self
            .terms
            .iter()
            .filter(|(a, b, _)| (choice >> a) & (choice >> b) & 1 == 1)
            .map(|t| t.2)
            .sum();
        let norm = 2f64.powf(-(self.pair.len() as f64) / 4.);
        Complex64::from_polar(
            norm,
            std::f64::consts::FRAC_PI_4 * f64::from(phase.rem_euclid(8)),
        )
    }
    fn shots(&self, count: usize, seed: u64) -> Vec<u64> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..count)
            .map(|_| {
                let (mut seen, mut bits) = (0u64, 0u64);
                // Both tensor and diagram samplers draw once per physical wire, descending.
                for &p in self.pair.iter().rev() {
                    let draw = rng.gen::<f64>();
                    let bit = 1u64 << p;
                    if seen & bit == 0 && draw < 0.5 {
                        bits |= bit;
                    }
                    seen |= bit;
                }
                self.address(bits)
            })
            .collect()
    }
}

// The grouped sampler visits factors in private storage order, consuming one
// contiguous stream of draws per factor. Reconstruct each factor's local CDF
// from the equal-weight support, then require a one-to-one match to the streams.
fn check_native_grouped(oracle: &Oracle, g: &GroupedState, count: usize, seed: u64) -> Vec<usize> {
    let native = g.sample(count as u32, seed);
    assert_eq!(native, g.sample(count as u32, seed));
    let mut factors = Vec::new();
    for q in 0..oracle.pair.len() {
        let wires = g.group_wires(q).unwrap();
        if wires.iter().min() == Some(&(q as u32)) {
            factors.push(wires);
        }
    }
    let mut rng = StdRng::seed_from_u64(seed);
    let streams: Vec<Vec<f64>> = factors
        .iter()
        .map(|_| (0..count).map(|_| rng.gen()).collect())
        .collect();
    let mut assigned = Vec::new();
    for wires in factors {
        // Descending local bit order is CDF order. The first copy of each
        // pair introduces a free lexicographic digit; the other is forced.
        let mut seen = 0u64;
        let mut representatives = Vec::new();
        for &wire in wires.iter().rev() {
            let mask = 1u64 << oracle.pair[wire as usize];
            if seen & mask == 0 {
                seen |= mask;
                representatives.push(wire);
            }
        }
        assert_eq!(2 * representatives.len(), wires.len());
        let mut ranks = Vec::with_capacity(count);
        for &shot in &native {
            let mut choices = 0u64;
            let mut rank = 0u64;
            for &q in &representatives {
                let bit = ((shot >> q) & 1) as u64;
                choices |= bit << oracle.pair[q as usize];
                rank = (rank << 1) | bit;
            }
            for &q in wires {
                assert_eq!(
                    (choices >> oracle.pair[q as usize]) & 1,
                    ((shot >> q) & 1) as u64
                );
            }
            ranks.push(rank);
        }
        let local_support = (1u64 << representatives.len()) as f64;
        let matches: Vec<_> = streams
            .iter()
            .enumerate()
            .filter(|(_, stream)| {
                stream
                    .iter()
                    .zip(&ranks)
                    .all(|(&draw, &rank)| (draw * local_support) as u64 == rank)
            })
            .map(|(index, _)| index)
            .collect();
        assert_eq!(
            matches.len(),
            1,
            "expected a unique analytic grouped RNG stream"
        );
        assert!(!assigned.contains(&matches[0]));
        assigned.push(matches[0]);
    }
    assigned
}

pub fn run(c: &Circuit, q: &Diagram, m: &ColumnMps, g: &GroupedState) -> Value {
    let n = c.num_qubits;
    assert!((4..=64).contains(&n) && n % 2 == 0);
    let oracle = Oracle::new(c);
    let support = 1usize << (n / 2);
    let bond = m.bonds().into_iter().max().unwrap_or(1);
    let probes = if bond <= 128 {
        support.min(2048)
    } else {
        support.min(128)
    };
    let count = if bond <= 128 { 64 } else { 16 };
    let seed = 53;
    let mut max_errors = [0.0f64; 3];
    // One address from every equally sized stratum across the logical range,
    // including the endpoints. A full sweep uses one-item strata.
    let stride = (support / probes) as u64;
    let mut probe_rng = StdRng::seed_from_u64(713);
    for i in 0..probes {
        let offset = if i == 0 {
            0
        } else if i + 1 == probes {
            stride - 1
        } else {
            probe_rng.gen::<u64>() & (stride - 1)
        };
        let choice = (i as u64) * stride + offset;
        let address = oracle.address(choice);
        for (bits, expected) in [
            (address, oracle.amplitude(choice)),
            (address ^ (1u64 << (i % n)), Complex64::ZERO),
        ] {
            let values = [
                q.amplitude_wide(&BasisIndex::from(bits)).unwrap(),
                mps::amplitude(m, n, bits),
                g.amplitude(bits.into()).unwrap(),
            ];
            for (value, max) in values.iter().zip(&mut max_errors) {
                let err = (*value - expected).norm();
                assert!(
                    err.is_finite() && err < 2e-8,
                    "wire address={bits:x} expected={expected} actual={value} error={err}"
                );
                *max = max.max(err);
            }
        }
    }
    let expected = oracle.shots(count, seed);
    assert_eq!(
        q.sample_wide(count, seed),
        expected
            .iter()
            .map(|&x| BasisIndex::from(x))
            .collect::<Vec<_>>()
    );
    assert_eq!(mps::shots(m, n, count, seed), expected);

    let native_streams = check_native_grouped(&oracle, g, count, seed);
    let central = oracle.crossing_pairs(n / 2);
    let mut max_split = 0u32;
    for (site, bond) in m.bonds().into_iter().enumerate() {
        let split = oracle.crossing_pairs(2 * (site + 1));
        // Each crossing label fixes orthogonal left and right support blocks.
        assert!(bond >= 1usize << split);
        max_split = max_split.max(split);
    }
    json!({"grouped_native_stream_slots_by_min_wire":native_streams, "max_site_cut_crossing_pairs":max_split, "unshared_trie_nodes":oracle.trie_nodes(), "central_cut_crossing_pairs":central, "supported_probes":probes, "unsupported_probes":probes, "support_size":support, "seed":seed, "conditional_shots":count, "native_grouped_shots":count, "max_abs_qdd_error":max_errors[0], "max_abs_mps_error":max_errors[1], "max_abs_grouped_error":max_errors[2]})
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crossing::circuit;

    #[test]
    fn both_layouts_preserve_each_logical_amplitude() {
        const N: usize = 12;
        for rounds in 0..N / 2 {
            let routed = Oracle::new(&circuit(N, rounds, false));
            let paired = Oracle::new(&circuit(N, rounds, true));
            for bits in 0..1u64 << (N / 2) {
                let physical = routed.address(bits);
                let unpermuted = routed.pair.iter().enumerate().fold(0, |result, (q, p)| {
                    result | (((physical >> q) & 1) * 3 << (2 * p))
                });
                assert_eq!(unpermuted, paired.address(bits));
                assert_eq!(routed.amplitude(bits), paired.amplitude(bits));
            }
            if rounds == N / 2 - 1 {
                assert_eq!(routed.crossing_pairs(N / 2), (N / 2) as u32);
                assert_eq!(paired.crossing_pairs(N / 2), 0);
                assert_eq!(
                    routed.trie_nodes(),
                    ((N / 2 + 1) * (1 << (N / 2)) - 1) as u64
                );
                assert_eq!(paired.trie_nodes(), 3 * ((1 << (N / 2)) - 1));
            }
        }
    }
}
