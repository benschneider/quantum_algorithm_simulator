//! Cross-backend checks for circuits that return to the repetition-encoded subspace.
use crate::diagram::Diagram;
use crate::mps::{self, ColumnMps};
use quantsim_core::{circuit::Circuit, core::grouped::GroupedState, BasisIndex};
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde_json::{json, Value};

const SEED: u64 = 53;
const SHOTS: usize = 64;

fn encode_pair_bits(bits: u64, pairs: &[usize]) -> u64 {
    pairs.iter().enumerate().fold(0, |value, (i, pair)| {
        value | (3 * ((bits >> i) & 1) << (2 * pair))
    })
}

fn encoded(value: u64) -> bool {
    (value ^ (value >> 1)) & 0x5555_5555_5555_5555 == 0
}

// Join logical pairs that share any grouped factor; the resulting blocks are independent.
fn pair_blocks(grouped: &GroupedState, n: usize) -> Vec<Vec<usize>> {
    let mut blocks: Vec<Vec<usize>> = (0..n / 2).map(|i| vec![i]).collect();
    for wire in 0..n {
        let wires = grouped.group_wires(wire).unwrap();
        let mut merged = Vec::new();
        blocks.retain(|block| {
            if wires.iter().any(|&q| block.contains(&(q as usize / 2))) {
                merged.extend_from_slice(block);
                false
            } else {
                true
            }
        });
        merged.sort_unstable();
        blocks.push(merged);
    }
    blocks
}

// Use grouped amplitudes with all other independent blocks fixed at a supported
// anchor. Each local distribution has a constant factor that cancels in the ratio.
fn grouped_conditional_shots(grouped: &GroupedState, n: usize, anchor: u64) -> Vec<u64> {
    let blocks = pair_blocks(grouped, n);
    let mut owner = vec![0; n / 2];
    let mut trees = Vec::new();
    for (id, pairs) in blocks.iter().enumerate() {
        assert!(pairs.len() <= 16, "verification block too wide");
        for &pair in pairs {
            owner[pair] = id;
        }
        let leaves = 1 << pairs.len();
        let fixed = anchor & !encode_pair_bits(u64::MAX, pairs);
        let mut mass = vec![0.0; 2 * leaves];
        for (i, p) in mass[leaves..].iter_mut().enumerate() {
            let address = fixed | encode_pair_bits(i as u64, pairs);
            *p = grouped.amplitude(address.into()).unwrap().norm_sqr();
        }
        for i in (1..leaves).rev() {
            mass[i] = mass[2 * i] + mass[2 * i + 1];
        }
        assert!(mass[1].is_finite() && mass[1] > 0.);
        trees.push(mass);
    }
    let mut rng = StdRng::seed_from_u64(SEED);
    (0..SHOTS)
        .map(|_| {
            let mut prefix = vec![1; trees.len()];
            let mut address = 0;
            for pair in (0..n / 2).rev() {
                let id = owner[pair];
                let tree = &trees[id];
                let i = prefix[id];
                let bit = rng.gen::<f64>() < tree[2 * i + 1] / tree[i];
                // QDD and MPS also consume a draw on the deterministic low partner.
                let _ = rng.gen::<f64>();
                prefix[id] = 2 * i + usize::from(bit);
                address |= (3 * u64::from(bit)) << (2 * pair);
            }
            address
        })
        .collect()
}

pub fn verify(circuit: &Circuit, q: &Diagram, m: &ColumnMps, g: &GroupedState) -> Value {
    let n = circuit.num_qubits;
    assert!(n > 0 && n <= 64 && n % 2 == 0);
    let native = g.sample(SHOTS as u32, SEED);
    assert_eq!(native, g.sample(SHOTS as u32, SEED));
    let native: Vec<u64> = native
        .into_iter()
        .map(|s| u64::try_from(s).unwrap())
        .collect();
    assert!(native
        .iter()
        .all(|&s| encoded(s) && g.amplitude(s.into()).unwrap().norm_sqr() > 0.));
    let expected = grouped_conditional_shots(g, n, native[0]);
    let dd_shots: Vec<u64> = q
        .sample_wide(SHOTS, SEED)
        .into_iter()
        .map(|s| u64::try_from(s).unwrap())
        .collect();
    assert_eq!(dd_shots, expected, "QDD vs grouped conditional shots");
    assert_eq!(
        mps::shots(m, n, SHOTS, SEED),
        expected,
        "MPS vs grouped conditional shots"
    );
    let mut probes: Vec<u64> = if n <= 12 {
        (0..1 << n).collect()
    } else {
        let pairs: Vec<_> = (0..n / 2).collect();
        let mut rng = StdRng::seed_from_u64(713);
        let mut probes = vec![0, u64::MAX >> (64 - n)];
        for _ in 0..256 {
            probes.push(rng.gen::<u64>() >> (64 - n));
            probes.push(encode_pair_bits(rng.gen(), &pairs));
        }
        probes
    };
    for &shot in expected.iter().chain(&native) {
        probes.extend([shot, shot ^ 1]);
    }
    probes.sort_unstable();
    probes.dedup();
    let mut max_qg = 0.0_f64;
    let mut max_mg = 0.0_f64;
    let mut max_qm = 0.0_f64;
    let mut norm = 0.;
    let mut q_error = 0.;
    let mut m_error = 0.;
    for &bits in &probes {
        let qa = q.amplitude_wide(&BasisIndex::from(bits)).unwrap();
        let ma = mps::amplitude(m, n, bits);
        let ga = g.amplitude(bits.into()).unwrap();
        assert!([qa, ma, ga]
            .iter()
            .all(|x| x.re.is_finite() && x.im.is_finite()));
        if !encoded(bits) {
            assert!([qa, ma, ga].iter().all(|x| x.norm() < 1e-7));
        }
        max_qg = max_qg.max((qa - ga).norm());
        max_mg = max_mg.max((ma - ga).norm());
        max_qm = max_qm.max((qa - ma).norm());
        norm += ga.norm_sqr();
        q_error += (qa - ga).norm_sqr();
        m_error += (ma - ga).norm_sqr();
    }
    assert!(norm > 0.);
    if n <= 12 {
        assert!((norm - 1.).abs() < 1e-6);
    }
    let q_relative = (q_error / norm).sqrt();
    let m_relative = (m_error / norm).sqrt();
    assert!(
        q_relative < 1e-5 && m_relative < 1e-5,
        "relative L2 errors on probes: QDD {q_relative:e}, MPS {m_relative:e}"
    );
    json!({
        "probes": probes.len(), "exhaustive": n <= 12, "seed": SEED,
        "aligned_shots": SHOTS, "grouped_native_reproducible_shots": SHOTS,
        "max_abs_qdd_grouped": max_qg, "max_abs_mps_grouped": max_mg, "max_abs_qdd_mps": max_qm,
        "probe_relative_l2_qdd_grouped": q_relative, "probe_relative_l2_mps_grouped": m_relative,
    })
}
