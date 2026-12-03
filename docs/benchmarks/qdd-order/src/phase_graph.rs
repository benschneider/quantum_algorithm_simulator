//! Fresh-process measurements of the public compact executor on the saved QDD layouts.
use super::*;

pub(super) fn run(c: &Fixture, seed: u64, verify: bool) {
    let circuit = c.circuit();
    let depth = circuit.steps.len();
    let start = Instant::now();
    let plan = circuit.plan_compact_prefix(depth).unwrap();
    let plan_ns = start.elapsed().as_nanos();
    let state = plan.execute().unwrap();
    let total_ns = start.elapsed().as_nanos();
    let route = match &state {
        CompactState::Grouped(_) => "grouped",
        CompactState::PairedSite(_) => "mps",
        _ => panic!("unexpected route for signed connected graph"),
    };
    if !verify {
        println!("{route},{plan_ns},{total_ns}");
        return;
    }
    let scaled = 2f64.powf(c.n as f64 / 2.);
    let all = (1u128 << c.n) - 1;
    let mut rng = StdRng::seed_from_u64(seed + 1000);
    let addresses: Vec<u128> = if c.n <= 12 {
        (0..=all).collect()
    } else {
        (0..256)
            .map(|_| rng.gen::<u128>() & all)
            .chain((0..c.n).map(|q| 1u128 << q))
            .chain([0, all])
            .collect()
    };
    let mut err = 0f64;
    for &id in &addresses {
        let actual = match &state {
            CompactState::Grouped(s) => s.amplitude(id),
            CompactState::PairedSite(s) => s.amplitude_wide(&id.into()),
            _ => unreachable!(),
        }
        .unwrap();
        let e = (actual * scaled - c.scaled_amplitude(id)).norm();
        assert!(e < 1e-10, "amplitude {id:x}: {e}");
        err = err.max(e);
    }
    let grouped_ref =
        (c.n <= 18 && route == "grouped").then(|| circuit.run_grouped_prefix(depth).unwrap());
    let mut digest = 0xcbf29ce484222325u64;
    let mut exact = 0;
    for shot_seed in [42, 53, 314159] {
        let sample = || match &state {
            CompactState::Grouped(s) => s.sample(256, shot_seed),
            CompactState::PairedSite(s) => s
                .sample_wide(256, shot_seed)
                .into_iter()
                .map(|v| u128::try_from(v).unwrap())
                .collect(),
            _ => unreachable!(),
        };
        let shots = sample();
        assert_eq!(shots, sample());
        if let Some(s) = &grouped_ref {
            assert_eq!(s.sample(256, shot_seed), shots);
            exact += shots.len();
        } else if let CompactState::Grouped(s) = &state {
            assert_eq!(c.n, 100);
            let wires = s.group_wires(0).unwrap();
            assert_eq!(wires.len(), c.n);
            let mut rng = StdRng::seed_from_u64(shot_seed);
            for &shot in &shots {
                let mut expected = 0u128;
                if c.final_h {
                    for &q in wires {
                        if q as usize != c.hub && rng.gen::<bool>() {
                            expected |= 1u128 << q;
                        }
                    }
                    let target = 1u128 << c.hub;
                    // Use the independent two-amplitude oracle for the H output.
                    let p_one = c.scaled_amplitude(expected | target).norm_sqr() * 0.5;
                    let one = if p_one < 1e-12 {
                        false
                    } else if p_one > 1. - 1e-12 {
                        true
                    } else {
                        assert!((p_one - 0.5).abs() < 1e-12);
                        rng.gen::<bool>()
                    };
                    if one {
                        expected |= target;
                    }
                } else {
                    for block in wires.chunks(64) {
                        let bits = rng.gen::<u64>() >> (64 - block.len());
                        for (i, &q) in block.iter().enumerate() {
                            expected |= u128::from((bits >> i) & 1) << q;
                        }
                    }
                }
                assert_eq!(shot, expected);
            }
            exact += shots.len();
        }
        for shot in shots {
            assert!(c.scaled_amplitude(shot).norm_sqr() > 0.);
            for byte in shot.to_le_bytes() {
                digest = (digest ^ u64::from(byte)).wrapping_mul(0x100000001b3);
            }
        }
    }
    println!("{route},{},{err:e},{exact},{digest:016x}", addresses.len());
}
