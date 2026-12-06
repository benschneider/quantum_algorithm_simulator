//! Joint parity factorization with overlapping supports and higher-order constraints.
use quantsim_core::core::pauli_response::{
    Gate as G, JointParityPlan as Plan, ParityPartition as Part, Pauli as P,
};

fn rot(w: &[usize], axis: P, slot: usize) -> G {
    G::Rotate {
        string: w.iter().map(|&i| (i, axis)).collect(),
        slot,
        scale: 1.,
    }
}

#[test]
fn overlapping_flip_masks_can_be_independent_in_an_encoded_basis() {
    let g = [rot(&[0, 65], P::X, 0), rot(&[65], P::X, 1)];
    let rows = [vec![0], vec![0, 65]];
    let p = Plan::new(66, 2, &g, &rows, 0., 2).unwrap();
    assert_eq!(p.partition().groups(), [vec![0], vec![1]]);
    let angles = [1.23, -0.52];
    for (a, t) in angles.iter().zip(p.probabilities(&angles).unwrap()) {
        assert!((t[1] - (a / 2.).sin().powi(2)).abs() < 1e-14);
    }
    // Both logical readings depend on physical wire 0.
    let p = Plan::new(66, 2, &g, &rows, 0.1, 3).unwrap();
    assert_eq!(p.partition().groups(), [vec![0, 1]]);
    let t = p.probabilities(&[0., 0.]).unwrap();
    for (a, b) in t[0].iter().zip([0.81, 0.01, 0.09, 0.09]) {
        assert!((a - b).abs() < 1e-14);
    }
    let p = Plan::new(66, 2, &g, &rows, 1., 2).unwrap();
    assert_eq!(
        p.probabilities(&[0., 0.]).unwrap(),
        [vec![0., 1.], vec![1., 0.]]
    );
}

#[test]
fn pairwise_independence_does_not_split_a_three_way_dependency() {
    let g = [G::H(0), G::H(1), G::Cx(0, 2), G::Cx(1, 2)];
    let rows = [vec![0], vec![1], vec![2]];
    let p = Plan::new(3, 0, &g, &rows, 0., 7).unwrap();
    assert_eq!(p.partition().groups(), [vec![0, 1, 2]]);
    assert_eq!(
        p.probabilities(&[]).unwrap()[0],
        [0.25, 0., 0., 0.25, 0., 0.25, 0.25, 0.]
    );
    assert!(Plan::new(3, 0, &g, &rows, 0., 6).is_err());
}

#[test]
fn anticommuting_rotation_joins_independent_flip_directions() {
    let g = [
        rot(&[0], P::X, 0),
        G::Rotate {
            string: vec![(1, P::X), (0, P::Z)],
            slot: 1,
            scale: 1.,
        },
        rot(&[0], P::X, 0),
    ];
    let p = Plan::new(2, 2, &g, &[vec![0], vec![1]], 0., 3).unwrap();
    assert_eq!(p.partition().groups(), [vec![0, 1]]);
    let t = p.probabilities(&[0.73, -1.2]).unwrap();
    assert!((t[0][0] * t[0][3] - t[0][1] * t[0][2]).abs() > 1e-3);
}

#[test]
fn inactive_rotations_and_tied_angles_do_not_force_a_merge() {
    let mut g = vec![rot(&[0], P::X, 0), rot(&[1], P::X, 0)];
    g.extend(vec![rot(&[0, 1], P::Z, 0); 600]);
    let p = Plan::new(2, 1, &g, &[vec![0], vec![1], vec![]], 0., 3).unwrap();
    assert_eq!(p.partition().groups().len(), 3);
    let v = p.probabilities(&[1.]).unwrap();
    assert_eq!(v[0], v[1]);
    assert_eq!(v[2], [1., 0.]);
    assert!(p.probabilities(&[]).is_err());
    assert!(p.probabilities(&[f64::NAN]).is_err());
}

#[test]
fn multiword_dependencies_and_limits_are_checked() {
    let g: Vec<_> = (0..130).map(G::H).collect();
    let mut rows: Vec<_> = (0..130).map(|i| vec![i]).collect();
    let p = Part::new(130, 0, &g, &rows, false).unwrap();
    assert_eq!(p.moments(), Some(130));
    rows.push((0..130).collect());
    let p = Part::new(130, 0, &g, &rows, false).unwrap();
    assert_eq!(p.groups().len(), 1);
    assert_eq!(p.moments(), None);
    assert!(Plan::new(130, 0, &g, &rows, 0., usize::MAX).is_err());
    assert!(Part::new(1, 0, &[], &vec![vec![0]; 512], false).is_err());
    assert!(Part::new(2, 0, &[], &[vec![1, 1]], false).is_err());
    assert!(Part::new(2, 0, &[], &[vec![2]], false).is_err());
    assert!(Part::new(0, 0, &[G::H(0)], &[], false).is_err());
    assert!(Plan::new(0, 0, &[], &[], f64::NAN, 0).is_err());
    assert!(Plan::new(0, 0, &[], &[], 0., 0)
        .unwrap()
        .probabilities(&[])
        .unwrap()
        .is_empty());
}

#[test]
fn shared_readout_flips_keep_identical_rows_identical() {
    use quantsim_core::core::pauli_response::ParitySamplingPlan as S;
    let s = S::new(
        5,
        0,
        &[],
        &[vec![0, 1, 2], vec![1, 2, 0], vec![3, 4], vec![]],
        4,
    )
    .unwrap();
    assert_eq!(s.flip_patterns(), [(vec![3], 3), (vec![4], 2)]);
    for budget in [0, 34, 101, 1 << 20] {
        for rate in [0., 0.13, 0.5, 0.87, 1.] {
            let mut sampler = s.sampler(&[], rate, 7).unwrap().with_lookup(budget);
            assert!(sampler.lookup_bytes() <= budget);
            let mut counts = [0; 2];
            for _ in 0..8192 {
                let mut shot = [u64::MAX];
                sampler.draw(&mut shot).unwrap();
                let v = shot[0];
                assert!(v < 8 && (v & 1) == ((v >> 1) & 1));
                counts[0] += v & 1;
                counts[1] += (v >> 2) & 1;
            }
            for (n, m) in counts.into_iter().zip([3, 2]) {
                let expected = (1. - (1. - 2. * rate).powi(m)) * 0.5;
                let err = (n as f64 / 8192. - expected).abs();
                if rate == 0. || rate == 1. {
                    assert_eq!(err, 0.);
                } else {
                    assert!(err < 0.04);
                }
            }
        }
    }
}

#[test]
fn sampler_crosses_word_boundaries_and_keeps_budget() {
    use quantsim_core::core::pauli_response::ParitySamplingPlan as S;
    let rows: Vec<_> = (0..130).map(|i| vec![i, 130]).collect();
    let plan = S::new(131, 0, &[], &rows, 130).unwrap();
    assert!(Plan::new(131, 0, &[], &rows, 0.01, 130).is_err());
    assert!(plan
        .flip_patterns()
        .contains(&(vec![u64::MAX, u64::MAX, 3], 1)));
    for b in [0, 1, 1024, 1 << 20] {
        let make = || plan.sampler(&[], 0.5, 91).unwrap().with_lookup(b);
        let (mut a, mut c) = (make(), make());
        assert_eq!(a.words(), 3);
        assert!(a.lookup_bytes() <= b);
        let mut bad = [13; 2];
        assert!(a.draw(&mut bad).is_err());
        assert_eq!(bad, [13; 2]);
        let mut sums = [0; 130];
        for _ in 0..512 {
            let (mut x, mut y) = ([0; 3], [u64::MAX; 3]);
            a.draw(&mut x).unwrap();
            c.draw(&mut y).unwrap();
            assert_eq!(x, y);
            assert!(x[2] < 4);
            for i in 0..130 {
                sums[i] += (x[i / 64] >> (i % 64)) & 1;
            }
        }
        assert!(sums.iter().all(|n| (176..336).contains(n)));
    }
}

#[test]
fn sampler_validates_and_handles_large_or_empty_factors() {
    use quantsim_core::core::pauli_response::ParitySamplingPlan as S;
    let empty = S::new(0, 0, &[], &[], 0).unwrap();
    assert!(empty.sampler(&[1.], 0., 0).is_err());
    for rate in [-0.1, 1.1, f64::NAN] {
        assert!(empty.sampler(&[], rate, 0).is_err());
    }
    empty
        .sampler(&[], 1., 0)
        .unwrap()
        .with_lookup(1024)
        .draw(&mut [])
        .unwrap();
    let s = S::new(1, 0, &[G::H(0)], &vec![vec![0]; 9], 511).unwrap();
    let mut sampler = s.sampler(&[], 0.1, 71).unwrap().with_lookup(1024);
    for _ in 0..100 {
        let mut v = [0];
        sampler.draw(&mut v).unwrap();
        assert!(v[0] == 0 || v[0] == 511);
    }
}

#[test]
fn sampler_seed_fixtures_match_on_native_and_wasm() {
    use quantsim_core::core::pauli_response::ParitySamplingPlan as S;
    let p = S::new(2, 0, &[G::H(0)], &[vec![0], vec![0, 1]], 3).unwrap();
    for (budget, expected) in [(0, 15888531116592492490u64), (1 << 20, 1428473129303001425)] {
        let mut sampler = p.sampler(&[], 0.25, 36301).unwrap().with_lookup(budget);
        let mut digest = 0u64;
        for _ in 0..256 {
            let mut shot = [0];
            sampler.draw(&mut shot).unwrap();
            digest = digest.rotate_left(5) ^ shot[0];
        }
        assert_eq!(digest, expected);
    }
}

#[test]
fn shared_moment_phases_and_tapes_match_separate_scans_bitwise() {
    use quantsim_core::core::pauli_response::ResponsePlan;
    let rows = [vec![0, 65], vec![1, 65], vec![0, 1], vec![1, 2, 130]];
    for n in [3, 29] {
        let mut g = vec![
            G::H(0),
            G::Cx(0, 65),
            G::S(0),
            G::Swap(1, 130),
            G::Y(65),
            G::H(2),
        ];
        for j in 0..n {
            g.push(G::Rotate {
                string: match j % 5 {
                    0 => vec![(65, P::Y), (0, P::X)],
                    1 => vec![(1, P::Z), (130, P::Y)],
                    2 => vec![(0, P::Y)],
                    3 => vec![(65, P::Z), (1, P::Y)],
                    _ => vec![(2, P::X), (130, P::Y)],
                },
                slot: j % 3,
                scale: if j % 2 == 0 { 0.75 } else { -1.25 },
            });
            g.push(match j % 4 {
                0 => G::Sdg(1),
                1 => G::Cz(65, 2),
                2 => G::H(130),
                _ => G::Cx(130, 0),
            });
        }
        g.extend([G::Sdg(65), G::H(65), G::H(0), G::S(1), G::H(1)]);
        let rate = 0.19;
        let p = Plan::new(131, 3, &g, &rows, rate, 15).unwrap();
        assert_eq!(p.partition().groups(), [vec![0, 1, 2, 3]]);
        let params = [0.2, -0.77, 1.31];
        let mut want = vec![1.];
        for k in 1..16 {
            let w: Vec<_> = (0..131)
                .filter(|i| {
                    rows.iter()
                        .enumerate()
                        .filter(|(j, row)| k >> j & 1 != 0 && row.contains(i))
                        .count()
                        % 2
                        == 1
                })
                .map(|i| (i, P::Z))
                .collect();
            let m = ResponsePlan::new(131, 3, &g, &w)
                .unwrap()
                .expectation(&params)
                .unwrap();
            want.push(m * (1. - 2. * rate).powi(w.len() as i32));
        }
        for step in [1, 2, 4, 8] {
            for i in 0..16 {
                if i & step != 0 {
                    continue;
                }
                let (a, b) = (want[i], want[i + step]);
                want[i] = (a + b) * 0.5;
                want[i + step] = (a - b) * 0.5;
            }
        }
        for (got, want) in p.probabilities(&params).unwrap()[0].iter().zip(want) {
            assert_eq!(got.to_bits(), want.to_bits());
        }
    }
}
