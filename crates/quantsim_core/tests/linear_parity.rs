//! Independent latent contributions with overlapping physical outputs.
use quantsim_core::core::pauli_response::{
    Gate as G, JointParityPlan as J, LinearParityPlan as L, Pauli as P,
};

fn r(slot: usize, string: &[(usize, P)]) -> G {
    G::Rotate {
        slot,
        string: string.to_vec(),
        scale: 1.,
    }
}

#[test]
fn connected_rotations_separate_without_decoding() {
    let g = [r(0, &[(0, P::X), (1, P::X)]), r(1, &[(1, P::X)]), G::X(0)];
    let rows = [vec![0], vec![1]];
    assert!(J::new(2, 2, &g, &rows, 0., 2).is_err());
    let l = L::design(2, 2, &g, &rows, 2).unwrap().unwrap();
    assert_eq!(l.offset(), [1]);
    assert_eq!(l.basis(), [vec![vec![2]], vec![vec![3]]]);
    let t = l.probabilities(&[0.6, 0.8]).unwrap();
    assert!((t[0][1] - 0.4f64.sin().powi(2)).abs() < 1e-15);
    assert!((t[1][1] - 0.3f64.sin().powi(2)).abs() < 1e-15);
}

#[test]
fn commuting_components_can_have_a_cross_phase() {
    let g = [r(0, &[(0, P::X), (1, P::Z)]), r(1, &[(1, P::X), (0, P::Z)])];
    let l = L::design(2, 2, &g, &[vec![0, 1]], 2).unwrap().unwrap();
    assert_eq!(l.basis(), [vec![vec![1]], vec![vec![1]]]);
    // A shared reading is the XOR of two independent bits. The two
    // latent directions map to the same output, with no inverse.
    let t = l.probabilities(&[0.6, 0.8]).unwrap();
    let mean = (t[0][0] - t[0][1]) * (t[1][0] - t[1][1]);
    assert!((mean - 0.6f64.cos() * 0.8f64.cos()).abs() < 1e-15);
    let mut g = g.to_vec();
    g.push(r(0, &[(0, P::X), (1, P::X)]));
    let l = L::design(2, 2, &g, &[vec![0], vec![1]], 3)
        .unwrap()
        .unwrap();
    assert_eq!(l.basis().len(), 1);
    assert_eq!(l.basis()[0].len(), 2);
}

#[test]
fn linear_plan_preserves_wide_shared_noisy_rows() {
    let rows = vec![vec![0, 1]; 130];
    let g = [r(0, &[(0, P::Y)]), r(1, &[(1, P::Y)]), G::X(0)];
    let l = L::design(2, 2, &g, &rows, 2).unwrap().unwrap();
    let full = [u64::MAX, u64::MAX, 3];
    assert_eq!(l.offset(), full);
    for b in l.basis() {
        assert_eq!(b, [full.to_vec()].as_slice());
    }
    for budget in [0, 70, 1 << 20] {
        let make = || {
            l.sampler(&[0.23, 0.64], 0.15, 933)
                .unwrap()
                .with_lookup(budget)
        };
        let mut a = make();
        let mut b = make();
        let mut n = 0;
        for _ in 0..8192 {
            let mut x = [0; 3];
            let mut y = [0; 3];
            a.draw(&mut x).unwrap();
            b.draw(&mut y).unwrap();
            assert_eq!(x, y);
            assert!(x == full || x == [0; 3]);
            n += usize::from(x == full);
        }
        let want = (1. + 0.7f64.powi(2) * 0.23f64.cos() * 0.64f64.cos()) / 2.;
        assert!((n as f64 / 8192. - want).abs() < 0.03);
    }
}

#[test]
fn deterministic_reference_includes_bell_parity_but_declines_a_random_bit() {
    let g = [G::H(0), G::Cx(0, 1), G::X(0)];
    assert!(L::design(2, 0, &g, &[vec![1]], 3).unwrap().is_none());
    let plan = L::design(2, 0, &g, &[vec![0, 1], vec![]], 0)
        .unwrap()
        .unwrap();
    assert!(plan.basis().is_empty());
    assert_eq!(plan.offset(), [1]);
    assert!(plan.probabilities(&[]).unwrap().is_empty());
    let mut s = plan.sampler(&[], 0., 3).unwrap();
    let mut x = [0];
    s.draw(&mut x).unwrap();
    assert_eq!(x, [1]);
    assert!(plan.sampler(&[], f64::NAN, 0).is_err());
    assert!(plan.probabilities(&[1.]).is_err());
    assert!(L::design(0, 0, &[], &[vec![0]], 0).is_err());
    assert!(L::design(1, 1, &[r(0, &[(0, P::X)])], &[vec![0]], 0).is_err());
    let empty = L::design(0, 0, &[], &[], 0).unwrap().unwrap();
    assert!(empty.offset().is_empty());
}

#[test]
fn recovery_matches_exhaustive_shared_physical_errors() {
    let gates = [r(0, &[(0, P::X), (1, P::X), (2, P::X)]), G::X(1)];
    // Nonzero offset, correlated parity rows and repeated flip patterns.
    let rows = [vec![0, 3, 4], vec![1], vec![2], vec![0, 1, 3, 4]];
    let l = L::design(5, 1, &gates, &rows, 1).unwrap().unwrap();
    for rate in [0f64, 0.01, 0.2, 0.5, 0.7, 1.] {
        for m in 0u64..16 {
            let rec = l.recovery(&[m], rate, 8).unwrap();
            assert_eq!(rec.checks().len(), 3);
            for ideal in [10u64, 13] {
                let mut best = [0.; 8];
                let mut actual = 0.;
                for e in 0u32..32 {
                    let k = e.count_ones() as i32;
                    let p = rate.powi(k) * (1. - rate).powi(5 - k);
                    let mut err = 0u64;
                    for (i, row) in rows.iter().enumerate() {
                        for w in row {
                            err ^= (((e >> w) & 1) as u64) << i
                        }
                    }
                    let s = rec.checks().iter().enumerate().fold(0usize, |x, (i, c)| {
                        x | ((((c[0] & err).count_ones() % 2) as usize) << i)
                    });
                    best[s] += if (m & err).count_ones() % 2 == 0 {
                        p
                    } else {
                        -p
                    };
                    actual += if rec.corrected(&[ideal ^ err]).unwrap()
                        == ((ideal & m).count_ones() % 2 != 0)
                    {
                        p
                    } else {
                        -p
                    };
                }
                let expect = best.iter().map(|v| v.abs()).sum::<f64>();
                assert!((actual - expect).abs() < 1e-13);
                assert!((rec.attenuation() - expect).abs() < 1e-13);
            }
        }
    }
    assert!(l.recovery(&[1], 0.1, 7).is_err());
    assert!(l.recovery(&[], 0.1, 8).is_err());
    assert!(l.recovery(&[16], 0.1, 8).is_err());
    assert!(l.recovery(&[0], f64::NAN, 8).is_err());
}

#[test]
fn recovery_wide_majority_and_full_rank() {
    let mut g: Vec<_> = (1..64).map(|i| r(0, &[(i, P::Y)])).collect();
    g.push(r(0, &[(0, P::Y), (64, P::X), (65, P::X)]));
    let rows: Vec<_> = (0..66).map(|j| vec![j]).collect();
    let l = L::design(66, 1, &g, &rows, 64).unwrap().unwrap();
    let rec = l.recovery(&[1, 0], 0.1, 4).unwrap();
    assert!((rec.attenuation() - 0.944).abs() < 1e-14);
    for v in 0u64..8 {
        assert_eq!(
            rec.corrected(&[v & 1, v >> 1]).unwrap(),
            v.count_ones() >= 2
        );
    }
    assert!(rec.corrected(&[0, 4]).is_err());
    let f = L::design(66, 1, &g, &rows[..64], 64).unwrap().unwrap();
    let rec = f.recovery(&[u64::MAX], 0.01, 1).unwrap();
    assert!(rec.checks().is_empty());
    assert!((rec.attenuation() - 0.98f64.powi(64)).abs() < 1e-14);
    assert!(rec.corrected(&[1]).unwrap());
}

#[test]
fn shared_checks_preserve_a_change_hidden_by_majority() {
    let rows = [vec![0], vec![1], vec![2]];
    let pulse = r(0, &[(0, P::X), (1, P::X), (2, P::X)]);
    let base = L::design(3, 1, std::slice::from_ref(&pulse), &rows, 1)
        .unwrap()
        .unwrap();
    let rec = base.recovery(&[1], 0.01, 4).unwrap();
    let d = rec.diagnose(&[1]).unwrap();
    assert!(d.raw && !d.corrected && d.syndrome != 0);
    for edit in [G::X(0), r(0, &[(0, P::X)])] {
        let other = L::design(3, 1, &[pulse.clone(), edit], &rows, 3)
            .unwrap()
            .unwrap();
        let common = base.common_recovery(&other, &[1], 0.01, 2).unwrap();
        assert_eq!(common.checks(), [vec![6]]);
        assert!((common.attenuation() - 0.98).abs() < 1e-14);
        for x in [0, 7, 1, 6] {
            let d = common.diagnose(&[x]).unwrap();
            assert_eq!(d.raw, x & 1 != 0);
            assert_eq!(d.raw, d.corrected);
            assert_eq!(d.syndrome, 0);
        }
        assert!((common.syndrome_probabilities()[1] - 0.0198).abs() < 1e-14);
        assert!(base.common_recovery(&other, &[1], 0.01, 1).is_err());
    }
    let bad = L::design(3, 0, &[], &[vec![0], vec![0], vec![2]], 0)
        .unwrap()
        .unwrap();
    assert!(base.common_recovery(&bad, &[1], 0.01, 8).is_err());
}

#[test]
fn shared_affine_constraints_are_complete_and_symmetric() {
    let rows = (0..5).map(|j| vec![j]).collect::<Vec<_>>();
    let make = |a: u64, b: u64| {
        let mut g = vec![];
        if a != 0 {
            g.push(r(
                0,
                &(0..5)
                    .filter(|j| a >> j & 1 != 0)
                    .map(|j| (j, P::X))
                    .collect::<Vec<_>>(),
            ));
        }
        g.extend((0..5).filter(|j| b >> j & 1 != 0).map(G::X));
        L::design(5, 1, &g, &rows, 1).unwrap().unwrap()
    };
    for i in 0..64u64 {
        let (a, b, c, d) = (
            i % 32,
            (i * 11 + 7) % 32,
            (i * i + 2) % 32,
            (i * 17 + 1) % 32,
        );
        let p = make(a, b);
        let q = make(c, d);
        let rec = p.common_recovery(&q, &[19], 0.13, 32).unwrap();
        let rev = q.common_recovery(&p, &[19], 0.13, 32).unwrap();
        assert_eq!(rec.checks(), rev.checks());
        let mut masks = vec![0u64];
        for v in rec.checks() {
            let m = masks.len();
            for j in 0..m {
                masks.push(masks[j] ^ v[0]);
            }
        }
        masks.sort_unstable();
        assert_eq!(
            masks,
            (0u64..32)
                .filter(|w| [a, c, b ^ d].iter().all(|x| (x & w).count_ones() % 2 == 0))
                .collect::<Vec<_>>()
        );
        for x in [b, a ^ b, d, c ^ d] {
            let mut probs = vec![0.; masks.len()];
            let mut att = 0.;
            for e in 0u64..32 {
                let k = e.count_ones() as i32;
                let mass = 0.13f64.powi(k) * 0.87f64.powi(5 - k);
                let obs = rec.diagnose(&[x ^ e]).unwrap();
                probs[obs.syndrome] += mass;
                att += if obs.corrected == ((x & 19).count_ones() % 2 != 0) {
                    mass
                } else {
                    -mass
                };
            }
            assert!((att - rec.attenuation()).abs() < 1e-14);
            for (u, v) in probs.iter().zip(rec.syndrome_probabilities()) {
                assert!((u - v).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn branch_readout_matches_enumeration_and_balances_ties() {
    let g = [r(0, &[(0, P::X), (1, P::X)]), G::X(2)];
    let rows = [vec![0], vec![1], vec![2], vec![1, 2]];
    let l = L::design(3, 1, &g, &rows, 1).unwrap().unwrap();
    for rate in [0f64, 0.01, 0.31, 0.5, 0.9, 1.] {
        let rec = l.recovery(&[0], rate, 8).unwrap();
        assert!(rec.branch_readout(&[16]).is_err());
        for flip in 0u64..16 {
            let Some(probe) = rec.branch_readout(&[flip]).unwrap() else {
                assert!(flip == 0 || flip == 11);
                continue;
            };
            for shot in 0u64..16 {
                assert_ne!(
                    probe.shifted(&[shot]).unwrap(),
                    probe.shifted(&[shot ^ flip]).unwrap()
                );
            }
            let mut probs = [[0.; 8]; 2];
            for (b, hist) in probs.iter_mut().enumerate() {
                let mut m = 0.;
                for e in 0u64..8 {
                    let x = 12 ^ (b as u64 * flip) ^ e ^ (((e >> 1 ^ e >> 2) & 1) << 3);
                    let k = e.count_ones() as i32;
                    let p = rate.powi(k) * (1. - rate).powi(3 - k);
                    hist[rec.diagnose(&[x]).unwrap().syndrome] += p;
                    m += if probe.shifted(&[x]).unwrap() == (b != 0) {
                        p
                    } else {
                        -p
                    };
                }
                assert!((m - probe.contrast()).abs() < 1e-14);
            }
            let tv = (0..8)
                .map(|i| (probs[0][i] - probs[1][i]).abs())
                .sum::<f64>()
                * 0.5;
            assert!((tv - probe.contrast()).abs() < 1e-14);
            assert!(probe.shifted(&[]).is_err());
        }
    }
}

#[test]
fn uniform_bell_offset_and_wide_shared_noise() {
    let gates = [G::H(0), G::Cx(0, 1), G::X(0)];
    let rows: Vec<_> = (0..130).map(|j| vec![j % 2]).collect();
    let plan = L::with_uniform(2, 0, &gates, &rows, 0).unwrap();
    assert_eq!(plan.uniform_bits(), 1);
    assert_eq!(plan.probabilities(&[]).unwrap(), [vec![0.5, 0.5]]);
    assert_eq!(plan.basis(), [vec![vec![u64::MAX, u64::MAX, 3]]]);
    for budget in [0, 1024] {
        let mut s = plan.sampler(&[], 0.1, 37201).unwrap().with_lookup(budget);
        let mut diff = 0;
        for _ in 0..8192 {
            let mut v = [0; 3];
            s.draw(&mut v).unwrap();
            assert_eq!(v[0], v[1]);
            assert_eq!(v[0] & 3, v[2]);
            assert_eq!(v[0].rotate_left(2), v[0]);
            diff += usize::from(matches!(v[2], 1 | 2));
        }
        assert!((diff as f64 / 8192. - 0.82).abs() < 0.03);
    }
}

#[test]
fn uniform_quotient_keeps_a_phase_sensitive_residual() {
    let gates = [r(0, &[(0, P::Y)]), G::H(0), G::H(1), G::Cx(1, 0)];
    let rows = [vec![0], vec![1]];
    assert!(L::with_uniform(2, 1, &gates, &rows, 0).is_err());
    let plan = L::with_uniform(2, 1, &gates, &rows, 1).unwrap();
    assert_eq!(plan.uniform_bits(), 1);
    assert_eq!(plan.basis(), [vec![vec![1]], vec![vec![3]]]);
    for a in [-1f64, 0., 1.] {
        let p = plan.probabilities(&[a]).unwrap();
        assert!((p[0][0] - p[0][1] - a.sin()).abs() < 1e-14);
        assert_eq!(p[1], [0.5, 0.5]);
    }
    let single = L::with_uniform(2, 1, &gates, &rows[..1], 0).unwrap();
    assert_eq!(single.uniform_bits(), 1);
    assert_eq!(single.probabilities(&[0.7]).unwrap(), [vec![0.5, 0.5]]);
    assert!(single.probabilities(&[f64::NAN]).is_err());
    assert!(L::with_uniform(2, 1, &gates, &[vec![0, 0]], 1).is_err());
}

fn expand_small(plan: &L, params: &[f64], n: usize) -> Vec<f64> {
    let mut p = vec![0.; 1 << n];
    p[plan.offset()[0] as usize] = 1.;
    for (b, t) in plan.basis().iter().zip(plan.probabilities(params).unwrap()) {
        let mut q = vec![0.; 1 << n];
        for (i, v) in t.into_iter().enumerate() {
            let mut mask = 0;
            for (j, col) in b.iter().enumerate() {
                if i >> j & 1 != 0 {
                    mask ^= col[0] as usize;
                }
            }
            for (k, x) in p.iter().enumerate() {
                q[k ^ mask] += v * x
            }
        }
        p = q;
    }
    p
}

#[test]
fn phase_signatures_recover_signed_hidden_axes() {
    let g = [
        r(0, &[(0, P::Y)]),
        r(1, &[(1, P::Y)]),
        G::H(0),
        G::H(1),
        G::Cx(0, 1),
        G::Cx(1, 2),
        G::X(2),
    ];
    let rows = [vec![0], vec![1], vec![2], vec![0, 2]];
    assert!(L::with_uniform(3, 2, &g, &rows, 1).is_err());
    let l = L::with_uniform(3, 2, &g, &rows, 2).unwrap();
    assert_eq!(l.uniform_bits(), 0);
    assert_eq!(l.basis().len(), 2);
    assert!(l.basis().iter().all(|b| b.len() == 1));
    let (a, b) = (0.73f64, -0.67f64);
    let actual = expand_small(&l, &[a, b], 4);
    let mut p = [0.; 16];
    for i in 0..4 {
        let x = i & 1;
        let y = (i >> 1) ^ x;
        let z = y ^ 1;
        p[x | (y << 1) | (z << 2) | ((x ^ z) << 3)] = (1. + (1. - 2. * x as f64) * a.sin())
            * (1. + (1. - 2. * (i >> 1) as f64) * b.sin())
            / 4.;
    }
    for (u, v) in actual.iter().zip(p) {
        assert!((u - v).abs() < 1e-14);
    }
}

#[test]
fn bell_measurements_keep_locally_incompatible_axes_together() {
    let g = [r(0, &[(0, P::Y)]), r(1, &[(1, P::Y)]), G::Cx(0, 1), G::H(0)];
    let rows = [vec![0], vec![1]];
    assert!(L::with_uniform(2, 2, &g, &rows, 2).is_err());
    let l = L::with_uniform(2, 2, &g, &rows, 3).unwrap();
    assert_eq!(l.basis().len(), 1);
    let (a, b) = (0.78f64, -0.59f64);
    let p = expand_small(&l, &[a, b], 2);
    for (i, v) in p.iter().enumerate() {
        let x = if i & 1 == 0 { 1. } else { -1. };
        let y = if i & 2 == 0 { 1. } else { -1. };
        assert!((v - (1. + x * a.sin() * b.sin() + y * a.cos() * b.cos()) / 4.).abs() < 1e-14);
    }
}

#[test]
fn partial_measurements_factor_across_a_quadratic_phase() {
    // CZ fixes zero but dresses all the pulled-back Pauli labels.
    let mut g = vec![];
    for j in 0..4 {
        g.push(G::Cz(j, j + 1));
    }
    let angles = [-0.6f64, 0.8, 0.2, -1.1, 0.9];
    for j in 0..5 {
        g.push(r(j, &[(j, P::X)]));
        g.push(G::S(j));
        g.push(G::H(j));
    }
    g.push(G::X(2));
    let rows = (0..4).map(|i| vec![i, i + 1]).collect::<Vec<_>>();
    let l = L::with_uniform(5, 5, &g, &rows, 5).unwrap();
    assert_eq!(l.basis().len(), 5);
    assert!(L::with_uniform(5, 5, &g, &rows, 4).is_err());
    let mut expected = [0.; 16];
    for i in 0..32 {
        let mass = angles
            .iter()
            .enumerate()
            .map(|(j, a)| (1. + (1. - 2. * ((i >> j) & 1) as f64) * a.sin()) / 2.)
            .product::<f64>();
        let x = i ^ 4;
        expected[(x ^ (x >> 1)) & 15] += mass;
    }
    for (u, v) in expand_small(&l, &angles, 4).iter().zip(expected) {
        assert!((u - v).abs() < 1e-14);
    }
}

#[test]
fn combined_table_preserves_shared_flips_and_affine_offset() {
    let g = [r(0, &[(0, P::Y)]), r(1, &[(1, P::X)]), G::Cx(0, 1), G::X(2)];
    let rows = [vec![0, 2], vec![1, 2], vec![0, 1], vec![2]];
    let plan = L::with_uniform(3, 2, &g, &rows, 8).unwrap();
    let params = [0.61, -0.43];
    let ideal = expand_small(&plan, &params, 4);
    for rate in [0f64, 0.02, 0.5, 0.91, 1.] {
        let mut expected = [0.; 16];
        for e in 0u32..8 {
            let k = e.count_ones() as i32;
            let p = rate.powi(k) * (1. - rate).powi(3 - k);
            let mut shift = 0;
            for (i, row) in rows.iter().enumerate() {
                for j in row {
                    shift ^= (((e >> j) & 1) as usize) << i;
                }
            }
            for (i, v) in ideal.iter().enumerate() {
                expected[i ^ shift] += p * v;
            }
        }
        let s = plan.sampler(&params, rate, 3790).unwrap();
        let t = s.output_table(8, 128).unwrap();
        assert_eq!(t.probabilities().len(), 1 << t.basis().len());
        for (i, v) in expected.iter().enumerate() {
            assert!((t.probability(&[i as u64]).unwrap() - v).abs() < 1e-14);
        }
        assert_eq!(t.probability(&[16]).unwrap(), 0.);
        assert!(t.probability(&[]).is_err());
        assert!(s.output_table(t.probabilities().len() - 1, 128).is_none());
        assert!(s.output_table(8, 0).is_none());
        let bytes = 17 * t.probabilities().len();
        let mut s = s.with_output_lookup(bytes, 128);
        assert_eq!(s.lookup_bytes(), bytes);
        assert!(s.output_table(8, 128).is_none());
        let mut counts = [0; 16];
        for _ in 0..8192 {
            let mut v = [0];
            s.draw(&mut v).unwrap();
            counts[v[0] as usize] += 1;
        }
        for (n, p) in counts.iter().zip(expected) {
            assert!((*n as f64 / 8192. - p).abs() < 0.03);
        }
    }
}

#[test]
fn combined_output_rank_budgets_and_seeded_fallback() {
    let gates = (0..10).map(G::H).collect::<Vec<_>>();
    let rows = (0..130).map(|i| vec![i % 10]).collect::<Vec<_>>();
    let p = L::with_uniform(10, 0, &gates, &rows, 0).unwrap();
    let make = || p.sampler(&[], 0., 37401).unwrap();
    let size = 1024 * 34;
    let work = 2046;
    for (bytes, ops) in [(size - 1, work), (size, work - 1), (0, 0)] {
        let mut a = make().with_lookup(bytes);
        let mut b = make().with_output_lookup(bytes, ops);
        assert_eq!(a.lookup_bytes(), b.lookup_bytes());
        for _ in 0..128 {
            let mut x = [0; 3];
            let mut y = x;
            a.draw(&mut x).unwrap();
            b.draw(&mut y).unwrap();
            assert_eq!(x, y);
        }
    }
    let t = make().output_table(1024, work).unwrap();
    let mut s = make().with_output_lookup(size, work);
    assert_eq!(s.lookup_bytes(), size);
    let mut b = make().with_output_lookup(size, work);
    assert!(s.draw(&mut []).is_err());
    for _ in 0..512 {
        let mut x = [0; 3];
        let mut y = x;
        s.draw(&mut x).unwrap();
        b.draw(&mut y).unwrap();
        assert_eq!(x, y);
        for j in 0..130 {
            assert_eq!(x[j / 64] >> (j % 64) & 1, x[0] >> (j % 10) & 1);
        }
        assert_eq!(t.probability(&x).unwrap(), 1. / 1024.);
    }
    let empty = L::with_uniform(0, 0, &[], &[], 0).unwrap();
    let t = empty
        .sampler(&[], 0., 0)
        .unwrap()
        .output_table(1, 0)
        .unwrap();
    assert_eq!(t.probability(&[]).unwrap(), 1.);
}

#[test]
fn event_matches_all_masked_patterns_with_noise() {
    let rows = [vec![0, 1], vec![1, 2], vec![0, 2], vec![0], vec![3]];
    let gates = [
        G::H(3),
        r(0, &[(0, P::Y)]),
        r(1, &[(1, P::Y)]),
        r(0, &[(1, P::X), (2, P::X)]),
        G::X(2),
    ];
    let p = L::with_uniform(4, 2, &gates, &rows, 32).unwrap();
    for rate in [0., 0.013, 0.5, 0.92, 1.] {
        let s = p.sampler(&[0.81, -0.47], rate, 37501).unwrap();
        let table = s.output_table(32, 1024).unwrap();
        for mask in 0u64..32 {
            for value in (0..32).filter(|v| v & !mask == 0) {
                let expected = (0..32)
                    .filter(|x| x & mask == value)
                    .map(|x| table.probability(&[x]).unwrap())
                    .sum::<f64>();
                let result = s.event(&[mask], &[value], 32, 1024).unwrap();
                assert!((result.log_probability.exp() - expected).abs() < 1e-14);
                if expected == 0. {
                    assert_eq!(result.log_probability, f64::NEG_INFINITY);
                }
            }
        }
        assert!(s.event(&[], &[], 1, 0).is_err());
        assert!(s.event(&[0], &[1], 1, 0).is_err());
        assert!(s.event(&[0], &[0], 0, 0).is_err());
        assert!(s.with_lookup(4096).event(&[0], &[0], 1, 0).is_err());
    }
}

#[test]
fn event_preserves_tiny_probabilities_and_rejects_insufficient_budgets() {
    let rows = (0..192).map(|i| vec![i]).collect::<Vec<_>>();
    let p = L::with_uniform(192, 0, &[], &rows, 0).unwrap();
    let s = p.sampler(&[], 0.01, 37502).unwrap();
    let w = [u64::MAX; 3];
    let e = s.event(&w, &w, 1, 384).unwrap();
    assert!((e.log_probability - 192. * 0.01f64.ln()).abs() < 1e-11);
    assert_eq!(e.log_probability.exp(), 0.);
    assert_eq!(e.transitions, 384);
    assert_eq!(e.peak_states, 1);
    assert!(s.event(&w, &w, 1, 383).is_err());
    let p = L::with_uniform(1, 0, &[G::H(0)], &[vec![0]], 0).unwrap();
    let s = p.sampler(&[], 0.01, 37503).unwrap();
    assert!(s.event(&[1], &[0], 1, 6).is_err());
    let e = s.event(&[1], &[0], 2, 6).unwrap();
    assert!((e.log_probability.exp() - 0.5).abs() < 1e-14);
}

#[test]
fn conditional_stream_matches_masked_table_and_preserves_source() {
    let rows = [vec![0, 1], vec![1, 2], vec![0, 2], vec![0], vec![3]];
    let g = [
        G::H(3),
        r(0, &[(0, P::Y)]),
        r(1, &[(1, P::X)]),
        r(0, &[(1, P::X), (2, P::X)]),
        G::X(2),
    ];
    let p = L::with_uniform(4, 2, &g, &rows, 32).unwrap();
    for rate in [0., 0.03, 0.5, 0.97] {
        let make = || p.sampler(&[0.8, -0.4], rate, 37601).unwrap();
        let mut src = make();
        let table = src.output_table(32, 1024).unwrap();
        for (mask, value) in [(0, 0), (1, 1), (3, 1), (7, 7), (16, 0)] {
            let expected = (0u64..32)
                .map(|x| {
                    if x & mask == value {
                        table.probability(&[x]).unwrap()
                    } else {
                        0.
                    }
                })
                .collect::<Vec<_>>();
            let mass = expected.iter().sum::<f64>();
            let prep = || src.conditioned(&[mask], &[value], 32, 1024, 37602).unwrap();
            let Some(mut a) = prep() else {
                assert_eq!(mass, 0.);
                continue;
            };
            assert!((a.event().log_probability.exp() - mass).abs() < 1e-14);
            assert!(a.edges() <= a.event().transitions);
            let mut b = prep().unwrap();
            assert!(a.draw(&mut []).is_err());
            let mut hist = [0; 32];
            for _ in 0..4096 {
                let mut x = [0];
                let mut y = x;
                a.draw(&mut x).unwrap();
                b.draw(&mut y).unwrap();
                assert_eq!(x, y);
                assert_eq!(x[0] & mask, value);
                hist[x[0] as usize] += 1;
            }
            for (n, v) in hist.into_iter().zip(expected) {
                assert!((n as f64 / 4096. - v / mass).abs() < 0.045);
            }
        }
        let mut a = [0];
        let mut b = a;
        src.draw(&mut a).unwrap();
        make().draw(&mut b).unwrap();
        assert_eq!(a, b);
    }
}

#[test]
fn conditioned_stream_can_draw_below_binary64_probability_range() {
    let rows = (0..193).map(|i| vec![i]).collect::<Vec<_>>();
    let p = L::with_uniform(193, 0, &[G::H(192)], &rows, 0).unwrap();
    let src = p.sampler(&[], 0.01, 37603).unwrap();
    let w = [u64::MAX, u64::MAX, u64::MAX, 0];
    let mut a = src.conditioned(&w, &w, 1, 388, 37604).unwrap().unwrap();
    assert_eq!(a.event().log_probability.exp(), 0.);
    assert!(src.conditioned(&w, &w, 1, 387, 0).is_err());
    let mut n = 0;
    for _ in 0..256 {
        let mut x = [0; 4];
        a.draw(&mut x).unwrap();
        assert_eq!(x[..3], w[..3]);
        n += x[3];
    }
    assert!((96..160).contains(&n));
    let empty = L::with_uniform(0, 0, &[], &[], 0).unwrap();
    let s = empty.sampler(&[], 0., 0).unwrap();
    let mut a = s.conditioned(&[], &[], 1, 0, 0).unwrap().unwrap();
    assert_eq!(a.event().log_probability, 0.);
    a.draw(&mut []).unwrap();
}

#[test]
fn posterior_marginals_integrate_noise_without_consuming_draws() {
    let gates = [r(0, &[(0, P::Y)]), r(1, &[(1, P::Y)])];
    let plan = L::with_uniform(2, 2, &gates, &[vec![0, 1], vec![0]], 32).unwrap();
    let theta = [0.48, 1.24];
    let prior = plan.probabilities(&theta).unwrap();
    for rate in [0., 0.13, 0.5, 0.96, 1.] {
        let source = plan.sampler(&theta, rate, 0).unwrap();
        let make = || source.conditioned(&[1], &[0], 8, 128, 21).unwrap().unwrap();
        let mut a = make();
        let mut b = make();
        let bins = a.factor_marginals();
        assert_eq!(bins.len(), 2);
        let flip = 2. * rate * (1. - rate);
        let mut weights = [[0.; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                let w = prior[0][i] * prior[1][j] * if i == j { 1. - flip } else { flip };
                weights[0][i] += w;
                weights[1][j] += w;
            }
        }
        for (row, actual) in weights.iter().zip(bins) {
            assert_eq!(actual.len(), 2);
            for (z, w) in actual.iter().zip(row) {
                assert!((z - w / (row[0] + row[1])).abs() < 1e-14);
            }
        }
        for _ in 0..64 {
            let (mut x, mut y) = ([0], [0]);
            a.draw(&mut x).unwrap();
            b.draw(&mut y).unwrap();
            assert_eq!(x, y);
        }
    }
}

#[test]
fn conditional_covariance_matches_enumerated_latent_and_noise_law() {
    let gates = [
        r(0, &[(0, P::Y)]),
        r(1, &[(1, P::Y)]),
        r(2, &[(0, P::Z), (1, P::Y)]),
        r(3, &[(2, P::Y)]),
        G::H(3),
    ];
    let rows = [vec![0, 1, 2], vec![0], vec![1], vec![2], vec![3]];
    let p = L::with_uniform(4, 4, &gates, &rows, 128).unwrap();
    let params = [0.4, -0.9, 0.74, 1.3];
    let prior = p.probabilities(&params).unwrap();
    let n = prior.len();
    assert!(n >= 3 && prior.iter().any(|x| x.len() >= 4));
    let f: Vec<Vec<f64>> = prior
        .iter()
        .map(|v| {
            (0..v.len())
                .map(|j| if j == 0 { 0.7 } else { -1. / j as f64 })
                .collect()
        })
        .collect();
    for rate in [0f64, 0.04, 0.5, 0.97, 1.] {
        let source = p.sampler(&params, rate, 0).unwrap();
        for mask in [0, 1, 3, 17] {
            let make = || {
                source
                    .conditioned(&[mask], &[0], 32, 1024, 43)
                    .unwrap()
                    .unwrap()
            };
            let mut a = make();
            let mut b = make();
            let cov = a.factor_covariance(&f, n * n).unwrap();
            let mut means = vec![0.; n];
            let mut prod = vec![0.; n * n];
            let mut mass = 0.;
            for mut code in 0..prior.iter().map(Vec::len).product::<usize>() {
                let mut y = p.offset()[0];
                let mut prob = 1.;
                let mut features = vec![];
                for i in 0..n {
                    let k = code % prior[i].len();
                    code /= prior[i].len();
                    prob *= prior[i][k];
                    features.push(f[i][k]);
                    for (bit, m) in p.basis()[i].iter().enumerate() {
                        if k >> bit & 1 == 1 {
                            y ^= m[0];
                        }
                    }
                }
                for noise in 0..16u64 {
                    let w = noise.count_ones() as i32;
                    let v = prob * rate.powi(w) * (1. - rate).powi(4 - w);
                    let read = (noise << 1) | ((noise & 7).count_ones() as u64 & 1);
                    if (y ^ read) & mask != 0 {
                        continue;
                    }
                    mass += v;
                    for i in 0..n {
                        means[i] += v * features[i];
                        for j in 0..n {
                            prod[i * n + j] += v * features[i] * features[j];
                        }
                    }
                }
            }
            for i in 0..n {
                for j in 0..n {
                    let expect = prod[i * n + j] / mass - means[i] * means[j] / mass.powi(2);
                    assert!((expect - cov[i * n + j]).abs() < 2e-14);
                    assert_eq!(cov[i * n + j], cov[j * n + i]);
                    if mask == 0 && i != j {
                        assert_eq!(cov[i * n + j], 0.);
                    }
                }
            }
            assert!(a.factor_covariance(&f, n * n - 1).is_err());
            assert!(a.factor_covariance(&[], n * n).is_err());
            let mut bad = f.clone();
            for x in [f64::NAN, f64::INFINITY, -1.01] {
                bad[0][0] = x;
                assert!(a.factor_covariance(&bad, n * n).is_err());
            }
            bad[0].clear();
            assert!(a.factor_covariance(&bad, n * n).is_err());
            for _ in 0..16 {
                let (mut x, mut y) = ([0], [0]);
                a.draw(&mut x).unwrap();
                b.draw(&mut y).unwrap();
                assert_eq!(x, y);
            }
        }
    }
}

#[test]
fn implicit_precision_solves_across_wide_noisy_separators() {
    let mut gates: Vec<_> = (0..9).map(|i| r(i, &[(i, P::Y)])).collect();
    gates.push(r(9, &[(0, P::Z), (1, P::Y)]));
    let mut rows = vec![
        vec![0, 3, 6],
        vec![1, 4, 7],
        vec![2, 5, 8],
        vec![0, 1, 2, 6, 7],
    ];
    rows.extend((0..9).map(|i| vec![i]));
    let p = L::with_uniform(9, 10, &gates, &rows, 256).unwrap();
    let theta = [0.9, -1.1, 0.87, 1.7, -0.8, 1.4, 0.66, 0.7, 1.8, -0.52];
    let f: Vec<Vec<f64>> = p
        .probabilities(&theta)
        .unwrap()
        .iter()
        .map(|v| {
            (0..v.len())
                .map(|k| if k == 0 { 0.8 } else { -1. / k as f64 })
                .collect()
        })
        .collect();
    let n = f.len();
    let mut peak = 0;
    for rate in [0.02, 0.5, 0.93] {
        let s = p.sampler(&theta, rate, 0).unwrap();
        for (mask, value) in [(0, 0), (7, 5), (15, 1)] {
            let make = || {
                s.conditioned(&[mask], &[value], 16, 4096, 32)
                    .unwrap()
                    .unwrap()
            };
            let mut c = make();
            peak = peak.max(c.event().peak_states);
            let cov = c.factor_covariance(&f, n * n).unwrap();
            let inv = c.factor_precision(&f, 16, 1e-12).unwrap();
            let diag = inv.diagonal().unwrap();
            for i in 0..n {
                let mut rhs = vec![0.; n];
                rhs[i] = 1.;
                let x = inv.solve(&rhs).unwrap();
                let col = inv.covariance_product(&rhs).unwrap();
                for j in 0..n {
                    assert!((col[j] - cov[j * n + i]).abs() < 1e-12);
                }
                assert!(inv.covariance_product(&[]).is_err());
                assert!(inv.covariance_product(&vec![f64::NAN; n]).is_err());
                assert!((diag[i] - x[i]).abs() < 1e-11);
                for (j, row) in cov.chunks(n).enumerate() {
                    let y: f64 = row.iter().zip(&x).map(|(a, b)| a * b).sum();
                    assert!((rhs[j] - y).abs() < 1e-11);
                }
            }
            assert!(inv.solve(&[]).is_err());
            assert!(inv.solve(&vec![f64::NAN; n]).is_err());
            assert!(c
                .factor_precision(&f, c.event().peak_states - 1, 1e-12)
                .is_err());
            for t in [0., f64::NAN, 2.] {
                assert!(c.factor_precision(&f, 16, t).is_err());
            }
            let mut constant = f.clone();
            constant[0].fill(1.);
            assert!(c.factor_precision(&constant, 16, 1e-12).is_err());
            let (mut x, mut y) = ([0], [0]);
            c.draw(&mut x).unwrap();
            make().draw(&mut y).unwrap();
            assert_eq!(x, y);
        }
    }
    assert_eq!(peak, 16);
    let p = L::with_uniform(
        2,
        2,
        &[r(0, &[(0, P::Y)]), r(1, &[(1, P::Y)])],
        &[vec![0], vec![0, 1]],
        8,
    )
    .unwrap();
    let s = p.sampler(&[0.9, 1.3], 0., 0).unwrap();
    let c = s.conditioned(&[2], &[0], 8, 128, 32).unwrap().unwrap();
    let f = [vec![1., -1.], vec![1., -1.]];
    let cov = c.factor_covariance(&f, 4).unwrap();
    assert!(cov[0] > 0.1 && cov.iter().all(|v| (v - cov[0]).abs() < 1e-14));
    assert_eq!(
        c.factor_precision(&f, 8, 1e-12).err(),
        Some("insufficient precision pivot")
    );
}

#[test]
fn shifted_precision_matches_dense_and_restricts_features() {
    let gates: Vec<_> = (0..5).map(|i| r(i, &[(i, P::Y)])).collect();
    let rows = [
        vec![0, 1, 3],
        vec![1, 2, 4],
        vec![0],
        vec![1],
        vec![2],
        vec![3],
        vec![4],
    ];
    let p = L::with_uniform(5, 5, &gates, &rows, 32).unwrap();
    let s = p.sampler(&[0.9, 1.3, 0.6, 0.3, 1.2], 0.03, 0).unwrap();
    let c = s.conditioned(&[3], &[2], 8, 512, 0).unwrap().unwrap();
    let f = vec![vec![1., -1.]; 5];
    let cov = c.factor_covariance(&f, 25).unwrap();
    for shift in [[0.; 5], [0., 0.1, 2., 0.02, 0.3]] {
        for except in 0..=5 {
            let mut v = f.clone();
            let mut d = shift;
            if except < 5 {
                v[except].fill(0.);
                d[except] = 1.;
            }
            let fac = c.factor_shifted_precision(&v, &d, 8, 1e-14).unwrap();
            let diag = fac.diagonal().unwrap();
            for i in 0..5 {
                let mut rhs = [0.; 5];
                rhs[i] = 1.;
                let sol = fac.solve(&rhs).unwrap();
                let recovered = fac.covariance_product(&sol).unwrap();
                assert!(rhs
                    .iter()
                    .zip(recovered)
                    .all(|(a, b)| (a - b).abs() < 1e-12));
                assert!((sol[i] - diag[i]).abs() < 1e-12);
                for j in 0..5 {
                    let mut y = sol[j] * d[j];
                    for k in 0..5 {
                        if j != except && k != except {
                            y += cov[j * 5 + k] * sol[k];
                        }
                    }
                    assert!((y - rhs[j]).abs() < 1e-12);
                }
            }
        }
    }
    for v in [
        vec![],
        vec![-0.1; 5],
        vec![f64::INFINITY; 5],
        vec![f64::NAN; 5],
    ] {
        assert!(c.factor_shifted_precision(&f, &v, 8, 1e-12).is_err());
    }
}

#[test]
fn tunable_lookup_preserves_legacy_streams_and_limits() {
    let g: Vec<_> = (0..12).map(|i| r(i, &[(i, P::Y)])).collect();
    let rows: Vec<_> = (0..5)
        .map(|j| (0..12).filter(|&i| (i + 7) & (1 << j) != 0).collect())
        .collect();
    let p = L::with_uniform(12, 12, &g, &rows, 32).unwrap();
    let make = || p.sampler(&[0.71; 12], 0.03, 37635).unwrap();
    let t = make().output_table(32, 4096).unwrap();
    for limit in [0, 33, 136, 1024, 16384] {
        for (bits, work) in [
            (0, 0),
            (2, 0),
            (5, 0),
            (8, 0),
            (12, 0),
            (8, 4096),
            (2, 4096),
        ] {
            let mut s = make().with_sampling_lookup(limit, work, bits);
            assert!(s.lookup_bytes() <= limit);
            let mut same = if bits == 0 {
                make()
            } else if bits >= 8 && work == 0 {
                make().with_lookup(limit)
            } else if bits >= 8 {
                make().with_output_lookup(limit, work)
            } else {
                make().with_sampling_lookup(limit, work, bits)
            };
            let mut hist = [0; 32];
            for _ in 0..4096 {
                let (mut x, mut y) = ([0], [0]);
                s.draw(&mut x).unwrap();
                same.draw(&mut y).unwrap();
                assert_eq!(x, y);
                hist[x[0] as usize] += 1;
            }
            for (i, count) in hist.iter().enumerate() {
                assert!((*count as f64 / 4096. - t.probability(&[i as u64]).unwrap()).abs() < 0.04);
            }
        }
    }
}

#[test]
fn lookup_costs_match_payload_and_combined_work_boundary() {
    let g: Vec<_> = (0..10)
        .map(|i| r(i, &[(i, P::Y)]))
        .chain([r(0, &[(0, P::Z), (1, P::Y)])])
        .collect();
    for count in [5, 10, 130] {
        let rows: Vec<_> = (0..count).map(|j| vec![j % 10]).collect();
        let p = L::with_uniform(10, 10, &g, &rows, 64).unwrap();
        let make = || p.sampler(&[0.91; 10], 0.07, 37642).unwrap();
        for limit in [0, 34, 129, 512, 4096, 1 << 20] {
            let mut s = make();
            for c in s.lookup_costs(limit, 1 << 20).unwrap() {
                let ready = make().with_sampling_lookup(limit, c.convolution_work, c.group_bits);
                assert_eq!(ready.lookup_bytes(), c.payload_bytes);
                assert!(c.payload_bytes <= limit);
                if c.payload_bytes > 0 {
                    assert!(ready.lookup_costs(limit, 0).is_none());
                }
                if c.convolution_work > 0 {
                    assert!(s.output_table(c.alias_bins, c.convolution_work).is_some());
                    assert!(s
                        .output_table(c.alias_bins, c.convolution_work - 1)
                        .is_none());
                    assert!(s
                        .output_table(c.alias_bins - 1, c.convolution_work)
                        .is_none());
                }
            }
            let mut x = vec![0; s.words()];
            let mut y = x.clone();
            s.draw(&mut x).unwrap();
            make().draw(&mut y).unwrap();
            assert_eq!(x, y);
        }
    }
}

#[test]
fn rank_only_cost_agrees_with_coordinate_planner_on_wide_dependencies() {
    let n = 18;
    let mut g: Vec<_> = (0..n).map(|i| r(i, &[(i, P::Y)])).collect();
    for j in (0..n).step_by(2) {
        g.push(r(j, &[(j, P::Z), (j + 1, P::Y)]));
    }
    for k in [11, 64, 65, 128, 129, 257, 451] {
        let rows: Vec<_> = (0..k)
            .map(|i| {
                let mask = ((i * 739 + 29) ^ (i >> 2)) & 255;
                (0..n).filter(|j| (mask & (1 << (j % 8))) != 0).collect()
            })
            .collect();
        let p = L::with_uniform(n, n, &g, &rows, 128).unwrap();
        for rate in [0., 0.02, 0.5, 0.99] {
            let s = p.sampler(&[0.8; 18], rate, 0).unwrap();
            let t = s.output_table(65536, 1 << 20).unwrap();
            let costs = s.lookup_costs(1 << 20, 1 << 20).unwrap();
            let c = costs.last().unwrap();
            assert!(c.convolution_work > 0);
            assert_eq!(c.alias_bins, t.probabilities().len());
            assert!(s.output_table(c.alias_bins, c.convolution_work).is_some());
            assert!(s
                .output_table(c.alias_bins, c.convolution_work - 1)
                .is_none());
            for (bytes, work, expected) in [
                (c.payload_bytes, c.convolution_work, true),
                (c.payload_bytes - 1, c.convolution_work, false),
                (c.payload_bytes, c.convolution_work - 1, false),
            ] {
                assert_eq!(
                    s.lookup_costs(bytes, work)
                        .unwrap()
                        .last()
                        .unwrap()
                        .convolution_work
                        > 0,
                    expected
                );
            }
        }
    }
}
