//! Independent dense gate application and individual rotation shifts.
use num_complex::Complex64 as C;
use quantsim_core::core::pauli_response::{Gate as G, Pauli as P, ResponsePlan};

fn pauli(data: &[C], string: &[(usize, P)]) -> Vec<C> {
    let mut out = vec![C::ZERO; data.len()];
    for (i, &x) in data.iter().enumerate() {
        let mut j = i;
        let mut v = x;
        for &(w, axis) in string {
            let bit = 1 << w;
            match axis {
                P::X => j ^= bit,
                P::Z => {
                    if i & bit != 0 {
                        v = -v;
                    }
                }
                P::Y => {
                    j ^= bit;
                    v *= if i & bit == 0 { C::I } else { -C::I };
                }
            }
        }
        out[j] = v;
    }
    out
}
fn dense(
    n: usize,
    gates: &[G],
    read: &[(usize, P)],
    params: &[f64],
    shift: usize,
    delta: f64,
) -> f64 {
    let mut data = vec![C::ZERO; 1 << n];
    data[0] = C::ONE;
    for (k, g) in gates.iter().enumerate() {
        match *g {
            G::Rotate {
                ref string,
                slot,
                scale,
            } => {
                let p = pauli(&data, string);
                let theta = scale * params[slot] + if k == shift { delta } else { 0. };
                let (s, c) = (theta / 2.).sin_cos();
                for (x, y) in data.iter_mut().zip(p) {
                    *x = c * (*x) - C::I * s * y;
                }
            }
            G::X(w) => data = pauli(&data, &[(w, P::X)]),
            G::Y(w) => data = pauli(&data, &[(w, P::Y)]),
            G::Z(w) => data = pauli(&data, &[(w, P::Z)]),
            _ => {
                for i in 0..data.len() {
                    let bit = |w: usize| i & (1 << w) != 0;
                    match *g {
                        G::S(w) if bit(w) => data[i] *= C::I,
                        G::Sdg(w) if bit(w) => data[i] *= -C::I,
                        G::H(w) if !bit(w) => {
                            let j = i ^ (1 << w);
                            let (x, y) = (data[i], data[j]);
                            data[i] = (x + y) * std::f64::consts::FRAC_1_SQRT_2;
                            data[j] = (x - y) * std::f64::consts::FRAC_1_SQRT_2;
                        }
                        G::Cx(a, b) if bit(a) && !bit(b) => data.swap(i, i ^ (1 << b)),
                        G::Cz(a, b) if bit(a) && bit(b) => data[i] = -data[i],
                        G::Swap(a, b) if bit(a) && !bit(b) => data.swap(i, i ^ (1 << a) ^ (1 << b)),
                        _ => (),
                    }
                }
            }
        }
    }
    data.iter()
        .zip(pauli(&data, read))
        .map(|(x, y)| (x.conj() * y).re)
        .sum()
}
fn rot(string: Vec<(usize, P)>, slot: usize, scale: f64) -> G {
    G::Rotate {
        string,
        slot,
        scale,
    }
}

#[test]
fn random_noncommuting_strings_and_cliffords_match_dense_gate_shifts() {
    let mut seed = 311u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as usize
    };
    let axis = [P::X, P::Y, P::Z];
    let mut nonzero = 0;
    for trial in 0..144 {
        let n = 2 + trial % 5;
        let mut gates = vec![];
        for k in 0..30 {
            let a = next() % n;
            let b = (a + 1 + next() % (n - 1)) % n;
            if k % 3 == 2 {
                let mut string = vec![(a, axis[next() % 3])];
                for i in 0..n {
                    if i != a && next() % 2 == 0 {
                        string.push((i, axis[next() % 3]));
                    }
                }
                gates.push(rot(string, next() % 3, (next() % 13) as f64 * 0.4 - 2.));
            } else {
                gates.push(match next() % 9 {
                    0 => G::H(a),
                    1 => G::S(a),
                    2 => G::Sdg(a),
                    3 => G::X(a),
                    4 => G::Y(a),
                    5 => G::Z(a),
                    6 => G::Cx(a, b),
                    7 => G::Cz(a, b),
                    _ => G::Swap(a, b),
                });
            }
        }
        let read: Vec<_> = (0..n)
            .filter_map(|i| axis.get(next() % 4).map(|p| (i, *p)))
            .collect();
        let plan = ResponsePlan::new(n, 4, &gates, &read).unwrap();
        for p in [[0.; 4], [-0.31, 0.46, 1.27, 0.]] {
            let (got, grad) = plan.evaluate(&p).unwrap();
            assert_eq!(plan.expectation(&p).unwrap().to_bits(), got.to_bits());
            let want = dense(n, &gates, &read, &p, 0, 0.);
            assert!((got - want).abs() < 3e-12, "trial {trial}: {got} vs {want}");
            let mut ds = [0.; 4];
            for (k, g) in gates.iter().enumerate() {
                if let G::Rotate { slot, scale, .. } = g {
                    let delta = std::f64::consts::FRAC_PI_2;
                    let plus = dense(n, &gates, &read, &p, k, delta);
                    let minus = dense(n, &gates, &read, &p, k, -delta);
                    ds[*slot] += scale * 0.5 * (plus - minus);
                }
            }
            assert_eq!(grad.len(), ds.len());
            for (a, b) in grad.into_iter().zip(ds) {
                assert!((a - b).abs() < 3e-12, "trial {trial}: {a} vs {b}");
                nonzero += usize::from(b.abs() > 1e-4);
            }
        }
    }
    assert!(nonzero > 50);
}

#[test]
fn multiword_unique_sine_path_and_label_limit() {
    for n in [63, 64, 65, 128, 255, 511] {
        let gates: Vec<_> = (0..n).map(|i| rot(vec![(i, P::Y)], 0, 1.)).collect();
        let read: Vec<_> = (0..n).map(|i| (i, P::X)).collect();
        let plan = ResponsePlan::new(n, 1, &gates, &read).unwrap();
        assert_eq!(plan.stats().rank, n);
        assert_eq!(plan.paths(), Some(1));
        let t = 1.53f64;
        let (x, gs) = plan.evaluate(&[t]).unwrap();
        assert_eq!(plan.expectation(&[t]).unwrap().to_bits(), x.to_bits());
        assert!((x - t.sin().powi(n as i32)).abs() < 3e-13);
        assert!((gs[0] - n as f64 * t.cos() * t.sin().powi(n as i32 - 1)).abs() < 3e-12);
    }
    let g = vec![rot(vec![(0, P::X)], 0, 1.); 512];
    assert!(ResponsePlan::dimensions(1, 1, &g, &[(0, P::Z)]).is_err());
}

#[test]
fn invalid_inputs_and_excess_factor_scope_decline() {
    let g = vec![rot(vec![(0, P::X)], 0, 1.); 19];
    let d = ResponsePlan::dimensions(1, 1, &g, &[(0, P::Z)]).unwrap();
    assert_eq!(d.free, 18);
    assert!(ResponsePlan::enumerated(1, 1, &g, &[(0, P::Z)]).is_err());
    // The untouched X makes the system inconsistent despite high nullity.
    let z = ResponsePlan::new(2, 1, &g, &[(0, P::Z), (1, P::X)]).unwrap();
    assert!(!z.stats().consistent);
    assert_eq!(z.evaluate(&[0.12]).unwrap(), (0., vec![0.]));
    assert!(z.expectation(&[]).is_err());
    assert!(z.expectation(&[f64::INFINITY]).is_err());
    assert!(z.evaluate(&[]).is_err());
    assert!(z.evaluate(&[f64::NAN]).is_err());
    for gate in [
        G::Cx(0, 0),
        G::Cz(0, 1),
        G::H(1),
        rot(vec![], 0, 1.),
        rot(vec![(0, P::Y), (0, P::Z)], 0, 1.),
        rot(vec![(0, P::X)], 1, 1.),
        rot(vec![(0, P::X)], 0, f64::INFINITY),
    ] {
        assert!(ResponsePlan::new(1, 1, &[gate], &[]).is_err());
    }
    assert!(ResponsePlan::new(1, 1, &[], &[(0, P::Z), (0, P::X)]).is_err());
    assert_eq!(
        ResponsePlan::new(0, 0, &[], &[])
            .unwrap()
            .evaluate(&[])
            .unwrap(),
        (1., vec![])
    );
}

#[test]
fn repeated_rotations_across_words_contract_and_match_product() {
    let n = 193;
    let gates: Vec<_> = (0..2)
        .flat_map(|k| (0..n).map(move |i| rot(vec![(i, P::Y)], k, 1.)))
        .collect();
    let read: Vec<_> = (0..n).map(|i| (i, P::X)).collect();
    let plan = ResponsePlan::new(n, 2, &gates, &read).unwrap();
    assert_eq!(plan.stats().free, n);
    assert!(plan.contraction_nodes().unwrap() < 20 * n);
    assert!(ResponsePlan::enumerated(n, 2, &gates, &read).is_err());
    let t = 1.51f64;
    let (v, g) = plan.evaluate(&[0.31, 1.2]).unwrap();
    assert_eq!(
        plan.expectation(&[0.31, 1.2]).unwrap().to_bits(),
        v.to_bits()
    );
    assert!((v - t.sin().powi(n as i32)).abs() < 1e-12);
    for d in g {
        assert!((d - n as f64 * t.cos() * t.sin().powi(n as i32 - 1)).abs() < 1e-11);
    }
}

#[test]
fn weighted_parity_readout_agrees_with_network() {
    use quantsim_core::core::parity_network::{Gate, ParityPlan};
    let mut gates = vec![];
    let mut response: Vec<_> = (0..4).map(G::H).collect();
    for j in 0..2 {
        for wires in [vec![0, 1], vec![0, 2], vec![1, 2, 3]] {
            response.push(rot(
                wires.iter().map(|&i| (i, P::Z)).collect(),
                2 * j,
                -0.67,
            ));
            gates.push(Gate::Phase {
                wires,
                slot: 2 * j,
                scale: 0.67,
            });
        }
        for wire in 0..4 {
            response.push(rot(vec![(wire, P::X)], 2 * j + 1, -1.2));
            gates.push(Gate::Mix {
                wire,
                slot: 2 * j + 1,
                scale: -0.6,
            });
        }
    }
    let p = [0.41, -0.53, 0.18, 0.32];
    let (w, h) = ParityPlan::new(4, 4, &gates, &[0, 1])
        .unwrap()
        .evaluate(&p)
        .unwrap();
    for make in [ResponsePlan::new, ResponsePlan::enumerated] {
        let (v, g) = make(4, 4, &response, &[(0, P::Z), (1, P::Z)])
            .unwrap()
            .evaluate(&p)
            .unwrap();
        assert!((w - v).abs() < 1e-12);
        for (x, y) in h.iter().zip(g) {
            assert!((x - y).abs() < 1e-12);
        }
    }
}

#[test]
fn shortened_parities_recover_dense_dependency() {
    let mut g: Vec<_> = (0..8).map(G::H).collect();
    g.push(rot(vec![(0, P::Z)], 0, 1.));
    for i in 1..8 {
        g.push(rot(vec![(0, P::Z), (i, P::Z)], 0, 1.));
    }
    for i in 1..8 {
        for j in 1..i {
            g.push(rot(vec![(0, P::Z), (i, P::Z), (j, P::Z)], 0, 1.));
        }
    }
    let read = [(0, P::X)];
    let plan = ResponsePlan::new(8, 1, &g, &read).unwrap();
    assert!(ResponsePlan::enumerated(8, 1, &g, &read).is_err());
    for p in [[0.], [0.18], [-0.73]] {
        let (v, grad) = plan.evaluate(&p).unwrap();
        assert_eq!(plan.expectation(&p).unwrap().to_bits(), v.to_bits());
        let d = std::f64::consts::FRAC_PI_2;
        let want: f64 = (8..g.len())
            .map(|i| 0.5 * (dense(8, &g, &read, &p, i, d) - dense(8, &g, &read, &p, i, -d)))
            .sum();
        assert!((v - dense(8, &g, &read, &p, 0, 0.)).abs() < 1e-12);
        assert!((grad[0] - want).abs() < 1e-11);
    }
}

#[test]
fn dense_irregular_crossings_still_exceed_budget() {
    let mut rng = 809u64;
    let mut g = vec![];
    for i in 0..32 {
        g.push(rot(vec![(i, P::Y)], 0, 1.));
    }
    for j in 32..64 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        let mut axes = vec![(j, P::Y)];
        axes.extend((0..32).filter(|i| (rng >> i) & 1 != 0).map(|i| (i, P::Z)));
        g.push(rot(axes, 0, 1.));
    }
    g.extend(g.clone());
    let read: Vec<_> = (0..64).map(|i| (i, P::Z)).collect();
    assert_eq!(ResponsePlan::dimensions(64, 1, &g, &read).unwrap().free, 64);
    assert!(ResponsePlan::new(64, 1, &g, &read)
        .err()
        .unwrap()
        .ends_with("budget"));
}

#[test]
fn temporal_parities_with_clifford_sign_changes_match_dense() {
    let mut gates = vec![];
    for j in 0..97 {
        gates.push(G::Z(0));
        gates.push(rot(vec![(0, P::Y), (1, P::X)], j % 3, 0.57));
        gates.push(rot(vec![(0, P::Z)], (j + 1) % 3, -0.76));
    }
    let read = [(0, P::Z)];
    let plan = ResponsePlan::new(2, 3, &gates, &read).unwrap();
    assert!(plan.stats().free > 180);
    for p in [[0.; 3], [0.31, -0.84, 0.71]] {
        let (v, h) = plan.evaluate(&p).unwrap();
        assert_eq!(plan.expectation(&p).unwrap().to_bits(), v.to_bits());
        assert!((v - dense(2, &gates, &read, &p, 0, 0.)).abs() < 2e-12);
        let mut want = [0.; 3];
        for (i, gate) in gates.iter().enumerate() {
            if let G::Rotate { slot, scale, .. } = gate {
                let d = std::f64::consts::FRAC_PI_2;
                want[*slot] += 0.5
                    * scale
                    * (dense(2, &gates, &read, &p, i, d) - dense(2, &gates, &read, &p, i, -d));
            }
        }
        for (x, y) in want.iter().zip(h) {
            assert!((x - y).abs() < 3e-11);
        }
    }
}

#[test]
fn phase_sensitive_product_matches_bloch_rotation_at_zero_and_nonzero_angles() {
    // Z after Rx(a), Rz(3b/4), Ry(c) on the north pole. Split the
    // middle pulse so even one wire exercises the contraction path.
    for n in [1, 64] {
        let mut gates = vec![];
        for i in 0..n {
            for (slot, axis, scale) in [
                (0, P::X, 1.),
                (1, P::Z, 1.),
                (1, P::Z, -0.5),
                (1, P::Z, 0.25),
                (2, P::Y, 1.),
            ] {
                gates.push(rot(vec![(i, axis)], slot, scale));
            }
        }
        let read: Vec<_> = (0..n).map(|i| (i, P::Z)).collect();
        let plan = ResponsePlan::new(n, 3, &gates, &read).unwrap();
        assert!(plan.contraction_nodes().is_some());
        for [a, b, c] in [[0.17, 0., 0.12], [0.04, 0.23, -0.11], [0.14, -0.17, 3.21]] {
            let (v, g) = plan.evaluate(&[a, b, c]).unwrap();
            assert_eq!(plan.expectation(&[a, b, c]).unwrap().to_bits(), v.to_bits());
            let (sa, ca) = a.sin_cos();
            let (sb, cb) = (0.75 * b).sin_cos();
            let (sc, cc) = c.sin_cos();
            let z = ca * cc - sa * sb * sc;
            let ds = [
                -sa * cc - ca * sb * sc,
                -0.75 * sa * cb * sc,
                -ca * sc - sa * sb * cc,
            ];
            assert!((v - z.powi(n as i32)).abs() < 1e-12);
            for (got, ds) in g.iter().zip(ds) {
                assert!((got - n as f64 * z.powi(n as i32 - 1) * ds).abs() < 1e-12);
            }
        }
    }
}

fn random_block(n: usize, count: usize, mut seed: u64) -> Vec<G> {
    let mut block = vec![];
    for k in 0..count {
        let mut string = vec![];
        for i in 0..n {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            if let Some(&axis) = [P::X, P::Y, P::Z].get((seed >> 62) as usize) {
                string.push((i, axis));
            }
        }
        block.push(rot(string, k % 3, if k % 2 == 0 { 0.75 } else { -1.25 }));
    }
    block
}

#[test]
fn reachable_assignments_with_a_shared_control_in_both_orders() {
    check_controlled(6, 4, random_block(6, 26, 6150), 65);
}

#[test]
fn batch_join_keeps_control_correlations_and_gradients() {
    check_controlled(7, 2, random_block(7, 34, 7000), 53);
}

fn check_controlled(width: usize, copies: usize, block: Vec<G>, min_free: usize) {
    let read = [(0, P::Z)];
    let control = width * copies;
    for interleaved in [false, true] {
        let mut gates = vec![G::H(control)];
        for j in 0..copies * block.len() {
            let (b, k) = if interleaved {
                (j % copies, j / copies)
            } else {
                (j / block.len(), j % block.len())
            };
            if let G::Rotate {
                string,
                slot,
                scale,
            } = &block[k]
            {
                let mut axes: Vec<_> = string.iter().map(|&(w, a)| (width * b + w, a)).collect();
                axes.push((control, P::Z));
                gates.push(rot(axes, *slot, *scale));
            }
        }
        let obs: Vec<_> = (0..copies).map(|b| (width * b, P::Z)).collect();
        let plan = ResponsePlan::new(control + 1, 3, &gates, &obs).unwrap();
        assert!(plan.stats().free >= min_free);
        assert!(plan.contraction_nodes().is_some());
        for p in [[0.; 3], [0.09, -0.05, 0.18], [-0.31, 0.17, 0.49]] {
            let mut want = 0.;
            let mut deriv = [0.; 3];
            for sign in [-1., 1.] {
                let ps = p.map(|v| sign * v);
                let v = dense(width, &block, &read, &ps, 0, 0.);
                want += 0.5 * v.powi(copies as i32);
                let d = std::f64::consts::FRAC_PI_2;
                for (k, g) in block.iter().enumerate() {
                    if let G::Rotate { slot, scale, .. } = g {
                        let shift = dense(width, &block, &read, &ps, k, d)
                            - dense(width, &block, &read, &ps, k, -d);
                        deriv[*slot] +=
                            0.25 * copies as f64 * v.powi(copies as i32 - 1) * scale * sign * shift;
                    }
                }
            }
            let (v, grad) = plan.evaluate(&p).unwrap();
            assert_eq!(plan.expectation(&p).unwrap().to_bits(), v.to_bits());
            assert!((v - want).abs() < 1e-12);
            for (x, y) in deriv.iter().zip(grad) {
                assert!((x - y).abs() < 1e-11);
            }
        }
    }
}

#[test]
fn split_frontier_matches_dense_including_all_shared_slot_derivatives() {
    let gates = random_block(7, 34, 7000);
    let read = [(0, P::Z)];
    let plan = ResponsePlan::new(7, 3, &gates, &read).unwrap();
    assert!(plan.stats().free > 20);
    for p in [[0.; 3], [0.15, 0., -0.35], [-1.31, 0.74, 0.16]] {
        let (v, g) = plan.evaluate(&p).unwrap();
        assert_eq!(plan.expectation(&p).unwrap().to_bits(), v.to_bits());
        assert!((v - dense(7, &gates, &read, &p, 0, 0.)).abs() < 1e-12);
        let mut expected = [0.; 3];
        let d = std::f64::consts::FRAC_PI_2;
        for (i, gate) in gates.iter().enumerate() {
            if let G::Rotate { slot, scale, .. } = gate {
                expected[*slot] += 0.5
                    * scale
                    * (dense(7, &gates, &read, &p, i, d) - dense(7, &gates, &read, &p, i, -d));
            }
        }
        for (x, y) in g.iter().zip(expected) {
            assert!((x - y).abs() < 1e-11);
        }
    }
}
