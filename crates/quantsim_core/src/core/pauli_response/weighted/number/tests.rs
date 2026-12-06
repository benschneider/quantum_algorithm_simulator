use super::*;
fn term(mask: u64, row: u64, column: u64, weight: f64) -> LocalTransition {
    LocalTransition {
        mask,
        row,
        column,
        weight,
    }
}
fn ry(w: usize) -> Gate {
    Gate::Rotate {
        string: vec![(w, Pauli::Y)],
        slot: w % 3,
        scale: -0.9,
    }
}
#[test]
fn arbitrary_transition_masks_against_explicit_matrix() {
    // Noncontiguous correlated factors, shared slots, fixed gates,
    // sparse local flip sectors, identity and cross-group transitions.
    let gs = [
        ry(0),
        ry(1),
        ry(2),
        ry(4),
        Gate::Cx(0, 3),
        Gate::H(6),
        Gate::Swap(1, 4),
        Gate::Cz(2, 6),
        Gate::Rotate {
            string: vec![(0, Pauli::X), (3, Pauli::Y)],
            slot: 1,
            scale: 1.3,
        },
        Gate::Rotate {
            string: vec![(1, Pauli::Y), (4, Pauli::Y), (5, Pauli::Y)],
            slot: 2,
            scale: 0.5,
        },
    ];
    let mut seed = 98765u64;
    let mut pick = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) & 127
    };
    let mut ts = vec![
        term(0, 0, 0, 1.),
        term(65, 1, 64, -0.8),
        term(127, 21, 42, 1.2),
        term(3, 3, 0, 1.),
    ];
    for _ in 0..512 {
        let mask = pick();
        ts.push(term(
            mask,
            pick() & mask,
            pick() & mask,
            pick() as f64 / 64. - 1.,
        ));
    }
    for k in 0..=7 {
        let addr = (0..128u64)
            .filter(|x| x.count_ones() == k as u32)
            .collect::<Vec<_>>();
        let mut m = Vec::new();
        for &x in &addr {
            for &y in &addr {
                m.push(
                    ts.iter()
                        .filter(|t| {
                            x & t.mask == t.row && y & t.mask == t.column && (x ^ y) & !t.mask == 0
                        })
                        .map(|t| t.weight)
                        .sum(),
                );
            }
        }
        let r = WeightedResponsePlan::new(7, 3, &gs, &addr, &m, 1 << 20).unwrap();
        let p = NumberProjectedPlan::new(7, 3, &gs, k, &ts, 1 << 20).unwrap();
        let cap = p.polynomial_values();
        assert!(NumberProjectedPlan::new(7, 3, &gs, k, &ts, cap).is_ok());
        assert!(NumberProjectedPlan::new(7, 3, &gs, k, &ts, cap - 1).is_err());
        for a in [[0.; 3], [0.9, 0., 0.], [-2.1, 1.4, 0.7], [3.1, -1.2, 2.2]] {
            let (v, g) = p.evaluate(&a).unwrap();
            let (u, h) = r.evaluate(&a).unwrap();
            assert!((v - u).abs() < 1e-12);
            for (x, y) in g.iter().zip(h) {
                assert!((x - y).abs() < 1e-12)
            }
        }
    }
}
#[test]
fn validates_even_when_sector_is_empty() {
    let make =
        |n, k, gs: &[Gate], ts: &[LocalTransition]| NumberProjectedPlan::new(n, 1, gs, k, ts, 100);
    assert!(make(0, 0, &[], &[]).is_err());
    assert!(make(65, 0, &[], &[]).is_err());
    assert!(make(1, 2, &[], &[]).is_err());
    for t in [
        term(2, 0, 0, 0.),
        term(0, 0, 1, 1.),
        term(0, 1, 0, 1.),
        term(1, 0, 1, f64::NAN),
    ] {
        assert!(make(1, 1, &[], &[t]).is_err());
    }
    for g in [Gate::S(0), ry(1), Gate::Cx(0, 0)] {
        assert!(make(1, 0, &[g], &[]).is_err());
    }
    let p = make(1, 1, &[ry(0)], &[term(1, 1, 0, 5.), term(1, 0, 0, 3.)]).unwrap();
    assert_eq!(p.polynomial_values(), 0);
    assert_eq!(p.evaluate(&[1.]).unwrap(), (0., vec![0.]));
    assert!(p.evaluate(&[]).is_err());
    assert!(p.evaluate(&[f64::INFINITY]).is_err());
    let gs = (0..9)
        .map(ry)
        .chain((1..9).map(|i| Gate::Cx(i - 1, i)))
        .collect::<Vec<_>>();
    assert!(NumberProjectedPlan::new(9, 3, &gs, 1, &[], 1000).is_err());
}
#[test]
fn count_physical_bits_of_low_rank_component() {
    let gs = [Gate::Rotate {
        string: (0..64)
            .map(|i| (i, if i == 0 { Pauli::Y } else { Pauli::X }))
            .collect(),
        slot: 0,
        scale: 1.,
    }];
    // A single compact flip changes all 64 occupations.
    for k in [0, 1, 32, 63, 64] {
        let p = NumberProjectedPlan::new(64, 1, &gs, k, &[term(0, 0, 0, 1.)], 33).unwrap();
        assert_eq!(p.local_amplitudes(), 2);
        let a = 0.7f64;
        let (v, g) = p.evaluate(&[a]).unwrap();
        let (r, h) = match k {
            0 => ((a / 2.).cos().powi(2), -a.sin() / 2.),
            64 => ((a / 2.).sin().powi(2), a.sin() / 2.),
            _ => (0., 0.),
        };
        assert!((v - r).abs() < 1e-14 && (g[0] - h).abs() < 1e-14);
    }
}
#[test]
fn zero_value_nonzero_derivative() {
    let gs = [ry(0), Gate::H(1)];
    let p = NumberProjectedPlan::new(2, 1, &gs, 1, &[term(3, 1, 2, 2.)], 128).unwrap();
    let (v, g) = p.evaluate(&[0.]).unwrap();
    assert_eq!(v, 0.);
    assert!((g[0] + 0.45).abs() < 1e-14);
}

#[test]
fn phase_extraction_matches_explicit_sector_across_fillings() {
    let mut gates = (0..10).map(ry).collect::<Vec<_>>();
    gates.extend([Gate::Cx(1, 8), Gate::Cz(1, 8), ry(1)]);
    gates.extend((1..10).map(|i| Gate::Cz(i - 1, i)));
    gates.extend([
        Gate::Swap(3, 8),
        Gate::Z(3),
        Gate::Cz(1, 3),
        Gate::Swap(1, 7),
        Gate::Cz(3, 9),
        Gate::Z(7),
    ]);
    assert!(matches!(
        NumberProjectedPlan::compile(10, 3, &gates.iter().collect::<Vec<_>>(), 5, &[], 1 << 20),
        Err(LIMIT)
    ));
    let ts = [
        term(0, 0, 0, 0.5),
        term(0b1111, 0b0101, 0b1010, 2.),
        term(520, 512, 8, -0.9),
        term(131, 129, 130, 0.8),
        term(2, 2, 2, -0.4),
    ];
    for k in 0..=10 {
        let addr = (0..1024u64)
            .filter(|x| x.count_ones() as usize == k)
            .collect::<Vec<_>>();
        let mut entries = Vec::new();
        for (j, &x) in addr.iter().enumerate() {
            for t in ts {
                if x & t.mask == t.column {
                    let i = addr.binary_search(&(x ^ t.row ^ t.column)).unwrap();
                    entries.push((i, j, t.weight));
                }
            }
        }
        let r = WeightedResponsePlan::new_sparse(10, 3, &gates, &addr, entries, 1 << 20).unwrap();
        let p = NumberProjectedPlan::new(10, 3, &gates, k, &ts, 1 << 20).unwrap();
        let cap = p.polynomial_values();
        assert!(NumberProjectedPlan::new(10, 3, &gates, k, &ts, cap).is_ok());
        assert!(NumberProjectedPlan::new(10, 3, &gates, k, &ts, cap - 1).is_err());
        for angles in [[1.8, -1.2, 0.9], [2.8, 0.0, 2.3]] {
            let (u, g) = p.evaluate(&angles).unwrap();
            let (v, h) = r.evaluate(&angles).unwrap();
            assert!((u - v).abs() < 1e-13);
            for (a, b) in g.iter().zip(h) {
                assert!((a - b).abs() < 1e-13);
            }
        }
    }
    // A final noncommuting layer prevents absorption of the connecting graph.
    let mut blocked = (0..10).map(ry).collect::<Vec<_>>();
    blocked.extend((1..10).map(|i| Gate::Cz(i - 1, i)));
    blocked.extend((0..10).map(ry));
    assert!(NumberProjectedPlan::new(10, 3, &blocked, 5, &ts, 1 << 20).is_err());
}
